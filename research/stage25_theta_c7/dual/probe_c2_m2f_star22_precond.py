#!/usr/bin/env python3
"""
Stage 25 Cycle 2 — Vector 1C (Part B5):
Block-Preconditioned (25x 1-Leaf, 5x 2-Leaf) + 90%-NonAbsorbing Exact Star-22 Crusher
=====================================================================================
In probe_c2_m2e_star22_alt_oracle.py, Star-22 drove rms_err across all 25,529 orbits down
to 9.71e-5 (sum_y = 0.9856, 95% mass on non-absorbing cosets, GLOBAL_ORACLE_MARGIN = -1.784),
with >90% of the remaining residual trapped exclusively in the 21 1-leaf orbits (only 0.08%
of the unweighted 25,529-orbit objective!).

Here we fix the 1,215x block-conditioning imbalance directly:
  - Block preconditioner: D[1-leaf (21)] *= 25.0, D[2-leaf (462)] *= 5.0, D[3-leaf] *= 1.0
  - Coset distribution matched to the discovered saturation measure: 90% non-absorbing
    (135,000 cosets across ALL 80 state triples & ALL 1,479 A's) + 10% absorbing (20,000 cosets)
  - Separate live error telemetry for 1-leaf / 2-leaf / 3-leaf(e0=0) / 3-leaf(e0=+1) every 50 evals
  - Exact 214.27B Alternating Trilinear Oracle check + 2nd round polish!
"""

import ctypes
import json
import math
import os
import shutil
import subprocess
import time
from typing import Dict, Tuple

import numpy as np
from scipy.optimize import minimize

from probe_c2_m2b_star22_decisive import (
    COS7,
    OUT_DIR,
    SCRATCH_DIR,
    SIN7,
    Star22TensorOp,
    build_cpp_star22_lib_source,
    build_star22_geometry,
)
from probe_c2_m2c_star22_colgen import pack_cosets_dict, unpack_A
from probe_c2_m2e_star22_alt_oracle import build_cpp_alt_oracle_addon


def sample_90_10_pool(geom: dict, n_abs: int = 20000, n_nonabs: int = 140000, seed: int = 2026555) -> dict:
    rng = np.random.default_rng(seed)
    state_members = geom["state_members"]
    empty_idx = state_members[geom["empty_sid"]]
    non_abs_triples = geom["non_abs_triples"]
    alive_mask = geom["alive_mask"]
    by_A: Dict[int, set] = {}

    # 1. Absorbing (~20k)
    per_e = max(1, n_abs // len(empty_idx))
    for a_id in empty_idx:
        a = int(a_id)
        s = by_A.setdefault(a, set())
        for x0 in range(7):
            s.add((0, 0, x0))
        Bs = rng.integers(0, 16807, size=per_e)
        Cs = rng.integers(0, 16807, size=per_e)
        X0s = rng.integers(0, 7, size=per_e)
        n1 = per_e // 10
        Bs[:n1] = 0
        Bs[n1:2 * n1] = rng.choice(empty_idx, size=n1)
        for b, c, x0 in zip(Bs, Cs, X0s):
            s.add((int(b), int(c), int(x0)))

    # 2. Non-absorbing (~140k, rich coverage of ALL 80 triples + diagonals!)
    mults = np.zeros(len(non_abs_triples), dtype=np.float64)
    for idx_t, (si, sj, sk, x0s) in enumerate(non_abs_triples):
        sym = 1 if (si == sj == sk) else (3 if (si == sj or sj == sk) else 6)
        mults[idx_t] = float(sym * len(x0s) * len(state_members[si]) * len(state_members[sj]) * len(state_members[sk]))
    probs = 0.4 * (mults / np.sum(mults)) + 0.6 * (1.0 / len(non_abs_triples))
    counts = np.maximum(500, np.round(probs * n_nonabs).astype(int))

    for (si, sj, sk, x0s), cnt in zip(non_abs_triples, counts):
        mi, mj, mk = state_members[si], state_members[sj], state_members[sk]
        if si == sj == sk:
            for a in mi:
                for x0 in x0s:
                    by_A.setdefault(int(a), set()).add((int(a), int(a), int(x0)))
        As = rng.choice(mi, size=cnt)
        Bs = rng.choice(mj, size=cnt)
        Cs = rng.choice(mk, size=cnt)
        X0s = rng.choice(x0s, size=cnt)
        for a, b, c, x0 in zip(As, Bs, Cs, X0s):
            by_A.setdefault(int(a), set()).add((int(b), int(c), int(x0)))

    return pack_cosets_dict(by_A, alive_mask)


def main():
    t_all = time.time()
    print("=== Stage 25 Cycle 2 — Star-22 Block-Preconditioned (25x 1L / 5x 2L) + 90%-NonAbs Crusher ===", flush=True)

    geom = build_star22_geometry()
    S22 = geom["S22"]
    row0 = geom["row0"]
    alive_mask = geom["alive_mask"]
    empty_ids = np.ascontiguousarray(geom["state_members"][geom["empty_sid"]], dtype=np.int32)
    empty_set = set(int(x) for x in empty_ids)

    # Identify exact 1-leaf (21), 2-leaf (462), 3-leaf e0=0 (6622), 3-leaf e0=+1 (18424) masks!
    is_1L = np.zeros(25529, dtype=bool)
    is_2L = np.zeros(25529, dtype=bool)
    is_3L0 = np.zeros(25529, dtype=bool)
    is_3L1 = np.zeros(25529, dtype=bool)
    is_3L1[7105:] = True
    for a in range(43):
        for b in range(43):
            for c in range(43):
                o = int(geom["orb0"][(a * 43 + b) * 43 + c])
                if o >= 0:
                    nz = int(a != 0) + int(b != 0) + int(c != 0)
                    if nz == 1: is_1L[o] = True
                    elif nz == 2: is_2L[o] = True
                    else: is_3L0[o] = True
    assert int(is_1L.sum()) == 21 and int(is_2L.sum()) == 462 and int(is_3L0.sum()) == 6622 and int(is_3L1.sum()) == 18424
    print("Orbit partition verified: 1L=21, 2L=462, 3L(e0=0)=6,622, 3L(e0=+1)=18,424", flush=True)

    # Pack state members & triples for C++ alt oracle
    state_members = geom["state_members"]
    state_off = np.zeros(len(state_members) + 1, dtype=np.int32)
    smem_list = []
    for s, mems in enumerate(state_members):
        state_off[s] = len(smem_list)
        smem_list.extend(int(x) for x in mems)
    state_off[len(state_members)] = len(smem_list)
    state_mem = np.ascontiguousarray(smem_list, dtype=np.int32)
    non_abs = geom["non_abs_triples"]
    n_tr = len(non_abs)
    tr_si = np.ascontiguousarray([t[0] for t in non_abs], dtype=np.int32)
    tr_sj = np.ascontiguousarray([t[1] for t in non_abs], dtype=np.int32)
    tr_sk = np.ascontiguousarray([t[2] for t in non_abs], dtype=np.int32)
    tr_x0m = np.ascontiguousarray([sum(1 << x for x in t[3]) for t in non_abs], dtype=np.int32)

    work_dir = os.path.join(SCRATCH_DIR, "c2_star22_precond")
    os.makedirs(work_dir, exist_ok=True)
    cpp_path = os.path.join(work_dir, "star22_p.cpp")
    so_path = os.path.join(work_dir, "star22_p.so")
    with open(cpp_path, "w") as f:
        f.write(build_cpp_star22_lib_source() + "\n" + build_cpp_alt_oracle_addon())

    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "8"
    env["CUDA_VISIBLE_DEVICES"] = ""
    subprocess.run(
        ["g++", "-O3", "-march=native", "-fopenmp", "-shared", "-fPIC", "-std=c++17", cpp_path, "-o", so_path],
        check=True, env=env,
    )

    try:
        lib = ctypes.CDLL(so_path)
        for fn in (lib.star22_Z_mul, lib.star22_ZT_mul):
            fn.argtypes = [
                ctypes.c_int, ctypes.c_int,
                ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p,
                ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p,
                ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p,
                ctypes.c_void_p, ctypes.c_void_p,
            ]
            fn.restype = None
        lib.star22_alt_oracle_abs.argtypes = [
            ctypes.c_int, ctypes.c_void_p, ctypes.c_int, ctypes.c_uint64,
            ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p,
            ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p,
            ctypes.c_void_p, ctypes.c_int,
            ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p,
        ]
        lib.star22_alt_oracle_abs.restype = ctypes.c_int
        lib.star22_alt_oracle_nonabs.argtypes = [
            ctypes.c_int,
            ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p,
            ctypes.c_void_p, ctypes.c_void_p,
            ctypes.c_int, ctypes.c_uint64,
            ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p,
            ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p,
            ctypes.c_void_p, ctypes.c_int,
            ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p,
        ]
        lib.star22_alt_oracle_nonabs.restype = ctypes.c_int

        def run_alt_oracles(w_orb: np.ndarray, seed: int, n_st: int = 80):
            w = np.ascontiguousarray(w_orb, dtype=np.float64)
            cap = 80000
            oA = np.empty(cap, dtype=np.int32); oB = np.empty(cap, dtype=np.int32)
            oC = np.empty(cap, dtype=np.int32); oX = np.empty(cap, dtype=np.int32)
            oV = np.empty(cap, dtype=np.float64)
            n1 = lib.star22_alt_oracle_abs(
                len(empty_ids), empty_ids.ctypes.data_as(ctypes.c_void_p), n_st, seed,
                geom["C0r"].ctypes.data_as(ctypes.c_void_p), geom["C0i"].ctypes.data_as(ctypes.c_void_p),
                geom["C1r"].ctypes.data_as(ctypes.c_void_p), geom["C1i"].ctypes.data_as(ctypes.c_void_p),
                COS7.ctypes.data_as(ctypes.c_void_p), SIN7.ctypes.data_as(ctypes.c_void_p),
                geom["orb0"].ctypes.data_as(ctypes.c_void_p), geom["orb1"].ctypes.data_as(ctypes.c_void_p),
                w.ctypes.data_as(ctypes.c_void_p), cap,
                oA.ctypes.data_as(ctypes.c_void_p), oB.ctypes.data_as(ctypes.c_void_p),
                oC.ctypes.data_as(ctypes.c_void_p), oX.ctypes.data_as(ctypes.c_void_p),
                oV.ctypes.data_as(ctypes.c_void_p),
            )
            ah = (oA[:n1].copy(), oB[:n1].copy(), oC[:n1].copy(), oX[:n1].copy(), oV[:n1].copy())
            n2 = lib.star22_alt_oracle_nonabs(
                n_tr,
                tr_si.ctypes.data_as(ctypes.c_void_p), tr_sj.ctypes.data_as(ctypes.c_void_p),
                tr_sk.ctypes.data_as(ctypes.c_void_p), tr_x0m.ctypes.data_as(ctypes.c_void_p),
                state_off.ctypes.data_as(ctypes.c_void_p), state_mem.ctypes.data_as(ctypes.c_void_p),
                n_st, seed + 4242,
                geom["C0r"].ctypes.data_as(ctypes.c_void_p), geom["C0i"].ctypes.data_as(ctypes.c_void_p),
                geom["C1r"].ctypes.data_as(ctypes.c_void_p), geom["C1i"].ctypes.data_as(ctypes.c_void_p),
                COS7.ctypes.data_as(ctypes.c_void_p), SIN7.ctypes.data_as(ctypes.c_void_p),
                geom["orb0"].ctypes.data_as(ctypes.c_void_p), geom["orb1"].ctypes.data_as(ctypes.c_void_p),
                w.ctypes.data_as(ctypes.c_void_p), cap,
                oA.ctypes.data_as(ctypes.c_void_p), oB.ctypes.data_as(ctypes.c_void_p),
                oC.ctypes.data_as(ctypes.c_void_p), oX.ctypes.data_as(ctypes.c_void_p),
                oV.ctypes.data_as(ctypes.c_void_p),
            )
            nh = (oA[:n2].copy(), oB[:n2].copy(), oC[:n2].copy(), oX[:n2].copy(), oV[:n2].copy())
            return ah, nh

        cos_cur = sample_90_10_pool(geom, n_abs=20000, n_nonabs=145000, seed=2026555)
        op_init = Star22TensorOp(lib, geom, cos_cur)

        # Block-balanced preconditioner D: equalize total block energy of 1L, 2L, 3L!
        # Using exact 1/row0 scaling * block_boost (25x on 1L, 5x on 2L, 1x on 3L)!
        boost = np.ones(25529, dtype=np.float64)
        boost[is_1L] = 25.0
        boost[is_2L] = 5.0
        inv_D = boost / row0
        target = (row0 / S22) * inv_D  # = boost / S22
        target_norm = float(np.linalg.norm(target))
        print(f"Initial 90/10 pool: NZ={cos_cur['NZ']:,}, uniq_A={cos_cur['nA']}/1515 | block boost (25x/5x/1x) ready.", flush=True)

        y_map: Dict[Tuple[int, int, int, int], float] = {}
        logs = []
        status = "INCONCLUSIVE"

        for rd in range(1, 4):
            t_r = time.time()
            op = Star22TensorOp(lib, geom, cos_cur)
            A_cur = unpack_A(cos_cur)
            B_cur, C_cur, X_cur = cos_cur["B"], cos_cur["C"], cos_cur["X0"]
            is_abs_cur = np.array([int(a) in empty_set for a in A_cur], dtype=bool)

            if y_map:
                y0 = np.array([y_map.get((int(A_cur[k]), int(B_cur[k]), int(C_cur[k]), int(X_cur[k])), 0.0) for k in range(op.NZ)], dtype=np.float64)
            else:
                y0 = np.where(is_abs_cur, 0.06 / np.sum(is_abs_cur), 0.94 / np.sum(~is_abs_cur)).astype(np.float64)

            ec = [0]

            def fg(y):
                zt = op.ZT_mul(y)
                v_sc = zt * inv_D + target
                f = 0.5 * float(np.dot(v_sc, v_sc))
                g = op.Z_mul(v_sc * inv_D)
                ec[0] += 1
                if ec[0] % 100 == 0 or ec[0] == 1:
                    ce = np.abs(zt / row0 + 1.0 / S22)
                    print(
                        f"    rd={rd} ev={ec[0]:4d} ({time.time()-t_r:5.1f}s) | "
                        f"e1L={ce[is_1L].max():.3e} e2L={ce[is_2L].max():.3e} "
                        f"e3L0={ce[is_3L0].max():.3e} e3L1={ce[is_3L1].max():.3e} | "
                        f"sum_y={float(np.sum(y)):.9f} nnz={int(np.sum(y>1e-14)):,}",
                        flush=True,
                    )
                return f, g

            res = minimize(
                fg, y0, method="L-BFGS-B", jac=True,
                bounds=[(0.0, None)] * op.NZ,
                options={"maxiter": 1000, "ftol": 1e-28, "gtol": 1e-16, "maxcor": 25},
            )
            y = res.x
            zt = op.ZT_mul(y)
            v_sc = zt * inv_D + target
            v_raw = zt + row0 / S22
            ce = np.abs(v_raw / row0)
            rel_res = float(np.linalg.norm(v_sc) / target_norm)
            max_err = float(ce.max())
            rms_err = float(np.sqrt(np.mean(ce ** 2)))
            sum_y = float(np.sum(y))
            nnz = int(np.sum(y > 1e-15))
            mass_abs = float(np.sum(y[is_abs_cur]))
            mass_nonabs = float(np.sum(y[~is_abs_cur]))

            w = v_sc * inv_D
            d0 = float(row0 @ w)
            ah, nh = run_alt_oracles(w, seed=888000 + rd * 777, n_st=80)
            min_a = float(ah[4][0]) if len(ah[4]) > 0 else 0.0
            min_n = float(nh[4][0]) if len(nh[4]) > 0 else 0.0
            marg = d0 + S22 * min(0.0, min_a, min_n)

            print(
                f"[Round {rd} DONE ({time.time()-t_r:.1f}s)] NZ={op.NZ:,} nit={res.nit} | "
                f"max_err={max_err:.4e} (1L={ce[is_1L].max():.3e}, 2L={ce[is_2L].max():.3e}, "
                f"3L0={ce[is_3L0].max():.3e}, 3L1={ce[is_3L1].max():.3e}) | rms={rms_err:.3e} | "
                f"sum_y={sum_y:.12f} nnz={nnz:,} (abs={mass_abs:.4f}, nonabs={mass_nonabs:.4f}) | "
                f"ORACLE: d0={d0:+.3e} min_a={min_a:+.3e} min_n={min_n:+.3e} MARG={marg:+.3e}",
                flush=True,
            )
            logs.append({
                "round": rd, "NZ": op.NZ, "nit": int(res.nit),
                "max_err": max_err, "e1L": float(ce[is_1L].max()), "e2L": float(ce[is_2L].max()),
                "e3L0": float(ce[is_3L0].max()), "e3L1": float(ce[is_3L1].max()),
                "rms_err": rms_err, "sum_y": sum_y, "nnz": nnz,
                "mass_abs": mass_abs, "mass_nonabs": mass_nonabs,
                "d0": d0, "oracle_min_abs": min_a, "oracle_min_nonabs": min_n, "oracle_margin": marg,
            })

            if max_err < 1e-10 and abs(sum_y - 1.0) < 1e-10:
                status = "SATURATED_CERTIFIED_F64"
                print(f"\n>>> BOOM!! STAR-22 EXACT PRIMAL SATURATION CERTIFIED (max_err={max_err:.3e})!!", flush=True)
                supp = np.where(y > 1e-15)[0]
                max_psi0 = float(np.max(np.abs(1.0 + op.Z_mul(geom["c0_orb"]))))
                out_npz = os.path.join(OUT_DIR, "star22_primal_saturation_witness.npz")
                np.savez_compressed(
                    out_npz,
                    A=A_cur[supp], B=B_cur[supp], C=C_cur[supp], X0=X_cur[supp], weights=y[supp],
                    Psi0_22=geom["Psi0_22"], S22=S22, max_abs_cos_err_f64=max_err, rms_cos_err_f64=rms_err,
                    sum_y=sum_y, max_psi0_on_Z=max_psi0,
                )
                print(f"    Saved EXACT float64 Star-22 witness ({len(supp):,} cosets) -> {out_npz}", flush=True)
                break

            if marg > 1e-6:
                print(f"\n>>> CANDIDATE 3-LEAF CONTRACTION DUAL SURVIVED ALT-ORACLE (MARG={marg:+.4e})!! Running 5x audit...", flush=True)
                ah2, nh2 = run_alt_oracles(w, seed=999888, n_st=400)
                m2 = d0 + S22 * min(0.0, float(ah2[4][0]), float(nh2[4][0]))
                print(f"    [5x AUDIT] min_a={float(ah2[4][0]):+.4e}, min_n={float(nh2[4][0]):+.4e}, MARG={m2:+.4e}", flush=True)
                if m2 > 1e-6:
                    status = "CONTRACTION_DUAL_ALT_ORACLE_CERTIFIED"
                    np.save(os.path.join(OUT_DIR, "star22_3leaf_dual_w.npy"), w)
                    break
                else:
                    ah, nh = ah2, nh2

            if rd == 3:
                break

            # Augment active set with all oracle negative hits (keep all y > 0 + 30k tightest + top 60k oracle hits)
            vals_cur = op.Z_mul(w)
            new_y_map = {}
            by_A_new: Dict[int, set] = {}
            for k in range(op.NZ):
                if y[k] > 1e-15:
                    key = (int(A_cur[k]), int(B_cur[k]), int(C_cur[k]), int(X_cur[k]))
                    new_y_map[key] = float(y[k])
                    by_A_new.setdefault(key[0], set()).add((key[1], key[2], key[3]))
            zero_idx = np.where(y <= 1e-15)[0]
            if len(zero_idx) > 0:
                for k in zero_idx[np.argsort(vals_cur[zero_idx])[:25000]]:
                    by_A_new.setdefault(int(A_cur[k]), set()).add((int(B_cur[k]), int(C_cur[k]), int(X_cur[k])))
            for (hA, hB, hC, hX, hV) in (ah, nh):
                cnt_add = 0
                for i in range(len(hV)):
                    if hV[i] < -1e-7 and cnt_add < 35000:
                        by_A_new.setdefault(int(hA[i]), set()).add((int(hB[i]), int(hC[i]), int(hX[i])))
                        cnt_add += 1
            y_map = new_y_map
            cos_cur = pack_cosets_dict(by_A_new, alive_mask)

        out = {
            "code": "H_{22, 6}^{priv_star}(2, 2, 2) R=3/11=0.272727",
            "status": status, "elapsed_sec": time.time() - t_all, "rounds": logs,
        }
        out_path = os.path.join(OUT_DIR, "c2_star22_precond_out.json")
        with open(out_path, "w") as f:
            json.dump(out, f, indent=2)
        print(f"Saved preconditioned Star-22 results [{status}] -> {out_path}", flush=True)
    finally:
        shutil.rmtree(work_dir, ignore_errors=True)


if __name__ == "__main__":
    main()
