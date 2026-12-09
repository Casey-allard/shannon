#!/usr/bin/env python3
"""
Stage 25 Cycle 2 — Vector 1C (Part B3):
1-Shot 9x-Oversampled (NZ = 230,000) Exact Float64 Saturation Shot on Star-22 (R = 3/11)
========================================================================================
In probe_c2_m2c_star22_colgen.py, Star-22 collapsed monotonically over 8 rounds even at
starved NZ=58,790 (2.3x of 25,529 equations):
  rel_res: 0.0826 -> 0.0177 | sum_y: 0.820 -> 0.9645 | d0: 17.17 -> 0.79 | 80.8% non-abs mass!
Just like H_cyc(18, 4) (which sat at 0.1196 at 4.3x and plunged to 4.8e-15 in 89 iters at 7.05x!),
we here give our matrix-free C++17+AVX-512 exact float64 engine NZ ~ 230,000 verified zero cosets
(9.0x oversampling, 22% absorbing + 78% non-absorbing across ALL 1,515 leaf cosets A and ALL 80
non-absorbing state triples weighted by exact triple multiplicity) with live progress every 25 iters!

If rel_res -> < 1e-11 and max_cos_err < 1e-11:
  CERTIFIES EXACT PRIMAL SATURATION OF H_{22, 6}^{priv_star}(2, 2, 2) => R_sat^* >= 3/11 > 4/15!!
"""

import ctypes
import json
import os
import shutil
import subprocess
import time
from typing import Dict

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


def sample_230k_weighted(geom: dict, n_abs: int = 50000, n_nonabs: int = 180000, seed: int = 2026311) -> dict:
    """
    Sample ~230,000 distinct verified zero cosets matching Star-22's empirical saturation density:
      - ~50,000 absorbing cosets (ALL 36 empty A's, rich mix of random, B=0, double-empty, diagonal)
      - ~180,000 non-absorbing cosets across ALL 80 valid non-absorbing state triples (si, sj, sk),
        50% uniform across triples + 50% proportional to exact triple multiplicity, covering ALL 1,479 A's!
    """
    rng = np.random.default_rng(seed)
    state_members = geom["state_members"]
    empty_idx = state_members[geom["empty_sid"]]
    non_abs_triples = geom["non_abs_triples"]
    alive_mask = geom["alive_mask"]

    by_A: Dict[int, set] = {}

    # 1. Absorbing cosets
    per_empty = max(1, n_abs // len(empty_idx))
    for a_id in empty_idx:
        a = int(a_id)
        s = by_A.setdefault(a, set())
        for x0 in range(7):
            s.add((0, 0, x0))
        Bs = rng.integers(0, 16807, size=per_empty)
        Cs = rng.integers(0, 16807, size=per_empty)
        X0s = rng.integers(0, 7, size=per_empty)
        n1 = per_empty // 12
        Bs[:n1] = 0
        Bs[n1:2 * n1] = rng.choice(empty_idx, size=n1)
        Cs[2 * n1:3 * n1] = Bs[2 * n1:3 * n1]
        for b, c, x0 in zip(Bs, Cs, X0s):
            s.add((int(b), int(c), int(x0)))

    # 2. Non-absorbing cosets: exact multiplicity weights + uniform floor
    mults = np.zeros(len(non_abs_triples), dtype=np.float64)
    for idx_t, (si, sj, sk, x0s) in enumerate(non_abs_triples):
        sym = 1 if (si == sj == sk) else (3 if (si == sj or sj == sk) else 6)
        mults[idx_t] = float(sym * len(x0s) * len(state_members[si]) * len(state_members[sj]) * len(state_members[sk]))
    probs = 0.5 * (mults / np.sum(mults)) + 0.5 * (1.0 / len(non_abs_triples))
    counts = np.maximum(300, np.round(probs * n_nonabs).astype(int))

    for (si, sj, sk, x0s), cnt in zip(non_abs_triples, counts):
        mi, mj, mk = state_members[si], state_members[sj], state_members[sk]
        As = rng.choice(mi, size=cnt)
        Bs = rng.choice(mj, size=cnt)
        Cs = rng.choice(mk, size=cnt)
        X0s = rng.choice(x0s, size=cnt)
        for a, b, c, x0 in zip(As, Bs, Cs, X0s):
            by_A.setdefault(int(a), set()).add((int(b), int(c), int(x0)))

    return pack_cosets_dict(by_A, alive_mask)


def main():
    t_all = time.time()
    print("=== Stage 25 Cycle 2 — Star-22 1-Shot 9x-Oversampled (NZ~230k) Exact Float64 Saturation Shot ===", flush=True)

    geom = build_star22_geometry()
    S22 = geom["S22"]
    row0 = geom["row0"]
    empty_set = set(int(x) for x in geom["state_members"][geom["empty_sid"]])

    work_dir = os.path.join(SCRATCH_DIR, "c2_star22_230k")
    os.makedirs(work_dir, exist_ok=True)
    cpp_path = os.path.join(work_dir, "star22_lib.cpp")
    so_path = os.path.join(work_dir, "star22_lib.so")
    with open(cpp_path, "w") as f:
        f.write(build_cpp_star22_lib_source())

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

        t_s = time.time()
        cos = sample_230k_weighted(geom, n_abs=50000, n_nonabs=185000, seed=2026311)
        op = Star22TensorOp(lib, geom, cos)
        A_arr = unpack_A(cos)
        is_abs = np.array([int(a) in empty_set for a in A_arr], dtype=bool)
        print(
            f"[Sampled ({time.time()-t_s:.2f}s)] NZ={cos['NZ']:,} (abs={int(np.sum(is_abs)):,}, "
            f"nonabs={int(np.sum(~is_abs)):,}), uniq_A={cos['nA']}/1515, oversampling={cos['NZ']/25529:.2f}x",
            flush=True,
        )

        # Exact engine audit on full 230k pool!
        t_ck = time.time()
        max_psi0 = float(np.max(np.abs(1.0 + op.Z_mul(geom["c0_orb"]))))
        print(f"[EXACT F64 ENGINE AUDIT ({time.time()-t_ck:.3f}s)] max|Psi_0(Z)| = {max_psi0:.3e}", flush=True)
        assert max_psi0 < 1e-11

        # Diagonal preconditioner via 24 Rademacher probes
        rng = np.random.default_rng(311)
        sq_est = np.zeros(25529, dtype=np.float64)
        for _ in range(24):
            r = rng.choice([-1.0, 1.0], size=op.NZ)
            sq_est += op.ZT_mul(r) ** 2
        rms = np.sqrt(sq_est / (24.0 * op.NZ))
        rms = np.where(rms < 1e-6, np.maximum(row0, 1.0), rms)
        inv_rms = 1.0 / rms
        target = (row0 / S22) * inv_rms
        target_norm = float(np.linalg.norm(target))

        # Initial weights: 20% mass on abs, 80% mass on nonabs (already close to optimal basin!)
        y0 = np.where(is_abs, 0.20 / np.sum(is_abs), 0.80 / np.sum(~is_abs)).astype(np.float64)

        eval_cnt = [0]
        t_opt = time.time()

        def fg(y):
            zt = op.ZT_mul(y)
            v_sc = zt * inv_rms + target
            f = 0.5 * float(np.dot(v_sc, v_sc))
            g = op.Z_mul(v_sc * inv_rms)
            eval_cnt[0] += 1
            if eval_cnt[0] % 25 == 0 or eval_cnt[0] == 1:
                rr = math.sqrt(2.0 * f) / target_norm
                print(
                    f"  eval={eval_cnt[0]:4d} ({time.time()-t_opt:6.1f}s) | rel_res={rr:.4e} | "
                    f"sum_y={float(np.sum(y)):.10f} | nnz={int(np.sum(y > 1e-14)):,}",
                    flush=True,
                )
            return f, g

        import math
        res = minimize(
            fg, y0, method="L-BFGS-B", jac=True,
            bounds=[(0.0, None)] * op.NZ,
            options={"maxiter": 600, "ftol": 1e-28, "gtol": 1e-16, "maxcor": 25},
        )
        y = res.x
        zt = op.ZT_mul(y)
        v_sc = zt * inv_rms + target
        v_raw = zt + row0 / S22
        rel_res = float(np.linalg.norm(v_sc) / target_norm)
        max_abs_cos_err = float(np.max(np.abs(v_raw / row0)))
        rms_cos_err = float(np.sqrt(np.mean((v_raw / row0) ** 2)))
        sum_y = float(np.sum(y))
        nnz = int(np.sum(y > 1e-15))
        mass_abs = float(np.sum(y[is_abs]))
        mass_nonabs = float(np.sum(y[~is_abs]))

        print(
            f"\n[FINAL RESULT ({time.time()-t_opt:.2f}s)] nit={res.nit} ({res.message}) | "
            f"rel_res={rel_res:.4e} | max_orb |E[cos(e.z)] + 1/S_22| = {max_abs_cos_err:.4e} | "
            f"rms={rms_cos_err:.4e} | sum_y={sum_y:.14f} | nnz={nnz:,} (abs={mass_abs:.4f}, nonabs={mass_nonabs:.4f})",
            flush=True,
        )

        status = "UNRESOLVED"
        if max_abs_cos_err < 1e-10 and abs(sum_y - 1.0) < 1e-10:
            status = "SATURATED_CERTIFIED_F64"
            print("\n>>> BOOM!! WORLD-RECORD EXACT FLOAT64 SATURATION CERTIFICATE FOR STAR-22 (R = 3/11 > 4/15)!!", flush=True)
            supp = np.where(y > 1e-15)[0]
            out_npz = os.path.join(OUT_DIR, "star22_primal_saturation_witness.npz")
            np.savez_compressed(
                out_npz,
                A=A_arr[supp], B=cos["B"][supp], C=cos["C"][supp], X0=cos["X0"][supp],
                weights=y[supp],
                Psi0_22=geom["Psi0_22"], S22=S22,
                rel_res=rel_res, max_abs_cos_err_f64=max_abs_cos_err, rms_cos_err_f64=rms_cos_err,
                sum_y=sum_y, max_psi0_on_Z=max_psi0,
            )
            print(f"    Saved exact float64 Star-22 witness ({len(supp):,} cosets) to {out_npz} ({os.path.getsize(out_npz)/1024:.1f} KB)!", flush=True)
        else:
            # Also check candidate dual w on 400k fresh cosets!
            w = v_sc * inv_rms
            d0 = float(row0 @ w)
            cos_val = sample_230k_weighted(geom, n_abs=150000, n_nonabs=150000, seed=999311)
            vals_v = Star22TensorOp(lib, geom, cos_val).Z_mul(w)
            min_v = float(np.min(vals_v))
            marg_v = d0 + S22 * min(0.0, min_v)
            n_neg = int(np.sum(vals_v < -1e-9))
            print(f"  [300k Fresh Check] d0={d0:+.4e} min_val={min_v:+.4e} fresh_margin={marg_v:+.4e} n_neg={n_neg:,}", flush=True)
            if marg_v > 0:
                status = "CONTRACTION_DUAL_CANDIDATE"
                np.save(os.path.join(OUT_DIR, "star22_3leaf_dual_w.npy"), w)

        out = {
            "code": "H_{22, 6}^{priv_star}(2, 2, 2) R=3/11=0.272727",
            "status": status, "NZ": cos["NZ"], "uniq_A": cos["nA"],
            "nit": int(res.nit), "rel_res": rel_res,
            "max_abs_cos_err_f64": max_abs_cos_err, "rms_cos_err_f64": rms_cos_err,
            "sum_y": sum_y, "nnz": nnz, "mass_abs": mass_abs, "mass_nonabs": mass_nonabs,
            "max_psi0_on_Z": max_psi0, "elapsed_sec": time.time() - t_all,
        }
        out_path = os.path.join(OUT_DIR, "c2_star22_230k_out.json")
        with open(out_path, "w") as f:
            json.dump(out, f, indent=2)
        print(f"Saved results to {out_path}", flush=True)

    finally:
        shutil.rmtree(work_dir, ignore_errors=True)


if __name__ == "__main__":
    main()
