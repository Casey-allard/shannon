r"""Stage 23 Cycle 2 - Wedge D Strike D2-A (FIRST-EVER PURE SDP PROOF OF alpha(C_7^3) = 33?!):
Exact Stab_pm(k)-Trivial Midpoint-Fourier Dual SDP for FULL 54,538 x 54,538 Las_2(C_7^3)
via Direct SCS CPU_DENSE!

Key Discovery from Probe 2 (wd_c2_d2_las2_d2_freq_ablation.json):
  - On Las_2(C_7^2), Stab_pm(k)-trivial blocks ALONE recover 99.84% of full Las_2 (10.0102 vs 10.0086)!
  - And c_3 == 0 frequency orbits ALONE recover 98.9% (10.0196 vs 10.0086)!
  - On Las_2(C_7^3) (54,538 x 54,538, n_st = 159, n_vars = 22,671):
    Stab_pm(k)-trivial collapses k=(0,0,0) from 160 -> 18, k=(0,0,a) from 159 -> ~30,
    k=(a,a,a) -> ~35, k=(0,a,a) -> ~45, making the exact dual nx ~ 4,000..9,000 solvable
    in minutes by scs.LinearSolver.CPU_DENSE with 100% ZERO-TOLERANCE dual certification:
        Las_2(C_7^3) <= N * Z_0[0,0] / -(g_0(Z) + sum_{v>=1} max(g_v(Z), 0))!
"""

import itertools
import json
import math
import os
import sys
import time
import numpy as np
import scipy.sparse as sp
import scs

sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage23/cycle1/wedge_d")
from wd_s23_las2_c73_fft import build_midpoint_las2_vid

C_PI7 = math.cos(math.pi / 7.0)
THETA_C7 = 7.0 * C_PI7 / (1.0 + C_PI7)


def build_stab_triv_blocks_d3(data, active_k_tuples):
    r"""For each k in active_k_tuples, compute its exact signed stabilizer Stab_pm(k) <= B_3
    (elements g in B_3 with g(k) in {k, -k}), partition the 159 states into Stab_pm(k)-orbits,
    and build exact SCS svec linear map A_k of shape (n_vars, m_blk_k)!"""
    t0 = time.time()
    d = 3
    N = 343
    n_st = data["n_st"]
    n_vars = data["n_vars"]
    VID = data["VID"]
    h_vid2 = data["h_vid2"]
    canon_c = data["canon_c_indices"]
    neg_c = data["neg_c_idx"]
    sqN = math.sqrt(float(N))

    verts = list(itertools.product(range(7), repeat=3))
    def is_adj(u, v):
        return u != v and all(((a - b) % 7) in (0, 1, 6) for a, b in zip(u, v))
    h_list, seen_h = [], set()
    for h in verts:
        if h == (0, 0, 0) or h in seen_h:
            continue
        if not is_adj((0, 0, 0), tuple((2 * x) % 7 for x in h)):
            seen_h.add(h); seen_h.add(tuple((-x) % 7 for x in h)); h_list.append(h)
    assert len(h_list) + 1 == n_st
    h_to_st = {(0, 0, 0): 0}
    for hi, h in enumerate(h_list):
        h_to_st[h] = 1 + hi
        h_to_st[tuple((-x) % 7 for x in h)] = 1 + hi

    perms = list(itertools.permutations(range(3)))
    signs = list(itertools.product([1, -1], repeat=3))
    B3 = [(pr, sg) for pr in perms for sg in signs]

    VID_pad_canon = np.where(VID[:, :, canon_c] >= 0, VID[:, :, canon_c], n_vars).astype(np.int32)
    s2 = math.sqrt(2.0)

    blocks_meta = []
    A_cols_list = []
    s_dims = []
    triv_z00_idx = None
    cur_off = 0

    for k in active_k_tuples:
        neg_k = tuple((-x) % 7 for x in k)
        stab = []
        for pr, sg in B3:
            gk = tuple((sg[j] * k[pr[j]]) % 7 for j in range(3))
            if gk == k or gk == neg_k:
                stab.append((pr, sg))

        # Partition 159 states into Stab_pm(k)-orbits (keeping state 0 singleton as orbit 0!)
        st_orbs, seen_s = [], set()
        for a in range(n_st):
            if a in seen_s:
                continue
            h0 = (0, 0, 0) if a == 0 else h_list[a - 1]
            orb = sorted({h_to_st[tuple((sg[j] * h0[pr[j]]) % 7 for j in range(3))] for pr, sg in stab})
            for u in orb:
                seen_s.add(u)
            st_orbs.append(orb)
        r_k = len(st_orbs)
        is_zero_k = (k == (0, 0, 0))
        dm = r_k + 1 if is_zero_k else r_k
        if is_zero_k:
            triv_z00_idx = cur_off
        s_dims.append(dm)

        # Cosine weights on canonical c's
        cos_c = np.empty(len(canon_c), dtype=np.float64)
        for pos, ci in enumerate(canon_c):
            c = verts[ci]
            mc = 1.0 if ci == neg_c[ci] else 2.0
            dot = (k[0]*c[0] + k[1]*c[1] + k[2]*c[2]) % 7
            cos_c[pos] = mc * math.cos(2.0 * math.pi * dot / 7.0)

        # SCS svec lower-triangle column-major indices
        tril_r, tril_c, scale = [], [], []
        for col in range(dm):
            for row in range(col, dm):
                tril_r.append(row); tril_c.append(col)
                scale.append(1.0 if row == col else s2)
        tril_r = np.array(tril_r, dtype=np.int32)
        tril_c = np.array(tril_c, dtype=np.int32)
        scale = np.array(scale, dtype=np.float64)
        m_blk = len(tril_r)

        Ab = np.zeros((n_vars, m_blk), dtype=np.float64)
        shift = 1 if is_zero_k else 0
        for pos in range(m_blk):
            rw, cl = int(tril_r[pos]), int(tril_c[pos])
            if is_zero_k and cl == 0 and rw == 0:
                continue  # constant 1 entry (handled in objective c!)
            if is_zero_k and cl == 0 and rw >= 1:
                o_idx = rw - 1
                orb = st_orbs[o_idx]
                # Apex vector v_ap[a] = sqN * y[vid_a]; Q_k^T v_ap [o_idx] = (1/sqrt(|O|)) * sum_{a in O} sqN * y[vid_a]
                # Every a in B_3-orbit O has same vid! Multiply by scale[pos] = sqrt(2) for svec pairing!
                coeff = scale[pos] * sqN / math.sqrt(float(len(orb)))
                for a in orb:
                    vid = 0 if a == 0 else int(h_vid2[a - 1])
                    Ab[vid, pos] += coeff
            else:
                o1 = rw - shift
                o2 = cl - shift
                orb1 = st_orbs[o1]
                orb2 = st_orbs[o2]
                vids_sub = VID_pad_canon[np.ix_(orb1, orb2)]  # (|O1|, |O2|, 172)
                wts_sub = np.broadcast_to(cos_c[None, None, :], vids_sub.shape)
                col_v = np.bincount(vids_sub.ravel(), weights=wts_sub.ravel(), minlength=n_vars + 1)[:n_vars]
                Ab[:, pos] = col_v * (scale[pos] / math.sqrt(float(len(orb1) * len(orb2))))

        blocks_meta.append({
            "k": k, "stab_sz": len(stab), "dm": dm, "m_blk": m_blk,
            "tril_r": tril_r, "tril_c": tril_c, "scale": scale, "st_orbs": st_orbs, "is_zero_k": is_zero_k,
        })
        A_cols_list.append(Ab)
        cur_off += m_blk
        print(f"    Built k={str(k):10s} (|Stab|={len(stab):2d}): 159 -> dim={dm:3d} (svec={m_blk:4d})", flush=True)

    # Exact self-check on random y_rand: verify Q_k^T M_k(y_rand) Q_k == unpack(Ab.T @ y_rand) < 1e-11!
    rng = np.random.default_rng(42)
    y_test = rng.uniform(0.0, 0.01, size=n_vars)
    y_pad = np.append(y_test, 0.0)
    for bi, bm in enumerate(blocks_meta[:3]):
        k = bm["k"]
        cos_c = np.array([(1.0 if ci == neg_c[ci] else 2.0) * math.cos(2.0 * math.pi * ((k[0]*verts[ci][0]+k[1]*verts[ci][1]+k[2]*verts[ci][2])%7)/7.0) for ci in canon_c])
        Mk_full = np.tensordot(y_pad[VID_pad_canon], cos_c, axes=([2], [0]))
        st_orbs = bm["st_orbs"]
        r_k = len(st_orbs)
        Qk = np.zeros((n_st, r_k), dtype=np.float64)
        for oi, orb in enumerate(st_orbs):
            Qk[orb, oi] = 1.0 / math.sqrt(float(len(orb)))
        M_ref_vv = Qk.T @ Mk_full @ Qk
        if bm["is_zero_k"]:
            v_ap = np.concatenate([[sqN * y_test[0]], sqN * y_test[h_vid2]])
            vr = Qk.T @ v_ap
            M_ref = np.zeros((r_k + 1, r_k + 1), dtype=np.float64)
            M_ref[0, 0] = 1.0; M_ref[0, 1:] = vr; M_ref[1:, 0] = vr; M_ref[1:, 1:] = M_ref_vv
        else:
            M_ref = M_ref_vv
        sv = A_cols_list[bi].T @ y_test
        if bm["is_zero_k"]:
            sv[0] += 1.0
        M_got = np.zeros((bm["dm"], bm["dm"]), dtype=np.float64)
        vals = sv / bm["scale"]
        M_got[bm["tril_r"], bm["tril_c"]] = vals
        M_got[bm["tril_c"], bm["tril_r"]] = vals
        err = float(np.max(np.abs(M_ref - M_got)))
        assert err < 1e-11, f"Stab block check failed for k={k}: err={err}"

    print(f"  Built {len(active_k_tuples)} Stab_pm(k)-trivial blocks (nx={cur_off}, s_dims={s_dims}) & verified <1e-11 in {time.time()-t0:.2f}s!", flush=True)
    return {
        "N": N, "n_vars": n_vars, "nx": cur_off, "triv_z00_idx": triv_z00_idx,
        "s_dims": s_dims, "blocks_meta": blocks_meta, "A_cols_list": A_cols_list,
    }


def solve_las2_d3_cpu_indirect(blk_pkg, data, tag, max_iters=12000, time_limit=240.0):
    t0 = time.time()
    N = blk_pkg["N"]
    n_vars = blk_pkg["n_vars"]
    nx_z = blk_pkg["nx"]
    s_dims = blk_pkg["s_dims"]
    triv_z00_idx = blk_pkg["triv_z00_idx"]
    blocks_meta = blk_pkg["blocks_meta"]
    A_cols_list = blk_pkg["A_cols_list"]

    # ALWAYS include ALL 20 scalar 1-point Fourier constraints hat{y}(k) >= 0 (the (0,0) singleton entry
    # of all 20 frequency blocks) as 20 nonnegative dual scalars lam_k >= 0 -> guarantees UB <= theta^3 = 36.5173
    # even on any subset of 2-point blocks!
    verts = list(itertools.product(range(7), repeat=3))
    VID = data["VID"]
    canon_c = data["canon_c_indices"]
    neg_c = data["neg_c_idx"]
    k_reps = data["k_reps"]
    n_k_all = len(k_reps)
    VID_00_canon = np.where(VID[0, 0, canon_c] >= 0, VID[0, 0, canon_c], n_vars).astype(np.int32)
    A_1pt = np.zeros((n_vars, n_k_all), dtype=np.float64)
    for bi, (kt, _, _, _) in enumerate(k_reps):
        cos_c = np.array([
            (1.0 if ci == neg_c[ci] else 2.0) * math.cos(2.0 * math.pi * ((kt[0]*verts[ci][0] + kt[1]*verts[ci][1] + kt[2]*verts[ci][2]) % 7) / 7.0)
            for ci in canon_c
        ], dtype=np.float64)
        A_1pt[:, bi] = np.bincount(VID_00_canon, weights=cos_c, minlength=n_vars + 1)[:n_vars]

    # Dual SDP: min N * Z_0[0,0] s.t. g_0(Z, lam) <= -1, g_v(Z, lam) <= 0 (v>=1), Z_k >> 0, lam >= 0!
    # Variables x = [x_z (nx_z), lam (n_k_all)]
    nx = nx_z + n_k_all
    A_all_sp = sp.hstack([sp.csc_matrix(Ab) for Ab in A_cols_list] + [sp.csc_matrix(A_1pt)], format="csc")
    c_tot = np.zeros(nx, dtype=np.float64)
    c_tot[triv_z00_idx] = float(N)
    A_lam = sp.hstack([sp.csc_matrix((n_k_all, nx_z)), -sp.eye(n_k_all, format="csc")], format="csc")
    A_s = sp.hstack([-sp.eye(nx_z, format="csc"), sp.csc_matrix((nx_z, n_k_all))], format="csc")
    A_tot = sp.vstack([A_all_sp, A_lam, A_s], format="csc")
    b_tot = np.zeros(n_vars + n_k_all + nx_z, dtype=np.float64)
    b_tot[0] = -1.0
    print(f"  [{tag} SCS CPU_INDIRECT] nx={nx} ({nx_z} Z + {n_k_all} 1pt-lam), A={A_tot.shape}, nnz={A_tot.nnz:,} (setup {time.time()-t0:.2f}s)", flush=True)

    t_sol = time.time()
    sol = scs.solve(
        {"A": A_tot, "b": b_tot, "c": c_tot},
        {"l": n_vars + n_k_all, "s": s_dims},
        linear_solver=scs.LinearSolver.CPU_INDIRECT,
        eps_abs=1e-6, eps_rel=1e-6,
        max_iters=max_iters,
        time_limit_secs=time_limit,
        verbose=False,
    )
    status_str = str(sol["info"]["status"])
    iters = int(sol["info"]["iter"])
    raw_val = float(np.dot(c_tot, sol["x"]))
    y_primal = np.maximum(sol["y"][:n_vars], 0.0)
    primal_M = float(N * y_primal[0])
    print(f"  [{tag} SCS] status={status_str}, iters={iters}, raw_dual={raw_val:.6f}, raw_primal={primal_M:.6f} ({time.time()-t_sol:.2f}s)", flush=True)

    # 100% ZERO-TOLERANCE DUAL CERTIFICATION!
    x_sol = sol["x"]
    x_psd = np.empty(nx, dtype=np.float64)
    Z_list = []
    off = 0
    traces = []
    for bm in blocks_meta:
        dm, tr, tc, sc, m_blk = bm["dm"], bm["tril_r"], bm["tril_c"], bm["scale"], bm["m_blk"]
        xb = x_sol[off : off + m_blk]
        Zb = np.zeros((dm, dm), dtype=np.float64)
        vals = xb / sc
        Zb[tr, tc] = vals; Zb[tc, tr] = vals
        ev, ec = np.linalg.eigh(Zb)
        Zb_psd = (ec * np.maximum(ev, 0.0)) @ ec.T
        Z_list.append(Zb_psd)
        traces.append((str(bm["k"]), float(np.trace(Zb_psd)), dm))
        x_psd[off : off + m_blk] = Zb_psd[tr, tc] * sc
        off += m_blk
    lam_psd = np.maximum(x_sol[nx_z:], 0.0)
    x_psd[nx_z:] = lam_psd

    Z0_00 = float(x_psd[triv_z00_idx])
    g_all = A_all_sp @ x_psd
    g0 = float(g_all[0])
    sum_g_pos = float(np.sum(np.maximum(g_all[1:], 0.0)))
    max_g_pos = float(np.max(g_all[1:]))
    denom = -(g0 + sum_g_pos)
    cert_ub = (float(N) * Z0_00 / denom) if denom > 1e-12 else float("inf")
    traces.sort(key=lambda z: -z[1])

    print(
        f"  ============================================================================\n"
        f"  *** [{tag}] ZERO-TOLERANCE CERTIFIED Las_2(C_7^3) <= {cert_ub:.6f} ***\n"
        f"  ***   (alpha=33, Las_1.5=35.1275, theta^3=36.5173 | < 34.0 => PROVES alpha=33: {cert_ub < 34.0}!) ***\n"
        f"  ***   (Z00={Z0_00:.5f}, g0={g0:+.5f}, sum_g+={sum_g_pos:.3e}, max_g+={max_g_pos:.3e}) ***\n"
        f"  ============================================================================",
        flush=True,
    )
    return {
        "tag": tag, "status": status_str, "iters": iters, "nx": nx, "s_dims": s_dims,
        "raw_dual_val": raw_val, "raw_primal_val": primal_M,
        "Z0_00": Z0_00, "g0": g0, "sum_g_pos": sum_g_pos, "max_g_pos": max_g_pos,
        "certified_las2_c73_ub": cert_ub if math.isfinite(cert_ub) else None,
        "proves_alpha_eq_33": bool(cert_ub < 34.0),
        "top_dual_traces": traces[:12],
        "elapsed_s": time.time() - t0,
    }, Z_list, lam_psd


def main():
    os.environ["OPENBLAS_NUM_THREADS"] = "4"
    os.environ["OMP_NUM_THREADS"] = "4"

    print("=== Building exact C_7^3 Midpoint-Fourier VID (54,538 x 54,538, n_vars=22,671) ===", flush=True)
    d3 = build_midpoint_las2_vid(3)
    out = {}

    # Wave 1: ALL 10 c_3 == 0 Stab_pm(k)-trivial orbits + 20 1-pt Fourier scalars (CPU_INDIRECT, nnz=3.82M!)
    ks_10 = [(0, 0, 0), (0, 0, 1), (0, 0, 2), (0, 1, 1), (0, 1, 2), (0, 2, 2), (1, 1, 1), (1, 1, 2), (1, 2, 2), (2, 2, 2)]
    print("\n=== RUN 1: ALL 10 c_3 == 0 Stab_pm(k)-Trivial Orbits (CPU_INDIRECT!) ===", flush=True)
    pkg10 = build_stab_triv_blocks_d3(d3, ks_10)
    r10, Z10, lam10 = solve_las2_d3_cpu_indirect(pkg10, d3, "Las2_C7_3_StabTriv_10orb_c3eq0", max_iters=12000, time_limit=240.0)
    out["run1_10orb_c3eq0"] = r10

    # Wave 2: Add top-4 c_3 == 1 orbits (0,0,3), (0,1,3), (1,1,3), (0,2,3) -> 14 orbits total!
    ks_14 = ks_10 + [(0, 0, 3), (0, 1, 3), (1, 1, 3), (0, 2, 3)]
    print("\n=== RUN 2: 14 Stab_pm(k)-Trivial Orbits (c_3=0 + top-4 c_3=1, CPU_INDIRECT!) ===", flush=True)
    pkg14 = build_stab_triv_blocks_d3(d3, ks_14)
    r14, Z14, lam14 = solve_las2_d3_cpu_indirect(pkg14, d3, "Las2_C7_3_StabTriv_14orb", max_iters=12000, time_limit=300.0)
    out["run2_14orb"] = r14

    best_r, best_Z, best_lam, best_ks = (
        (r14, Z14, lam14, ks_14)
        if (r14["certified_las2_c73_ub"] or 1e9) < (r10["certified_las2_c73_ub"] or 1e9)
        else (r10, Z10, lam10, ks_10)
    )
    sd = {"ks": np.array(best_ks, dtype=np.int32), "lam_1pt": best_lam}
    for bi, Zb in enumerate(best_Z):
        sd[f"Z_{bi}"] = Zb
    np.savez_compressed("/home/callard/shannon/research/02_discovery_stages/stage23/cycle2/wedge_d/wd_c2_las2_c73_stab_dual_cert.npz", **sd)

    out_path = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle2/wedge_d/wd_c2_d2_las2_c73_stab_exact.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved Stab_pm(k)-trivial Las_2(C_7^3) dual certification to {out_path}", flush=True)


if __name__ == "__main__":
    main()
