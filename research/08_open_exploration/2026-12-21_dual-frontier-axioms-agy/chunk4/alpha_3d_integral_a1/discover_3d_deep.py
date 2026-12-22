#!/opt/homebrew/opt/python@3.15/bin/python3
"""Deep adversarial inner-approximation check of P_2(C_7^3) against:
  - d=6 @ vartheta (pure-2pt+1D+P2 AND w3+w5+1D+P2)
  - d=7 @ vartheta (w3+w5+1D+P2)
  - d=5 @ 3.31734 (pure-2pt+1D+P2 AND w3+w5+1D+P2) + lower bound on rho_max(d=5)
  - d=6 @ 3.317 (if d=6 @ vartheta stays outside!)
Uses exact SA binary ./sa_c7_3 to keep growing the exact inner approximation pool.
"""
from __future__ import annotations

import subprocess
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import explore_3d as e3  # noqa: E402
import discover_3d as d3  # noqa: E402

SA_BIN = HERE / "sa_c7_3"


def build_w3w5_with_3d(d: int, rho: float, V7: np.ndarray, V3_samp: np.ndarray, use_1d: bool = True, use_2d: bool = True):
    orbs, orb_idx, A_eq_b, b_eq_b, A_ub_b, b_ub_b = e3.c3.build_w3w5_system(d, rho, eq_mode="none")
    no = len(orbs)
    cval = (rho ** d) / float(7 ** d)
    A_ub_list = list(A_ub_b)
    b_ub_list = list(b_ub_b)
    if use_1d:
        def ef_row(t: int) -> np.ndarray:
            row = np.zeros(no, dtype=float)
            for n1 in range(d):
                n0 = (d - 1) - n1
                wt = __import__("math").comb(d - 1, n1) * (2 ** (d - 1)) * cval
                cvec = [n0, n1, 0, 0]
                cvec[t] += 1
                row[orb_idx[tuple(cvec)]] += wt
            return row
        r1, r2, r3 = ef_row(0), ef_row(2), ef_row(3)
        A_ub_list += [
            -(r1 - 2.0 * r2 + r3),
            -(2.0 * r1 - r2 - 4.0 * r3),
            (2.0 * r1 - r2 - r3),
            (r1 - r2 - r3),
        ]
        b_ub_list += [0.0, 0.0, 3.0 / 7.0, 1.0 / 7.0]
    A_ub = np.array(A_ub_list, dtype=np.float64)
    b_ub = np.array(b_ub_list, dtype=np.float64)

    E2d = e3.c3.build_e2d_rows_orbs(d, orb_idx, rho)
    E3d = np.zeros((17, no), dtype=np.float64)
    import math
    for oi, (a, b, cc) in enumerate(e3.ORB7_3_COORDS):
        for n1 in range(d - 2):
            n0 = (d - 3) - n1
            wt = math.comb(d - 3, n1) * (2 ** (d - 3)) * cval
            cnt = [n0, n1, 0, 0]
            cnt[a] += 1
            cnt[b] += 1
            cnt[cc] += 1
            E3d[oi, orb_idx[tuple(cnt)]] += wt

    K2 = len(V7) if use_2d else 0
    K3 = len(V3_samp)
    m3 = 17
    eq_parts = [np.hstack([A_eq_b, np.zeros((A_eq_b.shape[0], K2 + K3 + 2 * m3))])]
    beq_parts = [b_eq_b]
    if use_2d:
        eq_parts.append(np.hstack([E2d, -V7.T, np.zeros((8, K3 + 2 * m3))]))
        eq_parts.append(np.hstack([np.zeros((1, no)), np.ones((1, K2)), np.zeros((1, K3 + 2 * m3))]))
        beq_parts.extend([np.zeros(8), np.array([1.0])])
    eq_st = sum(len(x) for x in beq_parts)
    eq_parts.append(np.hstack([E3d, np.zeros((m3, K2)), -V3_samp.T, np.eye(m3), -np.eye(m3)]))
    eq_parts.append(np.hstack([np.zeros((1, no + K2)), np.ones((1, K3)), np.zeros((1, 2 * m3))]))
    beq_parts.extend([np.zeros(m3), np.array([1.0])])

    A_eq = np.vstack(eq_parts)
    b_eq = np.concatenate(beq_parts)
    A_ub_e = np.hstack([A_ub, np.zeros((A_ub.shape[0], K2 + K3 + 2 * m3))])
    c_obj = np.concatenate([np.zeros(no + K2 + K3), np.ones(2 * m3)])
    bounds = [(0.0, 1.0)] * no + [(0.0, None)] * (K2 + K3 + 2 * m3)
    return A_eq, b_eq, A_ub_e, b_ub, c_obj, bounds, eq_st, E3d, no


def min_l1_mode(mode: str, d: int, rho: float, V7: np.ndarray, samp_int: np.ndarray):
    V3 = samp_int / (343.0 * e3.ORB7_3_MULT[None, :])
    if mode == "pure":
        return d3.min_l1_to_conv(d, rho, V7, V3, samp_int, use_1d=True)
    A_eq, b_eq, A_ub_e, b_ub, c_obj, bounds, eq_st, E3d, no = build_w3w5_with_3d(d, rho, V7, V3, use_1d=True, use_2d=True)
    r = linprog(c_obj, A_ub=A_ub_e, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=bounds, method="highs")
    assert r.success, r.message
    m3 = 17
    a_e = -np.asarray(r.eqlin.marginals[eq_st : eq_st + m3], dtype=float)
    a_n = a_e / (343.0 * e3.ORB7_3_MULT)
    sc = float(np.max(np.abs(a_n)))
    if sc < 1e-15:
        return 0.0, np.zeros(17), 0.0, 0.0, np.zeros(17)
    a_n /= sc
    b_n = float(np.max(samp_int @ a_n))
    n_opt = 343.0 * e3.ORB7_3_MULT * (E3d @ r.x[:no])
    return float(r.fun), a_n, b_n, float(n_opt @ a_n), n_opt


def run_loop(seen: set[tuple[int, ...]], mode: str, d: int, rho: float, V7: np.ndarray, max_it: int = 45, tag: str = ""):
    print(f"\n=== LOOP [{tag}] mode={mode} d={d} rho={rho:.6f} (pool={len(seen)}) ===", flush=True)
    last_info = None
    for it in range(1, max_it + 1):
        samp_int = np.array(sorted(seen), dtype=np.int64)
        res = min_l1_mode(mode, d, rho, V7, samp_int)
        if res is None:
            print(f"  [it {it:2d}] BASE INFEASIBLE!", flush=True)
            return None
        dist, a_n, b_n, pval, n_opt = res
        last_info = (dist, a_n, b_n, pval, n_opt)
        if dist < 1e-8:
            print(f"  [it {it:2d}] CLOSED! dist={dist:.3e} (pool={len(seen)}) -> PROVED IN P_2(C_7^3)!", flush=True)
            return ("CLOSED", dist, a_n, b_n, pval, n_opt)
        # Run SA to try to beat pseudo-moment value pval
        best_sa, vecs = d3.call_sa(a_n, restarts=80, steps=30000, seed=50000 + 100 * d + it)
        n_new = sum(1 for v in vecs if v not in seen)
        for v in vecs:
            seen.add(v)
        print(
            f"  [it {it:2d}] pool={len(seen):5d}  L1={dist:.5e}  samp={b_n:+.5f}  "
            f"sa={best_sa:+.5f}  pseudo={pval:+.5f}  p-sa={pval-best_sa:+.5f}  new={n_new}",
            flush=True,
        )
        if best_sa < pval - 1e-5:
            # Hard multi-seed SA blitz!
            all_best = best_sa
            n_new_h = 0
            for sd in (1, 2, 3, 4):
                bs, vh = d3.call_sa(a_n, restarts=200, steps=50000, seed=770000 + 1000 * it + sd)
                all_best = max(all_best, bs)
                for v in vh:
                    if v not in seen:
                        seen.add(v)
                        n_new_h += 1
            print(f"    -> BLITZ SA (800x50k): best={all_best:+.5f}  p-best={pval-all_best:+.5f}  new={n_new_h}", flush=True)
            if all_best < pval - 1e-5 and n_new_h == 0:
                print(f"    *** STABLE GAP! Stopping to inspect candidate facet! ***", flush=True)
                print(f"    a_n ({e3.ORB7_3_NAMES}) = {np.round(a_n, 6).tolist()}", flush=True)
                print(f"    best_sa={all_best:.6f}, pseudo={pval:.6f}, n_opt={np.round(n_opt, 3).tolist()}", flush=True)
                return ("GAP", dist, a_n, all_best, pval, n_opt)
            if all_best < pval - 1e-5:
                # Re-check LP immediately with new vectors
                continue
    return ("MAX_IT", *last_info)


def main():
    t0 = time.perf_counter()
    _, V7, _ = e3.c3.enum_p2_c7sq()
    pool = np.load(HERE / "c7_3_pool.npz")["samp"]
    seen = {tuple(int(x) for x in r) for r in pool}
    print(f"Loaded pool: {len(seen)} unique exact C_7^3 2pt vectors", flush=True)

    # 1. Check d=7 w3+w5 @ vartheta first (quick!)
    run_loop(seen, "w3w5", 7, e3.TH7, V7, max_it=15, tag="d7_w3w5_th")

    # 2. Deep check d=6 pure-2pt @ vartheta!
    out_d6_p = run_loop(seen, "pure", 6, e3.TH7, V7, max_it=45, tag="d6_pure_th")

    # 3. Deep check d=6 w3+w5 @ vartheta!
    out_d6_w = run_loop(seen, "w3w5", 6, e3.TH7, V7, max_it=45, tag="d6_w3w5_th")

    # 4. Also check d=5 @ 3.31734 (just below P_2 rho_max) to see huge 3D gap!
    out_d5_p = run_loop(seen, "pure", 5, 3.3173, V7, max_it=20, tag="d5_pure_33173")

    # 5. Also check d=5 @ 3.310 and 3.300 (quick diagnostic against inner pool!)
    samp_int = np.array(sorted(seen), dtype=np.int64)
    V3 = samp_int / (343.0 * e3.ORB7_3_MULT[None, :])
    for rval in (3.315, 3.310, 3.305, 3.300, 3.290, 3.280):
        res = d3.min_l1_to_conv(5, rval, V7, V3, samp_int, use_1d=True)
        print(f"  [d=5 inner-pool check] rho={rval:.3f}: L1_dist={res[0]:.5e}", flush=True)

    np.savez_compressed(HERE / "c7_3_pool_v2.npz", samp=np.array(sorted(seen), dtype=np.int64))
    print(f"\nSaved c7_3_pool_v2.npz ({len(seen)} vecs) in {time.perf_counter()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
