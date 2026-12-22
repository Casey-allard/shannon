#!/opt/homebrew/opt/python@3.15/bin/python3
"""Adversarial cutting-plane / inner-approximation discovery of genuine
3D integral 2-point facets of P_2(C_7^3) separating d=5,6,7,8 pure-2pt+P2 pseudo-moments!
"""
from __future__ import annotations

import itertools
import json
import math
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import explore_3d as e3  # noqa: E402

SA_BIN = HERE / "sa_c7_3"


def extract_real_3d_slices(pts_list: list[tuple[str, list[tuple[int, ...]]]], q: int = 7) -> np.ndarray:
    """Extract ALL exact 3D transverse-cube slices F_{S,a}(t) from real C_7^d codes."""
    seen: set[tuple[int, ...]] = set()
    # Precompute pair_orb for C_7^3
    pts3 = list(itertools.product(range(q), repeat=3))
    p3_map = {v: i for i, v in enumerate(pts3)}
    N3 = q ** 3
    pair_orb = np.full((N3, N3), -1, dtype=np.int8)
    orb_map = e3.ORB7_3_MAP if q == 7 else e3.ORB5_3_MAP
    n_orb = len(e3.ORB7_3_COORDS) if q == 7 else len(e3.ORB5_3_COORDS)
    for i, u in enumerate(pts3):
        for j, v in enumerate(pts3):
            dv = ((v[0] - u[0]) % q, (v[1] - u[1]) % q, (v[2] - u[2]) % q)
            oi = orb_map.get(dv)
            if oi is not None:
                pair_orb[i, j] = oi

    for nm, pts in pts_list:
        arr = np.asarray(pts, dtype=np.int32)
        d = arr.shape[1]
        if d == 3:
            sel = [p3_map[tuple(p)] for p in pts]
            vec = [0] * n_orb
            for a in sel:
                for b in sel:
                    oi = int(pair_orb[a, b])
                    assert oi >= 0
                    vec[oi] += 1
            seen.add(tuple(vec))
            continue
        x = np.zeros((q,) * d, dtype=np.int32)
        x[tuple(arr.T)] = 1
        # Sample transverse basepoints a (or all for d=4,5)
        for trip in itertools.combinations(range(d), 3):
            # Sum over {0,1} along all non-trip axes
            F = x
            for ax in range(d):
                if ax not in trip:
                    F = F + np.roll(F, shift=1, axis=ax)
            assert int(F.max()) <= 1
            other_axes = [ax for ax in range(d) if ax not in trip]
            # Move trip axes to front
            perm = list(trip) + other_axes
            Fp = np.transpose(F, perm).reshape(q, q, q, -1)
            n_sl = Fp.shape[3]
            if n_sl > 343:
                step = max(1, n_sl // 250)
                idx_sl = range(0, n_sl, step)
            else:
                idx_sl = range(n_sl)
            for si in idx_sl:
                nz = np.argwhere(Fp[:, :, :, si] == 1)
                if len(nz) == 0:
                    seen.add((0,) * n_orb)
                    continue
                sel = [p3_map[(int(r[0]), int(r[1]), int(r[2]))] for r in nz]
                vec = [0] * n_orb
                for a in sel:
                    row = pair_orb[a]
                    for b in sel:
                        oi = int(row[b])
                        assert oi >= 0
                        vec[oi] += 1
                seen.add(tuple(vec))
        print(f"  Extracted 3D slices through {nm}: total unique={len(seen)}", flush=True)
    return np.array(sorted(seen), dtype=np.int64)


def call_sa(a_n: np.ndarray, restarts: int = 80, steps: int = 25000, seed: int = 1) -> tuple[float, list[tuple[int, ...]]]:
    inp = " ".join(f"{x:.15g}" for x in a_n) + "\n"
    proc = subprocess.run(
        [str(SA_BIN), str(restarts), str(steps), str(seed)],
        input=inp, text=True, capture_output=True, check=True,
    )
    lines = proc.stdout.strip().splitlines()
    best_val = float(lines[0].split()[1])
    vecs = []
    for ln in lines[1:]:
        parts = ln.split()
        vecs.append(tuple(int(x) for x in parts[2:]))
    return best_val, vecs


def min_l1_to_conv(d: int, rho: float, V7: np.ndarray, V3_samp: np.ndarray, samp_int: np.ndarray, use_1d: bool = True):
    ok, _, sysd = e3.solve_pure_2pt(d, rho, V7, use_1d=use_1d, use_2d=True, obj_mode="feas")
    if not ok:
        return None
    no = len(sysd["orbs"])
    K2 = len(V7)
    K3 = len(V3_samp)
    m3 = 17
    A_ub = np.vstack([sysd["A_ub"], sysd["A1_ub"]]) if use_1d else sysd["A_ub"]
    b_ub = np.concatenate([sysd["b_ub"], sysd["b1_ub"]]) if use_1d else sysd["b_ub"]
    A_eq = np.vstack([
        np.hstack([sysd["A_eq"], np.zeros((sysd["A_eq"].shape[0], K2 + K3 + 2 * m3))]),
        np.hstack([sysd["E2d"], -V7.T, np.zeros((8, K3 + 2 * m3))]),
        np.hstack([np.zeros((1, no)), np.ones((1, K2)), np.zeros((1, K3 + 2 * m3))]),
        np.hstack([sysd["E3d"], np.zeros((m3, K2)), -V3_samp.T, np.eye(m3), -np.eye(m3)]),
        np.hstack([np.zeros((1, no + K2)), np.ones((1, K3)), np.zeros((1, 2 * m3))]),
    ])
    b_eq = np.concatenate([sysd["b_eq"], np.zeros(8), [1.0], np.zeros(m3), [1.0]])
    A_ub_e = np.hstack([A_ub, np.zeros((A_ub.shape[0], K2 + K3 + 2 * m3))])
    c_obj = np.concatenate([np.zeros(no + K2 + K3), np.ones(2 * m3)])
    bounds = [(0.0, 1.0)] * no + [(0.0, None)] * (K2 + K3 + 2 * m3)
    r = linprog(c_obj, A_ub=A_ub_e, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=bounds, method="highs")
    assert r.success, r.message
    eq_st = sysd["A_eq"].shape[0] + 8 + 1
    a_e = -np.asarray(r.eqlin.marginals[eq_st : eq_st + m3], dtype=float)
    a_n = a_e / (343.0 * e3.ORB7_3_MULT)
    sc = float(np.max(np.abs(a_n)))
    if sc < 1e-15:
        return 0.0, np.zeros(17), 0.0, 0.0, np.zeros(17)
    a_n /= sc
    b_n = float(np.max(samp_int @ a_n))
    n_opt = 343.0 * e3.ORB7_3_MULT * (sysd["E3d"] @ r.x[:no])
    return float(r.fun), a_n, b_n, float(n_opt @ a_n), n_opt


def main():
    t0 = time.perf_counter()
    _, V7, _ = e3.c3.enum_p2_c7sq()

    # 1. Seed with real 3D slices of ALL real codes + random sample!
    print("=== 1. Extracting ALL real 3D slices from C_7^d witnesses ===", flush=True)
    codes = [
        ("C7_d3_M33", e3.c3.load_code_pts(e3.SEED_M33)),
        ("d4_M108", e3.c3.load_code_pts(e3.SEEDS1 / "d4_M108.txt")),
        ("d5_M367", e3.c3.load_code_pts(e3.SEEDS1 / "d5_M367.txt")),
        ("d6_M1118", e3.c3.load_code_pts(e3.SEEDS1 / "d6_M1118.txt")),
        ("d6_M1120", e3.c3.load_code_pts(e3.SEEDS2 / "d6_M1120.json")),
        ("d7_M3686", e3.c3.load_code_pts(e3.SEEDS1 / "d7_M3686.txt")),
        ("d8_M12143", e3.c3.load_code_pts(e3.SEEDS1 / "d8_M12143.txt")),
    ]
    real_sl = extract_real_3d_slices(codes, 7)
    samp_rand, by_sz = e3.sample_c7_3_is(n_random=2000, seed=7)
    seen = {tuple(int(x) for x in row) for row in real_sl}
    for row in samp_rand:
        seen.add(tuple(int(x) for x in row))
    # Also seed with max-|I| and basic single-orbit directions via SA
    init_dirs = [np.array([1.0] + [0.0]*16)]
    for oi in range(1, 17):
        v = np.zeros(17); v[oi] = 1.0; init_dirs.append(v)
        v2 = np.zeros(17); v2[oi] = -1.0; v2[0] = 5.0; init_dirs.append(v2)
    for idx, dvec in enumerate(init_dirs):
        _, vecs = call_sa(dvec, restarts=15, steps=8000, seed=100 + idx)
        for v in vecs:
            seen.add(v)
    print(f"Initial pool: {len(seen)} unique exact C_7^3 2pt vectors (max |I|={max(v[0] for v in seen)})", flush=True)

    # 2. Adversarial cutting-plane loop for d=6 @ vartheta!
    for target_d, target_rho in [(6, e3.TH7), (7, e3.TH7)]:
        print(f"\n=== 2. Adversarial Separation Loop: d={target_d}, rho={target_rho:.6f} ===", flush=True)
        for it in range(1, 45):
            samp_int = np.array(sorted(seen), dtype=np.int64)
            V3 = samp_int / (343.0 * e3.ORB7_3_MULT[None, :])
            dist, a_n, b_n, pval, n_opt = min_l1_to_conv(target_d, target_rho, V7, V3, samp_int)
            if dist < 1e-8:
                print(f"  [it {it:2d}] CLOSED! dist={dist:.3e} (pool={len(seen)}) — pseudo-moment IS inside conv(IS(C_7^3))!", flush=True)
                break
            sa_best, vecs = call_sa(a_n, restarts=60, steps=25000, seed=1000 * target_d + it)
            n_new = 0
            for v in vecs:
                if v not in seen:
                    seen.add(v)
                    n_new += 1
            print(
                f"  [it {it:2d}] pool={len(seen):5d}  L1_dist={dist:.5e}  samp_max={b_n:+.4f}  "
                f"sa_best={sa_best:+.4f}  pseudo={pval:+.4f}  gap(p-sa)={pval - sa_best:+.4f}  new={n_new}",
                flush=True,
            )
            if sa_best < pval - 1e-3 and it >= 3:
                # Hit with MUCH harder SA before believing!
                sa_hard, vecs_h = call_sa(a_n, restarts=250, steps=60000, seed=99000 + it)
                n_new_h = 0
                for v in vecs_h:
                    if v not in seen:
                        seen.add(v)
                        n_new_h += 1
                print(f"    -> HARD SA (250x60k): sa_hard={sa_hard:+.4f}  gap={pval - sa_hard:+.4f}  new={n_new_h}", flush=True)
                if sa_hard < pval - 1e-3:
                    print(f"    *** CANDIDATE GENUINE 3D INTEGRAL FACET FOUND AT d={target_d}! ***")
                    print(f"    a_n ({e3.ORB7_3_NAMES}) = {np.round(a_n, 5).tolist()}")
                    print(f"    sa_hard = {sa_hard:.6f}, pseudo = {pval:.6f}, n_opt = {np.round(n_opt, 3).tolist()}")
                    # Save candidate + current pool
                    np.savez_compressed(HERE / f"cand_d{target_d}.npz", samp=np.array(sorted(seen), dtype=np.int64), a_n=a_n, sa_hard=sa_hard, pval=pval, n_opt=n_opt)
                    break

    # Save enriched pool
    np.savez_compressed(HERE / "c7_3_pool.npz", samp=np.array(sorted(seen), dtype=np.int64))
    print(f"\nDone in {time.perf_counter()-t0:.1f}s. Final pool={len(seen)}", flush=True)


if __name__ == "__main__":
    main()
