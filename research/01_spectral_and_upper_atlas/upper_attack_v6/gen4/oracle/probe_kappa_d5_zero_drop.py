#!/usr/bin/env python3
"""
Gen 4 Phase B — Surgical Zero-Drop Test with d(W) >= 5 (No Weight <= 4 Dual Vectors!)
Since any dual vector of Hamming weight <= 4 in W forces theta(G_U) <= 0.876840 * th^n < th^n
(by Theorem S3!), maximizing |Z(W)| blindly falls into the d(W) <= 4 trap!
Here we sample truly pure-kernel (3-color) subspaces W <= F_7^n with STRICT d(W) >= 5 at:
  - (11, 3, k=8, kappa = 0.2727)
  - (10, 3, k=7, kappa = 0.3000)
and also test (11, 3) built from 3 overlapping U_5 rows with d(W) >= 5,
checking the EXACT primal zero-drop LP on {0} U Z(W)!
"""
from __future__ import annotations

import itertools
import json
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import probe_kappa_lin_star as ks
sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen3/oracle")
import probe_spectrum_g3_s1 as s1


def sample_pk_d5(n: int, r: int, n_want: int, seed: int) -> list:
    k = n - r
    rng = np.random.default_rng(seed)
    lines_r = np.array(
        [c for c in itertools.product(range(7), repeat=r)
         if any(v != 0 for v in c) and next(v for v in c if v != 0) == 1],
        dtype=np.int64,
    )
    # Row-by-row sampling enforcing BOTH 3-color pure-kernel AND Hamming weight >= 5 on ALL 57 lines!
    lines_by_d = {}
    for d_sub in range(1, r + 1):
        ls = np.array(
            [c for c in itertools.product(range(7), repeat=d_sub)
             if any(v != 0 for v in c) and next(v for v in c if v != 0) == 1],
            dtype=np.int64,
        )
        if d_sub > 1:
            ls = ls[ls[:, -1] != 0]
        lines_by_d[d_sub] = ls

    def check_d5_3color(P_sub: np.ndarray, d_sub: int) -> bool:
        ls = lines_by_d[d_sub]
        prod = (ls @ P_sub) % 7
        full = np.hstack([ls, prod])
        wt = np.sum(full != 0, axis=1)
        if np.any(wt < 5):
            return False
        has16 = np.any((full == 1) | (full == 6), axis=1)
        has25 = np.any((full == 2) | (full == 5), axis=1)
        has34 = np.any((full == 3) | (full == 4), axis=1)
        return bool(np.all(has16 & has25 & has34))

    found = []
    seen = set()
    trials = 0
    while len(found) < n_want and trials < 25000:
        trials += 1
        P = np.zeros((r, k), dtype=np.int64)
        ok = True
        for d_sub in range(1, r + 1):
            rok = False
            lim = 120 if d_sub == r else 40
            for _ in range(lim):
                P[d_sub - 1] = rng.integers(0, 7, size=k, dtype=np.int64)
                if check_d5_3color(P[:d_sub], d_sub):
                    rok = True
                    break
            if not rok:
                ok = False
                break
        if ok and s1.is_nondegenerate_P(P):
            key = P.tobytes()
            if key not in seen:
                seen.add(key)
                found.append(P.copy())
    return found


def main() -> None:
    t0 = time.perf_counter()
    results = []
    for n, r, n_want, mk, sd in [
        (10, 3, 18, 12000, 901),
        (11, 3, 12, 3500, 902),
    ]:
        k = n - r
        kappa = r / n
        cands = sample_pk_d5(n, r, n_want, sd)
        print(f"\n=== d(W) >= 5 Pure-Kernel Zero-Drop Hunt: (n={n}, r={r}, k={k}, kappa={kappa:.4f}), found={len(cands)} ===")
        tested = []
        sat_wit = None
        for idx, P in enumerate(cands):
            res = ks.test_primal_zero_drop(P, max_keep_half=mk)
            tested.append(res)
            if res["zero_drop"]:
                sat_wit = res
                print(
                    f"  !!! EXACT ZERO DROP AT ({n},{r}) kappa={kappa:.4f} (d(W)>=5) !!! "
                    f"ratio={res['ratio']:.10f}, eq_err={res['max_eq_err']:.2e}, "
                    f"deg={res['deg']}, |Z|={res['total_Z']}, nnz={res['nnz_Z_pairs']}, P={res['P']}"
                )
                break
            else:
                print(
                    f"  [{idx:2d}] deg={res['deg']:3d}, |Z|={res['total_Z']:6d} (used={res.get('z_half_used',0)}): "
                    f"{res['status']} ({res['elapsed_s']:.2f}s)"
                )
        results.append({
            "n": n, "r": r, "k": k, "kappa": round(kappa, 6),
            "n_tested": len(tested),
            "zero_drop_witness": sat_wit,
            "tested": tested,
        })

    out_path = Path(__file__).with_name("probe_kappa_d5_zero_drop_results.json")
    out_path.write_text(json.dumps({"elapsed_s": time.perf_counter() - t0, "results": results}, indent=2))
    print(f"\nSaved d(W)>=5 zero-drop hunt to {out_path} in {time.perf_counter() - t0:.2f}s")


if __name__ == "__main__":
    main()
