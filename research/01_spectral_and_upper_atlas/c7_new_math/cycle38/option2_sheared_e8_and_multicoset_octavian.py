#!/home/callard/shannon/.venv/bin/python
"""Cycle 38 — Option 2 Track 3:
1. Exhaustive Exact Cyclotomic Z[zeta_{2k}] (r^k = +-1 mod D) Torus Lattice Search for k=6, 7, 8
   (Exact integer arithmetic check 7 * ||t*(1, r, ..., r^{k-1})||_inf >= 2*D, zero false positives!).
2. Bypassing the N=11 Octavian Similarity Parity Wall via Sparse Integer Shears B_0 + Delta B,
   Cayley-Dickson Block-Skew Matrices, & Index-2 Parity-Filtered 8D Superlattices.
"""

from __future__ import annotations

import itertools
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle37")
from option2_e8_icosian_hopf_packings import (  # noqa: E402
    WAVE25,
    exact_lambda_inf_lattice,
    lll_reduce,
    octonion_left_matrix,
)

OUT_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle38")


def prime_power_factors(n: int) -> list[tuple[int, int]]:
    facs = []
    d = 2
    x = n
    while d * d <= x:
        if x % d == 0:
            pa = 1
            while x % d == 0:
                x //= d
                pa *= d
            facs.append((d, pa))
        d += 1 if d == 2 else 2
    if x > 1:
        facs.append((x, x))
    return facs


def cyclotomic_roots_mod_D(D: int, k: int) -> list[int]:
    """Find all r in [2, D-2] with r^k === +-1 (mod D) via prime-power decomposition + CRT."""
    facs = prime_power_factors(D)
    roots_plus = [[]]
    roots_minus = [[]]

    for sign, acc in ((1, roots_plus), (-1, roots_minus)):
        # Collect solutions mod each prime power pa
        pp_sols = []
        ok = True
        for p, pa in facs:
            target = (sign % pa)
            xs = np.arange(pa, dtype=np.int64)
            # Modular power mod pa
            pows = np.ones(pa, dtype=np.int64)
            for _ in range(k):
                pows = (pows * xs) % pa
            sols = xs[pows == target].tolist()
            if not sols:
                ok = False
                break
            pp_sols.append((pa, sols))
        if not ok:
            continue
        # Combine via CRT
        cur_mod = 1
        cur_vals = [0]
        for pa, sols in pp_sols:
            inv = pow(cur_mod, -1, pa)
            nxt = []
            new_mod = cur_mod * pa
            for v in cur_vals:
                for s in sols:
                    k_mul = ((s - v) * inv) % pa
                    nxt.append((v + cur_mod * k_mul) % new_mod)
            cur_vals = nxt
            cur_mod = new_mod
        if sign == 1:
            roots_plus = cur_vals
        else:
            roots_minus = cur_vals

    all_r = sorted(set((roots_plus if isinstance(roots_plus[0], int) else []) + (roots_minus if isinstance(roots_minus[0], int) else [])))
    return [r for r in all_r if 2 <= r <= D - 2]


def exact_check_cyclic_lattice(D: int, r: int, k: int) -> tuple[bool, int]:
    """Exact integer verification of 7 * min_{1<=t<=D-1} max_j |t * r^j|_D >= 2 * D.
    Returns (safe, min_7_times_max_lee).
    """
    gen = [1]
    for _ in range(1, k):
        gen.append((gen[-1] * r) % D)
    gen_arr = np.array(gen, dtype=np.int64)
    thresh = (2 * D + 6) // 7  # smallest integer L such that 7*L >= 2*D!

    # Quick small-t & inverse-power filter: t=1 already has |gen[0]|=1 if gen[0]=1 -> wait: t in 1..200 never passes if gen[0]==1 unless t >= thresh!
    # Check small critical t around multiples of thresh! Wait: t=1 has coord 0 == 1 < thresh!
    # Wait: for t = 1, vector is (1, r, r^2, ...), so max_j |1*r^j|_D >= thresh as long as SOME r^j mod D has lee >= thresh!
    # Wait: t = 1 can have r^1 large, while if |t|_D < thresh AND |t*r|_D < thresh ...
    t_test = np.arange(1, min(65, D // 2 + 1), dtype=np.int64)
    vals_q = (t_test[:, None] * gen_arr[None, :]) % D
    lee_q = np.minimum(vals_q, D - vals_q)
    if int(np.min(np.max(lee_q, axis=1))) < thresh:
        return False, int(np.min(np.max(lee_q, axis=1))) * 7

    # Full chunked check over t = 1..(D // 2) (symmetry t <-> D-t holds exactly!)
    half_D = D // 2
    min_7l = 10 ** 12
    for start in range(1, half_D + 1, 2048):
        ts = np.arange(start, min(start + 2048, half_D + 1), dtype=np.int64)
        vals = (ts[:, None] * gen_arr[None, :]) % D
        lee = np.minimum(vals, D - vals)
        row_max = np.max(lee, axis=1)
        cur_min = int(np.min(row_max))
        if cur_min < thresh:
            return False, cur_min * 7
        if cur_min * 7 < min_7l:
            min_7l = cur_min * 7
    return True, min_7l


def run_cyclotomic_search() -> dict:
    ranges = [
        (6, 1050, 1360),
        (7, 3400, 4430),
        (8, 10500, 14677),
    ]
    summary = []
    for k, d_lo, d_hi in ranges:
        total_pairs = 0
        best_safe = None
        safe_examples = []
        wave25_thresh = WAVE25 ** k
        for D in range(d_lo, d_hi + 1):
            roots = cyclotomic_roots_mod_D(D, k)
            # Deduplicate inverse/negation orbits briefly via (r, (D-r))
            seen_r = set()
            for r in roots:
                if math.gcd(r, D) != 1:
                    continue
                r_inv = pow(r, -1, D)
                canon = min(r, D - r, r_inv, D - r_inv)
                if canon in seen_r:
                    continue
                seen_r.add(canon)
                total_pairs += 1
                ok, min_7l = exact_check_cyclic_lattice(D, r, k)
                if ok:
                    rate = D ** (1.0 / k)
                    entry = {
                        "D": D,
                        "r": r,
                        "r_pow_k_mod_D": pow(r, k, D),
                        "rate": rate,
                        "beats_wave25": bool(rate > WAVE25 + 1e-12),
                        "exact_min_lambda_inf": min_7l / (7.0 * D),
                    }
                    if best_safe is None or D > best_safe["D"]:
                        best_safe = entry
                    if D >= int(wave25_thresh) - 100 or len(safe_examples) < 5:
                        safe_examples.append(entry)
        row = {
            "k": k,
            "D_range": [d_lo, d_hi],
            "wave25_D_needed": wave25_thresh,
            "pairs_tested": total_pairs,
            "num_safe_found": len(safe_examples),
            "best_safe": best_safe,
            "safe_examples": safe_examples[-5:],
        }
        summary.append(row)
        print(
            f"[Cyclotomic k={k} D in [{d_lo},{d_hi}] (W25>{wave25_thresh:.1f})] "
            f"tested={total_pairs:6d} | best={best_safe['D'] if best_safe else None} "
            f"(rate={best_safe['rate']:.6f})" if best_safe else
            f"[Cyclotomic k={k} D in [{d_lo},{d_hi}]] tested={total_pairs:6d} | best=None"
        )
    return summary


def run_sheared_octavian_and_index2() -> dict:
    """Test sparse integer perturbations B_0 + Delta B around L_{[3,1,1,0]},
    Cayley-Dickson 4x4 skew-block matrices [[A, C], [-C^T, A^T]], and index-2 sublattices.
    """
    B0 = octonion_left_matrix(np.array([3, 1, 1, 0, 0, 0, 0, 0], dtype=np.float64)).astype(np.int64)
    assert int(round(abs(np.linalg.det(B0)))) == 14641
    rng = np.random.default_rng(3803)

    cands = []
    # 1. Sparse 1..4 entry +-1 perturbations of B0 (breaking denominator 11!)
    for trial in range(1500):
        B = B0.copy()
        n_mut = int(rng.integers(1, 5))
        for _ in range(n_mut):
            r = int(rng.integers(0, 8))
            c = int(rng.integers(0, 8))
            B[r, c] += int(rng.choice([-1, 1]))
        detB = int(round(abs(np.linalg.det(B))))
        if 11000 <= detB <= 14677:
            M = np.linalg.inv(B.astype(np.float64))
            R = lll_reduce(M)
            if float(np.min(np.max(np.abs(R), axis=0))) >= 2.0 / 7.0 - 1e-9:
                cands.append(("sparse_pert_B0", detB, B, M))

    # 2. Cayley-Dickson 4x4 block matrices [[A, C], [-C^T, A^T]] with integer entries in {-2..3}
    for trial in range(1500):
        A = np.diag(rng.integers(2, 4, size=4)) + rng.integers(-1, 2, size=(4, 4))
        C = rng.integers(-1, 2, size=(4, 4))
        B = np.block([[A, C], [-C.T, A.T]])
        detB = int(round(abs(np.linalg.det(B))))
        if 11000 <= detB <= 14677:
            M = np.linalg.inv(B.astype(np.float64))
            R = lll_reduce(M)
            if float(np.min(np.max(np.abs(R), axis=0))) >= 2.0 / 7.0 - 1e-9:
                cands.append(("cayley_dickson_4x4", detB, B, M))

    # 3. Index-2 sublattices of norm-12 / norm-11 matrices (det ~ 24000-29354 -> index 2 => D ~ 12000-14677!)
    # Take B_hi with det in [24000, 29354], form parity sublattice {u : p . u is even} -> basis B_hi^{-1} @ S_parity
    S_par = np.eye(8, dtype=np.float64)
    S_par[:, 0] = 2.0
    S_par[0, 1:] = 1.0  # det(S_par) == 2! Wait: column 0 is (2,0..0), col j>=1 is e_0 + e_j (even sum of coords 0 and j)!
    # Check: every col of S_par has even sum on {0..7}? Wait: set S_par = [[2,1,1,1,1,1,1,1],[0,1,0,..],...] -> sum of each col is even iff col j has even sum!
    # Specifically S_par[0, 0] = 2, and for j >= 1: S_par[j, j] = 1, S_par[0, j] = 1 (so col_sum = 2, even! And det = 2!).
    S_par = np.eye(8, dtype=np.float64)
    S_par[0, :] = 1.0
    S_par[0, 0] = 2.0
    assert abs(np.linalg.det(S_par) - 2.0) < 1e-12

    B12 = octonion_left_matrix(np.array([2, 2, 2, 0, 0, 0, 0, 0], dtype=np.float64)).astype(np.int64)
    for trial in range(1000):
        B = B12.copy() if trial % 2 == 0 else np.diag(rng.integers(3, 5, size=8)) + rng.integers(-1, 2, size=(8, 8))
        for _ in range(int(rng.integers(1, 4))):
            B[int(rng.integers(0, 8)), int(rng.integers(0, 8))] += int(rng.choice([-1, 1]))
        det_hi = int(round(abs(np.linalg.det(B))))
        if 23000 <= det_hi <= 29354:
            # Index-2 sublattice of B^{-1} Z^8 has determinant index D_eff = det_hi / 2!
            M_sub = np.linalg.inv(B.astype(np.float64)) @ S_par
            det_eff = det_hi / 2.0
            R = lll_reduce(M_sub)
            if float(np.min(np.max(np.abs(R), axis=0))) >= 2.0 / 7.0 - 1e-9:
                cands.append(("index2_sublattice", int(round(det_eff)), B, M_sub))

    # Exact Fincke-Pohst verification on top 30 LLL-passing candidates
    cands.sort(key=lambda x: -x[1])
    safe_list = []
    best_safe = None
    for src, det_eff, B, M in cands[:30]:
        cert = exact_lambda_inf_lattice(M, l_inf_cap=2.0 / 7.0 + 1e-4)
        if cert["safe_2_7"]:
            rate = det_eff ** (1.0 / 8.0)
            entry = {
                "source": src,
                "D_eff": det_eff,
                "rate": rate,
                "lambda_inf": cert["lambda_inf"],
                "beats_wave25": bool(rate > WAVE25 + 1e-12),
            }
            safe_list.append(entry)
            if best_safe is None or rate > best_safe["rate"]:
                best_safe = entry
            print(f"[Sheared 8D SAFE {src}] D={det_eff} rate={rate:.6f} lam_inf={cert['lambda_inf']:.6f}")

    return {
        "total_trials": 4000,
        "lll_passed": len(cands),
        "exact_verified_count": min(30, len(cands)),
        "safe_count": len(safe_list),
        "best_safe": best_safe,
        "safe_examples": safe_list[:10],
    }


def main():
    t0 = time.time()
    print("=== Cycle 38 Option 2 Track 3: Exhaustive Cyclotomic Z[zeta_{2k}] & Sheared 8D Packings ===")
    cyc_res = run_cyclotomic_search()
    sh_res = run_sheared_octavian_and_index2()
    print(f"[Sheared 8D Summary] LLL_passed={sh_res['lll_passed']} | safe={sh_res['safe_count']} | best={sh_res['best_safe']}")

    out = {
        "cycle": 38,
        "track": "Option 2 Track 3 — Exhaustive Cyclotomic Z[zeta_{2k}] & Sheared E8/Octavian Packings",
        "elapsed_s": time.time() - t0,
        "wave25_baseline": WAVE25,
        "cyclotomic_search": cyc_res,
        "sheared_8d_octavian": sh_res,
    }
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    p = OUT_DIR / "option2_sheared_e8_and_multicoset_octavian_results.json"
    p.write_text(json.dumps(out, indent=2))
    print(f"Saved {p} in {out['elapsed_s']:.2f}s")


if __name__ == "__main__":
    main()
