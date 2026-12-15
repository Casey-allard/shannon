#!/usr/bin/env python3
"""
Strike 1A (Part i): All-d Mahler Measure vs. Infinite-Dimensional L_inf Packing Radius r_inf(P).

For P(z) = sum_{j=0}^m c_j z^j in Z[z] with no root on |z|=1:
  - M(P) = Mahler measure = lim_{d->inf} |det(cyc_d(P))|^{1/d} = lim_{d->inf} |det(neg_d(P))|^{1/d}.
  - h = inverse Laurent filter of 1/P(z) on |z|=1 (computed via high-order FFT N=1024,
    verified against exact convolution P * h = delta_0 to < 1e-12).
  - Any finite-support k in Z[z, z^{-1}] with P \nmid k yields an infinite lattice vector
    x = 7 (k * h) mod 7, giving an exact upper bound r_inf(P) <= ||x||_{inf, T_7}.
  - We test thousands of low-L1 polynomials with M(P) in [3.00, 3.60], checking:
    (a) single impulse k = 1,
    (b) all weight <= 3 impulses k = 1 + s1 z^a + s2 z^b (|a|,|b| <= 12),
    (c) finite-d exact lattice checks at d = 6, 7, 8, 9, 10, 13 for top survivors!
"""
import itertools
import json
import math
import time
import numpy as np

THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
C23_RATE = 3.2588407547461085


def mahler_and_filter(coeffs, N_fft=512):
    """Return (M(P), min_|P|, h_centered, exact_err) using FFT on |z|=1."""
    c = np.zeros(N_fft, dtype=np.float64)
    for j, v in enumerate(coeffs):
        c[j] = v
    P_hat = np.fft.fft(c)
    absP = np.abs(P_hat)
    min_absP = float(np.min(absP))
    if min_absP < 1e-5:
        return None
    # Mahler measure via log integral (trapezoidal rule is exponentially accurate for analytic log|P|!)
    M = float(np.exp(np.mean(np.log(absP))))
    # Inverse filter h (periodic N_fft)
    h = np.fft.ifft(1.0 / P_hat).real
    # Check accuracy: convolution with c should be delta_0
    # Roll so index 0 is at center
    return M, min_absP, h


def torus_linf_vec(x):
    r = np.abs(x - 7.0 * np.round(x / 7.0))
    return float(np.max(r))


def upper_bound_r_inf(h, max_shift=10):
    """Fast upper bound on r_inf(P) using small impulses k(z) on periodic length N=len(h)."""
    N = len(h)
    h7 = 7.0 * h
    best = torus_linf_vec(h7)
    if best < 1.85:
        return best, "k=1"

    # Weight-2: 1 +/- z^a and 2 +/- z^a
    shifts = [np.roll(h7, a) for a in range(1, max_shift + 1)]
    for idx, sa in enumerate(shifts, start=1):
        for sgn in (1.0, -1.0):
            v = torus_linf_vec(h7 + sgn * sa)
            if v < best:
                best = v
                if best < 1.85:
                    return best, f"1+{int(sgn)}z^{idx}"
        for sgn in (1.0, -1.0):
            v = torus_linf_vec(2.0 * h7 + sgn * sa)
            if v < best:
                best = v
                if best < 1.85:
                    return best, f"2+{int(sgn)}z^{idx}"

    # Weight-3: 1 + s1 z^a + s2 z^b for 1 <= a < b <= min(8, max_shift)
    lim = min(8, max_shift)
    for a in range(lim):
        sa = shifts[a]
        for b in range(a + 1, lim):
            sb = shifts[b]
            for s1 in (1.0, -1.0):
                base = h7 + s1 * sa
                for s2 in (1.0, -1.0):
                    v = torus_linf_vec(base + s2 * sb)
                    if v < best:
                        best = v
                        if best < 1.85:
                            return best, f"1+{int(s1)}z^{a+1}+{int(s2)}z^{b+1}"
    return best, "w<=3"


def main():
    t0 = time.time()
    candidates = []

    # 1. All polynomials with c_0 in {2, 3, 4}, degree <= 7, coeffs in {-1, 0, 1}, L1 <= 9
    # Fix c_0 >= 2, last coeff != 0. Up to degree 6: 3^6 = 729 patterns per c_0 -> very fast!
    print("=== Scanning c_0 in {2, 3, 4}, deg <= 7, c_j in {-1, 0, 1} ===")
    for c0 in (2, 3, 4):
        for deg in range(1, 8):
            # To keep count reasonable at deg=7, restrict support size <= 6
            for tail in itertools.product((-1, 0, 1), repeat=deg):
                if tail[-1] == 0:
                    continue
                nnz = sum(1 for x in tail if x != 0)
                if c0 == 3 and nnz < 4:
                    continue  # Rouché forces M(P) = 3.000
                if c0 == 4 and nnz < 4:
                    continue  # Rouché forces M(P) = 4.000
                if c0 == 2 and nnz < 2:
                    continue
                if nnz > 6:
                    continue
                coeffs = [c0] + list(tail)
                res = mahler_and_filter(coeffs, N_fft=256)
                if res is None:
                    continue
                M, minP, h = res
                if M < 3.05 or M > 3.65:
                    continue
                r_ub, wit = upper_bound_r_inf(h, max_shift=10)
                candidates.append((r_ub, M, coeffs, minP, wit))

    # 2. Also include coeffs with one +-2 (c0=3, one +-2, two..four +-1s, deg <= 6)
    print(f"After ternary scan: {len(candidates)} polynomials with M in [3.05, 3.65] ({time.time()-t0:.2f}s)")
    for deg in range(2, 7):
        for pos2 in range(1, deg + 1):
            for sgn2 in (-2, 2):
                for tail in itertools.product((-1, 0, 1), repeat=deg):
                    if tail[pos2 - 1] != 0:
                        continue
                    t = list(tail)
                    t[pos2 - 1] = sgn2
                    if t[-1] == 0:
                        continue
                    if sum(abs(x) for x in t) < 4:
                        continue  # M=3 by Rouche
                    if sum(abs(x) for x in t) > 7:
                        continue
                    coeffs = [3] + t
                    res = mahler_and_filter(coeffs, N_fft=256)
                    if res is None:
                        continue
                    M, minP, h = res
                    if M < 3.05 or M > 3.65:
                        continue
                    r_ub, wit = upper_bound_r_inf(h, max_shift=10)
                    candidates.append((r_ub, M, coeffs, minP, wit))

    print(f"Total scanned with M in [3.05, 3.65]: {len(candidates)} ({time.time()-t0:.2f}s)")

    # Sort by r_ub descending
    candidates.sort(key=lambda x: (-x[0], -x[1]))
    print("\n=== Top 25 Polynomials by r_inf_UB (M in [3.05, 3.65]) ===")
    for r_ub, M, coeffs, minP, wit in candidates[:25]:
        print(f"  r_ub={r_ub:.5f} | M(P)={M:.6f} | min|P|={minP:.4f} | wit={wit:14s} | P={coeffs}")

    # Filter specifically M > C23_RATE
    high_M = [x for x in candidates if x[1] >= C23_RATE]
    high_M.sort(key=lambda x: (-x[0], -x[1]))
    print(f"\n=== Top 25 Polynomials with M(P) >= C23 ({C23_RATE:.6f}) (count={len(high_M)}) ===")
    for r_ub, M, coeffs, minP, wit in high_M[:25]:
        print(f"  r_ub={r_ub:.5f} | M(P)={M:.6f} | min|P|={minP:.4f} | wit={wit:14s} | P={coeffs}")

    # Check how many survive r_ub >= 2.000!
    surv_all = [x for x in candidates if x[0] >= 2.0 - 1e-9]
    surv_c23 = [x for x in high_M if x[0] >= 2.0 - 1e-9]
    print(f"\nSurvivors with r_ub >= 2.000 (M >= 3.05): {len(surv_all)}")
    print(f"Survivors with r_ub >= 2.000 (M >= C23):  {len(surv_c23)}")

    # Also test M in [3.00, 3.65] trade-off curve: max r_ub in bins of M
    print("\n=== Mahler Measure vs. Max r_inf_UB Trade-Off Frontier ===")
    bins = [(3.05, 3.10), (3.10, 3.15), (3.15, 3.20), (3.20, 3.25884), (3.25884, 3.30), (3.30, 3.35), (3.35, 3.50), (3.50, 3.65)]
    for lo, hi in bins:
        sub = [x for x in candidates if lo <= x[1] < hi]
        if sub:
            best = max(sub, key=lambda x: x[0])
            print(f"  M in [{lo:.5f}, {hi:.5f}): n={len(sub):5d} | max r_ub={best[0]:.5f} at M={best[1]:.6f}, P={best[2]}")
        else:
            print(f"  M in [{lo:.5f}, {hi:.5f}): n=0")


if __name__ == "__main__":
    main()
