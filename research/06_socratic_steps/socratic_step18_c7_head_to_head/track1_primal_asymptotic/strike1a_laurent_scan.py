#!/usr/bin/env python3
"""
Strike 1A (Part i-b): Two-Sided Laurent Polynomials P(z) = sum_{j=0}^m c_j z^j
(allowing the dominant coefficient to sit ANYWHERE, e.g., c_mid = 3, 4, 5, or mixed +-2, +-3!)
Checking Mahler measure M(P) vs. infinite-dimensional L_inf packing radius r_inf(P).
"""
import itertools
import math
import time
import numpy as np

THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
C23_RATE = 3.2588407547461085


def torus_linf_vec(x):
    r = np.abs(x - 7.0 * np.round(x / 7.0))
    return float(np.max(r))


def check_poly(coeffs, N_fft=256):
    c = np.zeros(N_fft, dtype=np.float64)
    for j, v in enumerate(coeffs):
        c[j] = v
    P_hat = np.fft.fft(c)
    absP = np.abs(P_hat)
    min_absP = float(np.min(absP))
    if min_absP < 1e-4:
        return None
    M = float(np.exp(np.mean(np.log(absP))))
    if M < 3.05 or M > 3.65:
        return None
    h = np.fft.ifft(1.0 / P_hat).real
    h7 = 7.0 * h
    best = torus_linf_vec(h7)
    wit = "k=1"
    if best < 1.90:
        return best, M, min_absP, wit
    # Test weight-2 and weight-3 shifts
    shifts = [np.roll(h7, a) for a in range(1, 10)]
    for idx, sa in enumerate(shifts, start=1):
        for sgn in (1.0, -1.0):
            v = torus_linf_vec(h7 + sgn * sa)
            if v < best:
                best = v
                wit = f"1+{int(sgn)}z^{idx}"
                if best < 1.90:
                    return best, M, min_absP, wit
            v2 = torus_linf_vec(2.0 * h7 + sgn * sa)
            if v2 < best:
                best = v2
                wit = f"2+{int(sgn)}z^{idx}"
                if best < 1.90:
                    return best, M, min_absP, wit
    for a in range(7):
        sa = shifts[a]
        for b in range(a + 1, 7):
            sb = shifts[b]
            for s1 in (1.0, -1.0):
                base = h7 + s1 * sa
                for s2 in (1.0, -1.0):
                    v = torus_linf_vec(base + s2 * sb)
                    if v < best:
                        best = v
                        wit = f"1+{int(s1)}z^{a+1}+{int(s2)}z^{b+1}"
                        if best < 1.90:
                            return best, M, min_absP, wit
    # Also test k = 2 and k = 3
    for mult in (2.0, 3.0):
        v = torus_linf_vec(mult * h7)
        if v < best:
            best = v
            wit = f"k={int(mult)}"
    return best, M, min_absP, wit


def main():
    t0 = time.time()
    results = []
    seen = set()

    def add_poly(c):
        # Strip leading/trailing zeros and canonicalize sign
        c = list(c)
        while len(c) > 1 and c[0] == 0:
            c.pop(0)
        while len(c) > 1 and c[-1] == 0:
            c.pop()
        if c[0] < 0:
            c = [-x for x in c]
        t = tuple(c)
        if t in seen:
            return
        seen.add(t)
        res = check_poly(c)
        if res is not None:
            results.append((res[0], res[1], c, res[2], res[3]))

    # Family 1: Laurent polynomials centered at 3 or 4: length <= 7, center in {3, 4}, neighbors in {-1, 0, 1}
    print("Scanning centered Laurent polynomials with center in {3, 4, 5}, len <= 7...")
    for center in (3, 4, 5):
        for L in range(1, 4):
            for R in range(L, 5):
                if L + R > 6:
                    continue
                for vals in itertools.product((-1, 0, 1), repeat=L + R):
                    if vals[0] == 0 or vals[-1] == 0:
                        continue
                    c = list(vals[:L]) + [center] + list(vals[L:])
                    add_poly(c)

    # Family 2: All degree <= 4 polynomials with coeffs in {-3,-2,-1,0,1,2,3} (small exhaustive!)
    print(f"After Family 1: {len(results)} hits in [3.05, 3.65] ({time.time()-t0:.2f}s)")
    print("Scanning ALL degree <= 4 polynomials with c_j in {-3..3}, |c_0|,|c_d| <= 3...")
    for deg in range(2, 5):
        for c0 in (1, 2, 3):
            for mid in itertools.product(range(-3, 4), repeat=deg - 1):
                for cd in (-3, -2, -1, 1, 2, 3):
                    c = [c0] + list(mid) + [cd]
                    # Quick L2 filter: M(P) <= ||P||_2, so need ||P||_2 >= 3.05 -> sum c^2 >= 10
                    if sum(x * x for x in c) < 10:
                        continue
                    add_poly(c)

    # Family 3: Degree 5 polynomials with coeffs in {-2,-1,0,1,2} plus one +-3 or +-4
    print(f"After Family 2: {len(results)} hits ({time.time()-t0:.2f}s)")
    print("Scanning degree 5 polynomials with c_j in {-2,-1,0,1,2} and center=3...")
    for pos3 in range(1, 5):
        for vals in itertools.product((-2, -1, 0, 1, 2), repeat=5):
            c = list(vals[:pos3]) + [3] + list(vals[pos3:])
            if c[0] == 0 or c[-1] == 0:
                continue
            if sum(abs(x) for x in c) > 10:
                continue
            add_poly(c)

    print(f"Total evaluated unique: {len(seen)}, hits in M in [3.05, 3.65]: {len(results)} ({time.time()-t0:.2f}s)")
    results.sort(key=lambda x: (-x[0], -x[1]))

    print("\n=== Top 30 Laurent Polynomials by r_inf_UB (M in [3.05, 3.65]) ===")
    for r_ub, M, c, minP, wit in results[:30]:
        flag = " *** >= 2.000 ***" if r_ub >= 2.0 - 1e-9 else ""
        print(f"  r_ub={r_ub:.5f} | M(P)={M:.6f} | min|P|={minP:.4f} | wit={wit:14s} | P={c}{flag}")

    high_M = [x for x in results if x[1] >= C23_RATE]
    high_M.sort(key=lambda x: (-x[0], -x[1]))
    print(f"\n=== Top 30 Laurent Polynomials with M(P) >= C23 ({C23_RATE:.6f}) (count={len(high_M)}) ===")
    for r_ub, M, c, minP, wit in high_M[:30]:
        flag = " *** >= 2.000 ***" if r_ub >= 2.0 - 1e-9 else ""
        print(f"  r_ub={r_ub:.5f} | M(P)={M:.6f} | min|P|={minP:.4f} | wit={wit:14s} | P={c}{flag}")

    # Verify any r_ub >= 2.000 more deeply!
    surv = [x for x in results if x[0] >= 2.0 - 1e-9]
    print(f"\nTotal survivors with r_ub >= 2.000 (M >= 3.05): {len(surv)}")
    surv_c23 = [x for x in high_M if x[0] >= 2.0 - 1e-9]
    print(f"Total survivors with r_ub >= 2.000 (M >= C23):  {len(surv_c23)}")

    # Print trade-off curve
    print("\n=== Trade-Off Frontier (Laurent) ===")
    bins = [(3.05, 3.10), (3.10, 3.15), (3.15, 3.20), (3.20, 3.25884), (3.25884, 3.30), (3.30, 3.35), (3.35, 3.50), (3.50, 3.65)]
    for lo, hi in bins:
        sub = [x for x in results if lo <= x[1] < hi]
        if sub:
            best = max(sub, key=lambda x: x[0])
            print(f"  M in [{lo:.5f}, {hi:.5f}): n={len(sub):5d} | max r_ub={best[0]:.5f} at M={best[1]:.6f}, P={best[2]}")


if __name__ == "__main__":
    main()
