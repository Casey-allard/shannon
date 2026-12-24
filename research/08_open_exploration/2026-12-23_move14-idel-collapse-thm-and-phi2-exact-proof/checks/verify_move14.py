#!/usr/bin/env python3
"""Zero-shared-code independent verifier for Move 14.

Independently verifies:
  Theorem 14-1 (IDel asymptotic collapse, Bucket 51):
    - C_7 & C_5 Lovasz primal h_1 properties in 60-digit Decimal.
    - All-n Hoeffding + Chebyshev + exact-sum-adjustment inequalities (C_7: n>=8, C_5: n>=13,
      C_7 n=11 strictly above C23=3.2588407547461085) + monotone decay ratio.
    - Both wick-constructed sparse IDel witnesses: n=6 M=1100 and n=7 M=3910 (rate 3.259629 > C23),
      checking all 6 IDel axioms via independent full np.fft.fftn + exact Decimal check at argmin chi.
  Theorem 14-2 (OPEN LEMMA A-stab exact global proof):
    - All 127/127 nonempty subsets of F_7 map under AGL_1(F_7) to the 9 orbit reps.
    - Exact 23 active antipodal column types and per-orbit allowed sets T(S).
    - Analytic |S|=1 bound verified with outward-rounded Decimal intervals (< 0.534010 < 0.545).
    - FULL structural-induction replay of every binary split tree in phi2_exact_cert.json using
      outward-rounded 60-digit Decimal interval constants (zero gap, zero overlap, every leaf < 0.545).
    - Known maximizer dup_H5 = 0.539283303593 < beta_0, 3D companion 0.541981135, Corollary 14-2,
      and Gate G1 (C_5: beta_0^(5) = u_1^(5) = 0.618033988750, saturated by 1D [1, 2]).
"""

from __future__ import annotations

import itertools
import json
import math
import sys
from decimal import Decimal, getcontext
from pathlib import Path

import numpy as np

getcontext().prec = 60

DIR = Path(__file__).resolve().parent.parent
C23 = 3.2588407547461085
PAD = Decimal("1e-12")


def dec_cos_pi_over(m: int) -> Decimal:
    # Compute cos(pi/m) via high-precision Taylor series of cos(x) using Machin-like pi
    # Compute pi to 60 digits via Chudnovsky? Simpler: Machin formula pi/4 = 4 arctan(1/5) - arctan(1/239)
    def arctan_inv(k: int) -> Decimal:
        x2 = Decimal(k * k)
        term = Decimal(1) / Decimal(k)
        s = term
        n = 1
        while True:
            term = -term / x2
            add = term / Decimal(2 * n + 1)
            if abs(add) < Decimal("1e-58"):
                break
            s += add
            n += 1
        return s

    pi = Decimal(4) * (Decimal(4) * arctan_inv(5) - arctan_inv(239))
    x = pi / Decimal(m)
    term = Decimal(1)
    s = term
    x2 = x * x
    n = 1
    while True:
        term = -term * x2 / Decimal((2 * n - 1) * (2 * n))
        if abs(term) < Decimal("1e-58"):
            break
        s += term
        n += 1
    return s


def dec_cos_k(m: int, k: int) -> Decimal:
    # cos(k * pi / m) using Chebyshev polynomial from cos(pi/m)
    c1 = dec_cos_pi_over(m)
    if k == 0:
        return Decimal(1)
    if k == 1:
        return c1
    t0, t1 = Decimal(1), c1
    for _ in range(2, k + 1):
        t0, t1 = t1, Decimal(2) * c1 * t1 - t0
    return t1


def main() -> int:
    failed: list[str] = []

    def check(label: str, cond: bool, detail: str = "") -> None:
        print(f"[{'PASS' if cond else 'FAIL'}] {label}" + (f" ({detail})" if detail else ""))
        if not cond:
            failed.append(f"{label}: {detail}")

    # High-precision exact constants computed completely independently
    c_pi7 = dec_cos_pi_over(7)
    c_2pi7 = dec_cos_k(7, 2)
    c_4pi7 = dec_cos_k(7, 4)
    c_6pi7 = dec_cos_k(7, 6)

    BETA0 = Decimal(1) / (Decimal(2) * c_pi7)
    TH7 = Decimal(7) * c_pi7 / (Decimal(1) + c_pi7)
    VBAR7 = Decimal(7) / TH7
    W1 = (Decimal(1) + Decimal(2) * BETA0 * c_2pi7) / VBAR7
    W2 = (Decimal(1) + Decimal(2) * BETA0 * c_4pi7) / VBAR7

    c_pi5 = dec_cos_pi_over(5)
    c_2pi5 = dec_cos_k(5, 2)
    c_4pi5 = dec_cos_k(5, 4)
    SQRT5 = Decimal(5).sqrt()
    U1_C5 = (SQRT5 - Decimal(1)) / Decimal(2)

    # Check exact identity 1 + 2*W1 + 2*W2 == TH7
    check("thm14_1:c7_h1_sum", abs(Decimal(1) + 2 * W1 + 2 * W2 - TH7) < Decimal("1e-50"), f"th7={str(TH7)[:18]}")
    # Check hat_h1 >= 0 on C_7
    h1_c7 = [Decimal(1), Decimal(0), W1, W2, W2, W1, Decimal(0)]
    cos7 = [Decimal(1), c_2pi7, c_4pi7, c_6pi7, c_6pi7, c_4pi7, c_2pi7]
    hat_c7 = [sum(h1_c7[x] * cos7[(k * x) % 7] for x in range(7)) for k in range(7)]
    check("thm14_1:c7_hat_nonneg", min(hat_c7) > Decimal("-1e-50"), f"min_hat={float(min(hat_c7)):.2e}")
    check("thm14_1:c7_w1_lt_1_and_th_w2_gt_1", W1 < 1 and TH7 * W2 > 1,
          f"W1={float(W1):.9f}, th*W2={float(TH7*W2):.9f}")

    # Check C_5 primal
    h1_c5 = [Decimal(1), Decimal(0), U1_C5, U1_C5, Decimal(0)]
    cos5 = [Decimal(1), c_2pi5, c_4pi5, c_4pi5, c_2pi5]
    hat_c5 = [sum(h1_c5[x] * cos5[(k * x) % 5] for x in range(5)) for k in range(5)]
    check("thm14_1:c5_hat_nonneg", min(hat_c5) > Decimal("-1e-50") and abs(sum(h1_c5) - SQRT5) < Decimal("1e-50"),
          f"min_hat={float(min(hat_c5)):.2e}")
    check("thm14_1:c5_u1_lt_1_and_th_u1_gt_1", U1_C5 < 1 and SQRT5 * U1_C5 > 1,
          f"u1={float(U1_C5):.9f}, sqrt5*u1={float(SQRT5*U1_C5):.9f}")

    # Verify Theorem 14-1 all-n threshold inequalities independently for C_7 (n=8..25) and C_5 (n=13..25)
    for label, q, s, th, w_hi, w_lo, n0 in [
        ("C_7", 7, 5, TH7, W1, W2, 8),
        ("C_5", 5, 3, SQRT5, U1_C5, U1_C5, 13),
    ]:
        all_ok = True
        m11_rate = None
        for n in range(n0, 26):
            th_n = th ** n
            K = Decimal((s ** n - 1) // 2)
            # Upper bound ln(q^n + 1) safely via float + 1e-12
            ln_term = Decimal(str(math.log(q ** n + 1) + 1e-12))
            delta = (Decimal(2) * K * ln_term).sqrt()
            R_n = delta + Decimal(2) * K.sqrt()
            M = int(th_n - Decimal(2) * R_n)
            lam = Decimal(M * (M - 1)) / (th_n - Decimal(1))
            dc_margin = Decimal(M) - lam
            if not (dc_margin > R_n):
                all_ok = False
            if not (lam * (w_lo ** n) >= Decimal(1)):
                all_ok = False
            if not (Decimal(M) >= (th_n - Decimal(1)) / Decimal(2)):
                all_ok = False
            if not (lam * w_hi + Decimal(1) <= Decimal(M - 2)):
                all_ok = False
            if label == "C_7" and n == 11:
                m11_rate = M ** (1.0 / 11.0)
                check("thm14_1:c7_n11_above_c23", M == 451573 and m11_rate > C23,
                      f"M_11={M}, rate={m11_rate:.6f} > {C23:.6f}")
        monotone_ok = ((n0 + 1) / n0) < float((th * th) / Decimal(s))
        check(f"thm14_1:{label}_all_n_from_{n0}", all_ok and monotone_ok,
              f"n={n0}..25 ok={all_ok}, monotone_ratio_ok={monotone_ok}")

    # Verify both wick-constructed sparse IDel witnesses (n=6 M=1100 and n=7 M=3910)
    for fn, exp_n, exp_M in [
        ("idel_witness_n6_M1100.json", 6, 1100),
        ("idel_witness_n7_M3910.json", 7, 3910),
    ]:
        wp = DIR / fn
        if not wp.exists():
            check(f"thm14_1:witness_{fn}", False, "missing")
            continue
        w = json.loads(wp.read_text())
        n, q, M = w["n"], w["q"], w["M"]
        N = q ** n
        a = np.zeros(N, dtype=np.int64)
        a[0] = M
        powers = q ** np.arange(n - 1, -1, -1, dtype=np.int64)
        ok_axioms = (n == exp_n and M == exp_M and q == 7)
        for idx, val in w["pairs"]:
            tmp = idx
            dig = [0] * n
            for d in range(n - 1, -1, -1):
                dig[d] = tmp % q
                tmp //= q
            neg = int(sum(((-dig[d]) % q) * int(powers[d]) for d in range(n)))
            if not (1 <= val <= M - 1 and idx != 0 and idx != neg and all(x in (0, 2, 3, 4, 5) for x in dig)):
                ok_axioms = False
                break
            a[idx] = val
            a[neg] = val
        ok_axioms = ok_axioms and (int(a.sum()) == M * M) and (int(a[1:].max()) <= M - 1) and (int(a.min()) >= 0)
        hat = np.fft.fftn(a.reshape((q,) * n))
        imag_max = float(np.abs(hat.imag).max())
        flat_r = hat.real.ravel()
        mn_idx = int(np.argmin(flat_r))
        mn_val = float(flat_r[mn_idx])
        # Exact 60-digit Decimal verification of hat{a}(chi*) at the worst character chi*!
        chi = [0] * n
        ct = mn_idx
        for d in range(n - 1, -1, -1):
            chi[d] = ct % q
            ct //= q
        buckets = [0] * 7
        buckets[0] += M
        for idx, val in w["pairs"]:
            tmp = idx
            dot = 0
            for d in range(n - 1, -1, -1):
                dot += (tmp % q) * chi[d]
                tmp //= q
            buckets[dot % 7] += 2 * val
        dec_hat_star = sum(Decimal(buckets[r]) * cos7[r] for r in range(7))
        check(
            f"thm14_1:witness_{fn}",
            ok_axioms and imag_max < 1e-8 and mn_val > 0.0 and abs(float(dec_hat_star) - mn_val) < 1e-6 and dec_hat_star > 0,
            f"n={n} M={M} rate={M**(1/n):.6f} min_hat_fft={mn_val:.6f} dec_hat_star={float(dec_hat_star):.6f}",
        )

    # --- Theorem 14-2: Exact Global B&B Certificate Replay ---
    cert = json.loads((DIR / "phi2_exact_cert.json").read_text())
    TARGET = Decimal(str(cert["target_ub"]))
    W1_LO, W1_HI = W1 - PAD, W1 + PAD
    W2_LO, W2_HI = W2 - PAD, W2 + PAD

    def w_lo(x: int) -> Decimal:
        r = x % 7
        if r == 0:
            return Decimal(1)
        if r in (1, 6):
            return W1_LO
        if r in (2, 5):
            return W2_LO
        return Decimal(0)

    def w_hi(x: int) -> Decimal:
        r = x % 7
        if r == 0:
            return Decimal(1)
        if r in (1, 6):
            return W1_HI
        if r in (2, 5):
            return W2_HI
        return Decimal(0)

    # 1. Active 23 types & 127/127 orbit reduction
    types_23 = [
        (a, b) for a in range(7) for b in range(7)
        if ((1 <= a <= 3) or (a == 0 and 1 <= b <= 3)) and (a, b) != (3, 0)
    ]
    def canon(S):
        fs = frozenset(S)
        return min(tuple(sorted((lam * c + mu) % 7 for c in fs)) for lam in range(1, 7) for mu in range(7))
    orbits = {}
    for r in range(1, 8):
        for comb in itertools.combinations(range(7), r):
            rep = canon(comb)
            orbits[rep] = orbits.get(rep, 0) + 1
    check("thm14_2:127_to_9_orbits", len(types_23) == 23 and sum(orbits.values()) == 127 and len(orbits) == 9,
          f"types={len(types_23)}, subsets={sum(orbits.values())}, orbits={len(orbits)}")

    # 2. Analytic |S|=1 bound in 60-digit Decimal
    s1_ub_dec = max(
        Decimal(1) / (Decimal(1) + 2 * W1_LO + 2 * W2_LO),
        W1_HI / (Decimal(1) + 2 * W1_LO * W2_LO),
        (W1_HI ** 2) / (Decimal(1) + 2 * W1_LO * (W2_LO ** 2)),
        W1_HI ** 3,
        W2_HI,
        W1_HI * W2_HI,
    )
    check("thm14_2:s1_analytic_dec", s1_ub_dec < TARGET < BETA0,
          f"s1_ub={float(s1_ub_dec):.9f} < {float(TARGET)} < {float(BETA0):.9f}")

    # 3. Full structural-induction replay of all 8 orbit binary split trees in outward Decimal!
    def s1_ref_dec(k1_min: int, k2_min: int) -> Decimal:
        best = Decimal(0)
        if k2_min == 0:
            if k1_min == 0:
                best = max(best, Decimal(1) / (Decimal(1) + 2 * W1_LO + 2 * W2_LO))
            if k1_min <= 1:
                best = max(best, W1_HI / (Decimal(1) + 2 * W1_LO * W2_LO))
            if k1_min <= 2:
                best = max(best, (W1_HI ** 2) / (Decimal(1) + 2 * W1_LO * (W2_LO ** 2)))
            best = max(best, W1_HI ** max(3, k1_min))
            best = max(best, (W1_HI ** k1_min) * W2_HI if k1_min > 0 else W2_HI)
        else:
            best = max(best, (W1_HI ** k1_min) * (W2_HI ** k2_min) if k1_min > 0 else (W2_HI ** k2_min))
        return best

    expected_non_s1 = sorted([k for k in orbits if len(k) >= 2], key=lambda x: (len(x), x))
    cert_reps = [tuple(o["rep"]) for o in cert["orbits"]]
    check("thm14_2:all_8_orbits_present", cert_reps == expected_non_s1, f"count={len(cert_reps)}")

    total_leaves_replayed = 0
    global_max_leaf_dec = s1_ub_dec
    all_trees_ok = True
    bad_leaf = None

    for o in cert["orbits"]:
        S = list(o["rep"])
        allowed_exp = [t for t in types_23 if all((t[0] + c * t[1]) % 7 not in (3, 4) for c in S)]
        allowed_got = [tuple(t) for t in o["allowed_types"]]
        if allowed_got != allowed_exp:
            all_trees_ok = False
            bad_leaf = f"orbit {S} allowed mismatch"
            break
        d = len(allowed_exp)
        num_hi_t = [[w_hi(t[0] + c * t[1]) for t in allowed_exp] for c in S]
        den_t = []
        for c in (1, 2, 3):
            den_t.append((Decimal(2), [w_lo(c * t[1]) for t in allowed_exp]))
        for c1, wt in ((2, W1_LO), (3, W2_LO)):
            for c2 in range(7):
                den_t.append((Decimal(2) * wt, [w_lo(c1 * t[0] + c2 * t[1]) for t in allowed_exp]))
        c0_cls = []
        for c0 in S:
            cls = []
            for t in allowed_exp:
                r = (t[0] + c0 * t[1]) % 7
                cls.append(0 if r == 0 else (1 if r in (1, 6) else 2))
            c0_cls.append(cls)

        def replay(node, lo: list[int], hi: list[int | None]) -> None:
            nonlocal total_leaves_replayed, global_max_leaf_dec, all_trees_ok, bad_leaf
            if not all_trees_ok:
                return
            if node[0] == "S":
                _, var, mid, left, right = node
                if not (0 <= var < d and lo[var] <= mid and (hi[var] is None or mid < hi[var])):
                    all_trees_ok = False
                    bad_leaf = f"invalid split in {S}: var={var} mid={mid} lo={lo[var]} hi={hi[var]}"
                    return
                hi_l = list(hi); hi_l[var] = mid
                lo_r = list(lo); lo_r[var] = mid + 1
                replay(left, lo, hi_l)
                replay(right, lo_r, hi)
                return
            assert node[0] == "L"
            _, _claimed_ub, tag = node
            total_leaves_replayed += 1

            # Independently verify leaf bound in 60-digit Decimal!
            if tag.startswith("tail:"):
                i = int(tag.split(":")[1])
                t = allowed_exp[i]
                cs = [c for c in S if (t[0] + c * t[1]) % 7 == 0]
                c_star = cs[0] if cs else None
                K = lo[i]
                ub = (s1_ub_dec if c_star is not None else Decimal(0)) + sum(
                    num_hi_t[ci][i] ** K for ci, c in enumerate(S) if c != c_star
                )
            else:
                x_hi = []
                for ci in range(len(S)):
                    p = Decimal(1)
                    for i in range(d):
                        if lo[i]:
                            p *= num_hi_t[ci][i] ** lo[i]
                    x_hi.append(p)
                num_ub = sum(x_hi)
                den_lb = Decimal(1)
                for coeff, fl in den_t:
                    p = Decimal(1)
                    alive = True
                    for i in range(d):
                        ui = hi[i]
                        if ui is None:
                            if fl[i] < Decimal(1):
                                alive = False; break
                        elif ui:
                            p *= fl[i] ** ui
                            if p == 0:
                                alive = False; break
                    if alive:
                        den_lb += coeff * p
                if tag == "ratio":
                    ub = num_ub / den_lb
                elif tag.startswith("s1_hyb:"):
                    c0 = int(tag.split(":")[1])
                    ci = S.index(c0)
                    cls = c0_cls[ci]
                    k1m = sum(lo[i] for i in range(d) if cls[i] == 1)
                    k2m = sum(lo[i] for i in range(d) if cls[i] == 2)
                    ub = s1_ref_dec(k1m, k2m) + (num_ub - x_hi[ci]) / den_lb
                else:
                    all_trees_ok = False
                    bad_leaf = f"unknown tag {tag}"
                    return

            if ub > global_max_leaf_dec:
                global_max_leaf_dec = ub
            if not (ub < TARGET):
                all_trees_ok = False
                bad_leaf = f"orbit {S} leaf FAILED: tag={tag}, ub={float(ub):.12f} >= {float(TARGET)}, lo={lo}, hi={hi}"

        sys.setrecursionlimit(max(sys.getrecursionlimit(), 4000))
        replay(o["tree"], [0] * d, [None] * d)

    check(
        "thm14_2:full_tree_replay_decimal",
        all_trees_ok and global_max_leaf_dec < TARGET < BETA0,
        f"leaves={total_leaves_replayed}, max_ub_dec={float(global_max_leaf_dec):.9f} < {float(TARGET)} < {float(BETA0):.9f}"
        + (f", err={bad_leaf}" if bad_leaf else ""),
    )

    # 4. Known maximizer dup_H5 and Corollary 14-2
    def wc_dec(x: int) -> Decimal:
        r = x % 7
        return Decimal(1) if r == 0 else (W1 if r in (1, 6) else (W2 if r in (2, 5) else Decimal(0)))
    a = [3, 0, 0, 1, 1, 1]
    b = [0, 3, 3, 3, 4, 5]
    num = Decimal(0); den = Decimal(0)
    for c1 in range(7):
        for c2 in range(7):
            v = [(c1 * a[k] + c2 * b[k]) % 7 for k in range(6)]
            if v[0] == 3:
                p = Decimal(1)
                for k in range(1, 6):
                    p *= wc_dec(v[k])
                num += p
            if v[0] not in (3, 4):
                p = Decimal(1)
                for k in range(6):
                    p *= wc_dec(v[k])
                den += p
    dup_h5_dec = num / den
    check("thm14_2:dup_h5_maximizer", abs(float(dup_h5_dec) - 0.539283303593) < 1e-10 and dup_h5_dec < global_max_leaf_dec,
          f"dup_h5={float(dup_h5_dec):.12f}, margin_beta0={float(BETA0 - dup_h5_dec):.9f}")

    # 5. 3D companion check
    a3 = [3, 1, 5, 4, 0, 3, 5, 4]
    b3 = [0, 2, 5, 1, 0, 4, 3, 6]
    c3 = [0, 2, 5, 0, 2, 0, 6, 0]
    n3 = Decimal(0); d3 = Decimal(0)
    for c1 in range(7):
        for c2 in range(7):
            for c3i in range(7):
                v0 = (c1 * 3) % 7
                if v0 == 3:
                    p = Decimal(1)
                    for k in range(1, 8):
                        p *= wc_dec(c1 * a3[k] + c2 * b3[k] + c3i * c3[k])
                        if p == 0:
                            break
                    n3 += p
                if v0 not in (3, 4):
                    p = wc_dec(v0)
                    for k in range(1, 8):
                        p *= wc_dec(c1 * a3[k] + c2 * b3[k] + c3i * c3[k])
                        if p == 0:
                            break
                    d3 += p
    phi3_dec = n3 / d3
    check("thm14_2:companion_3d", phi3_dec > dup_h5_dec and phi3_dec < BETA0,
          f"phi3={float(phi3_dec):.9f} > dup_h5={float(dup_h5_dec):.9f}, < beta0")

    # 6. Gate G1 (C_5): beta_0^(5) == u_1^(5), saturated by 1D [1, 2]
    beta0_c5 = Decimal(1) / (Decimal(2) * c_pi5)
    check("thm14_2:gate_G1_c5", abs(beta0_c5 - U1_C5) < Decimal("1e-50"),
          f"beta0_C5={float(beta0_c5):.12f} == u1_C5={float(U1_C5):.12f}")

    # 7. Corollary 14-2 threshold check
    eps_cert = (BETA0 - TARGET) / c_pi7
    check("thm14_2:corollary_14_2", float(eps_cert) > 0.011, f"eps_cert={float(eps_cert):.6f}")

    print(f"\nOVERALL: {'PASS' if not failed else 'FAIL'} | failed={failed}")
    return 0 if not failed else 1


if __name__ == "__main__":
    sys.exit(main())
