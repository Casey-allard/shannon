"""03_verify_certificate.py -- read outputs/certificate.json and verify every
exact/interval ingredient independently (exact Fraction arithmetic):
  * Zint blocks symmetric, exact rational LDL^T pivots from the stored integer
    matrices are all > 0 (strict PD over Q);
  * trig intervals enclose roots: polynomial sign change for cos brackets and
    squared sine bracket inequality for sin;
  * recompute U_hi from the stored weights and intervals; check exact
    U_hi < 40987803/10000000 and (5/4) U_hi^2 < 21.
"""
import json
import os
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "outputs")


def F(s):
    return Fraction(s)


def exact_ldl_pd(A):
    n = len(A)
    Fm = [[Fraction(int(A[i][j])) for j in range(n)] for i in range(n)]
    L = [[Fraction(0)] * n for _ in range(n)]
    piv = []
    for i in range(n):
        L[i][i] = Fraction(1)
        s = Fm[i][i]
        for k in range(i):
            s -= L[i][k] * L[i][k] * piv[k]
        if s <= 0:
            return False, piv + [s]
        piv.append(s)
        for j in range(i + 1, n):
            t = Fm[j][i]
            for k in range(i):
                t -= L[j][k] * L[i][k] * piv[k]
            L[j][i] = t / s
    return True, piv


def main():
    with open(os.path.join(OUT, "certificate.json")) as f:
        cert = json.load(f)
    D = cert["D"]
    Zints = cert["dual_blocks_Zint"]
    checks = {}
    # 1. symmetric + exact LDL
    ldl_ok = True
    mins = []
    for idx, Zi in enumerate(Zints):
        n = len(Zi)
        sym = all(Zi[i][j] == Zi[j][i] for i in range(n) for j in range(i + 1, n))
        ok, piv = exact_ldl_pd(Zi)
        ldl_ok = ldl_ok and sym and ok
        if not ok:
            print("LDL fail block", idx)
        if piv and all(isinstance(p, Fraction) for p in piv):
            mins.append(min(float(p) for p in piv))
    checks["all_blocks_symmetric_and_exact_PD"] = ldl_ok
    checks["min_ldl_pivot_float"] = min(mins) if mins else None
    # 2. trig enclosures
    trig = cert["trig_enclosures"]
    c = {k: (F(trig[f"cos{k}"][0]), F(trig[f"cos{k}"][1])) for k in [1, 2, 3]}
    s = {k: (F(trig[f"sin{k}"][0]), F(trig[f"sin{k}"][1])) for k in [1, 2, 3]}

    def poly(x):
        return 8 * x ** 3 + 4 * x ** 2 - 4 * x - 1

    trig_ok = True
    for k in [1, 2, 3]:
        lo, hi = c[k]
        if not (poly(lo) * poly(hi) < 0):
            trig_ok = False
        slo, shi = s[k]
        # true sin = sqrt(1-cos^2); cos in [lo,hi]
        # require slo^2 <= 1-hi^2 and shi^2 >= 1-lo^2 and slo>=0
        if not (slo >= 0 and slo * slo <= 1 - hi * hi and shi * shi >= 1 - lo * lo):
            trig_ok = False
    checks["trig_intervals_enclosed"] = trig_ok
    # 3. recompute D_hi, residuals, U_hi from stored weights/intervals
    I = [(Fraction(1), Fraction(1))]
    for k in [1, 2, 3]:
        I.append(c[k])
    for k in [1, 2, 3]:
        I.append(s[k])

    def lin(coeffs):
        lo = Fraction(0); hi = Fraction(0)
        for coeff, (a, b) in zip(coeffs, I):
            if coeff >= 0:
                lo += coeff * a; hi += coeff * b
            else:
                lo += coeff * b; hi += coeff * a
        return lo, hi

    invD = Fraction(1, D)
    Wc = [Fraction(x) * invD for x in cert["weights_const_int_scaled_by_D"]]
    Dlo, Dhi = lin(Wc)
    RI = cert["computed"]["residual_intervals"]
    cvec = [Fraction(0)] * len(RI)
    vid49 = int(cert["single_vid"])
    cvec[vid49] = Fraction(49)
    Rsum = Fraction(0)
    ok_res = True
    for v, wv in enumerate(cert["weights_var_int_scaled_by_D"]):
        coeffs = [Fraction(x) * invD for x in wv]
        slo, shi = lin(coeffs)
        rlo = cvec[v] + slo
        rhi = cvec[v] + shi
        R = max(abs(rlo), abs(rhi))
        Rsum += R
        stored_lo, stored_hi = F(RI[v][0]), F(RI[v][1])
        if rlo != stored_lo or rhi != stored_hi:
            ok_res = False
    Uhi = Dhi + Rsum
    target = F(cert["computed"]["target"])
    checks.update({
        "recomputed_residuals_match_stored": ok_res,
        "recomputed_D_hi": str(Dhi),
        "recomputed_U_hi": str(Uhi),
        "stored_U_hi": cert["computed"]["U_hi"],
        "U_hi_matches": str(Uhi) == cert["computed"]["U_hi"],
        "U_hi_lt_target": Uhi < target,
        "five_fourths_U_squared_lt_21": Fraction(5, 4) * Uhi * Uhi < 21,
        "C_lower_gt_5_over_4": Fraction(21) / (Uhi * Uhi) > Fraction(5, 4),
        "C_lower_float": float(Fraction(21) / (Uhi * Uhi)),
    })
    checks["ALL_PASS"] = bool(ldl_ok and trig_ok and ok_res and str(Uhi) == cert["computed"]["U_hi"]
                              and Uhi < target and Fraction(5, 4) * Uhi * Uhi < 21
                              and Fraction(21) / (Uhi * Uhi) > Fraction(5, 4))
    with open(os.path.join(OUT, "03_verify_certificate.json"), "w") as f:
        json.dump(checks, f, indent=1)
    print(json.dumps(checks, indent=1))


if __name__ == "__main__":
    main()
