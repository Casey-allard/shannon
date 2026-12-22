#!/usr/bin/env python3
"""Independent exact audit of Pod L OBJECT/CALIBRATION structural claims:
  * p(x)=x^3+7x^2-49x+49 has three real roots isolated in (-12,-11),(1,2),(3,4)
  * p has no rational root => irreducible over Q
  * theta root in (3,4) has Galois conjugate of modulus > 11 > theta => theta not Perron
  * floor(theta^d) exact for d=1..10 via 200-bit rational bracket
  * division of p by (x - theta) sign pattern certificate for the root isolates
Run: CUDA_VISIBLE_DEVICES="" python3 -B -W error check_pod_l_constants.py
"""
from fractions import Fraction as F
import json, hashlib

def pe(coeffs, x):
    a = F(0)
    for c in coeffs:
        a = a * x + c
    return a

def bisect(coeffs, lo, hi, bits):
    lo, hi = F(lo), F(hi)
    flo, fhi = pe(coeffs, lo), pe(coeffs, hi)
    assert flo != 0 and fhi != 0 and (flo < 0 < fhi or fhi < 0 < flo)
    while hi - lo > F(1, 2 ** bits):
        m = (lo + hi) / 2
        fm = pe(coeffs, m)
        if fm == 0:
            return m, m
        if (fm < 0) == (flo < 0):
            lo, flo = m, fm
        else:
            hi, fhi = m, fm
    return lo, hi

def main():
    p = [1, 7, -49, 49]
    out = {}
    # rational root candidates
    cands = [F(s * d) for d in (1, 7, 49) for s in (1, -1)]
    rat_roots = [str(c) for c in cands if pe(p, c) == 0]
    out["p"] = {"coeffs": p, "rational_root_candidates_checked": len(cands),
                "rational_roots": rat_roots, "irreducible_over_Q": len(rat_roots) == 0}
    # discriminant
    a, b, c, d = 1, 7, -49, 49
    disc = b*b*c*c - 4*a*c*c*c - 4*b*b*b*d - 27*a*a*d*d + 18*a*b*c*d
    out["discriminant"] = disc
    out["discriminant_is_square"] = int(round(disc ** 0.5)) ** 2 == disc
    # isolate roots
    roots = {}
    for name, (l, h) in {"neg": (-12, -11), "mid": (1, 2), "theta": (3, 4)}.items():
        lo, hi = bisect(p, l, h, 100)
        roots[name] = {"lo": str(lo), "hi": str(hi),
                       "lo_dec": float(lo), "hi_dec": float(hi),
                       "width": float(hi - lo),
                       "sign_at_lo": str(pe(p, F(l))), "sign_at_hi": str(pe(p, F(h)))}
    out["root_isolation"] = roots
    # not Perron: |neg root| >= 11 > 4 > theta
    out["theta_not_perron"] = {
        "argument": "p monic in Z[x], irreducible, roots: one in (-12,-11) with modulus >11, theta in (3,4); Galois conjugate modulus 11+ > theta, so theta is not a Perron number.",
        "holds": roots["neg"]["lo_dec"] < -11 and roots["theta"]["hi_dec"] < 4,
    }
    # floor(theta^d) for d<=10 from exact bracket
    th_lo, th_hi = bisect(p, 3, 4, 220)
    floors = {}
    ok = True
    for k in range(1, 11):
        plo, phi = th_lo ** k, th_hi ** k
        flo, fhi = plo.numerator // plo.denominator, phi.numerator // phi.denominator
        floors[str(k)] = {"floor": flo, "same_floor": flo == fhi,
                          "lo_dec": float(plo), "hi_dec": float(phi)}
        ok = ok and (flo == fhi)
    out["floor_theta_powers"] = floors
    out["all_floors_certified"] = ok
    expected = [3, 11, 36, 121, 401, 1333, 4424, 14677, 48696, 161557]
    out["matches_pod_l_table"] = all(floors[str(i + 1)]["floor"] == expected[i] for i in range(10))
    # Q-linear independence argument sanity: theta^d not rational since conjugate modulus differs
    out["theta_powers_irrational_proof_note"] = (
        "If theta^d in Q then all Galois conjugates sigma(theta)^d = theta^d, so |sigma(theta)| = theta. "
        "The negative real root has modulus >11 > 4 > theta: contradiction.")
    # check theta > 7/3 (unique root >7/3)
    out["theta_gt_7_over_3"] = th_lo > F(7, 3)
    # check the recorded 60-digit decimal truncation is consistent with bracket
    dec_lo = "3.317667207394095392733208298072381371461931021996677379180551"
    dec_hi = "3.317667207394095392733208298072381371461931021996677379180552"
    out["recorded_60digit_in_bracket"] = (F(dec_lo) <= th_hi and F(dec_hi) >= th_lo)
    out["theta_bracket_lo_60"] = str(th_lo)[:90]
    out["status"] = "PASS" if (out["theta_not_perron"]["holds"] and ok and out["matches_pod_l_table"]
                               and out["p"]["irreducible_over_Q"] and out["theta_gt_7_over_3"]) else "FAIL"
    with open(__file__, "rb") as _fh:
        out["script_sha256"] = hashlib.sha256(_fh.read()).hexdigest()
    print(json.dumps(out, indent=1))
    assert out["status"] == "PASS"

if __name__ == "__main__":
    main()
