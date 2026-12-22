#!/usr/bin/env python3
"""w5 Phase-33 early audit: exact u1 cubic isolation and worker scan."""
import json, math, os
from fractions import Fraction
HERE = os.path.dirname(os.path.abspath(__file__)); OUT_ROOT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
POD = os.path.normpath(os.path.join(HERE, "..", ".."))
u = 1 / (2 * math.cos(math.pi / 7))


def Pcoef(num, den):
    x = Fraction(num, den)
    return x ** 3 - 2 * x ** 2 - x + 1


def dP(x):
    return 3 * x ** 2 - 4 * x - 1


def d2P(x):
    return 6 * x - 4


def main():
    out = {"u1_float": u, "polynomial": "x^3-2x^2-x+1"}
    D = 10 ** 12
    a = math.floor(u * D); b = a + 1
    pa = Pcoef(a, D); pb = Pcoef(b, D)
    out["bracket"] = {"a": [a, D], "b": [b, D], "a_float": a / D, "b_float": b / D,
                      "width": 1 / D, "P_a": [pa.numerator, pa.denominator], "P_b": [pb.numerator, pb.denominator],
                      "P_a_negative": pa < 0, "P_b_positive": pb > 0, "P_a_positive": pa > 0, "P_b_negative": pb < 0, "sign_change": ((pa < 0 < pb) or (pb < 0 < pa))}
    xa = Fraction(a, D); xb = Fraction(b, D)
    out["uniqueness"] = {"Pprime_a": [dP(xa).numerator, dP(xa).denominator], "Pprime_b": [dP(xb).numerator, dP(xb).denominator],
                         "Pprime_negative_both": dP(xa) < 0 and dP(xb) < 0,
                         "Psecond_b_negative": d2P(xb) < 0,
                         "note": "P' decreasing since P''=6x-4<0 on bracket; P'(b)<0 => P'<0 on entire bracket; P sign change gives unique root"}
    out["irreducibility"] = {"monic_integer": True, "rational_root_candidates": [1, -1], "P1": -1, "Pminus1": -1,
                             "no_rational_root": True, "degree3_irreducible_over_Q": True}
    out["u1_residual_float"] = u ** 3 - 2 * u ** 2 - u + 1
    out["theta_expr"] = 7 / (1 + 2 * u)
    files = []
    for rel in sorted(os.listdir(POD)):
        if rel == "w5_phase33_audit": continue
        for root, dirs, fs in os.walk(os.path.join(POD, rel)):
            for f in fs: files.append(os.path.relpath(os.path.join(root, f), POD))
    out["phase33_files"] = sorted(files)
    with open(os.path.join(OUT_ROOT, "phase33_audit.json"), "w") as fh:
        json.dump(out, fh, indent=2)
    print(json.dumps(out, indent=1)); return 0


if __name__ == "__main__":
    raise SystemExit(main())
