#!/usr/bin/env python3
"""Exact-rational bridge from the Lean Farkas fixture to shared verifier JSON.

No third-party dependencies.  All arithmetic uses fractions.Fraction.
The deterministic fixture matches Pod5.fx_C / fx_F / fx_y / fx_rhs / fx_w / fx_v
in qd-p5-w22.lean: two 2x2 PSD blocks, three equations, two free variables.
"""
from __future__ import annotations
import argparse
import copy
import hashlib
import json
from fractions import Fraction
from pathlib import Path

Y = [Fraction(1), Fraction(1), Fraction(1)]
RHS = [0, 0, -1]
C0 = [[[1, 0], [0, 0]], [[0, 0], [0, 1]], [[1, 0], [0, 0]]]
C1 = [[[1, 1], [1, 1]], [[1, 0], [0, 0]], [[0, 0], [0, 0]]]
F = [[[1, -1, 0]], [[0, 1, -1]]]  # V x 1 x L
FACTORS = {
    "block0": {"weights": ["2", "1"], "vectors": [["1", "0"], ["0", "1"]]},
    "block1": {"weights": ["1", "1"], "vectors": [["1", "1"], ["1", "0"]]},
}


def q(x):
    if isinstance(x, Fraction):
        return str(x.numerator) if x.denominator == 1 else f"{x.numerator}/{x.denominator}"
    if isinstance(x, int):
        return str(x)
    return q(Fraction(str(x)))


def num(x):
    return Fraction(x)


def canon(obj) -> bytes:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=True, allow_nan=False).encode()


def sha_obj(obj) -> str:
    return hashlib.sha256(canon(obj)).hexdigest()


def system_obj():
    return {
        "psd_blocks": [
            {"name": "block0", "size": 2, "constraint_coeffs": C0},
            {"name": "block1", "size": 2, "constraint_coeffs": C1},
        ],
        "free_variables": [
            {"name": "z0", "coeffs": F[0][0]},
            {"name": "z1", "coeffs": F[1][0]},
        ],
        "rhs": RHS,
    }


def zero_matrix(n):
    return [[Fraction(0) for _ in range(n)] for _ in range(n)]


def extract_S(system, y):
    """Return S_b = sum_k y_k C_{b,k}, as exact dense Fractions."""
    out = {}
    for block in system["psd_blocks"]:
        n = block["size"]
        M = zero_matrix(n)
        for k, coeff in enumerate(block["constraint_coeffs"]):
            for i in range(n):
                for j in range(n):
                    M[i][j] += y[k] * num(coeff[i][j])
        out[block["name"]] = M
    return out


def dot_rhs(system, y):
    return sum(y[k] * num(b) for k, b in enumerate(system["rhs"]))


def free_residuals(system, y):
    return [sum(y[k] * num(fv["coeffs"][k]) for k in range(len(y)))
            for fv in system["free_variables"]]


def rank_factor_matrix(weights, vectors):
    n = len(vectors[0])
    M = zero_matrix(n)
    for w, v in zip(weights, vectors):
        w = num(w)
        for i in range(n):
            for j in range(n):
                M[i][j] += w * num(v[i]) * num(v[j])
    return M


def rationalize_equality(a, b):
    return all(num(a[i][j]) == num(b[i][j]) for i in range(len(a)) for j in range(len(a)))


def reconstruction(system, reduced_y):
    map_rows = [[1 if i == j else 0 for j in range(len(reduced_y))]
                for i in range(len(system["rhs"]))]
    return {
        "system_sha256": sha_obj(system),
        "blocks_sha256": sha_obj(system["psd_blocks"]),
        "equations_sha256": sha_obj({"rhs": system["rhs"], "free_variables": system["free_variables"]}),
        "map": map_rows,
        "reduced_y": [q(v) for v in reduced_y],
    }


def make_manifest(claim_id, system, reduced_y, psd_factors):
    y_full = [sum(num(row[k]) * num(reduced_y[k]) for k in range(len(reduced_y)))
              for row in reconstruction(system, reduced_y)["map"]]
    dual = dot_rhs(system, y_full)
    cert = {
        "kind": "infeasibility_farkas",
        "y": [q(v) for v in y_full],
        "claimed_dual_objective": q(dual),
        "claimed_margin": q(-dual),
        "psd_factors": psd_factors,
    }
    return {
        "manifest_kind": "rational_farkas",
        "claim_id": claim_id,
        "claim_type": "exclusion_certificate",
        "system": system,
        "certificate": cert,
        "reconstruction": reconstruction(system, reduced_y),
    }


def selftest():
    system = system_obj()
    S = extract_S(system, Y)
    for name, expected in S.items():
        actual = rank_factor_matrix(FACTORS[name]["weights"], FACTORS[name]["vectors"])
        assert rationalize_equality(actual, expected), name
        assert dot_rhs(system, Y) == -1
    assert free_residuals(system, Y) == [0, 0]
    assert len(system["psd_blocks"]) == 2 and len(system["free_variables"]) == 2
    print("bridge selftest OK: 2 blocks, 3 equations, 2 free vars; dual=-1")
    for name in sorted(S):
        print(name, "S_b =", [[q(x) for x in row] for row in S[name]])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--write-dir", type=Path, default=Path("."))
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args()
    if args.selftest:
        selftest()
        return
    d = args.write_dir
    d.mkdir(parents=True, exist_ok=True)
    system = system_obj()
    good = make_manifest("pod5-r2-fixture-good", system, Y, FACTORS)
    (d / "fixture_system.json").write_text(json.dumps(system, indent=2) + "\n")
    (d / "fixture_manifest.json").write_text(json.dumps(good, indent=2) + "\n")
    # Tamper: only rhs becomes 0, so S_b, free equations, factors stay valid,
    # but the Farkas objective is 0 rather than strictly negative.
    bad_sys = copy.deepcopy(system)
    bad_sys["rhs"] = [0, 0, 0]
    bad = make_manifest("pod5-r2-fixture-tampered-rhs", bad_sys, Y, FACTORS)
    (d / "tampered_manifest.json").write_text(json.dumps(bad, indent=2) + "\n")
    S = extract_S(system, Y)
    out = {name: [[q(x) for x in row] for row in M] for name, M in S.items()}
    (d / "extracted_S.json").write_text(json.dumps(out, indent=2) + "\n")
    print("wrote fixture_system.json fixture_manifest.json tampered_manifest.json extracted_S.json")


if __name__ == "__main__":
    main()
