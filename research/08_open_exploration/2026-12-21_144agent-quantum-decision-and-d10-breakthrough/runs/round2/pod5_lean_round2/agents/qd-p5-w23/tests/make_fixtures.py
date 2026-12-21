#!/usr/bin/env python3
"""Deterministic small rational_farkas fixtures for qd-p5-w23 Round 2.

Main accepted fixture: 3 PSD blocks (sizes 2,2,1), 2 free variables (z,w),
4 equations, non-identity reduced map 4x2 with y = map @ reduced_y = (1,2,1,2),
mixed L/D and weights/vectors psd_factors, y.rhs = -1 < 0.
Tampered variants exercise hash, stationarity, rhs sign, PSD, factors and
reduced-multiplier rejection.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
FIX = HERE.parent / "fixtures"
FIX.mkdir(parents=True, exist_ok=True)


def canon(obj) -> bytes:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=True,
                      allow_nan=False).encode("utf-8")


def sha(obj) -> str:
    return hashlib.sha256(canon(obj)).hexdigest()


def m(rows):
    return [[str(x) for x in row] for row in rows]


def z(n):
    return m([[0] * n for _ in range(n)])


def build_system():
    L = 4
    b1 = [m([[4, 2], [2, 5]])] + [z(2)] * 3
    b2 = [m([[1, 0], [0, 1]])] + [z(2)] * 3
    b3 = [m([[2]])] + [z(1)] * 3
    return {
        "psd_blocks": [
            {"name": "B1", "size": 2, "constraint_coeffs": b1},
            {"name": "B2", "size": 2, "constraint_coeffs": b2},
            {"name": "B3", "size": 1, "constraint_coeffs": b3},
        ],
        "rhs": ["0", "2", "-3", "-1"],
        "free_variables": [
            {"name": "z", "coeffs": ["1", "1", "-1", "-1"]},
            {"name": "w", "coeffs": ["1", "0", "-1", "0"]},
        ],
    }


MAP = [["1", "0"], ["0", "1"], ["1", "0"], ["0", "1"]]
RED = ["1", "2"]


def manifest(system, certificate, claim_id, map_=None, red=None):
    mp = MAP if map_ is None else map_
    rd = RED if red is None else red
    recon = {
        "map": mp,
        "reduced_y": rd,
        "system_sha256": sha(system),
        "blocks_sha256": sha(system["psd_blocks"]),
        "equations_sha256": sha({"rhs": system["rhs"], "free_variables": system["free_variables"]}),
    }
    return {
        "manifest_kind": "rational_farkas",
        "claim_id": claim_id,
        "claim_type": "exclusion_certificate",
        "system": system,
        "certificate": certificate,
        "reconstruction": recon,
    }


FACTORS = {
    "B1": {"L": [["1", "0"], ["1/2", "1"]], "D": ["4", "4"]},
    "B2": {"weights": ["1", "1"], "vectors": [["1", "0"], ["0", "1"]]},
    "B3": {"L": [["1"]], "D": ["2"]},
}


def main():
    system = build_system()
    cert = {
        "kind": "infeasibility_farkas",
        "psd_factors": FACTORS,
        "claimed_dual_objective": "-1",
        "claimed_margin": "1",
    }
    mainm = manifest(system, cert, "qd-p5-w23-fixture-main")
    files = {"main_multiblock_freevars.json": mainm}

    # accepted variant: explicit y and no psd_factors (exporter must synthesize LDL SOS)
    files["accepted_no_factors_explicit_y.json"] = manifest(
        system,
        {"kind": "infeasibility_farkas", "y": ["1", "2", "1", "2"]},
        "qd-p5-w23-fixture-no-factors",
    )

    # tampered rhs sign: move rhs[0] to 10, recompute hashes; y.rhs = +9
    s_bad_rhs = build_system()
    s_bad_rhs["rhs"] = ["10", "2", "-3", "-1"]
    files["tampered_rhs.json"] = manifest(s_bad_rhs, cert, "qd-p5-w23-tampered-rhs")

    # tampered stationarity: change z coefficients, recompute hashes
    s_bad_stat = build_system()
    s_bad_stat["free_variables"][0]["coeffs"] = ["1", "1", "-1", "0"]
    files["tampered_stationarity.json"] = manifest(
        s_bad_stat, cert, "qd-p5-w23-tampered-stationarity")

    # tampered PSD: make S1 indefinite and omit factors; recompute hashes
    s_bad_psd = build_system()
    s_bad_psd["psd_blocks"][0]["constraint_coeffs"][0] = m([[1, 2], [2, 1]])
    files["tampered_nonpsd.json"] = manifest(
        s_bad_psd, {"kind": "infeasibility_farkas"},
        "qd-p5-w23-tampered-nonpsd")

    # tampered hash: do not touch system; corrupt blocks_sha256
    bad_hash = json.loads(json.dumps(mainm))
    bad_hash["claim_id"] = "qd-p5-w23-tampered-hash"
    bad_hash["reconstruction"]["blocks_sha256"] = "0" * 64
    files["tampered_hash.json"] = bad_hash

    # tampered factor: wrong positive D for B1
    bad_factor = json.loads(json.dumps(mainm))
    bad_factor["claim_id"] = "qd-p5-w23-tampered-factor"
    bad_factor["certificate"]["psd_factors"]["B1"]["D"] = ["4", "1"]
    files["tampered_factor.json"] = bad_factor

    # tampered reduced_y: y=(0,2,0,2) no longer gives negative objective
    files["tampered_reduced_y.json"] = manifest(
        system, cert, "qd-p5-w23-tampered-reduced-y",
        red=["0", "2"])

    # tampered map dimensions
    files["tampered_map_shape.json"] = manifest(
        system, cert, "qd-p5-w23-tampered-map-shape",
        map_=[["1", "0"], ["0", "1"], ["1", "0"]])

    for name, obj in files.items():
        (FIX / name).write_text(json.dumps(obj, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        print("wrote", name)


if __name__ == "__main__":
    main()
