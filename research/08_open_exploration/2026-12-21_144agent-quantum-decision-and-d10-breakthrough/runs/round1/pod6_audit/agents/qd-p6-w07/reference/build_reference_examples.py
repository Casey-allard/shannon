#!/usr/bin/env python3
"""Deterministically build the qd-p6-w07 reference `rational_farkas` manifests.

All arithmetic is exact integer / rational-string arithmetic.  Canonical hashes
are computed here with an independent implementation of the canonical-JSON rule
(sort_keys=True, separators=(",", ":"), ensure_ascii=True, allow_nan=False,
UTF-8, SHA-256) and later cross-checked against
`checks/verify_rational_farkas.py --hash-system`.

Run:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
    reference/build_reference_examples.py
"""
from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent


def rat(x):
    """Canonical rational encoding: int if denominator 1, else reduced 'p/q' string."""
    f = Fraction(x)
    return f.numerator if f.denominator == 1 else f"{f.numerator}/{f.denominator}"


def canonical_json(obj):
    return json.dumps(obj, sort_keys=True, separators=(",", ":"),
                      ensure_ascii=True, allow_nan=False)


def sha_obj(obj):
    return hashlib.sha256(canonical_json(obj).encode("utf-8")).hexdigest()


def make_system(blocks, rhs, free_variables):
    return {"psd_blocks": blocks, "rhs": rhs, "free_variables": free_variables}


def block(name, size, coeffs):
    return {"name": name, "size": size, "constraint_coeffs": coeffs}


def reconstruction(system, map_rows, reduced_y):
    return {
        "map": map_rows,
        "reduced_y": reduced_y,
        "system_sha256": sha_obj(system),
        "blocks_sha256": sha_obj(system["psd_blocks"]),
        "equations_sha256": sha_obj({"rhs": system["rhs"],
                                     "free_variables": system["free_variables"]}),
    }


def manifest(claim_id, claim_type, system, certificate, rec, **extra):
    obj = {
        "manifest_kind": "rational_farkas",
        "claim_id": claim_id,
        "claim_type": claim_type,
        "system": system,
        "certificate": certificate,
        "reconstruction": rec,
    }
    obj.update(extra)
    return obj


# ---------------------------------------------------------------------------
# Reference 1: exclusion certificate via a symmetry-reduced multiplier map
# ---------------------------------------------------------------------------
# Variables: M = [[x00,x01],[x01,x11]] >= 0 (size 2), s >= 0 (size 1),
#            free scalar u.
# Equations (<C,X> is the full Frobenius sum sum_{ij} C_ij X_ij):
#   k=0:  x00 + x11 + 2 s + 3 u = 1
#   k=1:  x00 - x11       + 5 u = 1
#   k=2:  x01             + 0 u = 1/2
# Farkas multipliers y_full = (5/8, -3/8, -1):
#   S_M = (5/8) I + (-3/8) diag(1,-1) + (-1) [[0,1/2],[1/2,0]]
#       = [[1/4,-1/2],[-1/2,1]] = [1/2,-1]^T [1/2,-1]  >= 0
#   S_s = 2*(5/8) = 5/4 >= 0
#   u stationarity: 3*(5/8) + 5*(-3/8) + 0*(-1) = 0
#   y.rhs = 5/8 - 3/8 - 1/2 = -1/4 < 0
# The reduced dual is reduced_y = (1/8, -1/2), with map
#   map = [[5,0],[-3,0],[0,2]]  so  map @ reduced_y = (5/8, -3/8, -1).
EXCL_SYSTEM = make_system(
    blocks=[
        block("M", 2, [
            [[1, 0], [0, 1]],
            [[1, 0], [0, -1]],
            [[0, "1/2"], ["1/2", 0]],
        ]),
        block("s", 1, [
            [[2]],
            [[0]],
            [[0]],
        ]),
    ],
    rhs=[1, 1, "1/2"],
    free_variables=[{"name": "u", "coeffs": [3, 5, 0]}],
)
EXCL_MANIFEST = manifest(
    "qd-p6-w07-reference-exclusion",
    "exclusion_certificate",
    EXCL_SYSTEM,
    {
        "kind": "infeasibility_farkas",
        "claimed_dual_objective": "-1/4",
        "claimed_margin": "1/4",
        "psd_factors": {
            "M": {"weights": ["1"], "vectors": [["1/2", "-1"]]},
            "s": {"L": [[1]], "D": ["5/4"]},
        },
    },
    reconstruction(EXCL_SYSTEM, [[5, 0], [-3, 0], [0, 2]], ["1/8", "-1/2"]),
    target={
        "statement": "No (M,s,u) with M>=0, s>=0 satisfies the three listed equations.",
        "note": "Reference toy system illustrating the exact Farkas schema; not an alpha* claim.",
    },
    source={"pod": "pod6_audit", "agent": "qd-p6-w07",
            "method": "hand-designed exact rational reference fixture"},
)

# ---------------------------------------------------------------------------
# Reference 2: primal feasible certificate (size-2 PSD block + free variable)
# ---------------------------------------------------------------------------
# Variables: M = [[x00,x01],[x01,x11]] >= 0, s >= 0, free u.
# Equations:
#   k=0: x00 + x11 + s       = 3
#   k=1: x01       + 2 u     = 1/2
# Point: M = [[1,1/2],[1/2,1]] (eigen 3/2, 1/2), s = 1, u = 0.
PRIMAL_SYSTEM = make_system(
    blocks=[
        block("M", 2, [
            [[1, 0], [0, 1]],
            [[0, "1/2"], ["1/2", 0]],
        ]),
        block("s", 1, [
            [[1]],
            [[0]],
        ]),
    ],
    rhs=[3, "1/2"],
    free_variables=[{"name": "u", "coeffs": [0, 2]}],
)
PRIMAL_MANIFEST = manifest(
    "qd-p6-w07-reference-primal-feasible",
    "feasibility_certificate",
    PRIMAL_SYSTEM,
    {
        "kind": "feasibility_primal",
        "blocks": {"M": [[1, "1/2"], ["1/2", 1]], "s": [[1]]},
        "free_values": [0],
    },
    reconstruction(PRIMAL_SYSTEM, [[1, 0], [0, 1]], [0, 0]),
    target={
        "statement": "The system has the exact rational feasible point M=[[1,1/2],[1/2,1]], s=1, u=0.",
        "note": "A feasible point certifies feasibility, not exclusion.",
    },
    source={"pod": "pod6_audit", "agent": "qd-p6-w07",
            "method": "hand-designed exact rational reference fixture"},
)

# Edge case: feasibility certificate with R=0 reconstruction (map is L x 0).
PRIMAL_ZERO_MAP_MANIFEST = manifest(
    "qd-p6-w07-reference-primal-feasible-zero-map",
    "feasibility_certificate",
    PRIMAL_SYSTEM,
    PRIMAL_MANIFEST["certificate"],
    reconstruction(PRIMAL_SYSTEM, [[], []], []),
    target={"statement": "Edge case: R=0 reduced_y/map for a primal-only certificate."},
)

# ---------------------------------------------------------------------------
# Reference 3: exact objective gap encoded as Farkas infeasibility
# ---------------------------------------------------------------------------
# Toy SDP: max x subject to x >= 0 and x + s = 2, s >= 0  (so 0 <= x <= 2).
# Threshold T = 5/2: impose x >= T via slack t >= 0 and equation x - t = T.
# Infeasible; y = (1,-1) gives S_X = 0 >= 0, S_s = 1 >= 0, S_t = 1 >= 0,
# y.rhs = 2 - 5/2 = -1/2 < 0.  Exact objective gap T - 2 = 1/2.
OBJ_SYSTEM = make_system(
    blocks=[
        block("X", 1, [[[1]], [[1]]]),
        block("s", 1, [[[1]], [[0]]]),
        block("t", 1, [[[0]], [[-1]]]),
    ],
    rhs=[2, "5/2"],
    free_variables=[],
)
OBJ_MANIFEST = manifest(
    "qd-p6-w07-reference-objective-gap",
    "exclusion_certificate",
    OBJ_SYSTEM,
    {
        "kind": "infeasibility_farkas",
        "claimed_dual_objective": "-1/2",
        "claimed_margin": "1/2",
        "psd_factors": {
            "X": {"weights": [], "vectors": []},
            "s": {"L": [[1]], "D": [1]},
            "t": {"L": [[1]], "D": [1]},
        },
    },
    reconstruction(OBJ_SYSTEM, [[1, 0], [0, 1]], [1, -1]),
    target={
        "objective": "max x subject to x >= 0, x + s = 2, s >= 0 (optimum 2)",
        "threshold": "5/2",
        "certified_upper_bound": "5/2",
        "exact_gap": "1/2",
        "note": "Farkas infeasibility of {feasible x with x >= T} certifies x < T for every feasible x.",
    },
    source={"pod": "pod6_audit", "agent": "qd-p6-w07",
            "method": "threshold-slack encoding of an objective upper bound"},
)

# ---------------------------------------------------------------------------
# Adversarial fixture: non-PSD 3x3 slack accepted by v1.0.0 (PSD oracle bug)
# ---------------------------------------------------------------------------
# A = [[2,1,2],[1,2,0],[2,0,2]] is symmetric with det(A) = -2 < 0 (not PSD).
# The system { <A,X> = -1, X >= 0 } IS FEASIBLE: take u=(-3,1,2) (u^T A u = -2)
# and X = (1/2) u u^T >= 0; then <A,X> = (1/2) u^T A u = -1.
# With y=1, S = A (buggy oracle says PSD) and y.rhs = -1 < 0, so v1.0.0
# accepts this manifest as an exclusion certificate.  It must be rejected.
PSD_BUG_A = [[2, 1, 2], [1, 2, 0], [2, 0, 2]]
PSD_BUG_SYSTEM = make_system(
    blocks=[block("X", 3, [PSD_BUG_A])],
    rhs=[-1],
    free_variables=[],
)
PSD_BUG_MANIFEST = manifest(
    "qd-p6-w07-ADVERSARIAL-psd-oracle-bug",
    "exclusion_certificate",
    PSD_BUG_SYSTEM,
    {"kind": "infeasibility_farkas"},
    reconstruction(PSD_BUG_SYSTEM, [[1]], [1]),
    target={
        "statement": "Must be REJECTED: the supplied system is feasible (X=(1/2)uu^T, u=(-3,1,2)).",
        "note": "Regression fixture for the v1.0.0 symmetric_psd_evidence row-mutation bug.",
        "feasible_witness_X": [
            ["9/2", "-3/2", -3],
            ["-3/2", "1/2", 1],
            [-3, 1, 2],
        ],
    },
)

# ---------------------------------------------------------------------------
# Adversarial fixture: non-PSD 2x2 slack (ordinary rejection, sanity)
# ---------------------------------------------------------------------------
NONPSD_SYSTEM = make_system(
    blocks=[block("X", 2, [[[-1, 0], [0, 1]]])],
    rhs=[1],
    free_variables=[],
)
NONPSD_MANIFEST = manifest(
    "qd-p6-w07-ADVERSARIAL-nonpsd-2x2",
    "exclusion_certificate",
    NONPSD_SYSTEM,
    {"kind": "infeasibility_farkas"},
    reconstruction(NONPSD_SYSTEM, [[1]], [-1]),
    target={"statement": "Must be REJECTED: y=-1 gives S=diag(1,-1), not PSD; y.rhs=+1 also fails."},
)

# ---------------------------------------------------------------------------
# Adversarial fixture: float in unused metadata (accepted by v1.0.0 -> gap)
# ---------------------------------------------------------------------------
META_FLOAT_MANIFEST = json.loads(json.dumps(EXCL_MANIFEST))
META_FLOAT_MANIFEST["claim_id"] = "qd-p6-w07-META-float-in-unused-metadata"
META_FLOAT_MANIFEST["notes_float"] = 0.125
META_FLOAT_MANIFEST["target"]["float"] = 1.5
META_FLOAT_MANIFEST["source"]["float"] = 2.5

# ---------------------------------------------------------------------------
# Adversarial fixture: zero Farkas objective is inconclusive -> rejected
# ---------------------------------------------------------------------------
ZERO_OBJ_SYSTEM = make_system(
    blocks=[block("X", 1, [[[1]]])],
    rhs=[0],
    free_variables=[],
)
ZERO_OBJ_MANIFEST = manifest(
    "qd-p6-w07-ADVERSARIAL-zero-objective",
    "exclusion_certificate",
    ZERO_OBJ_SYSTEM,
    {"kind": "infeasibility_farkas"},
    reconstruction(ZERO_OBJ_SYSTEM, [[1]], [1]),
    target={"statement": "Must be REJECTED: y.rhs = 0 is not strictly negative."},
)


def write(path, obj):
    path.parent.mkdir(parents=True, exist_ok=True)
    text = json.dumps(obj, sort_keys=True, indent=1, allow_nan=False) + "\n"
    path.write_text(text, encoding="utf-8")


def main():
    files = {
        "exclusion_reference.json": EXCL_MANIFEST,
        "feasibility_primal_reference.json": PRIMAL_MANIFEST,
        "feasibility_primal_zero_map_edge.json": PRIMAL_ZERO_MAP_MANIFEST,
        "objective_gap_reference.json": OBJ_MANIFEST,
        "adversarial/psd_oracle_bug_bogus_exclusion.json": PSD_BUG_MANIFEST,
        "adversarial/nonpsd_2x2_rejected.json": NONPSD_MANIFEST,
        "adversarial/metadata_float_accepted_by_v1_0_0.json": META_FLOAT_MANIFEST,
        "adversarial/zero_objective_rejected.json": ZERO_OBJ_MANIFEST,
    }
    for rel, obj in files.items():
        write(HERE / rel, obj)
    index = {
        "files": sorted(files),
        "canonical_hashes": {
            "exclusion_system": reconstruction(EXCL_SYSTEM, [], [])["system_sha256"],
            "exclusion_blocks": reconstruction(EXCL_SYSTEM, [], [])["blocks_sha256"],
            "exclusion_equations": reconstruction(EXCL_SYSTEM, [], [])["equations_sha256"],
            "primal_system": reconstruction(PRIMAL_SYSTEM, [], [])["system_sha256"],
            "objective_gap_system": reconstruction(OBJ_SYSTEM, [], [])["system_sha256"],
            "psd_bug_system": reconstruction(PSD_BUG_SYSTEM, [], [])["system_sha256"],
        },
    }
    (HERE / "INDEX.json").write_text(
        json.dumps(index, sort_keys=True, indent=1) + "\n", encoding="utf-8")
    print(json.dumps(index, sort_keys=True, indent=1))


if __name__ == "__main__":
    main()
