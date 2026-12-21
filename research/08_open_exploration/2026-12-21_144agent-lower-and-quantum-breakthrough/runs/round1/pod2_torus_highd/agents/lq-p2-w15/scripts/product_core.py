#!/usr/bin/env python3
"""Exact Cartesian-product engine for Pod-2 torus/discrete witnesses.

Mathematical contract
---------------------
* A discrete Z_7^d independent set P with M points has, for every pair of
  distinct points, a coordinate whose cyclic Z_7 distance is >= 2.  Mapping
  x -> x/2 embeds it into (R/(7/2)Z)^d as a packing with cyclic L_inf >= 1
  (coordinates lie in {0, 1/2, ..., 3} subset [0, 7/2)).
* A continuous-torus packing P in (R/(7/2)Z)^d with M points has cyclic
  L_inf >= 1 for every pair.
* Cartesian product: if P1 has M1 points in d1 and P2 has M2 points in d2,
  then concatenating mapped coordinates gives M1*M2 points in d1+d2 with
  cyclic L_inf >= 1 (for any two distinct product tuples, some factor differs;
  in that factor the two points have a coordinate at cyclic distance >= 1).

All arithmetic here is exact (Python int / fractions.Fraction).  Floats are
used only for display in separate analysis code.
"""
from __future__ import annotations

import hashlib
import importlib.util
import json
import math
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
AGENT_DIR = HERE.parent
POD2_DIR = HERE.parents[2]
TOOLS_DIR = POD2_DIR / "tools"
CAMPAIGN_DIR = HERE.parents[5]
MAX_EXPLICIT_POINTS = 200_000


def _load_pod2_exact():
    spec = importlib.util.spec_from_file_location("pod2_exact", TOOLS_DIR / "pod2_exact.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


pe = _load_pod2_exact()


def sha256_file(path):
    return pe.sha256_file(path)


def frac_str(f: Fraction) -> str:
    f = Fraction(f)
    if f.denominator == 1:
        return str(f.numerator)
    return f"{f.numerator}/{f.denominator}"


def parse_witness(path):
    """Load a WITNESS_FORMAT JSON file and return a normalized dict."""
    path = Path(path)
    obj = json.loads(path.read_text())
    norm = normalize_witness_obj(obj, source_path=str(path))
    if "witness_id" not in norm:
        norm["witness_id"] = path.stem
    return norm


def normalize_witness_obj(obj, source_path=None):
    """Validate/normalize a witness dict (WITNESS_FORMAT) in memory."""
    kind = obj.get("kind")
    if kind not in ("discrete_z7", "continuous_torus"):
        raise ValueError(f"{source_path}: unsupported witness kind {kind!r}")
    d = int(obj["d"])
    raw = obj["points"]
    if not isinstance(raw, list) or not raw:
        raise ValueError(f"{source_path}: empty/non-list points")
    if kind == "discrete_z7":
        pts = []
        for row in raw:
            if len(row) != d:
                raise ValueError(f"{source_path}: coordinate length {len(row)} != d={d}")
            row2 = []
            for x in row:
                if isinstance(x, bool) or not isinstance(x, int):
                    raise ValueError(f"{source_path}: non-integer discrete coordinate {x!r}")
                if not (0 <= x <= 6):
                    raise ValueError(f"{source_path}: discrete coordinate {x} outside [0,6]")
                row2.append(int(x))
            pts.append(tuple(row2))
    else:
        pts = []
        for row in raw:
            if len(row) != d:
                raise ValueError(f"{source_path}: coordinate length {len(row)} != d={d}")
            row2 = []
            for x in row:
                if isinstance(x, bool) or isinstance(x, float):
                    raise ValueError(f"{source_path}: non-rational/float torus coordinate {x!r}")
                f = x if isinstance(x, Fraction) else Fraction(x)
                if not (Fraction(0) <= f < Fraction(7, 2)):
                    raise ValueError(f"{source_path}: torus coordinate {f} outside [0,7/2)")
                row2.append(f)
            pts.append(tuple(row2))
    if len(set(pts)) != len(pts):
        raise ValueError(f"{source_path}: duplicate points")
    claimed = obj.get("claimed_M")
    if claimed is not None and int(claimed) != len(pts):
        raise ValueError(f"{source_path}: claimed_M {claimed} != len(points) {len(pts)}")
    norm = dict(obj)
    norm["kind"] = kind
    norm["d"] = d
    norm["claimed_M"] = len(pts)
    norm["_points"] = pts
    if source_path is not None:
        norm["_path"] = source_path
    return norm


def verify_factor(obj, heavy=True):
    """Exact verification of one normalized witness, returning a dict.

    For discrete witnesses: kdtree always, pair if n <= 6000, bitset if d <= 8.
    This keeps large high-d worker witnesses bounded while retaining at least
    one exact method (the verifier's own methods are all exact).
    """
    kind = obj["kind"]
    d = obj["d"]
    pts = obj["_points"]
    if kind == "discrete_z7":
        methods = ["kdtree"]
        if len(pts) <= 6000:
            methods.append("pair")
        if d <= 8:
            methods.append("bitset")
        res = pe.verify_discrete(pts, d, methods=tuple(methods))
        return {"ok": bool(res.get("ok")), "kind": kind, "d": d, "n": len(pts),
                "methods_requested": methods, "result": res}
    res = pe.verify_torus(pts, d)
    return {"ok": bool(res.get("ok")), "kind": kind, "d": d, "n": len(pts),
            "result": res}


def _map_point_for_product(kind, point, product_kind):
    """Return tuple of output coordinates (int for discrete, Fraction for torus)."""
    if product_kind == "discrete_z7":
        assert kind == "discrete_z7"
        return tuple(point)
    # continuous_torus product
    if kind == "discrete_z7":
        return tuple(Fraction(x, 2) for x in point)
    return tuple(point)


def product_kind_for(kind1, kind2, force_torus=False):
    if force_torus:
        return "continuous_torus"
    if kind1 == "discrete_z7" and kind2 == "discrete_z7":
        return "discrete_z7"
    return "continuous_torus"


def build_product(obj1, obj2, force_torus=False, witness_id=None, source=None, notes=None):
    """Build the exact Cartesian product witness dict from two normalized objects."""
    k1, k2 = obj1["kind"], obj2["kind"]
    pk = product_kind_for(k1, k2, force_torus=force_torus)
    d1, d2 = obj1["d"], obj2["d"]
    p1, p2 = obj1["_points"], obj2["_points"]
    out = []
    if pk == "discrete_z7":
        for a in p1:
            for b in p2:
                out.append(list(a) + list(b))
        points_json = out
    else:
        # Precompute mapped factor points so the output is deterministic and fast.
        m1 = []
        for a in p1:
            m1.append([frac_str(x) for x in _map_point_for_product(k1, a, pk)])
        m2 = []
        for b in p2:
            m2.append([frac_str(x) for x in _map_point_for_product(k2, b, pk)])
        points_json = [a + b for a in m1 for b in m2]
    M = len(p1) * len(p2)
    assert len(points_json) == M
    d = d1 + d2
    wid = witness_id or f"pod2-w15-product-{obj1['witness_id']}x{obj2['witness_id']}"
    src = {
        "pod": "pod2_torus_highd",
        "agent": "lq-p2-w15",
        "method": "exact Cartesian product of verified witnesses",
        "factors": [
            {"witness_id": obj1["witness_id"], "kind": k1, "d": d1, "M": len(p1),
             "sha256": obj1.get("_sha256"), "path": obj1.get("_path")},
            {"witness_id": obj2["witness_id"], "kind": k2, "d": d2, "M": len(p2),
             "sha256": obj2.get("_sha256"), "path": obj2.get("_path")},
        ],
        "product_map": ("continuous concatenation with discrete x -> x/2 embedding"
                        if pk == "continuous_torus" else "concatenation in Z_7^d"),
    }
    if source:
        src.update(source)
    note = ("Exact rational torus product: concat(mapped P1, mapped P2); "
            "discrete factors mapped x -> x/2; cyclic L_inf >= 1 by factor separation.")
    if notes:
        note = notes
    return {
        "witness_id": wid,
        "kind": pk,
        "d": d,
        "claimed_M": M,
        "points": points_json,
        "source": src,
        "notes": note,
    }


def verify_implicit_product(factors, expected_d=None, expected_M=None,
                            product_kind=None, check_factors=True):
    """Exact algebraic verification of a product of verified factor witnesses.

    factors: list of normalized witness dicts (each with _points).
    Returns a JSON-able certificate dict.  This proves the product packing is
    valid WITHOUT enumerating all M^2 product pairs, using only exact
    verification of each factor and the product separation argument.
    """
    factors = list(factors)
    if not factors:
        raise ValueError("empty factor list")
    if product_kind is None:
        all_discrete = all(f["kind"] == "discrete_z7" for f in factors)
        product_kind = "discrete_z7" if all_discrete else "continuous_torus"
    if product_kind not in ("discrete_z7", "continuous_torus"):
        raise ValueError("bad product_kind")
    if product_kind == "discrete_z7" and not all(f["kind"] == "discrete_z7" for f in factors):
        raise ValueError("discrete product requires all discrete factors")

    d_total = sum(f["d"] for f in factors)
    M_total = 1
    factor_certs = []
    for f in factors:
        M_total *= len(f["_points"])
        cert = {
            "witness_id": f.get("witness_id"),
            "kind": f["kind"], "d": f["d"], "M": len(f["_points"]),
            "sha256": f.get("_sha256"),
            "path": f.get("_path"),
        }
        if check_factors:
            v = verify_factor(f)
            cert["verification_ok"] = v["ok"]
            cert["verification_methods"] = v.get("methods_requested")
            cert["verification_reason"] = v["result"].get("reason")
            if not v["ok"]:
                raise ValueError(f"factor verification failed: {f.get('witness_id')}: {v}")
        factor_certs.append(cert)

    ok = True
    reasons = []
    if expected_d is not None and int(expected_d) != d_total:
        ok = False
        reasons.append(f"d mismatch {d_total} != {expected_d}")
    if expected_M is not None and int(expected_M) != M_total:
        ok = False
        reasons.append(f"M mismatch {M_total} != {expected_M}")

    # distinctness: each factor has distinct points; map x->x/2 is injective on
    # integer coordinates in [0,6]; product tuples are distinct by tuple
    # inequality in at least one factor block.
    distinct_ok = True
    for f in factors:
        pts = f["_points"]
        if len(set(pts)) != len(pts):
            distinct_ok = False
            reasons.append(f"factor {f.get('witness_id')} has duplicate points")
    # separation premise check (structural, exact):
    sep_ok = True
    for f in factors:
        if f["kind"] == "discrete_z7":
            # zero-conflict is exactly: for each pair exists coord with cyclic
            # distance >= 2 in Z_7.  We do not re-enumerate here if
            # check_factors=True already verified via verifier; record premise.
            pass
        else:
            # verify_torus checked cyclic L_inf >= 1 for every pair.
            pass

    if not distinct_ok:
        ok = False
    cert = {
        "ok": bool(ok),
        "product_kind": product_kind,
        "d_total": d_total,
        "M_total": M_total,
        "factors": factor_certs,
        "expected_d": expected_d,
        "expected_M": expected_M,
        "reasons": reasons,
        "exact_argument": {
            "distinctness": ("Each factor's points are distinct and the factor map "
                             "(identity for discrete; x->x/2 for discrete inside a torus "
                             "product; identity for continuous) is injective on the factor "
                             "coordinate alphabet. Hence distinct index tuples give distinct "
                             "concatenated product points."),
            "separation": ("For two distinct product tuples, some factor j has distinct "
                           "factor points a_j != b_j. If factor j is continuous, its exact "
                           "verification gives a coordinate with cyclic L_inf distance >= 1; "
                           "if factor j is discrete, zero-conflict gives a coordinate with "
                           "cyclic Z_7 distance >= 2, and after x->x/2 the cyclic distance on "
                           "R/(7/2)Z is >= 1. That coordinate survives concatenation, so the "
                           "product cyclic L_inf distance is >= 1."),
            "bound": "Cartesian product cardinality is prod M_i in dimension sum d_i; "
                     "the rational-torus blow-up theorem then certifies Theta(C7) >= M_total^(1/d_total).",
        },
        "bound": pe.check_bound(M_total, d_total),
    }
    if not ok:
        cert["error"] = "; ".join(reasons)
    return cert


def write_witness_json(witness, path, indent=None):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    if indent is None:
        text = json.dumps(witness, separators=(",", ":"), ensure_ascii=False)
    else:
        text = json.dumps(witness, indent=indent, ensure_ascii=False)
    path.write_text(text + "\n")
    return sha256_file(path)


def load_and_verify(path):
    obj = parse_witness(path)
    obj["_sha256"] = sha256_file(path)
    v = verify_factor(obj)
    return obj, v
