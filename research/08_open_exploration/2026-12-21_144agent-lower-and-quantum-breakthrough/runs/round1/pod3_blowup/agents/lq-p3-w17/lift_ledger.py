#!/usr/bin/env python3
"""Lift ledger + exact baseline thresholds for Pod 3 worker lq-p3-w17.

Inputs
------
* The five verified campaign seed code files `seeds/d{4,5,6,7,8}_M*.txt`
  (read-only inputs).  Parsers ignore blank lines and lines beginning with '#'.
* Optional extra witness JSON files (pluggable for Round 2), following
  WITNESS_FORMAT.md: `discrete_z7`, `continuous_torus`, or a compact generator
  carrying `claimed_M`.  Extra files can be a single witness object, a JSON
  list of witness objects, or an object with a `witnesses` list.

What is computed
----------------
* For every witness (d, M): a certified root interval [lo, hi] with
  hi - lo <= 10^-30 (rootcert.py), the exact integer comparison to the
  baseline B = 32588407547461085 / 10^16, and the exact auxiliary comparison to
  the algebraic vartheta(C7).
* Ranking of single witnesses by exact rate comparison
  M1^(1/d1) > M2^(1/d2)  <=>  M1^d2 > M2^d1.
* Product optimizer: for arbitrary finite Cartesian products of witnesses the
  exact size is the product of sizes and the dimension the sum of dimensions.
  The rate of a product is the weighted geometric mean of factor rates with
  weights k_i d_i / sum_j k_j d_j, hence it never exceeds the best factor rate.
  We give the proof and verify it with exact integer arithmetic for every
  multiplicity vector up to `--max-product-copies` and for deterministic random
  large multiplicities.
* Recorded lift transformations with known dimension/size effects, evaluated
  whenever applicable to the supplied witnesses (identity, trivial coordinate
  embedding, strong powers, binary Cartesian products, Gao binary gadget
  product when a gadget profile is supplied).
* Exact thresholds M_min(d) = floor(B^d) + 1 = floor(C^d / 10^(16 d)) + 1 for
  d = 1..24, plus the auxiliary vartheta thresholds floor(vartheta^d) + 1.

Outputs (written next to this script by default)
-----------------------------------------------
* root_ledger.json
* thresholds.json
"""
from __future__ import annotations

import argparse
import functools
import hashlib
import itertools
import json
import os
import random
import re
import sys
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
CAMPAIGN_ROOT = HERE.parents[4]  # .../2026-12-21_144agent-lower-and-quantum-breakthrough
SEEDS_DIR = CAMPAIGN_ROOT / "seeds"

sys.path.insert(0, str(HERE))
import rootcert  # noqa: E402

K_CERT = 30  # root interval width <= 10^-30
DIGITS = 36  # decimal display digits


# ---------------------------------------------------------------------------
# Hashing / parsing
# ---------------------------------------------------------------------------
def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def parse_seed_file(path: Path):
    """Parse an integer-coordinate Z7^d seed file; ignore blank and '#' lines."""
    pts = []
    raw = path.read_text(encoding="utf-8")
    for lineno, line in enumerate(raw.splitlines(), 1):
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        try:
            coords = tuple(int(tok) for tok in s.split())
        except ValueError as exc:
            raise ValueError(f"{path}:{lineno}: non-integer token") from exc
        pts.append(coords)
    return pts


def check_discrete_structure(points, d, claimed_M=None):
    """Structural exact checks (cheap, no pairwise loops)."""
    if claimed_M is not None and len(points) != claimed_M:
        raise ValueError(f"claimed_M={claimed_M} != len(points)={len(points)}")
    for i, p in enumerate(points):
        if len(p) != d:
            raise ValueError(f"point {i} has length {len(p)} != d={d}")
        for x in p:
            if isinstance(x, bool) or not isinstance(x, int) or not (0 <= x <= 6):
                raise ValueError(f"point {i} has non-integer or out-of-range coordinate {x!r}")
    if len(set(points)) != len(points):
        raise ValueError("duplicate points in discrete witness")


def check_discrete_zero_conflict(points, d, chunk=128):
    """Exact pairwise zero-conflict check using numpy int16 broadcasting.

    Two distinct points conflict iff every coordinate has cyclic distance <= 1.
    Returns (ok, first_conflict_pair_or_None, pairs_checked).
    """
    import numpy as np

    arr = np.array(points, dtype=np.int16)
    M = arr.shape[0]
    if arr.shape[1] != d:
        raise ValueError("dimension mismatch")
    if len(set(points)) != M:
        return False, (0, 0), 0
    for start in range(0, M, chunk):
        end = min(start + chunk, M)
        diff = np.abs(arr[start:end, None, :] - arr[None, :, :])
        dist = np.minimum(diff, 7 - diff)
        conflict = np.all(dist <= 1, axis=2)
        for local in range(end - start):
            conflict[local, start + local] = False
        if conflict.any():
            loc, j = np.argwhere(conflict)[0]
            return False, (int(start + loc), int(j)), M * (M - 1) // 2
    return True, None, M * (M - 1) // 2


def _normalise_extra_item(item, source_path: Path, index: int):
    """Turn a witness JSON object into a ledger witness record."""
    if not isinstance(item, dict):
        raise ValueError(f"{source_path}: witness #{index} is not an object")
    kind = item.get("kind", "unknown")
    d = item.get("d")
    if isinstance(d, bool) or not isinstance(d, int) or d < 1:
        raise ValueError(f"{source_path}: witness #{index} has invalid d={d!r}")
    representation = item.get("representation", "materialised")
    points = item.get("points")
    if points is not None:
        M = len(points)
        if "claimed_M" in item and item["claimed_M"] != M:
            raise ValueError(
                f"{source_path}: witness #{index} claimed_M={item['claimed_M']} != len(points)={M}"
            )
        if kind == "discrete_z7":
            check_discrete_structure([tuple(p) for p in points], d, M)
    else:
        M = item.get("claimed_M")
        if isinstance(M, bool) or not isinstance(M, int) or M < 1:
            raise ValueError(
                f"{source_path}: witness #{index} has no points and no positive claimed_M"
            )
    wid = item.get("witness_id") or f"{source_path.stem}-{index}"
    canon = json.dumps(item, sort_keys=True, separators=(",", ":")).encode("utf-8")
    rec = {
        "witness_id": wid,
        "kind": kind,
        "d": d,
        "M": M,
        "representation": representation,
        "source": "external_json",
        "path": str(source_path),
        "sha256": sha256_bytes(canon),
        "claimed_M_checked": points is not None,
        "notes": item.get("notes", ""),
        "raw_source": item.get("source"),
    }
    if representation == "compact_generator":
        rec["compact_generator"] = item.get("generator", item.get("compact_generator", True))
    if isinstance(item.get("gao_profile"), dict):
        prof = item["gao_profile"]
        for key in ("a", "t", "s", "o", "h", "v"):
            if key not in prof or isinstance(prof[key], bool) or not isinstance(prof[key], int):
                raise ValueError(f"{source_path}: gao_profile missing integer {key}")
        rec["gao_profile"] = {k: int(prof[k]) for k in ("a", "t", "s", "o", "h", "v")}
    return rec


def load_seed_witnesses(seeds_dir: Path):
    records = []
    if not seeds_dir.is_dir():
        raise FileNotFoundError(f"seeds dir not found: {seeds_dir}")
    files = sorted(
        seeds_dir.glob("d*_M*.txt"),
        key=lambda p: (int(re.search(r"d(\d+)_M", p.name).group(1)), p.name),
    )
    if not files:
        raise FileNotFoundError(f"no seed files d*_M*.txt in {seeds_dir}")
    for path in files:
        m = re.fullmatch(r"d(\d+)_M(\d+)\.txt", path.name)
        if not m:
            continue
        d = int(m.group(1))
        declared_M = int(m.group(2))
        pts = parse_seed_file(path)
        check_discrete_structure(pts, d, declared_M)
        try:
            rel = str(path.resolve().relative_to(CAMPAIGN_ROOT.resolve()))
        except ValueError:
            rel = str(path)
        records.append(
            {
                "witness_id": f"seed-d{d}-M{declared_M}",
                "kind": "discrete_z7",
                "d": d,
                "M": declared_M,
                "representation": "materialised",
                "source": "campaign_seeds_read_only",
                "path": rel,
                "sha256": sha256_file(path),
                "claimed_M_checked": True,
                "notes": "starting record coordinates from campaign seeds/README.md",
                "points_count_checked": len(pts),
            }
        )
    return records


def load_extra_witnesses(paths):
    records = []
    for pstr in paths:
        path = Path(pstr)
        data = json.loads(path.read_text(encoding="utf-8"))
        if isinstance(data, list):
            items = data
        elif isinstance(data, dict) and isinstance(data.get("witnesses"), list):
            items = data["witnesses"]
        else:
            items = [data]
        for i, item in enumerate(items):
            records.append(_normalise_extra_item(item, path, i))
    return records


# ---------------------------------------------------------------------------
# Exact rate tools
# ---------------------------------------------------------------------------
def compare_rates(d1, M1, d2, M2):
    """Exact sign of M1^(1/d1) - M2^(1/d2): compare M1^d2 with M2^d1."""
    lhs = pow(M1, d2)
    rhs = pow(M2, d1)
    return (lhs > rhs) - (lhs < rhs)


def rate_sort_key(rec):
    return rec


class RateCmp:
    def __init__(self, ref=None):
        self.ref = ref

    def __call__(self, a, b):
        # descending rate: b before a if rate(b) > rate(a)
        c = compare_rates(a["d"], a["M"], b["d"], b["M"])
        return -c


def witness_rate_record(w: dict):
    d, M = w["d"], w["M"]
    lo, hi = rootcert.root_interval(M, d, K_CERT)
    bs = rootcert.compare_to_baseline_sign(M, d)
    vs = rootcert.compare_to_vartheta_sign(M, d)
    return {
        **w,
        "rate": {
            "k": K_CERT,
            "decimal_lo": rootcert.fraction_to_decimal(lo, DIGITS, round_up=False),
            "decimal_hi": rootcert.fraction_to_decimal(hi, DIGITS, round_up=True),
            "interval_lo_num": str(lo.numerator),
            "interval_lo_den": str(lo.denominator),
            "interval_hi_num": str(hi.numerator),
            "interval_hi_den": str(hi.denominator),
            "baseline_sign_exact": bs,
            "beats_baseline_exact": bs > 0,
            "above_vartheta_exact_auxiliary": vs > 0,
        },
    }


def best_witness(witnesses):
    """Exact argmax of M^(1/d).  Raises if no witnesses."""
    if not witnesses:
        raise ValueError("empty witness set")
    best = witnesses[0]
    for w in witnesses[1:]:
        if compare_rates(w["d"], w["M"], best["d"], best["M"]) > 0:
            best = w
    ties = [
        w["witness_id"]
        for w in witnesses
        if compare_rates(w["d"], w["M"], best["d"], best["M"]) == 0
    ]
    return best, ties


# ---------------------------------------------------------------------------
# Product optimizer
# ---------------------------------------------------------------------------
def verify_product_bound(witnesses, best, max_copies=10, random_samples=120, seed=20261221):
    """Exact verification that finite products never exceed the best factor rate.

    For multiplicity vector k, product rate is N^(1/D), N = prod M_i^k_i,
    D = sum k_i d_i.  Against best factor (d*, M*) we test
        N^(1/D) <= M*^(1/d*)  <=>  N^d* <= M*^D.
    """
    n = len(witnesses)
    if n == 0:
        return {"ok": True, "checks": 0}
    dstar, Mstar = best["d"], best["M"]
    dims = [w["d"] for w in witnesses]
    sizes = [w["M"] for w in witnesses]

    checked = 0
    equal = 0
    strict = 0
    equality_examples = []
    power = [1] * n

    for total in range(1, max_copies + 1):
        for comb in itertools.combinations_with_replacement(range(n), total):
            D = 0
            N = 1
            counts = [0] * n
            for i in comb:
                D += dims[i]
                N *= sizes[i]
                counts[i] += 1
            lhs = pow(N, dstar)
            rhs = pow(Mstar, D)
            if lhs > rhs:
                return {
                    "ok": False,
                    "failure": {
                        "counts": counts,
                        "D": D,
                        "N": str(N),
                        "N_pow_dstar": str(lhs),
                        "Mstar_pow_D": str(rhs),
                    },
                    "checks": checked + 1,
                }
            checked += 1
            if lhs == rhs:
                equal += 1
                if len(equality_examples) < 8:
                    equality_examples.append({"counts": counts, "D": D})
            else:
                strict += 1

    # Deterministic random large multiplicities (exact integer check only).
    rng = random.Random(seed)
    random_checked = 0
    random_equal = 0
    max_total = 0
    for _ in range(random_samples):
        total = rng.randint(max_copies + 1, max_copies + 24)
        max_total = max(max_total, total)
        counts = [0] * n
        D = 0
        N = 1
        for _ in range(total):
            i = rng.randrange(n)
            counts[i] += 1
            D += dims[i]
            N *= sizes[i]
        lhs = pow(N, dstar)
        rhs = pow(Mstar, D)
        if lhs > rhs:
            return {
                "ok": False,
                "failure": {"counts": counts, "D": D, "N": str(N)},
                "checks": checked + random_checked + 1,
            }
        random_checked += 1
        if lhs == rhs:
            random_equal += 1

    return {
        "ok": True,
        "best_factor": {"witness_id": best["witness_id"], "d": dstar, "M": Mstar},
        "exhaustive_max_copies": max_copies,
        "exhaustive_checks": checked,
        "exhaustive_equal": equal,
        "exhaustive_strict": strict,
        "exhaustive_equality_examples": equality_examples,
        "random_samples": random_checked,
        "random_max_total_copies": max_total,
        "random_equal": random_equal,
        "criterion": "N^(d*) <= M*^D for N=prod M_i^k_i, D=sum k_i d_i",
    }


# ---------------------------------------------------------------------------
# Transformation registry
# ---------------------------------------------------------------------------
LITERATURE_TRANSFORMS = [
    {
        "name": "cartesian_product",
        "arity": 2,
        "dimension": "D = d1 + d2",
        "size": "N = M1 * M2",
        "rate": "(rate1^(d1) rate2^(d2))^(1/(d1+d2)) = weighted geometric mean <= max(rate1,rate2)",
        "provenance": "standard: I1 x I2 is independent in G1 boxtimes G2",
        "verified_for": "all witnesses",
    },
    {
        "name": "strong_power_k",
        "arity": 1,
        "dimension": "D = k*d",
        "size": "N = M**k",
        "rate": "unchanged: N^(1/D) = M^(1/d)",
        "provenance": "k-fold Cartesian product / block lemma",
        "verified_for": "all witnesses",
    },
    {
        "name": "embed_trivial_coordinate",
        "arity": 1,
        "dimension": "D = d + 1",
        "size": "N = M",
        "rate": "M^(1/(d+1)) <= M^(1/d) (non-increasing for M >= 1)",
        "provenance": "append coordinate 0; pairwise separations preserved",
        "verified_for": "all witnesses",
    },
    {
        "name": "gao_binary_profile",
        "arity": 2,
        "dimension": "D = d1 + d2",
        "size": "a12 = (a1-t1)(a2-t2) + t1*s2 + s1*t2",
        "profile": {
            "t12": "t1*o2 + o1*t2",
            "s12": "s1*s2",
            "o12": "o1*o2 + (h1+v1)(h2+v2)",
            "h12": "h1*o2 + o1*v2",
            "v12": "v1*o2 + o1*h2",
        },
        "rate": "a12^(1/(d1+d2)); code size a alone is not the whole state",
        "provenance": "public literature: arXiv:2608.30273 Lemma 1 (Gao product); NOT locally verified from seeds",
        "verified_for": "only witnesses carrying a verified gao_profile (none among seeds)",
    },
    {
        "name": "heterogeneous_gao_profile",
        "arity": 2,
        "dimension": "D = d1 + d2",
        "size": "a12 = (a1-t1)(a2-t2) + t1*s2 + s1*t2 (unchanged from Gao product)",
        "profile": {
            "t12": "t1*o2 + o1*t2",
            "s12_het": "j0*o2 + jH*h2 + jV*v2",
            "o12_het": "o0*o2 + qH*h2 + qV*v2",
            "h12_het": "h0*o2 + (jV-qV)*v2",
            "v12_het": "v0*o2 + (jH-qH)*h2",
        },
        "provenance": "public literature: arXiv:2608.30273 Theorem 1; requires auxiliary codebooks J0,JH,JV and finite counts; NOT locally verified",
        "verified_for": "none among seeds",
    },
    {
        "name": "itty_two_copy",
        "arity": 1,
        "dimension": "D = 2*d",
        "size": "N = (a-t)^2 + 2*t*a = a^2 + t^2",
        "rate": "a^(1/d) * (1 + (t/a)^2)^(1/(2d))",
        "provenance": "public literature: Itty et al. arXiv:2607.21517; a=367,d=5,t=8 gives 134753",
        "verified_for": "rate-transformation accounting only; needs private-pair structure, not verified here",
    },
    {
        "name": "bpz_family_rule",
        "arity": "2/3/4",
        "dimension": "sum of input dimensions",
        "size": "sum over allowed tuples of products of seven-family cardinalities",
        "rate": "depends on full seven-family cardinality vector (B,N,A,D,O,H,V)",
        "provenance": "public literature: arXiv:2608.30273 Proposition 1 / Appendix A; analyzed in recursive_rate.py",
        "verified_for": "arithmetic tested on published rules and base profile; underlying rules not independently verified here",
    },
]


def evaluate_transformations(witnesses):
    """Evaluate recorded transformations applicable to the supplied witnesses."""
    results = []
    n = len(witnesses)
    for i, w in enumerate(witnesses):
        # identity
        results.append(
            {
                "transform": "identity",
                "inputs": [w["witness_id"]],
                "d": w["d"],
                "M": w["M"],
            }
        )
    for w in witnesses:
        results.append(
            {
                "transform": "embed_trivial_coordinate",
                "inputs": [w["witness_id"]],
                "d": w["d"] + 1,
                "M": w["M"],
            }
        )
    for w in witnesses:
        for k in (1, 2, 3):
            results.append(
                {
                    "transform": f"strong_power_{k}",
                    "inputs": [w["witness_id"]],
                    "d": k * w["d"],
                    "M": pow(w["M"], k),
                }
            )
    for i in range(n):
        for j in range(i, n):
            wi, wj = witnesses[i], witnesses[j]
            results.append(
                {
                    "transform": "cartesian_product",
                    "inputs": [wi["witness_id"], wj["witness_id"]],
                    "d": wi["d"] + wj["d"],
                    "M": wi["M"] * wj["M"],
                }
            )
    # Gao binary product only on witnesses that carry a profile.
    profiled = [w for w in witnesses if isinstance(w.get("gao_profile"), dict)]
    gao_count = 0
    for i in range(len(profiled)):
        for j in range(i, len(profiled)):
            p1, p2 = profiled[i]["gao_profile"], profiled[j]["gao_profile"]
            if not all(p1[k] == profiled[i]["M"] and p2[k] == profiled[j]["M"] for k in ("a",)):
                continue
            N = (p1["a"] - p1["t"]) * (p2["a"] - p2["t"]) + p1["t"] * p2["s"] + p1["s"] * p2["t"]
            D = profiled[i]["d"] + profiled[j]["d"]
            results.append(
                {
                    "transform": "gao_binary_profile",
                    "inputs": [profiled[i]["witness_id"], profiled[j]["witness_id"]],
                    "d": D,
                    "M": N,
                }
            )
            gao_count += 1

    # Annotate with exact baseline verdicts and keep per-transform summaries.
    by_transform = {}
    best = None
    beating = []
    for r in results:
        bs = rootcert.compare_to_baseline_sign(r["M"], r["d"])
        r["beats_baseline_exact"] = bs > 0
        r["baseline_sign_exact"] = bs
        by_transform.setdefault(r["transform"], 0)
        by_transform[r["transform"]] += 1
        if r["beats_baseline_exact"]:
            beating.append(r)
        if best is None or compare_rates(r["d"], r["M"], best["d"], best["M"]) > 0:
            best = r
    if best is not None:
        lo, hi = rootcert.root_interval(best["M"], best["d"], K_CERT)
        best_out = {
            **best,
            "rate_decimal_lo": rootcert.fraction_to_decimal(lo, DIGITS, round_up=False),
            "rate_decimal_hi": rootcert.fraction_to_decimal(hi, DIGITS, round_up=True),
        }
    else:
        best_out = None
    return {
        "evaluated_count": len(results),
        "counts_by_transform": by_transform,
        "gao_profile_inputs": len(profiled),
        "gao_products_evaluated": gao_count,
        "beats_baseline_count": len(beating),
        "beating_results": beating,
        "best_transformed": best_out,
        "catalogue": LITERATURE_TRANSFORMS,
    }


# ---------------------------------------------------------------------------
# Thresholds
# ---------------------------------------------------------------------------
def build_thresholds(max_d=24):
    rows = []
    for d in range(1, max_d + 1):
        cert = rootcert.baseline_threshold_certificate(d)
        M = cert["M_min_int"]
        lo, hi = rootcert.root_interval(M, d, K_CERT)
        bs = rootcert.compare_to_baseline_sign(M, d)
        vs = rootcert.compare_to_vartheta_sign(M, d)
        fv = rootcert.floor_vartheta_power(d)
        # Exact signed distance of M from the elementary rational bounds is
        # captured by the integer comparison; store the comparison integers for
        # d <= 8 only (they grow, but remain exact strings if stored).
        row = {
            "d": d,
            "floor_B_pow_d": cert["floor_B_pow_d"],
            "floor_B_pow_d_digits": cert["floor_B_pow_d_digits"],
            "M_min": cert["M_min"],
            "M_min_int_checked": M,
            "floor_B_pow_d_lt_B_pow_d": True,
            "M_min_gt_B_pow_d": True,
            "root_M_min_interval_k30": {
                "lo": rootcert.fraction_to_decimal(lo, DIGITS, round_up=False),
                "hi": rootcert.fraction_to_decimal(hi, DIGITS, round_up=True),
                "lo_num": str(lo.numerator),
                "lo_den": str(lo.denominator),
                "hi_num": str(hi.numerator),
                "hi_den": str(hi.denominator),
            },
            "compare_M_min_root_to_baseline_exact": bs,
            "compare_M_min_root_to_vartheta_exact_auxiliary": vs,
            "floor_vartheta_pow_d_auxiliary": str(fv),
            "M_min_vartheta_auxiliary": str(fv + 1),
            "M_min_minus_M_min_vartheta_auxiliary": M - (fv + 1),
        }
        rows.append(row)
    return {
        "agent": "lq-p3-w17",
        "pod": "pod3_blowup",
        "definition": "M_min(d) = floor(B**d) + 1 = floor(C**d / 10**(16*d)) + 1 with C=32588407547461085",
        "baseline_exact": f"{rootcert.BASELINE_NUM}/{rootcert.BASELINE_DEN}",
        "baseline_decimal": rootcert.BASELINE_STR,
        "method": "pure integer arithmetic; floor_B_power(d) = pow(C,d)//pow(10,16*d)",
        "rows": rows,
    }


# ---------------------------------------------------------------------------
# Ledger assembly
# ---------------------------------------------------------------------------
def build_ledger(witnesses, seeds_dir, extra_paths, max_product_copies, verify_seeds=False):
    enriched = [witness_rate_record(w) for w in witnesses]
    best, ties = best_witness(enriched)
    enriched_sorted = sorted(enriched, key=functools.cmp_to_key(RateCmp()))
    prod = verify_product_bound(enriched, best, max_copies=max_product_copies)
    transforms = evaluate_transformations(enriched)

    seed_checks = []
    if verify_seeds:
        for w in enriched:
            if w["kind"] == "discrete_z7" and "path" in w and w["source"] == "campaign_seeds_read_only":
                p = CAMPAIGN_ROOT / w["path"]
                pts = parse_seed_file(p)
                ok, conflict, pairs = check_discrete_zero_conflict(pts, w["d"])
                seed_checks.append(
                    {
                        "witness_id": w["witness_id"],
                        "zero_conflict_exact": ok,
                        "first_conflict_pair": conflict,
                        "pairs_checked": pairs,
                    }
                )

    # Best certified lower bound: max over witnesses and evaluated transforms.
    best_trans = transforms["best_transformed"]
    if best_trans is not None and compare_rates(
        best_trans["d"], best_trans["M"], best["d"], best["M"]
    ) > 0:
        overall = best_trans
        overall_source = "transformation"
    else:
        overall = {
            "witness_id": best["witness_id"],
            "d": best["d"],
            "M": best["M"],
        }
        overall_source = "single_witness"
    lo, hi = rootcert.root_interval(overall["M"], overall["d"], K_CERT)
    overall_out = {
        **overall,
        "source": overall_source,
        "rate_decimal_lo": rootcert.fraction_to_decimal(lo, DIGITS, round_up=False),
        "rate_decimal_hi": rootcert.fraction_to_decimal(hi, DIGITS, round_up=True),
        "beats_baseline_exact": rootcert.compare_to_baseline(overall["M"], overall["d"]),
        "baseline_sign_exact": rootcert.compare_to_baseline_sign(overall["M"], overall["d"]),
        "above_vartheta_exact_auxiliary": rootcert.compare_to_vartheta(overall["M"], overall["d"]),
    }

    ledger = {
        "agent": "lq-p3-w17",
        "pod": "pod3_blowup",
        "generated_by": "lift_ledger.py",
        "version": 1,
        "baseline": {
            "exact": f"{rootcert.BASELINE_NUM}/{rootcert.BASELINE_DEN}",
            "decimal": rootcert.BASELINE_STR,
            "comparison": "M^(1/d) > B iff M*10^(16d) > 32588407547461085^d (pure integers)",
        },
        "certification_parameters": {"k_root_interval": K_CERT, "width_bound": "1e-30"},
        "witness_inputs": {
            "seeds_dir": str(seeds_dir),
            "extra_json_paths": [str(p) for p in extra_paths],
            "count_total": len(enriched),
            "count_seeds": sum(1 for w in enriched if w["source"] == "campaign_seeds_read_only"),
            "count_external_json": sum(1 for w in enriched if w["source"] == "external_json"),
            "note": "Seeds are the campaign's verified read-only starting records; external JSON witnesses are taken as declared verified inputs to the ledger arithmetic.",
        },
        "witnesses": enriched,
        "ranking_by_rate_desc": [w["witness_id"] for w in enriched_sorted],
        "best_single": {
            "witness_id": best["witness_id"],
            "d": best["d"],
            "M": best["M"],
            "rate_interval_decimal": best["rate"]["decimal_lo"] + " .. " + best["rate"]["decimal_hi"],
            "beats_baseline_exact": best["rate"]["beats_baseline_exact"],
            "baseline_sign_exact": best["rate"]["baseline_sign_exact"],
            "ties": ties,
        },
        "product_optimizer": {
            "model": "finite Cartesian products: D=sum_i k_i d_i, N=prod_i M_i^k_i",
            "identity": "N^(1/D) = prod_i (M_i^(1/d_i))^(k_i d_i / D), a weighted geometric mean of factor rates",
            "theorem": "For nonnegative weights w_i with sum w_i=1, prod r_i^{w_i} <= max_i r_i. Proof: let R=max r_i>0; then prod r_i^{w_i} <= prod R^{w_i} = R^{sum w_i} = R. Equivalently for products N^(1/D) <= M*^(1/d*) because N^d* <= M*^D follows from M_i^(d*) <= M*^(d_i) for every factor.",
            "conclusion": "No finite product, weighted geometric mean, or repetition can exceed the best single factor rate; the only equality products use maximal-rate factors only.",
            "exact_verification": prod,
        },
        "transformations": transforms,
        "best_certified_lower_bound": overall_out,
        "seed_exact_rechecks": seed_checks if verify_seeds else "not requested (pass --verify-seeds)",
        "literature_rate_transformations": LITERATURE_TRANSFORMS,
        "closed_bucket_check": {
            "closest_buckets": [],
            "why_not_closed": "This is exact lower-bound bookkeeping/lifting arithmetic, not an upper-bound proposal; it revives no closed bucket 1-37.",
        },
        "notes": [
            "All decisions use integer/Fraction arithmetic only; decimal fields are human-readable displays derived by integer digit extraction.",
            "vartheta(C7) comparisons are auxiliary algebraic reference values (unique root > 7/3 of t^3+7t^2-49t+49), not claims about Theta(C7).",
            "Literature transform catalogue entries are public-literature formulas and are labelled NOT locally verified; only generic product/embedding/power transforms are applied to seed witnesses.",
        ],
    }
    return ledger


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--seeds-dir", default=str(SEEDS_DIR))
    ap.add_argument("--json", nargs="*", default=[], help="extra witness JSON files for Round 2")
    ap.add_argument("--out-ledger", default=str(HERE / "root_ledger.json"))
    ap.add_argument("--out-thresholds", default=str(HERE / "thresholds.json"))
    ap.add_argument("--max-product-copies", type=int, default=10)
    ap.add_argument("--max-threshold-d", type=int, default=24)
    ap.add_argument("--verify-seeds", action="store_true")
    args = ap.parse_args(argv)

    witnesses = load_seed_witnesses(Path(args.seeds_dir))
    witnesses += load_extra_witnesses(args.json)

    ledger = build_ledger(
        witnesses,
        Path(args.seeds_dir),
        args.json,
        max_product_copies=args.max_product_copies,
        verify_seeds=args.verify_seeds,
    )
    thresholds = build_thresholds(args.max_threshold_d)

    out_ledger = Path(args.out_ledger)
    out_thresholds = Path(args.out_thresholds)
    out_ledger.write_text(json.dumps(ledger, indent=2) + "\n", encoding="utf-8")
    out_thresholds.write_text(json.dumps(thresholds, indent=2) + "\n", encoding="utf-8")
    print(f"wrote {out_ledger}")
    print(f"wrote {out_thresholds}")
    print(
        "best single:",
        ledger["best_single"]["witness_id"],
        "rate",
        ledger["best_single"]["rate_interval_decimal"],
        "beats_baseline=",
        ledger["best_single"]["beats_baseline_exact"],
    )
    po = ledger["product_optimizer"]["exact_verification"]
    print(
        "product check ok=",
        po.get("ok"),
        "exhaustive=",
        po.get("exhaustive_checks"),
        "equal=",
        po.get("exhaustive_equal"),
        "random=",
        po.get("random_samples"),
    )
    print("transforms evaluated:", ledger["transformations"]["evaluated_count"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
