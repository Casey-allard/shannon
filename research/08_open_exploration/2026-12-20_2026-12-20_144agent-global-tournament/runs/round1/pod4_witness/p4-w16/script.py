#!/usr/bin/env python3
"""p4-w16: exact product/tensor (strong-product) lower-bound table for d=6,7,8.

Everything below is exact integer arithmetic, standard library only.

What it does
------------
1. Verifies the base witnesses copied into ``witnesses/base/`` with a
   standalone exact zero-conflict verifier (coordinate bitmasks over Python
   big integers).
2. Enumerates every unordered factorization of d in {6,7,8} into parts
   strictly smaller than d, builds the concatenation (Cartesian product) code
   from the best verified base witness for each part, writes it to
   ``witnesses/products/`` and verifies it exactly.
3. Compares the best pure product at each d with the best verified staged
   record at that d (d=6: 1109, d=7: 3686, d=8: 12143).
4. Checks the lead's candidate list, including the d=4+2+3=9 arithmetic item
   (108*10*33 = 35640 is a d=9 code with rate 3.204578... < Theta lower bound).
5. Cross-checks a few additional staged record files read-only.

Strong-product concatenation lemma (used for construction, then each instance
is verified explicitly): if I_a is independent in C_7^{boxtimes a} and I_b is
independent in C_7^{boxtimes b}, then
    I_a x I_b = {(u,v) : u in I_a, v in I_b} subset Z_7^{a+b}
is independent in C_7^{boxtimes (a+b)}.  Proof: for two distinct pairs, either
their first components differ (so I_a supplies a coordinate difference in
{2,3,4,5}) or their second components differ (so I_b does).
"""
from __future__ import annotations

import hashlib
import itertools
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
WITNESS_DIR = HERE / "witnesses"
BASE_DIR = WITNESS_DIR / "base"
PRODUCT_DIR = WITNESS_DIR / "products"
DATA_DIR = HERE.parent / "data"
ROOT = HERE.parents[6]

# Orientation constants only; no upper bound is claimed from any finite witness.
LEAN_LOWER_CHECKPOINT = 3.258840066218353
VARTHETA_C7 = 3.3176672073940954

# ---------------------------------------------------------------------------
# Provenance table for base witnesses copied into witnesses/base/.
# sha256 values are for the local .txt artifact; source_sha256 are for the
# repository files the artifact was copied/converted from.
# ---------------------------------------------------------------------------
BASE_META = [
    {
        "key": "d1_M3", "d": 1, "M": 3, "file": "base/d1_M3.txt",
        "sha256": "1a2e8523dc7de04bde664b7136b794d94224dedb27e23def8c3a66c69fe8474a",
        "source_paths": [],
        "source_sha256": {},
        "provenance": "constructed canonical C7 independent set {0,2,4} in Z_7; alpha(C_7)=3 is classical",
    },
    {
        "key": "d2_M10", "d": 2, "M": 10, "file": "base/d2_M10.txt",
        "sha256": "c7f204bf90021c60207717068eb3a639862d126c6fcf049c986dba992accc725",
        "source_paths": ["external/c7_proof_bundle/certificates/witness_k2_10.json"],
        "source_sha256": {
            "external/c7_proof_bundle/certificates/witness_k2_10.json":
                "fdce1ce025497a83c7e6adf372dbec03874c9221e8ba342c6391e0fe090e0f97",
        },
        "provenance": "converted from words[] of external/c7_proof_bundle/certificates/witness_k2_10.json; that certificate cites exact alpha(C_7^2)=10 (Baumert et al. 1971)",
    },
    {
        "key": "d3_M33", "d": 3, "M": 33, "file": "base/d3_M33.txt",
        "sha256": "efd82d500694d1b7592259ecb071f1969e57447026c6d6813c5e0b87473f2ffe",
        "source_paths": [
            "research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks/seed_C7_d3_M33.txt",
        ],
        "source_sha256": {
            "research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks/seed_C7_d3_M33.txt":
                "efd82d500694d1b7592259ecb071f1969e57447026c6d6813c5e0b87473f2ffe",
        },
        "provenance": "verbatim copy of research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks/seed_C7_d3_M33.txt",
    },
    {
        "key": "d3_M33_alt", "d": 3, "M": 33, "file": "base/d3_M33_alt.txt",
        "sha256": "acbcd5dc227f1b98f9c1bb247a34af6fe70ae418f5b2217059268c7836b53417",
        "source_paths": ["external/c7_proof_bundle/certificates/witness_k3_33.json"],
        "source_sha256": {
            "external/c7_proof_bundle/certificates/witness_k3_33.json":
                "554ef429a5e5cd877f8920d5dc18f609a4594b3fa8510edc1407b2897e2b7a70",
        },
        "provenance": "converted from words[] of external/c7_proof_bundle/certificates/witness_k3_33.json; a second d=3 M=33 witness disjoint from the canonical one (0 shared vertices)",
    },
    {
        "key": "d4_M108", "d": 4, "M": 108, "file": "base/d4_M108.txt",
        "sha256": "fe438f33338f2401d4647edf6a8596988621ba101363ea1637e6561bb693ee20",
        "source_paths": [
            "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt",
            "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/data/seed_d4_108.txt",
        ],
        "source_sha256": {
            "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt":
                "fe438f33338f2401d4647edf6a8596988621ba101363ea1637e6561bb693ee20",
            "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/data/seed_d4_108.txt":
                "fe438f33338f2401d4647edf6a8596988621ba101363ea1637e6561bb693ee20",
        },
        "provenance": "verbatim copy of stage12 seed (byte-identical to pod data/seed_d4_108.txt)",
    },
    {
        "key": "d5_M367", "d": 5, "M": 367, "file": "base/d5_M367.txt",
        "sha256": "d10f43a2b03eb020099dce3502ce8f9b07d4d8d9adaf416816be1d311a1837d0",
        "source_paths": [
            "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt",
            "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/data/seed_d5_367.txt",
        ],
        "source_sha256": {
            "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt":
                "d10f43a2b03eb020099dce3502ce8f9b07d4d8d9adaf416816be1d311a1837d0",
            "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/data/seed_d5_367.txt":
                "d10f43a2b03eb020099dce3502ce8f9b07d4d8d9adaf416816be1d311a1837d0",
        },
        "provenance": "verbatim copy of stage12 seed (byte-identical to pod data/seed_d5_367.txt)",
    },
    {
        "key": "d6_M1109", "d": 6, "M": 1109, "file": "base/d6_M1109.txt",
        "sha256": "57cf1b4d244de1117ba5e1c46ac1ced2e839175d3ebd29dd2f623a719681e714",
        "source_paths": [
            "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d6_1109.txt",
            "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/data/seed_d6_1109.txt",
        ],
        "source_sha256": {
            "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d6_1109.txt":
                "57cf1b4d244de1117ba5e1c46ac1ced2e839175d3ebd29dd2f623a719681e714",
            "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/data/seed_d6_1109.txt":
                "57cf1b4d244de1117ba5e1c46ac1ced2e839175d3ebd29dd2f623a719681e714",
        },
        "provenance": "verbatim copy of stage12 seed (byte-identical to pod data/seed_d6_1109.txt); used as the d=6 record reference and as a factor for d=7,8 products",
    },
    {
        "key": "d7_M3686", "d": 7, "M": 3686, "file": "base/d7_M3686.txt",
        "sha256": "a03c223141d149a98af5b91ca3cd2061d6bf6688b0fcc9c0dfd68a8175f80c9a",
        "source_paths": [
            "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt",
            "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/data/seed_d7_3686.txt",
        ],
        "source_sha256": {
            "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt":
                "a03c223141d149a98af5b91ca3cd2061d6bf6688b0fcc9c0dfd68a8175f80c9a",
            "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/data/seed_d7_3686.txt":
                "a03c223141d149a98af5b91ca3cd2061d6bf6688b0fcc9c0dfd68a8175f80c9a",
        },
        "provenance": "verbatim copy of stage12 seed (byte-identical to pod data/seed_d7_3686.txt); used as the d=7 record reference and as a factor for d=8 products",
    },
    {
        "key": "d8_M12143", "d": 8, "M": 12143, "file": "base/d8_M12143.txt",
        "sha256": "79e5decb5fe82755544db83093f5d57a28025e575aaaf2beea0f4b660542aa59",
        "source_paths": [
            "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/data/d8_stage21_12143.txt",
            "research/02_discovery_stages/stage21/cycle1/witness_wa_c1_c5_c7_d3_pow8_12143.json",
        ],
        "source_sha256": {
            "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/data/d8_stage21_12143.txt":
                "79e5decb5fe82755544db83093f5d57a28025e575aaaf2beea0f4b660542aa59",
            "research/02_discovery_stages/stage21/cycle1/witness_wa_c1_c5_c7_d3_pow8_12143.json":
                "175b5036d4592103d1ba687c9f267a6cd3ac4225d3a7fbca3cca5138b48f2b5a",
        },
        "provenance": "verbatim copy of pod data/d8_stage21_12143.txt, materialized by p4-lead/materialize_d8_12143.py from the Stage21C1 record research/02_discovery_stages/stage21/cycle1/witness_wa_c1_c5_c7_d3_pow8_12143.json and ShannonC7/TandonDataLower.lean; two leading comment lines are present",
    },
]

CANONICAL = {
    1: "d1_M3",
    2: "d2_M10",
    3: "d3_M33",
    4: "d4_M108",
    5: "d5_M367",
    6: "d6_M1109",
    7: "d7_M3686",
    8: "d8_M12143",
}

# The pod lead's enumerated candidate factorizations (dims as listed in the
# assignment message), used as an explicit cross-check of the full table.
LEAD_CANDIDATES = [
    {"d": 6, "parts_as_listed": [4, 2], "expected_M": 1080},
    {"d": 6, "parts_as_listed": [3, 3], "expected_M": 1089},
    {"d": 6, "parts_as_listed": [5, 1], "expected_M": 1101},
    {"d": 6, "parts_as_listed": [3, 2, 1], "expected_M": 990},
    {"d": 6, "parts_as_listed": [4, 1, 1], "expected_M": 972},
    {"d": 7, "parts_as_listed": [5, 2], "expected_M": 3670},
    {"d": 7, "parts_as_listed": [4, 3], "expected_M": 3564},
    {"d": 7, "parts_as_listed": [6, 1], "expected_M": 3327},
    {"d": 7, "parts_as_listed": [4, 2, 1], "expected_M": 3240},
    {"d": 7, "parts_as_listed": [3, 3, 1], "expected_M": 3267},
    {"d": 8, "parts_as_listed": [5, 3], "expected_M": 12111},
    {"d": 8, "parts_as_listed": [4, 4], "expected_M": 11664},
    {"d": 8, "parts_as_listed": [6, 2], "expected_M": 11090},
    {"d": 8, "parts_as_listed": [7, 1], "expected_M": 11058},
    {"d": 8, "parts_as_listed": [4, 2, 2], "expected_M": 10800},
    {"d": 8, "parts_as_listed": [3, 3, 2], "expected_M": 10890},
]

STAGED_CROSS_CHECKS = [
    {"label": "d7_WIT_STRIKE3", "file": "d7_WIT_STRIKE3_3670_coords.txt", "d": 7, "expected_M": 3670},
    {"label": "d8_WIT_STRIKE3", "file": "d8_WIT_STRIKE3_12111_coords.txt", "d": 8, "expected_M": 12111},
    {"label": "d8_venn", "file": "d8_venn_12119.txt", "d": 8, "expected_M": 12119},
]


def sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def sha256_file(path: Path) -> str:
    return sha256_bytes(path.read_bytes())


def parse_coords(text: str, d: int):
    raw = []
    parse_errors = []
    comment_lines = 0
    blank_lines = 0
    for lineno, line in enumerate(text.splitlines(), 1):
        s = line.strip()
        if not s:
            blank_lines += 1
            continue
        if s.startswith("#"):
            comment_lines += 1
            continue
        parts = s.split()
        if len(parts) != d:
            parse_errors.append({"line": lineno, "reason": "wrong_arity", "got": len(parts), "want": d})
            continue
        try:
            v = tuple(int(x) for x in parts)
        except ValueError:
            parse_errors.append({"line": lineno, "reason": "non_integer"})
            continue
        raw.append(v)
    return raw, parse_errors, comment_lines, blank_lines


def verify_text(text: str, d: int) -> dict:
    """Exact zero-conflict verification of explicit coordinates in Z_7^d.

    For each coordinate j and value a, B[j][a] is the bitmask of unique
    vertices whose j-th coordinate equals a.  The vertices that conflict with
    vertex u (equal or adjacent in every coordinate) are exactly the set with
    bitmask  AND_j ( B[j][u_j-1] | B[j][u_j] | B[j][u_j+1] ),  with u itself
    removed.  This uses exact Python big-integer arithmetic only.
    """
    raw, parse_errors, n_comments, n_blank = parse_coords(text, d)
    out_of_range = [(i, v) for i, v in enumerate(raw) if any(x < 0 or x >= 7 for x in v)]
    good = [v for v in raw if all(0 <= x < 7 for x in v)]

    seen = {}
    uniq = []
    duplicates = []
    for i, v in enumerate(good):
        if v in seen:
            duplicates.append(v)
        else:
            seen[v] = i
            uniq.append(v)

    M = len(uniq)
    B = [[0] * 7 for _ in range(d)]
    for i, v in enumerate(uniq):
        bit = 1 << i
        for j, a in enumerate(v):
            B[j][a] |= bit

    full = (1 << M) - 1
    total_degree = 0
    conflicts_first = []
    for i, u in enumerate(uniq):
        mask = full
        for j in range(d):
            x = u[j]
            mask &= B[j][(x - 1) % 7] | B[j][x] | B[j][(x + 1) % 7]
        mask &= ~(1 << i)
        c = mask.bit_count()
        total_degree += c
        if c and len(conflicts_first) < 10:
            k = (mask & -mask).bit_length() - 1
            conflicts_first.append({
                "u": list(u),
                "v": list(uniq[k]),
                "diff_mod7": [(uniq[k][t] - u[t]) % 7 for t in range(d)],
                "degree_in_conflict_graph": c,
            })
    if total_degree % 2 != 0:
        raise AssertionError("conflict degree sum must be even (undirected graph)")
    conflicting_pairs = total_degree // 2
    rate = (M ** (1.0 / d)) if M else 0.0
    ok = (not parse_errors and not out_of_range and not duplicates
          and conflicting_pairs == 0 and M > 0)
    return {
        "parsed_coordinate_lines": len(raw),
        "data_lines": len(raw) + len(parse_errors),
        "comment_lines": n_comments,
        "blank_lines": n_blank,
        "unique_vertices": M,
        "duplicates_count": len(duplicates),
        "duplicates_first": [list(v) for v in duplicates[:10]],
        "wrong_arity_or_parse_count": len(parse_errors),
        "parse_errors_first": parse_errors[:10],
        "out_of_range_count": len(out_of_range),
        "out_of_range_first": [list(v) for _, v in out_of_range[:10]],
        "pairs_checked_C_M_2": M * (M - 1) // 2,
        "conflicting_pairs": conflicting_pairs,
        "conflicts_first": conflicts_first,
        "rate_per_coordinate": rate,
        "pass_zero_conflicts_unique_in_range": bool(ok),
    }


def verify_file(path: Path, d: int, expected_m=None, display_path=None) -> dict:
    raw_bytes = path.read_bytes()
    text = raw_bytes.decode("utf-8")
    res = verify_text(text, d)
    res["file"] = display_path if display_path is not None else str(path)
    res["sha256"] = sha256_bytes(raw_bytes)
    res["d"] = d
    res["space_size"] = 7 ** d
    res["M"] = res["unique_vertices"]
    if expected_m is not None:
        res["expected_M"] = expected_m
        res["matches_expected_M"] = (res["unique_vertices"] == expected_m)
        res["pass_zero_conflicts_unique_in_range"] = (
            res["pass_zero_conflicts_unique_in_range"] and res["matches_expected_M"]
        )
    res["pass"] = res["pass_zero_conflicts_unique_in_range"]
    return res


def verifier_self_tests() -> list:
    tests = []

    conflict = verify_text("0 0\n1 1\n", 2)
    tests.append({
        "name": "negative_control_conflicting_pair_d2",
        "expected_conflicting_pairs": 1,
        "observed_conflicting_pairs": conflict["conflicting_pairs"],
        "pass": conflict["conflicting_pairs"] == 1 and not conflict["pass_zero_conflicts_unique_in_range"],
    })

    independent = verify_text("0 0\n2 2\n", 2)
    tests.append({
        "name": "positive_control_independent_pair_d2",
        "observed_conflicting_pairs": independent["conflicting_pairs"],
        "pass": independent["conflicting_pairs"] == 0 and independent["pass_zero_conflicts_unique_in_range"],
    })

    d1 = verify_text("0\n2\n4\n", 1)
    tests.append({
        "name": "canonical_d1_M3",
        "observed_M": d1["unique_vertices"],
        "observed_conflicting_pairs": d1["conflicting_pairs"],
        "pass": d1["unique_vertices"] == 3 and d1["conflicting_pairs"] == 0 and d1["pass_zero_conflicts_unique_in_range"],
    })

    dup = verify_text("0 0\n0 0\n", 2)
    tests.append({
        "name": "duplicate_detection",
        "observed_duplicates_count": dup["duplicates_count"],
        "pass": dup["duplicates_count"] == 1 and not dup["pass_zero_conflicts_unique_in_range"],
    })

    arity = verify_text("0 0 0\n", 2)
    tests.append({
        "name": "wrong_arity_detection",
        "observed_parse_error_count": arity["wrong_arity_or_parse_count"],
        "pass": arity["wrong_arity_or_parse_count"] == 1 and not arity["pass_zero_conflicts_unique_in_range"],
    })

    oor = verify_text("0 7\n", 2)
    tests.append({
        "name": "out_of_range_detection",
        "observed_out_of_range_count": oor["out_of_range_count"],
        "pass": oor["out_of_range_count"] == 1 and not oor["pass_zero_conflicts_unique_in_range"],
    })

    return tests


def unordered_factorizations(n: int, min_part: int = 1, max_part=None):
    """Yield nondecreasing tuples of positive integers summing to n."""
    if n == 0:
        yield ()
        return
    if max_part is None or max_part > n:
        max_part = n
    for first in range(min_part, min(max_part, n) + 1):
        for rest in unordered_factorizations(n - first, first, max_part):
            yield (first,) + rest


def read_coords(path: Path, d: int):
    raw, parse_errors, _, _ = parse_coords(path.read_text(encoding="utf-8"), d)
    if parse_errors:
        raise AssertionError(f"parse errors reading {path}: {parse_errors[:3]}")
    # deduplicate preserving order (base files are already unique; verified above)
    seen = set()
    out = []
    for v in raw:
        if v not in seen:
            seen.add(v)
            out.append(v)
    return out


def write_coords(path: Path, coords) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(" ".join(map(str, v)) for v in coords) + "\n", encoding="utf-8")


def build_product(parts, base_coords) -> list:
    lists = [base_coords[p] for p in parts]
    out = []
    for combo in itertools.product(*lists):
        out.append(tuple(x for w in combo for x in w))
    return out


def provenance_check(meta: dict) -> dict:
    out = {}
    for rel, expected in meta.get("source_sha256", {}).items():
        p = ROOT / rel
        if p.is_file():
            got = sha256_file(p)
            out[rel] = {"exists": True, "sha256": got, "matches_recorded": got == expected}
        else:
            out[rel] = {"exists": False, "matches_recorded": False}
    return out


def make_product_record(d: int, parts, base_coords, base_sizes) -> dict:
    factor_sizes = [base_sizes[p] for p in parts]
    expected_M = math.prod(factor_sizes)
    coords = build_product(parts, base_coords)
    if len(coords) != expected_M:
        raise AssertionError(f"product size mismatch for {parts}")
    fname = f"d{d}_prod_{'_'.join(map(str, parts))}_M{expected_M}.txt"
    fpath = PRODUCT_DIR / fname
    write_coords(fpath, coords)
    res = verify_file(fpath, d, expected_m=expected_M, display_path=f"witnesses/products/{fname}")
    res["factor_dims"] = list(parts)
    res["factor_M"] = factor_sizes
    res["factorization"] = " + ".join(map(str, parts))
    return res


def main() -> int:
    PRODUCT_DIR.mkdir(parents=True, exist_ok=True)

    result = {
        "agent": "p4-w16",
        "pod": "pod4_witness",
        "subteam": "product_tensor_lower_bounds",
        "status": "computer-assisted (exact arithmetic)",
        "script_sha256": sha256_file(Path(__file__).resolve()),
        "verifier_method": (
            "Exact coordinate-bitmask verifier over Python big integers: for coordinate j and value a, "
            "B[j][a] is the bitmask of unique vertices with coordinate a; vertices conflicting with u are "
            "AND_j (B[j][u_j-1] | B[j][u_j] | B[j][u_j+1]) minus u. Conflicting pairs are counted exactly; "
            "duplicates, out-of-range values, wrong arity and zero conflicts are all checked."
        ),
        "constants_for_orientation_only": {
            "lean_lower_checkpoint": LEAN_LOWER_CHECKPOINT,
            "vartheta_C7": VARTHETA_C7,
            "note": "These constants are context only; no finite witness is quoted as an upper bound or as Theta(C7).",
        },
    }

    self_tests = verifier_self_tests()
    result["verifier_self_tests"] = self_tests
    if not all(t["pass"] for t in self_tests):
        raise AssertionError("verifier self-tests failed")

    # 1. Verify base witnesses copied under witnesses/base/.
    base_records = []
    base_meta_by_key = {}
    for meta in BASE_META:
        p = BASE_DIR / meta["file"].split("/", 1)[1]
        rec = verify_file(p, meta["d"], expected_m=meta["M"], display_path=f"witnesses/{meta['file']}")
        rec["key"] = meta["key"]
        rec["sha256_matches_recorded_artifact"] = (rec["sha256"] == meta["sha256"])
        rec["provenance"] = meta["provenance"]
        rec["source_paths"] = meta["source_paths"]
        rec["provenance_checks"] = provenance_check(meta)
        rec["pass_with_provenance"] = bool(rec["pass"] and rec["sha256_matches_recorded_artifact"])
        base_records.append(rec)
        base_meta_by_key[meta["key"]] = meta
    result["base_witnesses"] = base_records
    if not all(r["pass_with_provenance"] for r in base_records):
        raise AssertionError("a base witness failed verification or hash check")

    base_by_key = {r["key"]: r for r in base_records}
    base_coords = {}
    base_sizes = {}
    for d in range(1, 8):
        key = CANONICAL[d]
        meta = base_meta_by_key[key]
        base_sizes[d] = base_by_key[key]["M"]
        base_coords[d] = read_coords(BASE_DIR / meta["file"].split("/", 1)[1], d)

    # 1b. d=3 alternative witness disjointness fact (exact finite observation).
    alt = base_by_key["d3_M33_alt"]
    canon_set = set(base_coords[3])
    alt_set = set(read_coords(BASE_DIR / base_meta_by_key["d3_M33_alt"]["file"].split("/", 1)[1], 3))
    result["d3_alternative_witness"] = {
        "canonical_M": base_by_key["d3_M33"]["M"],
        "alternative_M": alt["M"],
        "intersection_size": len(canon_set & alt_set),
        "both_pass": bool(base_by_key["d3_M33"]["pass"] and alt["pass"]),
        "note": "The flux-LP d=3 seed and the proof-bundle witness_k3_33.json words are distinct M=33 independent sets with 0 shared vertices.",
    }

    # 2. All unordered factorizations of d in {6,7,8} into proper dimensions.
    products_by_d = {}
    enum_map = {}
    all_products = []
    for d in (6, 7, 8):
        recs = []
        parts_list = list(unordered_factorizations(d, min_part=1, max_part=d - 1))
        for parts in parts_list:
            rec = make_product_record(d, parts, base_coords, base_sizes)
            recs.append(rec)
            enum_map[(d, tuple(parts))] = rec
            all_products.append(rec)
        recs.sort(key=lambda r: (-r["M"], tuple(r["factor_dims"])))
        products_by_d[str(d)] = recs
    result["products_by_d"] = products_by_d
    if not all(r["pass"] for r in all_products):
        raise AssertionError("a generated product witness failed verification")

    # 3. Best pure product and best verified record at d=6,7,8.
    best_product_by_d = {}
    record_comparison_by_d = {}
    for d in (6, 7, 8):
        best = products_by_d[str(d)][0]
        record = base_by_key[CANONICAL[d]]
        best_product_by_d[str(d)] = {
            "d": d,
            "factorization": best["factorization"],
            "factor_dims": best["factor_dims"],
            "factor_M": best["factor_M"],
            "M": best["M"],
            "rate_per_coordinate": best["rate_per_coordinate"],
            "file": best["file"],
            "sha256": best["sha256"],
            "pass": best["pass"],
            "number_of_product_factorizations_at_d": len(products_by_d[str(d)]),
        }
        gap = record["M"] - best["M"]
        record_comparison_by_d[str(d)] = {
            "d": d,
            "best_record_M": record["M"],
            "best_record_file": record["file"],
            "best_record_sha256": record["sha256"],
            "best_record_rate_per_coordinate": record["rate_per_coordinate"],
            "best_record_pass": record["pass"],
            "best_record_conflicting_pairs": record["conflicting_pairs"],
            "best_pure_product_M": best["M"],
            "best_pure_product_factorization": best["factorization"],
            "best_pure_product_factor_dims": best["factor_dims"],
            "best_pure_product_file": best["file"],
            "best_pure_product_sha256": best["sha256"],
            "best_pure_product_rate_per_coordinate": best["rate_per_coordinate"],
            "gap_record_minus_best_product_M": gap,
            "ratio_record_over_best_product_M": record["M"] / best["M"],
            "rate_gap_record_minus_best_product": record["rate_per_coordinate"] - best["rate_per_coordinate"],
            "record_strictly_exceeds_every_pure_product_verified": bool(gap > 0),
        }
    result["best_product_by_d"] = best_product_by_d
    result["record_comparison_by_d"] = record_comparison_by_d
    result["record_exceeds_all_pure_products"] = {
        "statement": (
            "At d=6,7,8 the best verified staged record strictly exceeds the size of every pure "
            "concatenated product of the best verified smaller seeds (d=1..7). The exact gaps "
            "record minus best product are 8, 16 and 32 vertices respectively, and each record's "
            "per-coordinate rate is strictly larger than the corresponding best-product rate."
        ),
        "gaps_M": {str(d): record_comparison_by_d[str(d)]["gap_record_minus_best_product_M"] for d in (6, 7, 8)},
        "finite_exact_only": True,
        "asymptotic_claim": "none",
    }

    # 4. Lead's candidate list cross-check.
    lead_rows = []
    for cand in LEAD_CANDIDATES:
        d = cand["d"]
        parts_sorted = tuple(sorted(cand["parts_as_listed"]))
        rec = enum_map[(d, parts_sorted)]
        computed = math.prod(base_sizes[p] for p in parts_sorted)
        lead_rows.append({
            "d": d,
            "parts_as_listed": cand["parts_as_listed"],
            "parts_sorted": list(parts_sorted),
            "expected_M_from_lead": cand["expected_M"],
            "computed_M_from_factor_sizes": computed,
            "verified_M": rec["M"],
            "rate_per_coordinate": rec["rate_per_coordinate"],
            "file": rec["file"],
            "pass": rec["pass"],
            "conflicting_pairs": rec["conflicting_pairs"],
            "matches_lead_arithmetic": bool(
                cand["expected_M"] == computed == rec["M"] and rec["pass"]
            ),
        })
    result["lead_candidate_check"] = lead_rows
    if not all(r["matches_lead_arithmetic"] for r in lead_rows):
        raise AssertionError("a lead candidate arithmetic check failed")

    # 5. Parent arithmetic note: 108*10*33 = 35640 is a d=9 product.
    d9_parts = (2, 3, 4)
    d9_rec = make_product_record(9, d9_parts, base_coords, base_sizes)
    result["parent_arithmetic_note_d9"] = {
        "issue_from_assignment": "108*10*33 was tentatively listed as a d=8 candidate.",
        "factor_dims_sorted": list(d9_parts),
        "dim_sum": sum(d9_parts),
        "factor_M": [base_sizes[p] for p in d9_parts],
        "M": d9_rec["M"],
        "product_arithmetic": "108 * 10 * 33 = 35640",
        "rate_per_coordinate": d9_rec["rate_per_coordinate"],
        "pass": d9_rec["pass"],
        "conflicting_pairs": d9_rec["conflicting_pairs"],
        "file": d9_rec["file"],
        "sha256": d9_rec["sha256"],
        "below_lean_lower_checkpoint": bool(d9_rec["rate_per_coordinate"] < LEAN_LOWER_CHECKPOINT),
        "below_vartheta_C7": bool(d9_rec["rate_per_coordinate"] < VARTHETA_C7),
        "statement": (
            "4+2+3=9, not 8: 108*10*33=35640 is a valid, explicitly verified independent set in "
            "C7^{boxtimes 9}, with rate 35640^(1/9)=3.204578... strictly below the certified Lean lower "
            "checkpoint 3.258840... and below vartheta(C7); hence it creates no contradiction. "
            "At d=8 the analogous three-factor partitions are 4+2+2 (10800) and 3+3+2 (10890)."
        ),
    }

    # 6. Read-only cross-checks of additional staged record codes.
    cross_rows = []
    for item in STAGED_CROSS_CHECKS:
        p = DATA_DIR / item["file"]
        if p.is_file():
            rec = verify_file(p, item["d"], expected_m=item["expected_M"], display_path=f"../data/{item['file']}")
            rec["label"] = item["label"]
            rec["exists"] = True
            cross_rows.append(rec)
        else:
            cross_rows.append({
                "label": item["label"], "file": f"../data/{item['file']}", "d": item["d"],
                "expected_M": item["expected_M"], "exists": False,
                "pass": False, "note": "staged file not present at run time",
            })
    result["staged_cross_checks"] = cross_rows

    # 7. Totals.
    result["totals"] = {
        "base_witnesses_verified": len(base_records),
        "all_base_witnesses_pass": all(r["pass_with_provenance"] for r in base_records),
        "product_codes_verified": len(all_products),
        "all_product_codes_pass": all(r["pass"] for r in all_products),
        "products_per_d": {str(d): len(products_by_d[str(d)]) for d in (6, 7, 8)},
        "total_vertices_in_products": sum(r["M"] for r in all_products),
        "total_pairs_checked_in_products": sum(r["pairs_checked_C_M_2"] for r in all_products),
        "total_conflicting_pairs_in_products": sum(r["conflicting_pairs"] for r in all_products),
        "d9_arithmetic_note_pass": d9_rec["pass"],
        "staged_cross_checks_all_pass": all(r.get("pass", False) for r in cross_rows),
    }

    print(json.dumps(result, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
