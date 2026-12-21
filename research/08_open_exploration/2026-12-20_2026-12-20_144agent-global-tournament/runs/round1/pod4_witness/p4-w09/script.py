#!/usr/bin/env python3
"""
p4-w09 -- independent deconstruction and provenance audit of the d=8 records.

Everything below is recomputed from read-only source files:
  * ShannonC7/TandonDataLower.lean   (baseR5 tries)
  * ShannonC7/Stage21Records.lean    (70-vertex catalyst lists, 12143 theorem)
  * ShannonC7/Pow8Lower.lean         (g3/g5 tries, chosenBlocks8, 12119 theorem)
  * research/02_discovery_stages/stage21/cycle1/witness_wa_c1_c5_c7_d3_pow8_12143.json
  * research/04_specialized_attacks/stage25_theta_c7/primal/d8_venn_v2x4_12119.json
  * research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1d_gpu_e8/
        WIT_STRIKE3_D8_FINAL_d8_sz12111.txt
  * research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks/d8_M10633.txt
  * runs/round1/pod4_witness/data/*.txt (staged read-only copies)

The only imports are the Python standard library.  All graph checks are exact
integer arithmetic (bitmask intersects over Python big integers); no floating
point is used in any conflict test.  The script is deterministic and prints a
single JSON object on stdout.
"""
from __future__ import annotations

import hashlib
import json
import os
import re
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent


def _find_root() -> Path:
    p = HERE
    for _ in range(14):
        if (p / "ShannonC7").is_dir() and (p / "research").is_dir():
            return p
        p = p.parent
    raise RuntimeError("could not locate repo root containing ShannonC7/ and research/")


ROOT = _find_root()
POD = HERE.parent                       # .../round1/pod4_witness
DATA = POD / "data"
LEAN = ROOT / "ShannonC7"
TANDON = LEAN / "TandonDataLower.lean"
STAGE21 = LEAN / "Stage21Records.lean"
POW8 = LEAN / "Pow8Lower.lean"
CAT_JSON = (ROOT / "research/02_discovery_stages/stage21/cycle1/"
            "witness_wa_c1_c5_c7_d3_pow8_12143.json")
VENN_JSON = (ROOT / "research/04_specialized_attacks/stage25_theta_c7/primal/"
             "d8_venn_v2x4_12119.json")
WIT_STRIKE_SRC = (ROOT / "research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/"
                  "track1d_gpu_e8/WIT_STRIKE3_D8_FINAL_d8_sz12111.txt")
QUOT_SRC = (ROOT / "research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/"
            "checks/d8_M10633.txt")
EXTERNAL_12127 = Path(
    "/mnt/nvme2tb/shannon_exact_attack/sprint4_goal_campaign/"
    "crack3_asym_quotients/core_d8_12127.txt")

SEED12143 = DATA / "d8_stage21_12143.txt"
SEED12119 = DATA / "d8_venn_12119.txt"
SEED12111 = DATA / "d8_WIT_STRIKE3_12111_coords.txt"
SEED12111_CODED = DATA / "d8_WIT_STRIKE3_12111.txt"
SEED10633 = DATA / "d8_quotient_10633.txt"


def rel(p: Path) -> str:
    try:
        return str(Path(p).resolve().relative_to(ROOT.resolve()))
    except Exception:
        return str(p)


def sha256_file(p: Path) -> str:
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


# ---------------------------------------------------------------------------
# Lean trie / list parsers (independent of the audit script in stage21/cycle1)
# ---------------------------------------------------------------------------
_TRIE_TOKEN = re.compile(r"\.node|\.leaf|\.empty|\(|\)")
_TEXT_CACHE: dict[str, str] = {}


def _text(path: Path) -> str:
    key = str(path)
    if key not in _TEXT_CACHE:
        _TEXT_CACHE[key] = Path(path).read_text(encoding="utf-8")
    return _TEXT_CACHE[key]


def parse_lean_trie(path: Path, name: str, depth: int, depth_token: int) -> list[tuple[int, ...]]:
    """Parse `(private) def <name> : Trie7 <depth> := (.node ... )` into sorted tuples.

    Each `.node` has exactly 7 ordered children (letter 0..6); `.empty` has no
    words and `.leaf` is the empty tuple.  The parser consumes exactly the
    expression after `:=` and ignores the rest of the file.
    """
    txt = _text(path)
    pat = (r"\bdef\s+" + re.escape(name) + r"\s*:\s*Trie7\s+"
           + str(depth_token) + r"\s*:=\s*")
    m = re.search(pat, txt)
    if not m:
        raise ValueError(f"definition {name} : Trie7 {depth_token} not found in {path}")
    toks = _TRIE_TOKEN.findall(txt[m.end():])
    idx = 0

    def node(d: int):
        nonlocal idx
        if idx >= len(toks):
            raise ValueError(f"unexpected end of trie {name}")
        tok = toks[idx]
        if tok == "(":
            idx += 1
            out = node(d)
            if toks[idx] != ")":
                raise ValueError(f"missing ')' in trie {name}")
            idx += 1
            return out
        if tok == ".empty":
            idx += 1
            return []
        if tok == ".leaf":
            idx += 1
            if d != 0:
                raise ValueError(f"leaf at depth {d} in trie {name}")
            return [()]
        if tok == ".node":
            idx += 1
            if d <= 0:
                raise ValueError(f"node at depth {d} in trie {name}")
            out = []
            for letter in range(7):
                for rest in node(d - 1):
                    out.append((letter,) + rest)
            return out
        raise ValueError(f"unexpected token {tok!r} in trie {name}")

    rows = node(depth)
    if len(rows) != len(set(rows)):
        raise ValueError(f"duplicate word in trie {name}")
    return sorted(rows)


def parse_w8_lists() -> tuple[dict[int, list[tuple[int, int, int]]], dict[int, list[tuple[int, int, int]]]]:
    """Parse the five `private def w8Fi : List Vec3N := [...]` catalyst fibers."""
    txt = _text(STAGE21)
    sets: dict[int, list[tuple[int, int, int]]] = {}
    ordered: dict[int, list[tuple[int, int, int]]] = {}
    for i in range(5):
        m = re.search(
            r"private\s+def\s+w8F" + str(i) + r"\s*:\s*List\s+Vec3N\s*:=\s*\[(.*?)\n\]",
            txt, re.S)
        if not m:
            raise ValueError(f"w8F{i} not found")
        body = m.group(1)
        pairs = re.findall(r"\((\d+),\s*(\d+),\s*(\d+)\)", body)
        rows = [tuple(int(x) for x in t) for t in pairs]
        if len(rows) != len(set(rows)):
            raise ValueError(f"duplicate in w8F{i}")
        ordered[i] = rows
        sets[i] = rows
    return sets, ordered


# ---------------------------------------------------------------------------
# Exact conflict checker (bitmask over Python big integers)
# ---------------------------------------------------------------------------
try:
    _bit_count = int.bit_count
except AttributeError:  # Python < 3.10 compatibility
    def _bit_count(x):
        return bin(x).count("1")


def conflict_check(points, moduli) -> dict:
    """Check an independent set in the strong product of cycles C_{moduli[j]}.

    Two distinct vertices conflict iff in every coordinate their difference
    modulo the coordinate modulus is in {0, +1, -1}.  For each coordinate j and
    value a, B[j][a] is the big-int bitmask of vertices having value a.
    """
    pts = [tuple(int(x) for x in v) for v in points]
    d = len(moduli)
    bad_arity = [i for i, v in enumerate(pts) if len(v) != d]
    if bad_arity:
        raise ValueError(f"bad arity at indices {bad_arity[:5]}")
    out_of_range = sum(1 for v in pts if any(x < 0 or x >= moduli[j] for j, x in enumerate(v)))
    seen = set()
    dups = 0
    uniq = []
    for v in pts:
        if v in seen:
            dups += 1
        else:
            seen.add(v)
            uniq.append(v)
    M = len(uniq)
    B = [[0] * m for m in moduli]
    for i, v in enumerate(uniq):
        bit = 1 << i
        for j, a in enumerate(v):
            B[j][a] |= bit
    full = (1 << M) - 1
    total = 0
    first = []
    for i, u in enumerate(uniq):
        mask = full
        for j, x in enumerate(u):
            m = moduli[j]
            mask &= B[j][x] | B[j][(x - 1) % m] | B[j][(x + 1) % m]
        mask &= ~(1 << i)
        c = _bit_count(mask)
        total += c
        if c and len(first) < 5:
            j = (mask & -mask).bit_length() - 1
            first.append({
                "u": list(u),
                "v": list(uniq[j]),
                "diff_mod": [(uniq[j][k] - u[k]) % moduli[k] for k in range(d)],
            })
    pairs = M * (M - 1) // 2
    conflicts = total // 2
    return {
        "count": len(pts),
        "unique": M,
        "duplicates": dups,
        "out_of_range": out_of_range,
        "pairs_checked": pairs,
        "conflicting_pairs": conflicts,
        "first_conflicts": first,
        "pass": (len(pts) == M and out_of_range == 0 and conflicts == 0),
    }


def cross_conflicts(A, B, moduli) -> int:
    """Number of conflicting pairs (u in A, v in B), directed A->B."""
    if not A or not B:
        return 0
    d = len(moduli)
    Bb = [[0] * m for m in moduli]
    for i, v in enumerate(B):
        bit = 1 << i
        for j, a in enumerate(v):
            Bb[j][a] |= bit
    full = (1 << len(B)) - 1
    total = 0
    for u in A:
        mask = full
        for j, x in enumerate(u):
            m = moduli[j]
            mask &= Bb[j][x] | Bb[j][(x - 1) % m] | Bb[j][(x + 1) % m]
        total += _bit_count(mask)
    return total


def parse_coord_file(path: Path, d: int):
    rows = []
    bad = []
    for lineno, raw in enumerate(Path(path).read_text(encoding="utf-8").splitlines(), 1):
        s = raw.strip()
        if not s or s.startswith("#"):
            continue
        parts = s.split()
        if len(parts) != d:
            bad.append({"line": lineno, "reason": "wrong_arity", "raw": raw[:100]})
            continue
        try:
            v = tuple(int(x) for x in parts)
        except ValueError:
            bad.append({"line": lineno, "reason": "non_integer", "raw": raw[:100]})
            continue
        rows.append(v)
    return rows, bad


def analyze_coord_file(path: Path, d: int) -> dict:
    rows, bad = parse_coord_file(path, d)
    cc = conflict_check(rows, [7] * d)
    M = cc["unique"]
    return {
        "file": rel(path),
        "sha256": sha256_file(path),
        "d": d,
        "space_size": 7 ** d,
        "parsed_lines": len(rows),
        "unique_vertices": M,
        "duplicates_count": cc["duplicates"],
        "wrong_arity_or_parse": bad[:10],
        "out_of_range_count": cc["out_of_range"],
        "pairs_checked_C_M_2": cc["pairs_checked"],
        "conflicting_pairs": cc["conflicting_pairs"],
        "conflicts_first": cc["first_conflicts"],
        "rate_per_coordinate": (M ** (1.0 / d)) if M else 0.0,
        "pass_zero_conflicts_unique_in_range": bool(
            cc["pass"] and not bad and len(rows) > 0),
    }


# ---------------------------------------------------------------------------
# Part 1: baseR5 tries and 742-vertex C5 x C7^5 embedding
# ---------------------------------------------------------------------------
def part_baseR5():
    names = ["tB5", "tS5", "tPH5", "tPV5", "tX05", "tXH5", "tXV5"]
    tries = {}
    for n in names:
        tries[n] = parse_lean_trie(TANDON, n, 5, 5)
    cards = {n: len(tries[n]) for n in names}

    # The zero-split baseR5 fibers used by Stage21Records.c5_baseR5_het_lift:
    # F0=B, F1=H, F2=A u N, F3=D, F4=V.  baseR5_P_eq in TandonLower.lean
    # identifies B=tB5, N=tX05, A=tXV5, D=tXH5, H=tPH5, V=tPV5, O=tS5.
    fibers = {
        0: tries["tB5"],
        1: tries["tPH5"],
        2: sorted(set(tries["tXV5"]) | set(tries["tX05"])),
        3: tries["tXH5"],
        4: tries["tPV5"],
    }
    sizes = [len(fibers[h]) for h in range(5)]
    union = set()
    pairwise_fiber_overlaps = {}
    for i in range(5):
        for j in range(i + 1, 5):
            inter = set(fibers[i]) & set(fibers[j])
            if inter:
                pairwise_fiber_overlaps[f"{i}-{j}"] = len(inter)
    for h in range(5):
        union |= set(fibers[h])
    adjacent_overlap_keys = [
        k for k in pairwise_fiber_overlaps
        if (int(k.split("-")[0]) - int(k.split("-")[1])) % 5 in (1, 4)
    ]

    base_pts = [(h,) + v for h in range(5) for v in fibers[h]]
    full = conflict_check(base_pts, [5, 7, 7, 7, 7, 7])

    # Structural breakdown: internal checks in C7^5 per fiber and cross checks
    # only between C5-adjacent fibers (5-cycle 0-1-2-3-4-0).
    internal = {}
    for h in range(5):
        internal[str(h)] = conflict_check(fibers[h], [7] * 5)["conflicting_pairs"]
    adjacent = {}
    for a, b in [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0)]:
        adjacent[f"{a}-{b}"] = cross_conflicts(fibers[a], fibers[b], [7] * 5)

    # `tXV5` and `tX05` are the A and N letters; verify they are disjoint.
    return {
        "source": rel(TANDON),
        "source_sha256": sha256_file(TANDON),
        "parsed_cards": cards,
        "expected_cards": {"tB5": 359, "tS5": 8, "tPH5": 8, "tPV5": 8,
                           "tX05": 322, "tXH5": 26, "tXV5": 19},
        "card_check": all(cards[k] == v for k, v in {
            "tB5": 359, "tS5": 8, "tPH5": 8, "tPV5": 8,
            "tX05": 322, "tXH5": 26, "tXV5": 19}.items()),
        "A_disjoint_from_N": len(set(tries["tXV5"]) & set(tries["tX05"])) == 0,
        "fiber_definition_index_order": ["0=tB5 (B)", "1=tPH5 (H)",
                                         "2=tXV5 u tX05 (A u N)", "3=tXH5 (D)",
                                         "4=tPV5 (V)"],
        "fiber_sizes_index_order": sizes,
        "expected_fiber_sizes": [359, 8, 341, 26, 8],
        "fiber_sizes_match": sizes == [359, 8, 341, 26, 8],
        "pairwise_fiber_overlaps": pairwise_fiber_overlaps,
        "five_fibers_pairwise_disjoint": len(pairwise_fiber_overlaps) == 0,
        "coordinate_projection_overlap_keys": sorted(pairwise_fiber_overlaps),
        "overlaps_only_between_C5_nonadjacent_fibers": len(adjacent_overlap_keys) == 0,
        "overlap_note": (
            "Fiber 0 (tB5) and fiber 2 (tXV5 u tX05) share 32 coordinate 5-tuples;"
            " fiber labels 0 and 2 are non-adjacent in C5, so (0,v) and (2,v) are"
            " distinct, non-conflicting vertices of C5 x C7^5.  No C5-adjacent"
            " fibers overlap and no C5-adjacent fiber pair has any conflict."
        ),
        "union_of_fiber_coordinate_5tuples_size": len(union),
        "omitted_letter_O_tS5_card": cards["tS5"],
        "embedding_C5_x_C7_pow5": {
            "coordinate_convention": "tuple (h, v0..v4), h in Z5 fiber label, v in Z7^5",
            "moduli": [5, 7, 7, 7, 7, 7],
            "vertices": len(base_pts),
            "unique": full["unique"],
            "pairs_checked": full["pairs_checked"],
            "conflicting_pairs": full["conflicting_pairs"],
            "first_conflicts": full["first_conflicts"],
            "pass": full["pass"],
        },
        "internal_conflicts_per_fiber_in_C7_pow5": internal,
        "adjacent_fiber_cross_conflicts": adjacent,
        "all_checks_pass": bool(
            sizes == [359, 8, 341, 26, 8] and len(base_pts) == 742
            and full["unique"] == 742 and full["pass"]
            and len(adjacent_overlap_keys) == 0
            and all(v == 0 for v in internal.values())
            and all(v == 0 for v in adjacent.values())),
    }


# ---------------------------------------------------------------------------
# Part 2: 70-vertex catalyst in C5 x C7^3
# ---------------------------------------------------------------------------
def part_catalyst():
    w8_sets, w8_ordered = parse_w8_lists()
    meta = json.loads(CAT_JSON.read_text(encoding="utf-8"))
    cat_json = [(int(h), tuple(int(x) for x in v)) for h, v in meta["vertices"]]
    cat_json_set = set(cat_json)
    lean_set = {(h, tuple(v)) for h in range(5) for v in w8_sets[h]}
    lean_counts = [len(w8_sets[i]) for i in range(5)]
    json_counts = [sum(1 for h, _ in cat_json if h == i) for i in range(5)]
    expected_counts = [28, 5, 10, 22, 5]

    pts = [(h,) + u for h, u in cat_json]
    full = conflict_check(pts, [5, 7, 7, 7])
    internal = {}
    for h in range(5):
        internal[str(h)] = conflict_check([u for hh, u in cat_json if hh == h], [7, 7, 7])[
            "conflicting_pairs"]
    adjacent = {}
    for a, b in [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0)]:
        A = [u for h, u in cat_json if h == a]
        B = [u for h, u in cat_json if h == b]
        adjacent[f"{a}-{b}"] = cross_conflicts(A, B, [7, 7, 7])

    return {
        "source_json": rel(CAT_JSON),
        "source_json_sha256": sha256_file(CAT_JSON),
        "source_lean": rel(STAGE21),
        "source_lean_sha256": sha256_file(STAGE21),
        "lean_w8F_cards": lean_counts,
        "json_h_counts": json_counts,
        "expected_h_counts": expected_counts,
        "h_counts_match": json_counts == expected_counts and lean_counts == expected_counts,
        "json_vertices_equal_lean_w8F_union": cat_json_set == lean_set,
        "json_vertex_order_sorted_by_h_then_triple": cat_json == sorted(cat_json),
        "witness_json_metadata": {
            "record_id": meta.get("record_id"),
            "target_graph": meta.get("target_graph"),
            "catalyst_graph": meta.get("catalyst_graph"),
            "size": meta.get("size"),
            "h_counts": meta.get("h_counts"),
            "baseR5_lift_tau": meta.get("baseR5_lift_tau"),
            "baseR5_lift_formula": meta.get("baseR5_lift_formula"),
            "baseR5_lift_size": meta.get("baseR5_lift_size"),
            "previous_main_lean_record": meta.get("previous_main_lean_record"),
            "previous_core_map_record": meta.get("previous_core_map_record"),
        },
        "catalyst_C5_x_C7_pow3": {
            "moduli": [5, 7, 7, 7],
            "vertices": len(pts),
            "unique": full["unique"],
            "pairs_checked": full["pairs_checked"],
            "conflicting_pairs": full["conflicting_pairs"],
            "first_conflicts": full["first_conflicts"],
            "pass": full["pass"],
        },
        "internal_conflicts_per_h_in_C7_pow3": internal,
        "adjacent_h_cross_conflicts": adjacent,
        "all_checks_pass": bool(
            json_counts == expected_counts and lean_counts == expected_counts
            and cat_json_set == lean_set and full["pass"]
            and all(v == 0 for v in internal.values())
            and all(v == 0 for v in adjacent.values())),
    }


# ---------------------------------------------------------------------------
# Part 3: independent lift tau(h)=2h mod 5 and full 12143 verification
# ---------------------------------------------------------------------------
def part_lift():
    tries = {}
    for n in ["tB5", "tPH5", "tXV5", "tX05", "tXH5", "tPV5"]:
        tries[n] = parse_lean_trie(TANDON, n, 5, 5)
    fibers = {
        0: tries["tB5"],
        1: tries["tPH5"],
        2: sorted(set(tries["tXV5"]) | set(tries["tX05"])),
        3: tries["tXH5"],
        4: tries["tPV5"],
    }
    meta = json.loads(CAT_JSON.read_text(encoding="utf-8"))
    cat_json = [(int(h), tuple(int(x) for x in v)) for h, v in meta["vertices"]]
    tau = {h: (2 * h) % 5 for h in range(5)}

    components = []
    for h in range(5):
        n_cat = sum(1 for hh, _ in cat_json if hh == h)
        j = tau[h]
        components.append({
            "h": h,
            "catalyst_count": n_cat,
            "tau_h": j,
            "base_fiber_index": j,
            "base_fiber_count": len(fibers[j]),
            "product": n_cat * len(fibers[j]),
        })
    total = sum(c["product"] for c in components)

    # Construct in the order of the witness JSON vertices (h-major, triples
    # sorted) and sorted base fibers.
    lift_ordered = []
    for h, u in cat_json:
        for v in fibers[tau[h]]:
            lift_ordered.append(u + v)
    lift_set = set(lift_ordered)

    seeded_rows, seeded_bad = parse_coord_file(SEED12143, 8)
    seeded_set = set(seeded_rows)
    lift_cc = conflict_check(lift_ordered, [7] * 8)
    seeded_analysis = analyze_coord_file(SEED12143, 8)

    # What was verified: (i) regenerated set equals staged set, (ii) ordered
    # rows equal staged rows, (iii) exact zero conflicts for both.
    regenerated_file = HERE / "regenerated_witness_12143.txt"
    lines = [
        "# p4-w09 independent regeneration: 70-vertex catalyst lifted by tau(h)=2h mod 5",
        "# against zero-split baseR5 fibers parsed from ShannonC7/TandonDataLower.lean",
        "# coordinate order: catalyst triple (u0,u1,u2), then baseR5 5-tuple (v0..v4)",
    ]
    lines += [" ".join(str(x) for x in row) for row in lift_ordered]
    regenerated_file.write_text("\n".join(lines) + "\n", encoding="utf-8")

    return {
        "tau_map": tau,
        "components": components,
        "total": total,
        "expected_total": 12143,
        "size_check": total == 12143,
        "regenerated_source": "TandonDataLower.lean tries + witness JSON catalyst",
        "regenerated_vertices": len(lift_ordered),
        "regenerated_unique": len(lift_set),
        "regenerated_equals_staged_as_set": lift_set == seeded_set,
        "regenerated_equals_staged_row_for_row": lift_ordered == seeded_rows,
        "staged_file_analysis": seeded_analysis,
        "regenerated_conflict_check": lift_cc,
        "regenerated_file": rel(regenerated_file),
        "regenerated_sha256": sha256_file(regenerated_file),
        "all_checks_pass": bool(
            total == 12143 and len(lift_set) == 12143
            and lift_set == seeded_set and lift_ordered == seeded_rows
            and lift_cc["conflicting_pairs"] == 0
            and seeded_analysis["pass_zero_conflicts_unique_in_range"]
            and not seeded_bad),
    }


# ---------------------------------------------------------------------------
# Part 4: arithmetic of the heterogeneous lift
# ---------------------------------------------------------------------------
def part_arithmetic():
    h_counts = [28, 5, 10, 22, 5]
    tau = {h: (2 * h) % 5 for h in range(5)}
    base_by_fiber = [359, 8, 341, 26, 8]
    terms = [[h_counts[h], base_by_fiber[tau[h]]] for h in range(5)]
    products = [a * b for a, b in terms]
    total = sum(products)
    # Same sum grouped by base fiber index
    by_fiber = []
    for j in range(5):
        hs = [h for h in range(5) if tau[h] == j]
        cnt = sum(h_counts[h] for h in hs)
        by_fiber.append({"fiber_index": j, "fiber_size": base_by_fiber[j],
                         "catalyst_h": hs, "catalyst_count": cnt,
                         "product": cnt * base_by_fiber[j]})
    return {
        "formula": "28*359 + 5*341 + 10*8 + 22*8 + 5*26",
        "terms_h_order": terms,
        "products_h_order": products,
        "sum": total,
        "expected": 12143,
        "equals_12143": total == 12143,
        "by_base_fiber_bracket_order_0_to_4": by_fiber,
        "by_fiber_sum": sum(x["product"] for x in by_fiber),
        "baseR5_bracket_index_order": base_by_fiber,
        "ordering_note": (
            "In h-order [0,1,2,3,4] the coefficient vector is tau(h) ->"
            " [fib0,fib2,fib4,fib1,fib3] = [359,341,8,8,26];"
            " the witness JSON bracket '[359,8,341,26,8]' is in fiber-index"
            " order [fib0..fib4], so the two lists are a permutation of each other."
        ),
        "all_checks_pass": total == 12143 == sum(x["product"] for x in by_fiber),
    }


# ---------------------------------------------------------------------------
# Part 5: Pow8Lower block union arithmetic and regenerated 12119 witness
# ---------------------------------------------------------------------------
def part_pow8lower():
    names = ["B", "N", "A", "D", "O", "H", "V"]
    g5 = [parse_lean_trie(POW8, "g5_" + n, 5, 5) for n in names]
    g3 = [parse_lean_trie(POW8, "g3_" + n, 3, 3) for n in names]
    g5_cards = [len(x) for x in g5]
    g3_cards = [len(x) for x in g3]
    exp_g5 = [359, 322, 19, 26, 8, 8, 8]
    exp_g3 = [31, 29, 1, 2, 2, 2, 2]

    txt = _text(POW8)
    m = re.search(r"chosenBlocks8\s*:\s*List\s*\(Fin\s*7\s*×\s*Fin\s*7\)\s*:=\s*\[(.*?)\]",
                  txt, re.S)
    if not m:
        raise ValueError("chosenBlocks8 not found in Pow8Lower.lean")
    blocks = [(int(a), int(b)) for a, b in re.findall(r"\((\d+),\s*(\d+)\)", m.group(1))]
    expected_blocks = [(0, 0), (1, 5), (2, 5), (3, 6), (5, 3), (6, 1), (6, 2)]
    term_products = [g3_cards[a] * g5_cards[b] for a, b in blocks]
    asum = sum(term_products)

    # Regenerate the block-union witness in C7^(3+5) = C7^8:
    # coordinates are (u3, v5) = first 3 coords then last 5 (strongPowPiAppendIso).
    block_pts = []
    for a, b in blocks:
        for u in g3[a]:
            for v in g5[b]:
                block_pts.append(u + v)
    block_cc = conflict_check(block_pts, [7] * 8)
    block_union = set(block_pts)
    regenerated_file = HERE / "regenerated_pow8lower_12119_blockunion.txt"
    lines = [
        "# p4-w09 independent regeneration of Pow8Lower chosenBlocks8 block union",
        "# g3Tries (C7^3) x g5Tries (C7^5) -> C7^8; coordinates (u3, v5)",
    ]
    lines += [" ".join(str(x) for x in row) for row in sorted(block_union)]
    regenerated_file.write_text("\n".join(lines) + "\n", encoding="utf-8")

    # Stage25 venn 12119 witness
    venn_json = json.loads(VENN_JSON.read_text(encoding="utf-8"))
    venn_json_set = {tuple(int(x) for x in v) for v in venn_json["vertices"]}
    venn_analysis = analyze_coord_file(SEED12119, 8)
    venn_staged_set = set(parse_coord_file(SEED12119, 8)[0])
    intersection = len(venn_staged_set & block_union)

    return {
        "source": rel(POW8),
        "source_sha256": sha256_file(POW8),
        "g5_names": names,
        "g5_cards": g5_cards,
        "g5_expected": exp_g5,
        "g5_cards_match": g5_cards == exp_g5,
        "g3_cards": g3_cards,
        "g3_expected": exp_g3,
        "g3_cards_match": g3_cards == exp_g3,
        "chosenBlocks8": blocks,
        "chosenBlocks8_expected": expected_blocks,
        "chosenBlocks8_match": blocks == expected_blocks,
        "term_products": [
            {"block": list(b), "g3_card": g3_cards[b[0]], "g5_card": g5_cards[b[1]],
             "product": p}
            for b, p in zip(blocks, term_products)],
        "sum": asum,
        "expected": 12119,
        "sum_equals_12119": asum == 12119,
        "expanded_formula":
            "31*359 + 29*8 + 1*8 + 2*8 + 2*26 + 2*322 + 2*19 = 12119",
        "regenerated_block_union": {
            "vertices": len(block_pts),
            "unique": block_cc["unique"],
            "pairs_checked": block_cc["pairs_checked"],
            "conflicting_pairs": block_cc["conflicting_pairs"],
            "first_conflicts": block_cc["first_conflicts"],
            "pass": block_cc["pass"],
            "unique_equals_sum": len(block_union) == asum,
            "file": rel(regenerated_file),
            "sha256": sha256_file(regenerated_file),
        },
        "stage25_venn_json": {
            "file": rel(VENN_JSON),
            "sha256": sha256_file(VENN_JSON),
            "d": venn_json.get("d"), "size": venn_json.get("size"),
            "rate": venn_json.get("rate"),
            "staged_txt_analysis": venn_analysis,
            "staged_txt_equals_json_set": venn_staged_set == venn_json_set,
            "staged_txt_equals_json_ordered":
                [tuple(int(x) for x in v) for v in venn_json["vertices"]]
                == parse_coord_file(SEED12119, 8)[0],
        },
        "regenerated_block_union_vs_stage25_venn_intersection": intersection,
        "regenerated_block_union_is_distinct_from_venn":
            intersection < len(block_union),
        "all_checks_pass": bool(
            g5_cards == exp_g5 and g3_cards == exp_g3 and blocks == expected_blocks
            and asum == 12119 and block_cc["pass"] and len(block_union) == 12119
            and venn_analysis["pass_zero_conflicts_unique_in_range"]
            and venn_staged_set == venn_json_set),
    }


# ---------------------------------------------------------------------------
# Part 6: search for explicit 12127 coordinates in the repository
# ---------------------------------------------------------------------------
def _iter_files(root: Path, suffixes=None):
    skip_dirs = {".git", ".lake", "__pycache__", "node_modules", ".venv"}
    for dirpath, dirnames, filenames in os.walk(root):
        dirnames[:] = [d for d in dirnames if d not in skip_dirs]
        for fn in filenames:
            p = Path(dirpath) / fn
            if suffixes is not None and p.suffix.lower() not in suffixes:
                continue
            yield p


def part_search_12127():
    scan_dirs = [
        ROOT / "research/01_spectral_and_upper_atlas/c7_frontier_v2",
        ROOT / "research/02_discovery_stages/stage21",
        ROOT / "research/02_discovery_stages/stage23",
        ROOT / "research/04_specialized_attacks/stage25_theta_c7",
        DATA,
    ]
    name_hits = []
    text_hits = []
    coord_like_candidates = []
    files_scanned = 0
    for d in scan_dirs:
        if not d.exists():
            continue
        for p in _iter_files(d):
            files_scanned += 1
            if "12127" in p.name:
                name_hits.append(rel(p))
            if p.suffix.lower() in {".md", ".json", ".py", ".txt", ".lean"}:
                try:
                    if p.stat().st_size <= 8 * 1024 * 1024:
                        t = p.read_text(encoding="utf-8", errors="ignore")
                        occ = len(re.findall(r"(?<!\d)12127(?!\d)", t))
                        if occ:
                            text_hits.append({"file": rel(p),
                                              "occurrences": occ})
                except Exception:
                    pass
            if p.suffix.lower() in {".txt", ".csv"}:
                try:
                    n = p.read_bytes().count(b"\n") + 1
                    # a coordinate dump for 12127 vertices would have ~12127 lines
                    if 12000 <= n <= 12250:
                        coord_like_candidates.append({"file": rel(p), "lines": n})
                except Exception:
                    pass

    # Check whether the plane4 handoff/result JSONs embed a large coordinate array.
    plane4 = ROOT / "research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane4"
    embedded = []
    for fn in ["p4_phaseA_handoff.json", "p4_phaseB_handoff_for_plane3.json",
               "p4_phaseB_results.json"]:
        p = plane4 / fn
        if not p.exists():
            continue
        j = json.loads(p.read_text(encoding="utf-8"))
        large_lists = []

        def walk(o, path):
            if isinstance(o, list):
                if len(o) >= 50:
                    large_lists.append({
                        "json_path": path, "length": len(o),
                        "first_element_type": type(o[0]).__name__ if o else None,
                    })
                for i, v in enumerate(o):
                    if isinstance(v, (dict, list)):
                        walk(v, path + f"[{i}]")
            elif isinstance(o, dict):
                for k, v in o.items():
                    walk(v, path + "/" + k)

        walk(j, "")
        large_lists.sort(key=lambda x: -x["length"])
        embedded.append({
            "file": rel(p),
            "large_lists_ge_50": large_lists[:10],
            "any_list_ge_1000": any(x["length"] >= 1000 for x in large_lists),
            "any_list_len_12127": any(x["length"] == 12127 for x in large_lists),
        })

    core_maps = {}
    for p in [
        ROOT / "research/01_spectral_and_upper_atlas/c7_frontier_v2/CORE_THEORY_MAP.md",
        ROOT / "research/04_specialized_attacks/stage25_theta_c7/CORE_THEORY_MAP.md",
        ROOT / "research/05_exact_theta_stages/stage26_theta_c7/CORE_THEORY_MAP.md",
    ]:
        if p.exists():
            t = p.read_text(encoding="utf-8", errors="ignore")
            core_maps[rel(p)] = {
                "mentions_12127": t.count("12127"),
                "mentions_12143": t.count("12143"),
                "mentions_12119": t.count("12119"),
            }

    # Does the coordinate file referenced by the plane4 scripts exist here?
    external_exists = EXTERNAL_12127.exists()

    return {
        "repo_root": "shannon (resolved from script location)",
        "scan_dirs": [rel(d) for d in scan_dirs],
        "files_scanned": files_scanned,
        "files_with_12127_in_name": sorted(name_hits),
        "text_files_mentioning_12127": sorted(text_hits, key=lambda x: x["file"]),
        "candidate_coordinate_txt_files_with_around_12127_lines": coord_like_candidates,
        "core_theory_map_mentions": core_maps,
        "plane4_json_embedded_large_lists": embedded,
        "external_coordinate_path_referenced_by_repo_scripts": str(EXTERNAL_12127),
        "external_path_exists_here": bool(external_exists),
        "external_mount_exists_here": Path("/mnt/nvme2tb").exists(),
        "conclusion": (
            "No explicit 12127 coordinate file exists in the repository. "
            "The only coordinate source referenced by repo code is "
            "CORE_DIR/core_d8_12127.txt = /mnt/nvme2tb/.../core_d8_12127.txt, "
            "which is absent on this machine; handoff JSONs contain only "
            "metadata/summary statistics (largest embedded list has length 120), "
            "and 12127 appears only in prose, filenames/keys, and scalar summaries. "
            "The three CORE_THEORY_MAP.md files contain no literal '12127'; the "
            "c7_frontier_v2 map currently lists 12143 and the stage25 map lists 12119. "
            "So the claimed 12127 record is prose/metadata only here and cannot be "
            "independently re-verified from explicit coordinates in this checkout; "
            "it is in any case superseded by the verified 12143 record."
        ),
    }


# ---------------------------------------------------------------------------
# Part 7: provenance ladder with exact evidence
# ---------------------------------------------------------------------------
def part_ladder(lift, base, catalyst, pow8, search):
    def rate(M):
        return M ** (1.0 / 8)

    # 12111: decode integer witness and re-verify both encoded and decoded forms.
    wit_analysis = analyze_coord_file(SEED12111, 8)
    coded_ids = [int(x) for x in SEED12111_CODED.read_text().split()]
    decoded = []
    for t in coded_ids:
        v = [0] * 8
        for k in range(7, -1, -1):
            v[k] = t % 7
            t //= 7
        decoded.append(tuple(v))
    decoded_set = set(decoded)
    staged_coords_set = set(parse_coord_file(SEED12111, 8)[0])
    coded_ok = (len(coded_ids) == 12111 and min(coded_ids) >= 0
                and max(coded_ids) < 7 ** 8 and len(set(coded_ids)) == 12111)

    # 10633: linear quotient witness.
    quot_analysis = analyze_coord_file(SEED10633, 8)

    # Cross-check the staged 10633 / 12111 / venn files against their repo sources.
    return {
        "ordering_note": (
            "Ladder from largest to smallest verified/claimed d=8 independent-set"
            " size M.  rate = M^(1/8).  All exact conflict checks were run on the"
            " staged explicit-coordinate files with p4-w09's own bitmask verifier."
        ),
        "records": [
            {
                "M": 12143,
                "label": "Stage21 cycle1 C1 record (new world record; supersedes all below)",
                "status": "computer-assisted (exact arithmetic); witness reconstructed and verified",
                "rate_M_pow_1_over_8": rate(12143),
                "evidence": {
                    "lean_theorem": "ShannonC7.Stage21Records.alpha_c7_pow8_ge_12143",
                    "lean_file": "ShannonC7/Stage21Records.lean",
                    "lean_theorem_line": 2537,
                    "lift_theorem": "ShannonC7.Stage21Records.c5_baseR5_het_lift (line 2295)",
                    "witness_json": "research/02_discovery_stages/stage21/cycle1/witness_wa_c1_c5_c7_d3_pow8_12143.json",
                    "note_stage21c1_absent": "ShannonC7/Stage21C1.lean does not exist in this checkout; the theorem lives in ShannonC7/Stage21Records.lean under namespace ShannonC7.Stage21Records.",
                    "staged_coords": "runs/round1/pod4_witness/data/d8_stage21_12143.txt",
                    "staged_sha256": lift["staged_file_analysis"]["sha256"],
                    "parsed_lines": lift["staged_file_analysis"]["parsed_lines"],
                    "unique_vertices": lift["staged_file_analysis"]["unique_vertices"],
                    "conflicting_pairs": lift["staged_file_analysis"]["conflicting_pairs"],
                    "pairs_checked": lift["staged_file_analysis"]["pairs_checked_C_M_2"],
                    "pass": lift["staged_file_analysis"]["pass_zero_conflicts_unique_in_range"],
                    "regenerated_equals_staged_row_for_row": lift["regenerated_equals_staged_row_for_row"],
                    "decomposition": "catalyst h-counts [28,5,10,22,5] lifted by tau(h)=2h mod 5 against baseR5 fibers [359,8,341,26,8] -> 12143",
                },
            },
            {
                "M": 12127,
                "label": "claimed previous CORE_THEORY_MAP / core_d8_12127 record",
                "status": "claimed only in prose/metadata in this checkout; NOT independently verified (no explicit coordinates found)",
                "rate_M_pow_1_over_8": rate(12127),
                "evidence": {
                    "claimed_in": [
                        "research/02_discovery_stages/stage21/cycle1/witness_wa_c1_c5_c7_d3_pow8_12143.json field previous_core_map_record=12127",
                        "research/02_discovery_stages/stage21/cycle1/audit_c1.md (+16 over Map 12,127)",
                        "research/01_spectral_and_upper_atlas/c7_frontier_v2/THEORY_LEDGER.md line 20 lists d=8 >= 12127",
                        "research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane4/report.md tables for core_d8_12127 / esc_d8_12127",
                        "research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/referee/wave2_verdict.json esc_d8_spinor_odd_z14_12127 valid=true",
                    ],
                    "explicit_coordinates_in_repo": False,
                    "coordinate_source_referenced_by_repo_code": str(EXTERNAL_12127) + " (read via CORE_DIR in p4_phaseA_fano_cd8_and_unjam.py)",
                    "external_path_exists_here": search["external_path_exists_here"],
                    "why_unverifiable": "Only scalar/metadata entries (N=12127, rate 3.239434, valid=true, geometry statistics) exist in repo JSON/MD; no 12127-vector list is present. The core_d8_12127.txt data lives outside the repo on /mnt/nvme2tb, which is not mounted/present here.",
                    "superseded_by": 12143,
                    "search_summary": {
                        "files_with_12127_in_name": search["files_with_12127_in_name"],
                        "candidate_coordinate_txt_files_with_around_12127_lines": search["candidate_coordinate_txt_files_with_around_12127_lines"],
                        "any_plane4_json_list_ge_1000": [x["any_list_ge_1000"] for x in search["plane4_json_embedded_large_lists"]],
                        "core_theory_map_mentions": search["core_theory_map_mentions"],
                    },
                },
            },
            {
                "M": 12119,
                "label": "Pow8Lower pure-kernel block-union record; also Stage25 chiral Venn v2x4 witness",
                "status": "computer-assisted (exact arithmetic); both the regenerated block union and the stage25 venn witness verified",
                "rate_M_pow_1_over_8": rate(12119),
                "evidence": {
                    "lean_theorem": "ShannonC7.alpha_c7_pow8_ge_12119",
                    "lean_file": "ShannonC7/Pow8Lower.lean",
                    "lean_theorem_line": 459,
                    "chosenBlocks8_sum_line": 456,
                    "chosenBlocks8": pow8["chosenBlocks8"],
                    "g3_cards": pow8["g3_cards"],
                    "g5_cards": pow8["g5_cards"],
                    "term_products": pow8["term_products"],
                    "arithmetic_sum": pow8["sum"],
                    "regenerated_block_union": pow8["regenerated_block_union"],
                    "stage25_venn_staged_file": pow8["stage25_venn_json"]["staged_txt_analysis"]["file"],
                    "stage25_venn_sha256": pow8["stage25_venn_json"]["staged_txt_analysis"]["sha256"],
                    "stage25_venn_parsed_lines": pow8["stage25_venn_json"]["staged_txt_analysis"]["parsed_lines"],
                    "stage25_venn_conflicting_pairs": pow8["stage25_venn_json"]["staged_txt_analysis"]["conflicting_pairs"],
                    "stage25_venn_equals_json_vertices": pow8["stage25_venn_json"]["staged_txt_equals_json_set"],
                    "distinct_12119_witnesses": pow8["regenerated_block_union_is_distinct_from_venn"],
                    "block_union_vs_venn_intersection": pow8["regenerated_block_union_vs_stage25_venn_intersection"],
                    "note": "Two different 12119-vertex sets were verified: the Lean chosenBlocks8 block union (regenerated here, intersection with the stage25 venn set is only 8 vertices) and the stage25 venn JSON (also 0 conflicts).",
                },
            },
            {
                "M": 12111,
                "label": "Stage5 Track1D WIT_STRIKE3 d=8 product/seed record (33 x 367 seeded feed)",
                "status": "computer-assisted (exact arithmetic); decoded and verified",
                "rate_M_pow_1_over_8": rate(12111),
                "evidence": {
                    "repo_source_file": rel(WIT_STRIKE_SRC),
                    "repo_source_sha256": sha256_file(WIT_STRIKE_SRC),
                    "staged_coded_file": rel(SEED12111_CODED),
                    "staged_coded_sha256": sha256_file(SEED12111_CODED),
                    "staged_coords_file": rel(SEED12111),
                    "staged_coords_sha256": wit_analysis["sha256"],
                    "coded_records": len(coded_ids),
                    "coded_all_unique_and_in_range_0_to_7pow8": coded_ok,
                    "decoded_equals_staged_coords_ordered": decoded == parse_coord_file(SEED12111, 8)[0],
                    "parsed_lines": wit_analysis["parsed_lines"],
                    "unique_vertices": wit_analysis["unique_vertices"],
                    "conflicting_pairs": wit_analysis["conflicting_pairs"],
                    "pairs_checked": wit_analysis["pairs_checked_C_M_2"],
                    "pass": wit_analysis["pass_zero_conflicts_unique_in_range"],
                    "provenance": "SHANNON Stage5 Track1D strike 3B GPU run, WIT_STRIKE3_D8_FINAL_d8_sz12111.txt; Stage23 cycle2 wb_s23c2_wave1a_d8_W66666_12111.json exports_d8_12111 seed_weight=12111 (33 x 367 seeded d=8 quotient feeds c7_8_WLxW66666_Z6xZ5 etc.).",
                    "superseded_by": [12119, 12127, 12143],
                },
            },
            {
                "M": 10633,
                "label": "d=8 |H|=49 linear-quotient record (217 cosets)",
                "status": "computer-assisted (exact arithmetic); verified",
                "rate_M_pow_1_over_8": rate(10633),
                "evidence": {
                    "repo_source_file": rel(QUOT_SRC),
                    "staged_file": rel(SEED10633),
                    "sha256": quot_analysis["sha256"],
                    "sha_matches_repo_source": sha256_file(QUOT_SRC) == sha256_file(SEED10633),
                    "parsed_lines": quot_analysis["parsed_lines"],
                    "unique_vertices": quot_analysis["unique_vertices"],
                    "conflicting_pairs": quot_analysis["conflicting_pairs"],
                    "pairs_checked": quot_analysis["pairs_checked_C_M_2"],
                    "pass": quot_analysis["pass_zero_conflicts_unique_in_range"],
                    "provenance": "research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks/d8_M10633.txt + d8_M10633_verification.json; README states 217 cosets, |H|=49, 10633^(1/8)=3.18663247, below Pow8Lower 12119.",
                    "superseded_by": [12111, 12119, 12127, 12143],
                },
            },
        ],
        "all_verified_pass": bool(
            lift["all_checks_pass"] and base["all_checks_pass"]
            and catalyst["all_checks_pass"] and pow8["all_checks_pass"]
            and wit_analysis["pass_zero_conflicts_unique_in_range"]
            and quot_analysis["pass_zero_conflicts_unique_in_range"]),
        "12111_checks": {
            "parsed_lines": wit_analysis["parsed_lines"],
            "unique_vertices": wit_analysis["unique_vertices"],
            "conflicting_pairs": wit_analysis["conflicting_pairs"],
            "coded_ok": coded_ok,
            "decoded_equals_staged": decoded == parse_coord_file(SEED12111, 8)[0],
            "staged_coords_set_equals_decoded": staged_coords_set == decoded_set,
        },
        "10633_checks": {
            "parsed_lines": quot_analysis["parsed_lines"],
            "unique_vertices": quot_analysis["unique_vertices"],
            "conflicting_pairs": quot_analysis["conflicting_pairs"],
        },
    }


def main():
    base = part_baseR5()
    catalyst = part_catalyst()
    lift = part_lift()
    arith = part_arithmetic()
    pow8 = part_pow8lower()
    search = part_search_12127()
    ladder = part_ladder(lift, base, catalyst, pow8, search)

    # write a plain 742-vertex baseR5 embedding file for reuse
    base_file = HERE / "regenerated_baseR5_742.txt"
    tries = {n: parse_lean_trie(TANDON, n, 5, 5)
             for n in ["tB5", "tPH5", "tXV5", "tX05", "tXH5", "tPV5"]}
    fibers = {
        0: tries["tB5"], 1: tries["tPH5"],
        2: sorted(set(tries["tXV5"]) | set(tries["tX05"])),
        3: tries["tXH5"], 4: tries["tPV5"],
    }
    b_lines = ["# p4-w09 regenerated zero-split baseR5 fibers: columns h v0 v1 v2 v3 v4"]
    for h in range(5):
        for v in fibers[h]:
            b_lines.append(" ".join([str(h)] + [str(x) for x in v]))
    base_file.write_text("\n".join(b_lines) + "\n", encoding="utf-8")
    base["regenerated_baseR5_742_file"] = rel(base_file)
    base["regenerated_baseR5_742_sha256"] = sha256_file(base_file)

    checks = {
        "baseR5_cards_and_742_embedding_zero_conflicts": base["all_checks_pass"],
        "catalyst_70_in_C5xC7pow3_zero_conflicts_h_counts": catalyst["all_checks_pass"],
        "lift_12143_equals_staged_zero_conflicts": lift["all_checks_pass"],
        "arithmetic_12143": arith["all_checks_pass"],
        "pow8lower_12119_arithmetic_and_witness": pow8["all_checks_pass"],
        "ladder_verified_records": ladder["all_verified_pass"],
        "12127_explicit_coords_in_repo": False,
    }
    out = {
        "agent": "p4-w09",
        "pod": "pod4_witness",
        "task": "d=8 record provenance deconstruction (12143, 12127 claimed, 12119, 12111, 10633)",
        "status": "computer-assisted (exact arithmetic)",
        "repo_paths_are_relative_to": "repository root (shannon)",
        "script": "script.py",
        "checks": checks,
        "all_conflict_and_arithmetic_checks_pass": all(
            v for k, v in checks.items() if k != "12127_explicit_coords_in_repo"),
        "baseR5": base,
        "catalyst": catalyst,
        "lift": lift,
        "arithmetic_12143": arith,
        "pow8lower_12119": pow8,
        "search_12127": search,
        "provenance_ladder": ladder,
    }
    return out


if __name__ == "__main__":
    result = main()
    print(json.dumps(result, indent=2, sort_keys=True))
    bad = [k for k, v in result["checks"].items()
           if k != "12127_explicit_coords_in_repo" and not v]
    if bad:
        print("FAILED CHECKS: " + ", ".join(bad), file=sys.stderr)
        raise SystemExit(1)
