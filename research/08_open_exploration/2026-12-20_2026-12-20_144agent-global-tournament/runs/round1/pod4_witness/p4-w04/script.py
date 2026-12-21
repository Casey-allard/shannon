#!/usr/bin/env python3
"""p4-w04: standalone exact verification of the three top d=8 record candidates.

Verifies, with exact integer arithmetic only (stdlib; no imports from other
pod/lead scripts):

  1. d8_stage21_12143.txt            (M=12143, materialized Stage21C1 lift)
  2. d8_venn_12119.txt               (M=12119, extracted d8_venn_v2x4_12119.json)
  3. d8_WIT_STRIKE3_12111_coords.txt (M=12111, decoded WIT_STRIKE3 d8 witness)

For each witness it reports: sha256, arity/range/duplicate checks, exact
zero-conflict check in C_7^{boxtimes 8} via big-integer coordinate bitmasks,
M, pairs checked C(M,2), and rate M^(1/8).

It also reproduces the two materialized/decoded witnesses from their
read-only repository sources, and independently re-implements the 70-vertex
catalyst + baseR5 lift from `ShannonC7/TandonDataLower.lean` and the Stage21
JSON to test byte-for-byte reproducibility (identical sha256) of the 12143
witness.

Only finite lower-bound witnesses are verified here.  Nothing in this script
claims an asymptotic upper bound.
"""
from __future__ import annotations

import hashlib
import json
import re
import shutil
from collections import Counter
from pathlib import Path


HERE = Path(__file__).resolve().parent
POD = HERE.parent
ROOT = HERE.parents[6]
DATA = POD / "data"
WIT = HERE / "witnesses"

LEAN_PATH = ROOT / "ShannonC7" / "TandonDataLower.lean"
STAGE21_JSON = (
    ROOT
    / "research/02_discovery_stages/stage21/cycle1/"
    / "witness_wa_c1_c5_c7_d3_pow8_12143.json"
)
VENN_JSON = (
    ROOT
    / "research/04_specialized_attacks/stage25_theta_c7/primal/"
    / "d8_venn_v2x4_12119.json"
)
WIT_INT_REPO = (
    ROOT
    / "research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/"
    / "track1d_gpu_e8/WIT_STRIKE3_D8_FINAL_d8_sz12111.txt"
)

D = 8
NSPACE = 7 ** D

# Files copied into ./witnesses/ from ../data/ (staged read-only inputs).
WITNESS_FILES = [
    "d8_stage21_12143.txt",
    "d8_venn_12119.txt",
    "d8_WIT_STRIKE3_12111_coords.txt",
    # raw integer encoding, needed to independently validate the base-7 decode
    "d8_WIT_STRIKE3_12111.txt",
]

TOP3 = [
    ("stage21_c1_12143", "d8_stage21_12143.txt"),
    ("venn_v2x4_12119", "d8_venn_12119.txt"),
    ("wit_strike3_12111", "d8_WIT_STRIKE3_12111_coords.txt"),
]


def sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def sha256_file(path: Path) -> str:
    return sha256_bytes(path.read_bytes())


# ---------------------------------------------------------------------------
# Exact witness verification (big-integer coordinate bitmasks)
# ---------------------------------------------------------------------------
def parse_rows(path: Path, d: int):
    """Parse whitespace-separated coordinate rows, ignoring comments/blanks."""
    wrong_arity = []
    non_integer = []
    rows = []
    text = path.read_text(encoding="utf-8")
    for lineno, raw in enumerate(text.splitlines(), 1):
        s = raw.strip()
        if not s or s.startswith("#"):
            continue
        parts = s.split()
        if len(parts) != d:
            wrong_arity.append(
                {"line": lineno, "n_fields": len(parts), "raw": raw[:120]}
            )
            continue
        try:
            v = tuple(int(x) for x in parts)
        except ValueError:
            non_integer.append({"line": lineno, "raw": raw[:120]})
            continue
        rows.append((lineno, v))
    return rows, wrong_arity, non_integer


def conflict_pairs_bitmask(verts, d):
    """Count unordered conflicting pairs and collect a few examples.

    For each coordinate j and digit a, B[j][a] is the bitmask of vertices whose
    j-th coordinate equals a.  The vertices equal or adjacent to u in every
    coordinate are  AND_j (B[j][u_j-1] | B[j][u_j] | B[j][u_j+1]).  Removing u
    itself, any remaining bit is a conflict partner of u.  Every unordered
    conflict pair is found from both endpoints, so the directed sum is halved.
    """
    m = len(verts)
    B = [[0] * 7 for _ in range(d)]
    for i, v in enumerate(verts):
        bit = 1 << i
        for j, a in enumerate(v):
            B[j][a] |= bit
    full = (1 << m) - 1
    directed = 0
    examples = []
    for i, u in enumerate(verts):
        mask = full
        for j in range(d):
            x = u[j]
            mask &= B[j][(x - 1) % 7] | B[j][x] | B[j][(x + 1) % 7]
        mask &= ~(1 << i)
        c = mask.bit_count()
        directed += c
        if c and len(examples) < 10:
            k = (mask & -mask).bit_length() - 1
            examples.append(
                {
                    "u": list(u),
                    "v": list(verts[k]),
                    "diff_mod7": [(verts[k][t] - u[t]) % 7 for t in range(d)],
                    "degree_in_conflict_graph": c,
                }
            )
    assert directed % 2 == 0
    return directed // 2, examples


def verify_witness(path: Path, d: int) -> dict:
    rows, wrong_arity, non_integer = parse_rows(path, d)
    out_of_range = 0
    good = []
    for _ln, v in rows:
        if all(0 <= x < 7 for x in v):
            good.append(v)
        else:
            out_of_range += 1
    # Deduplicate (preserving first occurrence order) and count duplicates.
    seen = set()
    unique = []
    duplicates = 0
    for v in good:
        if v in seen:
            duplicates += 1
        else:
            seen.add(v)
            unique.append(v)
    M = len(unique)
    pairs = M * (M - 1) // 2
    conflicting, conflicts_first = conflict_pairs_bitmask(unique, d)
    rate = (M ** (1.0 / d)) if M else 0.0
    ok = (
        not wrong_arity
        and not non_integer
        and out_of_range == 0
        and duplicates == 0
        and conflicting == 0
        and M > 0
    )
    return {
        "d": d,
        "space_size_7_pow_d": 7 ** d,
        "sha256": sha256_file(path),
        "bytes": path.stat().st_size,
        "parsed_rows": len(rows),
        "unique_vertices_M": M,
        "all_rows_have_arity_d": len(wrong_arity) == 0,
        "wrong_arity_count": len(wrong_arity),
        "wrong_arity_examples": wrong_arity[:5],
        "non_integer_count": len(non_integer),
        "out_of_range_count": out_of_range,
        "range_all_0_to_6": out_of_range == 0 and len(rows) > 0,
        "duplicates_count": duplicates,
        "pairs_checked_C_M_2": pairs,
        "conflicting_pairs": conflicting,
        "conflicts_first": conflicts_first,
        "rate_M_pow_1_over_d": rate,
        "pass_zero_conflicts_unique_in_range_arity": bool(ok),
    }


# ---------------------------------------------------------------------------
# Independent Lean Trie7 parser (read-only source ShannonC7/TandonDataLower.lean)
# ---------------------------------------------------------------------------
TRIE_TOKEN = re.compile(r"\.node|\.empty|\.leaf|\(|\)")
TRIE_NAMES = ["tB5", "tPH5", "tPV5", "tX05", "tXH5", "tXV5"]


def parse_lean_trie(lean_text: str, name: str, depth: int = 5):
    """Parse `def <name> : Trie7 5 := (.node ... )` into sorted 5-tuples.

    Trie7 semantics (ShannonC7/TrieVerifier.lean): `.node c0 .. c6` branches on
    the first coordinate (child a = digit a); `.leaf` is the unique word of
    length 0.  Hence each root-to-leaf path is a 5-tuple in coordinate order.
    """
    m = re.search(
        rf"^def\s+{re.escape(name)}\s*:\s*Trie7\s+{depth}\s*:=\s*(.*)$",
        lean_text,
        flags=re.MULTILINE,
    )
    if not m:
        raise ValueError(f"Lean trie definition {name!r} not found")
    body = m.group(1)
    toks = TRIE_TOKEN.findall(body)
    pos = 0

    def parse_node(depth_left: int):
        nonlocal pos
        if pos >= len(toks):
            raise ValueError(f"{name}: unexpected end of trie tokens")
        tok = toks[pos]
        pos += 1
        if tok == "(":
            result = parse_node(depth_left)
            if pos >= len(toks) or toks[pos] != ")":
                raise ValueError(f"{name}: missing closing parenthesis")
            pos += 1
            return result
        if tok == ".empty":
            return []
        if tok == ".leaf":
            if depth_left != 0:
                raise ValueError(f"{name}: .leaf at depth_left={depth_left}")
            return [()]
        if tok == ".node":
            if depth_left <= 0:
                raise ValueError(f"{name}: .node at depth_left={depth_left}")
            children = [parse_node(depth_left - 1) for _ in range(7)]
            out = []
            for digit, child in enumerate(children):
                for rest in child:
                    out.append((digit,) + rest)
            return out
        raise ValueError(f"{name}: bad token {tok!r}")

    result = parse_node(depth)
    if pos != len(toks):
        raise ValueError(
            f"{name}: {len(toks) - pos} trailing tokens after parse"
        )
    # Basic structural checks on the parsed set.
    if any(len(v) != depth for v in result):
        raise ValueError(f"{name}: parsed word of wrong length")
    if any(not (0 <= x < 7) for v in result for x in v):
        raise ValueError(f"{name}: parsed digit outside 0..6")
    if len(set(result)) != len(result):
        raise ValueError(f"{name}: duplicate word in trie")
    return sorted(result)


def parse_lean_declared_card(lean_text: str, name: str):
    m = re.search(
        rf"theorem\s+{re.escape(name)}_card\s*:\s*{re.escape(name)}\.card\s*=\s*(\d+)\s*:=\s*rfl",
        lean_text,
    )
    return int(m.group(1)) if m else None


# ---------------------------------------------------------------------------
# Provenance / reproducibility
# ---------------------------------------------------------------------------
def provenance(verification: dict):
    lean_text = LEAN_PATH.read_text(encoding="utf-8")
    tris = {name: parse_lean_trie(lean_text, name, depth=5) for name in TRIE_NAMES}
    declared_cards = {
        name: parse_lean_declared_card(lean_text, name) for name in TRIE_NAMES
    }
    lean_section = {
        "path": str(LEAN_PATH.relative_to(ROOT)),
        "sha256": sha256_file(LEAN_PATH),
        "note": (
            "Trie7 `.node c0..c6` branches on the first StrongPowV coordinate "
            "(ShannonC7/TrieVerifier.lean lines 28-31, 180-191)."
        ),
        "declared_card_theorems": declared_cards,
        "parsed_counts": {name: len(tris[name]) for name in TRIE_NAMES},
        "parsed_counts_match_lean_card_theorems": all(
            declared_cards[name] is None or declared_cards[name] == len(tris[name])
            for name in TRIE_NAMES
        ),
    }

    # ---- 12143: independently re-run the catalyst + baseR5 lift --------------
    cat = json.loads(STAGE21_JSON.read_text(encoding="utf-8"))
    pts = [(int(h), tuple(int(x) for x in u)) for h, u in cat["vertices"]]
    h_counter = dict(sorted(Counter(h for h, _ in pts).items()))
    catalyst_conflicts = 0
    for i in range(len(pts)):
        hi, ui = pts[i]
        for j in range(i + 1, len(pts)):
            hj, uj = pts[j]
            # conflict in C5 x C7^3 means equal/adjacent in every coordinate
            if (hj - hi) % 5 in (0, 1, 4) and all(
                (uj[k] - ui[k]) % 7 in (0, 1, 6) for k in range(3)
            ):
                catalyst_conflicts += 1

    tXV5_set = set(tris["tXV5"])
    tX05_set = set(tris["tX05"])
    fibers = {
        0: tris["tB5"],
        1: tris["tPH5"],
        2: sorted(tXV5_set | tX05_set),
        3: tris["tXH5"],
        4: tris["tPV5"],
    }
    fiber_sizes = {str(k): len(v) for k, v in fibers.items()}
    tau = lambda h: (2 * h) % 5  # noqa: E731
    lifted = []
    for h, u in pts:
        for v in fibers[tau(h)]:
            lifted.append(u + v)
    regen_12143 = (
        "# Materialized from Stage21C1 record: 70-vertex C5 x C7^3 catalyst "
        "lifted via tau(h)=2h mod 5\n"
        "# against baseR5 fibers parsed from ShannonC7/TandonDataLower.lean; "
        "see materialize_d8_12143.py\n"
        + "\n".join(" ".join(map(str, v)) for v in lifted)
        + "\n"
    ).encode("utf-8")
    staged_12143 = (WIT / "d8_stage21_12143.txt").read_bytes()
    stage21 = {
        "json_path": str(STAGE21_JSON.relative_to(ROOT)),
        "json_sha256": sha256_file(STAGE21_JSON),
        "record_id": cat.get("record_id"),
        "target_graph": cat.get("target_graph"),
        "catalyst_graph": cat.get("catalyst_graph"),
        "catalyst_vertices": len(pts),
        "catalyst_unique_vertices": len(set(pts)),
        "catalyst_h_counts_from_json": cat.get("h_counts"),
        "catalyst_h_counts_recomputed": h_counter,
        "catalyst_conflicting_pairs": catalyst_conflicts,
        "tau": "h -> 2*h mod 5",
        "lean_fiber_sets": {
            "0": "tB5",
            "1": "tPH5",
            "2": "tXV5 union tX05",
            "3": "tXH5",
            "4": "tPV5",
        },
        "lean_fiber_sizes": fiber_sizes,
        "tXV5_and_tX05_disjoint": tXV5_set.isdisjoint(tX05_set),
        "lift_count_formula": (
            f"{h_counter[0]}*{len(fibers[0])} + {h_counter[1]}*{len(fibers[tau(1)])} + "
            f"{h_counter[2]}*{len(fibers[tau(2)])} + {h_counter[3]}*{len(fibers[tau(3)])} + "
            f"{h_counter[4]}*{len(fibers[tau(4)])}"
        ),
        "regenerated_lifted_count": len(lifted),
        "regenerated_unique_count": len(set(lifted)),
        "regenerated_sha256": sha256_bytes(regen_12143),
        "staged_witness_sha256": sha256_bytes(staged_12143),
        "bytes_identical_to_staged": regen_12143 == staged_12143,
    }

    # ---- 12119: re-extract ordered vertex list from repo JSON ----------------
    venn = json.loads(VENN_JSON.read_text(encoding="utf-8"))
    venn_verts = [tuple(int(x) for x in v) for v in venn["vertices"]]
    regen_12119 = (
        "# source: wick research/04_specialized_attacks/stage25_theta_c7/primal/"
        "d8_venn_v2x4_12119.json\n"
        "# d=8 size=12119 rate=3.2391670664444128 min_1d_slice=1105\n"
        + "\n".join(" ".join(map(str, v)) for v in venn_verts)
        + "\n"
    ).encode("utf-8")
    staged_12119 = (WIT / "d8_venn_12119.txt").read_bytes()
    venn_prov = {
        "json_path": str(VENN_JSON.relative_to(ROOT)),
        "json_sha256": sha256_file(VENN_JSON),
        "json_d": venn.get("d"),
        "json_size": venn.get("size"),
        "json_rate": venn.get("rate"),
        "json_vertex_count": len(venn_verts),
        "regenerated_sha256": sha256_bytes(regen_12119),
        "staged_witness_sha256": sha256_bytes(staged_12119),
        "bytes_identical_to_staged": regen_12119 == staged_12119,
    }

    # ---- 12111: validate big-endian base-7 decoding convention --------------
    int_tokens = (WIT / "d8_WIT_STRIKE3_12111.txt").read_text(
        encoding="utf-8"
    ).split()
    ids = [int(t) for t in int_tokens]

    def decode_be(t: int, d: int):
        v = [0] * d
        for k in range(d - 1, -1, -1):
            v[k] = t % 7
            t //= 7
        return tuple(v)

    def decode_le(t: int, d: int):
        v = [0] * d
        for k in range(d):
            v[k] = t % 7
            t //= 7
        return tuple(v)

    be_rows = [decode_be(t, D) for t in ids]
    regen_12111 = (
        "# decoded big-endian base-7 from d8_WIT_STRIKE3_12111.txt\n"
        + "\n".join(" ".join(map(str, v)) for v in be_rows)
        + "\n"
    ).encode("utf-8")
    staged_12111 = (WIT / "d8_WIT_STRIKE3_12111_coords.txt").read_bytes()
    # Little-endian is the coordinate reversal of big-endian (a C7^8
    # automorphism), so independence holds for both; only big-endian matches
    # the staged coordinate file and the original repo verifier convention.
    le_rows = [decode_le(t, D) for t in ids]
    le_conf, _ = conflict_pairs_bitmask(le_rows, D)
    wit_prov = {
        "integer_file": "d8_WIT_STRIKE3_12111.txt",
        "integer_file_sha256": sha256_file(WIT / "d8_WIT_STRIKE3_12111.txt"),
        "repo_source_file": str(WIT_INT_REPO.relative_to(ROOT)),
        "repo_source_file_sha256": sha256_file(WIT_INT_REPO),
        "integer_file_matches_repo_source": (
            sha256_file(WIT / "d8_WIT_STRIKE3_12111.txt")
            == sha256_file(WIT_INT_REPO)
        ),
        "integer_tokens": len(int_tokens),
        "integer_unique_count": len(set(ids)),
        "integer_min": min(ids),
        "integer_max": max(ids),
        "integer_range_ok_0_to_7_pow_8_minus_1": (
            min(ids) >= 0 and max(ids) < NSPACE
        ),
        "decoding_convention_validated": "big-endian base-7: first coordinate is most significant",
        "big_endian_matches_staged_coords_file": regen_12111 == staged_12111,
        "big_endian_regenerated_sha256": sha256_bytes(regen_12111),
        "staged_coords_sha256": sha256_bytes(staged_12111),
        "little_endian_note": (
            "little-endian decode is the coordinate reversal of big-endian "
            "(a C7^8 automorphism); its conflict count is also 0, so it cannot "
            "be distinguished by validity, only by matching the recorded file."
        ),
        "little_endian_conflicting_pairs": le_conf,
    }

    return {
        "lean_source": lean_section,
        "stage21_12143_reproduction": stage21,
        "venn_12119_extraction": venn_prov,
        "wit_strike3_12111_decoding": wit_prov,
    }


def main():
    # Copy the staged witnesses into this worker's directory (deterministic).
    WIT.mkdir(parents=True, exist_ok=True)
    copies = {}
    for name in WITNESS_FILES:
        src = DATA / name
        dst = WIT / name
        shutil.copyfile(src, dst)
        s_src = sha256_file(src)
        s_dst = sha256_file(dst)
        if s_src != s_dst:
            raise RuntimeError(f"copy mismatch for {name}")
        copies[name] = {
            "source": str(src.relative_to(POD)),
            "witness_copy": f"witnesses/{name}",
            "sha256": s_dst,
            "bytes": dst.stat().st_size,
        }

    witnesses = {}
    for label, fname in TOP3:
        res = verify_witness(WIT / fname, D)
        res["label"] = label
        res["file"] = f"witnesses/{fname}"
        witnesses[label] = res

    order = sorted(
        (
            {"label": label, "M": witnesses[label]["unique_vertices_M"],
             "rate_M_pow_1_over_d": witnesses[label]["rate_M_pow_1_over_d"]}
            for label, _ in TOP3
        ),
        key=lambda x: -x["M"],
    )

    prov = provenance(witnesses)

    all_pass = all(w["pass_zero_conflicts_unique_in_range_arity"] for w in witnesses.values())
    ordering_ok = [x["label"] for x in order] == [
        "stage21_c1_12143",
        "venn_v2x4_12119",
        "wit_strike3_12111",
    ]
    repro_ok = (
        prov["stage21_12143_reproduction"]["bytes_identical_to_staged"]
        and prov["venn_12119_extraction"]["bytes_identical_to_staged"]
        and prov["wit_strike3_12111_decoding"]["big_endian_matches_staged_coords_file"]
        and prov["wit_strike3_12111_decoding"]["integer_file_matches_repo_source"]
    )

    result = {
        "agent": "p4-w04",
        "pod": "pod4_witness",
        "task": "exact standalone verification of the three top d=8 record candidates",
        "status": "computer-assisted (exact arithmetic)",
        "method": (
            "stdlib-only exact integer arithmetic; C7^{boxtimes 8} zero-conflict "
            "test by big-integer coordinate bitmasks; independent Trie7 parser + "
            "catalyst/baseR5 lift for reproducibility"
        ),
        "scope_note": (
            "Finite d=8 lower-bound witness verification only; no asymptotic "
            "upper bound is claimed or implied."
        ),
        "d": D,
        "copied_witnesses": copies,
        "witnesses": witnesses,
        "ordering_descending_by_M": order,
        "ordering_is_12143_gt_12119_gt_12111": ordering_ok,
        "all_three_witnesses_pass": all_pass,
        "reproducibility_all_pass": repro_ok,
        "provenance": prov,
        "conclusion": {
            "top_d8_record_M": 12143,
            "top_d8_record_rate": witnesses["stage21_c1_12143"]["rate_M_pow_1_over_d"],
            "second_M": 12119,
            "third_M": 12111,
            "all_exact_verifications_pass": all_pass,
            "materializations_reproduced_byte_for_byte": repro_ok,
            "asymptotic_upper_bound_claimed": False,
        },
    }
    print(json.dumps(result, indent=2, sort_keys=True))
    return 0 if (all_pass and ordering_ok and repro_ok) else 1


if __name__ == "__main__":
    raise SystemExit(main())
