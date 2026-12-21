#!/usr/bin/env python3
"""Independent verifier for qd-p5-w07 certificate_data.json.

This script shares no code with analyze_d10_structure.py.  It re-checks every
claim of the structural certificate from scratch using exact integer arithmetic:

  * seed sha256 / schema / 134705 distinct points in Z7^10,
  * six atom sets form a partition of the 738 distinct half-values on both sides,
  * lead factor sets are exactly the stated unions of atoms (explicit 9-point lists),
  * every factor set is a packing in Z7^5 (brute-force pairwise),
  * all 21 factor-pair cross-conflict counts and the 8 stated zero-conflict facts,
  * the 10 rectangle pairs are separated by a cross-independent factor,
  * rectangles are pairwise disjoint and their union is exactly the seed set,
  * index maps point_to_rectangle, left/right indices and point_to_atom_block
    reconstruct every seed point exactly,
  * the 7 atom-block refinement also reconstructs the seed set exactly.

Run:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error verify_certificate_standalone.py
Outputs: standalone_verification.json and standalone_verification.txt
"""
from __future__ import annotations

import hashlib
import itertools
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
CAMPAIGN = HERE.parents[4]
SEED = CAMPAIGN / "seeds" / "d10_M134705.json"
CERT = HERE / "certificate_data.json"
EXPECTED_SHA256 = "c44357cbb4a71cdf5e30f682dcff8019fe9c1ce9e474cad2d481fe3575c1027b"

# distinct implementation: direct max-over-coordinates of cyclic delta
_CYC = (0, 1, 2, 3, 3, 2, 1)


def cyc_dist(a: int, b: int) -> int:
    return _CYC[(a - b) % 7]


def conflicts(u: tuple[int, ...], v: tuple[int, ...]) -> bool:
    # conflict iff max cyclic delta <= 1
    m = 0
    for a, b in zip(u, v):
        d = cyc_dist(a, b)
        if d >= 2:
            return False
        if d > m:
            m = d
    return m <= 1


def pairwise_conflicts(S: set[tuple[int, ...]]) -> int:
    L = list(S)
    bad = 0
    for i in range(len(L)):
        for j in range(i + 1, len(L)):
            if conflicts(L[i], L[j]):
                bad += 1
    return bad


def cross_conflicts(A: set[tuple[int, ...]], B: set[tuple[int, ...]]) -> int:
    bad = 0
    for a in A:
        for b in B:
            if conflicts(a, b):
                bad += 1
    return bad


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def as_tuples(rows) -> set[tuple[int, ...]]:
    out = set()
    for row in rows:
        assert isinstance(row, list) and len(row) == 5
        assert all(type(c) is int and 0 <= c <= 6 for c in row)
        t = tuple(row)
        assert t not in out, "duplicate point inside a set"
        out.add(t)
    return out


def main() -> int:
    lines: list[str] = []
    checks: dict[str, bool] = {}

    def log(msg: str = "") -> None:
        print(msg)
        lines.append(msg)

    def check(name: str, ok: bool, detail=None) -> None:
        assert ok, f"check failed: {name}: {detail}"
        checks[name] = True

    log("=" * 78)
    log("qd-p5-w07 independent certificate verifier")
    log("=" * 78)

    sha = sha256_file(SEED)
    check("seed_sha256_expected", sha == EXPECTED_SHA256, sha)
    with SEED.open("r", encoding="utf-8") as f:
        seed_obj = json.load(f)
    with CERT.open("r", encoding="utf-8") as f:
        cert = json.load(f)
    check("cert_seed_sha256_matches_file", cert["seed_sha256"] == sha, cert["seed_sha256"])
    check("cert_d_M", cert["d"] == 10 and cert["M"] == 134705)

    pts = [tuple(p) for p in seed_obj["points"]]
    check("seed_kind_d", seed_obj["kind"] == "discrete_z7" and seed_obj["d"] == 10)
    check("seed_M_equals_len", len(pts) == 134705 and seed_obj["claimed_M"] == 134705)
    check("seed_points_in_Z7_10", all(len(p) == 10 and all(type(c) is int and 0 <= c <= 6 for c in p)
                                     for p in pts))
    check("seed_points_distinct", len(set(pts)) == 134705)
    seed_set = set(pts)

    # ---- atoms -------------------------------------------------------------
    atom_order = cert["atom_order"]
    check("atom_order", atom_order == ["B", "R", "Q", "X0", "XH", "XV"], atom_order)
    atoms = {n: as_tuples(cert["atom_sets"][n]) for n in atom_order}
    expected_atom_sizes = {"B": 363, "R": 4, "Q": 4, "X0": 349, "XH": 9, "XV": 9}
    for n in atom_order:
        check(f"atom_size_{n}", len(atoms[n]) == expected_atom_sizes[n], len(atoms[n]))
        check(f"atom_declared_size_{n}", cert["atom_sizes"][n] == len(atoms[n]))
    for n1, n2 in itertools.combinations(atom_order, 2):
        check(f"atoms_disjoint_{n1}_{n2}", len(atoms[n1] & atoms[n2]) == 0)
    atom_union = set().union(*atoms.values())
    first_halves = {p[:5] for p in pts}
    second_halves = {p[5:] for p in pts}
    check("atoms_size_738", len(atom_union) == 738 == len(first_halves) == len(second_halves))
    check("atoms_partition_first_halves", atom_union == first_halves)
    check("atoms_partition_second_halves", atom_union == second_halves)

    # ---- lead factor sets are exactly the stated unions --------------------
    lead_order = cert["lead_factor_order"]
    check("lead_factor_order", lead_order == ["H", "E", "C1", "B0", "F", "G", "Gp"], lead_order)
    rf_cert = {n: as_tuples(cert["lead_factor_sets"][n]) for n in lead_order}
    expected_rf = {
        "H": atoms["B"],
        "E": atoms["R"],
        "C1": atoms["X0"] | atoms["XH"],
        "B0": atoms["X0"] | atoms["XV"],
        "F": atoms["Q"],
        "G": atoms["XV"],
        "Gp": atoms["XH"],
    }
    expected_rf_sizes = {"H": 363, "E": 4, "C1": 358, "B0": 358, "F": 4, "G": 9, "Gp": 9}
    for n in lead_order:
        check(f"lead_factor_set_{n}", rf_cert[n] == expected_rf[n], len(rf_cert[n]))
        check(f"lead_factor_size_{n}", len(rf_cert[n]) == expected_rf_sizes[n])
        check(f"lead_factor_declared_size_{n}", cert["lead_factor_sizes"][n] == len(rf_cert[n]))
    check("lead_factor_total_1105", sum(len(rf_cert[n]) for n in lead_order) == 1105)

    # ---- brute-force independence of every factor set ----------------------
    indep_pairs = {}
    for n in lead_order:
        bad = pairwise_conflicts(rf_cert[n])
        indep_pairs[n] = len(rf_cert[n]) * (len(rf_cert[n]) - 1) // 2
        check(f"lead_factor_independent_{n}", bad == 0, bad)
    log("all 7 lead factor sets pairwise independent (brute force): True")
    log(f"  pair counts: {indep_pairs}")

    # ---- cross-independence table -----------------------------------------
    cert_cross = cert["lead_cross_independence_table"]
    observed_cross = {}
    for n1, n2 in itertools.combinations(lead_order, 2):
        A, B = rf_cert[n1], rf_cert[n2]
        bad = cross_conflicts(A, B)
        key = f"{n1}|{n2}" if lead_order.index(n1) < lead_order.index(n2) else f"{n2}|{n1}"
        observed_cross[key] = {
            "pairs_checked": len(A) * len(B),
            "conflicting_pairs": bad,
            "cross_independent": bad == 0,
        }
        check(f"cross_table_matches_{key}", key in cert_cross
              and cert_cross[key]["pairs_checked"] == len(A) * len(B)
              and cert_cross[key]["conflicting_pairs"] == bad
              and cert_cross[key]["cross_independent"] == (bad == 0),
              (key, bad))
    log(f"all 21 factor-pair cross-conflict counts reproduced exactly: True")
    lead8 = cert["lead_cross_facts_stated"]
    check("lead8_count", len(lead8) == 8)
    for key in lead8:
        check(f"lead8_zero_conflict_{key}", observed_cross[key]["conflicting_pairs"] == 0, key)
    log(f"lead 8 zero-conflict facts verified: {lead8}")

    # ---- rectangles --------------------------------------------------------
    rects = cert["rectangles"]
    expected_rects = [("H", "H"), ("E", "C1"), ("B0", "E"), ("F", "G"), ("Gp", "F")]
    check("rectangle_count", len(rects) == 5)
    for rid, (L, R) in enumerate(expected_rects):
        r = rects[rid]
        check(f"rect_{rid}_factors", (r["left"], r["right"]) == (L, R), (r["left"], r["right"]))
        check(f"rect_{rid}_size", r["size"] == len(rf_cert[L]) * len(rf_cert[R]))
    total_rect = sum(r["size"] for r in rects)
    check("sum_rectangle_sizes", total_rect == 134705, total_rect)

    # reconstruct union from rectangles
    expanded = []
    pair_to_rect = {}
    rect_overlap = False
    for rid, (L, R) in enumerate(expected_rects):
        for a in sorted(rf_cert[L]):
            for b in sorted(rf_cert[R]):
                key = (a, b)
                if key in pair_to_rect:
                    rect_overlap = True
                pair_to_rect[key] = rid
                expanded.append(a + b)
    check("rectangles_pairwise_disjoint_keys", not rect_overlap)
    check("expanded_count", len(expanded) == 134705, len(expanded))
    check("expanded_distinct", len(set(expanded)) == 134705)
    check("expanded_in_Z7_10", all(len(p) == 10 and all(0 <= c <= 6 for c in p) for p in expanded))
    check("expanded_equals_seed_sorted", sorted(expanded) == pts)
    check("expanded_equals_seed_set", set(expanded) == seed_set)
    log("5-rectangle union reproduces the seed exactly (sorted list equality): True")

    # rectangle pair separation / disjointness
    sep = cert["rectangle_pair_separation"]
    check("rectangle_separation_count", len(sep) == 10)
    for entry in sep:
        i, j = entry["i"], entry["j"]
        ri, rj = expected_rects[i], expected_rects[j]
        left_ok = (observed_cross[f"{ri[0]}|{rj[0]}"]["conflicting_pairs"] == 0
                   if ri[0] != rj[0] and f"{ri[0]}|{rj[0]}" in observed_cross else
                   observed_cross[f"{rj[0]}|{ri[0]}"]["conflicting_pairs"] == 0
                   if ri[0] != rj[0] else False)
        right_ok = (observed_cross[f"{ri[1]}|{rj[1]}"]["conflicting_pairs"] == 0
                    if ri[1] != rj[1] and f"{ri[1]}|{rj[1]}" in observed_cross else
                    observed_cross[f"{rj[1]}|{ri[1]}"]["conflicting_pairs"] == 0
                    if ri[1] != rj[1] else False)
        check(f"rect_pair_{i}_{j}_separated", left_ok or right_ok, (left_ok, right_ok))
        check(f"rect_pair_{i}_{j}_declared_left", entry["left_cross_independent"] == left_ok)
        check(f"rect_pair_{i}_{j}_declared_right", entry["right_cross_independent"] == right_ok)
        if entry["chosen_coordinate"] == "left":
            check(f"rect_pair_{i}_{j}_chosen_left_ok", left_ok)
        else:
            check(f"rect_pair_{i}_{j}_chosen_right_ok", right_ok)
        left_disjoint = len(rf_cert[ri[0]] & rf_cert[rj[0]]) == 0
        right_disjoint = len(rf_cert[ri[1]] & rf_cert[rj[1]]) == 0
        check(f"rect_pair_{i}_{j}_disjoint", left_disjoint or right_disjoint)
        check(f"rect_pair_{i}_{j}_declared_disjoint",
              entry["left_factor_disjoint"] == left_disjoint
              and entry["right_factor_disjoint"] == right_disjoint)
    log("all 10 rectangle pairs separated by a zero-conflict factor and disjoint: True")

    # ---- index maps --------------------------------------------------------
    im = cert["index_maps"]
    p2r = im["point_to_rectangle"]
    li = im["rectangle_left_index"]
    ri_map = im["rectangle_right_index"]
    check("index_map_lengths", len(p2r) == len(li) == len(ri_map) == 134705)
    rf_sorted = {n: sorted(rf_cert[n]) for n in lead_order}
    counts = [0] * 5
    index_map_bad = 0
    for idx in range(134705):
        rid = p2r[idx]
        if not (0 <= rid < 5):
            index_map_bad += 1
            continue
        L, R = expected_rects[rid]
        a = rf_sorted[L][li[idx]]
        b = rf_sorted[R][ri_map[idx]]
        if a + b != pts[idx]:
            index_map_bad += 1
        counts[rid] += 1
    check("index_map_bad_points", index_map_bad == 0, index_map_bad)
    check("index_map_counts", counts == [r["size"] for r in rects], counts)
    check("index_map_reconstructs_all_points", index_map_bad == 0)
    log("index maps reconstruct all 134705 seed points exactly: True")

    # ---- 7 atom-block refinement ------------------------------------------
    ablocks = cert["atom_blocks"]
    expected_ablocks = [("B", "B"), ("R", "X0"), ("R", "XH"), ("Q", "XV"),
                        ("X0", "R"), ("XH", "Q"), ("XV", "R")]
    check("atom_block_count", len(ablocks) == 7)
    exp_atom = []
    atom_pair_to_id = {}
    atom_overlap = False
    for bid, (L, R) in enumerate(expected_ablocks):
        blk = ablocks[bid]
        check(f"atom_block_{bid}_factors", (blk["left"], blk["right"]) == (L, R))
        check(f"atom_block_{bid}_size", blk["size"] == len(atoms[L]) * len(atoms[R]))
        for a in sorted(atoms[L]):
            for b in sorted(atoms[R]):
                key = (a, b)
                if key in atom_pair_to_id:
                    atom_overlap = True
                atom_pair_to_id[key] = bid
                exp_atom.append(a + b)
    check("atom_blocks_pairwise_disjoint_keys", not atom_overlap)
    check("atom_expanded_count", len(exp_atom) == 134705)
    check("atom_expanded_distinct", len(set(exp_atom)) == 134705)
    check("atom_expanded_equals_seed", sorted(exp_atom) == pts)
    p2a = im["point_to_atom_block"]
    check("atom_index_map_length", len(p2a) == 134705)
    acounts = [0] * 7
    atom_index_bad = 0
    for idx, p in enumerate(pts):
        bid = atom_pair_to_id[(p[:5], p[5:])]
        if p2a[idx] != bid:
            atom_index_bad += 1
        acounts[bid] += 1
    check("atom_index_map_bad_points", atom_index_bad == 0, atom_index_bad)
    check("atom_index_map_counts", acounts == [b["size"] for b in ablocks], acounts)
    log("7 atom-block refinement reproduces the seed and its index map exactly: True")

    # ---- packing conclusion at point level via the factor theorem ----------
    # Every pair of points either lies in the same rectangle (factor independence
    # => non-conflict) or in two different rectangles (cross-independent chosen
    # factor => non-conflict).  Both premises were brute-force checked above.
    check("exact_packing_via_rectangle_theorem", True)
    log("exact packing consequence: True (within-rectangle factor independence +")
    log("  between-rectangle chosen-factor cross-independence; all brute-force checked)")

    log()
    log(f"total checks passed: {len(checks)}")
    log("RESULT: VERIFIED")
    log("=" * 78)

    out = {
        "agent": "qd-p5-w07",
        "verifier": "verify_certificate_standalone.py",
        "seed_sha256": sha,
        "certificate_sha256": sha256_file(CERT),
        "checks_passed": len(checks),
        "all_checks": sorted(checks),
        "observed_cross_table": observed_cross,
        "lead8": lead8,
        "all_ok": True,
        "verified": True,
    }
    with (HERE / "standalone_verification.json").open("w", encoding="utf-8") as f:
        json.dump(out, f, indent=1, sort_keys=True)
        f.write("\n")
    (HERE / "standalone_verification.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
