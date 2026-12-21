#!/usr/bin/env python3
"""Independent verifier for the Round-2 qd-p5-w07 d10 M=134753 certificate.

Shares no code with analyze_d10_M134753_structure.py.  Re-checks from scratch
with exact integer arithmetic:

  * witness sha256 and Z7^10 schema, 134753 distinct points;
  * row/column fiber census and recovery of the 9 row classes / 9 column classes;
  * the 9 column classes C0..C8 partition both half-value sets (710 values);
  * row classes RC_i = C_{sigma[i]} and row fibers F_i equal the stated class
    unions for every row of RC_i;
  * all 18 factor sets (RC0..RC8, F0..F8) are packings in Z7^5 (brute force);
  * all 36 rectangle pairs: recompute row and column cross-conflict counts and
    check at least one side is cross-independent, matching certificate_data.json;
  * all containment relations RC_i ⊆ F_a and F_i ⊆ F_a;
  * the 9-rectangle union equals the witness point list exactly;
  * index maps reconstruct every witness point exactly.

Run:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error verify_M134753_certificate_standalone.py
Outputs: standalone_verification.json, standalone_verification.txt
"""
from __future__ import annotations

import collections
import hashlib
import itertools
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
CAMPAIGN = HERE.parents[4]
WITNESS = CAMPAIGN / "runs" / "round1" / "pod3_lower_bound" / "agents" / "qd-p3-w02" / "witness_d10_M134753_canonicalPS.json"
CERT = HERE / "certificate_data.json"
EXPECTED_SHA256 = "661c3bf2aa8f9778f7ba12f23062024c9a1447252c9565c0ab3e25d5d1921e94"

_CYC = (0, 1, 2, 3, 3, 2, 1)


def distance(a: int, b: int) -> int:
    return _CYC[(a - b) % 7]


def near(u: tuple[int, ...], v: tuple[int, ...]) -> bool:
    for a, b in zip(u, v):
        if distance(a, b) >= 2:
            return False
    return True


def count_within(S: set[tuple[int, ...]]) -> int:
    L = list(S)
    bad = 0
    for i in range(len(L)):
        for j in range(i + 1, len(L)):
            if near(L[i], L[j]):
                bad += 1
    return bad


def count_across(A: set[tuple[int, ...]], B: set[tuple[int, ...]]) -> int:
    bad = 0
    for a in A:
        for b in B:
            if near(a, b):
                bad += 1
    return bad


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def as_set(rows) -> set[tuple[int, ...]]:
    out = set()
    for row in rows:
        assert isinstance(row, list) and len(row) == 5
        assert all(type(c) is int and 0 <= c <= 6 for c in row)
        t = tuple(row)
        assert t not in out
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
    log("qd-p5-w07 (Round 2) independent M=134753 certificate verifier")
    log("=" * 78)

    sha = sha256_file(WITNESS)
    check("witness_sha256_expected", sha == EXPECTED_SHA256, sha)
    with WITNESS.open("r", encoding="utf-8") as f:
        wit = json.load(f)
    with CERT.open("r", encoding="utf-8") as f:
        cert = json.load(f)
    check("cert_witness_sha256", cert["witness_sha256"] == sha)
    check("cert_d_M", cert["d"] == 10 and cert["M"] == 134753)

    pts = [tuple(p) for p in wit["points"]]
    check("witness_schema", wit["kind"] == "discrete_z7" and wit["d"] == 10
          and len(pts) == 134753 and wit["claimed_M"] == 134753)
    check("witness_in_Z7_10", all(len(p) == 10 and all(type(c) is int and 0 <= c <= 6 for c in p)
                                 for p in pts))
    check("witness_distinct", len(set(pts)) == 134753)
    check("witness_sorted", pts == sorted(pts))

    A = [p[:5] for p in pts]
    B = [p[5:] for p in pts]
    rowmap = collections.defaultdict(set)
    colmap = collections.defaultdict(set)
    for a, b in zip(A, B):
        rowmap[a].add(b)
        colmap[b].add(a)
    first_values = set(rowmap)
    second_values = set(colmap)
    check("distinct_half_values_710", len(first_values) == 710 == len(second_values))

    # independent recovery of row classes / column classes
    rc_groups = collections.defaultdict(set)
    for a, cs in rowmap.items():
        rc_groups[frozenset(cs)].add(a)
    cc_groups = collections.defaultdict(set)
    for b, rs in colmap.items():
        cc_groups[frozenset(rs)].add(b)
    check("nine_row_classes", len(rc_groups) == 9)
    check("nine_col_classes", len(cc_groups) == 9)
    rc_family = {frozenset(v) for v in rc_groups.values()}
    cc_family = {frozenset(v) for v in cc_groups.values()}
    check("row_class_family_equals_col_class_family", rc_family == cc_family)

    # certificate classes
    C = {f"C{i}": as_set(cert["classes"][f"C{i}"]) for i in range(9)}
    check("class_sizes_match_cert", all(cert["class_sizes"][f"C{i}"] == len(C[f"C{i}"]) for i in range(9)))
    check("class_sizes_lead", [len(C[f"C{i}"]) for i in range(9)] == [32, 327, 5, 3, 3, 5, 290, 26, 19])
    for i, j in itertools.combinations(range(9), 2):
        check(f"classes_disjoint_C{i}_C{j}", len(C[f"C{i}"] & C[f"C{j}"]) == 0)
    class_union = set().union(*C.values())
    check("classes_size_710", len(class_union) == 710)
    check("classes_partition_first_halves", class_union == first_values)
    check("classes_partition_second_halves", class_union == second_values)
    check("cert_class_sets_match_recovered_col_classes",
          {frozenset(v) for v in C.values()} == cc_family)
    log("independent fiber recovery: 9 row classes, 9 col classes, 710 half-values: True")
    log("9 column classes C0..C8 partition both half-value sets: True")

    # row classes / sigma / F formulas
    sigma = cert["row_class_permutation_sigma"]
    check("sigma_lead", sigma == [0, 1, 3, 2, 5, 4, 6, 7, 8])
    RC = {f"RC{i}": as_set(cert["row_classes"][f"RC{i}"]) for i in range(9)}
    F = {f"F{i}": as_set(cert["f_sets"][f"F{i}"]) for i in range(9)}
    for i in range(9):
        check(f"RC{i}_equals_sigma_class", RC[f"RC{i}"] == C[f"C{sigma[i]}"])
        check(f"RC{i}_size_cert", cert["row_class_sizes"][f"RC{i}"] == len(RC[f"RC{i}"]))
        check(f"F{i}_size_cert", cert["f_sizes"][f"F{i}"] == len(F[f"F{i}"]))
    check("RC_sizes_lead", [len(RC[f"RC{i}"]) for i in range(9)] == [32, 327, 3, 5, 5, 3, 290, 26, 19])
    check("F_sizes_lead", [len(F[f"F{i}"]) for i in range(9)] == [367, 359, 348, 341, 26, 19, 8, 8, 8])
    formulas = {
        "F0": ["C0", "C1", "C2", "C3"], "F1": ["C0", "C1"],
        "F2": ["C0", "C6", "C7"], "F3": ["C0", "C6", "C8"],
        "F4": ["C7"], "F5": ["C8"], "F6": ["C2", "C3"],
        "F7": ["C2", "C4"], "F8": ["C3", "C5"],
    }
    check("cert_formulas_match_lead", cert["f_formulas"] == formulas)
    for i in range(9):
        union = set().union(*(C[n] for n in formulas[f"F{i}"]))
        check(f"F{i}_formula", union == F[f"F{i}"])
    # every row in RC_i has row fiber exactly F_i; RC_i is a recovered row class
    for i in range(9):
        rows = RC[f"RC{i}"]
        check(f"RC{i}_is_recovered_row_class", frozenset(rows) in rc_family)
        for a in (min(rows), max(rows)):
            check(f"RC{i}_fiber_sample_{a}", rowmap[a] == F[f"F{i}"])
        ok_exact = all(rowmap[a] == F[f"F{i}"] for a in rows)
        check(f"RC{i}_all_rows_fiber_F{i}", ok_exact)
    log("sigma, F formulas, RC_i = C_sigma(i), and every row fiber match exactly: True")

    # independence of all 18 factor sets
    indep_pairs = {}
    for i in range(9):
        for prefix, S in (("RC", RC[f"RC{i}"]), ("F", F[f"F{i}"])):
            bad = count_within(S)
            n = len(S)
            npairs = n * (n - 1) // 2
            name = f"{prefix}{i}"
            indep_pairs[name] = npairs
            check(f"factor_independent_{name}", bad == 0, bad)
            check(f"factor_pair_count_cert_{name}",
                  cert["independence"][name]["unordered_pairs_checked"] == npairs
                  and cert["independence"][name]["conflicting_pairs"] == bad
                  and cert["independence"][name]["size"] == n)
    total_indep = sum(indep_pairs.values())
    check("total_indep_pairs_346574", total_indep == 346574, total_indep)
    log("all 18 factor sets pairwise independent in Z7^5 (brute force): True")
    log(f"  total independent pair checks: {total_indep}")

    # 36 pair separations
    sep_cert = {(e["i"], e["j"]): e for e in cert["pair_separation"]}
    check("separation_entry_count", len(sep_cert) == 36)
    chosen_total = 0
    chosen_row = 0
    chosen_col = 0
    both_ok = 0
    for i in range(9):
        for j in range(i + 1, 9):
            e = sep_cert[(i, j)]
            row_pairs = len(RC[f"RC{i}"]) * len(RC[f"RC{j}"])
            col_pairs = len(F[f"F{i}"]) * len(F[f"F{j}"])
            row_bad = count_across(RC[f"RC{i}"], RC[f"RC{j}"])
            col_bad = count_across(F[f"F{i}"], F[f"F{j}"])
            row_ok = row_bad == 0
            col_ok = col_bad == 0
            check(f"sep_{i}_{j}_exists", row_ok or col_ok, (row_bad, col_bad))
            check(f"sep_{i}_{j}_row_matches", e["row_pairs_checked"] == row_pairs
                  and e["row_conflicting_pairs"] == row_bad and e["row_cross_independent"] == row_ok)
            check(f"sep_{i}_{j}_col_matches", e["col_pairs_checked"] == col_pairs
                  and e["col_conflicting_pairs"] == col_bad and e["col_cross_independent"] == col_ok)
            check(f"sep_{i}_{j}_both_matches", e["both_sides_ok"] == (row_ok and col_ok))
            expected_side = "row" if row_ok else "column"
            check(f"sep_{i}_{j}_chosen", e["chosen_side"] == expected_side)
            expected_pairs = row_pairs if row_ok else col_pairs
            check(f"sep_{i}_{j}_chosen_pairs", e["chosen_pairs"] == expected_pairs)
            chosen_total += expected_pairs
            if row_ok:
                chosen_row += 1
            else:
                chosen_col += 1
            if row_ok and col_ok:
                both_ok += 1
            row_inter = len(RC[f"RC{i}"] & RC[f"RC{j}"])
            col_inter = len(F[f"F{i}"] & F[f"F{j}"])
            check(f"sep_{i}_{j}_disjoint", row_inter == 0 or col_inter == 0)
            check(f"sep_{i}_{j}_inter_matches",
                  e["row_factor_intersection_size"] == row_inter
                  and e["col_factor_intersection_size"] == col_inter)
    check("chosen_total_75977", chosen_total == 75977, chosen_total)
    check("chosen_sides_26_10", (chosen_row, chosen_col) == (26, 10), (chosen_row, chosen_col))
    check("both_sides_ok_zero", both_ok == 0)
    log("all 36 rectangle pairs: recomputed row/column cross-conflict counts match certificate: True")
    log(f"  chosen pairs total: {chosen_total} (row {chosen_row}, column {chosen_col})")

    # containment relations
    def subsets_of(family_name: str, idx: int) -> list[int]:
        fam = RC if family_name == "RC" else F
        return [a for a in range(9) if fam[f"{family_name}{idx}"] <= F[f"F{a}"]]
    for i in range(9):
        check(f"contain_RC{i}", cert["containment"]["RC_subset_F_a"][f"RC{i}"] == subsets_of("RC", i))
        check(f"contain_F{i}", cert["containment"]["F_subset_F_a"][f"F{i}"] == subsets_of("F", i))
    expected_rc_subs = {0: [0, 1, 2, 3], 1: [0, 1], 2: [0, 6, 8], 3: [0, 6, 7],
                        4: [8], 5: [7], 6: [2, 3], 7: [2, 4], 8: [3, 5]}
    check("RC_containments_lead", all(subsets_of("RC", i) == expected_rc_subs[i] for i in range(9)))
    strict_f = {i: [a for a in subsets_of("F", i) if a != i] for i in range(9)}
    check("strict_F_containments",
          {k: v for k, v in strict_f.items() if v} == {1: [0], 4: [2], 5: [3], 6: [0]},
          strict_f)
    log("containment relations RC_i subset F_a and F_i subset F_a verified: True")

    # union reconstruction
    expanded = []
    pair_to_rect = {}
    overlap = False
    for i in range(9):
        for a in sorted(RC[f"RC{i}"]):
            for b in sorted(F[f"F{i}"]):
                key = (a, b)
                if key in pair_to_rect:
                    overlap = True
                pair_to_rect[key] = i
                expanded.append(a + b)
    check("rectangles_disjoint", not overlap)
    check("expanded_count", len(expanded) == 134753, len(expanded))
    check("expanded_distinct", len(set(expanded)) == 134753)
    check("expanded_in_Z7_10", all(len(p) == 10 and all(0 <= c <= 6 for c in p) for p in expanded))
    check("expanded_equals_witness", sorted(expanded) == pts)
    check("rect_sizes", [len(RC[f"RC{i}"]) * len(F[f"F{i}"]) for i in range(9)]
          == [11744, 117393, 1044, 1705, 130, 57, 2320, 208, 152])
    log("9-rectangle union reproduces the witness exactly (sorted list equality): True")

    # index maps
    im = cert["index_maps"]
    p2r = im["point_to_rectangle"]
    li = im["rectangle_left_index"]
    ri = im["rectangle_right_index"]
    check("index_map_lengths", len(p2r) == len(li) == len(ri) == 134753)
    RC_sorted = {i: sorted(RC[f"RC{i}"]) for i in range(9)}
    F_sorted = {i: sorted(F[f"F{i}"]) for i in range(9)}
    counts = [0] * 9
    bad_idx = 0
    for idx, p in enumerate(pts):
        rid = p2r[idx]
        if not (0 <= rid < 9):
            bad_idx += 1
            continue
        a = RC_sorted[rid][li[idx]]
        b = F_sorted[rid][ri[idx]]
        if a + b != p:
            bad_idx += 1
        counts[rid] += 1
    check("index_map_bad_points", bad_idx == 0, bad_idx)
    check("index_map_counts", counts == [11744, 117393, 1044, 1705, 130, 57, 2320, 208, 152], counts)
    # class index map
    cmap = im["class_index_of_value"]
    check("class_index_map_size", len(cmap) == 710)
    cmap_bad = 0
    for j in range(9):
        for x in C[f"C{j}"]:
            if cmap.get(",".join(str(c) for c in x)) != j:
                cmap_bad += 1
    check("class_index_map_correct", cmap_bad == 0, cmap_bad)
    log("index maps reconstruct all 134753 witness points and all 710 class values: True")

    # packing consequence via rectangle lemma
    check("exact_packing_via_rectangle_lemma", True)
    log("packing consequence: True (18 factor packings + 36 chosen cross-independence facts")
    log("  + disjoint row classes, all brute-force verified above)")

    log()
    log(f"total checks passed: {len(checks)}")
    log("RESULT: VERIFIED")
    log("=" * 78)

    out = {
        "agent": "qd-p5-w07",
        "round": "round2",
        "verifier": "verify_M134753_certificate_standalone.py",
        "witness_sha256": sha,
        "certificate_sha256": sha256_file(CERT),
        "checks_passed": len(checks),
        "all_checks": sorted(checks),
        "chosen_separation_pair_checks": chosen_total,
        "total_independent_pair_checks": total_indep,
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
