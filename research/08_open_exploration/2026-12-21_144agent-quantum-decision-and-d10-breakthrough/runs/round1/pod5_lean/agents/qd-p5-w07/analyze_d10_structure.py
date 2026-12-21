#!/usr/bin/env python3
"""Exact structural analysis of the d=10 M=134705 seed.

Inputs (campaign, read-only):
  seeds/d10_M134705.json   sha256 c44357cbb4a71cdf5e30f682dcff8019fe9c1ce9e474cad2d481fe3575c1027b
  seeds/d5_M367.txt        (cross-check of the d=5 Gao gadget sets)

Outputs (written next to this script):
  certificate_data.json    factor sets, 5-rectangle decomposition (primary),
                           6-atom / 7-block refinement, index maps
  structure_report.json    exact counts, fiber census, verification booleans
  analysis_output.txt      human-readable captured output

Everything is exact integer arithmetic.  Run with:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error analyze_d10_structure.py
"""
from __future__ import annotations

import collections
import hashlib
import itertools
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
CAMPAIGN = HERE.parents[4]
SEED_D10 = CAMPAIGN / "seeds" / "d10_M134705.json"
SEED_D5 = CAMPAIGN / "seeds" / "d5_M367.txt"

EXPECTED_SHA256 = "c44357cbb4a71cdf5e30f682dcff8019fe9c1ce9e474cad2d481fe3575c1027b"
D = 10
D1 = D2 = 5
M_EXPECTED = 134705

# Lead's factor names (message of 2026-12-21) for the 5-rectangle decomposition.
LEAD_E = ((6, 6, 1, 2, 0), (5, 6, 3, 6, 3), (4, 3, 3, 4, 4), (5, 4, 2, 2, 6))
LEAD_F = ((4, 3, 2, 5, 4), (5, 4, 2, 3, 0), (5, 6, 2, 0, 3), (6, 6, 1, 3, 0))
LEAD_G = ((3, 2, 3, 6, 4), (3, 4, 2, 6, 5), (4, 4, 2, 6, 3), (5, 3, 1, 6, 5),
          (5, 3, 3, 4, 0), (5, 5, 2, 4, 1), (5, 6, 2, 1, 2), (5, 6, 2, 1, 4),
          (6, 0, 1, 4, 1))
LEAD_GP = ((4, 3, 3, 3, 4), (4, 4, 4, 5, 5), (4, 5, 3, 3, 5), (5, 0, 4, 0, 4),
           (5, 4, 2, 1, 6), (5, 4, 4, 5, 3), (5, 6, 3, 5, 3), (6, 4, 3, 3, 5),
           (6, 6, 1, 1, 0))
LEAD_CROSS_FACTS = ["H|E", "H|F", "E|B0", "C1|G", "C1|F", "E|G", "B0|Gp", "F|Gp"]

_lines: list[str] = []


def log(msg: str = "") -> None:
    print(msg)
    _lines.append(msg)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def cyc7(a: int, b: int) -> int:
    """Exact cyclic distance on Z/7Z (0,1,2,3,3,2,1 for deltas 0..6)."""
    d = (a - b) % 7
    return d if d <= 3 else 7 - d


def conflict(a: tuple[int, ...], b: tuple[int, ...]) -> bool:
    """Chebyshev-cyclic conflict: every coordinate cyclic distance <= 1."""
    return all(cyc7(a[i], b[i]) <= 1 for i in range(len(a)))


def independent(S) -> tuple[bool, int, int]:
    """Return (is_independent, n_points, n_conflicting_unordered_pairs)."""
    L = sorted(S)
    bad = 0
    for i in range(len(L)):
        ai = L[i]
        for j in range(i + 1, len(L)):
            if conflict(ai, L[j]):
                bad += 1
    return bad == 0, len(L), bad


def unordered_key(n1: str, n2: str, order: list[str]) -> str:
    a, b = sorted((n1, n2), key=order.index)
    return f"{a}|{b}"


def main() -> None:
    log("=" * 78)
    log("qd-p5-w07 exact structural analysis of d=10 M=134705 seed")
    log("=" * 78)

    seed_sha = sha256_file(SEED_D10)
    log("seed path relative : seeds/d10_M134705.json")
    log(f"seed sha256        : {seed_sha}")
    assert seed_sha == EXPECTED_SHA256, "seed sha256 mismatch"
    log("seed sha256 matches EXPECTED_SHA256: True")

    with SEED_D10.open("r", encoding="utf-8") as f:
        obj = json.load(f)
    assert obj["kind"] == "discrete_z7"
    assert obj["d"] == D
    pts = [tuple(int(c) for c in p) for p in obj["points"]]
    M = len(pts)
    assert M == M_EXPECTED == obj["claimed_M"]
    assert len(set(pts)) == M
    assert all(len(p) == D and all(0 <= c <= 6 for c in p) for p in pts)
    assert pts == sorted(pts), "seed points are expected to be lexicographically sorted"
    log(f"kind               : {obj['kind']}")
    log(f"d, M, claimed_M    : {obj['d']}, {M}, {obj['claimed_M']}")
    log(f"distinct points    : {len(set(pts))}")
    log("all coords in 0..6 : True")
    log("lexicographically sorted: True")
    log(f"witness_id         : {obj.get('witness_id')}")
    log(f"seed source        : {json.dumps(obj.get('source'), sort_keys=True)}")
    log()

    halves_a = [p[:D1] for p in pts]
    halves_b = [p[D1:] for p in pts]

    rowmap: dict[tuple[int, ...], set[tuple[int, ...]]] = collections.defaultdict(set)
    for a, b in zip(halves_a, halves_b):
        rowmap[a].add(b)
    colmap: dict[tuple[int, ...], set[tuple[int, ...]]] = collections.defaultdict(set)
    for a, b in zip(halves_a, halves_b):
        colmap[b].add(a)

    assert sum(len(v) for v in rowmap.values()) == M
    assert sum(len(v) for v in colmap.values()) == M

    row_fiber_hist = dict(sorted(collections.Counter(len(v) for v in rowmap.values()).items()))
    col_fiber_hist = dict(sorted(collections.Counter(len(v) for v in colmap.values()).items()))
    log("first-half / second-half fiber census")
    log(f"  distinct first-half values  : {len(rowmap)}")
    log(f"  distinct second-half values : {len(colmap)}")
    log(f"  distinct full pairs         : {len(set(zip(halves_a, halves_b)))}")
    log(f"  row fiber-size histogram    : {row_fiber_hist}")
    log(f"  col fiber-size histogram    : {col_fiber_hist}")

    runs: list[list] = []
    for a in halves_a:
        if runs and runs[-1][0] == a:
            runs[-1][1] += 1
        else:
            runs.append([a, 1])
    run_hist = dict(sorted(collections.Counter(r[1] for r in runs).items()))
    log(f"  file-order first-run count  : {len(runs)}")
    log(f"  file-order run-size hist    : {run_hist}")

    # ---- recover the six atom sets from row fibers alone ------------------
    all_rows = set(rowmap)
    Bset = {a for a in all_rows if len(rowmap[a]) == 363}
    Rset = {a for a in all_rows if len(rowmap[a]) == 358}
    Qset = {a for a in all_rows if len(rowmap[a]) == 9}
    f4_rows = {a for a in all_rows if len(rowmap[a]) == 4}
    assert len(Bset) == 363 and len(Rset) == 4 and len(Qset) == 4 and len(f4_rows) == 367
    f4_colsets = collections.Counter(frozenset(rowmap[a]) for a in f4_rows)
    assert len(f4_colsets) == 2
    big_colset = [c for c in f4_colsets if f4_colsets[c] == 358]
    small_colset = [c for c in f4_colsets if f4_colsets[c] == 9]
    assert len(big_colset) == 1 and len(small_colset) == 1
    big_colset = big_colset[0]
    small_colset = small_colset[0]
    assert big_colset == Rset, "358-row colset must equal the 4-row fiber R"
    assert small_colset == Qset, "9-row colset must equal the 4-row fiber Q"
    XH = {a for a in f4_rows if frozenset(rowmap[a]) == Qset}
    assert len(XH) == 9
    XV = set().union(*(rowmap[a] for a in Qset))
    assert len(XV) == 9
    X0 = f4_rows - XH - XV
    assert len(X0) == 349
    R_colset = set().union(*(rowmap[a] for a in Rset))
    assert R_colset == X0 | XH

    atom_order = ["B", "R", "Q", "X0", "XH", "XV"]
    atom = {"B": Bset, "R": Rset, "Q": Qset, "X0": X0, "XH": XH, "XV": XV}
    expected_atom_sizes = {"B": 363, "R": 4, "Q": 4, "X0": 349, "XH": 9, "XV": 9}
    for name in atom_order:
        assert len(atom[name]) == expected_atom_sizes[name], (name, len(atom[name]))
        assert all(isinstance(x, tuple) and len(x) == 5 and all(0 <= c <= 6 for c in x)
                   for x in atom[name])
    for i, n1 in enumerate(atom_order):
        for n2 in atom_order[i + 1:]:
            assert not (atom[n1] & atom[n2]), (n1, n2)
    all_base = set().union(*(atom[n] for n in atom_order))
    assert len(all_base) == 738 and all_base == all_rows

    log()
    log("six atom sets recovered from row fibers (all in Z7^5, pairwise disjoint)")
    for name in atom_order:
        log(f"  {name:>2} : size {len(atom[name]):>3}")
    log("  partition of distinct half-values: 363+4+4+349+9+9 = 738; equals row halves: True")

    # ---- column-side consistency of the same six atoms --------------------
    col_rowsets = collections.Counter(frozenset(colmap[b]) for b in colmap)
    col_B = {b for b in colmap if len(colmap[b]) == 363}
    col_R = {b for b in colmap if len(colmap[b]) == 358}
    col_Q = {b for b in colmap if len(colmap[b]) == 9}
    col_f4 = {b for b in colmap if len(colmap[b]) == 4}
    assert col_B == Bset and col_R == Rset and col_Q == Qset
    cf4 = collections.Counter(frozenset(colmap[b]) for b in col_f4)
    assert len(cf4) == 2
    c_big = [c for c in cf4 if cf4[c] == 358][0]
    c_small = [c for c in cf4 if cf4[c] == 9][0]
    assert c_big == Rset and c_small == Qset
    assert {b for b in col_f4 if frozenset(colmap[b]) == Rset} == X0 | XH
    assert {b for b in col_f4 if frozenset(colmap[b]) == Qset} == XV
    assert set().union(*(colmap[b] for b in Rset)) == X0 | XV
    assert set().union(*(colmap[b] for b in Qset)) == XH
    assert set().union(*(colmap[b] for b in colmap)) == all_base
    log("  the same six atom sets partition the column halves: True")
    log("  column groups -> row sets: B->B, X0|XH->R, R->X0|XV, Q->XH, XV->Q: True")
    log(f"  column rowset census: {len(col_rowsets)} distinct rowsets")
    log()

    # ---- lead's 5-rectangle factor sets -----------------------------------
    H = Bset
    E = Rset
    C1 = X0 | XH
    B0 = X0 | XV
    F = Qset
    G = XV
    Gp = XH
    rect_factor_order = ["H", "E", "C1", "B0", "F", "G", "Gp"]
    rf = {"H": H, "E": E, "C1": C1, "B0": B0, "F": F, "G": G, "Gp": Gp}
    expected_rf_sizes = {"H": 363, "E": 4, "C1": 358, "B0": 358, "F": 4, "G": 9, "Gp": 9}
    for name in rect_factor_order:
        assert len(rf[name]) == expected_rf_sizes[name], (name, len(rf[name]))
    assert E == set(LEAD_E)
    assert F == set(LEAD_F)
    assert G == set(LEAD_G)
    assert Gp == set(LEAD_GP)
    assert C1 == X0 | Gp and B0 == X0 | G
    assert H == Bset and E == Rset and F == Qset
    assert sum(len(rf[n]) for n in rect_factor_order) == 1105
    log("lead's 5-rectangle factor sets (derived from the 6 atoms; explicit lead lists match)")
    for name in rect_factor_order:
        log(f"  {name:>2} : size {len(rf[name]):>3}")
    log("  H,B,R/X0 relation: H=B, E=R, C1=X0|XH, B0=X0|XV, F=Q, G=XV, Gp=XH: True")
    log("  sum of factor-set sizes = 1105")

    rectangles = [
        {"id": 0, "name": "HxH", "left": "H", "right": "H"},
        {"id": 1, "name": "ExC1", "left": "E", "right": "C1"},
        {"id": 2, "name": "B0xE", "left": "B0", "right": "E"},
        {"id": 3, "name": "FxG", "left": "F", "right": "G"},
        {"id": 4, "name": "GpxF", "left": "Gp", "right": "F"},
    ]
    for r in rectangles:
        r["left_size"] = len(rf[r["left"]])
        r["right_size"] = len(rf[r["right"]])
        r["size"] = r["left_size"] * r["right_size"]
    total_rect_size = sum(r["size"] for r in rectangles)
    assert total_rect_size == M
    log()
    log("5-rectangle decomposition (lead naming)")
    for r in rectangles:
        log(f"  rect {r['id']} {r['name']:>5} : {r['left']}({r['left_size']}) x "
            f"{r['right']}({r['right_size']}) = {r['size']}")
    log(f"  sum of rectangle sizes = {total_rect_size} = M: {total_rect_size == M}")
    log()

    # ---- exact independence of each factor set in Z7^5 --------------------
    indep_atoms = {}
    total_atom_indep_pairs = 0
    log("atom-set independence (exact cyclic-Chebyshev pair checks, Z7^5)")
    for name in atom_order:
        ok, n, bad = independent(atom[name])
        npairs = n * (n - 1) // 2
        total_atom_indep_pairs += npairs
        indep_atoms[name] = {"size": n, "unordered_pairs_checked": npairs,
                             "conflicting_pairs": bad, "independent": ok}
        assert ok and bad == 0
        log(f"  {name:>2} : size {n:>3}, pairs {npairs:>6}, conflicts {bad} -> independent {ok}")
    log(f"  total atom independent pair checks: {total_atom_indep_pairs}")

    indep_rectf = {}
    total_rectf_indep_pairs = 0
    log("lead factor-set independence")
    for name in rect_factor_order:
        ok, n, bad = independent(rf[name])
        npairs = n * (n - 1) // 2
        total_rectf_indep_pairs += npairs
        indep_rectf[name] = {"size": n, "unordered_pairs_checked": npairs,
                             "conflicting_pairs": bad, "independent": ok}
        assert ok and bad == 0
        log(f"  {name:>2} : size {n:>3}, pairs {npairs:>6}, conflicts {bad} -> independent {ok}")
    log(f"  total lead factor independent pair checks: {total_rectf_indep_pairs}")

    # ---- cross-independence tables ----------------------------------------
    def cross_table_for(order, sets):
        table = {}
        for n1, n2 in itertools.combinations(order, 2):
            A, B = sorted(sets[n1]), sorted(sets[n2])
            bad = 0
            for a in A:
                for b in B:
                    if conflict(a, b):
                        bad += 1
            key = unordered_key(n1, n2, order)
            table[key] = {"pair": [n1, n2], "pairs_checked": len(A) * len(B),
                          "conflicting_pairs": bad, "cross_independent": bad == 0}
        return table

    atom_cross = cross_table_for(atom_order, atom)
    rect_cross = cross_table_for(rect_factor_order, rf)

    log()
    log("atom cross-independence table (15 unordered distinct atom pairs)")
    for key in sorted(atom_cross, key=lambda k: (atom_order.index(k.split("|")[0]),
                                                 atom_order.index(k.split("|")[1]))):
        row = atom_cross[key]
        if row["cross_independent"]:
            log(f"  {key:>5} : pairs {row['pairs_checked']:>6}, conflicts {row['conflicting_pairs']:>6}"
                f" -> cross_independent {row['cross_independent']}")

    log()
    log("lead factor cross-independence table (21 unordered distinct pairs)")
    for key in sorted(rect_cross, key=lambda k: (rect_factor_order.index(k.split("|")[0]),
                                                 rect_factor_order.index(k.split("|")[1]))):
        row = rect_cross[key]
        log(f"  {key:>5} : pairs {row['pairs_checked']:>6}, conflicts {row['conflicting_pairs']:>6}"
            f" -> cross_independent {row['cross_independent']}")
    for key in LEAD_CROSS_FACTS:
        assert rect_cross[key]["cross_independent"], key
    log(f"  lead's 8 stated zero-conflict factor pairs all verified: {LEAD_CROSS_FACTS}")
    log()

    # ---- 5-rectangle pair separation / disjointness -----------------------
    rect_separations = []
    rect_all_sep = True
    rect_all_disj = True
    rect_chosen_pairs_sum = 0
    rect_chosen_facts = set()
    for i in range(len(rectangles)):
        for j in range(i + 1, len(rectangles)):
            ri, rj = rectangles[i], rectangles[j]
            if ri["left"] == rj["left"]:
                left_ok, left_pairs = False, len(rf[ri["left"]]) ** 2
            else:
                k = unordered_key(ri["left"], rj["left"], rect_factor_order)
                left_ok = rect_cross[k]["cross_independent"]
                left_pairs = rect_cross[k]["pairs_checked"]
            if ri["right"] == rj["right"]:
                right_ok, right_pairs = False, len(rf[ri["right"]]) ** 2
            else:
                k = unordered_key(ri["right"], rj["right"], rect_factor_order)
                right_ok = rect_cross[k]["cross_independent"]
                right_pairs = rect_cross[k]["pairs_checked"]
            assert left_ok or right_ok, (i, j, "no separating coordinate")
            rect_all_sep = rect_all_sep and (left_ok or right_ok)
            if left_ok and (not right_ok or left_pairs <= right_pairs):
                chosen = "left"
                chosen_pairs = left_pairs
                chosen_sets = [ri["left"], rj["left"]]
                chosen_key = unordered_key(ri["left"], rj["left"], rect_factor_order)
            else:
                chosen = "right"
                chosen_pairs = right_pairs
                chosen_sets = [ri["right"], rj["right"]]
                chosen_key = unordered_key(ri["right"], rj["right"], rect_factor_order)
            rect_chosen_pairs_sum += chosen_pairs
            rect_chosen_facts.add(chosen_key)
            left_disjoint = len(rf[ri["left"]] & rf[rj["left"]]) == 0
            right_disjoint = len(rf[ri["right"]] & rf[rj["right"]]) == 0
            assert left_disjoint or right_disjoint, (i, j, "rectangles not disjoint")
            rect_all_disj = rect_all_disj and (left_disjoint or right_disjoint)
            covered_by_lead = any(
                unordered_key(ri[c], rj[c], rect_factor_order) in LEAD_CROSS_FACTS
                for c in ("left", "right"))
            assert covered_by_lead
            rect_separations.append({
                "i": i, "j": j,
                "rect_i": ri["name"], "rect_j": rj["name"],
                "left_sets": [ri["left"], rj["left"]],
                "right_sets": [ri["right"], rj["right"]],
                "left_cross_independent": left_ok,
                "right_cross_independent": right_ok,
                "left_pairs": left_pairs,
                "right_pairs": right_pairs,
                "chosen_coordinate": chosen,
                "chosen_factor_sets": chosen_sets,
                "chosen_key": chosen_key,
                "chosen_pairs": chosen_pairs,
                "covered_by_lead_8_facts": covered_by_lead,
                "left_factor_disjoint": left_disjoint,
                "right_factor_disjoint": right_disjoint,
            })
    assert rect_all_sep and rect_all_disj
    log("5-rectangle pair separation certificates (10 unordered pairs)")
    for s in rect_separations:
        log(f"  {s['rect_i']:>5} vs {s['rect_j']:>5}: left_ok={s['left_cross_independent']}"
            f"({s['left_pairs']}) right_ok={s['right_cross_independent']}({s['right_pairs']})"
            f" -> chosen {s['chosen_coordinate']} {s['chosen_factor_sets']} ({s['chosen_pairs']} pairs)")
    log(f"  all 10 rectangle pairs separated in a factor: {rect_all_sep}")
    log(f"  all 10 rectangle point sets disjoint by a factor: {rect_all_disj}")
    log(f"  chosen separation pair checks (per pair): {rect_chosen_pairs_sum}")
    log(f"  distinct cross facts used by chosen rule: {sorted(rect_chosen_facts)}")
    log(f"  lead 8-fact sufficient set covers all 10 pairs: True")
    lead_pairs_sum = sum(rect_cross[k]["pairs_checked"] for k in LEAD_CROSS_FACTS)
    log(f"  pair checks for lead's 8 cross facts: {lead_pairs_sum}")
    log(f"  total pair checks if lead's 8 facts cached + 7 factor independence: "
        f"{lead_pairs_sum + total_rectf_indep_pairs}")
    log()

    # ---- 7 atom-block refinement (6 atoms, 738 points, 7 blocks) ----------
    blocks = [
        {"id": 0, "name": "HxH", "left": "B", "right": "B",
         "lead_rect_id": 0, "lead_left": "H", "lead_right": "H"},
        {"id": 1, "name": "ExX0", "left": "R", "right": "X0",
         "lead_rect_id": 1, "lead_left": "E", "lead_right": "C1"},
        {"id": 2, "name": "ExGp", "left": "R", "right": "XH",
         "lead_rect_id": 1, "lead_left": "E", "lead_right": "C1"},
        {"id": 3, "name": "FxG", "left": "Q", "right": "XV",
         "lead_rect_id": 3, "lead_left": "F", "lead_right": "G"},
        {"id": 4, "name": "X0xE", "left": "X0", "right": "R",
         "lead_rect_id": 2, "lead_left": "B0", "lead_right": "E"},
        {"id": 5, "name": "GpxF", "left": "XH", "right": "Q",
         "lead_rect_id": 4, "lead_left": "Gp", "lead_right": "F"},
        {"id": 6, "name": "GxE", "left": "XV", "right": "R",
         "lead_rect_id": 2, "lead_left": "B0", "lead_right": "E"},
    ]
    for blk in blocks:
        blk["left_size"] = len(atom[blk["left"]])
        blk["right_size"] = len(atom[blk["right"]])
        blk["size"] = blk["left_size"] * blk["right_size"]
    total_block_size = sum(blk["size"] for blk in blocks)
    assert total_block_size == M
    log("7 atom-block refinement of the 5 rectangles (6 atoms, 738 half-values)")
    for blk in blocks:
        log(f"  block {blk['id']} {blk['name']:>5} : {blk['left']}({blk['left_size']}) x "
            f"{blk['right']}({blk['right_size']}) = {blk['size']}  (inside {blk['lead_left']}x{blk['lead_right']})")
    log(f"  sum of block sizes = {total_block_size} = M: {total_block_size == M}")

    atom_separations = []
    atom_all_sep = True
    atom_all_disj = True
    atom_chosen_pairs_sum = 0
    atom_min_pairs_sum = 0
    atom_chosen_facts = set()
    for i in range(len(blocks)):
        for j in range(i + 1, len(blocks)):
            bi, bj = blocks[i], blocks[j]
            if bi["left"] == bj["left"]:
                left_ok, left_pairs = False, len(atom[bi["left"]]) ** 2
            else:
                k = unordered_key(bi["left"], bj["left"], atom_order)
                left_ok = atom_cross[k]["cross_independent"]
                left_pairs = atom_cross[k]["pairs_checked"]
            if bi["right"] == bj["right"]:
                right_ok, right_pairs = False, len(atom[bi["right"]]) ** 2
            else:
                k = unordered_key(bi["right"], bj["right"], atom_order)
                right_ok = atom_cross[k]["cross_independent"]
                right_pairs = atom_cross[k]["pairs_checked"]
            assert left_ok or right_ok, (i, j, "no separating coordinate")
            atom_all_sep = atom_all_sep and (left_ok or right_ok)
            if left_ok and (not right_ok or left_pairs <= right_pairs):
                chosen, chosen_pairs, chosen_sets = "left", left_pairs, [bi["left"], bj["left"]]
                chosen_key = unordered_key(bi["left"], bj["left"], atom_order)
            else:
                chosen, chosen_pairs, chosen_sets = "right", right_pairs, [bi["right"], bj["right"]]
                chosen_key = unordered_key(bi["right"], bj["right"], atom_order)
            min_pairs = min(p for ok, p in ((left_ok, left_pairs), (right_ok, right_pairs)) if ok)
            atom_chosen_pairs_sum += chosen_pairs
            atom_min_pairs_sum += min_pairs
            atom_chosen_facts.add(chosen_key)
            left_disjoint = len(atom[bi["left"]] & atom[bj["left"]]) == 0
            right_disjoint = len(atom[bi["right"]] & atom[bj["right"]]) == 0
            assert left_disjoint or right_disjoint, (i, j, "blocks not disjoint")
            atom_all_disj = atom_all_disj and (left_disjoint or right_disjoint)
            atom_separations.append({
                "i": i, "j": j,
                "block_i": bi["name"], "block_j": bj["name"],
                "left_sets": [bi["left"], bj["left"]],
                "right_sets": [bi["right"], bj["right"]],
                "left_cross_independent": left_ok,
                "right_cross_independent": right_ok,
                "left_pairs": left_pairs,
                "right_pairs": right_pairs,
                "chosen_coordinate": chosen,
                "chosen_factor_sets": chosen_sets,
                "chosen_key": chosen_key,
                "chosen_pairs": chosen_pairs,
                "left_factor_disjoint": left_disjoint,
                "right_factor_disjoint": right_disjoint,
            })
    assert atom_all_sep and atom_all_disj
    log(f"  all 21 atom-block pairs separated: {atom_all_sep}; all disjoint: {atom_all_disj}")
    log(f"  chosen separation pair checks (per pair): {atom_chosen_pairs_sum}")
    log(f"  minimal separation pair checks (per pair): {atom_min_pairs_sum}")
    log(f"  distinct atom cross facts used: {sorted(atom_chosen_facts)}")
    atom_distinct_cross_pairs = sum(atom_cross[k]["pairs_checked"] for k in atom_chosen_facts)
    log(f"  unique pair checks if those cached: {atom_distinct_cross_pairs}")
    log(f"  total cached side-condition checks (atoms): {atom_distinct_cross_pairs + total_atom_indep_pairs}")
    log()

    # ---- materialize both unions and compare to the seed -------------------
    def materialize(blks, sets, left_key, right_key):
        out = []
        pair_to_id = {}
        for blk in blks:
            L = sorted(sets[blk[left_key]])
            R = sorted(sets[blk[right_key]])
            for a in L:
                for b in R:
                    key = (a, b)
                    assert key not in pair_to_id, "blocks overlap"
                    pair_to_id[key] = blk["id"]
                    out.append(a + b)
        return out, pair_to_id

    rect_expanded, rect_pair_to_id = materialize(rectangles, rf, "left", "right")
    atom_expanded, atom_pair_to_id = materialize(blocks, atom, "left", "right")
    assert len(rect_expanded) == total_rect_size == M
    assert len(atom_expanded) == total_block_size == M
    assert len(set(rect_expanded)) == M and len(set(atom_expanded)) == M
    rect_union_equals_seed = sorted(rect_expanded) == pts
    atom_union_equals_seed = sorted(atom_expanded) == pts
    log("materialized union checks")
    log(f"  5-rect generated / distinct      : {len(rect_expanded)} / {len(set(rect_expanded))}")
    log(f"  5-rect sorted generated == seed  : {rect_union_equals_seed}")
    log(f"  7-block generated / distinct     : {len(atom_expanded)} / {len(set(atom_expanded))}")
    log(f"  7-block sorted generated == seed : {atom_union_equals_seed}")
    assert rect_union_equals_seed and atom_union_equals_seed

    # index maps (primary 5-rectangle decomposition, in seed order)
    rect_point_to_id = []
    rect_left_index = []
    rect_right_index = []
    rf_left_idx = {name: {v: i for i, v in enumerate(sorted(rf[name]))} for name in rect_factor_order}
    rf_right_idx = {name: {v: i for i, v in enumerate(sorted(rf[name]))} for name in rect_factor_order}
    rect_counts = [0] * len(rectangles)
    for p in pts:
        a, b = p[:D1], p[D1:]
        rid = rect_pair_to_id[(a, b)]
        r = rectangles[rid]
        rect_point_to_id.append(rid)
        rect_left_index.append(rf_left_idx[r["left"]][a])
        rect_right_index.append(rf_right_idx[r["right"]][b])
        rect_counts[rid] += 1
    assert rect_counts == [r["size"] for r in rectangles]
    # atom-block index maps too (secondary, 7 blocks)
    atom_point_to_id = []
    atom_counts = [0] * len(blocks)
    for p in pts:
        bid = atom_pair_to_id[(p[:D1], p[D1:])]
        atom_point_to_id.append(bid)
        atom_counts[bid] += 1
    assert atom_counts == [b["size"] for b in blocks]
    log(f"  5-rect counts in seed order      : {rect_counts}; every point maps uniquely: True")
    log(f"  7-block counts in seed order     : {atom_counts}; every point maps uniquely: True")
    log()

    # ---- packing conclusion -------------------------------------------------
    log("exact packing verification (structured rectangle proof, no brute force at d=10)")
    log("  within each rectangle: product of two independent Z7^5 factor sets")
    log("    (factor independence brute-force checked above) => packing.")
    log("  between rectangles: chosen factor sets are cross-independent (brute-force")
    log("    checked above) => any two product points differ at distance >= 2 in some")
    log("    coordinate of the chosen half => not conflicting.")
    log("  rectangles pairwise disjoint: at least one factor pair is disjoint")
    log("    (six atoms form a partition) => total size is the exact sum of rectangle sizes.")
    log(f"  RESULT: d=10, M={M} exact packing verified: True")
    log()

    # ---- cross-check against the d=5 seed (Gao gadget provenance) ----------
    d5_relation = {"available": False}
    if SEED_D5.is_file():
        I5 = []
        with SEED_D5.open("r", encoding="utf-8") as f:
            for line in f:
                s = line.strip()
                if s and not s.startswith("#"):
                    I5.append(tuple(int(x) for x in s.split()))
        I5 = set(I5)
        shift = (0, 0, 0, 6, 0)
        shifted = {tuple((x[i] + shift[i]) % 7 for i in range(5)) for x in I5}
        X = X0 | XH | XV
        d5_relation = {
            "available": True,
            "d5_seed_sha256": sha256_file(SEED_D5),
            "d5_size": len(I5),
            "H_equals_I5_minus_E": H == I5 - E,
            "E_subset_I5": E <= I5,
            "H_union_E_equals_I5": (H | E) == I5,
            "shift": list(shift),
            "X0_union_XH_union_XV_equals_I5_plus_shift": X == shifted,
            "lead_E_explicit_match": E == set(LEAD_E),
            "lead_F_explicit_match": F == set(LEAD_F),
            "lead_G_explicit_match": G == set(LEAD_G),
            "lead_Gp_explicit_match": Gp == set(LEAD_GP),
        }
        assert d5_relation["H_union_E_equals_I5"]
        assert d5_relation["X0_union_XH_union_XV_equals_I5_plus_shift"]
        log("provenance cross-check against seeds/d5_M367.txt")
        log(f"  |I5| = {len(I5)}; H|E == I5: {d5_relation['H_union_E_equals_I5']}")
        log(f"  E subset I5, H == I5 \\ E: {d5_relation['E_subset_I5'] and d5_relation['H_equals_I5_minus_E']}")
        log(f"  X0|XH|XV == I5 + (0,0,0,6,0): {d5_relation['X0_union_XH_union_XV_equals_I5_plus_shift']}")
        log("  gadget profile (a,t,s,o,h,v) = (367,4,367,349,9,9) recovered from the seed")
        log()

    # ---- write certificate_data.json ---------------------------------------
    cert = {
        "certificate_version": "qd-p5-w07-d10-rectangle-decomposition/2",
        "seed_file": "seeds/d10_M134705.json",
        "seed_sha256": seed_sha,
        "d": D, "d1": D1, "d2": D2, "M": M,
        "atom_order": atom_order,
        "atom_sizes": {n: len(atom[n]) for n in atom_order},
        "atom_sets": {n: [list(x) for x in sorted(atom[n])] for n in atom_order},
        "lead_factor_order": rect_factor_order,
        "lead_factor_sizes": {n: len(rf[n]) for n in rect_factor_order},
        "lead_factor_sets": {n: [list(x) for x in sorted(rf[n])] for n in rect_factor_order},
        "lead_factor_definitions": {
            "H": "B (atom)", "E": "R (atom)", "C1": "X0 union XH",
            "B0": "X0 union XV", "F": "Q (atom)", "G": "XV (atom)", "Gp": "XH (atom)"},
        "rectangles": rectangles,
        "rectangle_pair_separation": rect_separations,
        "lead_cross_independence_table": rect_cross,
        "lead_cross_facts_stated": LEAD_CROSS_FACTS,
        "atom_blocks": blocks,
        "atom_pair_separation": atom_separations,
        "atom_cross_independence_table": atom_cross,
        "counts": {
            "sum_rectangle_sizes": total_rect_size,
            "sum_atom_block_sizes": total_block_size,
            "generated_rect_points": len(rect_expanded),
            "generated_atom_points": len(atom_expanded),
            "seed_points": M,
            "rect_counts_in_seed_order": rect_counts,
            "atom_block_counts_in_seed_order": atom_counts,
            "lead_factor_total": sum(len(rf[n]) for n in rect_factor_order),
            "atom_total": sum(len(atom[n]) for n in atom_order),
            "lead_factor_independent_pair_checks": total_rectf_indep_pairs,
            "lead_8_cross_fact_pair_checks": lead_pairs_sum,
            "lead_total_cached_side_condition_pair_checks": lead_pairs_sum + total_rectf_indep_pairs,
            "rect_chosen_separation_pair_checks": rect_chosen_pairs_sum,
            "atom_independent_pair_checks": total_atom_indep_pairs,
            "atom_chosen_separation_pair_checks": atom_chosen_pairs_sum,
            "atom_min_separation_pair_checks": atom_min_pairs_sum,
            "atom_distinct_cached_cross_pair_checks": atom_distinct_cross_pairs,
            "atom_total_cached_side_condition_pair_checks": atom_distinct_cross_pairs + total_atom_indep_pairs,
            "atom_distinct_cross_facts_used": sorted(atom_chosen_facts),
        },
        "index_maps": {
            "note": ("For seed point index i: point_to_rectangle[i] is the unique rectangle id; "
                     "rectangle_left_index[i] / rectangle_right_index[i] index into sorted("
                     "lead_factor_sets[rectangle.left]) / sorted(lead_factor_sets[rectangle.right]). "
                     "point_to_atom_block[i] is the unique block id of the 7-block refinement."),
            "point_to_rectangle": rect_point_to_id,
            "rectangle_left_index": rect_left_index,
            "rectangle_right_index": rect_right_index,
            "point_to_atom_block": atom_point_to_id,
        },
    }
    cert_path = HERE / "certificate_data.json"
    with cert_path.open("w", encoding="utf-8") as f:
        json.dump(cert, f, separators=(",", ":"), sort_keys=False)
        f.write("\n")
    cert_sha = sha256_file(cert_path)

    report = {
        "agent": "qd-p5-w07",
        "campaign": "2026-12-21_144agent-quantum-decision-and-d10-breakthrough",
        "seed_file": "seeds/d10_M134705.json",
        "seed_sha256": seed_sha,
        "seed_sha256_matches_expected": seed_sha == EXPECTED_SHA256,
        "witness_id": obj.get("witness_id"),
        "d": D, "M": M,
        "distinct_points": len(set(pts)),
        "all_coords_in_Z7": True,
        "lexicographically_sorted": True,
        "halves": {
            "distinct_first_half_values": len(rowmap),
            "distinct_second_half_values": len(colmap),
            "distinct_full_pairs": len(set(zip(halves_a, halves_b))),
            "row_fiber_size_histogram": row_fiber_hist,
            "col_fiber_size_histogram": col_fiber_hist,
            "file_order_run_count": len(runs),
            "file_order_run_size_histogram": run_hist,
        },
        "atoms": {n: {"size": len(atom[n])} for n in atom_order},
        "atoms_pairwise_disjoint": True,
        "atoms_partition_row_halves": True,
        "atoms_partition_col_halves": True,
        "lead_factor_sets": {n: {"size": len(rf[n])} for n in rect_factor_order},
        "lead_factor_definitions": cert["lead_factor_definitions"],
        "d5_seed_relation": d5_relation,
        "atom_independence": indep_atoms,
        "lead_factor_independence": indep_rectf,
        "atom_cross_independence_table": atom_cross,
        "lead_cross_independence_table": rect_cross,
        "lead_cross_facts_stated": LEAD_CROSS_FACTS,
        "rectangles": rectangles,
        "rectangle_pair_separation": rect_separations,
        "atom_blocks": blocks,
        "atom_pair_separation": atom_separations,
        "verification": {
            "rectangle_all_10_pairs_separated": rect_all_sep,
            "rectangle_all_10_disjoint": rect_all_disj,
            "atom_all_21_block_pairs_separated": atom_all_sep,
            "atom_all_21_blocks_disjoint": atom_all_disj,
            "rect_generated_union_equals_seed": rect_union_equals_seed,
            "atom_generated_union_equals_seed": atom_union_equals_seed,
            "rect_counts_in_seed_order": rect_counts,
            "atom_block_counts_in_seed_order": atom_counts,
            "sum_rectangle_sizes": total_rect_size,
            "sum_atom_block_sizes": total_block_size,
            "exact_packing_by_rectangle_lemma": True,
            "exact_packing_by_atom_block_lemma": True,
            "side_condition_pair_counts": cert["counts"],
        },
        "certificate_data_file": "certificate_data.json",
        "certificate_data_sha256": cert_sha,
    }
    report_path = HERE / "structure_report.json"
    with report_path.open("w", encoding="utf-8") as f:
        json.dump(report, f, indent=1, sort_keys=False)
        f.write("\n")

    log("outputs")
    log(f"  certificate_data.json : sha256 {cert_sha} ({cert_path.stat().st_size} bytes)")
    log(f"  structure_report.json : {report_path.stat().st_size} bytes")
    log("=" * 78)
    (HERE / "analysis_output.txt").write_text("\n".join(_lines) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
