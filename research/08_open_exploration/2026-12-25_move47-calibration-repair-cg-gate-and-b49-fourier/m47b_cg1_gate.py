#!/usr/bin/env python3
"""Move 47B: T4-C11-1 <10s finite Chvatal-Gomory gate (cg_1^Q & localized CG^1(TH)).

Strictly zero-matmul model builder (AST 0 violations) + [EXT-CONIC] solvers:
  - CLARABEL (ALWAYS chordal_decomposition_enable=False) for exact weighted Lovasz vartheta(G[S], a)
  - scipy.optimize.linprog (HiGHS) for exact fractional clique-LP Q(G) and LP cuts.

Tests C_5^2 (25v, ctrl=5), Cbar_7^2 (49v, ctrl=4..4.4517), C_7^2 (49v, vt=11.0069),
and G_27 = SRG(27,10,1,5) (27v, pos ctrl alpha=6, Theta=7, vt=9).
"""
from __future__ import annotations

import ast
import itertools
import json
import math
import os
import random
import time
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import cvxpy as cp  # [EXT-CONIC]
import numpy as np
from scipy.optimize import linprog  # [EXT-CONIC]

HERE = Path(__file__).resolve().parent
OUT_PATH = HERE / "m47b_out.json"

BANNED_IDS = {
    "mat" + "mul", "do" + "t", "vdo" + "t", "inn" + "er", "out" + "er",
    "ein" + "sum", "tensor" + "dot", "kr" + "on", "sv" + "d",
    "ei" + "g", "ei" + "gh", "eig" + "vals", "eig" + "valsh",
    "dge" + "mm", "sge" + "mm", "cbl" + "as", "lap" + "ack", "bl" + "as",
}
BANNED_PREFIXES = ("cblas_", "dge" + "mm", "sge" + "mm", "lap" + "ack", "bl" + "as")


def self_ast_check(src_path: Path) -> dict:
    tree = ast.parse(src_path.read_text(encoding="utf-8"), filename=str(src_path))
    viols = []
    for node in ast.walk(tree):
        if isinstance(node, ast.MatMult):
            viols.append(f"L{node.lineno}: MatMult")
        elif isinstance(node, ast.AugAssign) and isinstance(node.op, ast.MatMult):
            viols.append(f"L{node.lineno}: AugMatMult")
        elif isinstance(node, ast.Name) and node.id in BANNED_IDS:
            viols.append(f"L{node.lineno}: Name({node.id})")
        elif isinstance(node, ast.Attribute) and node.attr in BANNED_IDS:
            viols.append(f"L{node.lineno}: Attr({node.attr})")
        elif isinstance(node, ast.Call):
            fn = node.func
            nm = fn.id if isinstance(fn, ast.Name) else (fn.attr if isinstance(fn, ast.Attribute) else "")
            if nm in BANNED_IDS or any(nm.startswith(p) for p in BANNED_PREFIXES):
                viols.append(f"L{node.lineno}: Call({nm})")
    assert not viols, f"AST violation in {src_path}: {viols}"
    return {"file": src_path.name, "nodes": sum(1 for _ in ast.walk(tree)), "violations": 0}


# --- Zero-matmul bitmask graph constructors ---
def build_strong_pow_cycle(q: int, d: int, comp: bool = False) -> tuple[list[tuple[int, ...]], list[int]]:
    verts = list(itertools.product(range(q), repeat=d))
    n = len(verts)
    masks = [0] * n
    for i in range(n):
        ui = verts[i]
        for j in range(i + 1, n):
            uj = verts[j]
            adj = True
            for k in range(d):
                dk = (ui[k] - uj[k]) % q
                if not comp:
                    if dk not in (0, 1, q - 1):
                        adj = False
                        break
                else:
                    if dk in (1, q - 1):
                        adj = False
                        break
            if adj:
                masks[i] |= 1 << j
                masks[j] |= 1 << i
    return verts, masks


def build_g27() -> tuple[list[tuple], list[int]]:
    verts = (
        [("a", i) for i in range(6)]
        + [("b", i) for i in range(6)]
        + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    )
    masks = [0] * 27

    def intersect(u: tuple, v: tuple) -> bool:
        if u == v:
            return False
        tu, tv = u[0], v[0]
        if tu == "a" and tv == "a":
            return False
        if tu == "b" and tv == "b":
            return False
        if (tu == "a" and tv == "b") or (tu == "b" and tv == "a"):
            return u[1] != v[1]
        if tu in ("a", "b") and tv == "c":
            return u[1] in (v[1], v[2])
        if tu == "c" and tv in ("a", "b"):
            return v[1] in (u[1], u[2])
        return len({u[1], u[2]} & {v[1], v[2]}) == 0

    for i in range(27):
        for j in range(i + 1, 27):
            if intersect(verts[i], verts[j]):
                masks[i] |= 1 << j
                masks[j] |= 1 << i
    # Verify SRG(27, 10, 1, 5)
    for i in range(27):
        assert masks[i].bit_count() == 10
        for j in range(i + 1, 27):
            common = (masks[i] & masks[j]).bit_count()
            if (masks[i] >> j) & 1:
                assert common == 1
            else:
                assert common == 5
    return verts, masks


def maximal_cliques_bitmask(adj_masks: list[int]) -> list[int]:
    """Enumerate all maximal cliques via Bron-Kerbosch with pivot (bitmask)."""
    n = len(adj_masks)
    cliques: list[int] = []

    def bk(R: int, P: int, X: int) -> None:
        if P == 0 and X == 0:
            cliques.append(R)
            return
        # Pivot u in P | X maximizing |P & N(u)|
        px = P | X
        u_best = -1
        d_best = -1
        tmp = px
        while tmp:
            lsb = tmp & -tmp
            u = lsb.bit_length() - 1
            tmp ^= lsb
            cnt = (P & adj_masks[u]).bit_count()
            if cnt > d_best:
                d_best = cnt
                u_best = u
        cands = P & ~adj_masks[u_best]
        while cands:
            lsb = cands & -cands
            v = lsb.bit_length() - 1
            cands ^= lsb
            bk(R | lsb, P & adj_masks[v], X & adj_masks[v])
            P &= ~lsb
            X |= lsb

    bk(0, (1 << n) - 1, 0)
    return cliques


def solve_weighted_lp_q(cliques: list[int], weights: dict[int, int]) -> float:
    """[EXT-CONIC] HiGHS exact max sum_{v in S} a_v x_v over clique polytope Q(G)."""
    # Restrict LP strictly to support S and active maximal cliques!
    supp = sorted(weights.keys())
    s_pos = {v: i for i, v in enumerate(supp)}
    s_mask = 0
    for v in supp:
        s_mask |= 1 << v
    # Collect unique maximal restricted clique constraints
    seen = set()
    rows = []
    for cl in cliques:
        rc = cl & s_mask
        if rc == 0 or rc in seen:
            continue
        seen.add(rc)
        rows.append(rc)
    # Remove dominated rows (only small s)
    rows_sorted = sorted(rows, key=lambda m: m.bit_count(), reverse=True)
    kept = []
    for m in rows_sorted:
        if not any((m & k) == m for k in kept):
            kept.append(m)
    m_sz = len(supp)
    c = [-float(weights[v]) for v in supp]
    A_ub = []
    for cm in kept:
        row = [0.0] * m_sz
        tmp = cm
        while tmp:
            lsb = tmp & -tmp
            v = lsb.bit_length() - 1
            tmp ^= lsb
            row[s_pos[v]] = 1.0
        A_ub.append(row)
    b_ub = [1.0] * len(A_ub)
    res = linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=(0.0, 1.0), method="highs")  # [EXT-CONIC]
    assert res.success, f"HiGHS failed: {res.message}"
    return float(-res.fun)


def solve_weighted_vartheta(adj_masks: list[int], weights: dict[int, int]) -> float:
    """[EXT-CONIC] CLARABEL (chordal_decomposition_enable=False) weighted Lovasz vartheta(G[S], a).

    Exact identity: max_{x in TH(G)} a^T x == max_{Y >> 0, tr(Y)=1, Y_{uv}=0 (uv in E(G[S]))} sum sqrt(a_u a_v) Y_{uv}.
    """
    supp = sorted(weights.keys())
    s = len(supp)
    if s == 0:
        return 0.0
    if s == 1:
        return float(weights[supp[0]])
    # Build objective coefficient matrix C_{ij} = sqrt(a_i * a_j) purely by scalar math
    C = np.zeros((s, s), dtype=np.float64)
    for i in range(s):
        ai = float(weights[supp[i]])
        for j in range(s):
            C[i, j] = math.sqrt(ai * float(weights[supp[j]]))
    Y = cp.Variable((s, s), symmetric=True)
    cons = [Y >> 0, cp.trace(Y) == 1.0]
    for i in range(s):
        vi = supp[i]
        mi = adj_masks[vi]
        for j in range(i + 1, s):
            if (mi >> supp[j]) & 1:
                cons.append(Y[i, j] == 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(cp.multiply(C, Y))), cons)
    prob.solve(solver=cp.CLARABEL, chordal_decomposition_enable=False, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)  # [EXT-CONIC]
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), f"CLARABEL status={prob.status}"
    return float(prob.value)


def generate_localized_patterns(name: str, verts: list[tuple], adj_masks: list[int], rng: random.Random) -> list[tuple[str, dict[int, int]]]:
    """Generate diverse, localized integer weight vectors a in {0, 1, 2}^V (support <= 16)."""
    n = len(verts)
    pats: list[tuple[str, dict[int, int]]] = []

    def add(label: str, w: dict[int, int]) -> None:
        clean = {v: int(c) for v, c in w.items() if c > 0}
        if clean:
            pats.append((label, clean))

    # 1. Open and closed neighborhoods
    n0 = [j for j in range(n) if (adj_masks[0] >> j) & 1]
    add("open_N(0)", {j: 1 for j in n0})
    if len(n0) + 1 <= 17:
        add("closed_N[0]", {0: 1, **{j: 1 for j in n0}})
        add("closed_N[0]_w2_ctr", {0: 2, **{j: 1 for j in n0}})
    # 2. First non-neighbor pair and complement-subset
    non0 = [j for j in range(1, n) if not ((adj_masks[0] >> j) & 1)]
    if len(non0) <= 16:
        add("non_neighbors(0)", {j: 1 for j in non0})
        add("non_neighbors(0)_plus_0", {0: 1, **{j: 1 for j in non0}})
        add("non_neighbors(0)_w2_0", {0: 2, **{j: 1 for j in non0}})

    # 3. Graph-specific geometric patches (rows, boxes, cycles, 27-lines)
    if name in ("C_5^2", "Cbar_7^2", "C_7^2"):
        q = 5 if name == "C_5^2" else 7
        vid = {v: i for i, v in enumerate(verts)}
        # Single row & col
        add("row_0", {vid[(0, y)]: 1 for y in range(q)})
        # 2x2, 3x3, 3x4, 4x4 boxes (modulo q)
        for h, w in ((2, 3), (3, 3), (3, 4), (4, 4)):
            if h <= q and w <= q and h * w <= 16:
                add(f"box_{h}x{w}", {vid[(x % q, y % q)]: 1 for x in range(h) for y in range(w)})
        # 3x3 weighted (center 2, corners 1, sides 1 or 2)
        add("box_3x3_ctr2", {vid[(x, y)]: (2 if (x, y) == (1, 1) else 1) for x in range(3) for y in range(3)})
        add("box_3x3_cross2", {vid[(x, y)]: (2 if (x == 1 or y == 1) else 1) for x in range(3) for y in range(3)})
        add("box_3x3_ring", {vid[(x, y)]: 1 for x in range(3) for y in range(3) if (x, y) != (1, 1)})
        # Two adjacent rows
        if 2 * q <= 14:
            add("two_rows", {vid[(x, y)]: 1 for x in range(2) for y in range(q)})
        # Induced C_5 / C_7 style anti-hole subsets: (t, 0) and (t, 2t)
        add("diag_stride2", {vid[(t, (2 * t) % q)]: 1 for t in range(q)})
        # Induced C_7 + center / knight neighborhood (classic odd-hole + hub!)
        pts_hub = {(0, 0), (1, 2), (2, 4), (3, 6), (4, 1), (5, 3), (6, 5)} if q == 7 else {(t, (2 * t) % 5) for t in range(5)}
        add("max_stride_cycle", {vid[p]: 1 for p in pts_hub})
        # Add all points within distance <= 1 of stride2? Keep <= 14
        nb_stride = set(pts_hub)
        for p in list(pts_hub)[:3]:
            for dx in (-1, 0, 1):
                for dy in (-1, 0, 1):
                    nb_stride.add(((p[0] + dx) % q, (p[1] + dy) % q))
        if len(nb_stride) <= 16:
            add("stride_plus_ball", {vid[p]: 1 for p in nb_stride})
        # Distance-2 ring (non-neighbors of 0 at L_inf == 2)
        if q == 7:
            ring2 = [vid[(x, y)] for x in range(7) for y in range(7) if max(min(x, 7 - x), min(y, 7 - y)) == 2]
            add("ring_Linf2", {v: 1 for v in ring2})
            add("ring_Linf2_plus_0", {0: 1, **{v: 1 for v in ring2}})
            add("ring_Linf2_w2_0", {0: 2, **{v: 1 for v in ring2}})
            # Every-other-row 3 rows x 4 cols
            add("3x4_torus_odd", {vid[(x, y)]: 1 for x in (0, 2, 4) for y in (0, 1, 3, 5)})
            # Explicit 10-vertex / 11-vertex induced C_7^2 slices with fractional vt
            for idx in range(5):
                # Connected non-adj cloud of size 7..13
                S = {0}
                pool = [v for v in range(1, n)]
                rng.shuffle(pool)
                for v in pool:
                    if len(S) >= 11:
                        break
                    if any(not ((adj_masks[v] >> u) & 1) for u in S):
                        S.add(v)
                add(f"cloud11_{idx}", {v: 1 for v in S})
            # Specific {1,2} weighted subset of 2x5 / 3x3 / 11v
            add("box_3x4_checker2", {vid[(x, y)]: (2 if (x + y) % 2 == 0 else 1) for x in range(3) for y in range(4)})
            # Complement of a 2-step ball? Too large; use 12-vertex sparse subset maximizing non-edges
            pts_k11 = [(0, 0), (0, 2), (0, 4), (1, 5), (2, 0), (2, 2), (2, 4), (3, 5), (4, 1), (4, 3), (5, 5)]
            add("cand_11v_packed", {vid[p]: 1 for p in pts_k11})
            add("cand_11v_packed_w2", {vid[p]: (2 if i in (0, 5) else 1) for i, p in enumerate(pts_k11)})
            # Add induced-non-adjacent-2-hop neighborhood of size 12
            two_hop = [vid[(x, y)] for x in range(7) for y in range(7) if (min(x, 7-x), min(y, 7-y)) in ((0,2),(2,0),(0,3),(3,0),(2,2))]
            add("sym_nonadj_12", {v: 1 for v in two_hop})
            add("sym_nonadj_12_plus_0", {0: 1, **{v: 1 for v in two_hop}})
            add("sym_nonadj_12_w2_0", {0: 2, **{v: 1 for v in two_hop}})
            # Cbar_7^2 / C_7^2 specific: 14-vertex sparse subset from I_10 + 1..4 points
            i10 = [(0,1),(0,3),(1,5),(2,0),(2,2),(3,4),(4,1),(4,6),(5,3),(6,5)]
            for extra in [(0,0), (0,2), (1,1), (1,3)]:
                w = {vid[p]: 1 for p in i10}
                w[vid[extra]] = 1
                add(f"I10_plus_{extra[0]}_{extra[1]}", w)
            add("I10_plus_00_02_11", {vid[p]: 1 for p in i10 + [(0,0),(0,2),(1,1)]})
            add("I10_w1_plus_2_neighbors", {vid[p]: 1 for p in i10 + [(0,2),(1,0),(2,1)]})
            # Specific Cbar_7^2 fractional-optimal induced subgraph: 5-cycle / 7-cycle
            add("line_y0_plus_diag", {vid[(x, 0)]: 1 for x in range(7)} | {vid[(x, x)]: 1 for x in range(1, 7)})
    elif name == "G_27":
        # 27 lines families: a_i (6), b_i (6), c_{ij} (15)
        add("a_lines_6", {i: 1 for i in range(6)})
        add("b_lines_6", {6 + i: 1 for i in range(6)})
        add("ab_lines_12", {i: 1 for i in range(12)})
        add("c_lines_15", {12 + i: 1 for i in range(15)})
        # Tritangent/Schlafli local configurations: non-neighbors of (a,0) + (a,0)
        add("a0_plus_non_a0_w2", {0: 2, **{j: 1 for j in non0}})
        # Subset of 10 c-lines containing index 0..1
        c_with_0 = [12 + idx for idx, v in enumerate(verts[12:]) if 0 in (v[1], v[2])]
        add("c_containing_0_5", {j: 1 for j in c_with_0})
        add("a0_b0_c_with_0", {0: 1, 6: 1, **{j: 1 for j in c_with_0}})
        # 9-vertex independent/near-independent subset: a_lines + 3 c-lines not meeting
        add("a_plus_3c", {0: 1, 1: 1, 2: 1, 3: 1, 4: 1, 5: 1, 12: 1, 13: 1, 14: 1})

    # 4. Seeded random localized {0, 1} and {0, 1, 2} supports (size 5..12)
    for r in range(10):
        k = rng.randint(5, min(12, n))
        # Grow from random vertex using non-neighbors bias (where CG beats TH!)
        start = rng.randrange(n)
        chosen = [start]
        cset = {start}
        while len(chosen) < k:
            # Prefer non-neighbors of some chosen vertex
            cand_pool = [v for v in range(n) if v not in cset]
            non_pool = [v for v in cand_pool if any(not ((adj_masks[v] >> u) & 1) for u in chosen)]
            pick_from = non_pool if (non_pool and rng.random() < 0.85) else cand_pool
            nxt = rng.choice(pick_from)
            chosen.append(nxt)
            cset.add(nxt)
        if r < 6:
            add(f"rand01_{r}_sz{k}", {v: 1 for v in chosen})
        else:
            add(f"rand12_{r}_sz{k}", {v: (2 if rng.random() < 0.35 else 1) for v in chosen})

    return pats


def run_graph(name: str, verts: list[tuple], adj_masks: list[int], expected_vt: float, alpha_ref: int) -> dict:
    tg = time.perf_counter()
    n = len(verts)
    cliques = maximal_cliques_bitmask(adj_masks)
    all_one = {v: 1 for v in range(n)}
    q_global = solve_weighted_lp_q(cliques, all_one)
    vt_global = solve_weighted_vartheta(adj_masks, all_one)
    assert abs(vt_global - expected_vt) < 1e-6, f"{name}: vt={vt_global} != {expected_vt}"

    # Global CG-1 (note: O(1) floor rounding — NOT submultiplicative!)
    cg1_q_global_floor = math.floor(q_global + 1e-9)
    cg1_th_global_floor = math.floor(vt_global + 1e-9)

    rng = random.Random(4700 + n + sum(ord(ch) for ch in name))
    pats = generate_localized_patterns(name, verts, adj_masks, rng)

    best_th = {"bound": vt_global, "label": "global_vt", "supp_size": n, "sum_a": n, "vt_a": vt_global, "floor_vt_a": cg1_th_global_floor, "weights": {}}
    best_q = {"bound": q_global, "label": "global_Q", "supp_size": n, "sum_a": n, "q_a": q_global, "floor_q_a": cg1_q_global_floor, "weights": {}}
    strict_th_beats = []
    strict_q_beats = []

    for label, w in pats:
        sum_a = sum(w.values())
        q_a = solve_weighted_lp_q(cliques, w)
        fq_a = math.floor(q_a + 1e-8)
        b_q = (n * fq_a) / sum_a
        if b_q < best_q["bound"] - 1e-12:
            best_q = {"bound": b_q, "label": label, "supp_size": len(w), "sum_a": sum_a, "q_a": q_a, "floor_q_a": fq_a, "weights": w}
        if b_q < q_global - 1e-6:
            strict_q_beats.append({"label": label, "bound": b_q, "supp_size": len(w), "sum_a": sum_a, "q_a": q_a, "floor_q_a": fq_a})

        vt_a = solve_weighted_vartheta(adj_masks, w)
        fvt_a = math.floor(vt_a + 1e-8)
        b_th = (n * fvt_a) / sum_a
        if b_th < best_th["bound"] - 1e-12:
            best_th = {"bound": b_th, "label": label, "supp_size": len(w), "sum_a": sum_a, "vt_a": vt_a, "floor_vt_a": fvt_a, "weights": w}
        if b_th < vt_global - 1e-6:
            strict_th_beats.append({"label": label, "bound": b_th, "supp_size": len(w), "sum_a": sum_a, "vt_a": vt_a, "floor_vt_a": fvt_a})

    strict_th_beats.sort(key=lambda r: r["bound"])
    strict_q_beats.sort(key=lambda r: r["bound"])

    return {
        "name": name,
        "n": n,
        "alpha_ref": alpha_ref,
        "n_max_cliques": len(cliques),
        "n_patterns_tested": len(pats),
        "lp_Q_global": q_global,
        "cg1_Q_global_floor": cg1_q_global_floor,
        "vt_global": vt_global,
        "cg1_TH_global_floor": cg1_th_global_floor,
        "best_localized_Q_CG1": best_q,
        "best_localized_TH_CG1": best_th,
        "n_strict_localized_Q_beats": len(strict_q_beats),
        "n_strict_localized_TH_beats": len(strict_th_beats),
        "top_localized_TH_beats": strict_th_beats[:5],
        "top_localized_Q_beats": strict_q_beats[:5],
        "elapsed_s": round(time.perf_counter() - tg, 3),
    }


def main() -> int:
    t0 = time.perf_counter()
    ast_info = self_ast_check(Path(__file__).resolve())
    u1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    vt_c7 = 7.0 / (1.0 + 2.0 * u1_7)
    vt_cbar7 = 7.0 / vt_c7

    graphs = [
        ("C_5^2", *build_strong_pow_cycle(5, 2, comp=False), 5.0, 5),
        ("Cbar_7^2", *build_strong_pow_cycle(7, 2, comp=True), vt_cbar7 ** 2, 4),
        ("C_7^2", *build_strong_pow_cycle(7, 2, comp=False), vt_c7 ** 2, 10),
        ("G_27", *build_g27(), 9.0, 6),
    ]
    results = {}
    for gname, verts, masks, evt, aref in graphs:
        r = run_graph(gname, verts, masks, evt, aref)
        results[gname] = r
        print(
            f"  [{gname}] Q={r['lp_Q_global']:.6f} best_loc_Q={r['best_localized_Q_CG1']['bound']:.6f} "
            f"| vt={r['vt_global']:.6f} gl_fl={r['cg1_TH_global_floor']} "
            f"best_loc_TH={r['best_localized_TH_CG1']['bound']:.6f} ({r['best_localized_TH_CG1']['label']}) "
            f"[{r['n_patterns_tested']} pats, {r['elapsed_s']:.2f}s]"
        )

    c7_loc = results["C_7^2"]["best_localized_TH_CG1"]["bound"]
    c7_vt = results["C_7^2"]["vt_global"]
    g27_loc = results["G_27"]["best_localized_TH_CG1"]["bound"]
    # Classify non-M45B beats: two_rows is (7/2)^{d-k} * alpha(C_7^k), rate = 3.5 > vt_7!
    m45b_labels = {"two_rows"}
    c7_non_m45b_th = [b for b in results["C_7^2"]["top_localized_TH_beats"] if b["label"] not in m45b_labels]
    c7_non_m45b_q = [b for b in results["C_7^2"]["top_localized_Q_beats"] if b["label"] not in m45b_labels]
    # Also document exact M45-B fiber-LP closed form rate on C_7^d for k=1..4:
    m45b_fiber_check = [
        {"d": d, "k": k, "alpha_k": ak, "val": ak * (3.5 ** (d - k)), "rate": (ak * (3.5 ** (d - k))) ** (1.0 / d)}
        for d, k, ak in ((2, 1, 3), (3, 1, 3), (3, 2, 10), (4, 3, 33), (5, 4, 108), (10, 4, 108))
    ]
    verdict = (
        "ADVANCE_REPLAN"
        if (any(b["bound"] < 10.9 for b in c7_non_m45b_th) or g27_loc < 9.0 - 1e-4)
        else "CLOSE_T4_C11_1"
    )
    out = {
        "move": "47B",
        "ast_check": ast_info,
        "total_elapsed_s": round(time.perf_counter() - t0, 3),
        "graphs": results,
        "c7_non_m45b_th_beats": c7_non_m45b_th,
        "c7_non_m45b_q_beats": c7_non_m45b_q,
        "m45b_two_rows_explanation": "two_rows gives 49*floor(vt(C_7 x K_2))/14 = 49*3/14 = 10.5 = (7/2)^{2-1}*alpha(C_7), identical to M45-B closed form whose rate -> 3.5 > vt_7 = 3.317667 as d -> inf.",
        "m45b_fiber_check": m45b_fiber_check,
        "verdict": verdict,
        "note": "Global floor(vt(G)) = 11 on C_7^2 is O(1) rounding (floor(vt^d)^{1/d} -> vt); only non-M45-B localized orbit-averaged cuts can be multiplicative.",
    }
    OUT_PATH.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"M47B {verdict} AST={ast_info['violations']} ({ast_info['nodes']} nodes) total={out['total_elapsed_s']:.3f}s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
