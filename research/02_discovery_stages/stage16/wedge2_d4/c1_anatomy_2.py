#!/usr/bin/env python3
r"""
Cycle 1 Part 4:
1. Test 1 + Schrijver/Lovasz SDP(C_7^3 \ N[0]) + slabs/tubes/boxes (Las 1.5 + slabs on C_7^3).
2. Test Orbit-Reduced Sherali-Adams Level 2 (SA_2) + slabs on C_5^3, C_7^3, C_5^4 (exact 3-point correlations!).
3. Test 2-Slice & 3-Slice Transition / Blocking Deficit on C_7^2 -> C_7^3 and C_7^3 -> C_7^4.
4. Detailed Port/Boundary/Void anatomy of seed_d4_108.txt (108) and seed_d5_367.txt (367) for @brick-forge & @phase-engine.
"""

import json
import math
import os
import time
from collections import Counter
from itertools import combinations, product

import cvxpy as cp
import highspy
import numpy as np

OUTDIR = "/home/callard/shannon/research/02_discovery_stages/stage16/wedge2_d4"


def test_c7_3_las15_slabs():
    """Solve 1 + Schrijver(C_7^3 \ N[0]) + slabs(<=10) + tubes(<=3) + boxes(<=1) via D_2^3 x S_3 symmetry."""
    n, d = 7, 3
    pts = list(product(range(n), repeat=d))
    g0_pts = [p for p in pts if not all(min(c, n - c) <= 1 for c in p)]
    nv = len(g0_pts)  # 316

    # Check if we can symmetrize or solve directly (317x317 in SCS takes ~3-5s)
    # Wait: D_2^3 \rtimes S_3 preserves N[0], C_7^3, AND the slab/tube/box families!
    # Wait: even better, check CLARABEL vs SCS speed on 317x317!
    t0 = time.perf_counter()
    N1 = nv + 1
    edges = []
    for i in range(nv):
        p = g0_pts[i]
        for j in range(i + 1, nv):
            q = g0_pts[j]
            if all(min((p[k] - q[k]) % n, (q[k] - p[k]) % n) <= 1 for k in range(d)):
                edges.append((i, j))

    Y = cp.Variable((N1, N1), symmetric=True)
    cons = [Y >> 0, Y[0, 0] == 1, Y >= 0]
    cons.append(cp.diag(Y)[1:] == Y[0, 1:])
    if edges:
        ei = np.array([e[0] + 1 for e in edges])
        ej = np.array([e[1] + 1 for e in edges])
        cons.append(Y[ei, ej] == 0)

    # Slabs <= 10 (with 0 subtracted if 0 in slab)
    for ax in range(d):
        for st in range(n):
            in_s = [i + 1 for i, p in enumerate(g0_pts) if p[ax] in (st, (st + 1) % n)]
            rhs = 10 - (1 if 0 in (st, (st + 1) % n) else 0)
            if in_s:
                cons.append(cp.sum(Y[0, in_s]) <= rhs)

    # Tubes <= 3
    for fax in range(d):
        other = [a for a in range(d) if a != fax]
        for a, b in product(range(n), repeat=2):
            in_t = [i + 1 for i, p in enumerate(g0_pts)
                    if p[other[0]] in (a, (a + 1) % n) and p[other[1]] in (b, (b + 1) % n)]
            has0 = (0 in (a, (a + 1) % n)) and (0 in (b, (b + 1) % n))
            rhs = 3 - (1 if has0 else 0)
            if len(in_t) > rhs:
                cons.append(cp.sum(Y[0, in_t]) <= rhs)

    # Boxes <= 1 (i.e. edges/cliques)
    for a, b, c in product(range(n), repeat=3):
        in_b = [i + 1 for i, p in enumerate(g0_pts)
                if p[0] in (a, (a + 1) % n) and p[1] in (b, (b + 1) % n) and p[2] in (c, (c + 1) % n)]
        has0 = (0 in (a, (a + 1) % n)) and (0 in (b, (b + 1) % n)) and (0 in (c, (c + 1) % n))
        rhs = 1 - (1 if has0 else 0)
        if len(in_b) > rhs:
            cons.append(cp.sum(Y[0, in_b]) <= rhs)

    # Also test adding Y[0, i+1] + Y[0, j+1] - Y[i+1, j+1] <= 1 (SA-2 triangle? No, that's automatic in SDP?)
    prob = cp.Problem(cp.Maximize(1 + cp.sum(Y[0, 1:])), cons)
    # Try CLARABEL or SCS
    solvers = cp.installed_solvers()
    print(f"  Installed cvxpy solvers: {solvers}", flush=True)
    # Use SCS with max_iters=2500 first (or CLARABEL if fast)
    prob.solve(solver=cp.SCS, max_iters=2500, eps=1e-4)
    dt = time.perf_counter() - t0
    print(f"  C7^3 Las1.5+Schrijver+slabs+tubes+boxes (SCS, {dt:.2f}s): val={prob.value:.5f}, status={prob.status}", flush=True)
    return {"val": round(float(prob.value), 5), "status": prob.status, "time": round(dt, 2)}


def solve_sa2_orbit(n, d, a_by_k):
    """
    Exact Orbit-Reduced Sherali-Adams Level 2 (SA_2) conditioned at 0 in I, PLUS slab/tube/box cuts!
    Variables:
      - x_u = P(u in I | 0 in I) for u in G0_orbits (under D_2^d \rtimes S_d!)
      - y_{u,v} = P(u in I and v in I | 0 in I) for non-edge pairs {u, v} in G0 (reduced under D_2^d \rtimes S_d!)
    Let's make it super clean & exact on C5^3 (98 verts -> ~5s?) and C7^3 (316 verts)!
    Wait: On C5^3 (98 verts, |Aut_0|=48), how many (u,v) pair orbits exist?
    98 * 98 / 48 ~ 200 pair orbits! Even in C7^3 (316 verts), 316*316/48 ~ 2,100 pair orbits (and half are edges = 0)!
    """
    t0 = time.perf_counter()
    pts = list(product(range(n), repeat=d))
    g0 = [p for p in pts if not all(min(c, n - c) <= 1 for c in p)]
    nv = len(g0)
    g0_idx = {p: i for i, p in enumerate(g0)}

    def is_adj(p, q):
        return all(min((p[k] - q[k]) % n, (q[k] - p[k]) % n) <= 1 for k in range(d))

    # Build group G_0 = D_2^d \rtimes S_d (size 2^d * d!)
    from itertools import permutations
    syms = []
    for perm in permutations(range(d)):
        for sg in product((1, n - 1), repeat=d):
            syms.append((perm, sg))

    # Orbit of single vertices u in g0
    v_orb_id = [-1] * nv
    v_orbs = []
    for i, p in enumerate(g0):
        if v_orb_id[i] >= 0:
            continue
        oid = len(v_orbs)
        orb = []
        for perm, sg in syms:
            q = tuple((sg[k] * p[perm[k]]) % n for k in range(d))
            qi = g0_idx[q]
            if v_orb_id[qi] == -1:
                v_orb_id[qi] = oid
                orb.append(qi)
        v_orbs.append(orb)
    n_vo = len(v_orbs)

    # Orbit of unordered non-edge pairs {u, v} in g0 (with u < v)
    # Map any (u, v) to canonical orbit! Use fast canonical key: min over g in syms of sorted(g(u), g(v))
    # For d=3 (48 syms), 316*315/2 = 49,770 pairs; checking non-edges first cuts to ~38,000!
    # Wait: even faster, do BFS over syms only for unvisited pairs!
    p_orb_map = {}  # (i, j) with i < j -> pair_orb_id (or -1 if edge)
    p_orbs = []
    # Precompute action table act[sym_idx, v_idx]
    act = np.zeros((len(syms), nv), dtype=np.int32)
    for si, (perm, sg) in enumerate(syms):
        for i, p in enumerate(g0):
            q = tuple((sg[k] * p[perm[k]]) % n for k in range(d))
            act[si, i] = g0_idx[q]

    adj_mat = np.zeros((nv, nv), dtype=bool)
    for i in range(nv):
        for j in range(i + 1, nv):
            if is_adj(g0[i], g0[j]):
                adj_mat[i, j] = adj_mat[j, i] = True

    pair_oid = np.full((nv, nv), -1, dtype=np.int32)
    for i in range(nv):
        for j in range(i + 1, nv):
            if adj_mat[i, j] or pair_oid[i, j] >= 0:
                continue
            oid = len(p_orbs)
            orb_list = []
            for si in range(len(syms)):
                u = int(act[si, i]); v = int(act[si, j])
                if u > v:
                    u, v = v, u
                if pair_oid[u, v] == -1:
                    pair_oid[u, v] = oid
                    pair_oid[v, u] = oid
                    orb_list.append((u, v))
            p_orbs.append(orb_list)
    n_po = len(p_orbs)

    # Also enforce translation-invariance of pair density?
    # Wait! In an actual independent set I (averaging 0 over all vertices of I!),
    #   E_{0 in I}[ x_u ] == f(u) (Delsarte pair correlation, so x_u == x_{-u}, already true by D_2^d!)
    #   Wait: AND E_{0 in I}[ y_{u,v} ] for ALL triples {0, u, v} satisfies:
    #   (1) Triangle symmetry: P({0, u, v} subset I) / P(0 in I) == P({-u, 0, v-u} subset I) / P(0 in I)!!
    #       THAT'S HUGE!! For ANY triple (0, u, v) with u, v, v-u all in g0, y_{u,v} MUST EQUAL y_{-u, v-u} == y_{v, u-v}!!
    #   (2) Sherali-Adams level 2 inequalities (RLT on x_i in {0,1}):
    #       For every vertex i (rep of v_orb) and every vertex j:
    #       0 <= y_{ij} <= x_i,  0 <= y_{ij} <= x_j,  y_{ij} >= x_i + x_j - 1
    #   (3) RLT lift of ALL k-slab / tube / box / 1D-line inequalities (sum_{j in C} a_j x_j <= b):
    #       Multiply by x_i >= 0 AND by (1 - x_i) >= 0!!
    #       - x_i * (sum_{j in C} x_j <= b) => sum_{j in C} y_{ij} <= b * x_i  (where y_{ii} = x_i!)
    #       - (1 - x_i) * (sum_{j in C} x_j <= b) => sum_{j in C} (x_j - y_{ij}) <= b * (1 - x_i)!!
    #   Notice: (1) + (2) + (3) is EXACTLY 3-point Sherali-Adams with full Z_n^d translation symmetry of triples!

    n_vars = n_vo + n_po
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", 1)
    h.setOptionValue("solver", "ipm")
    obj = np.zeros(n_vars, dtype=np.float64)
    for o in range(n_vo):
        obj[o] = float(len(v_orbs[o]))
    lb = np.zeros(n_vars, dtype=np.float64)
    ub = np.ones(n_vars, dtype=np.float64)
    h.addCols(n_vars, obj, lb, ub, 0, np.array([], np.int32), np.array([], np.int32), np.array([], np.float64))
    h.changeObjectiveSense(highspy.ObjSense.kMaximize)

    starts, idxs, vals, lo, hi = [], [], [], [], []
    def add_row(coef_dict, lval, uval):
        starts.append(len(idxs))
        for k, v in coef_dict.items():
            if abs(v) > 1e-13:
                idxs.append(k); vals.append(float(v))
        lo.append(float(lval)); hi.append(float(uval))

    # A. Basic RLT on pair_orbs: y_{ij} <= x_i, y_{ij} <= x_j, y_{ij} - x_i - x_j >= -1
    for po, orb_list in enumerate(p_orbs):
        i, j = orb_list[0]
        vi = v_orb_id[i]; vj = v_orb_id[j]
        pvar = n_vo + po
        add_row({pvar: 1.0, vi: -1.0}, -highspy.kHighsInf, 0.0)
        if vj != vi:
            add_row({pvar: 1.0, vj: -1.0}, -highspy.kHighsInf, 0.0)
            add_row({pvar: 1.0, vi: -1.0, vj: -1.0}, -1.0, highspy.kHighsInf)
        else:
            add_row({pvar: 1.0, vi: -2.0}, -1.0, highspy.kHighsInf)

    # B. Translation symmetry of triples {0, u, v}: y_{u, v} == y_{-u, v-u}!
    seen_eq = set()
    for po, orb_list in enumerate(p_orbs):
        u, v = orb_list[0]
        pu = g0[u]; pv = g0[v]
        neg_u = tuple((-pu[k]) % n for k in range(d))
        v_mu = tuple((pv[k] - pu[k]) % n for k in range(d))
        if neg_u in g0_idx and v_mu in g0_idx:
            ui2 = g0_idx[neg_u]; vi2 = g0_idx[v_mu]
            if ui2 != vi2 and not adj_mat[ui2, vi2]:
                po2 = int(pair_oid[ui2, vi2])
                if po != po2:
                    key = (min(po, po2), max(po, po2))
                    if key not in seen_eq:
                        seen_eq.add(key)
                        add_row({n_vo + po: 1.0, n_vo + po2: -1.0}, 0.0, 0.0)

    # C. Collect base inequalities sum_{j in C} x_j <= rhs (slabs, tubes, boxes, 1D lines)
    base_ineqs = []
    for k in range(1, d + 1):
        rhs0 = a_by_k[k]
        for axes in combinations(range(d), k):
            other = [a for a in range(d) if a not in axes]
            for starts_k in product(range(n), repeat=k):
                ranges = [None] * d
                has0 = True
                for idx_a, ax in enumerate(axes):
                    s_ax = starts_k[idx_a]
                    ranges[ax] = [s_ax, (s_ax + 1) % n]
                    if 0 not in ranges[ax]:
                        has0 = False
                for ax in other:
                    ranges[ax] = list(range(n))
                C = [g0_idx[pt] for pt in product(*ranges) if pt in g0_idx]
                rhs = rhs0 - (1 if has0 else 0)
                if len(C) > rhs:
                    base_ineqs.append((C, rhs))
    # 1D lines (<= a_by_k[d-1])
    rhs_line = a_by_k[d - 1]
    for fax in range(d):
        other = [a for a in range(d) if a != fax]
        for coords in product(range(n), repeat=d - 1):
            pt = [0] * d
            for idx_a, ax in enumerate(other):
                pt[ax] = coords[idx_a]
            has0 = all(pt[ax] == 0 for ax in other)
            C = []
            for t in range(n):
                pt[fax] = t
                if tuple(pt) in g0_idx:
                    C.append(g0_idx[tuple(pt)])
            rhs = rhs_line - (1 if has0 else 0)
            if len(C) > rhs:
                base_ineqs.append((C, rhs))

    # Add base inequalities AND RLT lifts by x_i (for each v_orb rep i) and (1 - x_i)!
    # Keep RLT lifts on slabs (len(C) >= n^{d-1}) + tubes (len(C) >= 2n) to stay lightning fast, or all?
    # Wait: n_vo for C7^3 is only ~28! Wait: 28 * ~400 = 11,200 rows -> super fast in HiGHS!
    for C, rhs in base_ineqs:
        d0 = {}
        for j in C:
            vj = v_orb_id[j]
            d0[vj] = d0.get(vj, 0.0) + 1.0
        add_row(d0, -highspy.kHighsInf, rhs)

        # Lift ONLY slabs and 1D lines and tubes (skip tiny 8-boxes for RLT speed unless C5^3, actually let's lift slabs + tubes + lines!)
        if len(C) >= 5:
            for vo in range(n_vo):
                i = v_orbs[vo][0]
                # 1) x_i * (sum_{j in C} x_j <= rhs)  =>  sum_{j in C} y_{ij} - rhs * x_i <= 0
                d1 = {vo: -float(rhs)}
                # 2) (1-x_i) * (sum_{j in C} x_j <= rhs) => sum_{j in C} x_j - sum_{j in C} y_{ij} + rhs * x_i <= rhs
                d2 = {vo: float(rhs)}
                for j in C:
                    vj = v_orb_id[j]
                    d2[vj] = d2.get(vj, 0.0) + 1.0
                    if j == i:
                        d1[vo] = d1.get(vo, 0.0) + 1.0
                        d2[vo] = d2.get(vo, 0.0) - 1.0
                    elif not adj_mat[i, j]:
                        pv = n_vo + int(pair_oid[i, j])
                        d1[pv] = d1.get(pv, 0.0) + 1.0
                        d2[pv] = d2.get(pv, 0.0) - 1.0
                add_row(d1, -highspy.kHighsInf, 0.0)
                add_row(d2, -highspy.kHighsInf, float(rhs))

    h.addRows(len(lo), np.array(lo), np.array(hi), len(idxs),
              np.array(starts, np.int32), np.array(idxs, np.int32), np.array(vals, np.float64))
    h.run()
    dt = time.perf_counter() - t0
    val = 1.0 + float(h.getInfo().objective_function_value)
    print(f"  SA_2 Orbit LP on C_{n}^{d} (v_orbs={n_vo}, p_orbs={n_po}, rows={len(lo)}, {dt:.2f}s): val={val:.6f}", flush=True)
    return {"n": n, "d": d, "v_orbs": n_vo, "p_orbs": n_po, "rows": len(lo), "val": round(val, 6), "time": round(dt, 2)}


def anatomy_108_and_367():
    """Slice-to-slice port/blocking/void anatomy of seed_d4_108.txt and seed_d5_367.txt."""
    def load(p):
        with open(p) as f:
            return [tuple(int(x) for x in l.split()) for l in f if l.strip()]

    s4 = load("/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt")
    s5 = load("/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt")

    res = {}
    for name, pts, d in [("d4_108", s4, 4), ("d5_367", s5, 5)]:
        ax_stats = []
        for ax in range(d):
            slices = [[] for _ in range(7)]
            for p in pts:
                slices[p[ax]].append(p[:ax] + p[ax + 1 :])
            counts = [len(sl) for sl in slices]
            # For each slice t, how many vertices in slice t+1 are blocked by N[I_t] in C_7^{d-1}?
            # And how many points in I_t have 0, 1, 2, ... neighbors in slice t+1 (if slice t+1 wasn't blocked)? Wait:
            # Measure cross-slice void overlap: for each pair (t, t+1), size of (I_t + {0,1}^{d-1}) cap (I_{t+1} + {0,1}^{d-1})!
            # Wait: since I_t and I_{t+1} are disjoint and their union is indep in C_7^{d-1}, their boxes MUST BE DISJOINT!
            # Wait: what about t and t+2 (distance 2 along axis ax)? They CAN overlap in C_7^{d-1}!
            # Measure |I_t cap I_{t+2}| and |Box(I_t) cap Box(I_{t+2})|!
            ov2_pts = []
            ov2_box = []
            box_sets = []
            for t in range(7):
                bs = set()
                for q in slices[t]:
                    for dl in product((0, 1), repeat=d - 1):
                        bs.add(tuple((q[k] + dl[k]) % 7 for k in range(d - 1)))
                box_sets.append(bs)
            set_sl = [set(sl) for sl in slices]
            for t in range(7):
                ov2_pts.append(len(set_sl[t] & set_sl[(t + 2) % 7]))
                ov2_box.append(len(box_sets[t] & box_sets[(t + 2) % 7]))
            # Also measure distance-2 edge-pressure: how many pairs (u in I_t, v in I_{t+2}) are compatible vs adjacent in C_7^{d-1}?
            ax_stats.append({
                "ax": ax, "counts": counts, "bands": [counts[t] + counts[(t + 1) % 7] for t in range(7)],
                "ov2_exact_pts": ov2_pts, "ov2_box_overlap": ov2_box,
            })
        res[name] = ax_stats
        print(f"\n=== ANATOMY {name} ===")
        for st in ax_stats:
            print(f"  ax={st['ax']}: counts={st['counts']} | bands={st['bands']} | ov2_pts={st['ov2_exact_pts']} | ov2_box={st['ov2_box_overlap']}")
    return res


def main():
    print("=== 1. C7^3 (343) LAS 1.5 + SCHRIJVER + SLABS + TUBES + BOXES ===")
    las_c7_3 = test_c7_3_las15_slabs()

    print("\n=== 2. ORBIT-REDUCED SHERALI-ADAMS LEVEL 2 (SA_2 + TRANSLATION TRIPLE SYMMETRY + RLT SLABS) ===")
    sa_c5_3 = solve_sa2_orbit(5, 3, {1: 5, 2: 2, 3: 1})
    sa_c7_3 = solve_sa2_orbit(7, 3, {1: 10, 2: 3, 3: 1})
    sa_c5_4 = solve_sa2_orbit(5, 4, {1: 10, 2: 5, 3: 2, 4: 1})

    anat = anatomy_108_and_367()
    with open(os.path.join(OUTDIR, "c1_anatomy_2.json"), "w") as f:
        json.dump({
            "las15_c7_3": las_c7_3,
            "sa2": {"C5^3": sa_c5_3, "C7^3": sa_c7_3, "C5^4": sa_c5_4},
            "seed_anatomy": anat,
        }, f, indent=2)


if __name__ == "__main__":
    main()
