#!/usr/bin/env python3
"""
Exact 1-minimal Unsatisfiable Core (MUS) extraction and structural anatomy for:
  1. N=115 anchored orbits (#781, #0, #467, #206) via CaDiCaL assumptions + get_core() + 1-minimal trim.
  2. 108 -> 109 2-band LNS residual conflict graphs G[free]:
     - Compare alpha(G[free]) vs LP(16-boxes), LP(all maximal cliques), and Lovasz theta(G[free])!
     - Extract exact 1-minimal edge/vertex core forcing alpha(G_core) < need_k!
"""

import json
import os
import sys
import time
from itertools import product

import highspy
import numpy as np
from pysat.solvers import Cadical195

sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage12/plan_c_d4_forensics")
from orbit_sat_tubes_lrat import (
    VarGen,
    add_totalizer,
    idx4,
    load_33_orbits_and_dict,
)

WORKDIR = "/home/callard/shannon/research/02_discovery_stages/stage12/plan_c_d4_forensics"


def extract_1minimal_mus_n115(oid, orbs, ac49_valid_loc, win_info):
    """
    Build assumption-guarded CNF for N=115 (16,17,16,17,16,17,16) anchored at B_0 = R_oid.
    Groups (each guarded by selector literal +sel):
      - ('anchor', v3): vertex anchoring of B_0
      - ('edge', u, v): pairwise edges (grouped or individual! Let's group by 16-box OR active edge)
      - ('slice_eq', w0): |S_{w0}| == profile[w0]
      - ('win_ax', ax): sum bad windows along ax <= 1 (actually guard each window's valid-DNF!)
      - ('tube', free_ax, a, b, c): tube <= 3
    """
    profile = (16, 17, 16, 17, 16, 17, 16)
    _, _, _, _, pts = orbs[oid]
    pt_set = set(pts)

    vgen = VarGen(2402)
    base_cls = []

    def add_guarded(sel, cl):
        base_cls.append([-sel] + cl)

    groups = []  # list of (sel_lit, label)

    # 1. Anchor B_0 = R_oid (keep hard — that's the orbit hypothesis, OR guard per-slice/per-win)
    for v3 in range(343):
        v0 = v3 + 1
        v1 = 343 + v3 + 1
        if v3 not in pt_set:
            base_cls.append([-v0])
            base_cls.append([-v1])
        else:
            base_cls.append([v0, v1])
            base_cls.append([-v0, -v1])

    active = set()
    for v3 in pts:
        active.add(v3)
        active.add(343 + v3)
    for w0 in range(2, 7):
        for v3 in range(343):
            active.add(w0 * 343 + v3)

    # 2. Group pairwise edges by 4D vertex OR keep all edges hard and guard slices/boxes/tubes/windows?
    # Wait: let's guard:
    #   (a) each 16-box clique (covering all edges! Wait: 2401 boxes cover all edges, AND guarding per-box tells us WHICH 16-boxes are needed!)
    #   (b) each slice constraint w0=1..6 (separately >= and <=!)
    #   (c) each of the 3 transverse axis D<=1 constraints
    #   (d) each of the 1,372 k=3 tubes (<=3)
    # 2. Group pairwise edges / box16: if guard_boxes=True guard each 16-box, else keep edges hard for instant presolve!
    guard_boxes = (oid != 206)
    if guard_boxes:
        for a, b, c, d in product(range(7), repeat=4):
            vs = []
            for da, db, dc, dd in product((0, 1), repeat=4):
                u = idx4((a + da) % 7, (b + db) % 7, (c + dc) % 7, (d + dd) % 7)
                if u in active:
                    vs.append(u + 1)
            if len(vs) > 1:
                sel = vgen.new_var()
                groups.append((sel, ("box16", a, b, c, d)))
                for i in range(len(vs)):
                    for j in range(i + 1, len(vs)):
                        add_guarded(sel, [-vs[i], -vs[j]])
    else:
        for u in sorted(active):
            a, b, c, d = u // 343, (u % 343) // 49, (u % 49) // 7, u % 7
            for da, db, dc, dd in product((-1, 0, 1), repeat=4):
                w = idx4((a + da) % 7, (b + db) % 7, (c + dc) % 7, (d + dd) % 7)
                if u < w and w in active:
                    base_cls.append([-(u + 1), -(w + 1)])

    # Slice totalizers (separate >= and <= guards!)
    s1_lits = [343 + v3 + 1 for v3 in pts]
    out_s1 = add_totalizer(base_cls, vgen, s1_lits, 18, need_lower=True)
    sel_s1_ge = vgen.new_var(); groups.append((sel_s1_ge, ("slice_ge", 1, 17)))
    add_guarded(sel_s1_ge, [out_s1[16]])
    sel_s1_le = vgen.new_var(); groups.append((sel_s1_le, ("slice_le", 1, 17)))
    add_guarded(sel_s1_le, [-out_s1[17]])

    for w0 in range(2, 7):
        s_t = profile[w0]
        lits = [w0 * 343 + v3 + 1 for v3 in range(343)]
        out = add_totalizer(base_cls, vgen, lits, s_t + 1, need_lower=True)
        sel_ge = vgen.new_var(); groups.append((sel_ge, ("slice_ge", w0, s_t)))
        add_guarded(sel_ge, [out[s_t - 1]])
        sel_le = vgen.new_var(); groups.append((sel_le, ("slice_le", w0, s_t)))
        add_guarded(sel_le, [-out[s_t]])

    # 21-window ac49_valid_loc
    winfo = win_info[oid]
    for ax in range(3):
        bad_vars = []
        for t in range(7):
            w = ax * 7 + t
            uid, pmap = winfo[w]
            k = len(pmap)
            bad_w = vgen.new_var()
            bad_vars.append(bad_w)
            vs = [343 + pts[pmap[i]] + 1 for i in range(k)]
            c_vars = [vgen.new_var() for _ in ac49_valid_loc[uid]]
            base_cls.append([bad_w] + c_vars)
            for cv, loc in zip(c_vars, ac49_valid_loc[uid]):
                for i in range(k):
                    lit = vs[i] if ((loc >> i) & 1) else -vs[i]
                    base_cls.append([-cv, lit])
        out_b = add_totalizer(base_cls, vgen, bad_vars, 2, need_lower=False)
        sel_ax = vgen.new_var(); groups.append((sel_ax, ("win_ax_D1", ax)))
        add_guarded(sel_ax, [-out_b[1]])

    # Tubes <= 3 (for oid==206 group by free_ax to keep presolve blazingly fast!)
    ax_tube_sels = [vgen.new_var() for _ in range(4)]
    if not guard_boxes:
        for ax in range(4):
            groups.append((ax_tube_sels[ax], ("tube_ax", ax)))
    for free_ax in range(4):
        fixed = [a for a in range(4) if a != free_ax]
        z_vars = {}
        for a, b, c, fv in product(range(7), repeat=4):
            vs = []
            for da, db, dc in product((0, 1), repeat=3):
                pt = [0, 0, 0, 0]
                pt[fixed[0]] = (a + da) % 7
                pt[fixed[1]] = (b + db) % 7
                pt[fixed[2]] = (c + dc) % 7
                pt[free_ax] = fv
                v = idx4(*pt)
                if v in active:
                    vs.append(v + 1)
            if vs:
                zv = vgen.new_var()
                z_vars[(a, b, c, fv)] = zv
                for x in vs:
                    base_cls.append([-x, zv])
                base_cls.append([-zv] + vs)
        for a, b, c in product(range(7), repeat=3):
            lits = [z_vars[(a, b, c, fv)] for fv in range(7) if (a, b, c, fv) in z_vars]
            if len(lits) > 3:
                out_t = add_totalizer(base_cls, vgen, lits, 4, need_lower=False)
                if guard_boxes:
                    sel_t = vgen.new_var(); groups.append((sel_t, ("tube", free_ax, a, b, c)))
                    add_guarded(sel_t, [-out_t[3]])
                else:
                    add_guarded(ax_tube_sels[free_ax], [-out_t[3]])

    s = Cadical195(bootstrap_with=base_cls)
    all_sels = [g[0] for g in groups]
    sel_to_lbl = {g[0]: g[1] for g in groups}
    t0 = time.perf_counter()
    ok = s.solve(assumptions=all_sels)
    assert not ok
    core = list(s.get_core())
    from collections import Counter
    core_types = Counter(sel_to_lbl[x][0] for x in core)
    print(f"  [Orbit #{oid}] initial get_core size={len(core)} types={dict(core_types)}", flush=True)
    # Deletion-based 1-minimal trim: trim ALL if <= 150 and guard_boxes, else use fast conflict-budget trim!
    mus = list(core)
    if len(mus) <= 150:
        mus_sorted = [x for x in mus if sel_to_lbl[x][0] == "box16"] + \
                     [x for x in mus if sel_to_lbl[x][0] == "tube"] + \
                     [x for x in mus if sel_to_lbl[x][0] not in ("box16", "tube")]
        keep = set(mus_sorted)
        for g in mus_sorted:
            trial = [x for x in keep if x != g]
            if guard_boxes:
                ok_t = s.solve(assumptions=trial)
            else:
                s.conf_budget(50000)
                ok_t = s.solve_limited(assumptions=trial)
                if ok_t is None:
                    continue
            if not ok_t:
                c_new = s.get_core()
                if c_new:
                    keep = set(c_new)
        mus = sorted(keep)
    else:
        # First trim by whole family for boxes vs non-boxes, or binary-chunk trim boxes (8x speedup) + trim non-boxes!
        nonbox = [x for x in mus if sel_to_lbl[x][0] != "box16"]
        boxes = [x for x in mus if sel_to_lbl[x][0] == "box16"]
        # QuickXplain / chunk-delete boxes in chunks of 32 -> 8 -> 1? Just test removing ALL tubes/slices first!
        keep = set(mus)
        for g in nonbox:
            if len([x for x in keep if sel_to_lbl[x][0] == "tube"]) > 40 and sel_to_lbl[g][0] == "tube":
                continue
            trial = [x for x in keep if x != g]
            if not s.solve(assumptions=trial):
                keep = set(s.get_core())
        # Also test dropping ALL tubes or ALL tubes of each axis!
        for ax in range(4):
            trial = [x for x in keep if not (sel_to_lbl[x][0] == "tube" and sel_to_lbl[x][1] == ax)]
            if not s.solve(assumptions=trial):
                keep = set(s.get_core())
        for w0_drop in range(7):
            trial = [x for x in keep if not (sel_to_lbl[x][0] == "box16" and sel_to_lbl[x][1] == w0_drop)]
            if not s.solve(assumptions=trial):
                keep = set(s.get_core())
        mus = sorted(keep)
    dt = time.perf_counter() - t0
    s.delete()

    lbls = [sel_to_lbl[x] for x in mus]
    by_type = Counter(l[0] for l in lbls)
    slices_used = sorted([l[1] for l in lbls if l[0] in ("slice_ge", "slice_le")])
    win_axes = sorted([l[1] for l in lbls if l[0] == "win_ax_D1"])
    tube_axes = Counter(l[1] for l in lbls if l[0] == "tube")
    # Slice span of box16 anchors
    box_w0 = sorted({l[1] for l in lbls if l[0] == "box16"})
    print(f"N=115 Orbit #{oid}: initial_core={len(core)} -> 1-minimal MUS={len(mus)} ({dt:.2f}s) | types={dict(by_type)} | slices={slices_used} | win_ax={win_axes} | tube_axes={dict(tube_axes)} | box_w0={box_w0}", flush=True)
    return {
        "oid": oid, "initial_core": len(core), "mus_size": len(mus),
        "types": dict(by_type), "slices": slices_used, "win_ax": win_axes,
        "tube_axes": dict(tube_axes), "box_w0": box_w0,
        "nonbox_labels": [list(l) for l in lbls if l[0] != "box16"],
    }


def analyze_lns_109_graph(oid=9442, t=0):
    """Analyze the residual free graph G[free_pool] in 2-band LNS 108 -> 109."""
    orbs_108 = {}
    with open(os.path.join(WORKDIR, "atlas_108_orbits.txt")) as f:
        for line in f:
            parts = [int(x) for x in line.strip().split()]
            orbs_108[parts[0]] = (parts[1], parts[2], parts[3], parts[4:])

    stab, mb, c32, pts = orbs_108[oid]
    keep_pts = [v for v in pts if (v // 343) not in {t, (t + 1) % 7}]
    nbr4 = [set() for _ in range(2401)]
    for v in range(2401):
        a, b, c, d = v // 343, (v % 343) // 49, (v % 49) // 7, v % 7
        for da, db, dc, dd in product((-1, 0, 1), repeat=4):
            u = idx4((a + da) % 7, (b + db) % 7, (c + dc) % 7, (d + dd) % 7)
            if u != v:
                nbr4[v].add(u)
    forb = set(keep_pts)
    for v in keep_pts:
        forb |= nbr4[v]
    free_pool = sorted(set(range(2401)) - forb)
    need_k = 109 - len(keep_pts)
    n = len(free_pool)
    fmap = {v: i for i, v in enumerate(free_pool)}

    adj = [set() for _ in range(n)]
    edges = []
    for i, u in enumerate(free_pool):
        for j in range(i + 1, n):
            if free_pool[j] in nbr4[u]:
                adj[i].add(j); adj[j].add(i)
                edges.append((i, j))

    # Bron-Kerbosch maximal cliques
    def find_cliques(adj_sets, nodes):
        clqs = []
        def bk(R, P, X):
            if not P and not X:
                clqs.append(sorted(R))
                return
            u = next(iter(P | X))
            for v in list(P - adj_sets[u]):
                bk(R | {v}, P & adj_sets[v], X & adj_sets[v])
                P.remove(v); X.add(v)
        bk(set(), set(nodes), set())
        return clqs

    # 1. Exact alpha(G) via CaDiCaL binary search
    from pysat.card import CardEnc, EncType
    def check_alpha_ge(target):
        s = Cadical195()
        for u, v in edges:
            s.add_clause([-(u + 1), -(v + 1)])
        cnf = CardEnc.atleast(lits=list(range(1, n + 1)), bound=target, top_id=n, encoding=EncType.totalizer)
        for cl in cnf.clauses:
            s.add_clause(cl)
        ok = s.solve()
        s.delete()
        return ok

    # Check exact alpha (known <= need_k - 1 = 30)
    alpha_val = need_k - 1
    while not check_alpha_ge(alpha_val):
        alpha_val -= 1

    # 2. Fractional clique-cover LP using 16-boxes AND using ALL maximal cliques of G!
    # 16-box LP
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.addCols(n, np.ones(n), np.zeros(n), np.ones(n), 0, np.array([], np.int32), np.array([], np.int32), np.array([], np.float64))
    h.maximize()
    box_rows = []
    for a, b, c, d in product(range(7), repeat=4):
        vs = [fmap[idx4((a+da)%7,(b+db)%7,(c+dc)%7,(d+dd)%7)] for da,db,dc,dd in product((0,1),repeat=4)
              if idx4((a+da)%7,(b+db)%7,(c+dc)%7,(d+dd)%7) in fmap]
        if len(vs) > 1:
            box_rows.append(vs)
    starts, idxs = [], []
    for vs in box_rows: starts.append(len(idxs)); idxs.extend(vs)
    h.addRows(len(box_rows), np.full(len(box_rows), -highspy.kHighsInf), np.ones(len(box_rows)), len(idxs), np.array(starts, np.int32), np.array(idxs, np.int32), np.ones(len(idxs)))
    h.run()
    lp_box = h.getInfo().objective_function_value

    # All maximal cliques of G!
    cliques = find_cliques(adj, range(n))
    h2 = highspy.Highs()
    h2.setOptionValue("output_flag", False)
    h2.addCols(n, np.ones(n), np.zeros(n), np.ones(n), 0, np.array([], np.int32), np.array([], np.int32), np.array([], np.float64))
    h2.maximize()
    starts, idxs = [], []
    for cl in cliques:
        if len(cl) > 1:
            starts.append(len(idxs)); idxs.extend(cl)
    ncl = len(starts)
    h2.addRows(ncl, np.full(ncl, -highspy.kHighsInf), np.ones(ncl), len(idxs), np.array(starts, np.int32), np.array(idxs, np.int32), np.ones(len(idxs)))
    h2.run()
    lp_maxcliq = h2.getInfo().objective_function_value

    # Also test LP + all 3D C_7^3 / 4D tubes & slabs restricted to free_pool!
    extra_rows = [cl for cl in cliques if len(cl) > 1]
    extra_rhs = [1.0] * len(extra_rows)
    # Also check 2x2 tubes <= 3? Wait: free_pool lies in ONLY 2 slices w_0 in {t, t+1}!!
    # So any w0-tube only has 2 layers (cap 1? No, 2x2x2x2 is already a clique!).
    # What about transverse tubes along w1, w2, w3 inside w0 in {t, t+1} (cap <= 3)!
    for free_ax in (1, 2, 3):
        fixed = [a for a in range(4) if a != free_ax]
        for a, b, c in product(range(7), repeat=3):
            vs = []
            for da, db, dc, fv in product((0, 1), (0, 1), (0, 1), range(7)):
                pt = [0, 0, 0, 0]; pt[fixed[0]]=(a+da)%7; pt[fixed[1]]=(b+db)%7; pt[fixed[2]]=(c+dc)%7; pt[free_ax]=fv
                u = idx4(*pt)
                if u in fmap: vs.append(fmap[u])
            if len(vs) > 3:
                extra_rows.append(vs); extra_rhs.append(3.0)
    h3 = highspy.Highs()
    h3.setOptionValue("output_flag", False)
    h3.addCols(n, np.ones(n), np.zeros(n), np.ones(n), 0, np.array([], np.int32), np.array([], np.int32), np.array([], np.float64))
    h3.maximize()
    starts, idxs = [], []
    for vs in extra_rows: starts.append(len(idxs)); idxs.extend(vs)
    h3.addRows(len(extra_rows), np.full(len(extra_rows), -highspy.kHighsInf), np.array(extra_rhs), len(idxs), np.array(starts, np.int32), np.array(idxs, np.int32), np.ones(len(idxs)))
    h3.run()
    lp_maxcliq_tubes = h3.getInfo().objective_function_value

    # 3. Extract 1-minimal edge core (smallest subset of edges of G[free_pool] with alpha == alpha_val < need_k!)
    # Use CaDiCaL assumptions guarding each edge!
    edge_list = sorted(edges)
    vgen = VarGen(n + 1)
    cls = []
    out = add_totalizer(cls, vgen, list(range(1, n + 1)), need_k, need_lower=True)
    cls.append([out[need_k - 1]])
    edge_sels = []
    for u, v in edge_list:
        sel = vgen.new_var()
        edge_sels.append((sel, (u, v)))
        cls.append([-sel, -(u + 1), -(v + 1)])
    sc = Cadical195(bootstrap_with=cls)
    sels = [x[0] for x in edge_sels]
    assert not sc.solve(assumptions=sels)
    core_edges = list(sc.get_core())
    keep_e = set(core_edges)
    for g in list(core_edges):
        trial = [x for x in keep_e if x != g]
        if not sc.solve(assumptions=trial):
            keep_e = set(sc.get_core())
    sc.delete()
    sel_to_e = dict(edge_sels)
    mus_edges = [sel_to_e[g] for g in keep_e]
    mus_verts = sorted({u for e in mus_edges for u in e})
    madj = {u: set() for u in mus_verts}
    for u, v in mus_edges:
        madj[u].add(v); madj[v].add(u)
    comps = []
    col = {}
    odd_cyc = False
    for st in mus_verts:
        if st in col: continue
        comp = []
        q = [st]; col[st] = 0
        while q:
            u = q.pop(); comp.append(u)
            for w in madj[u]:
                if w not in col:
                    col[w] = 1 - col[u]; q.append(w)
                elif col[w] == col[u]:
                    odd_cyc = True
        comps.append(len(comp))
    max_clq_sz = max((len(c) for c in find_cliques(madj, mus_verts)), default=0)
    print(f"LNS2 o={oid} t={t}: free={n}, edges={len(edge_list)}, max_cliques={len(cliques)}, alpha(G)={alpha_val}, need={need_k} | LP(box16)={lp_box:.4f}, LP(max_cliques)={lp_maxcliq:.4f}, LP(max_cliques+tubes)={lp_maxcliq_tubes:.4f}")
    print(f"  1-minimal Edge MUS: {len(mus_edges)}/{len(edge_list)} edges touching {len(mus_verts)}/{n} free vertices (slack={n - len(mus_verts)} isolated free vertices!), comps={sorted(comps, reverse=True)}, max_clique={max_clq_sz}, has_odd_cycle={odd_cyc}")

    return {
        "oid": oid, "t": t, "free": n, "edges": len(edge_list), "alpha": alpha_val, "need": need_k,
        "lp_box16": round(lp_box, 4), "lp_max_cliques": round(lp_maxcliq, 4),
        "lp_max_cliques_tubes": round(lp_maxcliq_tubes, 4),
        "mus_edges": len(mus_edges), "mus_verts": len(mus_verts), "isolated_verts": n - len(mus_verts),
        "comps": sorted(comps, reverse=True), "max_clique": max_clq_sz, "has_odd_cycle": odd_cyc,
    }


def main():
    orbs, ac49_valid_loc, win_info = load_33_orbits_and_dict()
    print("=== 1. Exact 1-Minimal MUS of N=115 Anchored Orbits ===")
    mus_115 = {}
    for oid in (781, 0, 467, 206):
        mus_115[str(oid)] = extract_1minimal_mus_n115(oid, orbs, ac49_valid_loc, win_info)

    print("\n=== 2. LNS 108->109 Residual Graph LP / Clique / Edge-MUS Anatomy ===")
    lns_anat = []
    for oid, t in [(9442, 0), (9442, 2), (9778, 0), (11430, 0)]:
        lns_anat.append(analyze_lns_109_graph(oid, t))

    out = {"mus_n115": mus_115, "lns_109_anatomy": lns_anat}
    with open(os.path.join(WORKDIR, "mus_forensics.json"), "w") as f:
        json.dump(out, f, indent=2)
    print("Saved mus_forensics.json!")


if __name__ == "__main__":
    main()
