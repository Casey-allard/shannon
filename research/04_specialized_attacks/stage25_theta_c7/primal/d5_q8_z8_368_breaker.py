#!/usr/bin/env python3
"""
Cycle 4 Strike B2-ii: Exact Attack on Stage 21's Last 4 Open Order-8 Symmetry Classes
for M = 368 = 46 x 8 in C_7^5:
  - cls 147 (Q_8, 1,925 indep orbits)  [x_4 fixed!]
  - cls 151 (Z_8, 1,911 indep orbits)  [x_4 fixed!]
  - cls 150 (Q_8, 1,957 indep orbits)  [x_4 -> +-x_4!]
  - cls 152 (Z_8, 1,951 indep orbits)  [x_4 -> +-x_4!]

Key Theoretical Discovery (5-line exact proof for cls 147 & 151):
  Because cls 147 and cls 151 fix x_4, every adjacent pair S_t u S_{t+1} is a G-invariant
  independent set in C_7^4. Since alpha(C_7^4) = 108 and all non-origin independent orbits
  in C_7^4 have size 8, alpha(C_7^4 / G) <= 105, forcing
      alpha(C_7^5 / G) <= floor(7 * 105 / 2) = 367  ==>  <= 363 (mod 8)!
  We compute exact alpha(C_7^4 / G) for cls 147 & 151 (and order-4 index-2 subgroups H
  for cls 150 & 152!) AND run exact CP-SAT + Clique-Cover + 2-Layer LNS on cls 150 & 152
  (and 147 & 151) using 12 CPU threads (CUDA_VISIBLE_DEVICES="")!
"""
import itertools, json, sys, time
import multiprocessing as mp
import numpy as np
from ortools.sat.python import cp_model

PRIMAL_DIR = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal"
N5 = 7 ** 5
N4 = 7 ** 4
POW7_5 = np.array([7**4, 7**3, 7**2, 7, 1], dtype=np.int64)
POW7_4 = np.array([7**3, 7**2, 7, 1], dtype=np.int64)
OFFS5 = np.array(list(itertools.product((-1, 0, 1), repeat=5)), dtype=np.int8)
OFFS4 = np.array(list(itertools.product((-1, 0, 1), repeat=4)), dtype=np.int8)

CLASSES = [
    (147, "Q_8", [((1, 0, 3, 2, 4), (-1, 1, -1, 1, 1)), ((2, 3, 0, 1, 4), (1, -1, -1, 1, 1))]),
    (150, "Q_8", [((1, 0, 3, 2, 4), (-1, 1, -1, 1, 1)), ((2, 3, 0, 1, 4), (1, -1, -1, 1, -1))]),
    (151, "Z_8", [((2, 3, 1, 0, 4), (1, 1, -1, 1, 1))]),
    (152, "Z_8", [((2, 3, 1, 0, 4), (1, 1, -1, 1, -1))]),
]


def apply_b5(elem, v):
    perm, signs = elem
    return tuple((signs[i] * v[perm[i]]) % 7 for i in range(5))


def compose_b5(e1, e2):
    p1, s1 = e1
    p2, s2 = e2
    p = tuple(p2[p1[i]] for i in range(5))
    s = tuple(s1[i] * s2[p1[i]] for i in range(5))
    return (p, s)


def gen_group(gens):
    ident = ((0, 1, 2, 3, 4), (1, 1, 1, 1, 1))
    grp = {ident}
    fr = [ident]
    while fr:
        cur = fr.pop()
        for g in gens:
            nxt = compose_b5(g, cur)
            if nxt not in grp:
                grp.add(nxt)
                fr.append(nxt)
    return sorted(grp)


def c7_adj(u, v):
    if u == v:
        return False
    for a, b in zip(u, v):
        d = abs(a - b)
        if min(d, 7 - d) > 1:
            return False
    return True


def build_quotient_graph(cid, iso, gens):
    """Build exact weighted quotient graph of C_7^5 / G and exact 4D subgroup quotient C_7^4 / H."""
    grp = gen_group(gens)
    assert len(grp) == 8

    # Subgroup H fixing coordinate 4 (x_4 -> +x_4)
    H = [g for g in grp if g[0][4] == 4 and g[1][4] == 1]

    # Build exact 4D quotient C_7^4 / H
    seen4 = set()
    orbs4 = []
    for v4 in itertools.product(range(7), repeat=4):
        if v4 in seen4:
            continue
        orb = sorted({apply_b5(g, v4 + (0,))[:4] for g in H})
        for u in orb:
            seen4.add(u)
        ok = True
        for i in range(len(orb)):
            for j in range(i + 1, len(orb)):
                if c7_adj(orb[i], orb[j]):
                    ok = False
                    break
            if not ok:
                break
        if ok:
            orbs4.append(orb)

    # Adjacency on orbs4 (exact via bitsets/grid!)
    m4 = len(orbs4)
    v4_to_o4 = np.full(N4, -1, dtype=np.int32)
    for oi, orb in enumerate(orbs4):
        for u in orb:
            vid = int(u[0] * 343 + u[1] * 49 + u[2] * 7 + u[3])
            v4_to_o4[vid] = oi
    adj4 = np.zeros((m4, m4), dtype=np.bool_)
    for oi, orb in enumerate(orbs4):
        # By H-symmetry, only need closed neighborhood of ONE representative orb[0]!
        u = np.array(orb[0], dtype=np.int8)
        nb = ((u[None, :] + OFFS4) % 7).astype(np.int64)
        nb_ids = (nb * POW7_4[None, :]).sum(axis=1)
        hit = v4_to_o4[nb_ids]
        for oj in hit:
            if oj >= 0 and oj != oi:
                adj4[oi, oj] = True
                adj4[oj, oi] = True

    # Build exact 5D quotient C_7^5 / G
    seen5 = set()
    orbs5 = []
    for v5 in itertools.product(range(7), repeat=5):
        if v5 in seen5:
            continue
        orb = sorted({apply_b5(g, v5) for g in grp})
        for u in orb:
            seen5.add(u)
        ok = True
        for i in range(len(orb)):
            for j in range(i + 1, len(orb)):
                if c7_adj(orb[i], orb[j]):
                    ok = False
                    break
            if not ok:
                break
        if ok:
            orbs5.append(orb)

    m5 = len(orbs5)
    v5_to_o5 = np.full(N5, -1, dtype=np.int32)
    for oi, orb in enumerate(orbs5):
        for u in orb:
            vid = int(u[0] * 2401 + u[1] * 343 + u[2] * 49 + u[3] * 7 + u[4])
            v5_to_o5[vid] = oi
    adj5 = np.zeros((m5, m5), dtype=np.bool_)
    for oi, orb in enumerate(orbs5):
        u = np.array(orb[0], dtype=np.int8)
        nb = ((u[None, :] + OFFS5) % 7).astype(np.int64)
        nb_ids = (nb * POW7_5[None, :]).sum(axis=1)
        hit = v5_to_o5[nb_ids]
        for oj in hit:
            if oj >= 0 and oj != oi:
                adj5[oi, oj] = True
                adj5[oj, oi] = True

    w4 = [len(o) for o in orbs4]
    w5 = [len(o) for o in orbs5]
    # Layer index for each 5D orbit (min(x4, 7-x4) if x4 flips, else x4)
    layer5 = [min(o[0][4], (7 - o[0][4]) % 7) if len(H) == 4 else o[0][4] for o in orbs5]
    return {
        "cid": cid, "iso": iso, "len_H": len(H),
        "m4": m4, "w4": w4, "adj4": adj4, "orbs4": orbs4,
        "m5": m5, "w5": w5, "adj5": adj5, "orbs5": orbs5, "layer5": layer5,
    }


def greedy_clique_cover(adj):
    m = adj.shape[0]
    deg = adj.sum(axis=1)
    order = np.argsort(-deg)
    covered = np.zeros((m, m), dtype=np.bool_)
    cliques = []
    for u in order:
        nbrs = np.flatnonzero(adj[u] & (~covered[u]))
        while len(nbrs) > 0:
            clq = [int(u)]
            for v in nbrs:
                if all(adj[v, w] for w in clq):
                    clq.append(int(v))
            cliques.append(clq)
            for a in clq:
                for b in clq:
                    covered[a, b] = True
            nbrs = np.flatnonzero(adj[u] & (~covered[u]))
    return cliques


def solve_mwis_exact(adj, weights, time_limit=30.0, num_workers=1, target_lb=None):
    m = len(weights)
    cliques = greedy_clique_cover(adj)
    model = cp_model.CpModel()
    x = [model.NewBoolVar(f"x{i}") for i in range(m)]
    for clq in cliques:
        if len(clq) == 2:
            model.AddBoolOr([x[clq[0]].Not(), x[clq[1]].Not()])
        else:
            model.AddAtMostOne([x[i] for i in clq])
    tot = sum(weights[i] * x[i] for i in range(m))
    if target_lb is not None:
        model.Add(tot >= target_lb)
    model.Maximize(tot)
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit
    solver.parameters.num_search_workers = num_workers
    st = solver.Solve(model)
    best_obj = int(round(solver.ObjectiveValue())) if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else -1
    best_ub = int(math.floor(solver.BestObjectiveBound() + 1e-6)) if st != cp_model.INFEASIBLE else (target_lb - 1 if target_lb else 0)
    chosen = [i for i in range(m) if solver.Value(x[i]) == 1] if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else []
    st_name = solver.StatusName(st)
    return st_name, best_obj, best_ub, chosen, len(cliques)


import math


def worker_class(args):
    cid, iso, gens, t_exact, t_lns, seed = args
    t0 = time.time()
    q = build_quotient_graph(cid, iso, gens)
    # Step 1: Exact 4D subgroup bound alpha(C_7^4 / H)!
    st4, a4, ub4, _, nc4 = solve_mwis_exact(q["adj4"], q["w4"], time_limit=20.0, num_workers=1)
    # 7-layer adjacent-pair analytic ceiling: floor(3.5 * a4) when exact!
    pair_ub5 = (7 * ub4) // 2
    print(
        f"  [{time.time()-t0:4.1f}s] cls {cid} ({iso}, |H|={q['len_H']}): "
        f"4D quotient m4={q['m4']} (clq={nc4}) -> alpha(C_7^4/H)={a4} (ub={ub4}, {st4}) => 7/2 ceiling={pair_ub5} | "
        f"5D quotient m5={q['m5']}",
        flush=True,
    )

    # Step 2: Check EXACT 5D feasibility of >= 368 (OR exact MWIS optimization on full 5D quotient!)
    st5, obj5, ub5, ch5, nc5 = solve_mwis_exact(q["adj5"], q["w5"], time_limit=t_exact, num_workers=1)
    print(
        f"  [{time.time()-t0:4.1f}s] cls {cid} ({iso}) FULL-5D CP-SAT ({t_exact:.0f}s): "
        f"status={st5} best={obj5} ub={ub5} (clq={nc5})",
        flush=True,
    )

    # Step 3: If not OPT/INFEAS and pair_ub5 >= 368, run Layer-Window + Neighborhood LNS on 5D quotient!
    best_obj = obj5
    best_ch = list(ch5)
    lns_iters = 0
    if st5 != "OPTIMAL" and pair_ub5 >= 368 and t_lns > 0:
        rng = np.random.default_rng(seed)
        adj5 = q["adj5"]
        w5 = np.array(q["w5"], dtype=np.int32)
        m5 = q["m5"]
        layer5 = np.array(q["layer5"], dtype=np.int32)
        in_S = np.zeros(m5, dtype=np.bool_)
        for i in best_ch:
            in_S[i] = True
        t_l0 = time.time()
        pen = np.zeros(m5, dtype=np.int16)
        while time.time() - t_l0 < t_lns:
            lns_iters += 1
            S_idx = np.flatnonzero(in_S)
            if len(S_idx) == 0:
                break
            # Drop 2 adjacent x_4 layers OR ~22-35 orbits!
            if rng.random() < 0.5:
                uL = sorted(set(layer5))
                pick = set(rng.choice(uL, size=min(2, len(uL)), replace=False).tolist())
                drop = np.array([i for i in S_idx if layer5[i] in pick], dtype=np.int32)
            else:
                kd = int(rng.integers(max(8, len(S_idx) // 3), max(12, int(len(S_idx) * 0.65))))
                drop = rng.choice(S_idx, size=min(kd, len(S_idx)), replace=False)
            if len(drop) < 4:
                continue
            in_S[drop] = False
            kept = np.flatnonzero(in_S)
            kept_w = int(w5[kept].sum())
            # Find all free orbits U not adjacent to kept!
            if len(kept) > 0:
                blocked = adj5[kept].any(axis=0)
                blocked[kept] = True
                U = np.flatnonzero(~blocked)
            else:
                U = np.arange(m5, dtype=np.int32)
            if len(U) > 520:
                dset = set(int(z) for z in drop)
                must = np.array([int(u) for u in U if int(u) in dset], dtype=np.int32)
                ext = np.array([int(u) for u in U if int(u) not in dset], dtype=np.int32)
                ext = rng.choice(ext, size=max(10, 520 - len(must)), replace=False)
                U = np.concatenate([must, ext])
            sub_adj = adj5[np.ix_(U, U)]
            clq = greedy_clique_cover(sub_adj)
            mdl = cp_model.CpModel()
            xv = [mdl.NewBoolVar(f"x{i}") for i in range(len(U))]
            for c in clq:
                if len(c) == 2:
                    mdl.AddBoolOr([xv[c[0]].Not(), xv[c[1]].Not()])
                else:
                    mdl.AddAtMostOne([xv[i] for i in c])
            dset = set(int(z) for z in drop)
            drop_w = int(w5[drop].sum())
            mdl.Add(sum(int(w5[U[i]]) * xv[i] for i in range(len(U))) >= drop_w)
            mdl.Maximize(sum((int(w5[U[i]]) * 1000 + (0 if int(U[i]) in dset else 15) - min(12, int(pen[U[i]]))) * xv[i] for i in range(len(U))))
            sv = cp_model.CpSolver()
            sv.parameters.max_time_in_seconds = 1.2
            sv.parameters.num_search_workers = 1
            st_l = sv.Solve(mdl)
            if st_l in (cp_model.OPTIMAL, cp_model.FEASIBLE):
                ch_u = [int(U[i]) for i in range(len(U)) if sv.Value(xv[i]) == 1]
                for u in ch_u:
                    in_S[u] = True
                    pen[u] += 1
                cur_w = int(w5[in_S].sum())
                if cur_w > best_obj:
                    best_obj = cur_w
                    best_ch = np.flatnonzero(in_S).tolist()
                    print(f"  [{time.time()-t0:4.1f}s] cls {cid} LNS NEW BEST |S|={best_obj} (it={lns_iters})", flush=True)
                    if best_obj >= 368:
                        print(f"  !!! WORLD RECORD M={best_obj} >= 368 IN cls {cid} ({iso}) !!!", flush=True)
                        break
            else:
                in_S[drop] = True
            if lns_iters % 30 == 0:
                pen >>= 1

    # Verify independent set in C_7^5 explicitly!
    verts = [list(v) for oi in best_ch for v in q["orbs5"][oi]]
    if verts:
        arr = np.array(verts, dtype=np.int16)
        d = np.abs(arr[:, None, :] - arr[None, :, :])
        d = np.minimum(d, 7 - d)
        mx = d.max(axis=2)
        np.fill_diagonal(mx, 9)
        assert int(mx.min()) >= 2, f"INVALID IS in cls {cid}!"
    if best_obj > 0:
        assert len(verts) == best_obj

    return {
        "cid": cid, "iso": iso, "len_H": q["len_H"],
        "m4": q["m4"], "alpha_4d_H": a4, "ub_4d_H": ub4, "st_4d_H": st4,
        "analytic_7over2_ub5": pair_ub5,
        "m5": q["m5"], "cpsat_st5": st5, "cpsat_obj5": obj5, "cpsat_ub5": ub5,
        "best_5d_size": best_obj, "lns_iters": lns_iters,
        "breaks_368": bool(best_obj >= 368),
        "vertices": verts if best_obj >= 350 else [],
    }


def main():
    t_exact = float(sys.argv[1]) if len(sys.argv) > 1 else 45.0
    t_lns = float(sys.argv[2]) if len(sys.argv) > 2 else 40.0
    t0 = time.time()
    print(f"=== CYCLE 4 STRIKE B2-ii: ORDER-8 Q_8/Z_8 QUOTIENT STRIKE (cls 147,150,151,152) FOR M=368 ===", flush=True)

    # Run all 4 classes in parallel (plus 2 extra randomized LNS seeds on cls 150 & 152 -> 8 workers <= 12T!)
    jobs = [
        (147, "Q_8", CLASSES[0][2], t_exact, t_lns, 20268147),
        (150, "Q_8", CLASSES[1][2], t_exact, t_lns, 20268150),
        (151, "Z_8", CLASSES[2][2], t_exact, t_lns, 20268151),
        (152, "Z_8", CLASSES[3][2], t_exact, t_lns, 20268152),
        # Extra high-diversity LNS restarts on the two x_4-flipping classes (150, 152)!
        (150, "Q_8", CLASSES[1][2], 15.0, t_exact + t_lns - 15.0, 20269150),
        (152, "Z_8", CLASSES[3][2], 15.0, t_exact + t_lns - 15.0, 20269152),
        (150, "Q_8", CLASSES[1][2], 15.0, t_exact + t_lns - 15.0, 20270150),
        (152, "Z_8", CLASSES[3][2], 15.0, t_exact + t_lns - 15.0, 20270152),
    ]
    with mp.Pool(processes=8) as pool:
        results = pool.map(worker_class, jobs)

    print(f"\n=== STRIKE B2-ii Q_8/Z_8 RESULTS ({time.time()-t0:.1f}s) ===", flush=True)
    for r in results:
        print(
            f"  cls {r['cid']} ({r['iso']}, |H|={r['len_H']}): alpha(C_7^4/H)={r['alpha_4d_H']} (ub={r['ub_4d_H']}, {r['st_4d_H']}) "
            f"=> 7/2 ub={r['analytic_7over2_ub5']} | 5D CP-SAT={r['cpsat_obj5']}..{r['cpsat_ub5']} ({r['cpsat_st5']}) | "
            f"BEST={r['best_5d_size']} (LNS it={r['lns_iters']}) BRK368={r['breaks_368']}",
            flush=True,
        )

    out = {"elapsed_sec": time.time() - t0, "results": results}
    with open(f"{PRIMAL_DIR}/d5_q8_z8_368_out.json", "w") as f:
        json.dump(out, f)
    print(f"[Strike B2-ii] Saved -> {PRIMAL_DIR}/d5_q8_z8_368_out.json", flush=True)


if __name__ == "__main__":
    main()
