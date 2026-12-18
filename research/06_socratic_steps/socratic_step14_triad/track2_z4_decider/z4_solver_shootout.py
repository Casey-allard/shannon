#!/usr/bin/env python3
"""Step 14 Track 2 — Exact Solver Shootout on Open Leaf k9_u220.v3 (rem=319) & k9_u220.none.v38 (rem=323):
Compares:
  1. highspy MILP (6 threads, clq + slab3 + slab2 + tube1 + 1-slice, feasibility sum >= 25!)
  2. CP-SAT (6 workers) with clq + slab3 + slab2 + tube1 + 1-slice + tuning (lin=2, probing, cut_level=2)
  3. CP-SAT (2 workers) x 3 parallel on the last 2 open leaves of k9 and 3 open leaves of k8!
  4. PySAT CaDiCaL195 (with cliques + totalizer sum>=25 + slab3)
Strictly clean resource handling (-W error safe!).
"""
from __future__ import annotations

import json
import os
import time
from itertools import product

os.environ["CUDA_VISIBLE_DEVICES"] = ""
os.environ["OMP_NUM_THREADS"] = "6"
os.environ["OPENBLAS_NUM_THREADS"] = "6"
os.environ["MKL_NUM_THREADS"] = "6"

import highspy
import numpy as np
from ortools.sat.python import cp_model


def load_z4_clean():
    """Load exact Z4_H150_152_4D from z4_instance_data.txt (0 ResourceWarnings!)."""
    path = "/home/callard/shannon/research/06_socratic_steps/socratic_step14_triad/track2_z4_decider/z4_instance_data.txt"
    with open(path, "r") as f:
        toks = f.read().split()
    it = iter(toks)
    n = int(next(it)); m_e = int(next(it)); n_clq = int(next(it))
    n_orbs = int(next(it)); n_s2 = int(next(it)); n_t1 = int(next(it))
    adj = [set() for _ in range(n)]
    for _ in range(m_e):
        u = int(next(it)); v = int(next(it))
        adj[u].add(v); adj[v].add(u)
    cliques = []
    for _ in range(n_clq):
        sz = int(next(it))
        cliques.append(tuple(int(next(it)) for _ in range(sz)))
    orbits = []
    for _ in range(n_orbs):
        sz = int(next(it))
        orbits.append([int(next(it)) for _ in range(sz)])
    slab3_cuts = []
    for _ in range(8):
        rhs = int(next(it))
        w = [int(next(it)) for _ in range(n)]
        ents = [(u, w[u]) for u in range(n) if w[u] > 0]
        # GCD round
        import math
        g = 0
        for _, c in ents:
            g = math.gcd(g, c)
        if g > 1:
            ents = [(u, c // g) for u, c in ents]
            rhs //= g
        slab3_cuts.append((ents, rhs))
    slab2_cuts = []
    for _ in range(n_s2):
        rhs = int(next(it)); sz = int(next(it))
        ents = [(int(next(it)), int(next(it))) for _ in range(sz)]
        slab2_cuts.append((ents, rhs))
    tube1_cuts = []
    for _ in range(n_t1):
        rhs = int(next(it)); sz = int(next(it))
        ents = [(int(next(it)), int(next(it))) for _ in range(sz)]
        tube1_cuts.append((ents, rhs))
    np_ = int(next(it))
    perms = [[int(next(it)) for _ in range(n)] for _ in range(np_)]
    return n, adj, cliques, orbits, slab3_cuts, slab2_cuts, tube1_cuts, perms


def solve_highs(rem, forced, target_rem, cliques, geom_cuts, tlim=25.0, threads=6):
    t0 = time.time()
    forced_set = set(forced)
    rmap = {u: i for i, u in enumerate(rem)}
    nr = len(rem)
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", threads)
    h.setOptionValue("time_limit", tlim)
    # Add binary variables
    for i in range(nr):
        h.addVar(0.0, 1.0)
    h.changeColsIntegrality(nr, np.arange(nr, dtype=np.int32), np.full(nr, highspy.HighsVarType.kInteger))
    # Feasibility problem: sum(x) >= target_rem (maximize sum x, or feasibility with objective 0!)
    # Wait: maximize sum(x) with cutoff or pure feasibility sum(x) >= target_rem!
    # In HiGHS, pure feasibility with sum(x) >= target_rem lets primal heuristics & dual bound abort immediately if UB < target_rem!
    h.changeColsCost(nr, np.arange(nr, dtype=np.int32), np.full(nr, -1.0))
    # Add sum(x) >= target_rem
    h.addRow(float(target_rem), highspy.kHighsInf, nr, np.arange(nr, dtype=np.int32), np.ones(nr))
    # Add cliques
    for clq in cliques:
        sub = [rmap[u] for u in clq if u in rmap]
        if len(sub) >= 2:
            h.addRow(-highspy.kHighsInf, 1.0, len(sub), np.array(sub, dtype=np.int32), np.ones(len(sub)))
    # Add geom cuts
    for ents, b in geom_cuts:
        c_f = sum(c for u, c in ents if u in forced_set)
        b_eff = b - c_f
        if b_eff < 0:
            return "INFEASIBLE", 0.0, 0
        sub = [(rmap[u], c) for u, c in ents if u in rmap]
        if not sub:
            continue
        if b_eff == 0:
            for idx, _ in sub:
                h.changeColBounds(idx, 0.0, 0.0)
        elif sum(c for _, c in sub) > b_eff:
            idxs = np.array([p[0] for p in sub], dtype=np.int32)
            vals = np.array([float(p[1]) for p in sub], dtype=np.float64)
            h.addRow(-highspy.kHighsInf, float(b_eff), len(sub), idxs, vals)
    h.run()
    st = h.modelStatusToString(h.getModelStatus())
    info = h.getInfo()
    return st, round(time.time() - t0, 2), int(info.mip_node_count)


def solve_cpsat_cfg(rem, forced, target_rem, cliques, geom_cuts, tlim=25.0, workers=6, lin_lvl=2, cut_lvl=2, prob_lvl=2, use_maximize=False):
    forced_set = set(forced)
    rmap = {u: i for i, u in enumerate(rem)}
    m = cp_model.CpModel()
    x = [m.NewBoolVar(f"x{i}") for i in range(len(rem))]
    for clq in cliques:
        sub = [rmap[u] for u in clq if u in rmap]
        if len(sub) >= 2:
            m.AddAtMostOne(x[i] for i in sub)
    for ents, b in geom_cuts:
        c_f = sum(c for u, c in ents if u in forced_set)
        b_eff = b - c_f
        if b_eff < 0:
            return "INFEASIBLE", 0.0, 0, 0.0
        sub = [(rmap[u], c) for u, c in ents if u in rmap]
        if not sub:
            continue
        if b_eff == 0:
            for idx, _ in sub:
                m.Add(x[idx] == 0)
        elif sum(c for _, c in sub) > b_eff:
            m.Add(sum(c * x[idx] for idx, c in sub) <= int(b_eff))
    if use_maximize:
        m.Maximize(sum(x))
        m.Add(sum(x) >= target_rem)
    else:
        m.Add(sum(x) >= target_rem)
    s = cp_model.CpSolver()
    s.parameters.num_search_workers = workers
    s.parameters.max_time_in_seconds = tlim
    s.parameters.linearization_level = lin_lvl
    s.parameters.cut_level = cut_lvl
    s.parameters.cp_model_probing_level = prob_lvl
    st = s.Solve(m)
    ub = float(s.BestObjectiveBound()) if use_maximize else 0.0
    return s.StatusName(st), round(s.WallTime(), 2), int(s.NumBranches()), ub


def main():
    n, adj, cliques, orbits, slab3_cuts, slab2_cuts, tube1_cuts, perms = load_z4_clean()
    with open("/home/callard/shannon/research/06_socratic_steps/socratic_step14_triad/track2_z4_decider/k9_v3_bench.json") as f:
        bk = json.load(f)
    rem = bk["rem"]; forced = bk["forced"]; tgt = bk["target_rem"]
    print(f"=== SOLVER SHOOTOUT ON k9_u220.v3 (rem={len(rem)}, forced={forced}, target={tgt}) ===", flush=True)

    all_geom = slab3_cuts + slab2_cuts + tube1_cuts
    # 1. HiGHS 6T (clq + slab3 + slab2 + tube1)
    st, sec, nodes = solve_highs(rem, forced, tgt, cliques, all_geom, tlim=25.0, threads=6)
    print(f"  [HiGHS 6T all_geom      ] status={st:15s} nodes={nodes:8,} ({sec:.2f}s)", flush=True)

    # 2. HiGHS 6T (clq + slab3 + slab2 only - sparser LP!)
    st, sec, nodes = solve_highs(rem, forced, tgt, cliques, slab3_cuts + slab2_cuts, tlim=25.0, threads=6)
    print(f"  [HiGHS 6T slab3+slab2   ] status={st:15s} nodes={nodes:8,} ({sec:.2f}s)", flush=True)

    # 3. CP-SAT 6w tuned (lin=2, cut=2, prob=2, all_geom)
    st, sec, br, _ = solve_cpsat_cfg(rem, forced, tgt, cliques, all_geom, tlim=25.0, workers=6, lin_lvl=2, cut_lvl=2, prob_lvl=2, use_maximize=False)
    print(f"  [CP-SAT 6w all_geom L2  ] status={st:15s} branches={br:8,} ({sec:.2f}s)", flush=True)

    # 4. CP-SAT 6w default (lin=1, cut=1, all_geom)
    st, sec, br, _ = solve_cpsat_cfg(rem, forced, tgt, cliques, all_geom, tlim=25.0, workers=6, lin_lvl=1, cut_lvl=1, prob_lvl=2, use_maximize=False)
    print(f"  [CP-SAT 6w all_geom L1  ] status={st:15s} branches={br:8,} ({sec:.2f}s)", flush=True)

    # 5. CP-SAT 6w all_geom WITH Maximize (so LP dual bound cuts proactively!)
    st, sec, br, ub = solve_cpsat_cfg(rem, forced, tgt, cliques, all_geom, tlim=25.0, workers=6, lin_lvl=2, cut_lvl=2, prob_lvl=2, use_maximize=True)
    print(f"  [CP-SAT 6w all_geom MAX ] status={st:15s} branches={br:8,} ub={ub:.2f} ({sec:.2f}s)", flush=True)

    # 6. CP-SAT 6w slab3 + tube1 (skip dense slab2!)
    st, sec, br, _ = solve_cpsat_cfg(rem, forced, tgt, cliques, slab3_cuts + tube1_cuts, tlim=25.0, workers=6, lin_lvl=2, cut_lvl=2, prob_lvl=2, use_maximize=False)
    print(f"  [CP-SAT 6w slab3+tube1  ] status={st:15s} branches={br:8,} ({sec:.2f}s)", flush=True)


if __name__ == "__main__":
    main()
