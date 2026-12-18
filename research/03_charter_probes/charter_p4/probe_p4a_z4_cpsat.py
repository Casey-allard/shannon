#!/usr/bin/env python3
"""
Phase 4A Step 3: Exact Symmetry-Reduced CP-SAT + All Maximal Cliques Probe on Z4_H150_152_4D.
Tests whether exact CP-SAT with all 3,056 maximal cliques + exact orbit symmetry breaking
closes alpha(Z4_H150_152_4D) <= 26 (target < 27 closes cls 150 & cls 152 <= 363!).
"""
import json
import os
import time
from ortools.sat.python import cp_model

Z4_SPEC = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle1/feeds/Z4_H150_152_4D_spec.json"
WIT_26_JSON = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle2/wedge_d/wd_c2_d3_z4_1vtx_and_cpsat.json"
OUT_JSON = "/home/callard/shannon/research/03_charter_probes/charter_p4/p4a_z4_cpsat_out.json"


def bron_kerbosch_all_maximal_cliques(n, adj_bits):
    """Exact Tomita pivoting Bron-Kerbosch returning all maximal cliques (as sorted tuples)."""
    cliques = []
    ALL_ONES = (1 << n) - 1

    def bk(R, P, X):
        if P == 0 and X == 0:
            clq = []
            tmp = R
            while tmp:
                lsb = tmp & -tmp
                clq.append(lsb.bit_length() - 1)
                tmp ^= lsb
            cliques.append(tuple(clq))
            return
        PX = P | X
        # Choose pivot u in P|X maximizing |P & N(u)|
        best_u = -1
        best_deg = -1
        tmp = PX
        while tmp:
            lsb = tmp & -tmp
            u = lsb.bit_length() - 1
            deg = (P & adj_bits[u]).bit_count()
            if deg > best_deg:
                best_deg = deg
                best_u = u
            tmp ^= lsb
        cand = P & ~adj_bits[best_u]
        while cand:
            lsb = cand & -cand
            v = lsb.bit_length() - 1
            bk(R | lsb, P & adj_bits[v], X & adj_bits[v])
            P ^= lsb
            X |= lsb
            cand ^= lsb

    bk(0, ALL_ONES, 0)
    return cliques


def main():
    t0 = time.time()
    spec = json.load(open(Z4_SPEC))
    n = int(spec["n"])
    edges = [(min(u, v), max(u, v)) for u, v in spec["edges"]]
    orbits = spec["N_orbits"]
    perms = spec["N_perms"]
    assert n == 566 and len(edges) == 21007 and len(orbits) == 52

    adj_bits = [0] * n
    edge_set = set(edges)
    assert len(edge_set) == 21007
    for u, v in edges:
        assert u != v
        adj_bits[u] |= (1 << v)
        adj_bits[v] |= (1 << u)

    # Verify group invariance
    for g in perms:
        for u, v in edges:
            gu, gv = g[u], g[v]
            assert (adj_bits[gu] >> gv) & 1, f"Perm not aut at edge ({u},{v})"

    # Verify known 26-IS
    wit26 = json.load(open(WIT_26_JSON))["local_search"]["witness"]
    assert len(wit26) == 26 and len(set(wit26)) == 26
    for a in wit26:
        for b in wit26:
            assert not ((adj_bits[a] >> b) & 1), f"Conflict in wit26: {a}-{b}"

    # Enumerate ALL maximal cliques cleanly
    t_clq = time.time()
    cliques = bron_kerbosch_all_maximal_cliques(n, adj_bits)
    cov_edges = set()
    for clq in cliques:
        for i in range(len(clq)):
            for j in range(i + 1, len(clq)):
                u, v = clq[i], clq[j]
                assert (adj_bits[u] >> v) & 1
                cov_edges.add((u, v))
    assert cov_edges == edge_set, f"Missing edges: {len(edge_set - cov_edges)}"
    print(f"Enumerated ALL {len(cliques)} maximal cliques covering 21,007/21,007 edges in {time.time() - t_clq:.2f}s", flush=True)

    # Sort cliques descending by length for cleanest propagation; compute cumulative orbit sums for exact symbreak
    cliques.sort(key=len, reverse=True)
    # Put smaller orbits FIRST to prune top-level branches fastest
    orbits_sorted = sorted(orbits, key=lambda o: (len(o), o[0]))

    # Mode 1: Global symmetry-broken CP-SAT maximizing sum(x) with hint wit26 (60s)
    def run_global_max(time_lim=60.0):
        m = cp_model.CpModel()
        x = [m.NewBoolVar(f"x{i}") for i in range(n)]
        for clq in cliques:
            m.Add(sum(x[v] for v in clq) <= 1)
        # Exact orbit-minimum symmetry breaking: smallest orbit index hit by S uses o[0]
        prefix_vars = []
        for orb in orbits_sorted:
            rep = orb[0]
            for v in orb[1:]:
                if prefix_vars:
                    m.Add(x[v] <= x[rep] + sum(prefix_vars))
                else:
                    m.Add(x[v] <= x[rep])
            prefix_vars.extend(x[u] for u in orb)
        # Do NOT add hint wit26 if wit26 is not orbit-canonicalized; or map wit26 by g in G to canonical!
        # Canonicalize wit26 under G:
        wit_set = set(wit26)
        best_canon = None
        for g in perms:
            gS = {g[u] for u in wit_set}
            # Find smallest orbit in orbits_sorted hit by gS
            for k, orb in enumerate(orbits_sorted):
                hit = gS & set(orb)
                if hit:
                    ok = (orb[0] in hit)
                    if ok:
                        # check every later orbit check holds automatically because prefix >= 1!
                        best_canon = sorted(gS)
                        break
                    else:
                        break
            if best_canon is not None:
                break
        assert best_canon is not None and len(best_canon) == 26
        for v in range(n):
            m.AddHint(x[v], 1 if v in best_canon else 0)
        m.Maximize(sum(x))
        s = cp_model.CpSolver()
        s.parameters.num_search_workers = 16
        s.parameters.max_time_in_seconds = time_lim
        t1 = time.time()
        st = s.Solve(m)
        el = time.time() - t1
        sname = s.StatusName(st)
        obj = int(round(s.ObjectiveValue())) if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else None
        ub = float(s.BestObjectiveBound())
        print(f"  [Global Max 60s] status={sname} best_lb={obj} best_ub={ub:.4f} branches={s.NumBranches():,} ({el:.2f}s)", flush=True)
        return {"status": sname, "best_lb": obj, "best_ub": ub, "branches": int(s.NumBranches()), "sec": round(el, 2)}

    # Mode 2: Global feasibility test sum(x) >= 27 with clique cuts + symbreak (60s)
    def run_global_feas27(time_lim=60.0):
        m = cp_model.CpModel()
        x = [m.NewBoolVar(f"x{i}") for i in range(n)]
        for clq in cliques:
            m.Add(sum(x[v] for v in clq) <= 1)
        prefix_vars = []
        for orb in orbits_sorted:
            rep = orb[0]
            for v in orb[1:]:
                if prefix_vars:
                    m.Add(x[v] <= x[rep] + sum(prefix_vars))
                else:
                    m.Add(x[v] <= x[rep])
            prefix_vars.extend(x[u] for u in orb)
        m.Add(sum(x) >= 27)
        s = cp_model.CpSolver()
        s.parameters.num_search_workers = 16
        s.parameters.max_time_in_seconds = time_lim
        t1 = time.time()
        st = s.Solve(m)
        el = time.time() - t1
        sname = s.StatusName(st)
        sol = [v for v in range(n) if s.Value(x[v]) == 1] if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else []
        print(f"  [Global Feas >=27 60s] status={sname} sol_len={len(sol)} branches={s.NumBranches():,} ({el:.2f}s)", flush=True)
        return {"status": sname, "sol": sol, "branches": int(s.NumBranches()), "sec": round(el, 2)}

    # Mode 3: Worst-orbit conditioned CP-SAT at u = 62 (508v remaining) testing sum(x) >= 26 (30s + Maximize)
    def run_cond_u62(time_lim=30.0):
        u0 = 62
        keep = [v for v in range(n) if v != u0 and not ((adj_bits[u0] >> v) & 1)]
        keep_set = set(keep)
        kmap = {v: i for i, v in enumerate(keep)}
        m_sub = len(keep)
        sub_adj = [0] * m_sub
        for i, v in enumerate(keep):
            for j in range(i + 1, m_sub):
                w = keep[j]
                if (adj_bits[v] >> w) & 1:
                    sub_adj[i] |= (1 << j)
                    sub_adj[j] |= (1 << i)
        sub_clqs = bron_kerbosch_all_maximal_cliques(m_sub, sub_adj)

        # Stabilizer of u0 in G acts on keep!
        stab_perms = [g for g in perms if g[u0] == u0]
        seen = set()
        sub_orbits = []
        for v in keep:
            if v in seen:
                continue
            orb = sorted({g[v] for g in stab_perms})
            for x_v in orb:
                seen.add(x_v)
            sub_orbits.append(orb)
        sub_orbits.sort(key=lambda o: (len(o), o[0]))

        m = cp_model.CpModel()
        x = [m.NewBoolVar(f"x{i}") for i in range(m_sub)]
        for clq in sub_clqs:
            m.Add(sum(x[i] for i in clq) <= 1)
        prefix_vars = []
        for orb in sub_orbits:
            rep = kmap[orb[0]]
            for v in orb[1:]:
                iv = kmap[v]
                if prefix_vars:
                    m.Add(x[iv] <= x[rep] + sum(prefix_vars))
                else:
                    m.Add(x[iv] <= x[rep])
            prefix_vars.extend(x[kmap[u]] for u in orb)

        m.Maximize(sum(x))
        s = cp_model.CpSolver()
        s.parameters.num_search_workers = 16
        s.parameters.max_time_in_seconds = time_lim
        t1 = time.time()
        st = s.Solve(m)
        el = time.time() - t1
        sname = s.StatusName(st)
        obj = int(round(s.ObjectiveValue())) if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else None
        ub = float(s.BestObjectiveBound())
        print(f"  [Cond u=62 Stab|={len(stab_perms)} m={m_sub} clqs={len(sub_clqs)} 30s] status={sname} 1+lb={1+obj if obj else None} 1+ub={1+ub:.4f} branches={s.NumBranches():,} ({el:.2f}s)", flush=True)
        return {"u0": u0, "stab_order": len(stab_perms), "m_sub": m_sub, "n_cliques": len(sub_clqs),
                "status": sname, "best_total_lb": (1 + obj) if obj is not None else None,
                "best_total_ub": 1.0 + ub, "branches": int(s.NumBranches()), "sec": round(el, 2)}

    res_gmax = run_global_max(60.0)
    res_gf27 = run_global_feas27(60.0)
    res_u62 = run_cond_u62(30.0)

    out = {
        "n": n, "edges": len(edges), "n_maximal_cliques": len(cliques),
        "global_max_60s": res_gmax,
        "global_feas27_60s": res_gf27,
        "cond_u62_30s": res_u62,
        "closed_le_26": (res_gmax["status"] == "OPTIMAL" and res_gmax["best_lb"] <= 26) or (res_gf27["status"] == "INFEASIBLE"),
        "elapsed_sec": round(time.time() - t0, 2),
    }
    with open(OUT_JSON, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\n=== Z4 CP-SAT PROBE DONE ({time.time() - t0:.2f}s) -> {OUT_JSON} ===", flush=True)


if __name__ == "__main__":
    main()
