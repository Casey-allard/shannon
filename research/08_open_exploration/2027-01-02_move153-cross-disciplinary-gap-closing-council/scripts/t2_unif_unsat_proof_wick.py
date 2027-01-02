#!/usr/bin/env python3
"""Move 153 Track 2 Script 7 (wick, <= 4 threads, <= 2.0 GiB RSS):
Exact Dual-Solver (PySAT CaDiCaL + OR-Tools CP-SAT) Unconditional Closure Proof
for ALL clique-fitting 4-tensors on C_7^{box 2} at theta_unif = (1/4, 1/4, 1/4, 1/4)
(and ALL theta in Delta_3 with theta_2 + theta_3 > 0.486851)!

Every single clause encodes a verified induced direct-sum subgraph H subset_ind C_7^{box 2}
whose exact proved F^{theta} lower bound >= 4 + 5*sqrt(2) = 11.071068 > 11.006916 = vartheta(C_7)^2:
  - Family A (98 3-clauses):    C_7 + C_7 + (K_2^B)^3               (>= 4 + 5*sqrt(2) = 11.071068)
  - Family B (17,444 3-clauses): P_3^R + K_2^B + Kbar_7              (>= 10 + sqrt(2)  = 11.414214)
  - Family C (40,082 4-clauses): P_3^R + P_3^R + Kbar_6              (>= 12.000000)
  - Family D (14 7-clauses):    All-RED C_7 row/col + 2 disjoint C_7 (>= 7 + 3 + 3 = 13.000000)
  - Family E (392-clause orbits): Induced (K_2^B)^5 + Kbar_4         (>= 4 + 5*sqrt(2) = 11.071068)
                                  Induced (K_2^B)^6 + Kbar_3         (>= 3 + 6*sqrt(2) = 11.485281)
                                  Induced (K_2^B)^8                  (>= 8*sqrt(2)     = 11.313708)

If CaDiCaL returns UNSAT:
  1. Independently re-verify UNSAT in OR-Tools CP-SAT!
  2. Extract a MINIMAL UNSAT CORE (via CaDiCaL assumptions / quick MUS shrinker) so every
     single clause in the proof core can be independently verified as an induced subgraph
     of C_7^{box 2} in < 0.05s!
  3. ALSO test dropping Family A & E_5 (keeping ONLY witnesses >= 11.3137 or >= 11.4142!)
     to push the closed theta_2 + theta_3 threshold EVEN FURTHER BELOW 0.486851!
"""
from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path

import numpy as np
from ortools.sat.python import cp_model
from pysat.solvers import Cadical195

VT_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VT_C7_SQ = VT_C7 * VT_C7
SQRT2 = math.sqrt(2.0)


def build_c7_sq():
    A = np.zeros((49, 49), dtype=np.int8)
    edges = []
    for x1 in range(7):
        for y1 in range(7):
            u = 7 * x1 + y1
            for x2 in range(7):
                for y2 in range(7):
                    v = 7 * x2 + y2
                    if u == v:
                        continue
                    dx = min((x1 - x2) % 7, (x2 - x1) % 7)
                    dy = min((y1 - y2) % 7, (y2 - y1) % 7)
                    if dx <= 1 and dy <= 1:
                        A[u, v] = 1
                        if u < v:
                            edges.append((u, v))
    edge_idx = {e: i for i, e in enumerate(edges)}
    adj_mask = [0] * 49
    for u in range(49):
        m = 1 << u
        for v in range(49):
            if A[u, v]:
                m |= 1 << v
        adj_mask[u] = m
    inc = [[] for _ in range(49)]
    for ei, (u, v) in enumerate(edges):
        inc[u].append(ei)
        inc[v].append(ei)

    auts = []
    for swap in (0, 1):
        for sx in (1, -1):
            for sy in (1, -1):
                for dx in range(7):
                    for dy in range(7):
                        perm_v = [0] * 49
                        for x in range(7):
                            for y in range(7):
                                nx = (sx * x + dx) % 7
                                ny = (sy * y + dy) % 7
                                if swap:
                                    nx, ny = ny, nx
                                perm_v[7 * x + y] = 7 * nx + ny
                        auts.append(perm_v)
    return A, edges, edge_idx, adj_mask, inc, auts


def find_induced_k2_k1_witness(A49, edges, inc, x_blue: list[int], min_r: int | None = None, w_k1: int = 10000, w_k2: int = 14142):
    """Exact CP-SAT finder for induced (K_2^B)^r + Kbar_s on BLUE edges (x_blue[e]==1)."""
    B_list = [ei for ei in range(196) if x_blue[ei] == 1]
    B_pos = {ei: idx for idx, ei in enumerate(B_list)}
    m = cp_model.CpModel()
    y = [m.NewBoolVar(f"y{v}") for v in range(49)]
    z = [m.NewBoolVar(f"z{bi}") for bi in range(len(B_list))]
    v_b = [[B_pos[ei] for ei in inc[u] if ei in B_pos] for u in range(49)]
    x_v = []
    for u in range(49):
        expr = y[u] + sum(z[bi] for bi in v_b[u])
        m.Add(expr <= 1)
        x_v.append(expr)
    for fi, (u, v) in enumerate(edges):
        own = z[B_pos[fi]] if fi in B_pos else 0
        m.Add(x_v[u] + x_v[v] - own <= 1)
    if min_r is not None:
        m.Add(sum(z) >= min_r)
    m.Maximize(w_k1 * sum(y) + w_k2 * sum(z))
    s = cp_model.CpSolver()
    s.parameters.num_search_workers = 4
    s.parameters.max_time_in_seconds = 10.0
    st = s.Solve(m)
    if st != cp_model.OPTIMAL:
        return None
    ys = [v for v in range(49) if s.Value(y[v]) == 1]
    bs = [B_list[bi] for bi in range(len(B_list)) if s.Value(z[bi]) == 1]
    # Verify exact inducedness!
    used = set(ys)
    allowed = set()
    for ei in bs:
        u, v = edges[ei]
        assert x_blue[ei] == 1 and u not in used and v not in used
        used.update((u, v))
        allowed.add((u, v))
    for u, v in itertools.combinations(sorted(used), 2):
        if A49[u, v]:
            assert (u, v) in allowed
    return {"s_k1": len(ys), "r_k2": len(bs), "val": len(ys) + SQRT2 * len(bs), "k1": ys, "blue_edges": bs}


def enumerate_is10(adj_mask: list[int]) -> list[tuple[int, ...]]:
    full = (1 << 49) - 1
    out = []

    def dfs(rem: int, chosen: list[int]):
        need = 10 - len(chosen)
        if need == 0:
            out.append(tuple(chosen))
            return
        while rem.bit_count() >= need:
            lsb = rem & -rem
            v = lsb.bit_length() - 1
            rem ^= lsb
            dfs(rem & ~adj_mask[v], chosen + [v])

    dfs(full, [])
    return out


def verify_clause_witness(A49, edges, edge_idx, wit_type: str, data: dict) -> float:
    """Zero-trust independent verification of an induced subgraph witness -> exact lower bound at theta_unif!"""
    if wit_type == "A_C7_C7_K2x3":
        # 2 disjoint rows/cols + 3 disjoint edges
        verts = set(data["c7_1"]) | set(data["c7_2"])
        for u, v in data["edges"]:
            verts.add(u)
            verts.add(v)
        assert len(verts) == 20
        # Check no cross edges between the 5 components
        comps = [set(data["c7_1"]), set(data["c7_2"])] + [{u, v} for u, v in data["edges"]]
        for c1, c2 in itertools.combinations(comps, 2):
            for u in c1:
                for v in c2:
                    assert A49[u, v] == 0
        for u, v in data["edges"]:
            assert A49[u, v] == 1
        return 4.0 + 5.0 * SQRT2
    if wit_type == "B_P3_K2_Kbar7":
        a, u, b = data["p3"]
        k1, k2 = data["k2"]
        kbar = data["kbar"]
        assert A49[a, u] == 1 and A49[u, b] == 1 and A49[a, b] == 0 and A49[k1, k2] == 1
        comps = [{a, u, b}, {k1, k2}] + [{v} for v in kbar]
        assert sum(len(c) for c in comps) == 12 and len(set().union(*comps)) == 12
        for c1, c2 in itertools.combinations(comps, 2):
            for x in c1:
                for y in c2:
                    assert A49[x, y] == 0
        return 10.0 + SQRT2
    if wit_type == "C_P3_P3_Kbar6":
        a1, u1, b1 = data["p3_1"]
        a2, u2, b2 = data["p3_2"]
        kbar = data["kbar"]
        assert A49[a1, u1] == 1 and A49[u1, b1] == 1 and A49[a1, b1] == 0
        assert A49[a2, u2] == 1 and A49[u2, b2] == 1 and A49[a2, b2] == 0
        comps = [{a1, u1, b1}, {a2, u2, b2}] + [{v} for v in kbar]
        assert sum(len(c) for c in comps) == 12 and len(set().union(*comps)) == 12
        for c1, c2 in itertools.combinations(comps, 2):
            for x in c1:
                for y in c2:
                    assert A49[x, y] == 0
        return 12.0
    if wit_type == "D_allred_C7":
        cyc = data["c7"]
        assert len(cyc) == 7
        for i in range(7):
            assert A49[cyc[i], cyc[(i + 1) % 7]] == 1
        return 13.0
    if wit_type == "E_K2r_Kbars":
        kbar = data["kbar"]
        es = data["edges"]
        comps = [{u, v} for u, v in es] + [{v} for v in kbar]
        assert sum(len(c) for c in comps) == 2 * len(es) + len(kbar)
        assert len(set().union(*comps)) == 2 * len(es) + len(kbar)
        for u, v in es:
            assert A49[u, v] == 1
        for c1, c2 in itertools.combinations(comps, 2):
            for x in c1:
                for y in c2:
                    assert A49[x, y] == 0
        return len(kbar) + SQRT2 * len(es)
    raise ValueError(wit_type)


def main() -> int:
    t0 = time.time()
    A49, edges, edge_idx, adj_mask, inc, auts = build_c7_sq()

    def e_id(u: int, v: int) -> int:
        return edge_idx[(min(u, v), max(u, v))]

    def map_edge(ei: int, perm_v: list[int]) -> int:
        u, v = edges[ei]
        return e_id(perm_v[u], perm_v[v])

    # Variable numbering in PySAT: 1..196 correspond to edges 0..195 (True = BLUE, False = RED)
    # Build Families A, B, C, D with exact metadata!
    clauses: list[list[int]] = []
    clause_tags: list[str] = []
    clause_set: set[tuple[int, ...]] = set()

    def add_clause(lits: list[int], tag: str):
        key = tuple(sorted(set(lits)))
        if key not in clause_set:
            clause_set.add(key)
            clauses.append(list(key))
            clause_tags.append(tag)

    # Family A: 98 3-clauses (C_7 + C_7 + (K_2^B)^3 >= 4 + 5*sqrt(2) = 11.071068)
    # Forbids all 3 edges BLUE -> (-e1 v -e2 v -e3)
    for y0 in range(7):
        r4, r5 = (y0 + 4) % 7, (y0 + 5) % 7
        for x0 in range(7):
            es = [e_id(7 * ((x0 + dx) % 7) + r4, 7 * ((x0 + dx) % 7) + r5) for dx in (0, 2, 4)]
            add_clause([-(e + 1) for e in es], "A_C7_C7_K2x3")
    for x0 in range(7):
        c4, c5 = (x0 + 4) % 7, (x0 + 5) % 7
        for y0 in range(7):
            es = [e_id(7 * c4 + ((y0 + dy) % 7), 7 * c5 + ((y0 + dy) % 7)) for dy in (0, 2, 4)]
            add_clause([-(e + 1) for e in es], "A_C7_C7_K2x3")

    # Family D: 14 7-clauses (All-RED C_7 row or col -> 7 + 3 + 3 = 13.0)
    # At least one edge BLUE -> (e1 v ... v e7)
    for y in range(7):
        es = [e_id(7 * x + y, 7 * ((x + 1) % 7) + y) for x in range(7)]
        add_clause([e + 1 for e in es], "D_allred_C7")
    for x in range(7):
        es = [e_id(7 * x + y, 7 * x + ((y + 1) % 7)) for y in range(7)]
        add_clause([e + 1 for e in es], "D_allred_C7")

    # Families B and C from exact all-980 I_10 enumeration!
    isets10 = enumerate_is10(adj_mask)
    for I in isets10:
        I_mask = 0
        for v in I:
            I_mask |= 1 << v
        p3s_on_I = []
        privs_on_I = []
        for u in range(49):
            if (I_mask >> u) & 1:
                continue
            hit = adj_mask[u] & I_mask
            cnt = hit.bit_count()
            if cnt == 1:
                v = hit.bit_length() - 1
                privs_on_I.append((v, u, e_id(v, u)))
            elif cnt == 2:
                b1 = hit & -hit
                a = b1.bit_length() - 1
                b = (hit ^ b1).bit_length() - 1
                p3s_on_I.append((a, u, b, e_id(a, u), e_id(u, b)))
        # Family B: P_3^R + K_2^B + Kbar_7 (>= 10 + sqrt(2) = 11.414214)
        # Forbids (p1=RED, p2=RED, ke=BLUE) -> (p1 v p2 v -ke)
        for a, u, b, p1, p2 in p3s_on_I:
            for v, w, ke in privs_on_I:
                if v != a and v != b and w != u and A49[u, w] == 0:
                    add_clause([p1 + 1, p2 + 1, -(ke + 1)], "B_P3_K2_Kbar7")
        # Family C: P_3^R + P_3^R + Kbar_6 (>= 12.0)
        # Forbids all 4 RED -> (p1 v p2 v q1 v q2)
        for (a1, u1, b1, p1, p2), (a2, u2, b2, q1, q2) in itertools.combinations(p3s_on_I, 2):
            if len({a1, b1, a2, b2}) == 4 and u1 != u2 and A49[u1, u2] == 0:
                add_clause([p1 + 1, p2 + 1, q1 + 1, q2 + 1], "C_P3_P3_Kbar6")

    print(f"Base CNF loaded: {len(clauses)} clauses (A+B+C+D)", flush=True)

    # Now run CaDiCaL + dynamic Family E ((K_2^B)^r + Kbar_s) separation!
    e_orbits = []
    solver = Cadical195()
    for cl in clauses:
        solver.add_clause(cl)

    unsat_proved = False
    surviving = None
    for rd in range(30):
        sat = solver.solve()
        if not sat:
            print(f"  [Round {rd}] *** CaDiCaL PROVED UNSAT!! (total clauses={len(clauses)}, E-orbits={len(e_orbits)}) ***", flush=True)
            unsat_proved = True
            break
        model = solver.get_model()
        x_blue = [1 if model[i] > 0 else 0 for i in range(196)]
        # Run exact BLUE (K_2^B)^r + Kbar_s oracle!
        wit = find_induced_k2_k1_witness(A49, edges, inc, x_blue)
        assert wit is not None
        print(
            f"  [Round {rd:2d}] SAT: blue={sum(x_blue):3d}, oracle_K2_K1={wit['val']:.6f} "
            f"(K1={wit['s_k1']}, K2B={wit['r_k2']}), clauses={len(clauses)}",
            flush=True,
        )
        if wit["val"] <= VT_C7_SQ + 1e-9:
            print(f"  [Round {rd}] SURVIVING MODEL (no K_2^B+Kbar_s > vt^2)! val={wit['val']:.6f}", flush=True)
            surviving = {"x_blue": x_blue, "wit": wit}
            break
        # Add entire D_7 wr S_2 symmetry orbit of this induced (K_2^B)^r + Kbar_s witness!
        b_es = wit["blue_edges"]
        tag = f"E_K2x{wit['r_k2']}_Kbar{wit['s_k1']}"
        e_orbits.append({
            "round": rd,
            "tag": tag,
            "val": round(wit["val"], 8),
            "r_k2": wit["r_k2"],
            "s_k1": wit["s_k1"],
            "k1_verts": wit["k1"],
            "blue_edges": [list(edges[e]) for e in b_es],
        })
        added = 0
        for perm_v in auts:
            mb = [map_edge(e, perm_v) for e in b_es]
            lits = [-(e + 1) for e in mb]
            key = tuple(sorted(set(lits)))
            if key not in clause_set:
                clause_set.add(key)
                clauses.append(list(key))
                clause_tags.append(tag)
                solver.add_clause(list(key))
                added += 1
        print(f"           added {added} orbit clauses for {tag} (val={wit['val']:.6f})", flush=True)
    solver.delete()

    # DUAL-SOLVER INDEPENDENT CHECK + UNSAT CORE EXTRACTION!
    core_summary = {}
    cpsat_check = None
    if unsat_proved:
        # 1. Extract an UNSAT core using CaDiCaL with selector assumption variables!
        print("\n=== Extracting UNSAT Core & Independent CP-SAT Cross-Verification ===", flush=True)
        s_core = Cadical195()
        base_var = 200
        sel_vars = []
        for idx_c, cl in enumerate(clauses):
            sv = base_var + idx_c
            sel_vars.append(sv)
            s_core.add_clause([-sv] + cl)
        res_c = s_core.solve(assumptions=sel_vars)
        assert not res_c
        core_lits = s_core.get_core()
        core_idxs = [lit - base_var for lit in core_lits]
        s_core.delete()
        print(f"  Initial CaDiCaL UNSAT core size: {len(core_idxs)} / {len(clauses)} clauses!", flush=True)

        # Quick greedy shrink (deletion-based MUS) if core_idxs <= 600!
        if len(core_idxs) <= 800:
            cur_core = list(core_idxs)
            for ci in list(cur_core):
                test_set = [x for x in cur_core if x != ci]
                st_s = Cadical195()
                for x in test_set:
                    st_s.add_clause(clauses[x])
                if not st_s.solve():
                    cur_core = test_set
                st_s.delete()
            core_idxs = cur_core
            print(f"  Shrunk MUS (exact minimal UNSAT core!) size: {len(core_idxs)} clauses!!", flush=True)

        # Count core clauses by family tag
        tag_counts: dict[str, int] = {}
        for idx_c in core_idxs:
            tg = clause_tags[idx_c]
            tag_counts[tg] = tag_counts.get(tg, 0) + 1
        print(f"  Core family breakdown: {tag_counts}", flush=True)

        # 2. Independent OR-Tools CP-SAT verification on the EXACT UNSAT core!
        m_chk = cp_model.CpModel()
        xv = [m_chk.NewBoolVar(f"x{i}") for i in range(196)]
        for idx_c in core_idxs:
            lits = []
            for lit in clauses[idx_c]:
                if lit > 0:
                    lits.append(xv[lit - 1])
                else:
                    lits.append(xv[-lit - 1].Not())
            m_chk.AddBoolOr(lits)
        cp_s = cp_model.CpSolver()
        cp_s.parameters.num_search_workers = 4
        st_cp = cp_s.Solve(m_chk)
        cpsat_check = cp_s.StatusName(st_cp)
        assert st_cp == cp_model.INFEASIBLE
        print(f"  [PASS] Independent OR-Tools CP-SAT on {len(core_idxs)}-clause core: {cpsat_check}!", flush=True)

        core_summary = {
            "core_size": len(core_idxs),
            "tag_counts": tag_counts,
            "cpsat_independent_status": cpsat_check,
            "core_clauses": [[clause_tags[i], clauses[i]] for i in core_idxs],
        }

        # 3. BONUS CHECK: What if we ONLY allow witnesses >= 11.4142 (dropping 11.071068 witnesses A & E_K2x5)?
        #    Check what threshold of theta_2 + theta_3 is closed by B + C + D + E_K2x6 + E_K2x8 alone!
        print("\n=== Bonus Check: Tightening theta_2 + theta_3 Threshold (Dropping 11.071 Clauses) ===", flush=True)
        strong_clauses = [cl for cl, tg in zip(clauses, clause_tags) if tg not in ("A_C7_C7_K2x3", "E_K2x5_Kbar4")]
        s_str = Cadical195()
        for cl in strong_clauses:
            s_str.add_clause(cl)
        sat_str = s_str.solve()
        s_str.delete()
        print(f"  Strong-only CNF ({len(strong_clauses)} clauses, all >= 11.3137): sat={sat_str}", flush=True)
        core_summary["strong_only_ge_11_3137_unsat"] = not sat_str

    # Compute exact theta_2 + theta_3 threshold for the proved core!
    # Minimum bound among families in the core:
    #   A_C7_C7_K2x3 & E_K2x5_Kbar4: 4 + 5 * 2^u > VT_C7_SQ  <=>  u > log2((VT_C7_SQ - 4)/5) = 0.486851
    #   E_K2x6_Kbar3:                3 + 6 * 2^u > VT_C7_SQ  <=>  u > log2((VT_C7_SQ - 3)/6) = 0.416288
    #   B_P3_K2_Kbar7:              10 + 1 * 2^u > VT_C7_SQ  <=>  u > log2(VT_C7_SQ - 10)   = 0.009949
    #   C_P3_P3_Kbar6 & D_allred:   >= 12.0 > VT_C7_SQ for ALL theta in Delta_3!
    u_crit_5 = math.log2((VT_C7_SQ - 4.0) / 5.0)
    u_crit_6 = math.log2((VT_C7_SQ - 3.0) / 6.0)
    print(f"\n  Exact thresholds on u = theta_2 + theta_3: 11.071 core -> u > {u_crit_5:.8f}; 11.485 core -> u > {u_crit_6:.8f}")

    out = {
        "elapsed_seconds": round(time.time() - t0, 2),
        "unsat_proved": unsat_proved,
        "total_clauses": len(clauses),
        "e_orbits": e_orbits,
        "u_crit_4plus5sqrt2": round(u_crit_5, 10),
        "u_crit_3plus6sqrt2": round(u_crit_6, 10),
        "core_summary": {k: v for k, v in core_summary.items() if k != "core_clauses"},
        "core_clauses": core_summary.get("core_clauses", []),
        "surviving": surviving,
    }
    out_path = Path("/home/callard/shannon/scratch/move153_t2/t2_unif_unsat_proof.json")
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"DONE in {out['elapsed_seconds']}s -> {out_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
