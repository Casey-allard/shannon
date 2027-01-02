#!/usr/bin/env python3
"""Move 153 Track 2 Script 8 (wick, <= 4 threads, <= 2.0 GiB RSS):
1. Shrink the 952-clause UNSAT core of Theorem 2.2 (theta_unif unconditional closure of C_7^{box 2}
   at F^{theta_unif}(T) >= 4 + 5*sqrt(2) = 11.071068 > vartheta(C_7)^2 = 11.006916) down to a
   COMPACT EXACT MUS (Minimal Unsatisfiable Subset)!
2. Attach explicit vertex-level induced-subgraph witnesses to EVERY clause in the MUS and
   independently verify 100% of them (0-conflict induced direct sum check) + TRIPLE-SOLVER
   UNSAT verification (CaDiCaL 1.9.5, Glucose4, and OR-Tools CP-SAT)!
3. Test dynamic cutting-plane separation using ONLY witnesses with F^{unif} >= 11.3137
   (K_2^6 + Kbar_3 = 11.485, K_2^8 = 11.314, P_3+K_2+Kbar_7 = 11.414, P_3+P_3+Kbar_6 = 12.0)
   to check whether Theorem 2.2's closed region extends to u = theta_2 + theta_3 > 0.460338!
"""
from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path

import numpy as np
from ortools.sat.python import cp_model
from pysat.solvers import Cadical195, Glucose4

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


def verify_explicit_witness_zero_trust(A49: np.ndarray, edges: list[tuple[int, int]], edge_idx: dict[tuple[int, int], int], rec: dict) -> float:
    """Zero-trust check: verify vertex-level induced direct sum AND exact clause literal correspondence!"""
    tag = rec["tag"]
    lits = rec["clause"]
    w = rec["witness"]

    def e_id(u: int, v: int) -> int:
        return edge_idx[(min(u, v), max(u, v))]

    if tag == "A_C7_C7_K2x3":
        c1, c2 = w["c7_1"], w["c7_2"]
        es = w["edges"]
        assert len(c1) == 7 and len(c2) == 7 and len(es) == 3
        for cyc in (c1, c2):
            for i in range(7):
                for j in range(7):
                    exp = 1 if min((i - j) % 7, (j - i) % 7) == 1 else 0
                    assert int(A49[cyc[i], cyc[j]]) == exp
        comps = [set(c1), set(c2)] + [{u, v} for u, v in es]
        assert sum(len(c) for c in comps) == 20 and len(set().union(*comps)) == 20
        for u, v in es:
            assert int(A49[u, v]) == 1
        for a_c, b_c in itertools.combinations(comps, 2):
            for x in a_c:
                for y in b_c:
                    assert int(A49[x, y]) == 0
        expected_lits = sorted([-(e_id(u, v) + 1) for u, v in es])
        assert sorted(lits) == expected_lits
        return 4.0 + 5.0 * SQRT2

    if tag == "B_P3_K2_Kbar7":
        a, u, b = w["p3"]
        k1, k2 = w["k2"]
        kbar = w["kbar"]
        assert int(A49[a, u]) == 1 and int(A49[u, b]) == 1 and int(A49[a, b]) == 0
        assert int(A49[k1, k2]) == 1
        comps = [{a, u, b}, {k1, k2}] + [{v} for v in kbar]
        assert len(kbar) == 7 and len(set().union(*comps)) == 12
        for a_c, b_c in itertools.combinations(comps, 2):
            for x in a_c:
                for y in b_c:
                    assert int(A49[x, y]) == 0
        expected_lits = sorted([e_id(a, u) + 1, e_id(u, b) + 1, -(e_id(k1, k2) + 1)])
        assert sorted(lits) == expected_lits
        return 10.0 + SQRT2

    if tag == "C_P3_P3_Kbar6":
        a1, u1, b1 = w["p3_1"]
        a2, u2, b2 = w["p3_2"]
        kbar = w["kbar"]
        for (a, u, b) in ((a1, u1, b1), (a2, u2, b2)):
            assert int(A49[a, u]) == 1 and int(A49[u, b]) == 1 and int(A49[a, b]) == 0
        comps = [{a1, u1, b1}, {a2, u2, b2}] + [{v} for v in kbar]
        assert len(kbar) == 6 and len(set().union(*comps)) == 12
        for a_c, b_c in itertools.combinations(comps, 2):
            for x in a_c:
                for y in b_c:
                    assert int(A49[x, y]) == 0
        expected_lits = sorted([e_id(a1, u1) + 1, e_id(u1, b1) + 1, e_id(a2, u2) + 1, e_id(u2, b2) + 1])
        assert sorted(lits) == expected_lits
        return 12.0

    if tag.startswith("E_K2x"):
        es = w["edges"]
        kbar = w["kbar"]
        comps = [{u, v} for u, v in es] + [{v} for v in kbar]
        tot_v = 2 * len(es) + len(kbar)
        assert len(set().union(*comps)) == tot_v
        for u, v in es:
            assert int(A49[u, v]) == 1
        for a_c, b_c in itertools.combinations(comps, 2):
            for x in a_c:
                for y in b_c:
                    assert int(A49[x, y]) == 0
        expected_lits = sorted([-(e_id(u, v) + 1) for u, v in es])
        assert sorted(lits) == expected_lits
        return len(kbar) + SQRT2 * len(es)

    raise ValueError(f"Unknown tag {tag}")


def find_k2_k1_cpsat(A49, edges, inc, x_blue: list[int], w_k1: int, w_k2: int):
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
    m.Maximize(w_k1 * sum(y) + w_k2 * sum(z))
    s = cp_model.CpSolver()
    s.parameters.num_search_workers = 4
    s.parameters.max_time_in_seconds = 10.0
    st = s.Solve(m)
    assert st == cp_model.OPTIMAL
    ys = [v for v in range(49) if s.Value(y[v]) == 1]
    bs = [B_list[bi] for bi in range(len(B_list)) if s.Value(z[bi]) == 1]
    return {"s_k1": len(ys), "r_k2": len(bs), "k1": ys, "blue_edges": bs}


def main() -> int:
    t0 = time.time()
    A49, edges, edge_idx, adj_mask, inc, auts = build_c7_sq()

    def e_id(u: int, v: int) -> int:
        return edge_idx[(min(u, v), max(u, v))]

    # Load previous proof's E-orbits so we build exact vertex-level records for every clause!
    prev = json.loads(Path("/home/callard/shannon/scratch/move153_t2/t2_unif_unsat_proof.json").read_text())

    records: list[dict] = []
    clause_seen: set[tuple[int, ...]] = set()

    def add_rec(lits: list[int], tag: str, wit: dict):
        key = tuple(sorted(set(lits)))
        if key not in clause_seen:
            clause_seen.add(key)
            records.append({"tag": tag, "clause": list(key), "witness": wit})

    # Family A: 98 3-clauses with explicit vertex witnesses
    for y0 in range(7):
        c1 = [7 * x + y0 for x in range(7)]
        c2 = [7 * x + ((y0 + 2) % 7) for x in range(7)]
        r4, r5 = (y0 + 4) % 7, (y0 + 5) % 7
        for x0 in range(7):
            es_v = [[7 * ((x0 + dx) % 7) + r4, 7 * ((x0 + dx) % 7) + r5] for dx in (0, 2, 4)]
            add_rec([-(e_id(u, v) + 1) for u, v in es_v], "A_C7_C7_K2x3", {"c7_1": c1, "c7_2": c2, "edges": es_v})
    for x0 in range(7):
        c1 = [7 * x0 + y for y in range(7)]
        c2 = [7 * ((x0 + 2) % 7) + y for y in range(7)]
        c4, c5 = (x0 + 4) % 7, (x0 + 5) % 7
        for y0 in range(7):
            es_v = [[7 * c4 + ((y0 + dy) % 7), 7 * c5 + ((y0 + dy) % 7)] for dy in (0, 2, 4)]
            add_rec([-(e_id(u, v) + 1) for u, v in es_v], "A_C7_C7_K2x3", {"c7_1": c1, "c7_2": c2, "edges": es_v})

    # Families B & C with explicit vertex witnesses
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
        for a, u, b, p1, p2 in p3s_on_I:
            for v, w, ke in privs_on_I:
                if v != a and v != b and w != u and A49[u, w] == 0:
                    kbar = [x for x in I if x not in (a, b, v)]
                    add_rec([p1 + 1, p2 + 1, -(ke + 1)], "B_P3_K2_Kbar7", {"p3": [a, u, b], "k2": [v, w], "kbar": kbar})
        for (a1, u1, b1, p1, p2), (a2, u2, b2, q1, q2) in itertools.combinations(p3s_on_I, 2):
            if len({a1, b1, a2, b2}) == 4 and u1 != u2 and A49[u1, u2] == 0:
                kbar = [x for x in I if x not in (a1, b1, a2, b2)]
                add_rec([p1 + 1, p2 + 1, q1 + 1, q2 + 1], "C_P3_P3_Kbar6", {"p3_1": [a1, u1, b1], "p3_2": [a2, u2, b2], "kbar": kbar})

    # Family E orbits from prev proof with explicit vertex witnesses
    for eo in prev["e_orbits"]:
        tag = eo["tag"]
        k1_base = eo["k1_verts"]
        es_base = eo["blue_edges"]
        for perm_v in auts:
            kbar = [perm_v[v] for v in k1_base]
            es_v = [[perm_v[u], perm_v[v]] for u, v in es_base]
            add_rec([-(e_id(u, v) + 1) for u, v in es_v], tag, {"kbar": kbar, "edges": es_v})

    print(f"Rebuilt {len(records)} tagged clauses with explicit vertex witnesses.", flush=True)

    # Extract core via CaDiCaL assumptions and shrink to an EXACT MINIMAL UNSAT CORE (MUS)!
    s_init = Cadical195()
    base_v = 200
    sels = []
    for idx, rec in enumerate(records):
        sv = base_v + idx
        sels.append(sv)
        s_init.add_clause([-sv] + rec["clause"])
    assert not s_init.solve(assumptions=sels)
    core_idxs = [lit - base_v for lit in s_init.get_core()]
    s_init.delete()
    print(f"  Initial CaDiCaL core: {len(core_idxs)} clauses", flush=True)

    # Iterative core-re-extraction (fast shrink before deletion-based exact MUS!)
    for _pass in range(4):
        s_p = Cadical195()
        sub_sels = []
        for pos, idx in enumerate(core_idxs):
            sv = base_v + pos
            sub_sels.append(sv)
            s_p.add_clause([-sv] + records[idx]["clause"])
        assert not s_p.solve(assumptions=sub_sels)
        new_pos = [lit - base_v for lit in s_p.get_core()]
        s_p.delete()
        if len(new_pos) == len(core_idxs):
            break
        core_idxs = [core_idxs[p] for p in new_pos]
        print(f"  Core pass shrunk to {len(core_idxs)} clauses", flush=True)

    # Exact deletion-based MUS (every single remaining clause is strictly necessary!)
    cur = list(core_idxs)
    i = 0
    while i < len(cur):
        cand = cur[:i] + cur[i + 1 :]
        s_t = Cadical195()
        for idx in cand:
            s_t.add_clause(records[idx]["clause"])
        if not s_t.solve():
            cur = cand
        else:
            i += 1
        s_t.delete()
    mus_idxs = cur
    print(f"  *** EXACT MINIMAL UNSAT CORE (MUS) SIZE: {len(mus_idxs)} CLAUSES!! ***", flush=True)

    # Zero-trust verify EVERY clause in the MUS + triple-solver UNSAT check!
    mus_records = [records[idx] for idx in mus_idxs]
    min_wit_val = 1e9
    tag_counts: dict[str, int] = {}
    for rec in mus_records:
        v = verify_explicit_witness_zero_trust(A49, edges, edge_idx, rec)
        if v < min_wit_val:
            min_wit_val = v
        tag_counts[rec["tag"]] = tag_counts.get(rec["tag"], 0) + 1
    print(f"  [PASS] 100% of {len(mus_records)} MUS witnesses verified zero-trust! min_val = {min_wit_val:.8f}, tags = {tag_counts}", flush=True)

    # Triple-solver UNSAT verification on the EXACT MUS!
    # 1. CaDiCaL 1.9.5
    s1 = Cadical195()
    for rec in mus_records:
        s1.add_clause(rec["clause"])
    assert not s1.solve()
    s1.delete()
    # 2. Glucose4
    s2 = Glucose4()
    for rec in mus_records:
        s2.add_clause(rec["clause"])
    assert not s2.solve()
    s2.delete()
    # 3. OR-Tools CP-SAT
    m3 = cp_model.CpModel()
    xv = [m3.NewBoolVar(f"x{j}") for j in range(196)]
    for rec in mus_records:
        m3.AddBoolOr([xv[lit - 1] if lit > 0 else xv[-lit - 1].Not() for lit in rec["clause"]])
    cp3 = cp_model.CpSolver()
    cp3.parameters.num_search_workers = 4
    assert cp3.Solve(m3) == cp_model.INFEASIBLE
    print("  [PASS] TRIPLE-SOLVER UNSAT VERIFIED (CaDiCaL 1.9.5 + Glucose4 + OR-Tools CP-SAT)!", flush=True)

    # BONUS: Test dynamic separation for u = theta_2 + theta_3 = 0.45 (where 2^u = 1.366040):
    # At u = 0.45:
    #   B (10 + 1.366 = 11.366 > 11.007) VALID!
    #   C (12.0 > 11.007) VALID!
    #   E_K2x6_Kbar3 (3 + 6*1.366 = 11.196 > 11.007) VALID!
    #   E_K2x8 (8*1.366 = 10.928 < 11.007) NOT valid at 0.45, valid at u > 0.460338!
    # Test BOTH u = 0.461 (allows B, C, E_K2x6_Kbar3, E_K2x8) and u = 0.42 (allows B, C, E_K2x6_Kbar3 only)!
    strong_results = {}
    for label, u_val in [("u_0.461_ge_11.01", 0.461), ("u_0.420_ge_11.02", 0.420)]:
        w2 = int(math.floor(10000 * (2.0**u_val)))
        s_str = Cadical195()
        seen_str = set()
        for rec in records:
            if rec["tag"] in ("B_P3_K2_Kbar7", "C_P3_P3_Kbar6"):
                key = tuple(rec["clause"])
                seen_str.add(key)
                s_str.add_clause(rec["clause"])
        unsat_s = False
        orbits_s = []
        for rd in range(25):
            if not s_str.solve():
                unsat_s = True
                break
            mod = s_str.get_model()
            xb = [1 if mod[j] > 0 else 0 for j in range(196)]
            wit = find_k2_k1_cpsat(A49, edges, inc, xb, 10000, w2)
            val_u = wit["s_k1"] + wit["r_k2"] * (2.0**u_val)
            if val_u <= VT_C7_SQ + 1e-9:
                strong_results[label] = {"unsat": False, "stopped_round": rd, "max_val": round(val_u, 6), "k1": wit["s_k1"], "k2": wit["r_k2"]}
                break
            orbits_s.append((wit["r_k2"], wit["s_k1"], round(val_u, 6)))
            for perm_v in auts:
                mb = [e_id(perm_v[edges[e][0]], perm_v[edges[e][1]]) for e in wit["blue_edges"]]
                key = tuple(sorted(set(-(e + 1) for e in mb)))
                if key not in seen_str:
                    seen_str.add(key)
                    s_str.add_clause(list(key))
        s_str.delete()
        if unsat_s:
            strong_results[label] = {"unsat": True, "orbits_added": orbits_s}
        elif label not in strong_results:
            strong_results[label] = {"unsat": False, "stopped_round": 25}
        print(f"  [Stronger threshold {label}] -> {strong_results[label]}", flush=True)

    out = {
        "elapsed_seconds": round(time.time() - t0, 2),
        "mus_size": len(mus_records),
        "mus_min_lower_bound_unif": round(min_wit_val, 10),
        "vt_c7_sq": round(VT_C7_SQ, 10),
        "u_crit_theta2_plus_theta3": round(math.log2((VT_C7_SQ - 4.0) / 5.0), 10),
        "tag_counts": tag_counts,
        "triple_solver_verified": ["CaDiCaL195", "Glucose4", "ORTools_CPSAT"],
        "stronger_threshold_tests": strong_results,
        "mus_clauses_with_explicit_witnesses": mus_records,
    }
    out_path = Path("/home/callard/shannon/scratch/move153_t2/t2_unif_mus_certificate.json")
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"\nDONE in {out['elapsed_seconds']}s -> {out_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
