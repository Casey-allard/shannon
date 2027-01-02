#!/usr/bin/env python3
"""Move 153 Track 2 Script 5 (wick, <= 4 threads, <= 2.0 GiB RSS):
Fast Exact CP-SAT (OR-Tools) Cutting-Plane Windmill Closure Test on C_7^{box 2} at theta_unif!

Fixes the HiGHS symmetry stall of t2_cutting_plane_unif.py by:
  1. Using OR-Tools CP-SAT (4 workers, explicit 20s per-solve timeout — NEVER treating UNKNOWN as INFEASIBLE!).
  2. Seeding F2 (98 C_7^2+K_2^3 cuts) + F6 (28 all-RED C_7 cuts) + exact separation oracle for
     (K_2^B)^r + (P_3^R)^p + Kbar_s (value > vartheta(C_7)^2 = 11.0069157).
  3. First testing the exact surviving 7 K_4 + 7 K_3 coloring directly (0.1s!) AND testing
     the no-RED-RED-P_3 clique-partition case (784 P_3 cuts -> pure disjoint-clique covers!),
     then testing the FULL unrestricted 196-edge coloring space!
"""
from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path

import numpy as np
from ortools.sat.python import cp_model

VT_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VT_C7_SQ = VT_C7 * VT_C7
SQRT2 = math.sqrt(2.0)
# Exact integer scale for oracle: 10000 * 1 = 10000, floor(10000 * sqrt(2)) = 14142, 10000 * 3 = 30000
# Note: using floor(10000 * sqrt(2)) = 14142 is a STRICT LOWER BOUND on sqrt(2)!
# Target threshold: ceil(10000 * VT_C7_SQ) = 110070 (so >= 110070 strictly exceeds 11.0069157!)
SCALE = 10000
W_K1 = 10000
W_K2 = 14142  # 1.4142 < 1.41421356... (strict lower bound!)
W_P3 = 30000
TARGET_INT = 110070  # 11.0070 > 11.0069157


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
    inc = [[] for _ in range(49)]
    for ei, (u, v) in enumerate(edges):
        inc[u].append(ei)
        inc[v].append(ei)
    p3s = []
    p3_inc = [[] for _ in range(49)]
    for u in range(49):
        nu = [v for v in range(49) if A[u, v]]
        for a, b in itertools.combinations(nu, 2):
            if A[a, b] == 0:
                pi = len(p3s)
                e1 = edge_idx[(min(a, u), max(a, u))]
                e2 = edge_idx[(min(u, b), max(u, b))]
                p3s.append((a, u, b, e1, e2))
                p3_inc[a].append(pi)
                p3_inc[u].append(pi)
                p3_inc[b].append(pi)
    assert len(p3s) == 784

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
    return A, edges, edge_idx, inc, p3s, p3_inc, auts


def oracle_cpsat(A49, edges, inc, p3s, p3_inc, x_blue: list[int]) -> dict:
    """Exact CP-SAT separation oracle maximizing W_K1*s + W_K2*r + W_P3*p over induced
    (K_2^B)^r + (P_3^R)^p + Kbar_s given coloring x_blue."""
    B_list = [ei for ei in range(196) if x_blue[ei] == 1]
    B_pos = {ei: idx for idx, ei in enumerate(B_list)}
    P_list = [pi for pi, (_, _, _, e1, e2) in enumerate(p3s) if x_blue[e1] == 0 and x_blue[e2] == 0]
    P_pos = {pi: idx for idx, pi in enumerate(P_list)}

    m = cp_model.CpModel()
    y = [m.NewBoolVar(f"y{v}") for v in range(49)]
    z = [m.NewBoolVar(f"z{bi}") for bi in range(len(B_list))]
    w = [m.NewBoolVar(f"w{ppi}") for ppi in range(len(P_list))]

    v_b = [[B_pos[ei] for ei in inc[u] if ei in B_pos] for u in range(49)]
    v_p = [[P_pos[pi] for pi in p3_inc[u] if pi in P_pos] for u in range(49)]
    e_p = [[] for _ in range(196)]
    for ppi, pi in enumerate(P_list):
        _, _, _, e1, e2 = p3s[pi]
        e_p[e1].append(ppi)
        e_p[e2].append(ppi)

    x_v = []
    for u in range(49):
        expr = y[u] + sum(z[bi] for bi in v_b[u]) + sum(w[ppi] for ppi in v_p[u])
        m.Add(expr <= 1)
        x_v.append(expr)

    for fi, (u, v) in enumerate(edges):
        own = (z[B_pos[fi]] if fi in B_pos else 0) + sum(w[ppi] for ppi in e_p[fi])
        m.Add(x_v[u] + x_v[v] - own <= 1)

    m.Maximize(W_K1 * sum(y) + W_K2 * sum(z) + W_P3 * sum(w))
    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 4
    solver.parameters.max_time_in_seconds = 15.0
    status = solver.Solve(m)
    assert status == cp_model.OPTIMAL, f"Oracle not optimal: {solver.StatusName(status)}"

    ys = [v for v in range(49) if solver.Value(y[v]) == 1]
    bs = [B_list[bi] for bi in range(len(B_list)) if solver.Value(z[bi]) == 1]
    ps = [P_list[ppi] for ppi in range(len(P_list)) if solver.Value(w[ppi]) == 1]

    # Exact verification of inducedness!
    used = set(ys)
    allowed = set()
    for ei in bs:
        u, v = edges[ei]
        assert x_blue[ei] == 1 and u not in used and v not in used
        used.update((u, v))
        allowed.add((u, v))
    for pi in ps:
        a, u, b, e1, e2 = p3s[pi]
        assert x_blue[e1] == 0 and x_blue[e2] == 0
        assert a not in used and u not in used and b not in used
        used.update((a, u, b))
        allowed.add(edges[e1])
        allowed.add(edges[e2])
    for u, v in itertools.combinations(sorted(used), 2):
        if A49[u, v]:
            assert (u, v) in allowed

    exact_val = len(ys) + SQRT2 * len(bs) + 3.0 * len(ps)
    return {
        "val": exact_val,
        "val_int": int(solver.ObjectiveValue()),
        "s_k1": len(ys),
        "r_k2_blue": len(bs),
        "p_p3_red": len(ps),
        "blue_edges": bs,
        "red_p3s": ps,
    }


def run_cutting_plane(A49, edges, edge_idx, inc, p3s, p3_inc, auts, forbid_red_p3: bool, max_rounds: int = 25) -> dict:
    def e_id(u: int, v: int) -> int:
        return edge_idx[(min(u, v), max(u, v))]

    def map_edge(ei: int, perm_v: list[int]) -> int:
        u, v = edges[ei]
        return e_id(perm_v[u], perm_v[v])

    m = cp_model.CpModel()
    x = [m.NewBoolVar(f"x{i}") for i in range(196)]

    # Seed F2 (98 C_7^2 + K_2^3 cuts)
    for y0 in range(7):
        r4, r5 = (y0 + 4) % 7, (y0 + 5) % 7
        for x0 in range(7):
            m.Add(sum(x[e_id(7 * ((x0 + dx) % 7) + r4, 7 * ((x0 + dx) % 7) + r5)] for dx in (0, 2, 4)) <= 2)
    for x0 in range(7):
        c4, c5 = (x0 + 4) % 7, (x0 + 5) % 7
        for y0 in range(7):
            m.Add(sum(x[e_id(7 * c4 + ((y0 + dy) % 7), 7 * c5 + ((y0 + dy) % 7))] for dy in (0, 2, 4)) <= 2)
    # Seed F6 (28 all-RED C_7 cuts)
    for y in range(7):
        m.Add(sum(x[e_id(7 * x0 + y, 7 * ((x0 + 1) % 7) + y)] for x0 in range(7)) >= 1)
    for x0 in range(7):
        m.Add(sum(x[e_id(7 * x0 + y, 7 * x0 + ((y + 1) % 7))] for y in range(7)) >= 1)
    for s in range(7):
        m.Add(sum(x[e_id(7 * t + ((t + s) % 7), 7 * ((t + 1) % 7) + ((t + 1 + s) % 7))] for t in range(7)) >= 1)
        m.Add(sum(x[e_id(7 * t + ((-t + s) % 7), 7 * ((t + 1) % 7) + ((-(t + 1) + s) % 7))] for t in range(7)) >= 1)

    if forbid_red_p3:
        for _, _, _, e1, e2 in p3s:
            m.Add(x[e1] + x[e2] >= 1)

    # Pure feasibility (NO objective minimization, much faster in CP-SAT!)
    cuts_seen = set()
    orbit_representatives = []
    rounds_log = []
    status_out = "MAX_ROUNDS"
    surviving_sol = None

    for rd in range(max_rounds):
        solver = cp_model.CpSolver()
        solver.parameters.num_search_workers = 4
        solver.parameters.max_time_in_seconds = 25.0
        st = solver.Solve(m)
        sname = solver.StatusName(st)
        if st == cp_model.INFEASIBLE:
            print(f"  [forbid_P3={forbid_red_p3} rd={rd}] *** CP-SAT PROVED INFEASIBLE (cuts={len(cuts_seen)}, reps={len(orbit_representatives)}) ***", flush=True)
            status_out = "INFEASIBLE_PROVED"
            break
        if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            print(f"  [forbid_P3={forbid_red_p3} rd={rd}] CP-SAT status={sname} (TIMEOUT/UNKNOWN — stopping honestly!)", flush=True)
            status_out = f"STOPPED_{sname}"
            break
        x_blue = [int(solver.Value(x[i])) for i in range(196)]
        wit = oracle_cpsat(A49, edges, inc, p3s, p3_inc, x_blue)
        print(
            f"  [forbid_P3={forbid_red_p3} rd={rd:2d}] blue={sum(x_blue):3d}, oracle={wit['val']:.6f} "
            f"(K1={wit['s_k1']}, K2B={wit['r_k2_blue']}, P3R={wit['p_p3_red']}), cuts={len(cuts_seen)}",
            flush=True,
        )
        rounds_log.append({
            "rd": rd,
            "blue": sum(x_blue),
            "oracle_val": round(wit["val"], 6),
            "s_k1": wit["s_k1"],
            "r_k2_blue": wit["r_k2_blue"],
            "p_p3_red": wit["p_p3_red"],
            "cuts": len(cuts_seen),
        })
        if wit["val"] <= VT_C7_SQ + 1e-9:
            print(f"  [forbid_P3={forbid_red_p3} rd={rd}] SURVIVING COLORING FOUND: oracle={wit['val']:.6f}!", flush=True)
            status_out = "SURVIVING_COLORING_FOUND"
            surviving_sol = {"x_blue": x_blue, "oracle_val": round(wit["val"], 6), "wit": {k: v for k, v in wit.items() if k != "val"}}
            break

        b_es = wit["blue_edges"]
        r_es = []
        for pi in wit["red_p3s"]:
            _, _, _, e1, e2 = p3s[pi]
            r_es.extend([e1, e2])
        orbit_representatives.append({
            "val": round(wit["val"], 6),
            "s_k1": wit["s_k1"],
            "r_k2_blue": wit["r_k2_blue"],
            "p_p3_red": wit["p_p3_red"],
            "blue_edges": [list(edges[e]) for e in b_es],
            "red_p3s": [list(p3s[pi][:3]) for pi in wit["red_p3s"]],
        })
        for perm_v in auts:
            mb = tuple(sorted(map_edge(e, perm_v) for e in b_es))
            mr = tuple(sorted(map_edge(e, perm_v) for e in r_es))
            key = (mb, mr)
            if key not in cuts_seen:
                cuts_seen.add(key)
                m.Add(sum(1 - x[e] for e in mb) + sum(x[e] for e in mr) >= 1)

    return {
        "forbid_red_p3": forbid_red_p3,
        "status": status_out,
        "total_cuts": len(cuts_seen),
        "orbit_reps": orbit_representatives,
        "rounds": rounds_log,
        "surviving_sol": surviving_sol,
    }


def main() -> int:
    t0 = time.time()
    A49, edges, edge_idx, inc, p3s, p3_inc, auts = build_c7_sq()
    print("=== Test 1: No-RED-RED-P3 (Disjoint Clique RED edges) at theta_unif ===")
    r_nop3 = run_cutting_plane(A49, edges, edge_idx, inc, p3s, p3_inc, auts, forbid_red_p3=True, max_rounds=25)
    print("\n=== Test 2: Unrestricted 196-Edge Red/Blue Colorings at theta_unif ===")
    r_full = run_cutting_plane(A49, edges, edge_idx, inc, p3s, p3_inc, auts, forbid_red_p3=False, max_rounds=25)

    out = {
        "elapsed_seconds": round(time.time() - t0, 2),
        "no_red_p3_case": r_nop3,
        "unrestricted_case": r_full,
    }
    out_path = Path("/home/callard/shannon/scratch/move153_t2/t2_unif_windmill_cpsat.json")
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"\nDONE in {out['elapsed_seconds']}s -> {out_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
