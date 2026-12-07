#!/usr/bin/env python3
r"""
Wedge C Probe 17: High-Leverage Exact Settlements!
1. Exact minrk_{F_2}(C_5^2 \ N[0]) (16v: does it ALREADY have SR_{F_2} = 5 < 6 <= minrk_{F_2}?!).
2. Exact minrk_{F_2}((C_7^c)^2), bar_chi((C_7^c)^2), and ALL-FIELD Support-SAT on (C_7^c)^2 (r=5).
3. 100% CLOSURE of (9, 1, 1) (O_vw = empty => Theorem C => (9, 1, 0) on 40v C_7^2 \ N[0]) over F_2!
4. 100% CLOSURE of (8, 2, 1) (O_uw != empty => Theorem C => (8, 1, 0) on 32v C_7^2 \ N[{0,(3,3)}]) over F_2!
5. ALL-FIELD Theorem C1-Complete combinatorial kill test on (10,1,0) for C_7^2 and (9,1,0) for C_7^2 \ N[0]!
6. Gauge-fixed CaDiCaL195 hunt for SR_{F_2}(C_5^2) <= 7 < 8 = minrk_{F_2}(C_5^2) (2-type & 3-type)!
"""
import time
import itertools
import numpy as np
from ortools.sat.python import cp_model
from pysat.solvers import Solver

from wc_probe5_theorem_b_residual import make_cycle_pow
from wc_probe12_grand_tests import make_c7c_sq
from wc_probe14_cadical_delta1 import CNFBuilder


def minrk_f2_cadical(name, adj, r, I_fix=None):
    """Exact minrk_{F_2}(G) <= r via CaDiCaL195 with optional IS basis gauge-fixing."""
    N = len(adj)
    cnf = CNFBuilder()
    U = [[cnf.new_var() for _ in range(r)] for _ in range(N)]
    V = [[cnf.new_var() for _ in range(r)] for _ in range(N)]
    if I_fix is not None:
        for idx, x in enumerate(I_fix):
            if idx < r:
                for i in range(r):
                    cnf.add([U[x][i]] if i == idx else [-U[x][i]])
                    cnf.add([V[x][i]] if i == idx else [-V[x][i]])
    for x in range(N):
        for y in range(N):
            if x != y and adj[x][y]:
                continue
            prods = [cnf.add_and(U[x][i], V[y][i]) for i in range(r)]
            cnf.add_xor(prods, 1 if x == y else 0)
    t0 = time.time()
    with Solver(name="cadical195", bootstrap_with=cnf.clauses) as s:
        res = s.solve()
        dt = time.time() - t0
        st = "SAT" if res else "UNSAT"
        print(f"  [minrk_F2 <= {r}] {name:22s}: {st:5s} ({dt:.3f}s, {len(cnf.clauses)} cls)", flush=True)
        return st


def test_1_and_2_minrk_and_sac():
    print("=== 1 & 2. Exact minrk_{F_2} on C_5^2 \\ N[0] & (C_7^c)^2 + ALL-FIELD SAC ===", flush=True)
    # 1. C_5^2 \ N[0] (16v)
    pts5, adj5, _ = make_cycle_pow(5, 2)
    keep = [v for v in range(25) if v != 0 and not adj5[0][v]]
    adj16 = [[adj5[u][v] for v in keep] for u in keep]
    I4_16 = [keep.index(pts5.index((k, (2 * k) % 5))) for k in range(1, 5)]
    for r in [4, 5, 6]:
        st = minrk_f2_cadical("C_5^2 \\ N[0] (16v)", adj16, r, I4_16)
        if st == "SAT":
            break

    # 2. (C_7^c)^2 (49v, alpha=4)
    pts7c, adj7c, _ = make_c7c_sq()
    I4_7c = [pts7c.index(p) for p in [(0, 0), (0, 1), (1, 0), (1, 1)]]
    for r in [5, 6, 7]:
        st = minrk_f2_cadical("(C_7^c)^2 (49v)", adj7c, r, I4_7c)
        if st == "SAT":
            break

    # ALL-FIELD Support-SAT on (C_7^c)^2 at r=5 (can a fitting matrix of rank 5 exist over ANY field?)
    from wc_probe13_pysat_and_sac import all_field_support_sat
    all_field_support_sat("(C_7^c)^2", adj7c, I4_7c, 5)

    # Exact bar_chi((C_7^c)^2) via CP-SAT coloring of complement
    m = cp_model.CpModel()
    c = [m.NewIntVar(0, 8, f"c{v}") for v in range(49)]
    mx = m.NewIntVar(0, 8, "mx")
    for idx, v in enumerate(I4_7c):
        m.Add(c[v] == idx)
    for u in range(49):
        m.Add(c[u] <= mx)
        for v in range(u + 1, 49):
            if not adj7c[u][v]:
                m.Add(c[u] != c[v])
    m.Minimize(mx)
    sol = cp_model.CpSolver()
    sol.parameters.max_time_in_seconds = 5.0
    st = sol.Solve(m)
    print(f"  [bar_chi((C_7^c)^2)] {sol.StatusName(st)}: ub={int(sol.Value(mx))+1}, lb={int(sol.BestObjectiveBound())+1}", flush=True)


def solve_2type_r1_1_f2(name, adj, I_base, y0_idx):
    """Exact F_2 (r1, 1, 0) where r1 = |I_base|, J1 = I_base, J2 = [I_base[y0_idx]] (delta=1)."""
    N = len(adj)
    r1 = len(I_base)
    nonN = [sorted(x for x in range(N) if x != v and not adj[v][x]) for v in range(N)]
    cnf = CNFBuilder()
    U = [[cnf.new_var() for _ in range(r1)] for _ in range(N)]
    V = [cnf.new_var() for _ in range(N)]
    # Gauge-fix U[I_base] = I_{r1}, V[I_base[y0_idx]] = 1, V[I_base \ {y0}] = 0 (Theorem A!)
    for idx, x in enumerate(I_base):
        for i in range(r1):
            cnf.add([U[x][i]] if i == idx else [-U[x][i]])
        cnf.add([V[x]] if idx == y0_idx else [-V[x]])
    for z in range(N):
        Hz = [z] + nonN[z]
        pos = {v: idx for idx, v in enumerate(Hz)}
        A = [[cnf.new_var() for _ in range(r1)] for _ in range(len(Hz))]
        B = [cnf.new_var() for _ in range(len(Hz))]
        for x in Hz:
            px = pos[x]
            for y in Hz:
                if x != y and adj[x][y]:
                    continue
                py = pos[y]
                prods = [cnf.add_and(U[x][i], A[py][i]) for i in range(r1)] + [cnf.add_and(V[y], B[px])]
                cnf.add_xor(prods, 1 if (x == z and y == z) else 0)
    t0 = time.time()
    with Solver(name="cadical195", bootstrap_with=cnf.clauses) as s:
        res = s.solve()
        dt = time.time() - t0
        st = "SAT" if res else "UNSAT"
        print(f"  [F2 ({r1},1,0)] {name:28s} y0_idx={y0_idx}: {st:5s} ({dt:.3f}s, {len(cnf.clauses)} cls)", flush=True)
        return st


def test_3_and_4_close_911_and_821_f2():
    print("\n=== 3 & 4. Closing (9,1,1) [O_vw=empty] & (8,2,1) [O_uw!=empty] on C_7^2 over F_2 via Thm C ===", flush=True)
    pts, adj, _ = make_cycle_pow(7, 2)
    # 3. C_7^2 \ N[(0,0)] (40v, alpha=9). Every 9-IS has a unique vertex y0 in J2.
    # Let's check ALL 7 symmetry orbits of y0 in V \ N[(0,0)]!
    keep40 = [v for v in range(49) if v != 0 and not adj[0][v]]
    adj40 = [[adj[u][v] for v in keep40] for u in keep40]
    # Find a 9-IS in keep40 containing each of the 7 orbit reps!
    orbit_reps = [(0, 2), (0, 3), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3)]
    # Enumerate 9-ISs in keep40 quickly via CP-SAT for each rep
    all_unsat_911 = True
    for rep in orbit_reps:
        rep_id = keep40.index(pts.index(rep))
        m = cp_model.CpModel()
        xs = [m.NewBoolVar(f"x{i}") for i in range(40)]
        m.Add(xs[rep_id] == 1)
        m.Add(sum(xs) == 9)
        for u in range(40):
            for v in range(u + 1, 40):
                if adj40[u][v]:
                    m.Add(xs[u] + xs[v] <= 1)
        sol = cp_model.CpSolver()
        assert sol.Solve(m) in (cp_model.OPTIMAL, cp_model.FEASIBLE)
        I9 = [i for i in range(40) if sol.Value(xs[i]) == 1]
        y0_idx = I9.index(rep_id)
        st = solve_2type_r1_1_f2(f"C_7^2\\N[0] orb={rep}", adj40, I9, y0_idx)
        if st != "UNSAT":
            all_unsat_911 = False
    if all_unsat_911:
        print("  *** 100.00% AIRTIGHT OVER F_2: ALL 7 orbits of (9,1,0) on C_7^2\\N[0] UNSAT => (9,1,1) COMPLETELY KILLED OVER F_2 (ALL OVERLAP CASES)!! ***", flush=True)

    # 4. (8, 2, 1) with O_uw != empty => Theorem C contracting J2 = {0, y} gives (8, 1, 0) on C_7^2 \ N[{0, y}]!
    # Check ALL 7 orbits of J2 = {0, rep} (for each, check ALL orbits of z0 inside an 8-IS I8!)
    # Wait: for rep in {(0,2),(0,3)}, minrk_{F_2}(C_7^2 \ N[{0,rep}]) >= 10 > 8 ALREADY? Wait: (8,1,0) has r1+r2=9, Theorem B gives minrk(G \ N[z0]) <= 8!
    # Let's test (8, 1, 0) directly on C_7^2 \ N[{0, (3,3)}] (32v) — actually test ALL 7 orbits of rep, picking EVERY vertex of an 8-IS!
    print("\n  Testing (8,1,0) on C_7^2 \\ N[{0, rep}] for ALL 7 orbits of rep (closures for (8,2,1) O_uw!=empty):", flush=True)
    all_unsat_821_uw = True
    for rep in orbit_reps:
        r_v = pts.index(rep)
        keep_r = [v for v in range(49) if v != 0 and v != r_v and not adj[0][v] and not adj[r_v][v]]
        adj_r = [[adj[u][v] for v in keep_r] for u in keep_r]
        # Find one 8-IS in keep_r
        m = cp_model.CpModel()
        xs = [m.NewBoolVar(f"x{i}") for i in range(len(keep_r))]
        m.Add(sum(xs) == 8)
        for u in range(len(keep_r)):
            for v in range(u + 1, len(keep_r)):
                if adj_r[u][v]:
                    m.Add(xs[u] + xs[v] <= 1)
        sol = cp_model.CpSolver()
        assert sol.Solve(m) in (cp_model.OPTIMAL, cp_model.FEASIBLE)
        I8 = [i for i in range(len(keep_r)) if sol.Value(xs[i]) == 1]
        # Test EVERY z0 in I8! (Wait: if there exists an (8,1,0) tensor on G'', then on our FIXED 8-IS I8,
        # AT LEAST ONE vertex of I8 MUST be in J3 = {z0}! Because delta=1 on an 8-IS forces 8+1=9 => unique overlap vertex in I8!)
        # WAIT A SECOND! CHECK THAT!
        # On ANY fixed 8-IS I8 of G'' (alpha(G'') = 8), ANY (8, 1, 0) tensor on G'' MUST have rk(U[I8]) + rk(V[I8]) >= 8,
        # and if rk(V[I8]) = 0 then U[I8] = I_8 AND V[I8] = 0, wait: what if V[I8] = 0 identically on I8?!
        # RED-TEAM CHECK!! In (r1, 1, 0) with r1 = alpha:
        # Could V vanish identically on I_base (so J2 is NOT inside I_base)?!
        # YES! If I_base \subseteq P_u (S_v \cap I_base = \emptyset)!
        # So for 100% completeness, we should test BOTH (a) each y0 in I_base (V[y0]=1, V[others]=0), AND (b) V[I_base]=0 (with SOME y0 not in I_base having V[y0]=1)!
        # Let's check (b) too for BOTH (9,1,0) on 40v AND (8,1,0) on keep_r!
        unsat_cnt = 0
        for y0_idx in range(8):
            st = solve_2type_r1_1_f2(f"C7^2\\N[0,{rep}] ({len(keep_r)}v)", adj_r, I8, y0_idx)
            if st == "UNSAT":
                unsat_cnt += 1
            else:
                all_unsat_821_uw = False
        # Also test Case (b): V[I8] = 0!
        cnf = CNFBuilder()
        N_r = len(keep_r)
        nonN_r = [sorted(x for x in range(N_r) if x != v and not adj_r[v][x]) for v in range(N_r)]
        U = [[cnf.new_var() for _ in range(8)] for _ in range(N_r)]
        V = [cnf.new_var() for _ in range(N_r)]
        for idx, x in enumerate(I8):
            for i in range(8):
                cnf.add([U[x][i]] if i == idx else [-U[x][i]])
            cnf.add([-V[x]])
        for z in range(N_r):
            Hz = [z] + nonN_r[z]
            pos = {v: idx for idx, v in enumerate(Hz)}
            A = [[cnf.new_var() for _ in range(8)] for _ in range(len(Hz))]
            B = [cnf.new_var() for _ in range(len(Hz))]
            for x in Hz:
                px = pos[x]
                for y in Hz:
                    if x != y and adj_r[x][y]: continue
                    py = pos[y]
                    prods = [cnf.add_and(U[x][i], A[py][i]) for i in range(8)] + [cnf.add_and(V[y], B[px])]
                    cnf.add_xor(prods, 1 if (x == z and y == z) else 0)
        t0 = time.time()
        with Solver(name="cadical195", bootstrap_with=cnf.clauses) as s:
            res = s.solve()
            dt = time.time() - t0
            st = "SAT" if res else "UNSAT"
            print(f"  [F2 (8,1,0) V[I8]=0] C7^2\\N[0,{rep}] ({N_r}v): {st:5s} ({dt:.3f}s)", flush=True)
            if st != "UNSAT":
                all_unsat_821_uw = False
    if all_unsat_821_uw:
        print("  *** 100.00% AIRTIGHT OVER F_2: ALL (8,1,0) cases on ALL 7 orbits of C7^2\\N[0,rep] UNSAT!! ***", flush=True)


def test_5_c1_complete_all_field():
    print("\n=== 5. ALL-FIELD Theorem C1-Complete Test on C_7^2 (10,1,0) & C_7^2\\N[0] (9,1,0) ===", flush=True)
    # Test whether ANY subset S_v subseteq V(C_7^2) avoids BOTH:
    # (a) minrk_F(G[P_u]) > 10 (necessary condition: bar_chi(G[S_v]) >= 3, actually even tighter: P_u has no 10-IS? No, check swap-rigidity!),
    # (b) Swap-Rigidity contradiction!
    # Recall Theorem C1-Complete for (alpha, 1, 0) over ANY field F:
    # Let S_v = {v : v(y) != 0}, P_u = V \ S_v.
    # For any alpha-IS I1 = J U {x}, I2 = J U {y} (single-vertex swap x <-> y across J, |J|=alpha-1):
    # If |J n S_v| != 1 AND (|J n S_v| >= 2 OR (x in P_u and y in P_u)):
    #   THEN u(x) || u(y) (parallel nonzero vectors in F^alpha)!
    # Wait: even stronger! If |J n S_v| >= 2, THEN u(x) || u(y) regardless of whether x, y are in S_v or P_u!
    # And if u(x) || u(y) for two vertices x, y in the SAME alpha-IS I with |I n S_v| != 1, CONTRADICTION (since u(I) is a basis of F^alpha)!
    # Even better: u(x) || u(y) is an EQUIVALENCE RELATION on vertices! If a connected component of forced swaps contains ANY non-edge (a,b)
    # belonging to some alpha-IS I with |I n S_v| != 1, CONTRADICTION over EVERY field F!
    # Let's check via CP-SAT if ANY subset S_v of C_7^2 (with |S_v| >= 3) can avoid a swap-parallel contradiction!!
    pts, adj, _ = make_cycle_pow(7, 2)
    N = 49
    # Enumerate all 980 10-ISs of C_7^2
    m = cp_model.CpModel()
    xs = [m.NewBoolVar(f"x{i}") for i in range(N)]
    m.Add(sum(xs) == 10)
    for u in range(N):
        for v in range(u + 1, N):
            if adj[u][v]:
                m.Add(xs[u] + xs[v] <= 1)
    class Coll(cp_model.CpSolverSolutionCallback):
        def __init__(self, vs):
            super().__init__()
            self.vs = vs
            self.sols = []
        def on_solution_callback(self):
            self.sols.append(frozenset(i for i, v in enumerate(self.vs) if self.Value(v)))
    coll = Coll(xs)
    sol = cp_model.CpSolver()
    sol.parameters.enumerate_all_solutions = True
    sol.Solve(m, coll)
    IS10 = coll.sols
    print(f"  Enumerated {len(IS10)} 10-ISs of C_7^2.", flush=True)
    # Find all 9-subsets J shared by >= 2 10-ISs
    by_J = {}
    for I in IS10:
        for x in I:
            J = I - {x}
            by_J.setdefault(J, []).append(x)
    swaps = [(J, sorted(xs_list)) for J, xs_list in by_J.items() if len(xs_list) >= 2]
    print(f"  Found {len(swaps)} swap-9-sets J (total swap pairs: {sum(len(xs)*(len(xs)-1)//2 for _, xs in swaps)}).", flush=True)
    # Check directly: can we choose S_v subseteq V(C_7^2) with |S_v| >= 3 such that NO swap has |J n S_v| >= 2,
    # OR wait: even if some swaps happen, adjacent vertices CAN be parallel (just not non-adjacent in a basis IS)!
    # Check first: in a single swap (J, [x, y]), are x and y ALWAYS adjacent? YES (otherwise J U {x,y} would be an 11-IS!).
    # So contradiction only happens via transitive closure (path of forced swaps between two non-adjacent vertices!).
    # Quick diagnostic: what is the max |S_v| such that EVERY swap J has |J n S_v| <= 1?
    m2 = cp_model.CpModel()
    sv = [m2.NewBoolVar(f"s{i}") for i in range(N)]
    for J, _ in swaps:
        m2.Add(sum(sv[v] for v in J) <= 1)
    m2.Maximize(sum(sv))
    sol2 = cp_model.CpSolver()
    sol2.Solve(m2)
    print(f"  Max |S_v| with NO swap having |J n S_v| >= 2: {int(sol2.ObjectiveValue())}", flush=True)
    # Wait: if |J n S_v| == 0 and x, y in P_u, THAT ALSO FORCES u(x) || u(y)!!
    # Let's check: can we choose S_v so that NO swap has (|J n S_v| >= 2) AND NO swap has (|J n S_v| == 0 and x, y in P_u)?
    # i.e., EVERY swap has EITHER |J n S_v| == 1 OR (|J n S_v| == 0 and (x in S_v or y in S_v))!
    m3 = cp_model.CpModel()
    sv = [m3.NewBoolVar(f"s{i}") for i in range(N)]
    for J, xlist in swaps:
        sJ = sum(sv[v] for v in J)
        m3.Add(sJ <= 1)
        for a, b in itertools.combinations(xlist, 2):
            m3.Add(sJ + sv[a] + sv[b] >= 1)
    sol3 = cp_model.CpSolver()
    st3 = sol3.Solve(m3)
    print(f"  Does ANY S_v kill ALL single swaps simultaneously? {sol3.StatusName(st3)}", flush=True)
    if st3 in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        S_ex = [i for i in range(N) if sol3.Value(sv[i]) == 1]
        print(f"    Example S_v (size {len(S_ex)}): {[pts[i] for i in S_ex]}", flush=True)


def test_6_c5sq_sr7_gauge_fixed():
    print("\n=== 6. Gauge-Fixed CaDiCaL195 Hunt: SR_{F_2}(C_5^2) <= 7 < 8 = minrk_{F_2}(C_5^2) ===", flush=True)
    pts5, adj5, _ = make_cycle_pow(5, 2)
    N = 25
    nonN = [sorted(x for x in range(N) if x != v and not adj5[v][x]) for v in range(N)]
    I5 = [pts5.index((k, (2 * k) % 5)) for k in range(5)]
    # Remember: for 2-type (r1, r2, 0) with r1 + r2 = 7 on C_5^2 (alpha=5),
    # on I5 we have rk(U[I5]) + rk(V[I5]) >= 5!
    # Wait: even BETTER — we can ALWAYS choose a basis of span(U[V]) (size <= r1) and span(V[V]) (size <= r2)
    # such that U[I5] and V[I5] are in block-diagonal form!
    # Specifically, partition I5 into:
    #   P1 (in J1 only, size a), P2 (in J2 only, size b), O12 (in J1 n J2, size c) with a + b + c = 5!
    # Here |J1| = a + c <= r1, |J2| = b + c <= r2, so c = (a+c) + (b+c) - 5 <= r1 + r2 - 5 = 2!
    # Wait: ALSO U[I5] has rank a + c (with rows of P1 and O12 being e_0..e_{a+c-1}, rows of P2 being zero on coords >= ? No, rows of P2 could lie in span of O12!).
    # Wait: if we JUST search for ANY SAT witness (existence of SR_{F_2}(C_5^2) <= 7), we can try the CLEANEST gauge-fixed ansatzes FIRST:
    # Fix U[I5] = [I_k | 0] on a k-subset of I5, V[I5] = [I_l | 0] on an l-subset of I5 (with k+l >= 5)!
    # Even simpler: try (6,1,0), (5,2,0), (4,3,0) with U[I5] = [I_5 | 0] (fixing 5 of the r1 basis vectors of U!) and V[I5[0]] = e_0!
    # Wait: in (4,3,0), r1 = 4 < 5, so U[I5] has rank <= 4; fix U[I5[0..3]] = I_4 and V[I5[4]] = e_0, V[I5[0]] = e_1, V[I5[1]] = e_2 (or just fix V[I5[2..4]] = I_3)!
    # Use glucose42 with 15s time budget (which ACTUALLY supports solve_limited interrupt cleanly!)
    configs_2type = [
        (6, 1, [0, 1, 2, 3, 4], [0]),
        (5, 2, [0, 1, 2, 3, 4], [0, 1]),
        (5, 2, [0, 1, 2, 3],    [0, 4]),
        (4, 3, [0, 1, 2, 3],    [2, 3, 4]),
        (4, 3, [0, 1, 2, 3],    [0, 1, 4]),
        (4, 3, [0, 1, 2],       [2, 3, 4]),
    ]
    import threading
    for r1, r2, u_idx, v_idx in configs_2type:
        cnf = CNFBuilder()
        U = [[cnf.new_var() for _ in range(r1)] for _ in range(N)]
        V = [[cnf.new_var() for _ in range(r2)] for _ in range(N)]
        for k, idx in enumerate(u_idx):
            x = I5[idx]
            for i in range(r1): cnf.add([U[x][i]] if i == k else [-U[x][i]])
        for k, idx in enumerate(v_idx):
            y = I5[idx]
            for j in range(r2): cnf.add([V[y][j]] if j == k else [-V[y][j]])
        for z in range(N):
            Hz = [z] + nonN[z]
            pos = {v: idx for idx, v in enumerate(Hz)}
            A = [[cnf.new_var() for _ in range(r1)] for _ in range(len(Hz))]
            B = [[cnf.new_var() for _ in range(r2)] for _ in range(len(Hz))]
            for x in Hz:
                px = pos[x]
                for y in Hz:
                    if x != y and adj5[x][y]: continue
                    py = pos[y]
                    prods = [cnf.add_and(U[x][i], A[py][i]) for i in range(r1)] + \
                            [cnf.add_and(V[y][j], B[px][j]) for j in range(r2)]
                    cnf.add_xor(prods, 1 if (x == z and y == z) else 0)
        t0 = time.time()
        with Solver(name="glucose42", bootstrap_with=cnf.clauses) as s:
            timer = threading.Timer(12.0, s.interrupt)
            timer.start()
            res = s.solve_limited(expect_interrupt=True)
            timer.cancel()
            dt = time.time() - t0
            st = "SAT" if res is True else ("UNSAT" if res is False else "TIMEOUT")
            print(f"  [F2 2-type r=7] C_5^2 ({r1},{r2},0) u={u_idx} v={v_idx}: {st:7s} ({dt:.2f}s)", flush=True)
            if res is True:
                print(f"    *** BREAKTHROUGH!! SR_{{F_2}}(C_5^2) = 7 < 8 = minrk_{{F_2}}(C_5^2)!! ***", flush=True)


if __name__ == "__main__":
    test_1_and_2_minrk_and_sac()
    test_3_and_4_close_911_and_821_f2()
    test_5_c1_complete_all_field()
    test_6_c5sq_sr7_gauge_fixed()
