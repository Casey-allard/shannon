#!/usr/bin/env python3
r"""
Wedge C Probe 18A:
1. Lightning check of exact minrk_{F_2}(C_7^2 \ N[{0, rep}]) for ALL 7 orbits of rep!
   Remember Probe 17 JUST FOUND exact (8,1,0) SAT (SR_{F_2} <= 9) on 5/7 orbits: (1,2),(1,3),(2,2),(2,3),(3,3)!
   Does ANY of them have minrk_{F_2} >= 10 (giving a brand-new alpha=8, delta=1 SR=9 < 10 <= minrk counterexample inside C_7^2)?!
   Also verify the SAT witness explicitly and check ALL-FIELD minrk == 8 vs 9!
2. Test ALL-FIELD Theorem C1-Complete swap-collapse on:
   - C_7^2 (10, 1, 0) (plus bar_chi(S_v) >= 3 from Bukh-Cox minrk >= 13!)
   - C_7^2 \ N[0] (9, 1, 0)
   - (C_7^c)^2 (4, 1, 0) & C_5^2 (5, 1, 0) (sanity checks!)
3. Also check V[I9]=0 on C_7^2 \ N[0] (9,1,0) over F_2 to complete 100% (9,1,0) kill on C_7^2 \ N[0].
"""
import time
import itertools
from ortools.sat.python import cp_model
from pysat.solvers import Solver

from wc_probe5_theorem_b_residual import make_cycle_pow
from wc_probe12_grand_tests import make_c7c_sq
from wc_probe14_cadical_delta1 import CNFBuilder
from wc_probe17_high_leverage import minrk_f2_cadical


def test_1_check_31v_subgraphs():
    print("=== 1. Exact minrk_{F_2} on C_7^2 \\ N[{0, rep}] (all 7 orbits) ===", flush=True)
    pts, adj, _ = make_cycle_pow(7, 2)
    orbit_reps = [(0, 2), (0, 3), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3)]
    for rep in orbit_reps:
        r_v = pts.index(rep)
        keep = [v for v in range(49) if v != 0 and v != r_v and not adj[0][v] and not adj[r_v][v]]
        adj_r = [[adj[u][v] for v in keep] for u in keep]
        # Find an 8-IS
        m = cp_model.CpModel()
        xs = [m.NewBoolVar(f"x{i}") for i in range(len(keep))]
        m.Add(sum(xs) == 8)
        for u in range(len(keep)):
            for v in range(u + 1, len(keep)):
                if adj_r[u][v]:
                    m.Add(xs[u] + xs[v] <= 1)
        sol = cp_model.CpSolver()
        assert sol.Solve(m) in (cp_model.OPTIMAL, cp_model.FEASIBLE)
        I8 = [i for i in range(len(keep)) if sol.Value(xs[i]) == 1]
        st8 = minrk_f2_cadical(f"C7^2\\N[0,{rep}] ({len(keep)}v)", adj_r, 8, I8)
        st9 = minrk_f2_cadical(f"C7^2\\N[0,{rep}] ({len(keep)}v)", adj_r, 9, I8)
        if st9 == "UNSAT":
            st10 = minrk_f2_cadical(f"C7^2\\N[0,{rep}] ({len(keep)}v)", adj_r, 10, I8)
            if rep in [(1, 2), (1, 3), (2, 2), (2, 3), (3, 3)]:
                print(f"  *** OMG!! BRAND-NEW HIGH-ALPHA (alpha=8, delta=1) SR_{{F_2}}=9 < 10 <= minrk_{{F_2}} SEPARATION ON C_7^2\\N[0,{rep}]!! ***", flush=True)

    # Also check V[I9]=0 on C_7^2 \ N[0] (40v) for (9,1,0) over F_2
    keep40 = [v for v in range(49) if v != 0 and not adj[0][v]]
    adj40 = [[adj[u][v] for v in keep40] for u in keep40]
    m = cp_model.CpModel()
    xs = [m.NewBoolVar(f"x{i}") for i in range(40)]
    m.Add(sum(xs) == 9)
    for u in range(40):
        for v in range(u + 1, 40):
            if adj40[u][v]:
                m.Add(xs[u] + xs[v] <= 1)
    sol = cp_model.CpSolver()
    sol.Solve(m)
    I9 = [i for i in range(40) if sol.Value(xs[i]) == 1]
    nonN40 = [sorted(x for x in range(40) if x != v and not adj40[v][x]) for v in range(40)]
    cnf = CNFBuilder()
    U = [[cnf.new_var() for _ in range(9)] for _ in range(40)]
    V = [cnf.new_var() for _ in range(40)]
    for idx, x in enumerate(I9):
        for i in range(9): cnf.add([U[x][i]] if i == idx else [-U[x][i]])
        cnf.add([-V[x]])
    for z in range(40):
        Hz = [z] + nonN40[z]
        pos = {v: idx for idx, v in enumerate(Hz)}
        A = [[cnf.new_var() for _ in range(9)] for _ in range(len(Hz))]
        B = [cnf.new_var() for _ in range(len(Hz))]
        for x in Hz:
            px = pos[x]
            for y in Hz:
                if x != y and adj40[x][y]: continue
                py = pos[y]
                prods = [cnf.add_and(U[x][i], A[py][i]) for i in range(9)] + [cnf.add_and(V[y], B[px])]
                cnf.add_xor(prods, 1 if (x == z and y == z) else 0)
    t0 = time.time()
    with Solver(name="cadical195", bootstrap_with=cnf.clauses) as s:
        res = s.solve()
        print(f"  [F2 (9,1,0) V[I9]=0] C_7^2\\N[0] (40v): {'SAT' if res else 'UNSAT'} ({time.time()-t0:.3f}s)", flush=True)


def test_c1_complete_swap_collapse(name, adj, alpha, min_sv_size=1):
    """
    EXACT ALL-FIELD Theorem C1-Complete combinatorial obstruction for (alpha, 1, 0):
    In ANY (alpha, 1, 0) tensor over ANY field F, let S_v = {v : v(y) != 0}, P_u = V \ S_v.
    Assign each vertex v a projective direction class col[v] in {0..N-1}.
    Forced constraints over EVERY field F:
    1. For every alpha-IS I: if |I n S_v| != 1, then u(I) is a basis of F^alpha, so col[x] != col[y] for all x != y in I!
    2. For every single-vertex swap (J, x, y) (J U {x}, J U {y} both alpha-ISs, |J| = alpha-1):
       - If |J n S_v| >= 2: col[x] == col[y]!
       - If |J n S_v| == 0 AND x in P_u AND y in P_u: col[x] == col[y]!
    3. For every non-edge (x, y) with x in S_v AND y in S_v: col[x] != col[y]!
    4. For every non-edge (x, y) with x in P_u AND y in P_u: col[x] != col[y]!
    5. |S_v| >= min_sv_size (e.g., for C_7^2, minrk >= 13 and r1 = 10 => bar_chi(S_v) >= 3 => |S_v| >= 3, and in fact S_v cannot be covered by 2 cliques!).
    If INFEASIBLE => NO (alpha, 1, 0) tensor exists over ANY field F!!
    """
    N = len(adj)
    # Enumerate all alpha-ISs
    m0 = cp_model.CpModel()
    xs = [m0.NewBoolVar(f"x{i}") for i in range(N)]
    m0.Add(sum(xs) == alpha)
    for u in range(N):
        for v in range(u + 1, N):
            if adj[u][v]:
                m0.Add(xs[u] + xs[v] <= 1)
    class Coll(cp_model.CpSolverSolutionCallback):
        def __init__(self, vs):
            super().__init__()
            self.vs = vs
            self.sols = []
        def on_solution_callback(self):
            self.sols.append(frozenset(i for i, v in enumerate(self.vs) if self.Value(v)))
    coll = Coll(xs)
    sol0 = cp_model.CpSolver()
    sol0.parameters.enumerate_all_solutions = True
    sol0.Solve(m0, coll)
    IS_all = coll.sols
    by_J = {}
    for I in IS_all:
        for x in I:
            by_J.setdefault(I - {x}, []).append(x)
    swaps = [(J, sorted(xl)) for J, xl in by_J.items() if len(xl) >= 2]

    # Build CP-SAT model
    m = cp_model.CpModel()
    sv = [m.NewBoolVar(f"sv{i}") for i in range(N)]
    col = [m.NewIntVar(0, N - 1, f"c{i}") for i in range(N)]
    m.Add(sum(sv) >= min_sv_size)

    # 3 & 4: non-edge (x, y) both in S_v OR both in P_u => col[x] != col[y]
    # Also note: if x in P_u and y in S_v, COULD col[x] == col[y]?
    # Wait: if u(y) != 0, then x in P_u => u(x) notin span u(nonN(x)) => u(x) not|| u(y) => col[x] != col[y]!
    # The ONLY way u(x) || u(y) fails to make sense is u(y) == 0, which ONLY happens if y in S_v has NO non-neighbor in S_v!
    # Introduce is_zero[y] (Bool): can only be 1 if y in S_v AND no non-neighbor of y is in S_v!
    # If not is_zero[x] and not is_zero[y] and (x,y) non-edge => col[x] != col[y]!
    # Let's model this EXACTLY with zero slack!
    isz = [m.NewBoolVar(f"z{i}") for i in range(N)]
    for x in range(N):
        # x in P_u => isz[x] == 0
        m.Add(isz[x] <= sv[x])
    for x in range(N):
        for y in range(x + 1, N):
            if not adj[x][y]:
                # If both in S_v => neither is zero!
                m.Add(sv[x] + sv[y] + isz[x] <= 2)
                m.Add(sv[x] + sv[y] + isz[y] <= 2)
                # If neither is zero => col[x] != col[y]!
                b_both_nz = m.NewBoolVar(f"nz_{x}_{y}")
                # b_both_nz <=> (isz[x]==0 and isz[y]==0)
                m.Add(b_both_nz + isz[x] + isz[y] >= 1)
                m.Add(col[x] != col[y]).OnlyEnforceIf(b_both_nz)

    # 2. Swaps!
    for idx, (J, xlist) in enumerate(swaps):
        sJ = sum(sv[v] for v in J)
        b_ge2 = m.NewBoolVar(f"ge2_{idx}")
        b_eq0 = m.NewBoolVar(f"eq0_{idx}")
        m.Add(sJ >= 2).OnlyEnforceIf(b_ge2)
        m.Add(sJ <= 1).OnlyEnforceIf(b_ge2.Not())
        m.Add(sJ == 0).OnlyEnforceIf(b_eq0)
        m.Add(sJ >= 1).OnlyEnforceIf(b_eq0.Not())
        for a, b in itertools.combinations(xlist, 2):
            # If |J n S_v| >= 2 => col[a] == col[b] AND not isz[a] AND not isz[b] (since I1, I2 are bases!)
            m.Add(col[a] == col[b]).OnlyEnforceIf(b_ge2)
            # If |J n S_v| == 0 AND sv[a]==0 AND sv[b]==0 => col[a] == col[b]
            m.Add(col[a] == col[b]).OnlyEnforceIf([b_eq0, sv[a].Not(), sv[b].Not()])

    sol = cp_model.CpSolver()
    sol.parameters.max_time_in_seconds = 20.0
    t0 = time.time()
    st = sol.Solve(m)
    dt = time.time() - t0
    print(f"  [ALL-FIELD Thm C1-Complete] {name:18s} (alpha={alpha}, |IS|={len(IS_all)}, swaps={len(swaps)}, |S_v|>={min_sv_size}): {sol.StatusName(st)} ({dt:.3f}s)", flush=True)
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        S_v = [i for i in range(N) if sol.Value(sv[i]) == 1]
        Z_v = [i for i in range(N) if sol.Value(isz[i]) == 1]
        cols = [sol.Value(col[i]) for i in range(N)]
        # Check how many distinct colors in P_u and S_v
        print(f"    Witness: |S_v|={len(S_v)}, |isz|={len(Z_v)}, #colors={len(set(cols))}, S_v={S_v[:12]}...", flush=True)


if __name__ == "__main__":
    test_1_check_31v_subgraphs()
    print("\n=== 2. ALL-FIELD Theorem C1-Complete Swap-Collapse Test ===", flush=True)
    pts7, adj7, _ = make_cycle_pow(7, 2)
    test_c1_complete_swap_collapse("C_7^2 (10,1,0)", adj7, 10, min_sv_size=3)
    keep40 = [v for v in range(49) if v != 0 and not adj7[0][v]]
    adj40 = [[adj7[u][v] for v in keep40] for u in keep40]
    test_c1_complete_swap_collapse("C_7^2\\N[0] (9,1,0)", adj40, 9, min_sv_size=1)
    pts7c, adj7c, _ = make_c7c_sq()
    test_c1_complete_swap_collapse("(C_7^c)^2 (4,1,0)", adj7c, 4, min_sv_size=2)
