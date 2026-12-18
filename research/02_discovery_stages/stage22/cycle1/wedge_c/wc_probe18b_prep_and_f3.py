#!/usr/bin/env python3
r"""
Wedge C Probe 18B (Part 1 — Fast Structural Prep + F_3 (C_7^c)^2 + C_7^2\N[0] All-Field Check):
1. Find the MOST SYMMETRIC 10-IS I* of C_7^2 and count Stab(I*)-orbits of vertices y0 and unordered pairs {x0, y0}!
2. Check ALL-FIELD Theorem C1-Complete on C_7^2 \ N[0] (9,1,0) when bar_chi(S_v) >= 2 (i.e., S_v not a clique)!
   Also check ALL-FIELD minrk == 9 on (C_7^2 \ N[0]) \ K for every 4-clique K!
   (If BOTH fail => (9, 1, 1) on C_7^2 is 100% KILLED OVER EVERY FIELD F, ALL OVERLAP CASES!!)
3. Exact F_3 2-bit SAT check of minrk_{F_3}((C_7^c)^2) AND SR_{F_3}((C_7^c)^2) <= 5 (char != 2 confirmation!!).
"""
import time
import itertools
from ortools.sat.python import cp_model
from pysat.solvers import Solver

from wc_probe5_theorem_b_residual import make_cycle_pow
from wc_probe12_grand_tests import make_c7c_sq
from wc_probe14_cadical_delta1 import CNFBuilder


def c7sq_automorphisms():
    """All 392 automorphisms of C_7^2 = D_7 wr S_2 as permutations of 0..48."""
    pts, adj, _ = make_cycle_pow(7, 2)
    idx = {p: i for i, p in enumerate(pts)}
    auts = []
    for a1 in range(7):
        for s1 in (1, -1):
            for a2 in range(7):
                for s2 in (1, -1):
                    for swap in (False, True):
                        perm = [0] * 49
                        for i, (x, y) in enumerate(pts):
                            nx = (s1 * x + a1) % 7
                            ny = (s2 * y + a2) % 7
                            if swap:
                                nx, ny = ny, nx
                            perm[i] = idx[(nx, ny)]
                        auts.append(perm)
    return pts, adj, auts


def test_1_c7sq_is_orbits():
    print("=== 1. Symmetries of 10-ISs in C_7^2 ===", flush=True)
    pts, adj, auts = c7sq_automorphisms()
    # Enumerate all 980 10-ISs
    m = cp_model.CpModel()
    xs = [m.NewBoolVar(f"x{i}") for i in range(49)]
    m.Add(sum(xs) == 10)
    for u in range(49):
        for v in range(u + 1, 49):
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
    IS10 = set(coll.sols)
    seen = set()
    best_I = None
    best_stab = []
    for I in IS10:
        if I in seen:
            continue
        orb = {frozenset(p[v] for v in I) for p in auts}
        seen |= orb
        stab = [p for p in auts if frozenset(p[v] for v in I) == I]
        # Count vertex orbits and unordered pair orbits inside I
        I_l = sorted(I)
        v_orbs = []
        v_seen = set()
        for v in I_l:
            if v in v_seen: continue
            o = {p[v] for p in stab}
            v_seen |= o
            v_orbs.append(sorted(o))
        p_orbs = []
        p_seen = set()
        for a, b in itertools.combinations(I_l, 2):
            if (a, b) in p_seen: continue
            o = {tuple(sorted((p[a], p[b]))) for p in stab}
            p_seen |= o
            p_orbs.append((a, b, len(o)))
        print(f"  10-IS orbit: size={len(orb):3d}, |Stab|={len(stab):2d}, v_orbs={len(v_orbs)}, pair_orbs={len(p_orbs)}", flush=True)
        if len(stab) > len(best_stab):
            best_I = I_l
            best_stab = stab
    # Print details of most symmetric 10-IS!
    print(f"  Most symmetric 10-IS (|Stab|={len(best_stab)}): {[pts[v] for v in best_I]}", flush=True)
    # Check which pair orbits belong to Theorem B killed orbits (0,2) and (0,3)!
    p_seen = set()
    killed_orbs = 0
    open_orbs = []
    for a, b in itertools.combinations(best_I, 2):
        if (a, b) in p_seen: continue
        o = {tuple(sorted((p[a], p[b]))) for p in best_stab}
        p_seen |= o
        dx = min((pts[a][0] - pts[b][0]) % 7, (pts[b][0] - pts[a][0]) % 7)
        dy = min((pts[a][1] - pts[b][1]) % 7, (pts[b][1] - pts[a][1]) % 7)
        diff = tuple(sorted((dx, dy)))
        if diff in ((0, 2), (0, 3)):
            killed_orbs += 1
        else:
            open_orbs.append((best_I.index(a), best_I.index(b), diff, len(o)))
    print(f"  Pair orbits in best_I: {killed_orbs} already killed by Thm B ((0,2),(0,3)); {len(open_orbs)} open: {open_orbs}", flush=True)


def test_2_c7sq_minus_n0_allfield():
    print("\n=== 2. ALL-FIELD Check of (9,1,0) on C_7^2 \\ N[0] (Closes (9,1,1) Over ALL Fields?!) ===", flush=True)
    pts, adj, _ = make_cycle_pow(7, 2)
    keep40 = [v for v in range(49) if v != 0 and not adj[0][v]]
    adj40 = [[adj[u][v] for v in keep40] for u in keep40]
    # Check A: Does Theorem C1-Complete on C_7^2 \ N[0] become INFEASIBLE if S_v is NOT a clique (i.e., S_v contains >= 1 non-edge)?
    m0 = cp_model.CpModel()
    xs = [m0.NewBoolVar(f"x{i}") for i in range(40)]
    m0.Add(sum(xs) == 9)
    for u in range(40):
        for v in range(u + 1, 40):
            if adj40[u][v]: m0.Add(xs[u] + xs[v] <= 1)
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

    m = cp_model.CpModel()
    sv = [m.NewBoolVar(f"sv{i}") for i in range(40)]
    col = [m.NewIntVar(0, 39, f"c{i}") for i in range(40)]
    isz = [m.NewBoolVar(f"z{i}") for i in range(40)]
    for x in range(40): m.Add(isz[x] <= sv[x])
    # Require S_v to NOT be a clique: at least one non-edge (x,y) has sv[x]==1 and sv[y]==1!
    ne_in_sv = []
    for x in range(40):
        for y in range(x + 1, 40):
            if not adj40[x][y]:
                b_ne = m.NewBoolVar(f"ne_{x}_{y}")
                m.Add(b_ne <= sv[x])
                m.Add(b_ne <= sv[y])
                m.Add(b_ne >= sv[x] + sv[y] - 1)
                ne_in_sv.append(b_ne)
                m.Add(sv[x] + sv[y] + isz[x] <= 2)
                m.Add(sv[x] + sv[y] + isz[y] <= 2)
                b_nz = m.NewBoolVar(f"nz_{x}_{y}")
                m.Add(b_nz + isz[x] + isz[y] >= 1)
                m.Add(col[x] != col[y]).OnlyEnforceIf(b_nz)
    m.Add(sum(ne_in_sv) >= 1)
    for idx, (J, xlist) in enumerate(swaps):
        sJ = sum(sv[v] for v in J)
        b_ge2 = m.NewBoolVar(f"ge2_{idx}")
        b_eq0 = m.NewBoolVar(f"eq0_{idx}")
        m.Add(sJ >= 2).OnlyEnforceIf(b_ge2)
        m.Add(sJ <= 1).OnlyEnforceIf(b_ge2.Not())
        m.Add(sJ == 0).OnlyEnforceIf(b_eq0)
        m.Add(sJ >= 1).OnlyEnforceIf(b_eq0.Not())
        for a, b in itertools.combinations(xlist, 2):
            m.Add(col[a] == col[b]).OnlyEnforceIf(b_ge2)
            m.Add(col[a] == col[b]).OnlyEnforceIf([b_eq0, sv[a].Not(), sv[b].Not()])
    sol = cp_model.CpSolver()
    sol.parameters.max_time_in_seconds = 15.0
    t0 = time.time()
    st = sol.Solve(m)
    print(f"  [ALL-FIELD Thm C1-Complete on C_7^2\\N[0] with S_v NOT a clique]: {sol.StatusName(st)} ({time.time()-t0:.3f}s)", flush=True)

    # Check B: If S_v IS a clique K of C_7^2 \ N[0], then P_u = (C_7^2 \ N[0]) \ K must have minrk_F <= 9!
    # Check ALL-FIELD(rk == 9) on (C_7^2 \ N[0]) \ K for ALL maximal cliques K of C_7^2 \ N[0] (just 2x2 squares)!
    from wc_probe5_theorem_b_residual import all_field_rk_eq_alpha_sat
    # Find all maximal cliques of adj40 (2x2 boxes in Z_7^2 not hitting N[0])
    cliques = []
    for x in range(7):
        for y in range(7):
            box = [pts.index(((x + dx) % 7, (y + dy) % 7)) for dx in (0, 1) for dy in (0, 1)]
            in40 = [keep40.index(v) for v in box if v in keep40]
            if in40:
                cliques.append(frozenset(in40))
    # Keep maximal cliques
    max_clqs = [sorted(c) for c in set(cliques) if not any(c < c2 for c2 in cliques)]
    print(f"  Checking ALL-FIELD(rk == 9) on (C_7^2\\N[0]) \\ K for all {len(max_clqs)} maximal cliques K:", flush=True)
    sat_cnt = 0
    for K in max_clqs:
        rem = [v for v in range(40) if v not in K]
        adj_rem = [[adj40[u][v] for v in rem] for u in rem]
        # Check alpha of adj_rem
        m_a = cp_model.CpModel()
        x_a = [m_a.NewBoolVar(f"a{i}") for i in range(len(rem))]
        for u in range(len(rem)):
            for v in range(u + 1, len(rem)):
                if adj_rem[u][v]: m_a.Add(x_a[u] + x_a[v] <= 1)
        m_a.Maximize(sum(x_a))
        s_a = cp_model.CpSolver()
        s_a.Solve(m_a)
        alp = int(s_a.ObjectiveValue())
        if alp < 9:
            sat_cnt += 1
            continue
        I9 = [i for i in range(len(rem)) if s_a.Value(x_a[i]) == 1]
        ok = all_field_rk_eq_alpha_sat(adj_rem, I9)
        if ok:
            sat_cnt += 1
    print(f"  Maximal cliques K allowing ALL-FIELD(rk<=9) on (C_7^2\\N[0])\\K: {sat_cnt}/{len(max_clqs)}", flush=True)
    if st == cp_model.INFEASIBLE and sat_cnt == 0:
        print("  *** OMG!! (9, 1, 0) ON C_7^2\\N[0] IS 100% IMPOSSIBLE OVER EVERY FIELD F => (9, 1, 1) ON C_7^2 KILLED OVER EVERY FIELD F (ALL OVERLAPS)!! ***", flush=True)


# F_3 2-bit SAT encoder: represent x in {0, 1, 2} = F_3 by 2 bits (x0, x1) with forbidden (1, 1):
# 0 -> (0,0), 1 -> (1,0), 2 -> (0,1).
class F3CNFBuilder(CNFBuilder):
    def new_f3(self):
        b0, b1 = self.new_var(), self.new_var()
        self.add([-b0, -b1])  # forbid (1,1)
        return (b0, b1)

    def fix_f3(self, v, val):
        b0, b1 = v
        if val == 0:
            self.add([-b0]); self.add([-b1])
        elif val == 1:
            self.add([b0]); self.add([-b1])
        else:
            self.add([-b0]); self.add([b1])

    def mul_f3(self, a, b):
        # Product c = a * b mod 3:
        # c=1 iff (a=1,b=1) or (a=2,b=2); c=2 iff (a=1,b=2) or (a=2,b=1)
        a0, a1 = a; b0, b1 = b
        c0, c1 = self.new_var(), self.new_var()
        # Truth table over 9 valid inputs (a,b) in {0,1,2}^2:
        vals = [(0, 0, 0), (1, 0, 1), (0, 1, 2)]
        for va0, va1, va in vals:
            for vb0, vb1, vb in vals:
                vc = (va * vb) % 3
                vc0, vc1 = (1, 0) if vc == 1 else ((0, 1) if vc == 2 else (0, 0))
                pre = [(-a0 if va0 else a0), (-a1 if va1 else a1), (-b0 if vb0 else b0), (-b1 if vb1 else b1)]
                self.add(pre + ([c0] if vc0 else [-c0]))
                self.add(pre + ([c1] if vc1 else [-c1]))
        return (c0, c1)

    def add2_f3(self, a, b):
        a0, a1 = a; b0, b1 = b
        c0, c1 = self.new_var(), self.new_var()
        vals = [(0, 0, 0), (1, 0, 1), (0, 1, 2)]
        for va0, va1, va in vals:
            for vb0, vb1, vb in vals:
                vc = (va + vb) % 3
                vc0, vc1 = (1, 0) if vc == 1 else ((0, 1) if vc == 2 else (0, 0))
                pre = [(-a0 if va0 else a0), (-a1 if va1 else a1), (-b0 if vb0 else b0), (-b1 if vb1 else b1)]
                self.add(pre + ([c0] if vc0 else [-c0]))
                self.add(pre + ([c1] if vc1 else [-c1]))
        return (c0, c1)

    def sum_eq_f3(self, terms, rhs):
        acc = terms[0]
        for t in terms[1:]:
            acc = self.add2_f3(acc, t)
        self.fix_f3(acc, rhs)


def test_3_f3_c7c_sq():
    print("\n=== 3. Exact F_3 (char != 2) Verification on (C_7^c)^2 (minrk_{F_3} & SR_{F_3} <= 5) ===", flush=True)
    pts7c, adj7c, _ = make_c7c_sq()
    N = 49
    I4 = [pts7c.index(p) for p in [(0, 0), (0, 1), (1, 0), (1, 1)]]
    nonN = [sorted(x for x in range(N) if x != v and not adj7c[v][x]) for v in range(N)]

    # 3a. minrk_{F_3}((C_7^c)^2) <= 5, 6, 7
    for r in [5, 6, 7]:
        cnf = F3CNFBuilder()
        U = [[cnf.new_f3() for _ in range(r)] for _ in range(N)]
        V = [[cnf.new_f3() for _ in range(r)] for _ in range(N)]
        for idx, x in enumerate(I4):
            for i in range(r):
                cnf.fix_f3(U[x][i], 1 if i == idx else 0)
                cnf.fix_f3(V[x][i], 1 if i == idx else 0)
        for x in range(N):
            for y in range(N):
                if x != y and adj7c[x][y]: continue
                prods = [cnf.mul_f3(U[x][i], V[y][i]) for i in range(r)]
                cnf.sum_eq_f3(prods, 1 if x == y else 0)
        t0 = time.time()
        with Solver(name="cadical195", bootstrap_with=cnf.clauses) as s:
            res = s.solve()
            print(f"  [minrk_F3 <= {r}] (C_7^c)^2 (49v): {'SAT' if res else 'UNSAT':5s} ({time.time()-t0:.3f}s, {len(cnf.clauses)} cls)", flush=True)
            if res:
                break

    # 3b. 2-type (3, 2, 0) on (C_7^c)^2 over F_3! (Both orbits of J2 inside I4: [0,1] and [0,3]!)
    # Remember (4,1,0) is ALREADY killed over ALL fields by Theorem C1-Complete above!!
    # So for 2-type on (C_7^c)^2 over F_3, ONLY (3,2,0) needs checking!!
    for j2_idx, j1_idx in [([0, 1], [0, 2, 3]), ([0, 3], [0, 1, 2])]:
        J1 = [I4[k] for k in j1_idx]
        J2 = [I4[k] for k in j2_idx]
        cnf = F3CNFBuilder()
        U = [[cnf.new_f3() for _ in range(3)] for _ in range(N)]
        V = [[cnf.new_f3() for _ in range(2)] for _ in range(N)]
        for idx, x in enumerate(J1):
            for i in range(3): cnf.fix_f3(U[x][i], 1 if i == idx else 0)
        for idx, y in enumerate(J2):
            for j in range(2): cnf.fix_f3(V[y][j], 1 if j == idx else 0)
        # Theorem A gauge-fixing on I4: x in J1[1:] => V[x][1] = 0; y in J2[1:] => U[y][1..2] = 0
        for x in J1[1:]:
            cnf.fix_f3(V[x][1], 0)
        for y in J2[1:]:
            cnf.fix_f3(U[y][1], 0); cnf.fix_f3(U[y][2], 0)
        for z in range(N):
            Hz = [z] + nonN[z]
            pos = {v: idx for idx, v in enumerate(Hz)}
            A = [[cnf.new_f3() for _ in range(3)] for _ in range(len(Hz))]
            B = [[cnf.new_f3() for _ in range(2)] for _ in range(len(Hz))]
            for x in Hz:
                px = pos[x]
                for y in Hz:
                    if x != y and adj7c[x][y]: continue
                    py = pos[y]
                    prods = [cnf.mul_f3(U[x][i], A[py][i]) for i in range(3)] + \
                            [cnf.mul_f3(V[y][j], B[px][j]) for j in range(2)]
                    cnf.sum_eq_f3(prods, 1 if (x == z and y == z) else 0)
        t0 = time.time()
        with Solver(name="cadical195", bootstrap_with=cnf.clauses) as s:
            res = s.solve()
            print(f"  [F3 2-type (3,2,0)] (C_7^c)^2 J2={j2_idx}: {'SAT' if res else 'UNSAT':5s} ({time.time()-t0:.2f}s, {len(cnf.clauses)} cls)", flush=True)


if __name__ == "__main__":
    import os
    print(f"CPU count: {os.cpu_count()}", flush=True)
    test_3_f3_c7c_sq()
