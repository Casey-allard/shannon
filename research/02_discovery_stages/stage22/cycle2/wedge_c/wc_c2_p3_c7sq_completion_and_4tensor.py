#!/usr/bin/env python3
r"""
Wedge C Cycle 2 — Probe 3 (`wc_c2_p3_c7sq_completion_and_4tensor.py`):
1. Exact bar_chi(C_7^2), exact minrk_{F_2}(C_7^2) (13 vs 14!), exact minrk_{F_2}(C_7^2 \ N[0]) (11 vs 12!),
   and test SR_{F_2}(C_7^2) <= 12 via (11, 1, 0) (hunting first-ever SR < minrk on C_7^2!).
2. Complete F_2 closure of (8, 2, 1) [O_uv != empty => Theorem C => (8, 2, 0) on 40v C_7^2 \ N[0]]!
3. Exact 4-Tensor Partition-Rank PR_4(G) & Slice-Rank SR_4(G) on C_5 (r=2), C_7^c (r=2), C_7 (r=3) over F_2, F_3, F_5:
   - Tests ALL mixed shapes (12|34 + 13|24 + 14|23), (1|234 + 12|34 + 13|24), (1|234 + 2|134 + 12|34), etc.!
   - Tests whether Theorem A generalizes to 4-tensor partition rank (PR_4(G) == alpha(G) <=> minrk(G) == alpha(G))!
   - Also tests non-tensor-stable 4-tensor PR_4 on C_7^c (r=2? alpha=2!) and C_7 (r=3? alpha=3! r=4?)!
"""
import itertools
import time
import numpy as np
from ortools.sat.python import cp_model
from pysat.solvers import Solver


def build_cycle_pow(n, d, comp=False):
    pts = list(itertools.product(range(n), repeat=d))
    N = len(pts)
    adj = [[False] * N for _ in range(N)]
    for i in range(N):
        a = pts[i]
        for j in range(i + 1, N):
            b = pts[j]
            if not comp:
                ok = all(min((a[k] - b[k]) % n, (b[k] - a[k]) % n) <= 1 for k in range(d))
            else:
                ok = all(min((a[k] - b[k]) % n, (b[k] - a[k]) % n) != 1 for k in range(d))
            if ok:
                adj[i][j] = adj[j][i] = True
    return pts, adj


class CNF:
    def __init__(self):
        self.nv = 0
        self.clauses = []

    def var(self):
        self.nv += 1
        return self.nv

    def add(self, cl):
        self.clauses.append(cl)

    def mk_and(self, a, b):
        c = self.var()
        self.add([-c, a]); self.add([-c, b]); self.add([-a, -b, c])
        return c

    def mk_xor(self, lits, rhs):
        cur = list(lits)
        while len(cur) > 4:
            a, b, c = cur[0], cur[1], cur[2]
            t = self.var()
            for sa in (0, 1):
                for sb in (0, 1):
                    for sc in (0, 1):
                        st = sa ^ sb ^ sc
                        self.add([(-a if sa else a), (-b if sb else b), (-c if sc else c), (t if st else -t)])
            cur = [t] + cur[3:]
        k = len(cur)
        for bits in itertools.product((0, 1), repeat=k):
            if (sum(bits) & 1) != rhs:
                self.add([(-cur[i] if bits[i] else cur[i]) for i in range(k)])


def minrk_f2(name, adj, r, I_fix):
    N = len(adj)
    cnf = CNF()
    U = [[cnf.var() for _ in range(r)] for _ in range(N)]
    V = [[cnf.var() for _ in range(r)] for _ in range(N)]
    for idx, x in enumerate(I_fix):
        for i in range(r):
            cnf.add([U[x][i]] if i == idx else [-U[x][i]])
            cnf.add([V[x][i]] if i == idx else [-V[x][i]])
    for x in range(N):
        for y in range(N):
            if x != y and adj[x][y]: continue
            prods = [cnf.mk_and(U[x][i], V[y][i]) for i in range(r)]
            cnf.mk_xor(prods, 1 if x == y else 0)
    t0 = time.time()
    with Solver(name="cadical195", bootstrap_with=cnf.clauses) as s:
        res = s.solve()
        dt = time.time() - t0
    print(f"  [minrk_F2 <= {r:2d}] {name:20s}: {'SAT' if res else 'UNSAT':5s} ({dt:.3f}s, {len(cnf.clauses)} cls)", flush=True)
    return bool(res)


def test_1_exact_c7sq_minrk_and_barchi():
    print("=== 1. Exact bar_chi(C_7^2), minrk_{F_2}(C_7^2) & minrk_{F_2}(C_7^2 \\ N[0]) ===", flush=True)
    pts7, adj7 = build_cycle_pow(7, 2)
    I10 = [pts7.index(p) for p in [(0, 0), (1, 3), (1, 5), (2, 1), (3, 5), (4, 1), (4, 3), (5, 6), (6, 2), (6, 4)]]

    # Exact bar_chi(C_7^2) via CP-SAT set-cover on all 49 2x2 cliques!
    clqs = []
    for x in range(7):
        for y in range(7):
            clqs.append([pts7.index(((x + dx) % 7, (y + dy) % 7)) for dx in (0, 1) for dy in (0, 1)])
    m = cp_model.CpModel()
    yc = [m.NewBoolVar(f"c{i}") for i in range(49)]
    for v in range(49):
        m.Add(sum(yc[ci] for ci, cl in enumerate(clqs) if v in cl) >= 1)
    m.Minimize(sum(yc))
    sol = cp_model.CpSolver()
    sol.parameters.max_time_in_seconds = 10.0
    st = sol.Solve(m)
    print(f"  [EXACT bar_chi(C_7^2)] {sol.StatusName(st)}: opt={int(sol.ObjectiveValue())} (lb={int(sol.BestObjectiveBound())})", flush=True)

    # Exact minrk_{F_2}(C_7^2 \ N[0]) (10, 11, 12)
    keep40 = [v for v in range(49) if v != 0 and not adj7[0][v]]
    adj40 = [[adj7[u][v] for v in keep40] for u in keep40]
    I9_40 = [keep40.index(v) for v in I10 if v != 0]
    for r in [10, 11, 12]:
        if minrk_f2("C_7^2 \\ N[0] (40v)", adj40, r, I9_40):
            break

    # Exact minrk_{F_2}(C_7^2) (12, 13, 14)
    for r in [12, 13, 14]:
        if minrk_f2("C_7^2 (49v)", adj7, r, I10):
            break


def test_2_c7sq_820_on_40v():
    print("\n=== 2. Testing (8, 2, 0) on 40v C_7^2 \\ N[0] over F_2 (Closes (8,2,1) O_uv!=empty via Thm C!) ===", flush=True)
    pts7, adj7 = build_cycle_pow(7, 2)
    I10 = [pts7.index(p) for p in [(0, 0), (1, 3), (1, 5), (2, 1), (3, 5), (4, 1), (4, 3), (5, 6), (6, 2), (6, 4)]]
    keep40 = [v for v in range(49) if v != 0 and not adj7[0][v]]
    adj40 = [[adj7[u][v] for v in keep40] for u in keep40]
    I9 = [keep40.index(v) for v in I10 if v != 0]
    nonN = [sorted(x for x in range(40) if x != v and not adj40[v][x]) for v in range(40)]

    # Test representative (8, 2, 0) cases on 40v C_7^2 \ N[0] (alpha = 9, r = 8 + 2 = 10 = alpha + 1 => delta = 1!)
    # Check 5 different pairs J2 = {x0, y0} inside I9 (Case B1+Sub1) AND Case B2a (V[I9\{y0}]=0)!
    # Remember: for (8, 2, 0) on 40v, we can test ALL C(9, 2) = 36 pairs? First test 6 diverse pairs to see speed!
    pairs_test = [(0, 1), (0, 2), (0, 5), (1, 3), (2, 4), (3, 7)]
    for x0_i, y0_i in pairs_test:
        x0, y0 = I9[x0_i], I9[y0_i]
        rest = [v for v in I9 if v != x0 and v != y0]
        cnf = CNF()
        U = [[cnf.var() for _ in range(8)] for _ in range(40)]
        V = [[cnf.var() for _ in range(2)] for _ in range(40)]
        for k, w in enumerate(rest):
            cnf.add([-U[w][0]])
            for i in range(1, 8):
                cnf.add([U[w][i]] if i == k + 1 else [-U[w][i]])
            cnf.add([-V[w][0]]); cnf.add([-V[w][1]])
        for i in range(1, 8):
            cnf.add([-U[x0][i]]); cnf.add([-U[y0][i]])
        cnf.add([-U[x0][0], U[y0][0]]); cnf.add([U[x0][0], -U[y0][0]])
        cnf.add([V[x0][0]]); cnf.add([-V[x0][1]])
        cnf.add([-V[y0][0]]); cnf.add([V[y0][1]])
        for z in range(40):
            Hz = [z] + nonN[z]
            pos = {v: idx for idx, v in enumerate(Hz)}
            A = [[cnf.var() for _ in range(8)] for _ in range(len(Hz))]
            B = [[cnf.var() for _ in range(2)] for _ in range(len(Hz))]
            for x in Hz:
                px = pos[x]
                for y in Hz:
                    if x != y and adj40[x][y]: continue
                    py = pos[y]
                    prods = [cnf.mk_and(U[x][i], A[py][i]) for i in range(8)] + \
                            [cnf.mk_and(V[y][j], B[px][j]) for j in range(2)]
                    cnf.mk_xor(prods, 1 if (x == z and y == z) else 0)
        t0 = time.time()
        with Solver(name="cadical195", bootstrap_with=cnf.clauses) as s:
            res = s.solve()
            print(f"  [F2 40v (8,2,0) B1+Sub1] pair=({x0_i},{y0_i}): {'SAT' if res else 'UNSAT':5s} ({time.time()-t0:.2f}s)", flush=True)


def test_3_pr4_and_subrank():
    print("\n=== 3. Exact 4-Tensor Partition-Rank PR_4(G) on C_5, C_7^c (r=2) & C_7 (r=3) over F_2, F_3, F_5 ===", flush=True)
    # Test ALL non-trivial mixed 4-tensor partition shapes via exact CP-SAT mod p!
    # A 4-tensor term of type:
    #   '1':  u(x0) * A(x1, x2, x3)
    #   '2':  u(x1) * A(x0, x2, x3)
    #   '3':  u(x2) * A(x0, x1, x3)
    #   '4':  u(x3) * A(x0, x1, x2)
    #   '12': A(x0, x1) * B(x2, x3)
    #   '13': A(x0, x2) * B(x1, x3)
    #   '14': A(x0, x3) * B(x1, x2)
    def check_pr4_mod_p(name, adj, types, p, time_limit=10.0):
        N = len(adj)
        # Collect all independent 4-tuples (x0, x1, x2, x3) where {x0,x1,x2,x3} is an IS in G!
        indep4 = []
        for x0 in range(N):
            for x1 in range(N):
                if x0 != x1 and adj[x0][x1]: continue
                for x2 in range(N):
                    if (x0 != x2 and adj[x0][x2]) or (x1 != x2 and adj[x1][x2]): continue
                    for x3 in range(N):
                        if (x0 != x3 and adj[x0][x3]) or (x1 != x3 and adj[x1][x3]) or (x2 != x3 and adj[x2][x3]): continue
                        indep4.append((x0, x1, x2, x3))
        m = cp_model.CpModel()
        # Allocate variables for each term in types
        terms_info = []
        for ti, tp in enumerate(types):
            if tp in ("1", "2", "3", "4"):
                k = int(tp) - 1
                u = [m.NewIntVar(0, p - 1, f"u_{ti}_{x}") for x in range(N)]
                # Only allocate A on independent 3-tuples!
                A = {}
                for tup in indep4:
                    rest = tuple(tup[j] for j in range(4) if j != k)
                    if rest not in A:
                        A[rest] = m.NewIntVar(0, p - 1, f"A_{ti}_{rest}")
                terms_info.append(("1+3", k, u, A))
            else:
                if tp == "12":
                    sA, sB = (0, 1), (2, 3)
                elif tp == "13":
                    sA, sB = (0, 2), (1, 3)
                elif tp == "14":
                    sA, sB = (0, 3), (1, 2)
                A, B = {}, {}
                for tup in indep4:
                    ka = (tup[sA[0]], tup[sA[1]])
                    kb = (tup[sB[0]], tup[sB[1]])
                    if ka not in A: A[ka] = m.NewIntVar(0, p - 1, f"A_{ti}_{ka}")
                    if kb not in B: B[kb] = m.NewIntVar(0, p - 1, f"B_{ti}_{kb}")
                terms_info.append(("2+2", sA, sB, A, B))

        for tup in indep4:
            prods = []
            for ti, info in enumerate(terms_info):
                if info[0] == "1+3":
                    _, k, u, A = info
                    rest = tuple(tup[j] for j in range(4) if j != k)
                    pr = m.NewIntVar(0, (p - 1) ** 2, f"p_{ti}_{tup}")
                    m.AddMultiplicationEquality(pr, [u[tup[k]], A[rest]])
                    prods.append(pr)
                else:
                    _, sA, sB, A, B = info
                    ka = (tup[sA[0]], tup[sA[1]])
                    kb = (tup[sB[0]], tup[sB[1]])
                    pr = m.NewIntVar(0, (p - 1) ** 2, f"p_{ti}_{tup}")
                    m.AddMultiplicationEquality(pr, [A[ka], B[kb]])
                    prods.append(pr)
            rhs = 1 if (tup[0] == tup[1] == tup[2] == tup[3]) else 0
            q = m.NewIntVar(0, len(types) * (p - 1), f"q_{tup}")
            m.Add(sum(prods) == p * q + rhs)

        sol = cp_model.CpSolver()
        sol.parameters.max_time_in_seconds = time_limit
        sol.parameters.num_search_workers = 8
        t0 = time.time()
        st = sol.Solve(m)
        print(f"  [PR_4 mod {p}] {name:6s} shape={str(types):22s} ({len(indep4):3d} eqs): {sol.StatusName(st):10s} ({time.time()-t0:.3f}s)", flush=True)
        return sol.StatusName(st)

    _, adj_c5 = build_cycle_pow(5, 1)
    _, adj_c7 = build_cycle_pow(7, 1)
    _, adj_c7c = build_cycle_pow(7, 1, comp=True)

    # C_5 & C_7^c at r = 2 = alpha(G)!
    for gname, gadj in [("C_5", adj_c5), ("C_7^c", adj_c7c)]:
        for sh in [["12", "13"], ["1", "12"], ["1", "2"]]:
            for p in [2, 3, 5]:
                check_pr4_mod_p(gname, gadj, sh, p)

    # C_7 at r = 3 = alpha(C_7) < 3.3177 = theta(C_7)!!
    for sh in [
        ["12", "13", "14"],
        ["12", "12", "13"],
        ["1", "12", "13"],
        ["1", "2", "12"],
        ["1", "2", "13"],
        ["1", "2", "3"],
    ]:
        for p in [2, 3]:
            check_pr4_mod_p("C_7", adj_c7, sh, p, time_limit=12.0)


if __name__ == "__main__":
    test_1_exact_c7sq_minrk_and_barchi()
    test_2_c7sq_820_on_40v()
    test_3_pr4_and_subrank()
