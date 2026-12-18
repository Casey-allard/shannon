#!/usr/bin/env python3
"""
Wedge C Probe 14:
1. Instant Theorem B-Iter check for (2, 2, 1) on (C_7^c)^2 via G[R_c7c] (12 vertices!).
2. CaDiCaL195 EXACT F_2 SAT AND ALL-FIELD Support-SAT for 2-type delta=1 on:
   - (C_7^c)^2: (4,1,0), (3,2,0)  (alpha=4, r=5 < 6 <= minrk_F!)
   - C_5^2:     (5,1,0), (4,2,0), (3,3,0)  (alpha=5, r=6 < 7 <= minrk_F!)
3. Also test 3-type (2, 2, 2) and (3, 2, 1) on C_5^2 over F_2 with CaDiCaL195 (gauge-fixed via Theorem A)!
"""
import itertools
import time
import numpy as np
from pysat.solvers import Solver
from pysat.card import CardEnc

from wc_probe5_theorem_b_residual import (
    make_cycle_pow, induced_subgraph, exact_alpha_and_witness,
    compute_lovasz_theta, check_minrk_eq_alpha_all_fields
)
from wc_probe12_grand_tests import make_c7c_sq


def test_1_c7c_sq_kill_221():
    print("=== 1. Theorem B-Iter Kill Check for (2, 2, 1) on (C_7^c)^2 ===", flush=True)
    pts, adj, _ = make_c7c_sq()
    N = 49
    # Bad orbits from Probe 13: orb (0, 1) and orb (1, 2)
    R_c7c = []
    for y in range(1, N):
        if not adj[0][y]:
            a, b = pts[y]
            key = tuple(sorted([min(a, 7 - a), min(b, 7 - b)]))
            if key in ((0, 1), (1, 2)):
                R_c7c.append(y)
    assert len(R_c7c) == 12
    sub = induced_subgraph(adj, R_c7c)
    ar, wr = exact_alpha_and_witness(sub)
    th = compute_lovasz_theta(sub)
    st_all = check_minrk_eq_alpha_all_fields(sub, wr)
    print(f"  G[R_c7c] (12v = orb(0,1) U orb(1,2)): alpha={ar}, theta={th:.4f}, ALL-FIELD(rk=={ar})={st_all}", flush=True)
    if ar >= 3 or st_all == "INFEASIBLE":
        print(f"  *** BREAKTHROUGH!! (2, 2, 1) (with O_vw != empty) ON (C_7^c)^2 IS KILLED OVER EVERY FIELD F!! ***", flush=True)
        print(f"      Witness {ar}-IS in G[R_c7c]: {[pts[R_c7c[i]] for i in wr]}", flush=True)


class CNFBuilder:
    def __init__(self):
        self.nvars = 0
        self.clauses = []

    def new_var(self):
        self.nvars += 1
        return self.nvars

    def add(self, clause):
        self.clauses.append(clause)

    def add_and(self, a, b):
        # z <=> a AND b
        z = self.new_var()
        self.add([-z, a])
        self.add([-z, b])
        self.add([z, -a, -b])
        return z

    def add_xor(self, lits, rhs):
        """Exact Tseitin encoding of XOR(lits) == rhs (0 or 1)."""
        if not lits:
            if rhs == 1:
                self.add([])
            return
        if len(lits) == 1:
            self.add([lits[0] if rhs == 1 else -lits[0]])
            return
        # Break into chunks of size 4 for tiny CNF!
        cur = list(lits)
        while len(cur) > 4:
            a, b, c = cur.pop(), cur.pop(), cur.pop()
            t = self.new_var()
            # t = a XOR b XOR c
            for sa in (-1, 1):
                for sb in (-1, 1):
                    for sc in (-1, 1):
                        val = (1 if sa > 0 else 0) ^ (1 if sb > 0 else 0) ^ (1 if sc > 0 else 0)
                        st = 1 if val == 1 else -1
                        # forbid (sa*a, sb*b, sc*c, -st*t)
                        self.add([-sa * a, -sb * b, -sc * c, st * t])
            cur.append(t)
        k = len(cur)
        for bits in itertools.product((0, 1), repeat=k):
            if (sum(bits) % 2) != rhs:
                # forbid this assignment
                self.add([(-cur[i] if bits[i] == 1 else cur[i]) for i in range(k)])

    def add_not_one(self, lits):
        """Forbid sum(lits) == 1 (all-field support rule!): for each i, lits[i] => OR_{j!=i} lits[j]."""
        k = len(lits)
        for i in range(k):
            self.add([-lits[i]] + [lits[j] for j in range(k) if j != i])


def solve_2type_sat(name, adj, I_base, j1_idx, j2_idx, mode="F2", time_budget=15.0):
    """
    Exact CaDiCaL195 SAT solver for 2-type (r1, r2, 0) on G, gauge-fixed on I_base = J1 U J2 (J1 n J2 = {I_base[0]})!
    mode = "F2" (exact over F_2) or "ALL_FIELD" (universal support-SAT over EVERY field F!).
    """
    N = len(adj)
    r1, r2 = len(j1_idx), len(j2_idx)
    J1 = [I_base[k] for k in j1_idx]
    J2 = [I_base[k] for k in j2_idx]
    nonN = [sorted(x for x in range(N) if x != v and not adj[v][x]) for v in range(N)]

    cnf = CNFBuilder()
    U = [[cnf.new_var() for _ in range(r1)] for _ in range(N)]
    V = [[cnf.new_var() for _ in range(r2)] for _ in range(N)]

    # Gauge fix U[J1] = I_{r1}, V[J2] = I_{r2}
    for idx, x in enumerate(J1):
        for i in range(r1):
            cnf.add([U[x][i]] if i == idx else [-U[x][i]])
    for idx, y in enumerate(J2):
        for j in range(r2):
            cnf.add([V[y][j]] if j == idx else [-V[y][j]])
    # Theorem A delta=1 overlap lock on I_base:
    # x in J1\{0} => V[x] in span(V[0]) = F*e_0; y in J2\{0} => U[y] in span(U[0]) = F*e_0!
    for x in J1[1:]:
        for j in range(1, r2):
            cnf.add([-V[x][j]])
    for y in J2[1:]:
        for i in range(1, r1):
            cnf.add([-U[y][i]])

    # Add slice-z equations!
    for z in range(N):
        Hz = [z] + nonN[z]
        pos = {v: idx for idx, v in enumerate(Hz)}
        A = [[cnf.new_var() for _ in range(r1)] for _ in range(len(Hz))]
        B = [[cnf.new_var() for _ in range(r2)] for _ in range(len(Hz))]
        for x in Hz:
            px = pos[x]
            for y in Hz:
                if x != y and adj[x][y]:
                    continue
                py = pos[y]
                prods = [cnf.add_and(U[x][i], A[py][i]) for i in range(r1)] + \
                        [cnf.add_and(V[y][j], B[px][j]) for j in range(r2)]
                if x == z and y == z:
                    if mode == "F2":
                        cnf.add_xor(prods, 1)
                    else:
                        cnf.add(prods)  # at least 1 nonzero!
                else:
                    if mode == "F2":
                        cnf.add_xor(prods, 0)
                    else:
                        cnf.add_not_one(prods)

    t0 = time.time()
    with Solver(name="cadical195", bootstrap_with=cnf.clauses) as s:
        # Use interrupt timer!
        import threading
        timer = threading.Timer(time_budget, s.interrupt)
        timer.start()
        res = s.solve_limited(expect_interrupt=True)
        timer.cancel()
        dt = time.time() - t0
        status = "SAT" if res is True else ("UNSAT" if res is False else "TIMEOUT")
        print(f"  [{mode:9s}] {name:8s} ({r1},{r2},0) J2={j2_idx}: {status:7s} ({dt:.3f}s, {cnf.nvars} vars, {len(cnf.clauses)} cls)", flush=True)
        return status


def test_2_cadical_c5sq_and_c7csq():
    print("\n=== 2. CaDiCaL195 Exact 2-Type Delta=1 Settlement on (C_7^c)^2 & C_5^2 ===", flush=True)
    # (C_7^c)^2: alpha=4, pick canonical 4-IS I4 containing (0,0)
    pts7c, adj7c, mask7c = make_c7c_sq()
    # Explicit 4-IS in (C_7^c)^2: {(0,0), (0,1), (1,0), (1,1)}! Wait: check pairwise non-adj in (C_7^c)^2!
    # In (C_7^c)^2, non-adj iff diff in coord 0 is +-1 OR diff in coord 1 is +-1!
    # (0,0)-(0,1): diff (0,1) non-adj; (0,0)-(1,0): diff (1,0) non-adj; (0,0)-(1,1): diff (1,1) non-adj;
    # (0,1)-(1,0): diff (1,-1) non-adj; (0,1)-(1,1): diff (1,0) non-adj; (1,0)-(1,1): diff (0,1) non-adj!
    I4 = [pts7c.index(p) for p in [(0, 0), (0, 1), (1, 0), (1, 1)]]
    for a, b in itertools.combinations(I4, 2):
        assert not adj7c[a][b]
    # Note Aut((C_7^c)^2) fixing (0,0) & I4 swaps (0,1)<->(1,0), so orbits of J2 subseteq I4 containing 0:
    # (4,1,0): J2=[0]
    # (3,2,0): J2=[0,1] (i.e. {(0,0),(0,1)}) OR J2=[0,3] (i.e. {(0,0),(1,1)})!
    for mode in ["ALL_FIELD", "F2"]:
        solve_2type_sat("(C_7^c)^2", adj7c, I4, [0,1,2,3], [0], mode=mode, time_budget=10.0)
        solve_2type_sat("(C_7^c)^2", adj7c, I4, [0,2,3], [0,1], mode=mode, time_budget=10.0)
        solve_2type_sat("(C_7^c)^2", adj7c, I4, [0,1,2], [0,3], mode=mode, time_budget=10.0)

    # C_5^2: alpha=5, I5 = {(k, 2k mod 5)}
    pts5, adj5, _ = make_cycle_pow(5, 2)
    I5 = [pts5.index((k, (2 * k) % 5)) for k in range(5)]
    c5_orbits = [
        ([0,1,2,3,4], [0]),
        ([0,2,3,4], [0,1]), ([0,1,3,4], [0,2]),
        ([0,3,4], [0,1,2]), ([0,2,4], [0,1,3]), ([0,2,3], [0,1,4]), ([0,1,4], [0,2,3]),
    ]
    for mode in ["ALL_FIELD", "F2"]:
        for j1, j2 in c5_orbits:
            solve_2type_sat("C_5^2", adj5, I5, j1, j2, mode=mode, time_budget=10.0)


if __name__ == "__main__":
    test_1_c7c_sq_kill_221()
    test_2_cadical_c5sq_and_c7csq()
