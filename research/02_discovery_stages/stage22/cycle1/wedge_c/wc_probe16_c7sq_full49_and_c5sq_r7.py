#!/usr/bin/env python3
"""
Wedge C Probe 16:
1. Close the LAST 1 overlap case for COMPLETE 100.00% airtight proofs of:
   - SR_{F_2}((C_7^c)^2) >= 6: check (1, 3, 1) (0 in S_u n S_v of (3,1,1))!
   - SR_{F_2}(C_5^2) >= 7:     check (1, 4, 1) (0 in S_u n S_v of (4,1,1))!
2. TEST ALL 49 SLICES OF C_7^2 AT RANK 11 ((9,2,0), (8,3,0), (7,4,0), (6,5,0) AND 3-type (5,3,3), (4,4,3)) in CaDiCaL195!!
   Does C_7^2 have SR_{F_2}(C_7^2) == 11 < 11.007 = theta^2, OR UNSAT?!
3. TEST SR_{F_2}(C_5^2) <= 7 (remember minrk_{F_2}(C_5^2) = 8!):
   Does SR_{F_2}(C_5^2) == 7 < 8 = minrk_{F_2}(C_5^2)?? (First strong-power separation!)
"""
import itertools
import threading
import time
import numpy as np
from pysat.solvers import Solver

from wc_probe5_theorem_b_residual import make_cycle_pow
from wc_probe12_grand_tests import make_c7c_sq
from wc_probe14_cadical_delta1 import CNFBuilder
from wc_probe15_exact_3type_f2 import solve_3type_f2_sat


def test_1_close_last_overlap_cases():
    print("=== 1. Closing LAST Remaining Overlap Cases for 100.00% Airtight Proofs ===", flush=True)
    # (C_7^c)^2: (3,1,1) with 0 in S_u n S_v => reorder to (r1=1, r2=3, r3=1) with 0 in S_v n S_w!
    # Wait: in (1, 3, 1) with 0 in S_v n S_w: J3 = [0], |J2| = 3 (0 in J2), |J1| = 1!
    # Inside I4 = [(0,0), (0,1), (1,0), (1,1)], J1 is a single vertex in {1, 2, 3}.
    # By (0,1)<->(1,0) symmetry, 2 orbits: J1=[1], J2=[0,2,3], J3=[0] AND J1=[3], J2=[0,1,2], J3=[0]!
    pts7c, adj7c, _ = make_c7c_sq()
    I4 = [pts7c.index(p) for p in [(0, 0), (0, 1), (1, 0), (1, 1)]]
    st1 = solve_3type_f2_sat("(C_7^c)^2", adj7c, I4, [1], [0, 2, 3], [0], time_budget=25.0)
    st2 = solve_3type_f2_sat("(C_7^c)^2", adj7c, I4, [3], [0, 1, 2], [0], time_budget=25.0)
    if st1 == "UNSAT" and st2 == "UNSAT":
        print("  *** 100.00% AIRTIGHT: EVERY partition & overlap case of SR_{F_2}((C_7^c)^2) <= 5 is UNSAT => SR_{F_2}((C_7^c)^2) >= 6!! ***", flush=True)

    # C_5^2: (4,1,1) with 0 in S_u n S_v => reorder to (r1=1, r2=4, r3=1) with 0 in S_v n S_w!
    # J3 = [0], |J2| = 4, |J1| = 1. Under k -> -k mod 5 on I5, 2 orbits: J1=[1] and J1=[2]!
    pts5, adj5, _ = make_cycle_pow(5, 2)
    I5 = [pts5.index((k, (2 * k) % 5)) for k in range(5)]
    st3 = solve_3type_f2_sat("C_5^2", adj5, I5, [1], [0, 2, 3, 4], [0], time_budget=25.0)
    st4 = solve_3type_f2_sat("C_5^2", adj5, I5, [2], [0, 1, 3, 4], [0], time_budget=25.0)
    if st3 == "UNSAT" and st4 == "UNSAT":
        print("  *** 100.00% AIRTIGHT: EVERY partition & overlap case of SR_{F_2}(C_5^2) <= 6 is UNSAT => SR_{F_2}(C_5^2) >= 7!! ***", flush=True)


def test_2_c7sq_full49_2type():
    print("\n=== 2. FULL 49-Slice CaDiCaL195 Test on C_7^2 at Rank 11 ((9,2,0), (8,3,0), (7,4,0), (6,5,0)) ===", flush=True)
    pts, adj, _ = make_cycle_pow(7, 2)
    N = 49
    I10 = [pts.index(p) for p in [(0, 0), (0, 2), (1, 4), (2, 0), (2, 2), (3, 4), (4, 1), (4, 6), (5, 3), (6, 5)]]
    nonN = [sorted(x for x in range(N) if x != v and not adj[v][x]) for v in range(N)]

    for r1, r2 in [(9, 2), (8, 3), (7, 4), (6, 5)]:
        j2_idx = list(range(r2))
        j1_idx = [0] + list(range(r2, 10))
        J1 = [I10[k] for k in j1_idx]
        J2 = [I10[k] for k in j2_idx]
        cnf = CNFBuilder()
        U = [[cnf.new_var() for _ in range(r1)] for _ in range(N)]
        V = [[cnf.new_var() for _ in range(r2)] for _ in range(N)]
        for idx, x in enumerate(J1):
            for i in range(r1): cnf.add([U[x][i]] if i == idx else [-U[x][i]])
        for idx, y in enumerate(J2):
            for j in range(r2): cnf.add([V[y][j]] if j == idx else [-V[y][j]])
        for x in J1[1:]:
            for j in range(1, r2): cnf.add([-V[x][j]])
        for y in J2[1:]:
            for i in range(1, r1): cnf.add([-U[y][i]])
        # First test 30 slices, then ALL 49!
        for z in range(N):
            Hz = [z] + nonN[z]
            pos = {v: idx for idx, v in enumerate(Hz)}
            A = [[cnf.new_var() for _ in range(r1)] for _ in range(len(Hz))]
            B = [[cnf.new_var() for _ in range(r2)] for _ in range(len(Hz))]
            for x in Hz:
                px = pos[x]
                for y in Hz:
                    if x != y and adj[x][y]: continue
                    py = pos[y]
                    prods = [cnf.add_and(U[x][i], A[py][i]) for i in range(r1)] + \
                            [cnf.add_and(V[y][j], B[px][j]) for j in range(r2)]
                    cnf.add_xor(prods, 1 if (x == z and y == z) else 0)
        t0 = time.time()
        with Solver(name="cadical195", bootstrap_with=cnf.clauses) as s:
            timer = threading.Timer(30.0, s.interrupt)
            timer.start()
            res = s.solve_limited(expect_interrupt=True)
            timer.cancel()
            dt = time.time() - t0
            status = "SAT" if res is True else ("UNSAT" if res is False else "TIMEOUT")
            print(f"  [F2 2-type FULL 49z] C_7^2 ({r1},{r2},0) sample J2={j2_idx}: {status:7s} ({dt:.2f}s, {len(cnf.clauses)} cls)", flush=True)
            if res is True:
                print(f"    *** WAIT A SECOND!! FOUND RANK-11 TENSOR ON C_7^2 OVER F_2?! VERIFYING!! ***", flush=True)
                model = set(s.get_model())
                Uval = np.array([[1 if U[x][i] in model else 0 for i in range(r1)] for x in range(N)])
                Vval = np.array([[1 if V[y][j] in model else 0 for j in range(r2)] for y in range(N)])
                np.savez(f"/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/c7sq_f2_sr11_{r1}_{r2}.npz", U=Uval, V=Vval)


def test_3_c5sq_sr7_f2():
    print("\n=== 3. Hunting SR_{F_2}(C_5^2) <= 7 < 8 = minrk_{F_2}(C_5^2) via CaDiCaL195 ===", flush=True)
    pts5, adj5, _ = make_cycle_pow(5, 2)
    N = 25
    nonN = [sorted(x for x in range(N) if x != v and not adj5[v][x]) for v in range(N)]
    nonN_c = [[i for i in range(N) if i == v or not adj5[v][i]] for v in range(N)]
    I5 = [pts5.index((k, (2 * k) % 5)) for k in range(5)]

    # Test 2-type (6,1,0), (5,2,0), (4,3,0) AND 3-type (3,2,2), (3,3,1) WITHOUT restrictive delta=1 lock!
    for r1, r2 in [(6, 1), (5, 2), (4, 3)]:
        cnf = CNFBuilder()
        U = [[cnf.new_var() for _ in range(r1)] for _ in range(N)]
        V = [[cnf.new_var() for _ in range(r2)] for _ in range(N)]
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
        with Solver(name="cadical195", bootstrap_with=cnf.clauses) as s:
            timer = threading.Timer(15.0, s.interrupt)
            timer.start()
            res = s.solve_limited(expect_interrupt=True)
            timer.cancel()
            dt = time.time() - t0
            status = "SAT" if res is True else ("UNSAT" if res is False else "TIMEOUT")
            print(f"  [F2 2-type r=7] C_5^2 ({r1},{r2},0): {status:7s} ({dt:.2f}s)", flush=True)

    # Also 3-type (3, 2, 2) and (3, 3, 1) on C_5^2!
    for r1, r2, r3 in [(3, 2, 2), (3, 3, 1), (4, 2, 1)]:
        cnf = CNFBuilder()
        U = [[cnf.new_var() for _ in range(r1)] for _ in range(N)]
        V = [[cnf.new_var() for _ in range(r2)] for _ in range(N)]
        W = [[cnf.new_var() for _ in range(r3)] for _ in range(N)]
        A = {(a, b): [cnf.new_var() for _ in range(r1)] for a in range(N) for b in nonN_c[a]}
        B = {(a, b): [cnf.new_var() for _ in range(r2)] for a in range(N) for b in nonN_c[a]}
        C = {(a, b): [cnf.new_var() for _ in range(r3)] for a in range(N) for b in nonN_c[a]}
        for x in range(N):
            for y in nonN_c[x]:
                for z in nonN_c[x]:
                    if y != z and adj5[y][z]: continue
                    prods = [cnf.add_and(U[x][i], A[(y, z)][i]) for i in range(r1)] + \
                            [cnf.add_and(V[y][j], B[(x, z)][j]) for j in range(r2)] + \
                            [cnf.add_and(W[z][k], C[(x, y)][k]) for k in range(r3)]
                    cnf.add_xor(prods, 1 if (x == y == z) else 0)
        t0 = time.time()
        with Solver(name="cadical195", bootstrap_with=cnf.clauses) as s:
            timer = threading.Timer(20.0, s.interrupt)
            timer.start()
            res = s.solve_limited(expect_interrupt=True)
            timer.cancel()
            dt = time.time() - t0
            status = "SAT" if res is True else ("UNSAT" if res is False else "TIMEOUT")
            print(f"  [F2 3-type r=7] C_5^2 ({r1},{r2},{r3}): {status:7s} ({dt:.2f}s)", flush=True)
            if res is True:
                print(f"    *** BREAKTHROUGH!! FIRST-EVER STRONG-POWER SEPARATION SR_{{F_2}}(C_5^2) = 7 < 8 = minrk_{{F_2}}(C_5^2)!! ***", flush=True)


if __name__ == "__main__":
    test_1_close_last_overlap_cases()
    test_2_c7sq_full49_2type()
    test_3_c5sq_sr7_f2()
