#!/usr/bin/env python3
"""
Wedge C Probe 15:
1. COMPLETE 100% EXACT SETTLEMENT OF SR_{F_2}((C_7^c)^2) >= 6 (via remaining (2,2,1) in CaDiCaL195)!
2. COMPLETE 100% EXACT SETTLEMENT OF SR_{F_2}(C_5^2) >= 7 (via remaining (3,2,1) & (2,2,2) in CaDiCaL195)!
3. EXACT CaDiCaL195 2-type Attack on C_7^2 at rank 11: (9,2,0), (8,3,0), (7,4,0), (6,5,0)!
"""
import itertools
import threading
import time
import numpy as np
from pysat.solvers import Solver

from wc_probe5_theorem_b_residual import make_cycle_pow, exact_alpha_and_witness
from wc_probe12_grand_tests import make_c7c_sq
from wc_probe14_cadical_delta1 import CNFBuilder


def solve_3type_f2_sat(name, adj, I_base, j1_idx, j2_idx, j3_idx, time_budget=25.0):
    """
    100% EXACT CaDiCaL195 SAT for 3-type (r1, r2, r3) over F_2!
    Assumes vertex v0 = I_base[0] is in S_v n S_w, so:
      - J2 subseteq I_base (v0 in J2, |J2| = r2), V[J2] = I_{r2}
      - J3 subseteq I_base (v0 in J3, |J3| = r3), W[J3] = I_{r3}
      - J2 n J3 = {v0}
      - J1 = I_base \ (J2 U J3) (|J1| = r1), U[J1] = I_{r1}
      - Theorem A delta=1 lock on I_base:
          for y in J2\{v0}: W[y] in F*e_0 (so W[y][k]=0 for k>=1)
          for z in J3\{v0}: V[z] in F*e_0 (so V[z][j]=0 for j>=1)
    Note: for 3-type, A[y,z,i], B[x,z,j], C[x,y,k] are ONLY needed on pairs (y,z) with y==z or y not~ z!
    """
    N = len(adj)
    r1, r2, r3 = len(j1_idx), len(j2_idx), len(j3_idx)
    J1 = [I_base[k] for k in j1_idx]
    J2 = [I_base[k] for k in j2_idx]
    J3 = [I_base[k] for k in j3_idx]
    assert J2[0] == J3[0] == I_base[0]
    assert set(J1) & set(J2) == set() and set(J1) & set(J3) == set() and (set(J2) & set(J3)) == {I_base[0]}

    nonN_c = [[i for i in range(N) if i == v or not adj[v][i]] for v in range(N)]
    cnf = CNFBuilder()
    U = [[cnf.new_var() for _ in range(r1)] for _ in range(N)]
    V = [[cnf.new_var() for _ in range(r2)] for _ in range(N)]
    W = [[cnf.new_var() for _ in range(r3)] for _ in range(N)]

    for idx, x in enumerate(J1):
        for i in range(r1): cnf.add([U[x][i]] if i == idx else [-U[x][i]])
    for idx, y in enumerate(J2):
        for j in range(r2): cnf.add([V[y][j]] if j == idx else [-V[y][j]])
    for idx, z in enumerate(J3):
        for k in range(r3): cnf.add([W[z][k]] if k == idx else [-W[z][k]])
    for y in J2[1:]:
        for k in range(1, r3): cnf.add([-W[y][k]])
    for z in J3[1:]:
        for j in range(1, r2): cnf.add([-V[z][j]])

    # Allocate A[y,z,i], B[x,z,j], C[x,y,k] ONLY on non-adjacent (or equal) pairs!
    A = {}
    B = {}
    C = {}
    for a in range(N):
        for b in nonN_c[a]:
            A[(a, b)] = [cnf.new_var() for _ in range(r1)]
            B[(a, b)] = [cnf.new_var() for _ in range(r2)]
            C[(a, b)] = [cnf.new_var() for _ in range(r3)]

    # Add ALL indep_zero triples (x, y, z)
    n_eq = 0
    for x in range(N):
        for y in nonN_c[x]:
            for z in nonN_c[x]:
                if y != z and adj[y][z]:
                    continue
                n_eq += 1
                prods = [cnf.add_and(U[x][i], A[(y, z)][i]) for i in range(r1)] + \
                        [cnf.add_and(V[y][j], B[(x, z)][j]) for j in range(r2)] + \
                        [cnf.add_and(W[z][k], C[(x, y)][k]) for k in range(r3)]
                rhs = 1 if (x == y == z) else 0
                cnf.add_xor(prods, rhs)

    t0 = time.time()
    with Solver(name="cadical195", bootstrap_with=cnf.clauses) as s:
        timer = threading.Timer(time_budget, s.interrupt)
        timer.start()
        res = s.solve_limited(expect_interrupt=True)
        timer.cancel()
        dt = time.time() - t0
        status = "SAT" if res is True else ("UNSAT" if res is False else "TIMEOUT")
        print(f"  [F2 3-type] {name:8s} ({r1},{r2},{r3}) J1={j1_idx} J2={j2_idx} J3={j3_idx}: {status:7s} ({dt:.3f}s, {n_eq} eqs, {len(cnf.clauses)} cls)", flush=True)
        return status


def test_1_c7csq_221():
    print("=== 1. COMPLETE Settlement of SR_{F_2}((C_7^c)^2) >= 6 via (2, 2, 1) ===", flush=True)
    pts, adj, _ = make_c7c_sq()
    # Canonical 4-IS I4 = [(0,0), (0,1), (1,0), (1,1)]
    I4 = [pts.index(p) for p in [(0, 0), (0, 1), (1, 0), (1, 1)]]
    # Two overlap cases for (2, 2, 1) (up to swapping the two size-2 types):
    #   Case A: 0 in S_v n S_w (sizes 2 and 1) -> (r1=2, r2=2, r3=1), J3=[0], J2=[0, y], J1=rest.
    #     By symmetry swapping (0,1)<->(1,0), y in {1, 3} -> 2 orbits!
    #   Case B: 0 in S_u n S_v (sizes 2 and 2) -> reorder coords so (r1=1, r2=2, r3=2), J2=[0, y], J3=[0, z], J1=[w]!
    #     By symmetry swapping J2<->J3 and (0,1)<->(1,0), orbits of (J1, {J2\{0}, J3\{0}}) on {1,2,3}:
    #       J1=[3], {J2,J3}={[0,1],[0,2]};  J1=[1], {J2,J3}={[0,2],[0,3]}! (ONLY 2 orbits!)
    orbits = [
        # Case A: (2, 2, 1) with 0 in S_v n S_w
        ([2, 3], [0, 1], [0]),
        ([1, 2], [0, 3], [0]),
        # Case B: (1, 2, 2) with 0 in S_v n S_w (same as 0 in S_u n S_v of (2,2,1)!)
        ([3], [0, 1], [0, 2]),
        ([1], [0, 2], [0, 3]),
    ]
    all_unsat = True
    for j1, j2, j3 in orbits:
        st = solve_3type_f2_sat("(C_7^c)^2", adj, I4, j1, j2, j3, time_budget=30.0)
        if st != "UNSAT":
            all_unsat = False
    if all_unsat:
        print("  *** COMPLETE 100% EXACT THEOREM: SR_{F_2}((C_7^c)^2) >= 6!! ***", flush=True)


def test_2_c5sq_3type():
    print("\n=== 2. COMPLETE Settlement of SR_{F_2}(C_5^2) >= 7 via (3, 2, 1) & (2, 2, 2) ===", flush=True)
    pts, adj, _ = make_cycle_pow(5, 2)
    I5 = [pts.index((k, (2 * k) % 5)) for k in range(5)]
    # Recall reflection k -> -k mod 5 fixes 0 and swaps 1<->4, 2<->3!
    # For (3, 2, 1), 3 overlap cases (which pair of sizes contains 0):
    #   Case A (0 in size 2 & 1): (r1=3, r2=2, r3=1), J3=[0], J2=[0, y], y in {1, 2} (2 orbits!)
    #   Case B (0 in size 3 & 1): (r1=2, r2=3, r3=1), J3=[0], J2=[0, y1, y2] -> 4 orbits: {1,2},{1,3},{1,4},{2,3}
    #   Case C (0 in size 3 & 2): (r1=1, r2=3, r3=2), J1=[w], J3=[0, z], J2=rest -> enumerate all distinct up to k->-k!
    def canon_c5(j1, j2, j3, swap23=False):
        refl = {0: 0, 1: 4, 2: 3, 3: 2, 4: 1}
        cands = []
        for mp in ({i: i for i in range(5)}, refl):
            a = tuple(sorted(mp[x] for x in j1))
            b = (0,) + tuple(sorted(mp[x] for x in j2[1:]))
            c = (0,) + tuple(sorted(mp[x] for x in j3[1:]))
            cands.append((a, b, c))
            if swap23:
                cands.append((a, c, b))
        return min(cands)

    def get_orbits(r1, r2, r3):
        seen = set()
        out = []
        for s2 in itertools.combinations([1, 2, 3, 4], r2 - 1):
            rem = [x for x in [1, 2, 3, 4] if x not in s2]
            for s3 in itertools.combinations(rem, r3 - 1):
                s1 = [x for x in rem if x not in s3]
                j1 = list(s1)
                j2 = [0] + list(s2)
                j3 = [0] + list(s3)
                key = canon_c5(j1, j2, j3, swap23=(r2 == r3))
                if key not in seen:
                    seen.add(key)
                    out.append((j1, j2, j3))
        return out

    all_unsat = True
    for label, (r1, r2, r3) in [
        ("(3,2,1) ov(2,1)", (3, 2, 1)),
        ("(3,2,1) ov(3,1)", (2, 3, 1)),
        ("(3,2,1) ov(3,2)", (1, 3, 2)),
        ("(2,2,2)",         (2, 2, 2)),
    ]:
        orbs = get_orbits(r1, r2, r3)
        print(f"  -- {label}: {len(orbs)} orbits --", flush=True)
        for j1, j2, j3 in orbs:
            st = solve_3type_f2_sat("C_5^2", adj, I5, j1, j2, j3, time_budget=25.0)
            if st != "UNSAT":
                all_unsat = False
    if all_unsat:
        print("  *** COMPLETE 100% EXACT THEOREM: SR_{F_2}(C_5^2) >= 7!! ***", flush=True)


def test_3_c7sq_2type_pilot():
    print("\n=== 3. CaDiCaL195 2-Type Pilot on C_7^2 at Rank 11 (using 16 slices z!) ===", flush=True)
    pts, adj, _ = make_cycle_pow(7, 2)
    N = 49
    # Canonical 10-IS I10 through (0,0)
    I10 = [pts.index(p) for p in [(0, 0), (0, 2), (1, 4), (2, 0), (2, 2), (3, 4), (4, 1), (4, 6), (5, 3), (6, 5)]]
    for a, b in itertools.combinations(I10, 2):
        assert not adj[a][b]
    nonN = [sorted(x for x in range(N) if x != v and not adj[v][x]) for v in range(N)]

    # Test sample J2 splits for (9,2,0), (8,3,0), (7,4,0), (6,5,0) using 16 slices (I10 + 6 others)!
    slices_z = list(I10) + [v for v in range(N) if v not in I10][:6]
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
        for z in slices_z:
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
            timer = threading.Timer(15.0, s.interrupt)
            timer.start()
            res = s.solve_limited(expect_interrupt=True)
            timer.cancel()
            dt = time.time() - t0
            status = "SAT" if res is True else ("UNSAT" if res is False else "TIMEOUT")
            print(f"  [F2 2-type 16z] C_7^2 ({r1},{r2},0) sample J2={j2_idx}: {status:7s} ({dt:.2f}s, {len(cnf.clauses)} cls)", flush=True)


if __name__ == "__main__":
    test_1_c7csq_221()
    test_2_c5sq_3type()
    test_3_c7sq_2type_pilot()
