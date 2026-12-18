#!/usr/bin/env python3
r"""
Wedge C Probe 18C:
1. 100.00% EXHAUSTIVE MACHINE-CHECKED CLOSURE OF (9, 2, 0) ON C_7^2 OVER F_2!
   Uses our exact 3-case Theorem A + Theorem C2 + Theorem B decomposition on the most symmetric 10-IS I*
   (|Stab(I*)| = 2: 5 vertex orbits, 25 pair orbits = 4 killed by Thm B [(0,2),(0,3)] + 21 open):
   - Case B1+Sub1 (21 open unordered pair orbits {x0, y0}):
     U[I*\{x0,y0}] = [0 | I_8], U[x0][1..8]=0, U[y0][1..8]=0, U[x0][0]==U[y0][0],
     V[x0]=(1,0), V[y0]=(0,1), V[I*\{x0,y0}]=(0,0).
     Covers BOTH (rk U = 9, |S_c|=2) AND (rk U = 8, rk V = 2)!
   - Case B2 (5 vertex orbits y0):
     U[I*\{y0}] = I_9, U[y0] = 0, V[y0] = (0,1), V_2[I*\{y0}] = 0 (V_1 free!).
     Covers BOTH (rk U = 9, rk V = 1) AND (rk U = 9, rk V = 2, |S_c|=1)!
   Runs all 26 full-49-slice CaDiCaL195 solves in parallel (12 workers).
2. Also runs representative FULL 49-vertex 3-type rank-11 tuples on C_7^2 over F_2:
   (7,3,1), (7,2,2), (6,4,1), (6,3,2), (5,4,2), (5,3,3), (4,4,3)!
"""
import concurrent.futures
import itertools
import time
from pysat.solvers import Solver

from wc_probe5_theorem_b_residual import make_cycle_pow
from wc_probe14_cadical_delta1 import CNFBuilder


def get_best_I10():
    pts, adj, _ = make_cycle_pow(7, 2)
    coords = [(0, 0), (1, 3), (1, 5), (2, 1), (3, 5), (4, 1), (4, 3), (5, 6), (6, 2), (6, 4)]
    I10 = [pts.index(p) for p in coords]
    # Verify independent set of size 10
    for a, b in itertools.combinations(I10, 2):
        assert not adj[a][b]
    return pts, adj, I10


def solve_920_case(task):
    kind, tag, x0_idx, y0_idx = task
    pts, adj, I10 = get_best_I10()
    N = 49
    nonN = [sorted(x for x in range(N) if x != v and not adj[v][x]) for v in range(N)]
    cnf = CNFBuilder()
    U = [[cnf.new_var() for _ in range(9)] for _ in range(N)]
    V = [[cnf.new_var() for _ in range(2)] for _ in range(N)]

    if kind == "B1":
        x0, y0 = I10[x0_idx], I10[y0_idx]
        rest = [v for v in I10 if v != x0 and v != y0]
        assert len(rest) == 8
        for k, w in enumerate(rest):
            cnf.add([-U[w][0]])
            for i in range(1, 9):
                cnf.add([U[w][i]] if i == k + 1 else [-U[w][i]])
            cnf.add([-V[w][0]]); cnf.add([-V[w][1]])
        for i in range(1, 9):
            cnf.add([-U[x0][i]]); cnf.add([-U[y0][i]])
        # U[x0][0] == U[y0][0] (free bit: 1 = Case B1, 0 = Subcase 1!)
        cnf.add([-U[x0][0], U[y0][0]])
        cnf.add([U[x0][0], -U[y0][0]])
        # V[x0] = (1,0), V[y0] = (0,1)
        cnf.add([V[x0][0]]); cnf.add([-V[x0][1]])
        cnf.add([-V[y0][0]]); cnf.add([V[y0][1]])
    elif kind == "B2":
        y0 = I10[y0_idx]
        rest = [v for v in I10 if v != y0]
        assert len(rest) == 9
        for k, w in enumerate(rest):
            for i in range(9):
                cnf.add([U[w][i]] if i == k else [-U[w][i]])
            cnf.add([-V[w][1]])  # V[w][0] completely free!
        for i in range(9):
            cnf.add([-U[y0][i]])
        cnf.add([-V[y0][0]]); cnf.add([V[y0][1]])
    else:
        raise ValueError(kind)

    for z in range(N):
        Hz = [z] + nonN[z]
        pos = {v: idx for idx, v in enumerate(Hz)}
        A = [[cnf.new_var() for _ in range(9)] for _ in range(len(Hz))]
        B = [[cnf.new_var() for _ in range(2)] for _ in range(len(Hz))]
        for x in Hz:
            px = pos[x]
            for y in Hz:
                if x != y and adj[x][y]:
                    continue
                py = pos[y]
                prods = [cnf.add_and(U[x][i], A[py][i]) for i in range(9)] + \
                        [cnf.add_and(V[y][j], B[px][j]) for j in range(2)]
                cnf.add_xor(prods, 1 if (x == z and y == z) else 0)

    t0 = time.time()
    with Solver(name="cadical195", bootstrap_with=cnf.clauses) as s:
        res = s.solve()
        dt = time.time() - t0
    return (kind, tag, "SAT" if res else "UNSAT", dt, len(cnf.clauses))


def solve_3type_sample(task):
    r1, r2, r3 = task
    pts, adj, I10 = get_best_I10()
    N = 49
    nonN_c = [[i for i in range(N) if i == v or not adj[v][i]] for v in range(N)]
    # Standard Theorem A delta=1 sample: overlap vertex = I10[0] in J2 n J3 (so J1 = I10[r2+r3-1:], |J1|=r1, J2=[0]+..., J3=[0]+...)
    # Partition I10 (10 vertices):
    #   O_vw = [0]
    #   P_v  = 1 .. r2-1  (size r2-1)
    #   P_w  = r2 .. r2+r3-2 (size r3-1)
    #   P_u  = r2+r3-1 .. 9 (size 10 - (r2+r3-1) = r1)
    j1_idx = list(range(r2 + r3 - 1, 10))
    j2_idx = [0] + list(range(1, r2))
    j3_idx = [0] + list(range(r2, r2 + r3 - 1))
    assert len(j1_idx) == r1 and len(j2_idx) == r2 and len(j3_idx) == r3
    J1 = [I10[k] for k in j1_idx]
    J2 = [I10[k] for k in j2_idx]
    J3 = [I10[k] for k in j3_idx]

    cnf = CNFBuilder()
    U = [[cnf.new_var() for _ in range(r1)] for _ in range(N)]
    V = [[cnf.new_var() for _ in range(r2)] for _ in range(N)]
    W = [[cnf.new_var() for _ in range(r3)] for _ in range(N)]
    for idx, x in enumerate(J1):
        for i in range(r1): cnf.add([U[x][i]] if i == idx else [-U[x][i]])
        for j in range(1, r2): cnf.add([-V[x][j]])
        for k in range(1, r3): cnf.add([-W[x][k]])
    for idx, y in enumerate(J2):
        for j in range(r2): cnf.add([V[y][j]] if j == idx else [-V[y][j]])
    for idx, z in enumerate(J3):
        for k in range(r3): cnf.add([W[z][k]] if k == idx else [-W[z][k]])
    for y in J2[1:]:
        for i in range(r1): cnf.add([-U[y][i]])
        for k in range(1, r3): cnf.add([-W[y][k]])
    for z in J3[1:]:
        for i in range(r1): cnf.add([-U[z][i]])
        for j in range(1, r2): cnf.add([-V[z][j]])
    # Overlap vertex I10[0]: U[0] = 0
    for i in range(r1): cnf.add([-U[I10[0]][i]])

    A = {(a, b): [cnf.new_var() for _ in range(r1)] for a in range(N) for b in nonN_c[a]}
    B = {(a, b): [cnf.new_var() for _ in range(r2)] for a in range(N) for b in nonN_c[a]}
    C = {(a, b): [cnf.new_var() for _ in range(r3)] for a in range(N) for b in nonN_c[a]}
    for x in range(N):
        for y in nonN_c[x]:
            for z in nonN_c[x]:
                if y != z and adj[y][z]: continue
                prods = [cnf.add_and(U[x][i], A[(y, z)][i]) for i in range(r1)] + \
                        [cnf.add_and(V[y][j], B[(x, z)][j]) for j in range(r2)] + \
                        [cnf.add_and(W[z][k], C[(x, y)][k]) for k in range(r3)]
                cnf.add_xor(prods, 1 if (x == y == z) else 0)

    t0 = time.time()
    with Solver(name="cadical195", bootstrap_with=cnf.clauses) as s:
        res = s.solve()
        dt = time.time() - t0
    return ((r1, r2, r3), "SAT" if res else "UNSAT", dt, len(cnf.clauses))


def main():
    pts, adj, I10 = get_best_I10()
    # Compute exact Stab(I10) orbits of vertices and pairs!
    from wc_probe18b_prep_and_f3 import c7sq_automorphisms
    _, _, auts = c7sq_automorphisms()
    I_set = frozenset(I10)
    stab = [p for p in auts if frozenset(p[v] for v in I10) == I_set]
    assert len(stab) == 2

    # 5 vertex orbits for Case B2
    v_seen = set()
    b2_tasks = []
    for idx, v in enumerate(I10):
        if v in v_seen: continue
        orb = {p[v] for p in stab}
        v_seen |= orb
        b2_tasks.append(("B2", f"y0={idx}({pts[v]})", -1, idx))

    # 21 open unordered pair orbits for Case B1+Sub1 (excluding the 4 Thm B killed (0,2)/(0,3) pairs!)
    p_seen = set()
    b1_tasks = []
    thm_b_killed = 0
    for i, j in itertools.combinations(range(10), 2):
        a, b = I10[i], I10[j]
        if (a, b) in p_seen: continue
        orb = {tuple(sorted((p[a], p[b]))) for p in stab}
        p_seen |= orb
        dx = min((pts[a][0] - pts[b][0]) % 7, (pts[b][0] - pts[a][0]) % 7)
        dy = min((pts[a][1] - pts[b][1]) % 7, (pts[b][1] - pts[a][1]) % 7)
        diff = tuple(sorted((dx, dy)))
        if diff in ((0, 2), (0, 3)):
            thm_b_killed += 1
        else:
            b1_tasks.append(("B1", f"pair=({i},{j})_diff={diff}", i, j))

    all_920 = b2_tasks + b1_tasks
    print(f"=== PART 1: Launching ALL {len(all_920)} Exhaustive (9,2,0) Cases on C_7^2 over F_2 (plus {thm_b_killed} Thm B killed) ===", flush=True)
    t_start = time.time()
    all_unsat = True
    with concurrent.futures.ProcessPoolExecutor(max_workers=12) as ex:
        futs = [ex.submit(solve_920_case, t) for t in all_920]
        for fut in concurrent.futures.as_completed(futs):
            kind, tag, st, dt, ncls = fut.result()
            print(f"  [(9,2,0) {kind}] {tag:28s}: {st:5s} ({dt:6.2f}s, {ncls} cls)", flush=True)
            if st != "UNSAT":
                all_unsat = False
    print(f"  --> PART 1 DONE in {time.time()-t_start:.1f}s! ALL_UNSAT = {all_unsat}", flush=True)
    if all_unsat:
        print("  *** 100.00% EXHAUSTIVE PROOF: NO (9, 2, 0) TENSOR EXISTS ON C_7^2 OVER F_2!! ***", flush=True)

    # Part 2: Representative 3-type rank-11 tuples on full 49v C_7^2 over F_2!
    triples = [(7, 3, 1), (7, 2, 2), (6, 4, 1), (6, 3, 2), (5, 4, 2), (5, 3, 3), (4, 4, 3)]
    print(f"\n=== PART 2: Launching {len(triples)} Representative FULL-49v 3-Type Rank-11 Samples on C_7^2 over F_2 ===", flush=True)
    t_start2 = time.time()
    with concurrent.futures.ProcessPoolExecutor(max_workers=7) as ex:
        futs = [ex.submit(solve_3type_sample, tr) for tr in triples]
        for fut in concurrent.futures.as_completed(futs):
            tr, st, dt, ncls = fut.result()
            print(f"  [F2 3-type FULL 49v] C_7^2 {str(tr):10s}: {st:5s} ({dt:6.2f}s, {ncls} cls)", flush=True)
    print(f"  --> PART 2 DONE in {time.time()-t_start2:.1f}s!", flush=True)


if __name__ == "__main__":
    main()
