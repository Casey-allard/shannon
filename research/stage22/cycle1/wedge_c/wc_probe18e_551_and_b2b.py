#!/usr/bin/env python3
r"""
Wedge C Probe 18E:
1. Run the LAST untested 3-type partition of 11 on FULL 49v C_7^2 over F_2: (5, 5, 1)!
   (Completing 100% coverage of ALL 10 non-trivial partitions of 11 on C_7^2!)
2. Test Case B2b (with Theorem B forced zeros + lex-first w with V_1(w)=1) on C_7^2 (9, 2, 0) for y0=0!
3. Also test gauge-fixed 3-type r=7 on C_5^2 ((3,2,2), (3,3,1), (4,2,1)) via CaDiCaL195 (timeout-protected via subprocess)
   to see if SR_{F_2}(C_5^2) = 7 < 8 = minrk_{F_2}(C_5^2) exists in 3-type!
"""
import concurrent.futures
import itertools
import time
from pysat.solvers import Solver

from wc_probe5_theorem_b_residual import make_cycle_pow
from wc_probe14_cadical_delta1 import CNFBuilder
from wc_probe18c_close_920_and_3type_c7sq import get_best_I10, solve_3type_sample
from wc_probe18d_close_b2_and_3type import solve_920_b2_subcase


def solve_c5sq_3type_r7(task):
    """Test 3-type r=7 on C_5^2 with exact basis gauge-fixing on I5."""
    r1, r2, r3, u_idx, v_idx, w_idx = task
    pts5, adj5, _ = make_cycle_pow(5, 2)
    N = 25
    I5 = [pts5.index((k, (2 * k) % 5)) for k in range(5)]
    nonN_c = [[i for i in range(N) if i == v or not adj5[v][i]] for v in range(N)]

    cnf = CNFBuilder()
    U = [[cnf.new_var() for _ in range(r1)] for _ in range(N)]
    V = [[cnf.new_var() for _ in range(r2)] for _ in range(N)]
    W = [[cnf.new_var() for _ in range(r3)] for _ in range(N)]
    for k, idx in enumerate(u_idx):
        x = I5[idx]
        for i in range(r1): cnf.add([U[x][i]] if i == k else [-U[x][i]])
    for k, idx in enumerate(v_idx):
        y = I5[idx]
        for j in range(r2): cnf.add([V[y][j]] if j == k else [-V[y][j]])
    for k, idx in enumerate(w_idx):
        z = I5[idx]
        for l in range(r3): cnf.add([W[z][l]] if l == k else [-W[z][l]])
    # Pure vertices in I5: if a vertex is only in u_idx, zero its V and W on non-overlap? No, keep minimal gauge-fix for SAT hunt!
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
    # Use glucose42 with 45s budget so it never hangs!
    import threading
    with Solver(name="glucose42", bootstrap_with=cnf.clauses) as s:
        timer = threading.Timer(45.0, s.interrupt)
        timer.start()
        res = s.solve_limited(expect_interrupt=True)
        timer.cancel()
        dt = time.time() - t0
        st = "SAT" if res is True else ("UNSAT" if res is False else "TIMEOUT")
    return ((r1, r2, r3), st, dt)


def main():
    pts, adj, I10 = get_best_I10()
    # Build Theorem-B-pruned B2b tasks for y0 = 0!
    y0 = I10[0]
    rest = [v for v in I10 if v != y0]
    # Check which w in rest have diff(w, y0) in {(0,2), (0,3)} (forced V_1(w) = 0 by Thm B!)
    forced_zero = []
    open_w = []
    for w in rest:
        dx = min((pts[y0][0] - pts[w][0]) % 7, (pts[w][0] - pts[y0][0]) % 7)
        dy = min((pts[y0][1] - pts[w][1]) % 7, (pts[w][1] - pts[y0][1]) % 7)
        diff = tuple(sorted((dx, dy)))
        if diff in ((0, 2), (0, 3)):
            forced_zero.append(w)
        else:
            open_w.append(w)
    print(f"For y0=0: {len(forced_zero)} forced zero by Thm B, {len(open_w)} open w's for lex-first V_1(w)=1.", flush=True)
    b2b_tasks = []
    for k, w in enumerate(open_w):
        fixed = {z: 0 for z in forced_zero}
        for prev in open_w[:k]:
            fixed[prev] = 0
        fixed[w] = 1
        b2b_tasks.append((f"B2b y0=0 lex={k}", 0, fixed))

    c5_tasks = [
        (3, 2, 2, [0, 1, 2], [2, 3], [3, 4]),
        (3, 3, 1, [0, 1, 2], [1, 3, 4], [0]),
        (4, 2, 1, [0, 1, 2, 3], [0, 4], [1]),
    ]

    print(f"Launching (5,5,1) FULL-49v C_7^2 + {len(b2b_tasks)} B2b(y0=0) cases + {len(c5_tasks)} C_5^2 r=7 3-type hunts...", flush=True)
    t0 = time.time()
    with concurrent.futures.ProcessPoolExecutor(max_workers=12) as ex:
        f_551 = ex.submit(solve_3type_sample, (5, 5, 1))
        f_b2b = [ex.submit(solve_920_b2_subcase, t) for t in b2b_tasks]
        f_c5  = [ex.submit(solve_c5sq_3type_r7, t) for t in c5_tasks]
        all_f = {f_551: "551"}
        for f in f_b2b: all_f[f] = "b2b"
        for f in f_c5:  all_f[f] = "c5"
        for fut in concurrent.futures.as_completed(all_f):
            kind = all_f[fut]
            if kind == "551":
                tr, st, dt, ncls = fut.result()
                print(f"  [F2 3-type FULL 49v] C_7^2 {str(tr):10s}: {st:5s} ({dt:6.2f}s, {ncls} cls)", flush=True)
            elif kind == "b2b":
                tag, st, dt = fut.result()
                print(f"  [(9,2,0) {tag:14s}] C_7^2       : {st:5s} ({dt:6.2f}s)", flush=True)
            else:
                tr, st, dt = fut.result()
                print(f"  [F2 3-type r=7] C_5^2 {str(tr):10s} : {st:7s} ({dt:6.2f}s)", flush=True)
    print(f"ALL DONE in {time.time()-t0:.1f}s!", flush=True)


if __name__ == "__main__":
    main()
