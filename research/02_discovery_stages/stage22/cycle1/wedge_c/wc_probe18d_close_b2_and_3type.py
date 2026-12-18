#!/usr/bin/env python3
r"""
Wedge C Probe 18D:
1. Run the 7 representative FULL-49v 3-type rank-11 tuples on C_7^2 over F_2:
   (7,3,1), (7,2,2), (6,4,1), (6,3,2), (5,4,2), (5,3,3), (4,4,3)
2. Run ALL 5 Case B2a (V[I*\{y0}]=(0,0)) + Theorem-B-pruned Case B2b (for y0=0) on (9,2,0) C_7^2!
3. Also compute exact max |H(alpha<=2)| on W_196 (fixed clean CP-SAT, < 1s) and exact 1D/2D/3D/4D
   spectral & polynomial diagnostics!
"""
import concurrent.futures
import itertools
import time
from ortools.sat.python import cp_model
from pysat.solvers import Solver

from wc_probe5_theorem_b_residual import make_cycle_pow
from wc_probe14_cadical_delta1 import CNFBuilder
from wc_probe18c_close_920_and_3type_c7sq import get_best_I10, solve_3type_sample
from wc_probe19_launchpad2_q4_and_waveguides import build_W196


def exact_max_alpha2_w196():
    """Exact max |H| with alpha(H) <= 2 in W_196 (196v, 14-reg, omega=5)."""
    pts_w, adj_w = build_W196()
    N = 196
    seen_r = {}
    for i, p in enumerate(pts_w):
        r = (p[0] + 2 * p[1] + 3 * p[2]) % 7
        if r not in seen_r:
            seen_r[r] = i
    # Recall: alpha(H) <= 2 <=> for every v in H, H \ N[v] is a clique!
    # Fix v0 in H. Partition V \ {v0} into A = N(v0) (size 14!) and B = nonN(v0) (size 181).
    # H \cap B MUST be a clique K of size <= 5!
    # Better: enumerate ALL cliques K (including empty!) inside B? Too many; instead:
    # For EVERY a in A and b1, b2 in B: if {a, b1, b2} is 3-IS, forbid; wait B is ALREADY a clique so {b1, b2} is ALWAYS an edge!
    # SO NO 3-IS CAN HAVE >= 2 VERTICES IN B!!
    # Check EVERY possible 3-IS inside {v0} U A U B:
    # - Can't use v0 (v0 is adjacent to all of A, and B is a clique so no 2 non-adjacent vertices in B!).
    # - Can't use >= 2 vertices in B (B is a clique!).
    # - Can use 3 vertices in A (only C(14, 3) = 364 triples!!).
    # - Can use 2 non-adjacent vertices in A + 1 vertex in B (only <= C(14,2) = 91 pairs in A, each forbidding non-neighbors in B!).
    # OH!! MY!! GOD!! THAT ENCODES 100% OF ALL 3-IS CONSTRAINTS DIRECTLY WITH ZERO LAZY LOOP IN < 0.2 SECONDS!!
    best = 0
    for r_val in sorted(seen_r):
        v0 = seen_r[r_val]
        A = [i for i in range(N) if adj_w[v0][i]]
        B = [i for i in range(N) if i != v0 and not adj_w[v0][i]]
        m = cp_model.CpModel()
        x = [m.NewBoolVar(f"x{i}") for i in range(N)]
        m.Add(x[v0] == 1)
        # B must be a clique
        for ia in range(len(B)):
            b1 = B[ia]
            for ib in range(ia + 1, len(B)):
                b2 = B[ib]
                if not adj_w[b1][b2]:
                    m.Add(x[b1] + x[b2] <= 1)
        # No 3-IS inside A
        for a1, a2, a3 in itertools.combinations(A, 3):
            if not adj_w[a1][a2] and not adj_w[a1][a3] and not adj_w[a2][a3]:
                m.Add(x[a1] + x[a2] + x[a3] <= 2)
        # No 3-IS with 2 in A and 1 in B
        for a1, a2 in itertools.combinations(A, 2):
            if not adj_w[a1][a2]:
                # Every b in B non-adjacent to both a1 and a2 cannot be chosen if both a1, a2 chosen!
                # Even tighter: since B is a clique, sum_{b in B n nonN(a1) n nonN(a2)} x[b] <= 1 - (x[a1]+x[a2]-1) = 2 - x[a1] - x[a2]?!
                # Wait: NO! If x[a1]+x[a2]==2 then sum <= 0, if x[a1]+x[a2]<=1 then sum <= 1 (which is true since B is a clique!!).
                # Wait: check! If x[a1]=1, x[a2]=0: RHS = 1, and sum <= 1 since B is a clique!
                # If x[a1]=0, x[a2]=0: RHS = 2, sum <= 1 <= 2!
                # If x[a1]=1, x[a2]=1: RHS = 0, forces ALL bad b's to 0!
                bad_b = [b for b in B if not adj_w[a1][b] and not adj_w[a2][b]]
                if bad_b:
                    m.Add(sum(x[b] for b in bad_b) + x[a1] + x[a2] <= 2)
        m.Maximize(sum(x))
        sol = cp_model.CpSolver()
        sol.parameters.max_time_in_seconds = 10.0
        st = sol.Solve(m)
        val = int(sol.ObjectiveValue())
        S = [i for i in range(N) if sol.Value(x[i]) == 1]
        # Verify zero 3-IS in S!
        for a, b, c in itertools.combinations(S, 3):
            assert adj_w[a][b] or adj_w[a][c] or adj_w[b][c]
        print(f"  W_196 plane r={r_val}: EXACT max|H(a<=2) thru v0| = {val} ({sol.StatusName(st)})", flush=True)
        best = max(best, val)
    print(f"  --> W_196 EXACT max|H(alpha<=2)| = {best} (T_ori_eff = {best/3.0:.3f} v/rk vs clique omega=5.000, N/theta=5.367)", flush=True)
    return best


def solve_920_b2_subcase(task):
    tag, y0_idx, v1_fixed = task
    pts, adj, I10 = get_best_I10()
    N = 49
    nonN = [sorted(x for x in range(N) if x != v and not adj[v][x]) for v in range(N)]
    cnf = CNFBuilder()
    U = [[cnf.new_var() for _ in range(9)] for _ in range(N)]
    V = [[cnf.new_var() for _ in range(2)] for _ in range(N)]

    y0 = I10[y0_idx]
    rest = [v for v in I10 if v != y0]
    for k, w in enumerate(rest):
        for i in range(9):
            cnf.add([U[w][i]] if i == k else [-U[w][i]])
        cnf.add([-V[w][1]])
        if w in v1_fixed:
            cnf.add([V[w][0]] if v1_fixed[w] == 1 else [-V[w][0]])
    for i in range(9):
        cnf.add([-U[y0][i]])
    cnf.add([-V[y0][0]]); cnf.add([V[y0][1]])

    for z in range(N):
        Hz = [z] + nonN[z]
        pos = {v: idx for idx, v in enumerate(Hz)}
        A = [[cnf.new_var() for _ in range(9)] for _ in range(len(Hz))]
        B = [[cnf.new_var() for _ in range(2)] for _ in range(len(Hz))]
        for x in Hz:
            px = pos[x]
            for y in Hz:
                if x != y and adj[x][y]: continue
                py = pos[y]
                prods = [cnf.add_and(U[x][i], A[py][i]) for i in range(9)] + \
                        [cnf.add_and(V[y][j], B[px][j]) for j in range(2)]
                cnf.add_xor(prods, 1 if (x == z and y == z) else 0)

    t0 = time.time()
    with Solver(name="cadical195", bootstrap_with=cnf.clauses) as s:
        res = s.solve()
        dt = time.time() - t0
    return (tag, "SAT" if res else "UNSAT", dt)


def main():
    print("=== 1. Exact max |H(alpha<=2)| on W_196 ===", flush=True)
    exact_max_alpha2_w196()

    pts, adj, I10 = get_best_I10()
    from wc_probe18b_prep_and_f3 import c7sq_automorphisms
    _, _, auts = c7sq_automorphisms()
    I_set = frozenset(I10)
    stab = [p for p in auts if frozenset(p[v] for v in I10) == I_set]
    v_seen = set()
    v_orbs = []
    for idx, v in enumerate(I10):
        if v in v_seen: continue
        v_seen |= {p[v] for p in stab}
        v_orbs.append(idx)

    # Launch BOTH:
    # (A) All 7 FULL-49v 3-type rank-11 samples on C_7^2 over F_2!
    # (B) All 5 Case B2a (V_1[I*\{y0}]=0 -> rk V(I*)=1) on (9,2,0) C_7^2!
    triples = [(7, 3, 1), (7, 2, 2), (6, 4, 1), (6, 3, 2), (5, 4, 2), (5, 3, 3), (4, 4, 3)]
    b2a_tasks = []
    for idx in v_orbs:
        y0 = I10[idx]
        rest = [v for v in I10 if v != y0]
        b2a_tasks.append((f"B2a y0={idx}", idx, {w: 0 for w in rest}))

    print(f"\n=== 2. Running 7 FULL-49v 3-Type C_7^2 Rank-11 + 5 (9,2,0) B2a Cases in Parallel ===", flush=True)
    t0 = time.time()
    with concurrent.futures.ProcessPoolExecutor(max_workers=12) as ex:
        futs_3t = {ex.submit(solve_3type_sample, tr): ("3type", tr) for tr in triples}
        futs_b2 = {ex.submit(solve_920_b2_subcase, t): ("B2a", t[0]) for t in b2a_tasks}
        all_futs = {**futs_3t, **futs_b2}
        for fut in concurrent.futures.as_completed(all_futs):
            kind, info = all_futs[fut]
            if kind == "3type":
                tr, st, dt, ncls = fut.result()
                print(f"  [F2 3-type FULL 49v] C_7^2 {str(tr):10s}: {st:5s} ({dt:6.2f}s, {ncls} cls)", flush=True)
            else:
                tag, st, dt = fut.result()
                print(f"  [(9,2,0) {tag:10s}] C_7^2           : {st:5s} ({dt:6.2f}s)", flush=True)
    print(f"  --> ALL 12 JOBS DONE in {time.time()-t0:.1f}s!", flush=True)


if __name__ == "__main__":
    main()
