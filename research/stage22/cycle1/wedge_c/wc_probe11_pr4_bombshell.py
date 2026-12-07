#!/usr/bin/env python3
"""
Wedge C Probe 11: IMMEDIATE AUDIT OF BOMBSHELL #1 (PR_4(C_5) ?= 2 & PR_4(C_7) ?= 3!)
Check if C_5 indep_zero PR=2 ['12', '13'] (which hit 2.85e-3 in 600 L-BFGS iters!)
converges to 1e-15 (EXACT!) or blows up (BORDER RANK 2!), AND test exact CP-SAT over F_2, F_3, F_5!
Also inspect the exact matrices f, g, p, q!
And test C_7 at PR_4 <= 3!!
"""
import itertools
import numpy as np
from scipy.optimize import minimize
from ortools.sat.python import cp_model

from wc_probe5_theorem_b_residual import make_cycle_pow


def test_pr4_high_prec(name, n, r_kinds, mode="indep_zero", maxiter=5000, trials=10):
    _, adj, _ = make_cycle_pow(n, 1)
    N = n
    mask = np.zeros((N, N, N, N), dtype=bool)
    for x1, x2, x3, x4 in itertools.product(range(N), repeat=4):
        if mode == "indep_zero":
            pts4 = (x1, x2, x3, x4)
            is_ind = True
            for a in range(4):
                for b in range(a + 1, 4):
                    if pts4[a] != pts4[b] and adj[pts4[a]][pts4[b]]:
                        is_ind = False
                        break
                if not is_ind:
                    break
            if is_ind:
                mask[x1, x2, x3, x4] = True
        elif mode == "4-cycle":
            c4_ok = ((x1 == x2 or adj[x1][x2]) and (x2 == x3 or adj[x2][x3]) and
                     (x3 == x4 or adj[x3][x4]) and (x4 == x1 or adj[x4][x1]))
            if not c4_ok or (x1 == x2 == x3 == x4):
                mask[x1, x2, x3, x4] = True
    targ = np.zeros((N, N, N, N), dtype=float)
    for x in range(N):
        targ[x, x, x, x] = 1.0

    sizes = [(N*N, N*N) if k in ('12', '13', '14') else (N, N**3) for k in r_kinds]
    tot = sum(a + b for a, b in sizes)

    def unpack(p):
        res, idx = [], 0
        for k, (sa, sb) in zip(r_kinds, sizes):
            fa = p[idx:idx+sa]; idx += sa
            fb = p[idx:idx+sb]; idx += sb
            res.append((k, fa.reshape(N, N) if k in ('12','13','14') else fa.reshape(N),
                           fb.reshape(N, N) if k in ('12','13','14') else fb.reshape(N, N, N)))
        return res

    def fun_grad(p):
        terms = unpack(p)
        T = np.zeros((N, N, N, N))
        for k, fa, fb in terms:
            if k == '12': T += np.einsum('ab,cd->abcd', fa, fb)
            elif k == '13': T += np.einsum('ac,bd->abcd', fa, fb)
            elif k == '14': T += np.einsum('ad,bc->abcd', fa, fb)
            elif k == '1': T += np.einsum('a,bcd->abcd', fa, fb)
        E = np.where(mask, T - targ, 0.0)
        loss = 0.5 * float(np.sum(E * E))
        gs = []
        for k, fa, fb in terms:
            if k == '12':
                gs.append(np.einsum('abcd,cd->ab', E, fb).ravel())
                gs.append(np.einsum('abcd,ab->cd', E, fa).ravel())
            elif k == '13':
                gs.append(np.einsum('abcd,bd->ac', E, fb).ravel())
                gs.append(np.einsum('abcd,ac->bd', E, fa).ravel())
            elif k == '14':
                gs.append(np.einsum('abcd,bc->ad', E, fb).ravel())
                gs.append(np.einsum('abcd,ad->bc', E, fa).ravel())
            elif k == '1':
                gs.append(np.einsum('abcd,bcd->a', E, fb).ravel())
                gs.append(np.einsum('abcd,a->bcd', E, fa).ravel())
        return loss, np.concatenate(gs)

    rng = np.random.default_rng(77)
    best_mx = 1e9
    best_p = None
    best_norm = 0.0
    for _ in range(trials):
        res = minimize(fun_grad, rng.normal(scale=0.3, size=tot), jac=True, method="L-BFGS-B",
                       options={"maxiter": maxiter, "ftol": 1e-20, "gtol": 1e-14})
        terms = unpack(res.x)
        T = np.zeros((N, N, N, N))
        for k, fa, fb in terms:
            if k == '12': T += np.einsum('ab,cd->abcd', fa, fb)
            elif k == '13': T += np.einsum('ac,bd->abcd', fa, fb)
            elif k == '14': T += np.einsum('ad,bc->abcd', fa, fb)
            elif k == '1': T += np.einsum('a,bcd->abcd', fa, fb)
        mx = float(np.max(np.abs(np.where(mask, T - targ, 0.0))))
        if mx < best_mx:
            best_mx = mx
            best_p = res.x.copy()
            best_norm = float(np.max(np.abs(res.x)))
        if mx < 1e-12:
            break
    print(f"  {name} {mode:10s} {r_kinds}: best max_err={best_mx:.3e}, max|param|={best_norm:.3e}", flush=True)
    return best_mx, best_p


def test_pr4_c5_finite_field(p):
    """Exact CP-SAT for C_5 indep_zero PR_4 = 2 ['12', '13'] over F_p!"""
    _, adj, _ = make_cycle_pow(5, 1)
    N = 5
    m = cp_model.CpModel()
    f = [[m.NewIntVar(0, p - 1, f"f_{a}_{b}") for b in range(N)] for a in range(N)]
    g = [[m.NewIntVar(0, p - 1, f"g_{c}_{d}") for d in range(N)] for c in range(N)]
    P = [[m.NewIntVar(0, p - 1, f"p_{a}_{c}") for c in range(N)] for a in range(N)]
    Q = [[m.NewIntVar(0, p - 1, f"q_{b}_{d}") for d in range(N)] for b in range(N)]
    for x1, x2, x3, x4 in itertools.product(range(N), repeat=4):
        pts4 = (x1, x2, x3, x4)
        is_ind = True
        for a in range(4):
            for b in range(a + 1, 4):
                if pts4[a] != pts4[b] and adj[pts4[a]][pts4[b]]:
                    is_ind = False; break
            if not is_ind: break
        if not is_ind:
            continue
        t1 = m.NewIntVar(0, (p - 1) ** 2, f"t1_{x1}{x2}{x3}{x4}")
        t2 = m.NewIntVar(0, (p - 1) ** 2, f"t2_{x1}{x2}{x3}{x4}")
        m.AddMultiplicationEquality(t1, [f[x1][x2], g[x3][x4]])
        m.AddMultiplicationEquality(t2, [P[x1][x3], Q[x2][x4]])
        q = m.NewIntVar(0, 2 * (p - 1), f"qv_{x1}{x2}{x3}{x4}")
        if x1 == x2 == x3 == x4:
            rem = m.NewIntVar(1, p - 1, f"r_{x1}")
            m.Add(t1 + t2 == p * q + rem)
        else:
            m.Add(t1 + t2 == p * q)
    s = cp_model.CpSolver()
    s.parameters.max_time_in_seconds = 10.0
    s.parameters.num_search_workers = 8
    st = s.Solve(m)
    print(f"  EXACT F_{p} CP-SAT C_5 indep_zero PR=2 ['12','13']: {s.StatusName(st)} ({s.WallTime():.3f}s)", flush=True)
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        fv = [[s.Value(f[a][b]) for b in range(N)] for a in range(N)]
        gv = [[s.Value(g[a][b]) for b in range(N)] for a in range(N)]
        Pv = [[s.Value(P[a][b]) for b in range(N)] for a in range(N)]
        Qv = [[s.Value(Q[a][b]) for b in range(N)] for a in range(N)]
        print(f"    *** EXACT WITNESS OVER F_{p}!! ***")
        print(f"    f = {fv}")
        print(f"    g = {gv}")
        print(f"    P = {Pv}")
        print(f"    Q = {Qv}")


if __name__ == "__main__":
    print("=== 1. High-Precision L-BFGS on C_5 (PR=2) & C_7 (PR=3) ===", flush=True)
    test_pr4_high_prec("C_5", 5, ['12', '13'], "indep_zero", maxiter=5000, trials=10)
    test_pr4_high_prec("C_5", 5, ['12', '14'], "indep_zero", maxiter=5000, trials=10)
    test_pr4_high_prec("C_5", 5, ['12', '12'], "4-cycle", maxiter=5000, trials=10)
    test_pr4_high_prec("C_7", 7, ['12', '13', '14'], "indep_zero", maxiter=2000, trials=5)
    test_pr4_high_prec("C_7", 7, ['12', '13', '1'], "indep_zero", maxiter=2000, trials=5)

    print("\n=== 2. Exact Finite-Field CP-SAT for C_5 PR_4 = 2 ['12', '13'] ===", flush=True)
    for p in [2, 3, 5]:
        test_pr4_c5_finite_field(p)
