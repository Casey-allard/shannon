"""Hu-Tamo-Shayevitz LP variation f* (arXiv:1804.05529, LP (5)) on weighted pentagons C5[q].

f*(G) = max sum_x w(x) s.t. sum_{x in S} w(x) <= f(G_S) for all S subset V(G), w >= 0.

For G = C5[q] (blob v = q_v independent copies) the LP is invariant under permuting copies
inside a blob, so an optimum is constant on blobs and the constraints reduce to count
vectors 0 <= s <= q:  sum_v s_v w_v <= f(C5[s]).  (Exact symmetry reduction.)

f tested:  theta (Prop 6 of HTS says theta* = theta),
           Hf = max(alpha_w, |s|/2)  (= fractional Haemers over every field on C5[s], Thm D1;
                                       a LOWER bound for minrk_F, so LP value <= minrk_F*),
           geometric mean theta^a Hf^(1-a).
Two LP solvers: HiGHS (scipy) and CLARABEL (cvxpy).
"""
import itertools, sys
import numpy as np
import cvxpy as cp
from scipy.optimize import linprog

EDGES = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0)]
INDEP = [(0, 2), (0, 3), (1, 3), (1, 4), (2, 4)]


def theta_w(s):
    s = np.asarray(s, float)
    X = cp.Variable((5, 5), PSD=True)
    r = np.sqrt(s)
    cons = [cp.trace(X) == 1] + [X[i, j] == 0 for i, j in EDGES]
    p = cp.Problem(cp.Maximize(cp.sum(cp.multiply(np.outer(r, r), X))), cons)
    p.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    return p.value


def alpha_w(s):
    return max([0] + [s[i] + s[j] for i, j in INDEP] + list(s))


def hf(s):
    return max(alpha_w(s), sum(s) / 2.0)


def solve_lp(q, fvals):
    svecs = list(fvals.keys())
    A = np.array(svecs, float)
    b = np.array([fvals[s] for s in svecs])
    r1 = linprog(-np.array(q, float), A_ub=A, b_ub=b, bounds=[(0, None)] * 5, method="highs")
    w = cp.Variable(5, nonneg=True)
    p = cp.Problem(cp.Maximize(np.array(q, float) @ w), [A @ w <= b])
    p.solve(solver=cp.CLARABEL)
    return -r1.fun, p.value, r1.x


def main():
    tests = [(2, 1, 1, 1, 2), (3, 1, 1, 1, 3), (6, 1, 1, 1, 6), (10, 1, 1, 1, 10),
             (3, 4, 3, 4, 4), (2, 2, 2, 2, 3), (12, 3, 1, 1, 11)]
    for q in tests:
        rng = [range(qi + 1) for qi in q]
        th, hv = {}, {}
        for s in itertools.product(*rng):
            if sum(s) == 0:
                continue
            th[s] = theta_w(s)
            hv[s] = hf(s)
        tq, hq = th[q], hv[q]
        out = [f"q={q}  theta_w={tq:.9f}  chi_f=Hf={hq:.4f}  #constraints={len(th)}"]
        for name, fv in [("theta*", th), ("Hf*(<=minrk*)", hv),
                         ("(theta^.5 Hf^.5)*", {s: th[s] ** .5 * hv[s] ** .5 for s in th}),
                         ("(theta^.9 Hf^.1)*", {s: th[s] ** .9 * hv[s] ** .1 for s in th})]:
            a, b2, x = solve_lp(q, fv)
            out.append(f"   {name:20s} HiGHS={a:.9f} CLARABEL={b2:.9f}  minus theta_w={a - tq:+.2e}")
        print("\n".join(out), flush=True)


if __name__ == "__main__":
    main()
