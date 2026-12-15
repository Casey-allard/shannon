"""rho(C5) = sup_q theta_w(C5,q)/alpha_w(C5,q).  Rigorous bound: theta_w <= max over QSTAB(C5)
= max(alpha_w, sum(q)/2) <= (5/4) alpha_w.  Numerically the sup is sqrt(5)/2 at uniform q."""
import numpy as np, cvxpy as cp, warnings, itertools
from graphs import cycle

A = cycle(5)
Y = cp.Variable((6, 6), symmetric=True)
w = cp.Parameter(5, nonneg=True)
x = cp.hstack([Y[v + 1, v + 1] for v in range(5)])
cons = [Y >> 0, Y[0, 0] == 1] + [Y[0, v + 1] == Y[v + 1, v + 1] for v in range(5)] + \
       [Y[i + 1, (i + 1) % 5 + 1] == 0 for i in range(5)]
prob = cp.Problem(cp.Maximize(w @ x), cons)
indep = [S for r in (1, 2) for S in itertools.combinations(range(5), r) if all(A[i, j] == 0 for i, j in itertools.combinations(S, 2))]


def ratio(q):
    q = np.abs(q) / np.abs(q).sum()
    w.value = q
    prob.solve(solver="CLARABEL")
    aw = max(q[list(S)].sum() for S in indep)
    return prob.value / aw, prob.value, aw, max(aw, q.sum() / 2) / aw


rng = np.random.default_rng(7)
best = (0, None)
for _ in range(400):
    q = rng.dirichlet(np.ones(5) * rng.choice([0.3, 1, 5, 50]))
    r = ratio(q)[0]
    if r > best[0]:
        best = (r, q)
print("random search best ratio", best[0], "at q", np.round(best[1] / best[1].sum(), 4))
print("uniform ratio", ratio(np.ones(5))[0], "sqrt(5)/2 =", np.sqrt(5) / 2)
print("QSTAB bound at uniform", ratio(np.ones(5))[3], "(rigorous rho <= 5/4)")
