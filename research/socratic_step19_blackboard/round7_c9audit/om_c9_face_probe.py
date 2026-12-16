"""Seat Omega, round 7: is vertex 0 removable from the complement face of C9^2?
Claim checked: min x_0 over the delta-optimal face of TH(complement of C9 x C9) stays near the
uniform value 81/th^2/81 (=> no proper part of C9^2 keeps the complement's theta), with the
sqrt(delta) scaling expected of a single-point face.  [NUMERICAL]"""
import itertools, math, warnings
import numpy as np
import cvxpy as cp
V = list(itertools.product(range(9), repeat=2)); idx = {v: i for i, v in enumerate(V)}
adj = lambda a, b: a != b and all(min((x-y) % 9, (y-x) % 9) <= 1 for x, y in zip(a, b))
E = [(idx[a], idx[b]) for a, b in itertools.combinations(V, 2) if not adj(a, b)]
c = math.cos(math.pi/9); th = 9*c/(1+c); opt = 81/th**2
for delta in (1e-4, 1e-5, 1e-6):
    Y = cp.Variable((82, 82), PSD=True); x = cp.diag(Y)[1:]
    cons = [Y[0, 0] == 1] + [Y[0, i+1] == Y[i+1, i+1] for i in range(81)] + [Y[u+1, v+1] == 0 for u, v in E]
    cons.append(cp.sum(x) >= opt - delta)
    pr = cp.Problem(cp.Minimize(x[0]), cons)
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always"); pr.solve(solver="CLARABEL")
    print(f"delta={delta:.0e}: min x_0 = {pr.value:.6f} (uniform {opt/81:.6f}); drop/sqrt(delta) = {(opt/81-pr.value)/math.sqrt(delta):.3f}; status {pr.status}{' (warn)' if w else ''}", flush=True)
