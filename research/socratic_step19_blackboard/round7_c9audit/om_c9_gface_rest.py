"""Seat Omega: finish the G-side face anatomy of C9^2 (hypothesis: the face directions are exactly
the Fourier classes (a,4), a != 0).  Classes (3,4),(4,4), and (0,4),(1,3) at two deltas to separate
sqrt(delta) noise from genuine directions."""
import itertools, math, warnings
import numpy as np
import cvxpy as cp
V = list(itertools.product(range(9), repeat=2)); idx = {v: i for i, v in enumerate(V)}
adj = lambda a, b: a != b and all(min((x-y) % 9, (y-x) % 9) <= 1 for x, y in zip(a, b))
E = [(idx[a], idx[b]) for a, b in itertools.combinations(V, 2) if adj(a, b)]
c = math.cos(math.pi/9); th = 9*c/(1+c); opt = th**2
Y = cp.Variable((82, 82), PSD=True); y = cp.diag(Y)[1:]
cobj = cp.Parameter(81); dl = cp.Parameter(nonneg=True)
cons = [Y[0, 0] == 1] + [Y[0, i+1] == Y[i+1, i+1] for i in range(81)] + [Y[u+1, v+1] == 0 for u, v in E]
cons.append(cp.sum(y) >= opt - dl)
pr = cp.Problem(cp.Maximize(cobj @ y), cons)
for cls, deltas in (((3, 4), (1e-7,)), ((4, 4), (1e-7,)), ((0, 4), (1e-5, 1e-7)), ((1, 3), (1e-5, 1e-7)), ((1, 4), (1e-5, 1e-7))):
    cobj.value = np.array([math.cos(2*math.pi*(cls[0]*v[0] + cls[1]*v[1])/9) for v in V])
    for d in deltas:
        dl.value = d
        with warnings.catch_warnings(record=True):
            warnings.simplefilter("always"); pr.solve(solver="CLARABEL")
        print(f"class {cls} delta={d:.0e}: max = {pr.value:.5f}", flush=True)
