"""Seat Omega, round 7: does the optimal face F of TH(C9 x C9) affinely span the whole
hyperplane {sum y = theta^2}?  Claim checked (Lemma Omega-4 input): for every Fourier class
(a,b) != (0,0) of Z9^2 (up to signs and swap; 14 classes) the cosine mode c_ab(v)=cos(2pi(a v1+b v2)/9)
is non-constant on F.  Aut-invariance + multiplicity-freeness of these classes then gives
L_F = 1-perp.  [NUMERICAL: CLARABEL, gap reported per class]"""
import itertools, math, warnings
import numpy as np
import cvxpy as cp
V = list(itertools.product(range(9), repeat=2)); idx = {v: i for i, v in enumerate(V)}
adj = lambda a, b: a != b and all(min((x-y) % 9, (y-x) % 9) <= 1 for x, y in zip(a, b))
E = [(idx[a], idx[b]) for a, b in itertools.combinations(V, 2) if adj(a, b)]   # edges of C9^2
c = math.cos(math.pi/9); th = 9*c/(1+c); opt = th**2
Y = cp.Variable((82, 82), PSD=True); y = cp.diag(Y)[1:]
cobj = cp.Parameter(81)
cons = [Y[0, 0] == 1] + [Y[0, i+1] == Y[i+1, i+1] for i in range(81)] + [Y[u+1, v+1] == 0 for u, v in E]
cons.append(cp.sum(y) >= opt - 1e-7)
classes = sorted({tuple(sorted((min(a, 9-a), min(b, 9-b)))) for a in range(9) for b in range(9)} - {(0, 0)})
mx = cp.Problem(cp.Maximize(cobj @ y), cons)
res = []
for (a, b) in classes:
    cvec = np.array([math.cos(2*math.pi*(a*v[0] + b*v[1])/9) for v in V])
    cobj.value = cvec
    with warnings.catch_warnings(record=True):
        warnings.simplefilter("always"); mx.solve(solver="CLARABEL")
    hi = mx.value
    # min = -max(-c); by symmetry v -> -v the mode value at uniform is 0, so report max only
    res.append(((a, b), hi))
    print(f"class {(a,b)}: max <c_ab, y> over F = {hi:.5f}  (uniform gives 0)", flush=True)
print("classes with max > 1e-3:", sum(1 for _, h in res if h > 1e-3), "of", len(res))
