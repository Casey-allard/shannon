"""Range of the per-coordinate difference law of dominant-type codeword pairs allowed by the
2-block Marton law: q in S(C7 x C7), q(a,b) = x_(a,b)/theta^2, class c = circular |a-b|.
Also Lambda(C7,q) near uniform (quadratic gap constant)."""
import math, warnings, json
import numpy as np, cvxpy as cp
from graphs import cycle, strong
from th_face import th_problem

th7 = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
A = strong(cycle(7), cycle(7))
cls = np.array([min((a - b) % 7, (b - a) % 7) for a in range(7) for b in range(7)])
res = {}
for eps in (1e-4, 1e-6, 1e-8):
    row = {}
    for c in range(4):
        vals = []
        for sense in (1, -1):
            Y, x, cons = th_problem(A)
            obj = cp.Maximize(sense * cp.sum(x[np.where(cls == c)[0]]))
            p = cp.Problem(obj, cons + [cp.sum(x) >= th7 ** 2 - eps])
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                p.solve(solver="CLARABEL")
            vals.append(sense * p.value / th7 ** 2)
        row[c] = (vals[1], vals[0])
    res[str(eps)] = row
    print(f"eps={eps:g}: P(|a-b|=c) range over S(C7^2):",
          {c: (round(lo, 5), round(hi, 5)) for c, (lo, hi) in row.items()}, " uniform:", [1/7, 2/7, 2/7, 2/7])
# Lambda(C7, q) gap near uniform
Acyc = cycle(7)
def Lam(q):
    Y, x, cons = th_problem(Acyc)
    p = cp.Problem(cp.Maximize(q @ cp.log(x)), cons)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        p.solve(solver="CLARABEL")
    return -np.sum(q * np.log(q)) + p.value
U = np.ones(7) / 7
print("Lambda(U) =", Lam(U), " log theta =", math.log(th7))
rng = np.random.default_rng(3)
cs = []
for _ in range(20):
    d = rng.standard_normal(7); d -= d.mean(); d /= np.linalg.norm(d)
    for t in (0.02, 0.05):
        q = U + t * d
        gap = math.log(th7) - Lam(q)
        cs.append(gap / t ** 2)
print("gap/|q-U|^2 over 40 samples: min %.4f max %.4f" % (min(cs), max(cs)))
res["gap_over_sq_min"] = min(cs); res["gap_over_sq_max"] = max(cs)
with open("pair_law_range.json", "w") as fh:
    json.dump(res, fh, indent=1)
