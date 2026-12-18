"""18_min_B_over_q.py -- direct search for min_q B(q)=c(q)/Delta(q) for E=triv scalar family."""
import numpy as np, json
from scipy.optimize import minimize
HERE = "/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/coding_hierarchy"
d2 = json.load(open(HERE + "/n2_graph_results.json"))["triv"]
P = np.array(d2["P"]); Dvec = np.array(d2["D"], float); om = d2["om"]
s = 0.3887395330; TH2 = 3.3176672073940954 ** 2

def Bfun(q):
    S = P.T @ q
    # proper: only over support
    supp = q > 1e-15
    lam = np.min(S[supp] / q[supp])
    if lam <= s: return 1e9, lam
    c = (1 - s) / (lam - s)
    D = float(np.sum(q ** 2 / Dvec))
    return c / D, lam

def obj(z):
    q = np.exp(np.clip(z - z.max(), -50, 0)); q = q / q.sum()
    return Bfun(q)[0]

rng = np.random.default_rng(0)
starts = []
q0 = np.zeros(10); q0[5] = 0.5; q0[9] = 0.5
starts.append(np.log(q0 + 1e-12))
starts.append(np.zeros(10))
for _ in range(60):
    starts.append(rng.normal(0, 2.0, 10))
best = (1e9, None)
for z0 in starts:
    r = minimize(obj, z0, method="Nelder-Mead", options={"maxiter": 3000, "xatol": 1e-9, "fatol": 1e-12})
    if r.fun < best[0]: best = (r.fun, r.x)
print("min B(q) found =", best[0], " theta^2 =", TH2)
q = np.exp(best[1] - best[1].max()); q /= q.sum()
print("q*:", np.round(q, 4).tolist(), "B", Bfun(q), "lam", Bfun(q)[1])
# also print best B found without optimizer: scan q on boundary (single-orbit) etc.
for i in range(10):
    e = np.zeros(10); e[i] = 1.0
    print(i, om[i], "B(e_i)=", Bfun(e)[0], "lam=", Bfun(e)[1], "D=", Dvec[i])
json.dump({"minB": float(best[0]), "q": q.tolist()}, open(HERE + "/r3_minB_over_q.json", "w"), indent=1)