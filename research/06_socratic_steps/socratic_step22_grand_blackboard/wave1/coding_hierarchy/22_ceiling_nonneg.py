"""22_ceiling_nonneg.py -- QCQP on q>=0 and copositive-style SDP certificate for (∗).

(∗) ∀q>=0: max_{a in V} q^T A_a q >= theta^2 q^T Dinv q.
Sufficient: exists lambda in simplex with M=sum lambda_a (A_a - theta^2 Dinv)
   copositive;  test the tractable subclass M = P (PSD) + N (entrywise >=0).
"""
import numpy as np, json, os
import cvxpy as cp
from scipy.optimize import minimize

HERE = "/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/coding_hierarchy"
TH2 = 3.3176672073940954 ** 2
V = np.load(HERE + "/r4_lp_vertices.npy")
G = np.load(HERE + "/r4_G_matrix.npy")
meta = json.load(open(HERE + "/r4_lp_vertices.json"))
free = meta["free"]; i0 = meta["i0"]; n = 10
d2 = json.load(open(HERE + "/n2_graph_results.json"))["triv"]
Dvec = np.array(d2["D"], float); Dinv = np.diag(1.0 / Dvec)

def full_a(x):
    a = np.zeros(n); a[i0] = 1.0
    for j, t in enumerate(free): a[t] = x[j]
    return a

As = np.stack([G @ np.diag(full_a(x)) @ G.T for x in V])
nv = len(V)

# ---------- QCQP over q>=0: q=exp(z) ----------
def Bsh(q):
    den = float(q @ Dinv @ q)
    return float(np.einsum('i,nij,j->n', q, As, q).max() / den)

rng = np.random.default_rng(0)
best = (1e9, None)
for i in range(2000):
    q = rng.dirichlet(np.ones(10) * 0.4)
    v = Bsh(q)
    if v < best[0]: best = (v, q.copy())
print("random q>=0 (dirichlet): min B_sharp =", best[0])

def obj(z):
    z = np.clip(z, -60, 60)
    q = np.exp(z - z.max())
    return Bsh(q)

starts = [np.log(best[1] + 1e-12), np.zeros(10)]
# e_i and pair starts
for i in range(10):
    e = np.zeros(10); e[i] = 1.0
    starts.append(np.log(e + 1e-6))
for _ in range(15): starts.append(rng.normal(0, 2.0, 10))
for z0 in starts:
    rr = minimize(obj, z0, method="Nelder-Mead", options={"maxiter": 3000, "xatol": 1e-10, "fatol": 1e-12})
    if rr.fun < best[0]: best = (rr.fun, np.exp(rr.x - rr.x.max()) / np.exp(rr.x - rr.x.max()).sum())
print("local min over q>=0: B_sharp =", best[0], " theta^2 =", TH2)
print("q*:", np.round(best[1], 4).tolist())
json.dump({"min_Bsharp_nonneg": float(best[0]), "qstar": best[1].tolist()},
          open(HERE + "/r4_ceiling_nonneg_qcqp.json", "w"), indent=1)

# ---------- SDP certificate: M = PSD + nonneg-entrywise  ----------
lam = cp.Variable(nv, nonneg=True)
P = cp.Variable((10, 10), PSD=True)
N = cp.Variable((10, 10), nonneg=True)
M = sum(lam[i] * (As[i] - TH2 * Dinv) for i in range(nv))
prob = cp.Problem(cp.Minimize(0), [cp.sum(lam) == 1, M == P + N])
try:
    prob.solve(solver=cp.CLARABEL)
except Exception as e:
    print("solver exc", repr(e))
print("DNN-copositive SDP:", prob.status, prob.value)
if prob.status in ("optimal", "optimal_inaccurate") and lam.value is not None:
    lv = np.asarray(lam.value).ravel()
    print("support:", [(int(i), round(float(lv[i]),4)) for i in range(nv) if lv[i] > 1e-5][:20])
    json.dump({"status": prob.status, "lambda": lv.tolist()}, open(HERE + "/r4_ceiling_copos_sdp.json", "w"), indent=1)
else:
    json.dump({"status": prob.status}, open(HERE + "/r4_ceiling_copos_sdp.json", "w"))