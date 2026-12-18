"""26_dnn_margin.py -- max-margin DNN certificate: maximize t s.t. P>=tI, N>=t (entrywise), P+N=M(lam)."""
import numpy as np, json
import cvxpy as cp
HERE = "/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/coding_hierarchy"
TH2 = 3.3176672073940954 ** 2
V = np.load(HERE + "/r4_lp_vertices.npy"); G = np.load(HERE + "/r4_G_matrix.npy")
meta = json.load(open(HERE + "/r4_lp_vertices.json")); free = meta["free"]; i0 = meta["i0"]; n = 10
d2 = json.load(open(HERE + "/n2_graph_results.json"))["triv"]; Dvec = np.array(d2["D"], float); Dinv = np.diag(1.0 / Dvec)
nv = len(V)
def full_a(x):
    a = np.zeros(n); a[i0] = 1.0
    for j, t in enumerate(free): a[t] = x[j]
    return a
As = np.stack([G @ np.diag(full_a(x)) @ G.T for x in V])
lam = cp.Variable(nv, nonneg=True); P = cp.Variable((10, 10), symmetric=True); N = cp.Variable((10, 10), nonneg=True); t = cp.Variable()
M = sum(lam[i] * (As[i] - TH2 * Dinv) for i in range(nv))
con = [cp.sum(lam) == 1, M == P + N, P - t * np.eye(10) >> 0, N >= t]
prob = cp.Problem(cp.Maximize(t), con)
prob.solve(solver=cp.CLARABEL)
print("max-margin DNN status:", prob.status, " t =", None if t.value is None else float(t.value))
if t.value is not None:
    lv = np.asarray(lam.value).ravel()
    print(" support:", [(int(i), round(float(lv[i]),5)) for i in range(nv) if lv[i] > 1e-5], "sum", lv.sum())
    Pv = np.asarray(P.value); Nv = np.asarray(N.value)
    print(" P min eig - t:", np.linalg.eigvalsh((Pv+Pv.T)/2)[0] - float(t.value), " N min - t:", Nv.min() - float(t.value))
    json.dump({"t": float(t.value), "lambda": lv.tolist(),
               "P": Pv.tolist(), "N": Nv.tolist()}, open(HERE + "/r4_dnn_margin.json", "w"))