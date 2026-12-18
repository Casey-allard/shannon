"""21_ceiling_sdp.py -- vertex form of (∗) and SDP/QCQP feasibility.

(∗) ∀q: max_{a in LP} <K(q),a> >= theta^2 * Delta(q)
  <-> ∀q: max_{a in V} q^T (G diag(a) G^T) q >= theta^2 q^T Dinv q,   Dinv=diag(1/D_omega).
Sufficient certificate: exists lambda in simplex(V) with  sum_a lambda_a (A_a - theta^2 Dinv) >= 0 (PSD).
Also: numerical minimisation of B_sharp(q) over q.
"""
import numpy as np, json, os, importlib.util, io, contextlib
import cvxpy as cp

HERE = "/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/coding_hierarchy"
TH2 = 3.3176672073940954 ** 2
V = np.load(HERE + "/r4_lp_vertices.npy")
print("vertices:", V.shape)
meta = json.load(open(HERE + "/r4_lp_vertices.json"))
free = meta["free"]; i0 = meta["i0"]; edges = meta["edges"]; n = 10

# rebuild G (10 om x 10 ty)
d2 = json.load(open(HERE + "/n2_graph_results.json"))["triv"]
Dvec = np.array(d2["D"], float); om = d2["om"]
spec4 = importlib.util.spec_from_file_location("m04", HERE + "/04_n2_graph.py")
buf = io.StringIO()
with contextlib.redirect_stdout(buf):
    g = importlib.util.module_from_spec(spec4); spec4.loader.exec_module(g)
GR = g.GR; XIDX = g.m.XIDX
om2, phiE = g.get_phi("triv")
phv = {w: phiE[w][:, 0] for w in om2}
TLB = "/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/type_lp_beyond"
spec = importlib.util.spec_from_file_location("tlba05", os.path.join(TLB, "a05_grid_idem_cs.py"))
tlba05 = importlib.util.module_from_spec(spec); spec.loader.exec_module(tlba05)
ty = tlba05.data(2)["ty"]
def typ(diff): return tuple(sorted((min(a % 7, (-a) % 7) for a in diff), reverse=True))
rep = {}
for a in range(4):
    for b in range(a + 1):
        rep[tuple(sorted((a, b), reverse=True))] = (a, b)
our_of_ty = []
for tt in ty:
    mult = [0]*tt[0] + [1]*tt[1] + [2]*tt[2] + [3]*tt[3]
    our_of_ty.append(tuple(sorted((mult[0], mult[1]), reverse=True)))
G = np.zeros((10, n))
for wi, w in enumerate(om):
    for ti in range(n):
        a, b = rep[our_of_ty[ti]]
        xi = XIDX[(a, b)]
        gi = next(i for i in range(g.NG) if int(g.m.PERM[i][0]) == xi)
        G[wi, ti] = float(np.real(np.vdot(phv[w], GR[w][gi] @ phv[w])))
np.save(HERE + "/r4_G_matrix.npy", G)
Dinv = np.diag(1.0 / Dvec)

def full_a(x):
    a = np.zeros(n); a[i0] = 1.0
    for j, t in enumerate(free): a[t] = x[j]
    return a

As = np.stack([G @ np.diag(full_a(x)) @ G.T for x in V])   # (nv,10,10)
print("As shape", As.shape)
# sanity: max over vertices of a sum = LP
print("max sum a:", max(full_a(x).sum() for x in V), "theta2", TH2)

# ---------- SDP certificate: lambda in simplex with sum lambda_a (A_a - th2 Dinv) >= 0 ----------
nv = len(V)
lam = cp.Variable(nv, nonneg=True)
M = sum(lam[i] * (As[i] - TH2 * Dinv) for i in range(nv))
con = [cp.sum(lam) == 1, M >> 0]
prob = cp.Problem(cp.Minimize(0), con)
try:
    prob.solve(solver=cp.CLARABEL)
except Exception as e:
    print("CLARABEL exc", e)
print("SDP (sufficient certificate) status:", prob.status, "value", prob.value)
if prob.status in ("optimal", "optimal_inaccurate") and lam.value is not None:
    lv = np.asarray(lam.value).ravel()
    print("lambda support:", [(int(i), round(float(lv[i]),4)) for i in range(nv) if lv[i] > 1e-5][:20], " count", int((lv>1e-5).sum()))
    Mv = sum(lv[i]*(As[i]-TH2*Dinv) for i in range(nv))
    print("min eig of mixture:", np.linalg.eigvalsh(Mv)[0])
    json.dump({"status": prob.status, "lambda": lv.tolist()}, open(HERE + "/r4_ceiling_sdp_cert.json", "w"), indent=1)

# ---------- numerical QCQP check: min_q max_a q^T(A_a-th2D)q/(q^T D q) ----------
from scipy.optimize import minimize
def negB(q):
    q = np.asarray(q)
    den = float(q @ Dinv @ q)
    if den <= 1e-30: return 0.0
    vals = np.einsum('i,nij,j->n', q, As, q)
    return -float(vals.max() / den)

rng = np.random.default_rng(0)
best = (1e9, None)
for it in range(3000):
    q = rng.normal(size=10)
    q /= np.linalg.norm(q)
    val = -negB(q)
    if val < best[0]: best = (val, q.copy())
print("random q: min B_sharp =", best[0])
# local refine (Nelder-Mead in 10 dims on normalized q via log-abs? use normalization inside)
def obj(z):
    q = z / np.linalg.norm(z)
    return negB(q)
for rep_i in range(20):
    r0 = best[1] + rng.normal(0, 0.2, 10) if rep_i < 10 else rng.normal(size=10)
    r0 = r0 / np.linalg.norm(r0)
    rr = minimize(obj, r0, method="Nelder-Mead", options={"maxiter": 3000, "xatol": 1e-10, "fatol": 1e-12})
    if -rr.fun < best[0]: best = (-rr.fun, rr.x / np.linalg.norm(rr.x))
print("local min B_sharp =", best[0], " (theta^2 =", TH2, ")")
q = best[1]
print("q*:", np.round(q, 4).tolist())
json.dump({"random_min": float(best[0]), "qstar": q.tolist()}, open(HERE + "/r4_ceiling_qcqp.json", "w"), indent=1)