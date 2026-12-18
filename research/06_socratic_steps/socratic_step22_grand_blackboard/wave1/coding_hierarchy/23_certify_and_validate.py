"""23_certify_and_validate.py -- validate the DNN certificate and vertex completeness; check c(q)>=LPmax(q)."""
import numpy as np, json, os
from scipy.optimize import linprog, minimize

HERE = "/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/coding_hierarchy"
TH2 = 3.3176672073940954 ** 2
V = np.load(HERE + "/r4_lp_vertices.npy")
G = np.load(HERE + "/r4_G_matrix.npy")
meta = json.load(open(HERE + "/r4_lp_vertices.json"))
free = meta["free"]; i0 = meta["i0"]; n = 10
d2 = json.load(open(HERE + "/n2_graph_results.json"))["triv"]
Dvec = np.array(d2["D"], float); Dinv = np.diag(1.0 / Dvec); Pmat = np.array(d2["P"])
cert = json.load(open(HERE + "/r4_ceiling_copos_sdp.json"))
lam = np.array(cert["lambda"]); nv = len(V)

def full_a(x):
    a = np.zeros(n); a[i0] = 1.0
    for j, t in enumerate(free): a[t] = x[j]
    return a
As = np.stack([G @ np.diag(full_a(x)) @ G.T for x in V])

M = sum(lam[i] * (As[i] - TH2 * Dinv) for i in range(nv))
print("lambda support:", [(int(i), round(float(lam[i]), 5)) for i in range(nv) if lam[i] > 1e-6])
ev = np.linalg.eigvalsh(M)
print("M eig min/max:", ev[0], ev[-1])
# decompose: eigendecomp positive part P and remainder N
w, U = np.linalg.eigh(M)
P = U @ np.diag(np.maximum(w, 0)) @ U.T
N = M - P
print("P PSD (min eig):", np.linalg.eigvalsh(P)[0], " N min entry:", N.min(), " N entries<0 count:", int((N < -1e-10).sum()))
print("max |M - (P+N)|:", np.abs(M - (P + N)).max())
print("check M from lambda: sum lam", lam.sum())
# direct copositivity sanity: sample q>=0
rng = np.random.default_rng(1)
worst = 1e9
for _ in range(20000):
    q = rng.dirichlet(np.ones(10) * 0.5)
    worst = min(worst, float(q @ M @ q))
print("min q^T M q over 20000 dirichlet q>=0:", worst)
print("max over vertices B_sharp at q=e9:", float(np.einsum('i,nij,j->n', np.eye(10)[9], As, np.eye(10)[9]).max()/Dvec[9]**-1 if False else 0))

# ---- vertex completeness: is LP-optimal a* in conv(V)?  LPmax from V vs linprog ----
# membership LP: find mu>=0, sum mu=1 with V^T mu = x_arg
from scipy.optimize import linprog
a_star = np.array(json.load(open(HERE + "/r3_theta_lp_test.json")).get("a_star", [0]*10)) if os.path.exists(HERE + "/r3_theta_lp_test.json") else None
print("has a_star saved?", a_star is not None)
# use LP optimal x from linprog
TLB = "/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/type_lp_beyond"
import importlib.util
spec = importlib.util.spec_from_file_location("tlba05", os.path.join(TLB, "a05_grid_idem_cs.py"))
tlba05 = importlib.util.module_from_spec(spec); spec.loader.exec_module(tlba05)
DD = tlba05.data(2); ty = DD["ty"]; phi = DD["phi"]; em = DD["em"]
Drows = [m for m in range(n) if m != i0]
r = linprog(-np.ones(n), A_ub=-phi[Drows], b_ub=np.zeros(len(Drows)), A_eq=np.eye(n)[i0][None,:], b_eq=np.array([1.0]),
            bounds=[(0.0,0.0) if em[i] else (0.0,None) for i in range(n)], method="highs")
a_opt = r.x
xopt = a_opt[free]
mu = cp_mu = None
# membership: V^T mu = xopt, sum mu=1, mu>=0
Aeq = np.vstack([V.T, np.ones((1, nv))]); beq = np.concatenate([xopt, [1.0]])
rm = linprog(np.zeros(nv), A_eq=Aeq, b_eq=beq, bounds=[(0, None)]*nv, method="highs")
print("LP-optimal a in conv(V)?", rm.status == 0, rm.status)
# also compare LPmax via V vs linprog on random q
def LPmax_lin(Kt):
    rr = linprog(-Kt, A_ub=-phi[Drows], b_ub=np.zeros(len(Drows)), A_eq=np.eye(n)[i0][None,:], b_eq=np.array([1.0]),
                 bounds=[(0.0,0.0) if em[i] else (0.0,None) for i in range(n)], method="highs")
    return -rr.fun
rng = np.random.default_rng(2)
dev = 0
for _ in range(20):
    q = rng.dirichlet(np.ones(10) * 0.5)
    Kt = (q @ G) ** 2
    v_v = float(np.einsum('i,nij,j->n', q, As, q).max())
    dev = max(dev, abs(v_v - LPmax_lin(Kt)))
print("max |LPmax_V - LPmax_linprog| over 20 random q:", dev)

# ---------- c(q) >= LPmax(q) ?  (would give raw B(q) >= B_sharp(q) >= theta^2) ----------
s = 0.3887395330
def c_of_q(q):
    S = Pmat.T @ q
    supp = q > 1e-14
    lamq = np.min(S[supp] / q[supp])
    return (1 - s) / (lamq - s), lamq

def ratio_neg(z):
    q = np.exp(np.clip(z, -60, 60)); q = q / q.sum()
    c, lamq = c_of_q(q)
    if lamq <= s: return 10.0
    lp = float(np.einsum('i,nij,j->n', q, As, q).max())
    return c / lp

rng = np.random.default_rng(3)
bestr = (1e9, None)
# sample feasible q: use the q0, e9 etc. and random dirichlet
for _ in range(5000):
    q = rng.dirichlet(np.ones(10) * 0.5)
    c, lamq = c_of_q(q)
    if lamq <= s: continue
    lp = float(np.einsum('i,nij,j->n', q, As, q).max())
    if c / lp < bestr[0]: bestr = (c / lp, q.copy())
print("sampled min c(q)/LPmax(q) over feasible q:", bestr[0])
starts = [np.log(bestr[1] + 1e-12), np.zeros(10)]
for i in range(10):
    e = np.zeros(10); e[i] = 1.0
    starts.append(np.log(e + 1e-9))
for z0 in starts:
    rr = minimize(ratio_neg, z0, method="Nelder-Mead", options={"maxiter": 3000, "xatol": 1e-10, "fatol": 1e-12})
    if rr.fun < bestr[0]: bestr = (rr.fun, np.exp(rr.x - rr.x.max()))
print("optimised min c(q)/LPmax(q):", bestr[0], " (need >=1 for B(q)>=B_sharp(q))")
qc = bestr[1] / bestr[1].sum()
print(" q*:", np.round(qc, 4).tolist(), " c=", c_of_q(qc)[0], " LPmax=", float(np.einsum('i,nij,j->n', qc, As, qc).max()))
json.dump({"M_eig_min": float(ev[0]), "N_min": float(N.min()), "c_over_LPmax_min": float(bestr[0])},
          open(HERE + "/r4_validate_summary.json", "w"), indent=1)