"""24_verify_cert.py -- re-solve P PSD + N>=0 for the saved lambda; verify DNN certificate."""
import numpy as np, json, os
import cvxpy as cp

HERE = "/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/coding_hierarchy"
TH2 = 3.3176672073940954 ** 2
V = np.load(HERE + "/r4_lp_vertices.npy")
G = np.load(HERE + "/r4_G_matrix.npy")
meta = json.load(open(HERE + "/r4_lp_vertices.json"))
free = meta["free"]; i0 = meta["i0"]; n = 10
d2 = json.load(open(HERE + "/n2_graph_results.json"))["triv"]
Dvec = np.array(d2["D"], float); Dinv = np.diag(1.0 / Dvec)
cert = json.load(open(HERE + "/r4_ceiling_copos_sdp.json"))
lam = np.array(cert["lambda"]); nv = len(V)

def full_a(x):
    a = np.zeros(n); a[i0] = 1.0
    for j, t in enumerate(free): a[t] = x[j]
    return a
As = np.stack([G @ np.diag(full_a(x)) @ G.T for x in V])
M = sum(lam[i] * (As[i] - TH2 * Dinv) for i in range(nv))

# re-solve DNN for fixed lambda
P = cp.Variable((10, 10), PSD=True); N = cp.Variable((10, 10), nonneg=True)
prob = cp.Problem(cp.Minimize(0), [P + N == M])
prob.solve(solver=cp.CLARABEL)
print("fixed-lambda DNN feasibility:", prob.status, prob.value)
if P.value is not None:
    Pv = np.asarray(P.value); Nv = np.asarray(N.value)
    print("P min eig:", np.linalg.eigvalsh((Pv + Pv.T) / 2)[0], " N min entry:", Nv.min())
    print("residual:", np.abs(Pv + Nv - M).max())

# rounded lambda (4 decimals) robustness
lam_r = np.zeros(nv)
for i in range(nv):
    if lam[i] > 1e-5: lam_r[i] = round(float(lam[i]), 4)
lam_r = lam_r / lam_r.sum()
M2 = sum(lam_r[i] * (As[i] - TH2 * Dinv) for i in range(nv))
P2 = cp.Variable((10, 10), PSD=True); N2 = cp.Variable((10, 10), nonneg=True)
prob2 = cp.Problem(cp.Minimize(0), [P2 + N2 == M2]); prob2.solve(solver=cp.CLARABEL)
print("rounded-lambda DNN feasibility:", prob2.status,
      None if P2.value is None else np.linalg.eigvalsh((np.asarray(P2.value)+np.asarray(P2.value).T)/2)[0],
      None if N2.value is None else np.asarray(N2.value).min())

# supporting vertices detail
supp = [i for i in range(nv) if lam[i] > 1e-5]
for i in supp:
    a = full_a(V[i])
    print("vertex", i, "lam", round(float(lam[i]), 5), "a=", np.round(a, 4).tolist(), "sum", round(float(a.sum()), 4), "ratio B_sharp(e?)")

# direct check: q^T M q >= 0 for many q>=0, and find minimal ratio
rng = np.random.default_rng(0)
worst = 1e9
for _ in range(50000):
    q = rng.dirichlet(np.ones(10) * 0.4)
    worst = min(worst, float(q @ M @ q) / float(q @ q))
print("min q^T M q / ||q||^2 over 50000 dirichlet:", worst)

json.dump({"lambda_support": {int(i): float(lam[i]) for i in supp}, "lambda_rounded": lam_r.tolist(),
           "P_min_eig": float(np.linalg.eigvalsh((Pv + Pv.T) / 2)[0]) if P.value is not None else None,
           "N_min_entry": float(Nv.min()) if P.value is not None else None,
           "M_psd_min_eig": float(np.linalg.eigvalsh(M)[0])},
          open(HERE + "/r4_cert_verified.json", "w"), indent=1)