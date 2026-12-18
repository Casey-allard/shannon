"""09_estd_frame_m1.py -- m=1 frame-profile certificate search for E=std at C_7^2.

Given A_omega = a_omega in M_omega (m_omega-vectors), sum |a|^2 = 1.
For each nu: L_nu = [T_e a_{s(e)}]_{e: t(e)=nu} (m_nu x indeg_nu).
   lambda_nu = 1 / (a_nu^* (L L^*)^-1 a_nu)   (0 if a_nu not in range(L));
   lambda = min_nu lambda_nu.
Bound = (1-s)/(d_E (lambda - s)) * 1/Delta,  Delta = sum_omega q_omega^2 / D_omega.
Maximize over a on the unit sphere in C^19.
Also reports the per-target lambdas and how many targets bind.
"""
import numpy as np, json, time
from scipy.optimize import minimize

HERE = "/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/coding_hierarchy"
meta = json.load(open(HERE + "/estd_edges_meta.json"))
om = meta["om"]; momega = meta["momega"]; D = meta["D"]
Tarr = np.load(HERE + "/estd_edges_T.npy", allow_pickle=True)
edges = [(meta["edges"][i]["w"], meta["edges"][i]["v"], Tarr[i]) for i in range(len(Tarr))]
n = len(om); idx = {g: i for i, g in enumerate(om)}
s = 0.3887395330
dE = 2
sizes = [momega[g] for g in om]
offs = np.cumsum([0] + sizes)
npar = int(offs[-1])
print("npar", npar, "edges", len(edges))

incoming = [[] for _ in range(n)]
for ei, (w, v, T) in enumerate(edges):
    incoming[idx[v]].append(ei)
# precompute T row blocks? just index lists
W_of = [idx[w] for (w, v, T) in edges]
V_of = [idx[v] for (w, v, T) in edges]

def unpack(x):
    # x complex length npar -> list of vectors
    return [x[offs[i]:offs[i+1]] for i in range(n)]

def lam_bound(x, ret_details=False):
    a = unpack(x)
    q = np.array([float(np.sum(np.abs(ai) ** 2)) for ai in a])
    nrm = q.sum()
    if nrm <= 0: return 1e9
    q = q / nrm
    a = [ai / np.sqrt(nrm) for ai in a]   # normalize (linear)
    lam_nu = np.zeros(n)
    for nu in range(n):
        m = sizes[nu]
        cols = []
        for ei in incoming[nu]:
            w = W_of[ei]
            cols.append(edges[ei][2] @ a[w])
        if not cols:
            lam_nu[nu] = 0; continue
        L = np.stack(cols, axis=1)  # m x d
        U, sv, Vh = np.linalg.svd(L, full_matrices=False)
        tol = 1e-10 * max(1.0, float(sv[0]) if len(sv) else 0)
        proj = U.conj().T @ a[nu]
        # residual outside range
        res = a[nu] - U @ proj
        if np.linalg.norm(res) > 1e-8:
            lam_nu[nu] = 0.0; continue
        ok = sv > tol
        lam_nu[nu] = 1.0 / float(np.sum(np.abs(proj[ok]) ** 2 / sv[ok] ** 2)) if np.any(ok) else 1e9
    lam = float(np.min(lam_nu))
    Delta = float(np.sum(q ** 2 / np.array([D[g] for g in om])))
    if lam <= s:
        return (1e9 if not ret_details else (1e9, lam, lam_nu, Delta, q))
    B = (1 - s) / (dE * (lam - s)) / Delta
    if ret_details: return (B, lam, lam_nu, Delta, q)
    return B

# ---- random search on the unit sphere in C^19 ----
rng = np.random.default_rng(0)
best = (1e9, None)
t0 = time.time()
for it in range(4000):
    x = rng.normal(size=npar) + 1j * rng.normal(size=npar)
    x /= np.linalg.norm(x)
    B = lam_bound(x)
    if B < best[0]: best = (B, x.copy())
print("random search %d: best bound %.6f  (%.1fs)" % (4000, best[0], time.time() - t0))

def obj(z):
    z = z[:npar] + 1j * z[npar:]
    z = z / np.linalg.norm(z)
    return lam_bound(z)

# Nelder-Mead in R^{2npar}
z0 = np.concatenate([best[1].real, best[1].imag])
t0 = time.time()
res = minimize(obj, z0, method="Nelder-Mead", options={"maxiter": 20000, "xatol": 1e-8, "fatol": 1e-10})
print("NM: bound %.6f  (%.1fs, nfev %d)" % (res.fun, time.time() - t0, res.nfev))
xbest = res.x[:npar] + 1j * res.x[npar:]
xbest /= np.linalg.norm(xbest)
B, lam, lam_nu, Delta, q = lam_bound(xbest, ret_details=True)
print("best bound %.6f lam %.6f Delta %.8f" % (B, lam, Delta))
print("q =", np.round(q, 3).tolist())
print("lambda_nu =", np.round(lam_nu, 4).tolist())
print("binding targets:", [om[i] for i in range(n) if abs(lam_nu[i] - lam) < 1e-6])
out = {"npar": npar, "edges": len(edges), "random_best": float(best[0]),
       "nm_best": float(B), "lam": float(lam), "Delta": float(Delta),
       "q": q.tolist(), "lam_nu": lam_nu.tolist(), "binding": [om[i] for i in range(n) if abs(lam_nu[i] - lam) < 1e-6],
       "xreal": xbest.real.tolist(), "ximag": xbest.imag.tolist()}
json.dump(out, open(HERE + "/estd_frame_m1_results.json", "w"), indent=1)
print("saved estd_frame_m1_results.json")