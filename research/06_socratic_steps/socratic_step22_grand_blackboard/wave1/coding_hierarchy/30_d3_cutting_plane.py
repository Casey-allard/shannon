"""30_d3_cutting_plane.py -- cutting-plane certification of (∗_3) at d=3.

(∗_3) ∀q>=0: max_{a∈LP} q^T A_a q >= theta^3 * q^T Dinv q,  A_a=G3 diag(a) G3^T.
Loop: SDP DNN feasibility (lambda over current vertex set S, P>=0,N>=0) -> if infeasible,
find violating q (min over q>=0 of max_{a in S} ratio) -> add LP optimizer at K(q) -> repeat.
"""
import numpy as np, json, os, time
import cvxpy as cp
from scipy.optimize import linprog, minimize

HERE = "/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/coding_hierarchy"
TH3 = 3.3176672073940954 ** 3
n = 20
G3 = np.load(HERE + "/r4_G3.npy")
D3 = np.load(HERE + "/r4_D3.npy")
phi = np.load(HERE + "/r4_d3_phi.npy")
meta = json.load(open(HERE + "/r4_d3_meta2.json"))
i0 = meta["i0"]; em = np.array(meta["em"], bool)
Drows = np.array([m for m in range(n) if m != i0], int)
A_ub = -phi[Drows]; b_ub = np.zeros(len(Drows))
Eeq = np.eye(n)[i0][None, :]; beq = np.array([1.0])
bounds = [(0.0, 0.0) if em[i] else (0.0, None) for i in range(n)]
Dinv = np.diag(1.0 / D3)

def full_a(x):
    a = np.zeros(n); a[i0] = 1.0
    for j, t in enumerate(np.where(~em)[0]):
        if t == i0: continue
        a[t] = x[j]
    return a

def lp_at(q):
    K = (q @ G3) ** 2
    r = linprog(-K, A_ub=A_ub, b_ub=b_ub, A_eq=Eeq, b_eq=beq, bounds=bounds, method="highs")
    if r.status != 0: return None
    return r.x

def A_of(a): return G3 @ np.diag(a) @ G3.T

# initial vertex set: LP opt for sum, plus random objectives
S = []
r = linprog(-np.ones(n), A_ub=A_ub, b_ub=b_ub, A_eq=Eeq, b_eq=beq, bounds=bounds, method="highs")
S.append(r.x.copy())
rng = np.random.default_rng(0)
for _ in range(15):
    c = rng.normal(size=n)
    rr = linprog(c, A_ub=A_ub, b_ub=b_ub, A_eq=Eeq, b_eq=beq, bounds=bounds, method="highs")
    if rr.status == 0: S.append(rr.x.copy())
# remove duplicates
S = [np.array(s) for s in S]
uniq = []
for s in S:
    if not any(np.allclose(s, u, atol=1e-7) for u in uniq): uniq.append(s)
S = uniq
As = [A_of(s) for s in S]
print("initial S size", len(S))

def dnn_cert(As):
    k = len(As)
    lam = cp.Variable(k, nonneg=True)
    P = cp.Variable((n, n), PSD=True)
    N = cp.Variable((n, n), nonneg=True)
    M = sum(lam[i] * (As[i] - TH3 * Dinv) for i in range(k))
    prob = cp.Problem(cp.Minimize(0), [cp.sum(lam) == 1, M == P + N])
    try:
        prob.solve(solver=cp.CLARABEL)
    except Exception:
        return None
    return prob.status, (lam.value, P.value, N.value)

def ratio_max(q, As):
    den = float(q @ Dinv @ q)
    return float(np.einsum('i,nij,j->n', q, np.stack(As), q).max() / den) if den > 1e-30 else 0.0

def find_violation(As, rng, nrand=1500, nstart=6):
    k = len(As); Asa = np.stack(As)
    best = (1e9, None)
    for alpha in (0.3, 1.0, 3.0):
        for _ in range(nrand // 3):
            q = rng.dirichlet(np.ones(n) * alpha)
            v = ratio_max(q, Asa)
            if v < best[0]: best = (v, q)
    # local optimize from best and random starts
    def obj(z):
        z = np.clip(z, -60, 60); q = np.exp(z - z.max())
        return ratio_max(q, Asa)
    starts = [np.log(best[1] + 1e-15)]
    for _ in range(nstart):
        starts.append(rng.normal(0, 2.0, n))
    for z0 in starts:
        rr = minimize(obj, z0, method="Nelder-Mead", options={"maxiter": 2000, "xatol": 1e-9, "fatol": 1e-10})
        if rr.fun < best[0]:
            z = np.clip(rr.x, -60, 60); q = np.exp(z - z.max()); q = q / q.sum()
            best = (rr.fun, q)
    return best

t0 = time.time()
for it in range(20):
    res = dnn_cert(As)
    st = None if res is None else res[0]
    print(f"iter {it}: |S|={len(As)} DNN status={st} ({time.time()-t0:.0f}s)", flush=True)
    if res is not None and st in ("optimal", "optimal_inaccurate"):
        lamv, Pv, Nv = res[1]
        lamv = np.asarray(lamv).ravel()
        print("  CERTIFIED: support", [(i, round(float(lamv[i]),4)) for i in range(len(As)) if lamv[i] > 1e-5])
        print("  P min eig", np.linalg.eigvalsh((Pv+Pv.T)/2)[0], "N min", Nv.min())
        json.dump({"iter": it, "status": st, "lambda": lamv.tolist(),
                   "vertices": [s.tolist() for s in S]}, open(HERE + "/r4_d3_cert.json", "w"), indent=1)
        break
    # infeasible -> search violation
    v, q = find_violation(As, rng)
    print(f"  violation search min ratio = {v:.8f}  (theta^3={TH3:.8f})", flush=True)
    if q is None or v >= TH3 - 1e-7:
        print("  no violation found -> stop (no certificate)")
        break
    q = np.abs(q); q = q / q.sum()
    a_new = lp_at(q)
    print("  LP at q:", None if a_new is None else round(float(a_new.sum()), 4), flush=True)
    if a_new is None: break
    # add vertex if new
    if any(np.allclose(a_new, u, atol=1e-7) for u in S):
        print("  vertex already in S; stop"); break
    S.append(a_new); As.append(A_of(a_new))
json.dump({"iter_end": it, "|S|": len(S)}, open(HERE + "/r4_d3_cut_status.json", "w"))
print("done", len(S), "vertices, time", time.time() - t0)