"""10_estd_frame_m2.py -- quick m=2 frame-profile random search for E=std."""
import numpy as np, json, time
HERE = "/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/coding_hierarchy"
meta = json.load(open(HERE + "/estd_edges_meta.json"))
om = meta["om"]; momega = meta["momega"]; D = meta["D"]
Tarr = np.load(HERE + "/estd_edges_T.npy", allow_pickle=True)
edges = [(meta["edges"][i]["w"], meta["edges"][i]["v"], Tarr[i]) for i in range(len(Tarr))]
n = len(om); idx = {g: i for i, g in enumerate(om)}
s = 0.3887395330; dE = 2
sizes = [momega[g] for g in om]; offs = np.cumsum([0] + sizes); npar = int(offs[-1])
incoming = [[] for _ in range(n)]
for ei, (w, v, T) in enumerate(edges): incoming[idx[v]].append(ei)
W_of = [idx[w] for (w, v, T) in edges]

def eval_frame(A):   # A: npar x m orthonormal columns
    m = A.shape[1]
    blocks = [A[offs[i]:offs[i+1], :] for i in range(n)]
    q = np.array([float(np.sum(np.abs(b) ** 2)) for b in blocks])
    lamb = np.zeros(n)
    for nu in range(n):
        cols = []
        for ei in incoming[nu]:
            w = W_of[ei]
            cols.append((edges[ei][2] @ blocks[w]).reshape(-1))
        if not cols: lamb[nu] = 0; continue
        Wm = np.stack(cols, axis=1)   # (m_nu*m) x d
        b = blocks[nu].reshape(-1)
        U, sv, Vh = np.linalg.svd(Wm, full_matrices=False)
        proj = U.conj().T @ b
        res = b - U @ proj
        if np.linalg.norm(res) > 1e-7:
            lamb[nu] = 0; continue
        ok = sv > 1e-10 * max(1.0, sv[0] if len(sv) else 0)
        lamb[nu] = 1.0 / float(np.sum(np.abs(proj[ok]) ** 2 / sv[ok] ** 2)) if np.any(ok) else 1e9
    lam = float(lamb.min())
    Delta = float(np.sum(q ** 2 / np.array([D[g] for g in om])))
    if lam <= s: return 1e9, lam, Delta
    return (1 - s) * m / (dE * (lam - s) * Delta), lam, Delta

def rand_frame(m, rng):
    G = rng.normal(size=(npar, m)) + 1j * rng.normal(size=(npar, m))
    Q, _ = np.linalg.qr(G)
    return Q[:, :m]

rng = np.random.default_rng(1)
best = (1e9, None, 0.0, 0.0)
bestlam = 0.0
t0 = time.time()
for it in range(3000):
    A = rand_frame(2, rng)
    B, lam, Delta = eval_frame(A)
    bestlam = max(bestlam, lam)
    if B < best[0]: best = (B, A.copy(), lam, Delta)
print("m=2 random 3000: best %.6f (%.1fs) bestlam %.6f" % (best[0], time.time() - t0, bestlam))
# also check m=3 quick
for m in (3, 4):
    bb = 1e9; t0 = time.time()
    for it in range(1500):
        A = rand_frame(m, rng); B, lam, Delta = eval_frame(A)
        if B < bb: bb = B
    print("m=%d random 1500: best %.6f (%.1fs)" % (m, bb, time.time() - t0))
out = {"m2_rand_best": float(best[0]), "m2_lam": float(best[2]), "m2_Delta": float(best[3])}
json.dump(out, open(HERE + "/estd_frame_m2_results.json", "w"), indent=1)
print("saved estd_frame_m2_results.json")