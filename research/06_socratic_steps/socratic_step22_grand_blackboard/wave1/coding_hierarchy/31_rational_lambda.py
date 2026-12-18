"""31_rational_lambda.py -- can the DNN certificate be made rational (rational lambda)?
Test simple rational mixtures around the solver lambda for d=2 (4 support vertices) and d=3 (2 support vertices)."""
import numpy as np, json, itertools
import cvxpy as cp

HERE = "/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/coding_hierarchy"

def test_dnn(As, Dinv, th2, lam, solver=cp.CLARABEL):
    k = len(As)
    M = sum(lam[i] * (As[i] - th2 * Dinv) for i in range(k))
    P = cp.Variable(M.shape, PSD=True); N = cp.Variable(M.shape, nonneg=True)
    prob = cp.Problem(cp.Minimize(0), [P + N == M])
    try:
        prob.solve(solver=solver)
        if prob.status in ("optimal", "optimal_inaccurate") and P.value is not None:
            Pv = np.asarray(P.value); Nv = np.asarray(N.value)
            me = np.linalg.eigvalsh((Pv + Pv.T) / 2)[0]; mn = Nv.min()
            return True, float(me), float(mn)
    except Exception:
        pass
    return False, None, None

# ---------- d=2 ----------
G2 = np.load(HERE + "/r4_G_matrix.npy"); D2 = np.array(json.load(open(HERE + "/n2_graph_results.json"))["triv"]["D"], float)
Dinv2 = np.diag(1 / D2); TH2 = 3.3176672073940954 ** 2
V2 = np.load(HERE + "/r4_lp_vertices.npy")
meta2 = json.load(open(HERE + "/r4_lp_vertices.json")); free2 = meta2["free"]; i02 = meta2["i0"]
def full_a(x, i0, free):
    a = np.zeros(10); a[i0] = 1.0
    for j, t in enumerate(free): a[t] = x[j]
    return a
supp2 = [126, 129, 134, 137]
As2 = np.stack([G2 @ np.diag(full_a(V2[i], i02, free2)) @ G2.T for i in supp2])
lam2 = np.array([0.26140449204389615, 0.18293280664043254, 0.341218497162851, 0.21444420979428458])
print("d=2 solver lambda DNN:", test_dnn(As2, Dinv2, TH2, lam2))

cands2 = [np.array(x) for x in [(0.25,0.20,0.33,0.22), (0.26,0.18,0.34,0.22), (0.25,0.18,0.35,0.22),
                                  (0.25,0.25,0.25,0.25), (0.30,0.15,0.35,0.20), (0.25,0.20,0.35,0.20),
                                  (0.2,0.2,0.4,0.2), (0.3,0.1,0.4,0.2), (0.25,0.17,0.33,0.25)]]
for c in cands2:
    c = c / c.sum()
    print("d=2 cand", np.round(c,3).tolist(), test_dnn(As2, Dinv2, TH2, c))
# random rational lattice (denominator 20): enumerate all near the solver point? sample
rng = np.random.default_rng(0); ok2 = []
for i in range(200):
    base = lam2 + rng.normal(0, 0.05, 4); base = np.clip(base, 0, None); base = base / base.sum()
    q = np.round(base * 20).astype(int); q = q / q.sum()
    if np.any(q < 0): continue
    f, me, mn = test_dnn(As2, Dinv2, TH2, q)
    if f: ok2.append(q); print(" rational20 ok:", np.round(q,3).tolist(), me, mn)
print("rational20 feasible count:", len(ok2))

# ---------- d=3 ----------
G3 = np.load(HERE + "/r4_G3.npy"); D3 = np.load(HERE + "/r4_D3.npy"); Dinv3 = np.diag(1 / D3); TH3 = 3.3176672073940954 ** 3
c3 = json.load(open(HERE + "/r4_d3_cert.json")); lam3 = np.array(c3["lambda"]); Vs3 = np.array(c3["vertices"])
supp3 = [i for i in range(len(lam3)) if lam3[i] > 1e-5]
As3 = np.stack([G3 @ np.diag(Vs3[i]) @ G3.T for i in supp3])
print("d=3 solver lambda:", lam3[supp3].tolist(), test_dnn(As3, Dinv3, TH3, lam3[supp3]))
for c in [(0.6,0.4), (0.59,0.41), (0.58,0.42), (0.5876,0.4124)]:
    c = np.array(c); c = c / c.sum()
    print("d=3 cand", c.tolist(), test_dnn(As3, Dinv3, TH3, c))
for den in (20, 50):
    ok3 = []
    for i in range(200):
        base = lam3[supp3] + rng.normal(0, 0.03, 2); base = np.clip(base, 0, None); base = base / base.sum()
        q = np.round(base * den).astype(int); q = q / q.sum()
        f, me, mn = test_dnn(As3, Dinv3, TH3, q)
        if f: ok3.append(q)
    print("d=3 rational den", den, "feasible count", len(ok3), [np.round(x,3).tolist() for x in ok3[:5]])