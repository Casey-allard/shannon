"""29_d3_setup.py -- d=3 scheme G (unrounded), type alignment, LP value check."""
import numpy as np, itertools, json, os, importlib.util
from scipy.optimize import linprog
HERE = "/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/coding_hierarchy"
TH = 3.3176672073940954
TH3 = TH ** 3

def type_of(diff):
    return tuple(sorted((min(a % 7, (-a) % 7) for a in diff), reverse=True))
def tl_to_our(t):
    mult = [0]*t[0] + [1]*t[1] + [2]*t[2] + [3]*t[3]
    return tuple(sorted(mult, reverse=True))

X = list(itertools.product(range(7), repeat=3)); N = 343
types = sorted(set(type_of(x) for x in X), reverse=True)
tid = {t: i for i, t in enumerate(types)}
A = np.zeros((20, N, N))
for i, x in enumerate(X):
    for j, y in enumerate(X):
        A[tid[type_of(tuple((x[k]-y[k]) % 7 for k in range(3)))], i, j] = 1.0
Nt = A[:, 0, :].sum(1)

rng = np.random.default_rng(0)
c = rng.normal(size=20)
M = sum(c[i] * A[i] for i in range(20))
w, V = np.linalg.eigh(M)
order = np.argsort(w); w = w[order]; V = V[:, order]
clusters = []; cur = [0]
for k in range(1, len(w)):
    if abs(w[k] - w[cur[-1]]) < 1e-6: cur.append(k)
    else: clusters.append(cur); cur = [k]
clusters.append(cur)
D3 = np.array([len(cc) for cc in clusters], float)
P3 = np.zeros((20, 20))
for ci, cc in enumerate(clusters):
    sub = V[:, cc]
    for t in range(20):
        S = sub.T @ A[t] @ sub
        P3[ci, t] = np.trace(S) / len(cc)
# off-diagonal scalar check:
worst = 0
for ci, cc in enumerate(clusters):
    sub = V[:, cc]
    for t in range(20):
        S = sub.T @ A[t] @ sub
        worst = max(worst, float(np.max(np.abs(S - np.trace(S) / len(cc) * np.eye(len(cc))))))
print("max non-scalar deviation:", worst)
G3 = P3 / Nt[None, :]
# align columns to tlba05 ty order
lp = json.load(open(HERE + "/r4_d3_lpdata.json"))
ty = lp["ty"]; i0 = lp["i0"]; em = np.array(lp["em"], bool); n = len(ty)
colmap = [types.index(tl_to_our(tuple(t))) for t in ty]
G3a = G3[:, colmap]
print("G3a shape", G3a.shape, "col identity max dev:", np.abs(G3a[:, i0] - 1).max())
np.save(HERE + "/r4_G3.npy", G3a); np.save(HERE + "/r4_D3.npy", D3); np.save(HERE + "/r4_Nt3.npy", Nt)
print("D3:", D3.astype(int).tolist())

# LP data
phi = np.load(HERE + "/r4_d3_phi.npy")
print("phi shape", phi.shape)
Drows = np.array([m for m in range(n) if m != i0], int)
A_ub = -phi[Drows]; b_ub = np.zeros(len(Drows))
E = np.eye(n)[i0][None, :]; b_eq = np.array([1.0])
bounds = [(0.0, 0.0) if em[i] else (0.0, None) for i in range(n)]
r = linprog(-np.ones(n), A_ub=A_ub, b_ub=b_ub, A_eq=E, b_eq=b_eq, bounds=bounds, method="highs")
print("d=3 LP value:", -r.fun, " theta^3 =", TH3, " status", r.status)
aopt = r.x
print("aopt:", np.round(aopt, 3).tolist())
# K and B_sharp for a few profiles (sanity: q = trivial-rep-like? unknown)
# Delsarte LP check: is there trivial-profile analogue? k_t=1 for identity profile...
# print K_t for q=e_i etc later
json.dump({"i0": i0, "em": em.tolist()}, open(HERE + "/r4_d3_meta2.json", "w"))
np.save(HERE + "/r4_d3_aopt.npy", aopt)