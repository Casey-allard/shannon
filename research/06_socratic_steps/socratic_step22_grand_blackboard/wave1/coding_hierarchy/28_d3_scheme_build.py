"""28_d3_scheme_build.py -- d=2 validation with multiplicities; d=3 orbital scheme eigenmatrix + LP data."""
import numpy as np, itertools, json, os, importlib.util
HERE = "/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/coding_hierarchy"
TLB = "/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/type_lp_beyond"

def type_of(diff):
    return tuple(sorted((min(a % 7, (-a) % 7) for a in diff), reverse=True))

def build(d):
    X = list(itertools.product(range(7), repeat=d))
    N = len(X)
    types = sorted(set(type_of(x) for x in X), reverse=True)
    tid = {t: i for i, t in enumerate(types)}
    A = np.zeros((len(types), N, N))
    for i, x in enumerate(X):
        for j, y in enumerate(X):
            A[tid[type_of(tuple((x[k] - y[k]) % 7 for k in range(d)))], i, j] = 1.0
    Nt = A[:, 0, :].sum(1)
    return X, types, tid, A, Nt

def tl_to_our(t):
    mult = [0]*t[0] + [1]*t[1] + [2]*t[2] + [3]*t[3]
    return tuple(sorted(mult, reverse=True))

# d=2
X2, types2, tid2, A2, Nt2 = build(2)
G2 = np.load(HERE + "/r4_G_matrix.npy")
tt2 = json.load(open(HERE + "/r3_theta_lp_test.json"))["ty"]
order2 = [types2.index(tl_to_our(t)) for t in tt2]
P2 = np.array([Nt2[i] for i in order2])[:, None] * G2
# d=3
print("building d=3 scheme ...")
X3, types3, tid3, A3, Nt3 = build(3)
print("d=3 types count", len(types3), "Nt sum", Nt3.sum())
# commutativity: sample pairs
rng = np.random.default_rng(0)
pairs = [(i, j) for i in range(20) for j in range(i + 1, 20)]
bad = 0
for i, j in pairs[:60]:
    if not np.allclose(A3[i] @ A3[j], A3[j] @ A3[i], atol=1e-8): bad += 1
print("d=3 sampled commutator failures:", bad, " / 60")
# generic combination diagonalisation
c = rng.normal(size=20)
M = sum(c[i] * A3[i] for i in range(20))
w, V = np.linalg.eigh(M)
# cluster eigenvalues
order = np.argsort(w); w = w[order]; V = V[:, order]
clusters = []
cur = [0]
for k in range(1, len(w)):
    if abs(w[k] - w[cur[-1]]) < 1e-6: cur.append(k)
    else: clusters.append(cur); cur = [k]
clusters.append(cur)
print("num clusters:", len(clusters), " sizes:", sorted(len(cc) for cc in clusters))
P3 = np.zeros((len(clusters), 20))
for ci, cc in enumerate(clusters):
    v = V[:, cc[0]]
    for t in range(20): P3[ci, t] = float(v @ A3[t] @ v)
# check P3 rows integer-ish
print("P3 nonint max:", np.abs(P3 - np.round(P3)).max())
P3 = np.round(P3)
D3 = np.array([len(cc) for cc in clusters], float)
print("D3:", D3.astype(int).tolist(), "sum", D3.sum())
G3 = P3 / Nt3[None, :]
# order rows: sort by D3 descending? any order is fine.
np.save(HERE + "/r4_G3_matrix_raw.npy", G3)
np.save(HERE + "/r4_P3.npy", P3)
np.save(HERE + "/r4_D3.npy", D3)
print("G3 shape", G3.shape, " diag-like check: G[:,identity]=", np.round(G3[:3, 19],3).tolist())

# save type metadata (our order: sorted desc tuples)
json.dump({"types3": [list(t) for t in types3], "Nt3": Nt3.tolist(), "D3": D3.tolist()},
          open(HERE + "/r4_d3_scheme.json", "w"), indent=1)

# LP data d=3
spec = importlib.util.spec_from_file_location("tlba05", os.path.join(TLB, "a05_grid_idem_cs.py"))
tlba05 = importlib.util.module_from_spec(spec); spec.loader.exec_module(tlba05)
DD3 = tlba05.data(3)
print("tlba05 d=3: n", DD3["n"], "i0", DD3["i0"], "em count", int(DD3["em"].sum()), "ty0", DD3["ty"][0])
print("ty3:", DD3["ty"])
print("edge indices", np.where(DD3["em"])[0].tolist())
np.save(HERE + "/r4_d3_phi.npy", np.asarray(DD3["phi"], float))
json.dump({"ty": [list(t) for t in DD3["ty"]], "i0": int(DD3["i0"]),
           "em": DD3["em"].astype(int).tolist(), "N": DD3["N"].tolist()},
          open(HERE + "/r4_d3_lpdata.json", "w"), indent=1)
print("saved d=3 LP data")