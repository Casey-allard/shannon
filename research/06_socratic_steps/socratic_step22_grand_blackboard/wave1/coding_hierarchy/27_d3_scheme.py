"""27_d3_scheme.py -- d=3 orbital association scheme: commutativity (Gelfand?) and eigenmatrix."""
import numpy as np, itertools, json, os
HERE = "/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/coding_hierarchy"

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

X2, types2, tid2, A2, Nt2 = build(2)
print("d=2 types:", types2, "Nt", Nt2.astype(int).tolist())
comm = all(np.allclose(A2[i] @ A2[j], A2[j] @ A2[i]) for i in range(10) for j in range(i, 10))
print("d=2 commute?", comm)

G2 = np.load(HERE + "/r4_G_matrix.npy")
tt = json.load(open(HERE + "/r3_theta_lp_test.json"))["ty"]
def our_to_tl(t):
    cnt = [0,0,0,0]
    for a in t: cnt[a] += 1
    return tuple(cnt)
order = [types2.index(tuple(sorted([0]*tt[i][0]+[1]*tt[i][1]+[2]*tt[i][2]+[3]*tt[i][3], reverse=True))) for i in range(10)]
P2 = np.array([Nt2[i] for i in order])[:, None] * G2
for t in [0,1,5,9]:
    ev = np.linalg.eigvalsh(A2[t])
    print("t",t,"eig match:", np.allclose(np.sort(ev), np.sort(P2[:,t])), np.round(np.sort(ev)[:3],3).tolist())
mm = 49.0 / np.sum(P2**2 / Nt2[None, :], axis=1)
print("multiplicity formula:", np.round(mm,3).tolist())
d2json = json.load(open(HERE + "/n2_graph_results.json"))["triv"]
print("Dvec known:", d2json["D"])
print("is permutation?", sorted(np.round(mm).astype(int).tolist()) == sorted(d2json["D"]))