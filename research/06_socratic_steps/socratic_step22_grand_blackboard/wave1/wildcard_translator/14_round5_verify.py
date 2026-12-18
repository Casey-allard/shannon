"""14_round5_verify.py -- Round 5: independent re-verification of the d=2 theta-ceiling DNN certificate.

Reconstructs the 138 LP vertices' full a from r4_lp_vertices.npy (free=[0,1,2,3,4,6,7], a_i0=1,
edges=0), checks the 4-vertex lambda support, M=sum lambda(G diag(a) G^T - theta^2 Dinv)=P+N
(P>=0, N>=0), and the signed-q eigenmin (shows q>=0 is essential).
"""
import numpy as np, json
H = "/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/coding_hierarchy"
G = np.load(H + "/r4_G_matrix.npy"); V = np.load(H + "/r4_lp_vertices.npy")
P = np.load(H + "/r4_dnn_P.npy"); N = np.load(H + "/r4_dnn_N.npy")
dv = json.load(open(H + "/r4_dnn_verified.json")); lam = np.array(dv["lambda"])
meta = json.load(open(H + "/r4_lp_vertices.json")); free = meta["free"]; i0 = meta["i0"]; n = 10
def a_of(i):
    a = np.zeros(n); a[i0] = 1.0; a[free] = V[i]; return a
th2 = 3.3176672073940954 ** 2; D = np.array([4,4,4,8,8,8,1,4,4,4], float); Dinv = np.diag(1.0 / D)
M = sum(lam[i] * (G @ np.diag(a_of(i)) @ G.T - th2 * Dinv) for i in np.nonzero(lam > 0)[0])
print("lambda sum", lam.sum())
print("support>1e-5", [(int(i), round(float(lam[i]),5)) for i in np.nonzero(lam > 1e-5)[0]])
print("sum a of support", [round(float(a_of(i).sum()),6) for i in np.nonzero(lam > 1e-5)[0]], "theta^2=", th2)
print("max|M-(P+N)|", np.abs(M - (P + N)).max())
print("P eigmin", np.linalg.eigvalsh(P)[0], "N min", N.min())
print("M eigmin (signed q; q>=0 essential)", np.linalg.eigvalsh(M)[0])
rng = np.random.default_rng(0); worst = 1e9
for _ in range(20000):
    q = rng.dirichlet(np.ones(10) * 0.5); worst = min(worst, float(q @ M @ q))
print("min q^T M q (Dirichlet)", worst)
