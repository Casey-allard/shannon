"""13_theta_dual_from_cert.py -- can a theta-SDP dual M be built from the moving-subspace certificate?

Candidate: M(c) = J - c*F + c*(1-s)*d_E*I,  F(x,y)=(t(x,y)-s)*K(x,y), K(x,y)=tr(P_x P_y).
Then M_xx = 1 and M_xy >= 1 on nonedges (F<=0 there), so theta <= lambda_max(M(c)) for every c>0.
Question: is min_c lambda_max(M(c)) <= B (the moving-subspace bound 18.048229) ?

Build E=triv, optimal y=.5 e_(V2,V3)+.5 e_(V3,V3)+ from 04_n2_graph.py data.
"""
import numpy as np, io, contextlib, importlib.util, json

HERE = "/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/coding_hierarchy"
spec = importlib.util.spec_from_file_location("m04", HERE + "/04_n2_graph.py")
buf = io.StringIO()
with contextlib.redirect_stdout(buf):
    g = importlib.util.module_from_spec(spec); spec.loader.exec_module(g)

GR = g.GR; GNAMES = g.GNAMES; ng = g.NG; X = g.m.X; XIDX = g.m.XIDX
om = [gn for gn in GNAMES if g.m.BR["triv"][gn] == 1]   # 10 irreps for E=triv
print("om:", om)

# phi for E=triv: unit vectors in V_omega (H-fixed)
om2, phi = g.get_phi("triv")
assert set(om2) == set(om)
# choose g_x mapping 0 -> x for each x
gx = {}
for x in X:
    t = XIDX[x]
    for gi in range(ng):
        if int(g.m.PERM[gi][0]) == t:
            gx[x] = gi; break

# for E=triv, phi[w] is a (D_w x 1) matrix; get vector
phivec = {w: phi[w][:, 0] for w in om}

# optimal profile y from spectral_architect: indices in om order
print("om order:", om)
y = np.zeros(10); y[5] = 0.5; y[9] = 0.5
# verify this is the same index convention as 04 (om list) -> check P layout from n2_graph_results
d = json.load(open(HERE + "/n2_graph_results.json"))["triv"]
print("04 om:", d["om"])
assert d["om"] == om
q = y.copy()
print("q:", q)

# v_x = big vector over Omega: sqrt(q_w) * phi_{w,x}  (phi_{w,x}=GR[w][gx] phivec[w])
N = len(X)
v = np.zeros((N, sum(GR[w][0].shape[0] for w in om)), dtype=complex)
off = 0
slices = {}
for j, w in enumerate(om):
    dw = GR[w][0].shape[0]
    slices[w] = (off, off + dw); off += dw
for xi, x in enumerate(X):
    gi = gx[x]
    for w in om:
        a, b = slices[w]
        v[xi, a:b] = np.sqrt(q[j_]) * (GR[w][gi] @ phivec[w]) if False else 0
# redo cleanly
for j, w in enumerate(om):
    a, b = slices[w]
    for xi, x in enumerate(X):
        v[xi, a:b] = np.sqrt(q[j]) * (GR[w][gx[x]] @ phivec[w])

inner = v @ v.conj().T
K = np.abs(inner) ** 2
print("K diag min/max:", K.diagonal().min(), K.diagonal().max())

# t(x,y)
s = g.smin
tv = np.zeros((N, N))
for i, x in enumerate(X):
    for j2, yv in enumerate(X):
        dd = ((x[0] - yv[0]) % 7, (x[1] - yv[1]) % 7)
        tv[i, j2] = g.tv[dd]
F = (tv - s) * K
# check F PSD
evF = np.linalg.eigvalsh(F)
print("F PSD? min eig %.3e max eig %.3f" % (evF[0], evF[-1]))
# check diag
print("F diag mean:", F.diagonal().mean(), " (1-s)dE=", (1 - s))
J = np.ones((N, N))
print("F nonedge max (should be <=0):", F[tv < s - 1e-12].max() if (tv < s - 1e-12).any() else "none",
      "  #nonedge", int((tv < s - 1e-12).sum()))

# scan c: M(c)=J - cF + c(1-s)I
best = (1e9, 0)
for c in np.logspace(-3, 3, 2000):
    M = J - c * F + c * (1 - s) * np.eye(N)
    lm = np.linalg.eigvalsh((M + M.T) / 2)[-1]
    if lm < best[0]: best = (lm, c)
print("min_c lambda_max(M(c)) = %.8f at c=%.4g" % best)
print("B (moving-subspace bound 18.048229) = 18.048229")
print("theta(C7^2)=%.8f" % (3.3176672073940954 ** 2))
# also check a few c values
for c in [0.01, 0.05, 0.1, 0.2, 0.5, 1.0, 2.0]:
    M = J - c * F + c * (1 - s) * np.eye(N)
    print("c=%.3g lam=%.5f" % (c, np.linalg.eigvalsh((M + M.T) / 2)[-1]))
np.save(HERE + "/r3_F_K.npy", {"F": F, "K": K, "tv": tv, "q": q}, allow_pickle=True)