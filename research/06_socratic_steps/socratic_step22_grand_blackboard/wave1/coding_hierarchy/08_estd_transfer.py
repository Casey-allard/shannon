"""08_estd_transfer.py -- E=std (dim 2) frame-profile transfer data at C_7^2.

Honeycomb Thm 6.4 data:
  Omega = 16 irreps, m_omega in {1,2}, sum m = 19,
  edges: 56 directed (omega->nu), dim Hom_G(V_nu, W ox V_omega)=1 for each -> 56 parallel intertwiners,
  T_e: M_omega -> M_nu (m_nu x m_omega matrices).
Attempt: m=1 frame-profile certificate (A_omega = a_omega in M_omega, sum |a|^2=1).
For fixed a: lambda_nu = 1 / (a_nu^* (L_nu L_nu^*)^-1 a_nu), L_nu=[T_e a_s(e)]_{e: t(e)=nu};
lambda=min_nu lambda_nu; bound = (1-s)/(d_E (lambda-s) Delta), Delta=sum q_omega^2/D_omega.
Optimize over a (C^19 unit vector).
"""
import numpy as np, io, contextlib, importlib.util, json, time

HERE = "/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/coding_hierarchy"
spec = importlib.util.spec_from_file_location("m04", HERE + "/04_n2_graph.py")
buf = io.StringIO()
with contextlib.redirect_stdout(buf):
    g = importlib.util.module_from_spec(spec); spec.loader.exec_module(g)

GR, GNAMES = g.GR, g.GNAMES
HI, H_idx = g.HI, g.H_idx
dE = 2
Em = HI["std"]
om = [gn for gn in GNAMES if g.m.BR["std"][gn] > 0]
momega = {gn: g.m.BR["std"][gn] for gn in om}
idxG = {gn: i for i, gn in enumerate(GNAMES)}
D = {gn: GR[gn][0].shape[0] for gn in om}

# ---------------- Hom_H(E,V_omega) orthonormal isometric bases ------------------
from repgraph_lib import hom_basis  # not used
def hs_inner(A, B):
    return float(np.real(np.vdot(A, B)))  # sum conj(A_ij) B_ij

Phi = {}   # name -> list of isometric embedders (dV x 2)
for gn in om:
    Vh = [GR[gn][i] for i in H_idx]
    Tb = g.hom_basis_gen(Em, Vh, dE, GR[gn][0].shape[0], list(range(len(H_idx))))
    assert len(Tb) == momega[gn], (gn, len(Tb), momega[gn])
    # Gram-Schmidt in HS inner product
    Q = []
    for T in Tb:
        v = T.reshape(-1, order="F").copy()
        for q in Q:
            v -= np.vdot(q, v) * q   # careful: projection uses <q,v> = q^* v
        nv = np.linalg.norm(v)
        assert nv > 1e-8
        Q.append(v / nv)
    phis = []
    for q in Q:
        T = q.reshape(GR[gn][0].shape[0], dE, order="F")
        # normalize to isometry: T^* T = c I
        G2 = T.conj().T @ T
        c = float(np.real(np.trace(G2)) / dE)
        assert abs(G2[0,1]) < 1e-7
        T = T / np.sqrt(c)
        phis.append(T)
    Phi[gn] = phis
    # HS-orthonormal check
    for i in range(len(phis)):
        for j in range(len(phis)):
            ip = hs_inner(phis[i], phis[j])
            assert abs(ip - (dE if i == j else 0.0)) < 1e-6, (gn, i, j, ip)
print("Phi bases built (HS-orthonormal, isometric)")

# double check evaluation map isometry: a in M_omega, u unit -> |Phi(a ox u)|^2 = |a|^2
for gn in om[:4]:
    for i in range(momega[gn]):
        u = np.array([1.0, 0.0])
        v = Phi[gn][i] @ u
        assert abs(np.linalg.norm(v) - 1.0) < 1e-8

# ---------------- intertwiners C_e and T_e matrices --------------------------
def edge_data():
    edges = []   # dict w,v,T
    for w in om:
        WtV = [np.kron(g.Wm[i], GR[w][i]) for i in range(g.NG)]
        for v in om:
            md = g.char_hom_dim(idxG[v], idxG[w])
            if md == 0:
                continue
            Cs = g.orthonormal_isometric_intertwiners(GR[v], WtV, g.gens,
                                                       GR[v][0].shape[0], g.dW * GR[w][0].shape[0])
            assert len(Cs) == md
            for C in Cs:
                # compute T: M_w -> M_v via C^*(ell0 ox Phi_w(a ox u)) = Phi_v(T a ox u)
                Tmat = np.zeros((momega[v], momega[w]), dtype=complex)
                u = np.array([1.0, 0.0])
                for i in range(momega[w]):
                    vec = Phi[w][i] @ u
                    lhs = C.conj().T @ np.kron(g.ell0, vec)
                    for j in range(momega[v]):
                        Tmat[j, i] = np.vdot(Phi[v][j] @ u, lhs)
                # verify for second u and for all E-dir
                for uu in [np.array([0.0, 1.0]), np.array([1.0, 1.0]) / np.sqrt(2)]:
                    for i in range(momega[w]):
                        lhs = C.conj().T @ np.kron(g.ell0, Phi[w][i] @ uu)
                        exp = sum(Tmat[j, i] * (Phi[v][j] @ uu) for j in range(momega[v]))
                        assert np.linalg.norm(lhs - exp) < 1e-7, (w, v, i, np.linalg.norm(lhs - exp))
                edges.append(dict(w=w, v=v, T=Tmat))
    return edges

t0 = time.time()
edges = edge_data()
print("built", len(edges), "edges in", round(time.time() - t0, 1), "s")
# degrees
from collections import defaultdict
inc = defaultdict(list); out = defaultdict(list)
for ei, e in enumerate(edges):
    inc[e["v"]].append(ei); out[e["w"]].append(ei)
print("in-degree histogram (target nu):", {gn: len(inc[gn]) for gn in om})
print("out-degree histogram (source om):", {gn: len(out[gn]) for gn in om})
print("edge T shapes histogram:", {str(t.shape): sum(1 for e in edges if e['T'].shape==t.shape) for t in [np.zeros((1,1)),np.zeros((1,2)),np.zeros((2,1)),np.zeros((2,2))]})
print("number of zero T matrices:", sum(1 for e in edges if np.linalg.norm(e['T']) < 1e-10))
np.save(HERE + "/estd_edges_T.npy", np.array([e["T"] for e in edges], dtype=object), allow_pickle=True)
json.dump({"om": om, "momega": momega, "D": D,
           "edges": [{"w": e["w"], "v": e["v"]} for e in edges]},
          open(HERE + "/estd_edges_meta.json", "w"), indent=1)
print("saved estd_edges_T.npy / estd_edges_meta.json")