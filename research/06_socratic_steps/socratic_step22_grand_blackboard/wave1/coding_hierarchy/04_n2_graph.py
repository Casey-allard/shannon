"""04_n2_graph.py -- exact representation-graph bound for C_7^2 (D_7 wr S_2).

W = V_1 (+) V_1 (sum kernel), ell_0 = (e1,e1)/sqrt(2), t(x,y)=<l_x,l_y>
  = (1/2)(cos(2pi d1/7) + cos(2pi d2/7)).
s_min = max over non-adjacent differences of t = t(2,0)=0.3887395...;
adjacent min = t(1,1)=0.62349; any s in [s_min, 0.62349) is valid, and the
bound is increasing in s (lambda<=1), so s=s_min is optimal.

For each 1-dim E of H=Stab_G(0)=C_2 wr S_2 (all branchings 0/1), enumerate
Omega, compute transition coefficients p_{w,v} (sum of c^2 over an orthonormal
basis of isometric intertwiners V_v -> W ox V_w), and optimize the profile bound.
Multiplicity-2 cases (E=std) are handled separately (frame-profile theorem).
"""
from __future__ import annotations
import itertools, json, io, contextlib, importlib.util
import numpy as np

HERE = "/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/coding_hierarchy"
spec = importlib.util.spec_from_file_location("m", HERE + "/02_n2_repdata.py")
buf = io.StringIO()
with contextlib.redirect_stdout(buf):
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)

G, MULT, NG, ID = m.G, m.MULT, m.NG, m.ID
GR, GNAMES = m.GR, m.GNAMES
HI, H_idx = m.HI, m.H_idx
DI = m.DI

# ---------------------------------------------------------------- generators --
def gen_closure(gens):
    seen = {ID}; frontier = [ID]
    while frontier:
        nxt = []
        for x in frontier:
            for g in gens:
                for y in (MULT[x, g], MULT[g, x]):
                    if int(y) not in seen:
                        seen.add(int(y)); nxt.append(int(y))
        frontier = nxt
    return seen

cand = []
for g in G:
    if g in [(1,0,0,0,0), (0,0,1,0,0), (0,1,0,0,0), (0,0,0,1,0), (0,0,0,0,1)]:
        cand.append(m.GIDX[g])
gens = []
for c in cand:
    if len(gen_closure(gens + [c])) > len(gen_closure(gens)):
        gens.append(c)
        if len(gen_closure(gens)) == NG: break
assert len(gen_closure(gens)) == NG
print("generators:", gens, "-> generate all", NG, "elements")


def nullspace(A, tol=1e-9):
    if A.size == 0:
        return np.zeros((A.shape[1], 0))
    u, s, vh = np.linalg.svd(A, full_matrices=False)
    r = int(np.sum(s > tol * max(1.0, float(s[0]) if s.size else 1.0)))
    return vh[r:].T


def hom_basis_gen(rhoK, sigK, dE, dV, gen_list):
    """Basis of Hom(E,V) restricted to generators. rhoK/sigK are full-group lists."""
    rows = []
    for g in gen_list:
        A = rhoK[g]; B = sigK[g]
        rows.append(np.kron(A.T, np.eye(dV)) - np.kron(np.eye(dE), B))
    M = np.vstack(rows)
    Nb = nullspace(M)
    out = []
    for j in range(Nb.shape[1]):
        out.append(Nb[:, j].reshape(dV, dE, order="F"))
    return out


def isometry_from(T, tol=1e-10):
    G_ = T.conj().T @ T
    w, U = np.linalg.eigh((G_ + G_.conj().T) / 2)
    w = np.maximum(w, 0.0)
    keep = w > tol * max(1.0, w.max())
    w_inv = np.zeros_like(w); w_inv[keep] = 1.0 / np.sqrt(w[keep])
    return T @ (U * w_inv) @ U.conj().T


def orthonormal_isometric_intertwiners(rhoV, sigWtV, gen_list, dVv, dWt):
    """Orthonormal basis (HS) of Hom_G(V_v, W ox V_w), each normalized to isometry:
       C: V_v -> W ox V_w with C*C = I."""
    Tb = hom_basis_gen(rhoV, sigWtV, dVv, dWt, gen_list)
    if not Tb:
        return []
    # Gram-Schmidt in HS inner product  <T,S> = tr(T* S) = vec(T)^* vec(S)
    flat = [T.reshape(-1, order="F") for T in Tb]
    Q = []
    for v in flat:
        w = v.copy()
        for q in Q:
            w -= q * np.vdot(q, w)
        n = np.linalg.norm(w)
        if n > 1e-8:
            Q.append(w / n)
    out = []
    for q in Q:
        T = q.reshape(dWt, dVv, order="F")
        out.append(isometry_from(T))
    return out


# ------------------------------------------------------------ W = V1 (+) V1 ...
Wm = []
for gi, g in enumerate(G):
    a1, b1, a2, b2, pi = g
    g1 = a1 * 2 + b1; g2 = a2 * 2 + b2
    A = DI["V1"][g1]; B = DI["V1"][g2]
    if pi == 0:
        Wm.append(np.block([[A, np.zeros((2, 2))], [np.zeros((2, 2)), B]]))
    else:
        Wm.append(np.block([[np.zeros((2, 2)), A], [B, np.zeros((2, 2))]]))
dW = 4
ell0 = np.array([1.0, 0.0, 1.0, 0.0]) / np.sqrt(2.0)
for i in range(0, NG, 17):
    for j in range(0, NG, 23):
        assert np.allclose(Wm[MULT[i, j]], Wm[i] @ Wm[j], atol=1e-9)
for hi in H_idx:
    assert np.allclose(Wm[hi] @ ell0, ell0, atol=1e-9)
print("W rep + ell0 H-fixed ok")

f1d = {d: float(np.cos(2 * np.pi * d / 7)) for d in range(7)}
tv = {(d1, d2): 0.5 * (f1d[d1] + f1d[d2]) for d1 in range(7) for d2 in range(7)}
edge_diffs = [(a, b) for a in range(7) for b in range(7) if (a, b) != (0, 0) and a in (0,1,6) and b in (0,1,6)]
nonedge_diffs = [(a, b) for a in range(7) for b in range(7) if not (a in (0,1,6) and b in (0,1,6))]
smin = max(tv[d] for d in nonedge_diffs); smax = min(tv[d] for d in edge_diffs)
print("smin = %.10f, smax = %.10f" % (smin, smax))
assert smin < smax

# check equivariant embedding
Wt = {}
ellx = {}
for x in m.X:
    for gi in range(NG):
        if m.PERM[gi][0] == m.XIDX[x]:
            ellx[x] = Wm[gi] @ ell0; break
terr = max(abs(float(ellx[x] @ ellx[y]) - tv[((x[0]-y[0])%7, (x[1]-y[1])%7)]) for x in m.X for y in m.X)
print("max |<l_x,l_y> - t| =", terr)

# character table of G for quick Hom multiplicity
CHI = np.array([[np.trace(GR[gn][g]) for g in range(NG)] for gn in GNAMES])
chiW = np.array([np.trace(Wm[g]) for g in range(NG)])


def char_hom_dim(v, w):
    # dim Hom_G(V_v, W ox V_w) = <chi_v, chi_W chi_w>
    return int(round(float(np.mean(CHI[v].conj() * chiW * CHI[w]).real)))


# ----------------------------------------------------- Omega / embeddings -----
def get_phi(Ename):
    om = [gn for gn in GNAMES if m.BR[Ename][gn] == 1]
    Em = HI[Ename]; dE = Em[0].shape[0]
    phi = {}
    for gn in om:
        Vh = [GR[gn][i] for i in H_idx]
        Tb = hom_basis_gen(Em, Vh, dE, GR[gn][0].shape[0], list(range(len(H_idx))))   # all h in H, only 8
        assert len(Tb) == 1, (gn, len(Tb))
        phi[gn] = isometry_from(Tb[0].reshape(GR[gn][0].shape[0], dE, order="F"))
    return om, phi


def transitions(Ename):
    om, phi = get_phi(Ename)
    dE = HI[Ename][0].shape[0]
    p = {}; coefs = {}
    for w in om:
        WtV = [np.kron(Wm[i], GR[w][i]) for i in range(NG)]
        for v in om:
            md = char_hom_dim(GNAMES.index(v), GNAMES.index(w))
            if md == 0:
                p[(w, v)] = 0.0; continue
            Cs = orthonormal_isometric_intertwiners(GR[v], WtV, gens,
                                                     GR[v][0].shape[0], dW * GR[w][0].shape[0])
            assert len(Cs) == md, (w, v, md, len(Cs))
            c2 = 0.0; cl = []
            for C in Cs:
                u = np.zeros(dE); u[0] = 1.0
                lhs = C.conj().T @ np.kron(ell0, phi[w] @ u)
                rhs = phi[v] @ u
                c = float(np.real(np.vdot(rhs, lhs)))
                # verify scalar on all of E
                for j in range(1, dE):
                    uu = np.zeros(dE); uu[j] = 1.0
                    lhs2 = C.conj().T @ np.kron(ell0, phi[w] @ uu)
                    rhs2 = phi[v] @ uu
                    assert abs(float(np.real(np.vdot(rhs2, lhs2))) - c) < 1e-7
                cl.append(c); c2 += c * c
            p[(w, v)] = float(c2); coefs[(w, v)] = cl
    return om, p, coefs


def optimize_bound(P, D, sval, n_restart=24, seed=0):
    """max over positive w of (1-s)/(lambda(w)-s) * 1/(sum w^2/D), w normalized sum=1."""
    n = len(D)

    def neg(x):
        y = np.exp(np.clip(x - x.max(), -400, 0))
        y = y / y.sum()
        S = P.T @ y
        lamw = np.min(S / y)
        if lamw <= sval: return 1e6
        Deff = 1.0 / float(np.sum(y ** 2 / D))
        return (1 - sval) / (lamw - sval) * Deff

    from scipy.optimize import minimize
    rng = np.random.default_rng(seed)
    best = 1e9; bx = None
    for r in range(n_restart):
        x0 = rng.normal(0, 1.0, size=n)
        res = minimize(neg, x0, method="Nelder-Mead",
                       options={"maxiter": 30000, "xatol": 1e-11, "fatol": 1e-12})
        if res.fun < best: best = res.fun; bx = res.x
    y = np.exp(np.clip(bx - bx.max(), -400, 0)); y = y / y.sum()
    return float(best), y


if __name__ == "__main__":
    out = {}
    for En in ["triv", "sgn", "psgn", "bsgn"]:
        om, p, coefs = transitions(En)
        n = len(om); D = np.array([GR[g][0].shape[0] for g in om], float)
        P = np.array([[p.get((om[i], om[j]), 0.0) for j in range(n)] for i in range(n)])
        maxbal = max(abs(D[i] * P[i, j] - D[j] * P[j, i]) for i in range(n) for j in range(n))
        J = np.sqrt(P * P.T)
        ev, evec = np.linalg.eigh(J); lam = float(ev[-1]); vp = evec[:, -1]
        if vp.sum() < 0: vp = -vp
        Deffp = float((np.sqrt(D) @ vp) ** 2)
        Bp = (1 - smin) / (lam - smin) * Deffp
        print("=" * 90)
        print("E=%s |Omega|=%d dims=%s" % (En, n, D.astype(int).tolist()))
        print("  max balance err: %.3e" % maxbal)
        print("  lambda_max(J)=%.6f Deff_perron=%.4f  Perron bound=%.6f (LP=11.006916)" % (lam, Deffp, Bp))
        print("  P (rows omega):")
        for i, g in enumerate(om):
            print("   ", g.ljust(18), np.round(P[i], 4).tolist())
        best, y = optimize_bound(P, D, smin)
        print("  optimized profile bound = %.6f   weights=%s" % (best, np.round(y, 4).tolist()))
        out[En] = dict(om=om, D=D.tolist(), P=P.tolist(), lam=lam, Deff_perron=Deffp,
                       B_perron=Bp, best=best, weights=y.tolist(), maxbal=float(maxbal))
    with open(HERE + "/n2_graph_results.json", "w") as fh:
        json.dump(out, fh, indent=1)
    print("saved n2_graph_results.json")