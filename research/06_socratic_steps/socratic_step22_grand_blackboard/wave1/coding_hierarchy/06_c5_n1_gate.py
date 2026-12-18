"""06_c5_n1_gate.py -- C5 gate G1 for the n=1 representation-graph / W-family.

Same construction as 05_n1_Wscan.py with m=5: G=D_5, H=C_2, W=sum c_k V_k,
f(d)=c0+sum_k c_k cos(2pi k d/5), s=f(2) (non-edge), need f(1)>f(2).
G1 requires the family's best bound >= sqrt(5)=2.236068 (soundness; upper bound).
"""
import numpy as np, itertools, json
from scipy.optimize import minimize
import sys
sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/coding_hierarchy")
from repgraph_lib import DihedralGroup, Subgroup, hom_basis, isometric_embedding

m = 5
D = DihedralGroup(m); H = Subgroup(D, [0, 1])
irr = D.irreps(); dims = D.irrep_dims()
H_irr = {"triv": [np.array([[1.0]]) for _ in H.idxs],
         "sign": [np.array([[(-1.0) ** (D.elems[i][1])]]) for i in H.idxs]}
nk = (m - 1) // 2  # 2 two-dim irreps
F = np.zeros((1 + nk, m))
for k in range(1 + nk):
    for d in range(m):
        F[k, d] = np.cos(2 * np.pi * k * d / m) if k > 0 else 1.0


def base_transitions(Ename):
    HE = H_irr[Ename]; dE = HE[0].shape[0]
    branch = {nm: len(hom_basis(HE, H.restrict_rep(mats), dE, dims[nm])) for nm, mats in irr.items()}
    Omega = [nm for nm in irr if branch[nm] == 1]
    phi = {}
    for nm in Omega:
        Tb = hom_basis(HE, H.restrict_rep(irr[nm]), dE, dims[nm])
        phi[nm] = isometric_embedding(Tb[0], tol=1e-12)
    pk = {}
    for kw in range(1 + nk):
        wn = "triv" if kw == 0 else f"V{kw}"
        Wm = irr[wn]; dW = dims[wn]
        ell0 = np.zeros(dW); ell0[0] = 1.0
        for w in Omega:
            WtV = [np.kron(Wm[i], irr[w][i]) for i in range(D.n)]
            for v in Omega:
                Tb = hom_basis(irr[v], WtV, dims[v], dW * dims[w])
                if not Tb: continue
                C = isometric_embedding(Tb[0].reshape(dW * dims[w], dims[v], order="F"), tol=1e-12)
                c = float(np.real(np.vdot(phi[v][:, 0], C.conj().T @ np.kron(ell0, phi[w][:, 0]))))
                pk.setdefault((w, v), np.zeros(1 + nk))[kw] += c * c
    return Omega, pk

out = {}
for Ename in ["triv", "sign"]:
    Omega, pk = base_transitions(Ename)
    n = len(Omega); Dv = np.array([dims[o] for o in Omega], float)
    N = 12
    best = (1e9, None)
    for i in range(N + 1):
        for j in range(N + 1 - i):
            for k in range(N + 1 - i - j):
                c = np.array([i, j, k], float) / N
                f = c @ F
                if f[2] >= f[1] - 1e-12: continue
                s = f[2]
                P = np.array([[float(pk.get((w, v), np.zeros(1 + nk)) @ c) for v in Omega] for w in Omega])
                J = np.sqrt(P * P.T); ev, evec = np.linalg.eigh(J); lam = float(ev[-1])
                if lam <= s: continue
                vp = evec[:, -1]; vp = vp if vp.sum() > 0 else -vp
                B = (1 - s) / (lam - s) * (np.sqrt(Dv) @ vp) ** 2
                if B < best[0]:
                    best = (B, c.copy(), s, lam, P.copy())
    B, c, s, lam, P = best
    def neg(x):
        y = np.exp(np.clip(x - x.max(), -400, 0)); y /= y.sum()
        lw = np.min((P.T @ y) / y)
        if lw <= s: return 1e6
        return (1 - s) / (lw - s) * (1.0 / np.sum(y ** 2 / Dv))
    rng = np.random.default_rng(1); bb = 1e9
    for _ in range(25):
        r = minimize(neg, rng.normal(size=n), method="Nelder-Mead", options={"maxiter": 15000})
        bb = min(bb, r.fun)
    print(f"C5 E={Ename}: best Perron={B:.6f}  best optimized-profile={bb:.6f}  c={np.round(c,4).tolist()} s={s:.6f} lam={lam:.6f}")
    out[Ename] = dict(Bperron=float(B), Bobs=float(bb), c=c.tolist(), s=float(s), lam=float(lam))
print("sqrt(5) =", np.sqrt(5), " theta(C5)=sqrt5")
json.dump(out, open("/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/coding_hierarchy/c5_n1_gate_results.json", "w"), indent=1)