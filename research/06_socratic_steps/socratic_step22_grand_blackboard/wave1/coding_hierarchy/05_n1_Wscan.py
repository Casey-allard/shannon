"""05_n1_Wscan.py -- n=1 (D_7, H=C_2) scan over all radial distance-coordinate W's.

W = direct sum of D_7 irreps with weights c_k (k=0..3 -> triv,V1,V2,V3) that can
carry an H-fixed vector (ell_0 = sum sqrt(c_k) e1^(k)).  Then
  f(d) = <ell_0, rho(d) ell_0> = c0 + sum_{k=1..3} c_k cos(2pi k d/7).
Valid thresholds s require max_{d=2,3} f(d) <= s < f(1); bound increasing in s -> s=s_ne.
For E=triv or E=sign compute p_{omega,nu} = sum_k c_k p^{(k)}_{omega,nu},
then maximize over profile w the bound (1-s)/(lambda(w)-s)*Deff(w).
Question: can any c reach theta(C7)=3.317667?
"""
from __future__ import annotations
import itertools, json, io, contextlib, importlib.util
import numpy as np

HERE = "/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/coding_hierarchy"
spec = importlib.util.spec_from_file_location("lib", HERE + "/repgraph_lib.py")
lib = importlib.util.module_from_spec(spec); spec.loader.exec_module(lib)
from repgraph_lib import DihedralGroup, Subgroup, hom_basis, isometric_embedding

D = DihedralGroup(7)
H = Subgroup(D, [0, 1])
irr = D.irreps(); dims = D.irrep_dims()
H_irr = {"triv": [np.array([[1.0]]) for _ in H.idxs],
         "sign": [np.array([[(-1.0) ** (D.elems[i][1])]]) for i in H.idxs]}

F = np.zeros((4, 7))  # F[k,d] = cos(2pi k d/7)
for k in range(4):
    for d in range(7):
        F[k, d] = np.cos(2 * np.pi * k * d / 7) if k > 0 else 1.0

# Base transitions p^(k) for W=V_k (k=0..3); V_0 = triv.
def base_transitions(Ename):
    HE = H_irr[Ename]; dE = HE[0].shape[0]
    branch = {}
    for nm, mats in irr.items():
        HB = H.restrict_rep(mats)
        branch[nm] = len(hom_basis(HE, HB, dE, dims[nm]))
    Omega = [nm for nm in irr if branch[nm] == 1]
    phi = {}
    for nm in Omega:
        HB = H.restrict_rep(irr[nm])
        Tb = hom_basis(HE, HB, dE, dims[nm])
        phi[nm] = isometric_embedding(Tb[0], tol=1e-12)
    pk = {}
    for kw in range(4):
        wn = "triv" if kw == 0 else f"V{kw}"
        Wm = irr[wn]; dW = dims[wn]
        ell0 = np.zeros(dW); ell0[0] = 1.0   # e1 is s-fixed for V_k (k>=0: triv too)
        for w in Omega:
            WtV = [np.kron(Wm[i], irr[w][i]) for i in range(D.n)]
            for v in Omega:
                Tb = hom_basis(irr[v], WtV, dims[v], dW * dims[w])
                if not Tb: continue
                # usually dim 1; use first (check)
                T = Tb[0].reshape(dW * dims[w], dims[v], order="F")
                C = isometric_embedding(T, tol=1e-12)
                c = float(np.real(np.vdot(phi[v] @ np.array([1.0]) if dE==1 else phi[v][:,0],
                                           C.conj().T @ np.kron(ell0, phi[w][:,0] if dE==1 else phi[w] @ np.array([1.0])))));
                pk.setdefault((w, v), np.zeros(4))[kw] += c * c
    return Omega, pk

res = {}
for Ename in ["triv", "sign"]:
    Omega, pk = base_transitions(Ename)
    n = len(Omega); Dv = np.array([dims[o] for o in Omega], float)
    print("=" * 90); print("E =", Ename, "Omega =", Omega)
    # scan c on the simplex
    grid = []
    N = 24
    for i in range(N + 1):
        for j in range(N + 1 - i):
            for k in range(N + 1 - i - j):
                l = N - i - j - k
                grid.append(np.array([i, j, k, l], float) / N)
    grid = np.array(grid)
    best = (1e9, None)
    nvalid = 0
    for c in grid:
        f = c @ F
        sne = max(f[2], f[3]); se = f[1]
        if sne >= se - 1e-12: continue
        nvalid += 1
        s = sne
        P = np.zeros((n, n))
        for i_, w in enumerate(Omega):
            for j_, v in enumerate(Omega):
                P[i_, j_] = float(pk.get((w, v), np.zeros(4)) @ c)
        # Perron/eigen bound
        J = np.sqrt(np.maximum(P, 0) * np.maximum(P.T, 0))
        ev = np.linalg.eigvalsh(J); lam = ev[-1]
        if lam <= s: continue
        # use profile optimization (coarse: Perron profile + refine by power iteration on collision)
        # provisional bound via Perron:
        evv, evec = np.linalg.eigh(J); vp = evec[:, -1]
        if vp.sum() < 0: vp = -vp
        Deff = (np.sqrt(Dv) @ vp) ** 2
        B = (1 - s) / (lam - s) * Deff
        if B < best[0]: best = (B, c.copy(), s, lam, Deff, P.copy())
    print("valid c count", nvalid, " best Perron bound", best[0])
    if best[1] is not None:
        print("  c =", np.round(best[1], 4).tolist(), " s=%.6f lam=%.6f Deff=%.4f" % (best[2], best[3], best[4]))
        # local refine: optimize w (profile) for best c, then maybe joint
        P = best[5]; s = best[2]
        from scipy.optimize import minimize

        def neg(x):
            y = np.exp(np.clip(x - x.max(), -400, 0)); y = y / y.sum()
            lamw = np.min((P.T @ y) / y)
            if lamw <= s: return 1e6
            return (1 - s) / (lamw - s) * (1.0 / np.sum(y ** 2 / Dv))
        rng = np.random.default_rng(0); bb = 1e9
        for _ in range(30):
            r = minimize(neg, rng.normal(size=n), method="Nelder-Mead", options={"maxiter": 20000})
            bb = min(bb, r.fun)
        print("  optimized-profile bound for best c:", bb)
        res[Ename] = dict(c=best[1].tolist(), s=float(best[2]), lam=float(best[3]), Deff=float(best[4]),
                          Bperron=float(best[0]), Bobs=float(bb))
print("theta(C7) =", 7 * np.cos(np.pi / 7) / (1 + np.cos(np.pi / 7)))