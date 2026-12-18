"""01_n1_calibration.py -- representation-graph bound for C_m (m=5,7), n=1.

G = D_m acts on X=Z_m; H=C_2=Stab(0); W=V_1 (2-dim, l_0=e1, f(d)=cos(2pi d/m));
E in {triv,sign}; Omega = irreps with dim Hom_H(E,V)=1.
Computes all transition coefficients p_{omega,nu}, balance, J, lambda, bound(s),
and compares with vartheta(C_m) = m cos(pi/m)/(1+cos(pi/m)).
"""
import itertools, json, sys
import numpy as np

sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/coding_hierarchy")
from repgraph_lib import (DihedralGroup, Subgroup, hom_basis, isometric_embedding)


def run(m):
    D = DihedralGroup(m)
    H = Subgroup(D, [0, 1])  # (0,0)=id, (0,1)=reflection s
    irr = D.irreps()
    dims = D.irrep_dims()
    H_irr = {"triv": [np.array([[1.0]]) for _ in H.idxs],
             "sign": [np.array([[(-1.0) ** (b)]] ) for (a, b) in [D.elems[i] for i in H.idxs]]}
    # W = V1, ell0 = e1 (fixed by reflection S=diag(1,-1))
    Wm = irr["V1"]
    dW = dims["V1"]
    ell0 = np.array([1.0, 0.0])
    f = [float(ell0 @ (np.linalg.matrix_power(np.eye(2), 0)) @ ell0)]
    fvals = {}
    for a in range(m):
        g = D.index[(a, 0)]
        fvals[a] = float(ell0 @ Wm[g] @ ell0)
    print(f"m={m}: f(d) = {[round(fvals[a],5) for a in range(m)]}")

    results = {}
    for Ename in ["triv", "sign"]:
        HE = H_irr[Ename]
        dE = HE[0].shape[0]
        # branching dims: dim Hom_H(E, V_omega)
        branch = {}
        for nm, mats in irr.items():
            HB = H.restrict_rep(mats)
            Tb = hom_basis(HE, HB, dE, dims[nm])
            branch[nm] = len(Tb)
        print(f"  E={Ename}: branching dims {branch}")
        Omega = [nm for nm in irr if branch[nm] == 1]
        # choose isometric embeddings phi_omega
        phi = {}
        for nm in Omega:
            HB = H.restrict_rep(irr[nm])
            Tb = hom_basis(HE, HB, dE, dims[nm])
            phi[nm] = isometric_embedding(Tb[0], tol=1e-12)
        # transition coefficients
        p = {nm: {nn: 0.0 for nn in Omega} for nm in Omega}
        mult_g = {}
        for w in Omega:
            WtV = [np.kron(Wm[i], irr[w][i]) for i in range(D.n)]
            for v in Omega:
                Tb = hom_basis(irr[v], WtV, dims[v], dW * dims[w])
                mult_g[(w, v)] = len(Tb)
                if len(Tb) == 0:
                    continue
                # use first basis vector only if multiplicity 1 for now
                Tmat = Tb[0].reshape(dW * dims[w], dims[v], order="F")
                # isometric: C: V_v -> W otimes V_w
                C = isometric_embedding(Tmat, tol=1e-12)
                # c: C^*(ell0 otimes phi_w u) = c phi_v u for all u in E
                cs = []
                for j in range(dE):
                    u = np.zeros(dE); u[j] = 1.0
                    lhs = C.conj().T @ (np.kron(ell0, phi[w] @ u))
                    rhs = phi[v] @ u
                    cs.append(float(np.real(np.vdot(rhs, lhs))))
                c = cs[0]
                resid = max(abs(cs[j] - c) for j in range(dE))
                p[w][v] = c * c
        print(f"  E={Ename}: Omega={Omega} mult_G(W x V_w -> V_v): { {k: v for k,v in mult_g.items() if v} }")
        print("   p matrix:")
        for w in Omega:
            print("    ", w, [round(p[w][v], 6) for v in Omega])
        # balance
        maxbal = 0.0
        for w in Omega:
            for v in Omega:
                if p[w][v] > 0 or p[v][w] > 0:
                    maxbal = max(maxbal, abs(dims[w] * p[w][v] - dims[v] * p[v][w]))
        print("   balance max |D_w p_wv - D_v p_vw| =", maxbal)
        # J symmetric
        n = len(Omega)
        J = np.zeros((n, n))
        for i, w in enumerate(Omega):
            for j, v in enumerate(Omega):
                J[i, j] = np.sqrt(max(0.0, p[w][v] * p[v][w]))
        ev, evec = np.linalg.eigh(J)
        lam = ev[-1]
        vper = evec[:, -1]
        if vper.sum() < 0: vper = -vper
        Dv = np.array([dims[nm] for nm in Omega], float)
        Deff_perron = (np.sqrt(Dv) @ vper) ** 2
        print(f"   lambda_max(J) = {lam:.6f}; perron v = {np.round(vper,4)}; Deff = {Deff_perron:.4f}; sumD={Dv.sum():.0f}")
        # allowed s: max_{nonedge} t <= s < min_{edge} t (or any s = threshold)
        tv = {a: fvals[a] for a in range(m)}
        # non-adjacent differences: |a| not in {0,1} (mod m)
        nonedge_t = [tv[a] for a in range(m) if a not in (0, 1, m - 1)]
        edge_t = [tv[1]]  # by symmetry tv[m-1]=tv[1]
        smin = max(nonedge_t); smax = min(edge_t)
        print(f"   allowed s in [{smin:.5f}, {smax:.5f})")
        # evaluate bound at some s values
        vals = {}
        for frac in [0.0, 0.5, 0.9, 0.999]:
            sval = smin + frac * (smax - smin)
            B = (1 - sval) / (dE * (lam - sval)) * Deff_perron
            vals[round(sval, 6)] = round(float(B), 6)
        print("   Perron bound(s):", vals)
        # global numeric optimum over s and w (profile) via scipy
        from scipy.optimize import minimize
        def negbound(x):
            sval = smin + (smax - smin) / (1 + np.exp(-x[0])) * 0.999999
            w = np.exp(x[1:]); w = w / w.sum()
            S = np.array([sum(p[ww][vv] * w[i] for i, ww in enumerate(Omega)) for vv in Omega])
            lam_w = np.min(S[w > 0] / w[w > 0])
            if lam_w <= sval: return 1e6
            Deff = (w.sum() ** 2) / sum(w[i] ** 2 / Dv[i] for i in range(n))
            B = (1 - sval) / (dE * (lam_w - sval)) * Deff
            return B
        best = 1e9; bx = None
        for rep in range(20):
            x0 = np.random.default_rng(rep).normal(0, 1, size=1 + n)
            x0[0] = 0.0
            res = minimize(negbound, x0, method="Nelder-Mead", options={"maxiter": 20000, "xatol": 1e-10, "fatol": 1e-12})
            if res.fun < best:
                best = res.fun; bx = res.x
        print(f"   optimized profile bound: {best:.6f} (Perron {min(vals.values()):.6f})")
        results[Ename] = dict(Omega=Omega, lambda_max=float(lam), Deff_perron=float(Deff_perron),
                              smin=float(smin), smax=float(smax), best_bound=float(best),
                              perron_bounds=vals, balance_err=float(maxbal))
    return results

if __name__ == "__main__":
    out = {}
    for m in [5, 7]:
        print("=" * 80)
        out[str(m)] = run(m)
    print(json.dumps(out, indent=1))