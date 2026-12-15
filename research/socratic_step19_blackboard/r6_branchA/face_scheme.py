"""Exact-structure analysis of the theta-optimal face of G x G (strong square) via the
symmetrised dual.  Dual of theta(H) = max<J,B>, B psd, trB=1, B=0 on edges:
   min t  s.t.  tI - (J + Y) psd,  Y supported on edges.
Averaging an optimal dual over Aut(G) x Aut(G) keeps it optimal and (since kernels intersect)
gives the smallest kernel, so the face of optimal B is
   { W M W^T : M psd, tr = 1, (W M W^T)_{xy} = 0 on edges }
with W spanning the top eigenspace of J + Y_sym.  Y_sym lies in span{A_i (x) A_j}.
"""
import sys, itertools, json
import numpy as np
import scipy.optimize as so
import scipy.linalg as sl
import cvxpy as cp
from graphs import cycle, strong, g27_meeting, complement


def scheme_C7():
    # classes 0..3 (circular distance); eigenspaces a=0..3 (characters +-a)
    P = np.array([[1.0] + [2 * np.cos(2 * np.pi * i * a / 7) for i in (1, 2, 3)] for a in range(4)])
    P[0] = [1, 2, 2, 2]
    # vertex-space eigenvectors (real): a=0: const; a>=1: cos, sin
    vecs = []
    x = np.arange(7)
    vecs.append([np.ones(7) / np.sqrt(7)])
    for a in (1, 2, 3):
        vecs.append([np.cos(2 * np.pi * a * x / 7) * np.sqrt(2 / 7), np.sin(2 * np.pi * a * x / 7) * np.sqrt(2 / 7)])
    cls = np.array([[min((i - j) % 7, (j - i) % 7) for j in range(7)] for i in range(7)])
    return P, [np.array(v).T for v in vecs], cls, {1}


def scheme_C7bar():
    P, V, cls, _ = scheme_C7()
    return P, V, cls, {2, 3}


def scheme_G27():
    A = g27_meeting()
    w, U = np.linalg.eigh(A)
    idx = {10: np.where(np.isclose(w, 10))[0], 1: np.where(np.isclose(w, 1))[0], -5: np.where(np.isclose(w, -5))[0]}
    V = [U[:, idx[10]], U[:, idx[1]], U[:, idx[-5]]]
    # classes: 0 = equal, 1 = adjacent (meet), 2 = non-adjacent (skew)
    cls = np.where(np.eye(27, dtype=bool), 0, np.where(A == 1, 1, 2))
    P = np.array([[1, 10, 16], [1, 1, -2], [1, -5, 4]], dtype=float)
    return P, V, cls, {1}


def scheme_S27():
    P, V, cls, _ = scheme_G27()
    return P, V, cls, {2}


def scheme_C5():
    P = np.array([[1, 2, 2]] + [[1, 2 * np.cos(2 * np.pi * a / 5), 2 * np.cos(4 * np.pi * a / 5)] for a in (1, 2)])
    x = np.arange(5)
    V = [np.ones((5, 1)) / np.sqrt(5)]
    for a in (1, 2):
        V.append(np.array([np.cos(2 * np.pi * a * x / 5), np.sin(2 * np.pi * a * x / 5)]).T * np.sqrt(2 / 5))
    cls = np.array([[min((i - j) % 5, (j - i) % 5) for j in range(5)] for i in range(5)])
    return P, V, cls, {1}


def analyse(name, scheme, power=2, verbose=True):
    P, V, cls, Ecl = scheme
    nE = P.shape[0]          # number of eigenspaces
    nC = P.shape[1]          # number of classes
    ecl = {0} | Ecl          # closed-neighbourhood classes
    # product classes and eigenspaces
    Cls = list(itertools.product(range(nC), repeat=power))
    Eig = list(itertools.product(range(nE), repeat=power))
    edge_cls = [c for c in Cls if all(ci in ecl for ci in c) and any(ci != 0 for ci in c)]
    # LP: min t ; for each eig e: sum_c (1 + y_c[edge]) prod P[e_i][c_i] <= t
    def lam(e, c):
        return np.prod([P[e[i], c[i]] for i in range(power)])
    ny = len(edge_cls)
    # variables [y..., t]
    A_ub, b_ub = [], []
    for e in Eig:
        base = sum(lam(e, c) for c in Cls)
        A_ub.append([lam(e, c) for c in edge_cls] + [-1.0])
        b_ub.append(-base)
    A_ub, b_ub = np.array(A_ub), np.array(b_ub)
    cvec = np.zeros(ny + 1); cvec[-1] = 1
    res = so.linprog(cvec, A_ub=A_ub, b_ub=b_ub, bounds=[(None, None)] * (ny + 1), method="highs")
    t = res.x[-1]
    # relative-interior: among optimal duals maximise total slack (minimises tight set)
    s = cp.Variable(len(Eig)); y = cp.Variable(ny)
    z = cp.Variable(len(Eig))
    cons = [A_ub[:, :-1] @ y - (t + 1e-10) + s == b_ub, s >= 0, z <= s, z <= 1]
    pr = cp.Problem(cp.Maximize(cp.sum(z)), cons)
    pr.solve(solver="HIGHS")
    if s.value is None:
        print("  relint LP status", pr.status)
    slack = np.array(s.value).ravel()
    tight = [Eig[k] for k in range(len(Eig)) if slack[k] < 1e-7]
    if verbose:
        print(f"[{name}^{power}] dual LP value t = {t:.12f}; tight eigenspaces: {tight}")
    # top eigenspace basis W
    cols = []
    for e in tight:
        mats = [V[ei] for ei in e]
        M = mats[0]
        for m in mats[1:]:
            M = np.kron(M, m)
        cols.append(M)
    W = np.hstack(cols)
    d = W.shape[1]
    # vertex classes in product
    n1 = cls.shape[0]
    N = n1 ** power
    idx = np.array(list(itertools.product(range(n1), repeat=power)))
    # edges of product
    pairs = []
    for u in range(N):
        for v in range(u + 1, N):
            cu = tuple(cls[idx[u, i], idx[v, i]] for i in range(power))
            if all(ci in ecl for ci in cu):
                pairs.append((u, v))
    # linear map M (sym d x d) -> B_uv on edges; basis of sym matrices
    iu = np.triu_indices(d)
    nb = len(iu[0])
    Lrows = []
    for (u, v) in pairs:
        # B_uv = sum_{ab} M_ab W_ua W_vb ; for sym basis E_ab (a<=b): W_ua W_vb + W_ub W_va (a<b), W_ua W_va (a=b)
        wu, wv = W[u], W[v]
        outer = np.outer(wu, wv)
        row = outer + outer.T
        row[np.diag_indices(d)] /= 2
        Lrows.append(row[iu])
    L = np.array(Lrows)
    # trace row
    trrow = np.zeros(nb); trrow[iu[0] == iu[1]] = 1.0  # tr(W M W^T) = tr(M) since W orthonormal
    sv = np.linalg.svd(L, compute_uv=False)
    rank = int((sv > 1e-9 * sv[0]).sum())
    null_dim = nb - rank
    if verbose:
        print(f"  top eigenspace dim d = {d}; sym unknowns = {nb}; edge constraints = {len(pairs)}; "
              f"rank = {rank}; null-space dim (before trace) = {null_dim}")
    out = {"t": t, "tight": [list(map(int, e)) for e in tight], "d": d, "null_dim": null_dim}
    if null_dim >= 1:
        # probe x_0 range over the face: x = B 1 * theta ... TH point x = theta * B1 / ? ; use B1 (row sums)
        Ns = sl.null_space(L, rcond=1e-9)
        k = Ns.shape[1]
        cvar = cp.Variable(k)
        Mvec = Ns @ cvar
        Msym = cp.Variable((d, d), symmetric=True)
        cons = [Msym[iu] == Mvec, Msym >> 0, cp.trace(Msym) == 1]
        B1 = W @ Msym @ (W.T @ np.ones(N))
        rng_ = {}
        for sense in ("max", "min"):
            obj = cp.Maximize(B1[0]) if sense == "max" else cp.Minimize(B1[0])
            pp = cp.Problem(obj, cons)
            try:
                pp.solve(solver="CLARABEL")
                rng_[sense] = float(pp.value)
            except Exception:
                import warnings
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    pp.solve(solver="SCS", eps=1e-8, max_iters=200000)
                rng_[sense] = float(pp.value)
        # x = theta * B1 ... TH point x = B'1 with B' = theta... ; report B1/ (t/N) ratio
        unif = t / N
        if verbose:
            print(f"  (B1)_0 range over face: [{rng_['min']:.6f}, {rng_['max']:.6f}]; uniform value {unif:.6f}"
                  f" -> TH x_0 range [{t*rng_['min']:.6f}, {t*rng_['max']:.6f}] vs uniform x {t*unif:.6f}")
        out["B1_range"] = rng_
    return out


if __name__ == "__main__":
    schemes = {"C5": scheme_C5, "C7": scheme_C7, "C7bar": scheme_C7bar, "G27": scheme_G27, "S27": scheme_S27}
    res = {}
    for name in sys.argv[1:]:
        for pw in (1, 2):
            res[f"{name}^{pw}"] = analyse(name, schemes[name](), power=pw)
    with open("face_scheme_" + "_".join(sys.argv[1:]) + ".json", "w") as fh:
        json.dump(res, fh, indent=1)
