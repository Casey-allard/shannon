"""G27-test calibration: does 'theta < fractional clique cover' protect against rank obstructions?
Family J(n,3,1): 3-subsets of [n], adjacent iff |A cap B| = 1.
Haemers (F2): M = incidence (n x C(n,3)); M^T M = |A cap B| mod 2 fits G -> Theta <= n.
theta: (a) SDP, (b) Johnson-scheme LP (Eberlein eigenvalues).  chi_f = |V|/omega (vertex-transitive).
"""
import itertools, math, sys
import numpy as np, cvxpy as cp, scipy.optimize as so
from graphs import johnson_intersect


def theta_sdp(A):
    N = A.shape[0]
    B = cp.Variable((N, N), symmetric=True)
    iu, ju = np.nonzero(np.triu(A, 1))
    cons = [B >> 0, cp.trace(B) == 1] + [B[i, j] == 0 for i, j in zip(iu, ju)]
    p = cp.Problem(cp.Maximize(cp.sum(B)), cons)
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        p.solve(solver="SCS", eps=1e-9, max_iters=200000)
    return p.value


def eberlein(n, k, i, j):
    return sum((-1) ** t * math.comb(j, t) * math.comb(k - j, i - t) * math.comb(n - k - j, i - t) for t in range(0, i + 1))


def theta_lp(n, k=3, edge_inter=(1,)):
    # classes by distance i = k - |A cap B|
    edge_d = {k - s for s in edge_inter}
    var = [i for i in range(1, k + 1) if i not in edge_d]
    v = {i: math.comb(k, i) * math.comb(n - k, i) for i in range(k + 1)}
    # maximize 1*v0 + sum b_i v_i ; s.t. E_0(j) + sum b_i E_i(j) >= 0
    c = -np.array([v[i] for i in var], dtype=float)
    A_ub = [[-eberlein(n, k, i, j) for i in var] for j in range(k + 1)]
    b_ub = [eberlein(n, k, 0, j) for j in range(k + 1)]
    r = so.linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=[(None, None)] * len(var), method="highs")
    return 1 + (-r.fun)


def clique_number(A):
    N = A.shape[0]
    nbr = [set(np.nonzero(A[i])[0]) for i in range(N)]
    best = [0]

    def expand(R, P):
        if len(R) > best[0]:
            best[0] = len(R)
        if len(R) + len(P) <= best[0]:
            return
        for v in sorted(P):
            if len(R) + len(P) <= best[0]:
                return
            expand(R | {v}, P & nbr[v])
            P = P - {v}
    expand(set(), set(range(N)))
    return best[0]


def f2_rank(M):
    M = M.copy() % 2
    r = 0
    rows, cols = M.shape
    for c in range(cols):
        piv = None
        for i in range(r, rows):
            if M[i, c]:
                piv = i; break
        if piv is None:
            continue
        M[[r, piv]] = M[[piv, r]]
        for i in range(rows):
            if i != r and M[i, c]:
                M[i] ^= M[r]
        r += 1
    return r


if __name__ == "__main__":
    for n in range(7, int(sys.argv[1]) + 1 if len(sys.argv) > 1 else 12):
        A, verts = johnson_intersect(n, 3, 1)
        N = A.shape[0]
        Mi = np.zeros((n, N), dtype=np.int64)
        for j, S in enumerate(verts):
            for e in S:
                Mi[e, j] = 1
        G = (Mi.T @ Mi) % 2
        fits = all((G[i, j] == 0) for i in range(N) for j in range(N) if i != j and not A[i, j]) and all(G[i, i] == 1 for i in range(N))
        rk = f2_rank(G)
        thl = theta_lp(n)
        ths = theta_sdp(A) if N <= 170 else float("nan")
        om = clique_number(A)
        chif = N / om
        print(f"n={n:2d} |V|={N:4d} theta_LP={thl:.6f} theta_SDP={ths:.6f} F2-fit={fits} rank_F2={rk} "
              f"(Theta<=rank) omega={om} chi_f={chif:.4f}  Haemers<theta: {rk < thl - 1e-9}  theta<chi_f: {thl < chif - 1e-9}", flush=True)
