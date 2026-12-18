#!/usr/bin/env python3
"""Reproducible checks for wave1/redteam/X08.json (L3 red team, X08/X09 F07-F03).

Run from the campaign directory: python3 -B wave1/redteam/X08_evidence.py
Only stdlib + numpy.  The n=2 rational KKT point is the recorded S20 branch:
p_S = m W_S^{-1} 1, m = 1/(1^T W_S^{-1} 1), S20 as listed in
operation_c7_crash/phase2/entropy-mechanism/README.md.
"""
from fractions import Fraction as F
import itertools
import numpy as np

S20 = [0, 4, 5, 7, 9, 16, 17, 18, 20, 22, 23, 24, 27, 31, 33, 35, 36, 40, 44, 45]


def xy(i):
    return i // 7, i % 7


def dist(a, b):
    d = (a - b) % 7
    return min(d, 7 - d)


def wval(i, j, s):
    x, y = xy(i), xy(j)
    out = F(1)
    for k in range(2):
        d = dist(x[k], y[k])
        if d > 1:
            return F(0)
        if d == 1:
            out *= s
    return out


def solve_fraction(A, b):
    """Gaussian elimination on a square rational system."""
    n = len(A)
    M = [A[i][:] + [b[i]] for i in range(n)]
    for col in range(n):
        piv = next(r for r in range(col, n) if M[r][col] != 0)
        M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        M[col] = [x / pv for x in M[col]]
        for r in range(n):
            if r != col and M[r][col] != 0:
                f = M[r][col]
                M[r] = [M[r][c] - f * M[col][c] for c in range(n + 1)]
    return [M[i][n] for i in range(n)]


def n1_exact():
    s = F(3, 5)
    p = [F(q, 101) for q in (10, 25, 0, 31, 0, 25, 10)]
    m = F(31, 101)
    W = [[F(1) if i == j else (s if (i - j) % 7 in (1, 6) else F(0)) for j in range(7)] for i in range(7)]
    S = [i for i in range(7) if p[i] > 0]
    h = [sum(p[j] * W[i][j] * ((i - j) % 7 in (1, 6)) for j in range(7)) / m for i in range(7)]
    mu = sum(p[i] * h[i] for i in range(7))
    E = sum(p[i] * p[j] * W[i][j] * ((i - j) % 7 in (1, 6)) for i in range(7) for j in range(7)) / m
    Var = sum(p[i] * p[j] * W[i][j] * (((i - j) % 7 in (1, 6)) ** 2) for i in range(7) for j in range(7)) / m - E * E
    Vh = sum(p[i] * (h[i] - mu) ** 2 for i in range(7))
    Theta = 2 * Vh - (Var - E)
    # <u, K|_T^{-1} u>_p via the bordered system [K 1; p^T 0]
    nS = len(S)
    A = [[F(0)] * (nS + 1) for _ in range(nS + 1)]
    b = [F(0)] * (nS + 1)
    for a, i in enumerate(S):
        for c, j in enumerate(S):
            A[a][c] = p[j] * W[i][j] / m
        A[a][nS] = F(1)
        b[a] = h[i] - mu
    for c, j in enumerate(S):
        A[nS][c] = p[j]
    v = solve_fraction(A, b)[:nS]
    resp = sum(p[j] * (h[j] - mu) * v[a] for a, j in enumerate(S))
    Phi = 2 * resp - (Var - E)
    print("n=1 exact:", "Theta_1 =", Theta, float(Theta), "| Phi_1 =", Phi, float(Phi),
          "| Phi-Theta =", Phi - Theta, float(Phi - Theta))
    # rank K on types 0,1 (2x2); K = Var_p(f0) [[1,-1],[-1,1]]
    f0 = [p[i] / m if p[i] > 0 else F(0) for i in range(7)]
    v0 = sum(p[i] * f0[i] ** 2 for i in range(7)) - sum(p[i] * f0[i] for i in range(7)) ** 2
    assert v0 != 0
    print("n=1 exact: rank K = 1 (Var_p(f_0) =", v0, "!= 0)")


def n2_exact():
    s = F(3, 5)
    N = len(S20)
    W = [[wval(i, j, s) for j in S20] for i in S20]
    one = [F(1)] * N
    v = solve_fraction(W, one)
    m = 1 / sum(v)
    pS = [x * m for x in v]
    p = [F(0)] * 49
    for i, st in enumerate(S20):
        p[st] = pS[i]
    f = [[F(0)] * 3 for _ in range(49)]
    for i in range(49):
        if p[i] == 0:
            continue
        for j in range(49):
            w = wval(i, j, s)
            if w == 0:
                continue
            x, y = xy(i), xy(j)
            a = sum(1 for k in range(2) if dist(x[k], y[k]) == 1)
            f[i][a] += p[j] * w / m
    mu = [sum(p[i] * f[i][a] for i in range(49)) for a in range(3)]
    K = [[sum(p[i] * f[i][a] * f[i][b] for i in range(49)) - mu[a] * mu[b] for b in range(3)] for a in range(3)]
    a = [F(0), F(1), F(2)]
    quad = sum(a[x] * K[x][y] * a[y] for x in range(3) for y in range(3))
    Var = sum(a[x] * ((mu[x] if x == y else F(0)) - mu[x] * mu[y]) * a[y] for x in range(3) for y in range(3))
    E = sum(a[x] * mu[x] for x in range(3))
    Theta = 2 * quad - Var + E
    # <u, K_op|_T^{-1} u>_p
    S = [i for i in range(49) if p[i] > 0]
    NS = len(S)
    u = [sum(a[x] * f[i][x] for x in range(3)) - E for i in S]
    A = [[p[S[b]] * wval(S[a], S[b], s) / m for b in range(NS)] for a in range(NS)]
    A = [A[r][:] + [F(1), u[r]] for r in range(NS)]
    A.append([p[S[c]] for c in range(NS)] + [F(0), F(0)])
    # solve bordered system for v and lambda; last column is RHS
    M = [row[:] for row in A]
    for col in range(NS + 1):
        piv = next(r for r in range(col, NS + 1) if M[r][col] != 0)
        M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        M[col] = [x / pv for x in M[col]]
        for r in range(NS + 1):
            if r != col and M[r][col] != 0:
                fac = M[r][col]
                M[r] = [M[r][c] - fac * M[col][c] for c in range(NS + 2)]
    vv = [M[i][NS + 1] for i in range(NS)]
    resp = sum(p[S[i]] * u[i] * vv[i] for i in range(NS))
    Phi = 2 * resp - (Var - E)
    dev = np.array(K, dtype=float)
    print("n=2 exact: m =", m, float(m))
    print("n=2 exact: mu =", [str(x) for x in mu])
    print("n=2 exact: Theta_2^tc =", Theta, float(Theta))
    print("n=2 exact: Phi_2 =", Phi, float(Phi), "| Phi-Theta =", Phi - Theta, float(Phi - Theta))
    print("n=2 exact: K eigenvalues (float) =", np.linalg.eigvalsh(dev), "rank =", np.linalg.matrix_rank(dev, tol=1e-12))
    print("n=2 exact: (log m_2)'' = -Phi_2/s^2 =", float(-Phi / s**2))


def n2_fourier():
    s = 0.6
    V = list(itertools.product(range(7), repeat=2))
    ix = {v: i for i, v in enumerate(V)}
    W = np.zeros((49, 49))
    for i, x in enumerate(V):
        for j, y in enumerate(V):
            dz = [dist(x[k], y[k]) for k in range(2)]
            if all(d <= 1 for d in dz):
                W[i, j] = s ** sum(dz)
    S = S20
    WS = W[np.ix_(S, S)]
    one = np.ones(len(S))
    vv = np.linalg.solve(WS, one)
    m = 1 / one.dot(vv)
    p = np.zeros(49)
    p[S] = m * vv
    f = np.zeros((49, 3))
    for i, x in enumerate(V):
        for j, y in enumerate(V):
            if W[i, j] == 0:
                continue
            a = sum(1 for k in range(2) if dist(x[k], y[k]) == 1)
            f[i, a] += p[j] * W[i, j] / m
    mu = p @ f
    # Fourier: phat(l)=sum_y p(y) omega^{-l.y}; E_kappa p = 7^{-2} sum_{l:type=kappa} phat(l) chi_l
    om = np.exp(2j * np.pi / 7)
    phat = np.zeros(49, dtype=complex)
    for j, y in enumerate(V):
        for l in V:
            phat[ix[l]] += p[j] * om ** (-sum(l[k] * y[k] for k in range(2)))
    G = {}
    H = {}
    for l in V:
        kap = tuple(sorted(dist(0, q) for q in l))
        if kap in G:
            continue
        g = np.zeros(3, dtype=complex)
        for z in V:
            dz = [dist(0, q) for q in z]
            if any(d >= 2 for d in dz):
                continue
            a = sum(1 for d in dz if d == 1)
            g[a] += W[0, ix[z]] * om ** sum(l[k] * z[k] for k in range(2))
        assert np.abs(g.imag).max() < 1e-10
        G[kap] = g.real
        ids = [i for i, ll in enumerate(V) if tuple(sorted(dist(0, q) for q in ll)) == kap]
        Hv = np.zeros(49, dtype=complex)
        for ii in ids:
            ll = V[ii]
            for j, x in enumerate(V):
                Hv[j] += phat[ii] * om ** sum(ll[k] * x[k] for k in range(2))
        Hv /= 49
        assert np.abs(Hv.imag).max() < 1e-10
        H[kap] = Hv.real
    kaps = list(G)
    Gmat = np.stack([G[k] for k in kaps], axis=1)
    Hmat = np.stack([H[k] for k in kaps], axis=1)
    nu = Hmat.T @ p
    CovH = (Hmat * p[:, None]).T @ Hmat - np.outer(nu, nu)
    Krec = Gmat @ CovH @ Gmat.T / m ** 2
    K = (f * p[:, None]).T @ f - np.outer(mu, mu)
    Frec = (Gmat @ Hmat.T).T / m
    print("n=2 Fourier: f reconstruction residual =", np.abs(Frec - f).max())
    print("n=2 Fourier: K reconstruction residual =", np.abs(Krec - K).max())
    print("n=2 Fourier: rank K =", np.linalg.matrix_rank(K, tol=1e-12), "| Cov_p(H) rank =", np.linalg.matrix_rank(CovH, tol=1e-12))


if __name__ == "__main__":
    n1_exact()
    n2_exact()
    n2_fourier()
