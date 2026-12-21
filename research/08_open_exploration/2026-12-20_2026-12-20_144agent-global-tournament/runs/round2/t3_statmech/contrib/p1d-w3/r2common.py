#!/usr/bin/env python3
"""Round-2 T-3 shared data + signed-cancellation functional evaluators (14 v7 gate graphs)."""
from __future__ import annotations

import math
import numpy as np

KEYS = ("Kbar_2", "Kbar_3", "Kbar_4", "P3", "C4", "P6", "C9", "Pet",
        "C5", "C7", "Cbar7", "C5_sq", "C7_sq", "C7_x_Cbar7")

# exact independence polynomials (low-to-high), used by hard-core / complex fugacity functionals
POLYS = {
    "Kbar_2": [1, 2, 1], "Kbar_3": [1, 3, 3, 1], "Kbar_4": [1, 4, 6, 4, 1],
    "P3": [1, 3, 1], "C4": [1, 4, 2], "P6": [1, 6, 10, 4],
    "C9": [1, 9, 27, 30, 9], "Pet": [1, 10, 30, 30, 5],
    "C5": [1, 5, 5], "C7": [1, 7, 14, 7], "Cbar7": [1, 7, 7],
    "C5_sq": [1, 25, 200, 600, 575, 10],
    "C7_sq": [1, 49, 980, 10388, 63553, 229908, 486668, 576856, 346381, 81095, 980],
    "C7_x_Cbar7": [1, 49, 833, 6027, 19257, 25823, 11515, 14],
}

NV = {"Kbar_2": 2, "Kbar_3": 3, "Kbar_4": 4, "P3": 3, "C4": 4, "P6": 6, "C9": 9, "Pet": 10,
      "C5": 5, "C7": 7, "Cbar7": 7, "C5_sq": 25, "C7_sq": 49, "C7_x_Cbar7": 49}
EDGES = {"Kbar_2": 0, "Kbar_3": 0, "Kbar_4": 0, "P3": 2, "C4": 4, "P6": 5, "C9": 9, "Pet": 15,
         "C5": 5, "C7": 7, "Cbar7": 14, "C5_sq": 100, "C7_sq": 196, "C7_x_Cbar7": 343}


def _cycle(n):
    return np.array([[1 if (i - j) % n in (1, n - 1) else 0 for j in range(n)] for i in range(n)], dtype=float)


def _path(n):
    return np.array([[1 if abs(i - j) == 1 else 0 for j in range(n)] for i in range(n)], dtype=float)


def _petersen():
    A = np.zeros((10, 10))
    for i in range(5):
        A[i, (i + 1) % 5] = A[(i + 1) % 5, i] = 1
        A[i, i + 5] = A[i + 5, i] = 1
        a, b = 5 + i, 5 + ((i + 2) % 5)
        A[a, b] = A[b, a] = 1
    return A


def _adj(name):
    if name.startswith("Kbar_"):
        m = int(name.split("_")[1])
        return np.zeros((m, m))
    base = {"P3": _path(3), "P6": _path(6), "C4": _cycle(4), "C5": _cycle(5),
            "C7": _cycle(7), "C9": _cycle(9), "Pet": _petersen()}
    if name == "Cbar7":
        return 1.0 - np.eye(7) - _cycle(7)
    if name == "C5_sq":
        A = _cycle(5)
        return np.kron(A + np.eye(5), A + np.eye(5)) - np.eye(25)
    if name == "C7_sq":
        A = _cycle(7)
        return np.kron(A + np.eye(7), A + np.eye(7)) - np.eye(49)
    if name == "C7_x_Cbar7":
        A = _cycle(7)
        B = 1.0 - np.eye(7) - A
        return np.kron(A + np.eye(7), B + np.eye(7)) - np.eye(49)
    return base[name]


ADJ = {k: _adj(k) for k in KEYS}
SPECTRA = {k: [float(x) for x in np.linalg.eigvalsh(ADJ[k])] for k in KEYS}
DEGREES = {k: [int(round(v)) for v in np.sum(ADJ[k], axis=1)] for k in KEYS}

# ---- independence-polynomial based signed functionals ----
def ind_val(poly, z):
    out = 0j
    for c in reversed(poly):
        out = out * z + c
    return out


def hardcore_complex(k, z):
    """phi(G)=ln|I_G(z)|/ln|1+z| for complex fugacity z (z=-t is negative real fugacity)."""
    val = ind_val(POLYS[k], z)
    return math.log(abs(val)) / math.log(abs(1.0 + z))


def hardcore_complex_signed(k, r, theta):
    z = r * complex(math.cos(theta), math.sin(theta))
    return hardcore_complex(k, z)


# ---- spectral determinant (fermionic Gaussian) functionals ----
def det_mass(k, s, x):
    """phi=ln|det(xI - s A_G)|/ln x = sum_i ln|x - s lambda_i| / ln x; Kbar_m -> m."""
    prod = 1.0
    for lam in SPECTRA[k]:
        prod *= (x - s * lam)
    return math.log(abs(prod)) / math.log(x)


def ihara_det(k, t, u):
    """phi=ln|det(I - uA + u^2(D - tI))|/ln|1-u^2 t|; Kbar_m -> m."""
    d = DEGREES[k]
    n = len(d)
    denom = math.log(abs(1.0 - u * u * t))
    if all(v == d[0] for v in d):
        logabsdet = 0.0
        for lam in SPECTRA[k]:
            logabsdet += math.log(abs(1.0 + u * u * (d[0] - t) - u * lam))
        return logabsdet / denom
    M = np.eye(n) - u * ADJ[k] + u * u * np.diag(np.array(d, dtype=float) - t)
    sign, logabsdet = np.linalg.slogdet(M)
    return logabsdet / denom


def vertex_det(k, s, alpha):
    """phi=|V| + alpha ln|det(I + s A_G)|; Kbar_m -> m."""
    prod = 1.0
    for lam in SPECTRA[k]:
        prod *= (1.0 + s * lam)
    return NV[k] + alpha * math.log(abs(prod))


def quadratic_det(k, a, b, c):
    """phi=sum_i ln|a + b lambda_i + c lambda_i^2| / ln|a|; Kbar_m -> m (a>0, a!=1)."""
    tot = 0.0
    for lam in SPECTRA[k]:
        tot += math.log(abs(a + b * lam + c * lam * lam))
    return tot / math.log(abs(a))


def pfaffian_logabs(k, s):
    """log|Pf| of the 2n x 2n duplicated monomer-dimer gadget:
    dimer pairs (v0,v1) weight 1, each edge u<v gives (u0,v0) and (u1,v1) weight s.
    For Kbar_m, Pf=1."""
    A = ADJ[k]
    n = A.shape[0]
    if n == 0:
        return 0.0
    S = np.zeros((2 * n, 2 * n))
    for v in range(n):
        S[2 * v, 2 * v + 1] = 1.0
    for u in range(n):
        for v in range(u + 1, n):
            if A[u, v]:
                S[2 * u, 2 * v] = s
                S[2 * u + 1, 2 * v + 1] = s
    S = S - S.T
    sign, logdet = np.linalg.slogdet(S)
    if sign == 0:
        return float("-inf")
    return 0.5 * logdet


# ---- matching polynomial / monomer-dimer ----
def matching_poly_log(k, x, md_module):
    """phi=ln|mu_G(x)|/ln x = |V| + ln|M_G(-1/x^2)|/ln x; Kbar_m -> m."""
    z = -1.0 / (x * x)
    if k in ("C5_sq", "C7_sq", "C7_x_Cbar7"):
        m = md_module.md_product(k, z)
    else:
        m = md_module.md_direct(ADJ[k], z)
    mu = (x ** NV[k]) * m
    return math.log(abs(mu)) / math.log(x)


def signed_monomer_dimer(k, z, beta, md_module):
    """phi=|V| + beta ln|M_G(z)|; Kbar_m -> m."""
    if k in ("C5_sq", "C7_sq", "C7_x_Cbar7"):
        m = md_module.md_product(k, z)
    else:
        m = md_module.md_direct(ADJ[k], z)
    return NV[k] + beta * math.log(abs(m))
