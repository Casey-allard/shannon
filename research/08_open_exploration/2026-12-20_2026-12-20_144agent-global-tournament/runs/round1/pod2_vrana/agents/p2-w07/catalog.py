#!/usr/bin/env python3
"""Catalog of classical spectral / inertia upper-bound formulas on alpha(G).

All formulas are defined from the adjacency spectrum alone (plus the complement
spectrum where stated).  `regular_only` marks formulas whose validity proof
uses constancy of the row sums (all nine gate graphs are regular).
"""
from __future__ import annotations
import math
import numpy as np

TOL = 1e-8
SQRT5 = math.sqrt(5.0)
V7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
V7C = 7.0 / V7

def ev(A):
    return np.linalg.eigvalsh(np.asarray(A, dtype=float))

def counts(e):
    npos = int(np.sum(e > TOL)); nneg = int(np.sum(e < -TOL)); n0 = len(e) - npos - nneg
    return npos, nneg, n0

def mults(e):
    out = []
    for v in sorted(float(x) for x in e):
        if out and abs(v - out[-1][0]) < 1e-7:
            m = out[-1][1] + 1
            out[-1][0] = (out[-1][0] * (m - 1) + v) / m
            out[-1][1] = m
        else:
            out.append([v, 1])
    return [(float(v), m) for v, m in out]

def hoffman_from_ev(e, n):
    e = np.asarray(e, dtype=float)
    d = float(e[-1]); lmin = float(e[0])
    if abs(d - lmin) < 1e-12:
        return float(n)  # edgeless convention alpha=n
    return n * (-lmin) / (d - lmin)

def inertia_from_ev(e):
    npos, nneg, n0 = counts(e)
    return float(n0 + min(npos, nneg))

def estrada(e):
    return float(np.sum(np.exp(np.asarray(e, dtype=float))))

def _quad_rank(e, ec, n):
    ms = sorted([m for v, m in mults(e) if abs(v) > 1e-7], reverse=True)
    if len(ms) >= 2: return float(n - ms[0] - ms[1])
    if len(ms) == 1: return float(n - ms[0])
    return float(n)

def _cubic_rank(e, ec, n):
    ms = sorted([m for v, m in mults(e) if abs(v) > 1e-7], reverse=True)
    return float(n - sum(ms[:3]))

def _pooled(e, ec, n):
    lo = min(float(e[0]), float(ec[0])); hi = max(float(e[-1]), float(ec[-1]))
    if hi - lo < 1e-12: return float(n)
    return 2.0 * n * (-lo) / (hi - lo)

def _mult_nonzero(e, ec, n):
    ms = [m for v, m in mults(e) if abs(v) > 1e-7]
    return float(n - max(ms)) if ms else float(n)

# name -> dict(fn, desc, regular_only)
F = {}
def add(name, fn, desc, regular_only=False):
    F[name] = {"fn": fn, "desc": desc, "regular_only": regular_only}

# ---- Hoffman ratio and complement ----
add("hoffman", lambda e, ec, n: hoffman_from_ev(e, n),
    "Hoffman ratio bound n(-lmin)/(lmax-lmin) of A(G); edgeless graph -> n", True)
add("hoffman_complement", lambda e, ec, n: hoffman_from_ev(ec, n),
    "Hoffman ratio bound evaluated on the complement graph Gbar", True)

# ---- Cvetkovic inertia and variants ----
add("inertia", lambda e, ec, n: inertia_from_ev(e),
    "Cvetkovic inertia bound n0 + min(n+,n-) of A(G)")
add("inertia_complement", lambda e, ec, n: inertia_from_ev(ec),
    "Cvetkovic inertia bound n0 + min(n+,n-) of A(Gbar)")
for c in (0.25, 0.5, 1.0, 1.5, 2.0, -0.5, -1.0):
    add(f"inertia_shift_{c:g}", (lambda c: lambda e, ec, n: inertia_from_ev(np.asarray(e)+c))(c),
        f"Cvetkovic inertia bound of shifted matrix A(G)+{c:g} I")
add("inertia_Q", lambda e, ec, n: inertia_from_ev(np.asarray(e) + float(e[-1])),
    "inertia bound on signless Laplacian Q = D + A (eigenvalues d + lambda_i)", True)
add("inertia_L", lambda e, ec, n: inertia_from_ev(float(e[-1]) - np.asarray(e)),
    "inertia bound on Laplacian L = D - A (eigenvalues d - lambda_i)", True)
add("inertia_A_plus_J", lambda e, ec, n: inertia_from_ev(np.concatenate(([e[-1] + n], e[1:]))),
    "inertia bound on A + J (regular; eigenvalues d+n once, other lambda_i unchanged)", True)
add("inertia_seidel", lambda e, ec, n: inertia_from_ev(np.concatenate(([n - 1 - 2*e[-1]], -1 - 2*np.asarray(e[1:])))),
    "inertia bound on Seidel matrix S = J - I - 2A (regular)", True)

# ---- graph energy ----
add("energy", lambda e, ec, n: float(np.sum(np.abs(e))), "graph energy E(G)=sum |lambda_i|")
add("energy_n_minus_half", lambda e, ec, n: n - 0.5*float(np.sum(np.abs(e))),
    "n - E/2 (this is an alpha LOWER bound direction, included as upper-bound candidate)")
add("energy_half_n_plus", lambda e, ec, n: 0.5*(n + float(np.sum(np.abs(e)))), "(n+E)/2")
add("energy_half", lambda e, ec, n: 0.5*float(np.sum(np.abs(e))), "E/2")
add("energy_over_n", lambda e, ec, n: float(np.sum(np.abs(e)))/n, "E/n")

# ---- Estrada index ----
add("estrada", lambda e, ec, n: estrada(e), "Estrada index EE(G)=sum exp(lambda_i)")
add("log_estrada", lambda e, ec, n: math.log(estrada(e)), "log EE(G)")
add("estrada_minus_n_plus_1", lambda e, ec, n: estrada(e) - n + 1, "EE(G) - n + 1")
add("estrada_over_n", lambda e, ec, n: estrada(e)/n, "EE(G)/n")

# ---- spectral radius ----
add("spectral_radius", lambda e, ec, n: float(e[-1]), "spectral radius rho(G)=lambda_max")
add("n_minus_rho", lambda e, ec, n: n - float(e[-1]), "n - rho(G) (valid for regular G)", True)
add("n_minus_rho_comp", lambda e, ec, n: n - float(ec[-1]), "n - rho(Gbar) = d+1 for regular G", True)
add("degree_plus_one", lambda e, ec, n: float(e[-1]) + 1.0, "lambda_max + 1 (= d+1 for regular G)", True)
add("deg_plus1_repair_nullity", lambda e, ec, n: max(float(e[-1]) + 1.0, float(counts(e)[2])),
    "max(lambda_max+1, n0): ad hoc repair of d+1 adding nullity so Kbar_m gets m")

# ---- eigenvalue multiplicity / rank bounds ----
add("mult_all", lambda e, ec, n: n - max(m for _, m in mults(e)), "n - max eigenvalue multiplicity (including zero)")
add("mult_nonzero", _mult_nonzero, "n - max multiplicity among nonzero eigenvalues")
add("mult_lmax", lambda e, ec, n: n - mults(e)[-1][1], "n - multiplicity of lambda_max")
add("mult_lmin", lambda e, ec, n: n - mults(e)[0][1], "n - multiplicity of lambda_min")
add("npos_plus_n0", lambda e, ec, n: float(counts(e)[0] + counts(e)[2]), "n_+ + n_0 (one-sided inertia / interlacing bound)")
add("nneg_plus_n0", lambda e, ec, n: float(counts(e)[1] + counts(e)[2]), "n_- + n_0 (one-sided inertia / interlacing bound)")
add("npos", lambda e, ec, n: float(counts(e)[0]), "number of positive eigenvalues")
add("nneg", lambda e, ec, n: float(counts(e)[1]), "number of negative eigenvalues")
add("rank", lambda e, ec, n: float(n - counts(e)[2]), "rank of A(G)")
add("n0", lambda e, ec, n: float(counts(e)[2]), "nullity n0 of A(G)")

# ---- mixed / asymmetric modifications (spectra of G and Gbar) ----
add("max_hoffman_inertia", lambda e, ec, n: max(hoffman_from_ev(e, n), inertia_from_ev(e)), "max(H(G), I(G))")
add("min_hoffman_inertia", lambda e, ec, n: min(hoffman_from_ev(e, n), inertia_from_ev(e)), "min(H(G), I(G))")
add("max_hoffmanC_inertia", lambda e, ec, n: max(hoffman_from_ev(ec, n), inertia_from_ev(e)),
    "max(H(Gbar), I(G)): validity inherited from I(G), Hoffman-on-complement raises C5 to sqrt5")
add("avg_hoffman_comp", lambda e, ec, n: 0.5*(hoffman_from_ev(e, n) + hoffman_from_ev(ec, n)), "(H(G)+H(Gbar))/2")
add("geom_hoffman_comp", lambda e, ec, n: math.sqrt(max(0.0, hoffman_from_ev(e, n) * hoffman_from_ev(ec, n))), "sqrt(H(G) H(Gbar))")
add("min_hoffman_both", lambda e, ec, n: min(hoffman_from_ev(e, n), hoffman_from_ev(ec, n)), "min(H(G), H(Gbar))")
add("max_hoffman_both", lambda e, ec, n: max(hoffman_from_ev(e, n), hoffman_from_ev(ec, n)), "max(H(G), H(Gbar))")
add("pooled_spectral_ratio", _pooled,
    "Hoffman ratio on the pooled spectra of G and Gbar: 2n(-min(lmin(G),lmin(Gbar)))/(max(lmax(G),lmax(Gbar))-min(lmin))")
add("quad_rank_parabola", _quad_rank,
    "n - (two largest nonzero eigenvalue multiplicities): quadratic-polynomial rank ('spectral parabola') bound")
add("cubic_rank_parabola", _cubic_rank,
    "n - (three largest nonzero eigenvalue multiplicities): cubic-polynomial rank bound")

def strong_product_spectrum(e1, e2):
    a = 1.0 + np.asarray(e1, dtype=float)
    b = 1.0 + np.asarray(e2, dtype=float)
    return np.sort(np.outer(a, b).ravel() - 1.0)
