#!/usr/bin/env python3
"""Phase 4 (B): G_p upper bounds for the 49-vertex quotient Q_H via
block-circulant (Z7^2-Fourier) d-representations.

Q_H is a normal Cayley graph on Z7^2 with connection set S0(B) from
qh_common.py.  A block-circulant d-representation is specified by B_s in
C^{d x d} for s in S = S0 \\ {0}: B_0=I_d; B_s=0 for s not in S0.
It is unitarily equivalent to the direct sum of 49 symbols
    S_chi = I_d + sum_{s in S} chi(s) B_s,   chi=(p,q) in Z7^2,
so  G_p(Q_H) <= (1/d) sum_chi sum_j sigma_j(S_chi)^p.
"""
import json
import os
import sys
import numpy as np
from scipy.optimize import minimize

HELPER_DIR = "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase2/pod_l_lower/members/c7-l-w1/scripts"
sys.path.insert(0, HELPER_DIR)
from qh_common import B_LINES, S0  # noqa: E402

OUT = sys.argv[1] if len(sys.argv) > 1 else None
THETA_Q = 5.216754752740535
B = B_LINES[0]
S0set = S0(B)
SHIFTS = sorted(S0set - {(0, 0)})
PS = [0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 0.9]
CHARS = [(p, q) for p in range(7) for q in range(7)]
OM = np.exp(2j * np.pi / 7.0)
# character table: CHI[chi_index, shift_index] = chi(s)
CHIT = np.array([[OM ** ((p * s[0] + q * s[1]) % 7) for s in SHIFTS]
                 for (p, q) in CHARS])


def build_B(x, d):
    Bs = []
    for k in range(len(SHIFTS)):
        blk = (x[k * 2 * d * d:(k + 1) * 2 * d * d][:d * d]
               + 1j * x[k * 2 * d * d + d * d:(k + 1) * 2 * d * d]).reshape(d, d)
        Bs.append(blk)
    return Bs


def symbols(Bs, d):
    I = np.eye(d, dtype=complex)
    out = []
    for i in range(len(CHARS)):
        S = I.copy()
        coeff = CHIT[i]
        for k in range(len(SHIFTS)):
            S = S + coeff[k] * Bs[k]
        out.append(S)
    return out


def val_exact(Bs, d, p, tau=1e-11):
    tot = 0.0
    for S in symbols(Bs, d):
        s = np.linalg.svd(S, compute_uv=False)
        s = s[s > tau]
        tot += float(np.sum(s ** p))
    return tot / d


def obj_grad(x, d, p, tau=1e-11):
    Bs = build_B(x, d)
    syms = symbols(Bs, d)
    tot = 0.0
    # gradient wrt B_s : K_s = (1/d) sum_chi conj(chi(s)) G_chi
    Ks = [np.zeros((d, d), dtype=complex) for _ in SHIFTS]
    for i, S in enumerate(syms):
        U, s, Vh = np.linalg.svd(S, full_matrices=False)
        mask = s > tau
        tot += float(np.sum(s[mask] ** p))
        w = np.zeros_like(s)
        w[mask] = p * (s[mask] ** (p - 1.0))
        G = (U * w) @ Vh
        coeff_conj = np.conj(CHIT[i])
        for k in range(len(SHIFTS)):
            Ks[k] += coeff_conj[k] * G
    val = tot / d
    g = []
    for k in range(len(SHIFTS)):
        K = Ks[k] / d
        g.extend(K.real.ravel())
        g.extend(K.imag.ravel())
    return float(val), np.array(g)


def optimize(d, p, n_starts=8, seed=1, maxiter=800):
    rng = np.random.default_rng(seed)
    nv = len(SHIFTS) * 2 * d * d
    starts = [np.zeros(nv)]
    for _ in range(n_starts):
        starts.append(rng.normal(size=nv) * rng.choice([0.02, 0.1, 0.4, 1.0, 2.0]))
    best = (np.inf, None)
    for x0 in starts:
        res = minimize(lambda x: obj_grad(x, d, p), x0, jac=True, method="L-BFGS-B",
                       options=dict(maxiter=maxiter, ftol=1e-15, gtol=1e-11))
        Bs = build_B(res.x, d)
        v = val_exact(Bs, d, p)
        if v < best[0]:
            best = (v, res.x.copy())
    return float(best[0])


def main():
    print("B=", B, "|S0|=", len(S0set), "|shifts|=", len(SHIFTS), "theta_Q=", THETA_Q)
    res = {}
    for d in [1, 2, 3]:
        res[f"d{d}"] = {}
        ps = PS if d <= 2 else [0.02, 0.1, 0.2, 0.3, 0.5]
        for p in ps:
            v = optimize(d, p, n_starts=8 if d <= 2 else 4,
                         seed=50 * d + int(1000 * p), maxiter=800 if d <= 2 else 400)
            res[f"d{d}"][str(p)] = v
            print(f"Q_H block-circulant d={d} p={p}: G_p <= {v:.6f} "
                  f"(theta_Q={THETA_Q:.6f}; below={v < THETA_Q})", flush=True)
    if OUT:
        with open(OUT, "w") as f:
            json.dump(res, f, indent=1)
    print("DONE")


if __name__ == "__main__":
    main()
