#!/usr/bin/env python3
"""Analytic second-variation bound at the uniform point beta_i^u = X = rho/49
(with rho fixed), plus Fourier-mode and finite-difference verification.

Let delta_i^u be Hermitian with sum_u delta_i^u = 0 for every message i
(fixed-rho/equal-sum tangent).  The quadratic Taylor coefficient of
F(beta) = sum_{i<j} sum_{u,v} M_uv ||beta_i^u beta_j^v||_F^2 at beta=X is

  Q(delta) = 90 sum_{i,u} Tr(delta_i^u^2 X^2)
             + 1/2 sum_{i!=j} sum_{u,v} M_uv Tr(L_i^u L_j^v),
  L_i^u = X delta_i^u + delta_i^u X.

The Hessian (second derivative) is 2 Q.  We prove the lower bound

  Q(delta) >= C * sum_{i,u} Tr(delta_i^u^2 X^2),
  C = 90 - 2*max(mu_max, -10*mu_min) = 90 - 2*max(9, 10*2.405814) = 41.884,

using:
  * M is symmetric with eigenvalues mu in [mu_min, mu_max] = [-2.405814, 9];
  * in the X-eigenbasis (X=diag(lambda)), Tr(L_D^2)=sum_ab (lambda_a+lambda_b)^2 |D_ab|^2
    <= 2 sum_ab (lambda_a^2+lambda_b^2)|D_ab|^2 = 4 Tr(D^2 X^2);
  * for each Fourier site mode k, bracket_k = ||sum_i L_i||_F^2 - sum_i||L_i||_F^2
    lies in [-A_k, 10 A_k], A_k = sum_i Tr(L_i^2);
  * hence term3 >= 1/2 * (-max(9,10|mu_min|)) * sum_k A_k
                 >= -2*max(9,10|mu_min|) * sum_{i,u} Tr(delta_i^u^2 X^2).
The bound is saturated by the explicit Fourier/site/message direction
delta_i^u = f_k(u) (1/sqrt(11)) X, where k is a mu_min mode.
Therefore the uniform point is a strict local minimum in every fixed-rho
non-uniform direction."""
from __future__ import annotations

import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import qdl as Q
import optlib as O


def quadratic_form(X, delta):
    X = Q.herm(X)
    X2 = X @ X
    term1 = 0.0
    for i in range(delta.shape[0]):
        for u in range(delta.shape[1]):
            D = delta[i, u]
            term1 += float(np.einsum("ab,ba->", D @ D, X2).real)
    term1 *= 90.0
    L = Q.herm(X[None, None] @ delta + delta @ X[None, None])
    m, nv, r, _ = L.shape
    flat = L.reshape(m * nv, -1)
    G = (flat @ flat.conj().T).real  # G[(i,u),(j,v)] = Tr(L_i^u L_j^v)
    term3a = 0.0
    term3b = 0.0
    for u in range(nv):
        for v in range(nv):
            if Q.M[u, v] > 0:
                idxu = np.arange(m) * nv + u
                idxv = np.arange(m) * nv + v
                sub = G[np.ix_(idxu, idxv)]
                term3a += float(sub.sum())
                term3b += float(np.trace(sub))
    term3 = 0.5 * (term3a - term3b)
    return {"term1": term1, "term3": term3, "Q_coefficient_of_t2": term1 + term3}


def fd_second(X, delta, t=2e-3):
    """Second derivative d^2F/dt^2 at X+t*delta; equals 2*Q for unit delta."""
    B0 = np.broadcast_to(X, delta.shape).copy()
    Fp, _, _ = O.cross_eval_grad(B0 + t * delta)
    Fm, _, _ = O.cross_eval_grad(B0 - t * delta)
    F0, _, _ = O.cross_eval_grad(B0)
    dF = (Fp - Fm) / (2 * t)
    d2F = (Fp - 2 * F0 + Fm) / t ** 2
    return {"Fp": Fp, "Fm": Fm, "F0": F0, "first_derivative": dF,
            "second_derivative": d2F}


def main():
    t0 = time.time()
    rho, b = Q.load_npz(os.path.join(Q.PRIOR, "agents/lq-p4l-w06/outputs/arrays/polished_d6.npz"))
    rho = Q.herm(rho)
    B = Q.herm(b)
    X = rho / 49.0
    m, nv, r, _ = B.shape
    out = {"agent": "qd-p2-w05", "point": "polished_d6 = uniform rho/49", "r": int(r)}

    # M eigenvalues
    mu = np.linalg.eigvalsh(Q.M)
    # analytic spectrum of M = A1 kron A1 with A1 eig 1+2cos(2 pi k/7)
    A1 = np.array([1.0 + 2.0 * np.cos(2 * np.pi * k / 7.0) for k in range(7)])
    mu_prod = np.array([a * c for a in A1 for c in A1])
    mu_min = float(mu_prod.min())
    mu_max = float(mu_prod.max())
    out["M_spectrum"] = {
        "numeric_min": float(mu.min()), "numeric_max": float(mu.max()),
        "analytic_eigs_prod_min": mu_min, "analytic_eigs_prod_max": mu_max,
        "A1_eigs": [float(x) for x in A1],
    }
    C_bound = 90.0 - 2.0 * max(mu_max, 10.0 * abs(mu_min))
    out["analytic_bound"] = {
        "C": float(C_bound),
        "formula": "Q(delta) >= C * sum_{i,u} Tr(delta_i^u^2 X^2), C=90-2*max(mu_max,10*|mu_min|)",
        "mu_min": mu_min, "mu_max": mu_max,
        "ratio_C_over_90": float(C_bound / 90.0),
        "note": "rigorous for every Hermitian delta with sum_u delta_i^u=0; strict positive since C=41.884>0.",
    }

    # explicit saturating direction: Fourier mode of M with mu_min
    w, U = np.linalg.eigh(Q.M)
    kmodes = np.argsort(w)
    kmin = int(kmodes[0])
    assert abs(w[kmin] - mu_min) < 1e-10, (w[kmin], mu_min)
    f = U[:, kmin].reshape(nv)  # orthonormal, sum_u f(u)=0 automatically (mode != constant)
    c = np.ones(m) / np.sqrt(m)
    delta = np.einsum("i,u,ab->iuab", c, f, X)
    qf = quadratic_form(X, delta)
    trD2X2 = sum(float(np.einsum("ab,ba->", (delta[i, u] @ delta[i, u]), X @ X).real)
                 for i in range(m) for u in range(nv))
    fd = fd_second(X, delta)
    out["saturating_direction"] = {
        "description": "delta_i^u = f_k(u) c_i X, f_k=mu_min Fourier mode, c_i=1/sqrt(11)",
        "mu_k": float(w[kmin]), "f_norm": float(np.linalg.norm(f)),
        "sum_f": float(f.sum()),
        "Q": qf, "sum_Tr_delta2X2": trD2X2,
        "Q_over_sum_Tr": float(qf["Q_coefficient_of_t2"] / trD2X2),
        "fd": fd,
        "fd_second_derivative_over_2Q": float(fd["second_derivative"] / (2 * qf["Q_coefficient_of_t2"])),
        "first_derivative_should_be_0": fd["first_derivative"],
        "matches_bound_C": float(abs(qf["Q_coefficient_of_t2"] / trD2X2 - C_bound)),
    }

    # Fourier-mode Monte Carlo: random Hermitian D_i,k per site mode, constraint exact
    rng = np.random.default_rng(20261221)
    Vs = U  # site Fourier basis
    trials = []
    for trial in range(12):
        D = rng.normal(size=(m, nv, r, r)) + 1j * rng.normal(size=(m, nv, r, r))
        D = 0.5 * (D + D.conj().swapaxes(-1, -2))
        # D already in site-Fourier coefficient basis; delta_i^u = sum_k U[u,k] D[i,k]
        delta = np.einsum("uk,ikab->iuab", Vs, D)
        # project out constant site mode to enforce sum_u delta=0 (U[:,0] constant)
        delta = delta - delta.mean(axis=1, keepdims=True)
        qf = quadratic_form(X, delta)
        trv = sum(float(np.einsum("ab,ba->", (delta[i, u] @ delta[i, u]), X @ X).real)
                  for i in range(m) for u in range(nv))
        trials.append({"trial": trial, "Q": qf["Q_coefficient_of_t2"],
                       "sum_Tr_delta2X2": trv,
                       "ratio_Q_over_sum_Tr": float(qf["Q_coefficient_of_t2"] / trv),
                       "term3_over_term1": float(qf["term3"] / qf["term1"])})
        if trial == 0:
            fd = fd_second(X, delta, t=1e-2)
            trials[-1]["fd_second_deriv"] = fd["second_derivative"]
            trials[-1]["fd_rel_err_vs_2Q"] = float(abs(fd["second_derivative"] - 2 * qf["Q_coefficient_of_t2"]) /
                                                   abs(2 * qf["Q_coefficient_of_t2"]))
            trials[-1]["fd_first_deriv"] = fd["first_derivative"]
    ratios = np.array([x["ratio_Q_over_sum_Tr"] for x in trials])
    out["fourier_monte_carlo"] = {
        "n_trials": len(trials), "trials": trials,
        "min_ratio": float(ratios.min()), "max_ratio": float(ratios.max()),
        "bound_C": float(C_bound), "all_above_bound": bool((ratios >= C_bound - 1e-12).all()),
    }
    # previous random-direction probe (from hessian_probe.json): all Q>0
    hp = os.path.join(Q.OUTPUTS, "hessian_probe.json")
    if os.path.exists(hp):
        with open(hp) as fh:
            h = json.load(fh)
        qs = np.array([x["Q_analytic"] for x in h["random_directions"]])
        out["hessian_probe_reference"] = {"n": int(len(qs)), "min_Q": float(qs.min()),
                                           "max_Q": float(qs.max()),
                                           "all_positive": bool((qs > 0).all()),
                                           "note": "Q in hessian_probe.json is the t^2 Taylor coefficient; FD second derivative = 2Q (relerr 0.503 vs d2F)."}
    out["seconds"] = round(time.time() - t0, 2)
    Q.write_json("hessian_bound.json", out)
    print("mu_min", mu_min, "mu_max", mu_max, "C", C_bound)
    print("saturating direction:", out["saturating_direction"]["Q_over_sum_Tr"],
          "fd ratio", out["saturating_direction"]["fd_second_derivative_over_2Q"],
          "lin", out["saturating_direction"]["first_derivative_should_be_0"])
    print("Fourier MC min/max ratio", ratios.min(), ratios.max(), "all>=C", out["fourier_monte_carlo"]["all_above_bound"])
    print("wrote", os.path.join(Q.OUTPUTS, "hessian_bound.json"), "in", out["seconds"], "s")


if __name__ == "__main__":
    main()
