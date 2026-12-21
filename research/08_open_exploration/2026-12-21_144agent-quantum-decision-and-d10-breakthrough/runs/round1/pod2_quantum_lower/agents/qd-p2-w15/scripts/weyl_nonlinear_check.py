#!/usr/bin/env python3
"""Direct nonlinear feasibility check for the d=7 Weyl-covariant ansatz,
seeded by the least-violating solution of the reduced level-1 Shor LP
(covariance sampling) and by random PSD controls.

This is a numerical local search only; it produces no witness claim.
Residual metric used: max over i!=j, Delta in N0 of
|| B_i U_Delta B_j U_Delta^* ||_F, plus PSD/trace defects.
"""
from __future__ import annotations

import json
import os
import sys
import warnings

import numpy as np
import cvxpy as cp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import lib_c7sq as L  # noqa: E402
import weyl_shor_sdp as WS  # noqa: E402

OUT = os.path.join(os.path.dirname(HERE), "outputs")
NEIGH0 = L.NEIGH0
Delta_list = [(a, b) for a in range(7) for b in range(7)]
didx = {d: k for k, d in enumerate(Delta_list)}
U = L.WEYL


def solve_margin(w, m=11):
    n_irr = w.shape[0]
    mu = cp.Variable(n_irr)
    nu = cp.Variable(n_irr)
    t = cp.Variable()
    m0sq = 1.0 / 16807.0
    cons = [t >= 0]
    cons += [mu[0] - m0sq <= t, m0sq - mu[0] <= t,
             nu[0] - m0sq <= t, m0sq - nu[0] <= t]
    for k in range(49):
        q = sum(w[r, k] * nu[r] for r in range(n_irr))
        p = sum(w[r, k] * mu[r] for r in range(n_irr))
        cons += [q >= -t, q <= 1.0 / 343.0 + t, p >= -t, p <= 1.0 / 343.0 + t]
    for d in NEIGH0:
        k = didx[d]
        z = sum(w[r, k] * nu[r] for r in range(n_irr))
        cons += [z <= t, z >= -t]
    p0 = sum(w[r, didx[(0, 0)]] * mu[r] for r in range(n_irr))
    cons += [p0 >= 1.0 / 16807.0 - t, p0 <= 1.0 / 2401.0 + t]
    for r in range(1, n_irr):
        cons += [mu[r] - nu[r] >= -t, mu[r] + (m - 1) * nu[r] >= -t]
    prob = cp.Problem(cp.Minimize(t), cons)
    with warnings.catch_warnings(record=True) as wl:
        warnings.simplefilter("always")
        v = prob.solve(solver=cp.CLARABEL)
    return np.asarray(mu.value).ravel(), np.asarray(nu.value).ravel(), float(v), str(prob.status)


def residual(B):
    """B: (11,7,7) Hermitian seeds. Returns residual diagnostics."""
    m = B.shape[0]
    cross = 0.0
    grad_terms = 0.0
    for i in range(m):
        for j in range(i + 1, m):
            for d in NEIGH0:
                Ud = U[d]
                M = B[i] @ Ud @ B[j] @ Ud.conj().T
                cross = max(cross, float(np.linalg.norm(M)))
    tr_err = max(abs(np.trace(B[i]).real - 1.0 / 49.0) for i in range(m))
    min_eig = min(float(np.linalg.eigvalsh(0.5 * (B[i] + B[i].conj().T))[0]) for i in range(m))
    return {"cross_fro_max": cross, "trace_err": float(tr_err),
            "min_eig": float(min_eig),
            "residual_metric": max(cross, abs(min_eig), tr_err)}


def objective_and_grad(B):
    m, d = B.shape[0], B.shape[1]
    # S_j = sum_Delta U_Delta B_j^2 U_Delta^dagger
    S = []
    for j in range(m):
        Sj = np.zeros((d, d), dtype=complex)
        B2 = B[j] @ B[j]
        for dd in NEIGH0:
            Ud = U[dd]
            Sj += Ud @ B2 @ Ud.conj().T
        S.append(Sj)
    Stot = sum(S)
    grad = np.zeros_like(B)
    obj = 0.0
    for i in range(m):
        Si = Stot - S[i]
        gi = Si @ B[i] + B[i] @ Si
        grad[i] = 0.5 * (gi + gi.conj().T)
    # objective = sum_{i!=j,Delta} ||B_i U_Delta B_j U_Delta^*||_F^2
    for i in range(m):
        obj += float(np.einsum("ab,bc,ca->", B[i], Stot - S[i], B[i]).real)
    return obj, grad


def project(B):
    out = np.zeros_like(B)
    for i in range(B.shape[0]):
        H = 0.5 * (B[i] + B[i].conj().T)
        vals, vecs = np.linalg.eigh(H)
        vals = np.maximum(vals, 0.0)
        if vals.sum() <= 0:
            vals = np.ones_like(vals) / 7.0
        vals = vals * ((1.0 / 49.0) / vals.sum())
        out[i] = (vecs * vals) @ vecs.conj().T
        out[i] = 0.5 * (out[i] + out[i].conj().T)
    return out


def run_pg(B0, steps=250, lr0=0.02, tag=""):
    B = project(B0.copy())
    r0 = residual(B)
    F, G = objective_and_grad(B)
    best = (r0["residual_metric"], B.copy(), r0, F)
    lr = lr0
    history = []
    for it in range(steps):
        # backtracking line search on F
        accepted = False
        for _ in range(12):
            Bn = project(B - lr * G)
            Fn, Gn = objective_and_grad(Bn)
            if Fn <= F * (1.0 + 1e-12) or Fn < F:
                B, F, G = Bn, Fn, Gn
                accepted = True
                break
            lr *= 0.5
        if not accepted:
            break
        if it % 5 == 0:
            rn = residual(B)
            if rn["residual_metric"] < best[0]:
                best = (rn["residual_metric"], B.copy(), rn, F)
        lr = min(lr * 1.05, 0.5)
    rr = residual(B)
    if rr["residual_metric"] < best[0]:
        best = (rr["residual_metric"], B.copy(), rr, F)
    return {"tag": tag, "steps": steps, "init_residual": r0,
            "final_residual": rr, "best_residual_metric": best[0],
            "best_residual": best[2], "final_F": float(F)}


def sample_from_moment(mu, nu, E, group, rng, scale=1.0):
    m = 11
    # clip each irrep's 11x11 message covariance to PSD
    Z = np.zeros((m, 49))
    for rho, gr in enumerate(group):
        d = gr["dim"]
        mem = gr["members"]
        if rho == 0:
            Z[:, mem[0]] = 1.0 / (49.0 * np.sqrt(7.0))
            continue
        # eigenvalues: mu-nu (mult 10) along sum-zero, mu+10nu along all-ones
        lam_st = max(mu[rho] - nu[rho], 0.0)
        lam_tr = max(mu[rho] + (m - 1) * nu[rho], 0.0)
        # covariance matrix C = lam_st*(I-J/m)+lam_tr*(J/m)
        # sample 11 real coords with covariance C per basis coordinate
        for al in mem:
            z = rng.normal(size=m)
            zc = z - z.mean()
            zc = zc / max(np.linalg.norm(zc), 1e-300)
            # random Gaussian with covariance lam_st*(I-J/m): use centered normal
            g = rng.normal(size=m)
            gc = (g - g.mean()) * np.sqrt(lam_st)
            tr = rng.normal() * np.sqrt(lam_tr / m)
            Z[:, al] = (gc + tr) * scale
    # assemble Hermitian seeds
    B = np.zeros((m, 7, 7), dtype=complex)
    for i in range(m):
        Bi = np.zeros((7, 7), dtype=complex)
        for al in range(49):
            Bi += Z[i, al] * E[al]
        B[i] = 0.5 * (Bi + Bi.conj().T)
    return B


def random_seed(rng):
    m = 11
    B = np.zeros((m, 7, 7), dtype=complex)
    for i in range(m):
        X = rng.normal(size=(7, 7)) + 1j * rng.normal(size=(7, 7))
        H = X @ X.conj().T
        H = H / np.trace(H).real * (1.0 / 49.0)
        B[i] = 0.5 * (H + H.conj().T)
    return B


def main():
    with open(os.path.join(OUT, "weyl_shor_sdp.json")) as f:
        d = json.load(f)
    w = np.array(d["weights_w_rho_Delta"])
    mu, nu, tstar, st = solve_margin(w)
    E, group = WS.build_basis()
    print("margin LP t*=%.3e status=%s" % (tstar, st), flush=True)
    rng = np.random.default_rng(20261221)
    results = []
    # SDP/LP-moment-seeded roundings
    for k in range(8):
        B0 = sample_from_moment(mu, nu, E, group, rng)
        B0p = project(B0)
        r = run_pg(B0p, steps=200, lr0=0.05, tag="lp_moment_seed_%d" % k)
        results.append(r)
        print(r["tag"], "init", r["init_residual"]["residual_metric"],
              "final", r["final_residual"]["residual_metric"],
              "best", r["best_residual_metric"], flush=True)
    # random PSD controls
    for k in range(4):
        B0 = random_seed(rng)
        r = run_pg(B0, steps=200, lr0=0.05, tag="random_seed_%d" % k)
        results.append(r)
        print(r["tag"], "init", r["init_residual"]["residual_metric"],
              "final", r["final_residual"]["residual_metric"],
              "best", r["best_residual_metric"], flush=True)
    out = {"ansatz": "d=7 Weyl-covariant, m=11, arbitrary Hermitian seeds",
           "method": "projected gradient on F=2 sum_{i<j} sum_{Delta in N0} ||B_i U_Delta B_j U_Delta^*||_F^2; projection onto PSD trace=1/49",
           "margin_lp": {"t_star": tstar, "status": st},
           "results": results,
           "best_residual_metric_overall": float(min(r["best_residual_metric"] for r in results)),
           "note": "numerical local search only; no witness claim. Seeds from LP-moment covariance clipping + homogeneous Gaussian rounding, plus random PSD controls."}
    with open(os.path.join(OUT, "weyl_nonlinear_check.json"), "w") as f:
        json.dump(out, f, indent=2)
    print("best overall", out["best_residual_metric_overall"])
    print("written", os.path.join(OUT, "weyl_nonlinear_check.json"))


if __name__ == "__main__":
    main()
