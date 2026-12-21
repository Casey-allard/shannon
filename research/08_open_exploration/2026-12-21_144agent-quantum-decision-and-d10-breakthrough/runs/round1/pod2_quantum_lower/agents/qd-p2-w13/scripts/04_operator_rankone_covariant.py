#!/usr/bin/env python3
"""04 -- operator-space (local dimension d=7 -> r=49) Weyl-Heisenberg covariant
rank-one search.

Representation: Ad of the flux-1 Weyl-Heisenberg projective rep of Z7^2 on
M_7 (orthonormal Weyl basis W_{a,b}/sqrt(7)), dimension r=49.  In this basis
Ad_{W_u} is diagonal with character  D_u[(a,b)] = omega^{d2*a - d1*b}  for
site u=(d1,d2).

Rank-one covariant seeds: C_i = z_i z_i^*, z_i(a,b) = sqrt(p_{a,b}) e^{i theta_i(a,b)},
common modulus p (so sum_u beta_i^u = rho = diag(p) independent of i).
beta_i^u = (1/49) D_u C_i D_u^*.
Cross condition: beta_i^u beta_j^v = 0 for all u~v  <=>  <z_i| D_d |z_j> = 0 for all d in D2.
Fo = sum_{i<j} sum_{d in D2} |<z_i|D_d|z_j>|^2.

m=10 affine-phase calibration (independent set of shifts) has Fo = 0 exactly.
m=11 is optimised with analytic gradients (uniform p and free p), multiple
starts; best residual is recorded via the shared metric.
"""
from __future__ import annotations

import json
import os
import sys
import time

import numpy as np
from scipy.optimize import minimize

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import wlib as W
import covopt

OUT = os.path.join(os.path.dirname(HERE), "outputs")
os.makedirs(OUT, exist_ok=True)

rng = np.random.default_rng(20261222)

# Weyl label order (a,b) -> k=7*a+b, matching weyl_ops_7 / site_index
LAB = [(a, b) for a in range(7) for b in range(7)]
D2 = W.D2  # list of (d1,d2) mod 7, 9 elements
S49 = np.array([[W.OMEGA ** ((d[1] * a - d[0] * b) % 7) for d in D2] for (a, b) in LAB],
               dtype=np.complex128)  # (49,9)

# ---------------------------------------------------------------------------
# independent set of size 10 (classical calibration / affine starts)
# ---------------------------------------------------------------------------
indep = None
try:
    j01 = json.load(open(os.path.join(OUT, "01_structure_and_groups.json")))
    indep_coords = j01["rank_budget"]["calibration_independent_set"]
    indep = [W.site_index(x, y) for x, y in indep_coords]
except Exception:
    pass
if indep is None:
    # greedy/DFS fallback (same as script 01)
    chosen = []

    def ok(v):
        for u in chosen:
            dx = abs((W.VERT[v][0] - W.VERT[u][0] + 3) % 7 - 3)
            dy = abs((W.VERT[v][1] - W.VERT[u][1] + 3) % 7 - 3)
            if dx <= 1 and dy <= 1:
                return False
        return True

    def rec(start):
        if len(chosen) == 10:
            return True
        for v in range(start, 49):
            if ok(v):
                chosen.append(v)
                if rec(v + 1):
                    return True
                chosen.pop()
        return False

    rec(0)
    indep = list(chosen)
assert len(indep) == 10

shifts10 = [(W.VERT[u][0], W.VERT[u][1]) for u in indep]

res = {"setup": {"L": 49, "m_calibration": 10, "m_target": 11,
                 "independent_set_coords": [list(v) for v in shifts10]}}

# ---------------------------------------------------------------------------
# affine-phase baseline: theta_i(a) = t_i . a, uniform p
# ---------------------------------------------------------------------------
def affine_theta(ts):
    return np.array([[((t[0] * a + t[1] * b) % 7) * (2 * np.pi / 7) for (a, b) in LAB] for t in ts])


def phase_Fo(theta, p):
    Fo, _ = covopt.phase_fg(theta, p, S49, len(theta), 49)
    return Fo


theta10 = affine_theta(shifts10)
puni = np.full(49, 1.0 / 49)
Fo10 = phase_Fo(theta10, puni)
# materialize m=10 calibration and verify (residual should be ~1e-30)
Ddiag = np.zeros((49, 49), dtype=np.complex128)  # D[u,k] = character of site u on label k
for uidx, (u1, u2) in enumerate(W.VERT):
    for k, (a, b) in enumerate(LAB):
        Ddiag[uidx, k] = W.OMEGA ** (-(u1 * b - u2 * a) % 7)
z10 = np.sqrt(puni)[None, :] * np.exp(1j * theta10)
C10 = np.einsum("ik,il->ikl", z10, z10.conj())
rho10 = np.diag(puni)
betas10 = np.empty((10, 49, 49, 49), dtype=np.complex128)
for uidx in range(49):
    d = Ddiag[uidx]
    betas10[:, uidx] = (1.0 / 49.0) * d[None, :, None] * C10 * d.conj()[None, None, :]
v10 = W.fast_verify(rho10, betas10)
res["m10_calibration"] = {"Fo": Fo10,
                          **{k: v10[k] for k in ("residual_metric", "sum_residual",
                                                 "cross_product_fro_max", "min_eig_rho",
                                                 "min_eig_beta", "feasible_numeric_1e-12")}}
print("m=10 calibration Fo", Fo10, "residual", v10["residual_metric"])

# affine m=11 baseline: 10 shifts + one extra; compute min conflicts over extra shift
best_extra = None
best_conf = 10 ** 9
for idx in range(49):
    t = W.VERT[idx]
    conf = 0
    for s in shifts10:
        dx = (t[0] - s[0]) % 7
        dy = (t[1] - s[1]) % 7
        dx = min(dx, 7 - dx)
        dy = min(dy, 7 - dy)
        if dx <= 1 and dy <= 1:
            conf += 1
    if conf < best_conf:
        best_conf = conf
        best_extra = t
# also count coincident shift conflicts (d=0) - not chosen as distinct vertices
shifts11 = shifts10 + [best_extra]
theta11_aff = affine_theta(shifts11)
Fo11_aff = phase_Fo(theta11_aff, puni)
res["affine_m11_baseline"] = {"extra_shift": list(best_extra), "conflicts_with_indep": int(best_conf),
                               "Fo_affine": float(Fo11_aff), "p": "uniform"}
print("affine m=11 best extra", best_extra, "conflicts", best_conf, "Fo", Fo11_aff)

# ---------------------------------------------------------------------------
# phase optimisation m=11
# ---------------------------------------------------------------------------
m = 11
L = 49
trials = []
best = {"Fo": np.inf}
t00 = time.time()

configs = []
# uniform p starts
configs.append(("uniform", "affine", 0.0))
configs.append(("uniform", "affine", 0.25))
configs.append(("uniform", "affine", 0.6))
configs.append(("uniform", "random", 0.0))
configs.append(("uniform", "random", 0.0))
configs.append(("uniform", "random", 0.0))
# free p starts
configs.append(("free", "affine", 0.0))
configs.append(("free", "affine", 0.25))
configs.append(("free", "affine", 0.6))
configs.append(("free", "random", 0.0))
configs.append(("free", "random", 0.0))
configs.append(("free", "random", 0.0))

for ci, (mode, init, pert) in enumerate(configs):
    if init == "affine":
        th0 = theta11_aff.copy()
    else:
        th0 = rng.uniform(0, 2 * np.pi, size=(m, L))
    if pert > 0:
        th0 = th0 + rng.normal(scale=pert, size=(m, L))
    th0 = th0 - th0[0][None, :]  # gauge fix theta_0 = 0 (differences only)
    x0 = [th0[1:].ravel()]
    if mode == "free":
        if init == "affine":
            u0 = rng.normal(scale=0.01, size=L)
        else:
            u0 = rng.normal(scale=0.5, size=L)
        x0.append(u0)
    x0 = np.concatenate(x0)

    def fun(x, mode=mode):
        return covopt.phase_fg_full(x, m, L, S49, mode=mode, fix0=True)

    t0 = time.time()
    opt = minimize(fun, x0, jac=True, method="L-BFGS-B",
                   options={"maxiter": 3000, "ftol": 1e-20, "gtol": 1e-13, "maxls": 60, "maxcor": 30})
    Fo = float(opt.fun)
    th = np.zeros((m, L))
    th[1:] = opt.x[: (m - 1) * L].reshape(m - 1, L)
    if mode == "uniform":
        p = puni.copy()
    else:
        u = opt.x[(m - 1) * L:]
        e = np.exp(u - np.max(u)); p = e / e.sum()
    rec = {"trial": ci, "mode": mode, "init": init, "perturb": pert,
           "Fo": Fo, "nit": int(opt.nit), "success": bool(opt.success),
           "seconds": time.time() - t0,
           "max_abs_C": None, "residual_est": None}
    # quick residual estimate: max_d |C_ij,d| / 4900  (cross Frobenius / 49^2)
    maxC = 0.0
    for i in range(m):
        for j in range(i + 1, m):
            dz = np.exp(1j * (th[j] - th[i]))
            C = (p * dz) @ S49
            maxC = max(maxC, float(np.max(np.abs(C))))
    rec["max_abs_C"] = maxC
    rec["residual_est"] = maxC / 2401.0
    trials.append(rec)
    print(f"trial {ci:2d} {mode:7s} {init:6s} pert {pert:4.2f}: Fo={Fo:.6e} maxC={maxC:.3e} nit={opt.nit} {rec['seconds']:.1f}s")
    if Fo < best["Fo"]:
        best = {"Fo": Fo, "theta": th.copy(), "p": p.copy(), "mode": mode, "trial": ci,
                "max_abs_C": maxC, "residual_est": maxC / 2401.0,
                "nit": int(opt.nit), "success": bool(opt.success)}

res["optimization_trials"] = trials

# ---------------------------------------------------------------------------
# materialize the best candidate, verify with the shared-metric auditor
# ---------------------------------------------------------------------------
th = best["theta"]
p = best["p"]
z = np.sqrt(p)[None, :] * np.exp(1j * th)
C = np.einsum("ik,il->ikl", z, z.conj())
rho = np.diag(p)
betas = np.empty((m, 49, 49, 49), dtype=np.complex128)
for uidx in range(49):
    d = Ddiag[uidx]
    betas[:, uidx] = (1.0 / 49.0) * d[None, :, None] * C * d.conj()[None, None, :]
t0 = time.time()
ver = W.fast_verify(rho, betas)
res["best_candidate"] = {
    "trial": best["trial"], "mode": best["mode"], "Fo": float(best["Fo"]),
    "max_abs_C": float(best["max_abs_C"]), "residual_est": float(best["residual_est"]),
    **{k: ver[k] for k in ("residual_metric", "sum_residual", "cross_product_fro_max",
                           "cross_product_fro_rel", "sum_residual_rel", "min_eig_rho",
                           "min_eig_beta", "hermiticity_rho", "hermiticity_beta_max",
                           "feasible_numeric_1e-12")},
    "verify_seconds": time.time() - t0,
}
res["best_candidate"]["p_min"] = float(np.min(p))
res["best_candidate"]["p_max"] = float(np.max(p))
res["best_candidate"]["p_entropy"] = float(-np.sum(p * np.log(p + 1e-300)))
print("BEST residual", ver["residual_metric"], "Fo", best["Fo"], "mode", best["mode"])

# save seeds and full arrays (near-candidate only; NOT a certificate unless residual <1e-12)
np.savez(os.path.join(OUT, "04_r49_best_seeds.npz"), theta=th, p=p, z=z)
if ver["residual_metric"] < 1e-3:
    np.savez(os.path.join(OUT, "04_r49_best_ensemble.npz"), rho=rho, betas=betas)
    res["best_candidate"]["ensemble_npz"] = "04_r49_best_ensemble.npz"
    res["best_candidate"]["ensemble_sha256"] = W.sha256_file(os.path.join(OUT, "04_r49_best_ensemble.npz"))
res["total_seconds"] = time.time() - t00

W.jdump(res, os.path.join(OUT, "04_operator_rankone_covariant.json"))
print("wrote outputs/04_operator_rankone_covariant.json")
