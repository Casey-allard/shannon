#!/usr/bin/env python3
"""Validate d11lib objectives, analytic gradients and conversions."""
import json, sys, time
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import d11lib as d11

out = {"checks": {}}
rng = np.random.default_rng(12345)
m, NV, r = 11, 49, 11

# 1. finite-difference gradient check for Fo and F2 at K=2 and K=3
for K in (1, 2, 3):
    Q = d11.random_Q(m, K, r, seed=100 + K)
    th = rng.normal(scale=0.7, size=r)
    for obj in ("Fo", "F2"):
        F, GQ, gth, diag = d11.core_terms(Q, th, objective=obj)
        # random tangent direction in Q and theta
        DQ = rng.normal(size=Q.shape) + 1j * rng.normal(size=Q.shape)
        DQ = d11.stiefel_project(Q, DQ)
        Dth = rng.normal(size=r)
        eps = 1e-6
        Qp = d11.polar_columns(Q + eps * DQ)
        Qm = d11.polar_columns(Q - eps * DQ)
        Fp = d11.objective_only(Qp, th + eps * Dth, objective=obj)
        Fm = d11.objective_only(Qm, th - eps * Dth, objective=obj)
        fd = (Fp - Fm) / (2 * eps)
        an = float(2.0 * np.sum(GQ.conj() * DQ).real + np.dot(gth, Dth))
        rel = abs(fd - an) / max(abs(fd), abs(an), 1e-30)
        out["checks"][f"grad_K{K}_{obj}"] = {
            "F": F, "fd": fd, "analytic": an, "rel_err": rel,
            "ok": bool(rel < 1e-5)}
        print(f"grad K={K} {obj}: F={F:.6e} fd={fd:.6e} an={an:.6e} rel={rel:.2e}")

# 2. dense equivalence of Fo with W_i W_j^* formula and F2 with direct norm sums
K = 2
Q = d11.random_Q(m, K, r, seed=7)
th = rng.normal(scale=0.5, size=r)
lam = np.sqrt(d11.softmax(th))
F, GQ, gth, diag = d11.core_terms(Q, th, objective="Fo")
W = (Q * lam[None, None, None, :]).reshape(m, NV * K, r)
MK = np.kron(d11.M, np.ones((K, K)))
Fo_dense = 0.0
for i in range(m):
    for j in range(i + 1, m):
        Kres = MK * (W[i] @ W[j].conj().T)
        Fo_dense += 2.0 * float(np.sum(np.abs(Kres) ** 2))
out["checks"]["dense_Fo"] = {"core": F, "dense": Fo_dense,
                             "absdiff": abs(F - Fo_dense),
                             "ok": bool(abs(F - Fo_dense) < 1e-10)}
print("dense Fo", F, Fo_dense, "diff", abs(F - Fo_dense))

# 3. true_frob2 and fast residual vs c7sq.verify_ensemble on a noisy candidate
rho, T = d11.betas_from_Q(Q, lam)
# perturb T slightly in a way that keeps sum? just use as is for residual tools
v = d11.c7sq.verify_ensemble(rho, T, tol=1e-12)
my_sum, my_max = d11.true_frob2_from_T(T)
fast_max, fast_sum, fast_sumres = d11.fast_residual_from_T(T)
sumres = max(float(np.max(np.abs(T[i].sum(axis=0) - rho))) for i in range(m))
out["checks"]["residual_agreement"] = {
    "c7sq_cross": v["cross_product_fro_max"], "c7sq_sum": v["sum_residual"],
    "fast_max": fast_max, "true_max": my_max, "sumres": sumres,
    "ok": bool(abs(v["cross_product_fro_max"] - fast_max) < 1e-10
               and abs(my_max - fast_max) < 1e-10
               and abs(v["sum_residual"] - sumres) < 1e-12)}
print("residuals", v["cross_product_fro_max"], fast_max, my_max, v["sum_residual"], sumres)

# 4. conversion: embed W08 improved r=11 s=2 (full rank) at K=11 and check residual reproduced
prior = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_lower_round2")
p = prior / "agents/lq-p4l-w08/outputs/improved/w07_r11_s2.npz"
with np.load(p) as z:
    rho0 = z["rho"].astype(np.complex128)
    b0 = z["betas"].astype(np.complex128)
v0 = d11.c7sq.verify_ensemble(rho0, b0)
for s in (2, 11):
    Q2, th2, err = d11.embed_factor_betas(rho0, b0, s, r=11)
    lam2 = np.sqrt(d11.softmax(th2))
    rho2, T2 = d11.betas_from_Q(Q2, lam2)
    v2 = d11.c7sq.verify_ensemble(rho2, T2)
    out["checks"][f"embed_w08_s{s}"] = {
        "factor_err": err, "orig_residual": v0["residual_metric"],
        "new_residual": v2["residual_metric"],
        "new_cross": v2["cross_product_fro_max"],
        "new_sum": v2["sum_residual"],
        "ok": bool(abs(v2["residual_metric"] - v0["residual_metric"]) < 1e-8)}
    print("embed s=", s, "factor_err", err, "orig", v0["residual_metric"], "new", v2["residual_metric"])

# 5. timing of one F2 eval+grad at K=11 and K=2
for K in (2, 11):
    Q = d11.random_Q(m, K, r, seed=99)
    th = np.zeros(r)
    t0 = time.time()
    for _ in range(3):
        d11.core_terms(Q, th, objective="F2")
    dt = (time.time() - t0) / 3
    out["checks"][f"timing_K{K}"] = {"sec_per_eval": dt}
    print("timing K=", K, dt, "s/eval")

with open(HERE.parent / "outputs/summaries/engine_validation.json", "w") as f:
    json.dump(out, f, indent=2)
print("all ok:", all(v.get("ok", True) for v in out["checks"].values()))
