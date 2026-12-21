#!/usr/bin/env python3
"""03 -- direct-covariance searches at r=7 and r=8 (message-fixing).

For transitive G with projective unitary rep U: G -> U(r), a message-fixing
G-covariant ensemble is beta_i^{gu} = U_g B_i U_g^* with B_i PSD, commute with
stabilizer, sum = rho.  By the rank-budget lemma it can never reach m=11 for
r <= 10.  Here we nevertheless optimise the natural covariant seeds for m=11
to record honest best residuals / near-candidates.

Experiments
  A. r=7, G=Z7^2, U=Weyl-Heisenberg irrep (flux 1); seeds C_i=49 B_i trace 1,
     ranks k=1,2,3.  Fo = sum_{i<j} sum_d ||C_i W_d C_j W_d^*||_F^2.
  B. r=7, G=Z7^2 semidirect C4 (metaplectic/Clifford normalizer); seed C_i
     additionally commutes with Fourier F (projector average over <F>).
  C. r=8, G=Z7^2 semidirect C4 with 8-dim monomial representation built from two
     free C4 character orbits (trivial cocycle on Z7^2, non-commuting U_g);
     rank-one common-modulus seeds, phase optimisation.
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
import c7sq

OUT = os.path.join(os.path.dirname(HERE), "outputs")
os.makedirs(OUT, exist_ok=True)

rng = np.random.default_rng(20261221)
res = {"environment": {"numpy": np.__version__}, "experiments": {}}
Wops = W.weyl_ops_7(flux=1)
Us7 = [Wops[u] for u in range(49)]  # site u=(a,b) -> W_{a,b}
Dlist7 = covopt.heisenberg_Dlist()

# finite-difference gradient self-test for the seed objective
fgg, _ = covopt.make_seed_fg(3, 2, 3,
                             [np.linalg.qr(rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)))[0] for _ in range(2)])
x0 = rng.normal(size=2 * 3 * 3 * 2) * 0.2
f0, g0 = fgg(x0)
h = 1e-6
gfd = []
for idx in range(min(12, len(x0))):
    xp = x0.copy(); xp[idx] += h
    xm = x0.copy(); xm[idx] -= h
    gfd.append((fgg(xp)[0] - fgg(xm)[0]) / (2 * h))
fd_err = float(max(abs(g0[i] - gfd[i]) for i in range(len(gfd))))
res["gradient_fd_selftest_max_abs_err"] = fd_err
print("gradient selftest err", fd_err)


def materialize_r7(C, FLAG_G7=False):
    Bs = C / 49.0
    rho, betas = W.materialize_covariant(Bs, Us7)
    rho = np.eye(7, dtype=np.complex128) / 7.0
    # keep exact symmetric rho = I/7 (covariant Schur average) and betas as built
    return rho, betas


# ---------------------------------------------------------------------------
# A/B: r=7 Adam seed optimisation
# ---------------------------------------------------------------------------
def run_seed_opt(name, k, projector, steps=1500, restarts=2, lr=0.03, m=11, r=7):
    fg, unpack = covopt.make_seed_fg(r, k, m, Dlist7, projector=projector)
    best = {"Fo": np.inf}
    t0 = time.time()
    for rr in range(restarts):
        scale = 0.8 + 0.4 * rr
        x0 = rng.normal(size=2 * m * r * k) * scale
        xbest, fbest = covopt.adam(fg, x0, steps=steps, lr=lr)
        if fbest < best["Fo"]:
            V = unpack(xbest)
            X = np.einsum("iab,icb->iac", V, V.conj())
            n = np.maximum(np.real(np.einsum("iab,iab->i", V.conj(), V)), 1e-300)
            C = X / n[:, None, None]
            if projector is not None:
                C = projector(C)
            rho, betas = materialize_r7(C)
            ver = W.fast_verify(rho, betas)
            # verify stabilizer invariance if G7
            extra = {}
            if projector is not None:
                F = W.fourier_7()
                inv_err = max(float(np.max(np.abs(F @ C[i] @ F.conj().T - C[i]))) for i in range(m))
                extra["max_F_commutator_err"] = inv_err
            best = {"Fo": float(fbest), "residual_metric": ver["residual_metric"],
                    "cross_product_fro_max": ver["cross_product_fro_max"],
                    "sum_residual": ver["sum_residual"], "min_eig_beta": ver["min_eig_beta"],
                    "min_eig_rho": ver["min_eig_rho"],
                    "seeds_traces": [float(np.real(np.trace(C[i]))) for i in range(m)],
                    "seed_min_eig": float(min(np.min(np.linalg.eigvalsh(0.5 * (C[i] + C[i].conj().T))) for i in range(m))),
                    "rank_param_k": k, **extra}
            np.savez(os.path.join(OUT, f"03_{name}_best_seeds.npz"), C=C)
    best["seconds"] = time.time() - t0
    print(name, "best Fo", best.get("Fo"), "residual", best.get("residual_metric"))
    return best


res["experiments"]["r7_heisenberg_direct"] = {}
for k in (1, 2, 3):
    res["experiments"]["r7_heisenberg_direct"][f"k{k}"] = run_seed_opt(
        f"r7_heis_k{k}", k, None, steps=1200, restarts=2)

F7 = W.fourier_7()
Lproj = covopt.projector_over_F(F7)
res["experiments"]["r7_G7_clifford_direct"] = {}
for k in (2, 3):
    res["experiments"]["r7_G7_clifford_direct"][f"k{k}"] = run_seed_opt(
        f"r7_G7_k{k}", k, Lproj, steps=1000, restarts=2)

# ---------------------------------------------------------------------------
# C: r=8 monomial rep of Z7^2 semidirect C4 (two free C4 character orbits)
#    labels: orbit of (1,0) and orbit of (1,1) under R:(a,b)->(-b,a)
# ---------------------------------------------------------------------------
def R_apply(v):
    return ((-v[1]) % 7, v[0] % 7)


chars8 = []
v = (1, 0)
for _ in range(4):
    chars8.append(v); v = R_apply(v)
v = (1, 1)
for _ in range(4):
    chars8.append(v); v = R_apply(v)
chars8 = list(dict.fromkeys(chars8))
assert len(chars8) == 8
# check distinct and C4-invariant
setR = {R_apply(v) for v in chars8}
res["r8_rep"] = {"characters": [list(v) for v in chars8], "C4_invariant": setR == set(chars8),
                 "distinct": len(set(chars8)) == 8}

# 8x8 reps: U_u diagonal characters; U_r permutation
Us8 = []
for (x, y) in W.VERT:
    d = np.diag([W.OMEGA ** ((a * x + b * y) % 7) for (a, b) in chars8])
    Us8.append(d)
U_r8 = np.zeros((8, 8), dtype=complex)
for k, (a, b) in enumerate(chars8):
    k2 = chars8.index(R_apply((a, b)))
    U_r8[k2, k] = 1.0
# check U_r U_u U_r^* = U_{R u}
ok_rel = True
for u in [(1, 0), (0, 1), (2, 3)]:
    Ru = R_apply(u)
    lhs = U_r8 @ Us8[W.site_index(*u)] @ U_r8.conj().T
    rhs = Us8[W.site_index(*Ru)]
    if not np.allclose(lhs, rhs, atol=1e-9):
        ok_rel = False
res["r8_rep"]["U_r_U_u_relation"] = bool(ok_rel)
res["r8_rep"]["R_n_action_U_r4_identity"] = bool(np.allclose(np.linalg.matrix_power(U_r8, 4), np.eye(8)))
res["r8_rep"]["noncommuting_norm"] = float(np.max(np.abs(U_r8 @ Us8[W.site_index(1, 0)] - Us8[W.site_index(1, 0)] @ U_r8)))
res["r8_rep"]["note"] = ("non-commuting unitary rep of G=Z7^2 semidirect C4 in U(8); cocycle is trivial on Z7^2 "
                         "(abelian characters), U_r is a permutation; genuinely non-commuting U_g.")

# D_d = U_d on C^8, diagonal characters; S[a,d] = chi_{chars8[a]}(d)
S8 = np.array([[W.OMEGA ** ((a * d[0] + b * d[1]) % 7) for d in W.D2] for (a, b) in chars8])

m = 11
L = 8
best8 = {"Fo": np.inf}
t0 = time.time()
for trial in range(10):
    if trial == 0:
        th0 = np.zeros((m, L))
    else:
        th0 = rng.uniform(0, 2 * np.pi, size=(m, L))
    th0[0] = 0.0
    x0 = th0[1:].ravel()

    def fun(x):
        return covopt.phase_fg_full(x, m, L, S8, mode="uniform")

    opt = minimize(fun, x0, jac=True, method="L-BFGS-B",
                   options={"maxiter": 4000, "ftol": 1e-18, "gtol": 1e-14, "maxls": 50})
    Fo = float(opt.fun)
    if Fo < best8["Fo"]:
        th = np.zeros((m, L)); th[1:] = opt.x.reshape(m - 1, L)
        p = np.full(L, 1.0 / L)
        # materialize r=8 ensemble
        C = np.array([np.outer(np.sqrt(p) * np.exp(1j * th[i]), np.sqrt(p) * np.exp(-1j * th[i])) for i in range(m)])
        Bs = C / 49.0
        rho, betas = W.materialize_covariant(Bs, Us8)
        ver = W.fast_verify(rho, betas)
        best8 = {"Fo": Fo, "residual_metric": ver["residual_metric"],
                 "cross_product_fro_max": ver["cross_product_fro_max"],
                 "sum_residual": ver["sum_residual"], "min_eig_beta": ver["min_eig_beta"],
                 "min_eig_rho": ver["min_eig_rho"],
                 "rmse_C": float(np.sqrt(Fo / (55 * 9))),
                 "thetas": th.tolist(), "trial": trial, "nit": int(opt.nit)}
        np.savez(os.path.join(OUT, "03_r8_noncommuting_best_theta.npz"), theta=th, chars=np.array(chars8))
best8["seconds"] = time.time() - t0
res["experiments"]["r8_noncommuting_direct_phase"] = best8
print("r8 direct phase best Fo", best8["Fo"], "residual", best8.get("residual_metric"))

W.jdump(res, os.path.join(OUT, "03_direct_covariant_search.json"))
print("wrote", os.path.join(OUT, "03_direct_covariant_search.json"))
