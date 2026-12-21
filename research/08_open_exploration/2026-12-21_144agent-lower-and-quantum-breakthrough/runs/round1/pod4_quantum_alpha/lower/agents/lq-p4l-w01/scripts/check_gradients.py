#!/usr/bin/env python3
"""Self-tests for w01lib: mask, classical m=10 frames, finite-difference
gradient checks (Euclidean, Riemannian, penalty), and retraction checks."""
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import w01lib as W


def main():
    out = {}
    # --- graph mask ---
    out["mask_sum"] = int(W.M.sum())
    out["mask_edges"] = len(W.EDGES)
    out["indep_size"] = len(W.INDEP)
    out["indep_vertices"] = [list(W.VERT[u]) for u in W.INDEP]
    assert out["mask_sum"] == 49 * 9 and out["mask_edges"] == 196
    assert out["indep_size"] == 10

    # --- classical m=10 frames for all ranks 2..12 ---
    cal = []
    for r in range(2, 13):
        Wm, Q = W.classical_W(r)
        Fo = W.objective_W(Wm)
        Fo2, GQ, gl = W.obj_grad(Q, np.ones(r) / math.sqrt(r))
        orth_err = max(float(np.max(np.abs(q.conj().T @ q - np.eye(r)))) for q in Q)
        frame_frames = [Wm[i].conj().T @ Wm[i] for i in range(10)]
        rho_err = max(float(np.max(np.abs(f - np.eye(r) / r))) for f in frame_frames)
        cal.append({"r": r, "Fo": Fo, "orth_err": orth_err,
                    "frame_err_vs_I_over_r": rho_err,
                    "grad_norm": float(W.tangent_norm([2.0 * g for g in GQ], gl - np.dot(gl, np.ones(r) / math.sqrt(r)) * (np.ones(r) / math.sqrt(r))))})
        assert Fo == 0.0 or Fo < 1e-26, (r, Fo)
        assert orth_err < 1e-13 and rho_err < 1e-13
    out["classical_m10_full_rank"] = cal

    # --- finite-difference gradient checks ---
    rng = np.random.default_rng(424242)
    m, r = 3, 4
    Q = W.init_Q(m, r, 999)
    lam = rng.normal(size=r)
    lam = lam / np.linalg.norm(lam)
    Fo, GQ, gl = W.obj_grad(Q, lam)
    eps = 1e-6
    # (a) Euclidean lam gradient: Fo(Q, lam + eps e_a)
    err_lam = 0.0
    for a in range(r):
        lp = lam.copy(); lp[a] += eps
        lm = lam.copy(); lm[a] -= eps
        fd = (W.objective(Q, lp) - W.objective(Q, lm)) / (2 * eps)
        err_lam = max(err_lam, abs(fd - gl[a]))
    # (b) tangent directions on Q: random tangent T at Q; compare with 2 Re<GQ,T>
    err_Q = 0.0
    for _ in range(6):
        T = [rng.normal(size=(W.NV, r)) + 1j * rng.normal(size=(W.NV, r)) for _ in range(m)]
        T = [W.stiefel_project(Q[i], T[i]) for i in range(m)]
        Qp = [W.orthonormalize(Q[i] + eps * T[i]) for i in range(m)]
        Qm = [W.orthonormalize(Q[i] - eps * T[i]) for i in range(m)]
        fd = (W.objective(Qp, lam) - W.objective(Qm, lam)) / (2 * eps)
        an = 2.0 * sum(float(np.real(np.sum(GQ[i].conj() * T[i]))) for i in range(m))
        err_Q = max(err_Q, abs(fd - an))
    # (c) sphere tangent for lam: compare with 2 <glam, v>
    Fo, GQ, glam = W.riemann_grad(Q, lam)
    err_sph = 0.0
    for _ in range(6):
        v = rng.normal(size=r)
        v = W._sphere_project(v, lam)
        lp = W.orthonormalize(lam[None, :] + eps * v[None, :])[0]
        lm = W.orthonormalize(lam[None, :] - eps * v[None, :])[0]
        fd = (W.objective(Q, lp) - W.objective(Q, lm)) / (2 * eps)
        an = float(np.dot(glam, v))  # glam is the full Euclidean lam gradient
        err_sph = max(err_sph, abs(fd - an))
    out["gradient_check"] = {
        "eps": eps, "err_lam_euclid": float(err_lam),
        "err_Q_tangent": float(err_Q), "err_lam_sphere": float(err_sph)}
    assert err_lam < 1e-6 and err_Q < 1e-6 and err_sph < 1e-6, out["gradient_check"]

    # (d) penalty gradient finite difference (used by L-BFGS-B):
    mu_st, mu_lam = 10.0, 10.0
    def pen_fg(Q, lam):
        Wm = [Q[i] * lam[None, :] for i in range(m)]
        Fo, Gw = W.objective_grad_W(Wm)
        I = np.eye(r)
        f = Fo
        gQ = []
        for i in range(m):
            P = Q[i].conj().T @ Q[i] - I
            f += mu_st * float(np.real(np.sum(P * P)))
            gQ.append(Gw[i] * lam[None, :] + 2.0 * mu_st * (Q[i] @ P))
        nls = float(np.dot(lam, lam)) - 1.0
        f += mu_lam * nls * nls
        glam = sum(2.0 * np.real(np.diag(Q[i].conj().T @ Gw[i])) for i in range(m))
        glam = glam + 4.0 * mu_lam * nls * lam
        return f, gQ, glam
    fp, gQp, glp = pen_fg(Q, lam)
    err_pen = 0.0
    for _ in range(4):
        T = [rng.normal(size=(W.NV, r)) + 1j * rng.normal(size=(W.NV, r)) for _ in range(m)]
        # directional derivative in real coordinates: Q -> Q + eps T (no projection)
        fd = (pen_fg([Q[i] + eps * T[i] for i in range(m)], lam)[0]
              - pen_fg([Q[i] - eps * T[i] for i in range(m)], lam)[0]) / (2 * eps)
        an = 2.0 * sum(float(np.real(np.sum(gQp[i].conj() * T[i]))) for i in range(m))
        err_pen = max(err_pen, abs(fd - an))
    gl_fd = np.zeros(r)
    for a in range(r):
        lp = lam.copy(); lp[a] += eps
        lm = lam.copy(); lm[a] -= eps
        gl_fd[a] = (pen_fg(Q, lp)[0] - pen_fg(Q, lm)[0]) / (2 * eps)
    err_pen_l = float(np.max(np.abs(gl_fd - glp)))
    out["penalty_gradient_check"] = {"err_Q": float(err_pen), "err_lam": err_pen_l}
    assert err_pen < 1e-5 and err_pen_l < 1e-5, out["penalty_gradient_check"]

    # --- retraction properties ---
    Qn, lamn = W.retract(Q, lam, [-g for g in GQ], -glam, 0.1)
    out["retraction"] = {
        "orth_err": max(float(np.max(np.abs(q.conj().T @ q - np.eye(r)))) for q in Qn),
        "lam_norm": float(np.linalg.norm(lamn))}
    assert out["retraction"]["orth_err"] < 1e-13
    assert abs(out["retraction"]["lam_norm"] - 1.0) < 1e-13

    out["all_pass"] = True
    print(json.dumps(out, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
