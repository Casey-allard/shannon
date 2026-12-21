#!/usr/bin/env python3
"""Uniform-artifact analysis of the saved RL-BFGS best arrays.

For d=4,5,6:
  * compare against the exact trivial uniform family beta_i^u = I/(49 r),
    rho = I/r, whose cross-product Frobenius norm is
        mc_unif(r) = r^{1/2}/(49 r)^2 = 1/(2401 r^{3/2});
  * compute deviation metrics from the uniform family;
  * compute the ambient Hermitian beta-space gradient G_i^u at the saved
    candidate and the exact directional derivative along the feasible straight
    segment beta(t)=(1-t) beta + t I/(49r), rho(t)=(1-t)rho+t I/r:
        dF/dt|_0 = <G, I/(49r)-beta> ;
  * tabulate F(t), mc(t), uniform deviation along that feasible path.
This tests whether the weakly non-uniform r=25,36 points are local minima or
whether the uniform endpoint is a descent direction (i.e. they drift toward
the trivial uniform floor).
"""
from __future__ import annotations

import numpy as np

import common_paths as CP

M = CP.M
US = np.array([u for u in range(49) for v in range(49) if M[u, v] > 0], dtype=int)
VS = np.array([v for u in range(49) for v in range(49) if M[u, v] > 0], dtype=int)


def objective_and_mc(b):
    sq = b @ b
    F = 0.0
    Tmax = 0.0
    for i in range(11):
        sq_u = sq[i][US]
        for j in range(i + 1, 11):
            T = np.einsum("kab,kab->k", np.conj(sq_u), sq[j][VS]).real
            F += float(T.sum())
            Tmax = max(Tmax, float(T.max()))
    return F, float(np.sqrt(max(Tmax, 0.0)))


def beta_gradient(b):
    sq = b @ b
    S = [np.tensordot(M, sq[i], axes=([1], [0])) for i in range(11)]
    Stot = sum(S)
    G = np.empty_like(b)
    for i in range(11):
        Q = Stot - S[i]
        Gi = b[i] @ Q + Q @ b[i]
        G[i] = 0.5 * (Gi + Gi.conj().swapaxes(-1, -2))
    return G


def main():
    out = {"agent": "qd-p2-w02", "analysis": "uniform-floor / uniform-direction test",
           "d": {}}
    best_names = {4: "rlbfgs_d4_best", 5: "rlbfgs_d5_best",
                  6: "rlbfgs_d6_best", 7: "rlbfgs_d7_r49_best"}
    for d, base in best_names.items():
        r = d * d
        p = CP.OUT / "best" / f"{base}.npz"
        if not p.exists():
            print(f"d={d}: missing {p.name}, skipped")
            continue
        z = np.load(p)
        b = z["betas"].astype(np.complex128)
        rho = z["rho"].astype(np.complex128)
        I = np.eye(r)
        bu = I / (49.0 * r)
        rho_u = I / r
        mc_unif = 1.0 / (2401.0 * r ** 1.5)
        F0, mc0 = objective_and_mc(b)
        F_unif, mc_unif_check = objective_and_mc(np.broadcast_to(bu, b.shape).copy())
        # deviation metrics from uniform ensemble
        dev_rho49 = b - rho[None, None] / 49.0
        dev_49r = b - bu[None, None]
        metrics = {
            "candidate_F": F0, "candidate_mc": mc0,
            "uniform_F_exact": F_unif, "uniform_mc_exact": mc_unif,
            "uniform_mc_check_from_arrays": mc_unif_check,
            "max_fro_beta_minus_rho_over_49": float(np.max(np.linalg.norm(dev_rho49, axis=(-2, -1)))),
            "max_fro_beta_minus_I_over_49r": float(np.max(np.linalg.norm(dev_49r, axis=(-2, -1)))),
            "max_abs_beta_minus_rho_over_49": float(np.max(np.abs(dev_rho49))),
            "max_abs_beta_minus_I_over_49r": float(np.max(np.abs(dev_49r))),
            "rho_max_abs_minus_I_over_r": float(np.max(np.abs(rho - rho_u))),
            "rho_eig_min": float(np.linalg.eigvalsh(rho).min()),
            "rho_eig_max": float(np.linalg.eigvalsh(rho).max()),
            "rho_eigen_spread_max_minus_min": float(np.linalg.eigvalsh(rho)[-1] - np.linalg.eigvalsh(rho)[0]),
        }
        # init vs best trend of uniform deviation and rho eigen spread
        ipath = (CP.OUT / "init" / ("gc_state_d7.npz" if d == 7
                                     else f"gc_state_d{d}.npz"))
        if ipath.exists():
            zi = np.load(ipath)
            bi = zi["betas"].astype(np.complex128)
            ri = zi["rho"].astype(np.complex128)
            devi = bi - ri[None, None] / 49.0
            evri = np.linalg.eigvalsh(ri)
            metrics["init_vs_best_uniform_trend"] = {
                "init_max_fro_beta_minus_rho_over_49": float(np.max(np.linalg.norm(devi, axis=(-2, -1)))),
                "init_max_abs_beta_minus_rho_over_49": float(np.max(np.abs(devi))),
                "init_rho_eigen_spread": float(evri[-1] - evri[0]),
                "best_max_fro_beta_minus_rho_over_49": metrics["max_fro_beta_minus_rho_over_49"],
                "best_max_abs_beta_minus_rho_over_49": metrics["max_abs_beta_minus_rho_over_49"],
                "best_rho_eigen_spread": metrics["rho_eigen_spread_max_minus_min"],
                "uniform_dev_fro_decreased": bool(
                    metrics["max_fro_beta_minus_rho_over_49"] <
                    float(np.max(np.linalg.norm(devi, axis=(-2, -1))))),
                "rho_spread_decreased": bool(
                    metrics["rho_eigen_spread_max_minus_min"] < float(evri[-1] - evri[0])),
            }
        G = beta_gradient(b)
        D = bu[None, None] - b
        deriv_analytic = float(np.real(np.vdot(G, D)))
        # direction norm and Euclidean-projected gradient norm
        Dn = float(np.linalg.norm(D))
        Gn = float(np.linalg.norm(G))
        metrics.update({
            "ambient_beta_gradient_fro_norm": Gn,
            "uniform_direction_fro_norm": Dn,
            "dF_dt_uniform_analytic": deriv_analytic,
            "dF_dt_uniform_normalized_by_Dnorm": deriv_analytic / max(Dn, 1e-300),
            "negative_derivative_is_descent": bool(deriv_analytic < 0),
        })
        # finite difference along the feasible straight segment
        ts = [0.0, 1e-4, 1e-3, 0.01, 0.05, 0.1, 0.25, 0.5, 0.75, 1.0]
        table = []
        for t in ts:
            bt = (1.0 - t) * b + t * bu[None, None]
            rt = (1.0 - t) * rho + t * rho_u
            Ft, mct = objective_and_mc(bt)
            row = {
                "t": t, "F": Ft, "mc": mct,
                "max_fro_beta_minus_rho_t_over_49":
                    float(np.max(np.linalg.norm(bt - rt[None, None] / 49.0, axis=(-2, -1)))),
                "rho_eig_spread": float(np.linalg.eigvalsh(rt)[-1] - np.linalg.eigvalsh(rt)[0]),
            }
            if t > 0:
                row["fd_slope_from_0"] = float((Ft - F0) / t)
            table.append(row)
        metrics["segment_table"] = table
        out["d"][str(d)] = metrics
        print(f"d={d}: cand_mc={mc0:.6e} uniform_mc={mc_unif:.6e} "
              f"maxFrobDev(rho/49)={metrics['max_fro_beta_minus_rho_over_49']:.3e} "
              f"maxAbsDev={metrics['max_abs_beta_minus_rho_over_49']:.3e} "
              f"grad_norm={Gn:.3e} dFdt_unif={deriv_analytic:.3e} "
              f"descent={metrics['negative_derivative_is_descent']} "
              f"rho_spread={metrics['rho_eigen_spread_max_minus_min']:.4e}", flush=True)
        print("   F(t):", [(row["t"], f"{row['F']:.3e}") for row in table], flush=True)
    CP.write_json(CP.OUT / "uniform_direction_analysis.json", out)


if __name__ == "__main__":
    main()
