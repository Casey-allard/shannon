#!/usr/bin/env python3
"""Finish W4-P3(b): Full W9.1 g(2)-profile on nonlinear S5 (k=1->2->3->4->5) in ~28s."""
from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path

import cvxpy as cp
import numpy as np

sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen1/oracle")
import lab_harness as lh
sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen3/wild")
import verify_gen3_phase_d as w3d

THETA7 = lh.THETA_C7_EXACT
G2_STAR = 1.0 / (2.0 * math.cos(2.0 * math.pi / 7.0))
G3_STAR = 1.0 / (1.0 + 2.0 * math.cos(math.pi / 7.0))
C_G2 = (2.0 / THETA7) * (1.0 - abs(math.cos(4 * math.pi / 7)) / abs(math.cos(6 * math.pi / 7)))
C_G3 = (2.0 / THETA7) * (1.0 + math.cos(2 * math.pi / 7) / abs(math.cos(6 * math.pi / 7)))


def main() -> None:
    t0 = time.perf_counter()
    suite = lh.load_benchmarks(verify_alpha=False)
    wits = lh.load_witnesses(verify=False)
    A7 = suite["C7"].A
    S5 = wits["S5"]
    U_list = [np.unique(S5[:, :k], axis=0) for k in range(1, 6)]

    c1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    phi1 = np.zeros((7, 7))
    for a in range(7):
        phi1[a, a] = 1.0
        phi1[a, (a + 1) % 7] = phi1[a, (a - 1) % 7] = c1

    th_u, X_u, M_u = {}, {}, {}
    for k in range(1, 6):
        Uk = U_list[k - 1]
        m = len(Uk)
        if k == 1:
            th_u[1] = THETA7
            M_u[1] = phi1[np.ix_(Uk[:, 0], Uk[:, 0])]
            _, X_u[1], _ = w3d.solve_lovasz_primal_dual_sparse(w3d.induced_adj_strong_product(Uk, [A7]))
        elif k == 2:
            th_u[2] = THETA7 ** 2
            M_u[2] = phi1[np.ix_(Uk[:, 0], Uk[:, 0])] * phi1[np.ix_(Uk[:, 1], Uk[:, 1])]
            X_u[2] = X_u[1][np.ix_(Uk[:, 0], Uk[:, 0])] * X_u[1][np.ix_(Uk[:, 1], Uk[:, 1])]
        elif k == 5:
            th_u[5] = float(m)
            X_u[5] = np.ones((m, m)) / float(m)
            M_u[5] = np.eye(m)
        else:
            ts = time.perf_counter()
            adj_k = w3d.induced_adj_strong_product(Uk, [A7] * k)
            edges = np.argwhere(np.triu(adj_k, 1) > 0)
            Xvar = cp.Variable((m, m), PSD=True)
            c_tr = cp.trace(Xvar) == 1.0
            c_ed = Xvar[edges[:, 0], edges[:, 1]] == 0.0
            prob = cp.Problem(cp.Maximize(cp.sum(Xvar)), [c_tr, c_ed])
            prob.solve(solver=cp.SCS, eps=1e-5, max_iters=3200, verbose=False)
            assert prob.status in ("optimal", "optimal_inaccurate")
            th_k = float(prob.value)
            Xv = 0.5 * (Xvar.value + Xvar.value.T)
            y_e = np.asarray(c_ed.dual_value, dtype=float)
            best_eig, B_best = -1e9, None
            for scale in (0.5, -0.5, 1.0, -1.0):
                B_try = th_k * np.eye(m)
                B_try[edges[:, 0], edges[:, 1]] = scale * y_e
                B_try[edges[:, 1], edges[:, 0]] = scale * y_e
                me = float(np.linalg.eigvalsh(B_try - np.ones((m, m))).min())
                if me > best_eig:
                    best_eig, B_best = me, B_try
            th_u[k], X_u[k], M_u[k] = th_k, Xv, B_best / th_k
            print(f"  Solved S5 k={k} (|U|={m}): th={th_k:.4f}, min_eig(B-J)={best_eig:.2e} ({time.perf_counter()-ts:.2f}s)")

    steps = []
    for k in range(1, 5):
        Uk, Uk1 = U_list[k - 1], U_list[k]
        par_map = {tuple(int(v) for v in row): i for i, row in enumerate(Uk)}
        par_idx = np.array([par_map[tuple(int(v) for v in row[:k])] for row in Uk1], dtype=np.int64)
        t_coord = Uk1[:, k]
        M_pull = M_u[k][np.ix_(par_idx, par_idx)]
        prod_MX = M_pull * X_u[k + 1]
        dt_mat = (t_coord[None, :] - t_coord[:, None]) % 7
        g_arr = np.array([float(np.sum(prod_MX[dt_mat == d])) for d in range(7)])
        gamma_k = th_u[k + 1] / (th_u[k] * THETA7)
        sum_g = float(np.sum(g_arr))
        d_rad = sum_g / THETA7 - gamma_k
        d_loop = 1.0 - sum_g / THETA7
        g2 = 0.5 * (g_arr[2] + g_arr[5])
        g3 = 0.5 * (g_arr[3] + g_arr[4])
        st = {
            "step": f"{k}->{k+1}", "U_k": len(Uk), "U_k1": len(Uk1),
            "th_k": th_u[k], "th_k1": th_u[k + 1], "gamma_k": gamma_k,
            "D_rad": d_rad, "D_loop": d_loop,
            "g0": float(g_arr[0]), "g1": float(0.5 * (g_arr[1] + g_arr[6])),
            "g2": float(g2), "g3": float(g3),
            "W10_4_lb": max(C_G2 * max(0.0, G2_STAR - g2), C_G3 * max(0.0, G3_STAR - g3)),
            "err": abs((gamma_k + d_rad + d_loop) - 1.0),
        }
        steps.append(st)
        print(
            f"  [S5 {st['step']} |U|:{st['U_k']:3d}->{st['U_k1']:3d}] gamma={st['gamma_k']:.6f}, "
            f"D_rad={st['D_rad']:.6f}, D_loop={st['D_loop']:.6f} | "
            f"g(1)={st['g1']:.2e}, g(2)={st['g2']:.6f}, g(3)={st['g3']:.6f} | W10.4_lb={st['W10_4_lb']:.6f}"
        )

    prod_gamma = float(np.prod([st["gamma_k"] for st in steps]))
    rho_s5 = 367.0 / (THETA7 ** 5)
    print(f"  S5 telescoping check: prod={prod_gamma:.6f} vs rho={rho_s5:.6f} (diff={abs(prod_gamma-rho_s5):.2e}, {time.perf_counter()-t0:.2f}s)")
    out_path = Path(__file__).with_name("probe_wild_g4_s5_results.json")
    out_path.write_text(json.dumps({"S5_steps": steps, "prod_gamma": prod_gamma, "rho_s5": rho_s5, "elapsed_s": time.perf_counter() - t0}, indent=2))


if __name__ == "__main__":
    main()
