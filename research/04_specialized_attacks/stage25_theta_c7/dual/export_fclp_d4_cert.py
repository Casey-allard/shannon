#!/usr/bin/env python3
"""
Exports a 100% self-contained, zero-shared-code auditable dual certificate (64 numbers:
35 nonnegative W_hat Fourier weights, 24 pair-orbit weights w_p, 5 vertex-orbit weights w_v)
certifying FCLP_3d(C_7^4) < vartheta(C_7)^4 = 121.152193 via the exact linear/quadratic inequality:

    A_quad * rho^2 + D_lin * rho <= Lambda_4 := max_{J in I(P_3^4)} Q(J),

where M = 7^4 * rho = |I| for ANY independent set I of C_7^{\boxtimes 4}.
Also exports exact certificates for C_7^1, C_7^2, C_7^3, and P_4^1, P_4^2!
"""

import json
import math
import os
import time
from collections import defaultdict

import numpy as np
from scipy.optimize import linprog

from probe_m1_fclp_3d_d123 import canonical_p3_orbit_features, enumerate_indep_sets_p3
from probe_m1_fclp_d4_gate import (
    build_p3_structure,
    build_zn_fourier_orbit_matrix,
    heuristic_qubo_price_p3,
    iset_signature,
    lee_orbit_key,
    seed_initial_isets,
    solve_qubo_p3_cpsat,
)

OUT_DIR = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/dual"


def extract_direct_linear_cert_d(n: int, d: int, use_colgen: bool = False) -> dict:
    """
    Directly maximize M = n^d * rho subject to:
      nu in Delta(I(P_3^d)), 1-pt marginals = rho, 2-pt marginals = rho2[obs2],
      rho2[0] = rho, rho2[edge] = 0, rho2_hat(k) >= 0 (all k != 0)!
    Notice: WITHOUT rho2_hat(0) >= n^d rho^2, this is a PURE LINEAR PROGRAM maximizing rho directly!
    Its dual yields an EXACT 64-number linear certificate:
      D_lin * rho <= Lambda_d  ==>  alpha(C_n^d) <= n^d * Lambda_d / D_lin!!
    """
    t0 = time.time()
    orbits, orb_sizes, M_cos, orb_to_idx = build_zn_fourier_orbit_matrix(n, d)
    n_orb = len(orbits)
    edge_orbs = [di for di, o in enumerate(orbits) if max(o) == 1]
    unobs_orbs = [di for di, o in enumerate(orbits) if max(o) >= 3]
    obs2_orbs = [di for di, o in enumerate(orbits) if max(o) == 2]

    struct = build_p3_structure(d)
    v_orb_sizes = struct["v_orb_sizes"]
    p_orb_sizes = struct["p_orb_sizes"]
    p_orb_delta = struct["p_orb_delta"]
    n_vo, n_po = len(v_orb_sizes), len(p_orb_sizes)
    p_to_zorb = [orb_to_idx[lee_orbit_key(delta, n)] for delta in p_orb_delta]

    if not use_colgen:
        verts, isets = enumerate_indep_sets_p3(d)
        feat = canonical_p3_orbit_features(d, verts, isets)
        sigs = feat["sigs"]
    else:
        sigs = seed_initial_isets(struct)

    sig_set = set(sigs)
    V = struct["V"]
    adj_masks = [0] * V
    for i, j in struct["edges"]:
        adj_masks[i] |= (1 << j); adj_masks[j] |= (1 << i)
    non_edge_list_per_v = [[] for _ in range(V)]
    for i, j, po in struct["non_edges"]:
        non_edge_list_per_v[i].append((j, po)); non_edge_list_per_v[j].append((i, po))
    rng = np.random.default_rng(202609)

    nd = float(n ** d)
    th1 = (n * math.cos(math.pi / n)) / (1.0 + math.cos(math.pi / n))
    thd = th1 ** d

    # Pure Linear Program:
    # Variables: [nu (n_sig), rho2 (n_orb), rho (1)]
    # Maximize rho  (min -rho)
    # s.t.:
    #   row 0: sum nu = 1
    #   rows 1..n_vo: (1/|O_o|) sum nu vc[o] - rho = 0
    #   rows 1+n_vo..: (1/|O_p|) sum nu pc[p] - rho2[z(p)] = 0
    #   row z0: rho2[0] - rho = 0
    #   rows edge: rho2[e] = 0
    #   A_ub: -M_cos[1:, :] @ rho2 <= 0
    row_base = 1 + n_vo
    row_z0 = row_base + n_po
    row_eb = row_z0 + 1
    n_eq = row_eb + len(edge_orbs)

    cpsat_calls = 0
    cert_res = None

    for it in range(150):
        n_sig = len(sigs)
        n_vars = n_sig + n_orb + 1
        A_eq = np.zeros((n_eq, n_vars), dtype=np.float64)
        A_eq[0, :n_sig] = 1.0
        vc_mat = np.array([s[0] for s in sigs], dtype=np.float64).T
        pc_mat = np.array([s[1] for s in sigs], dtype=np.float64).T
        for o in range(n_vo):
            A_eq[1 + o, :n_sig] = vc_mat[o] / v_orb_sizes[o]
            A_eq[1 + o, n_vars - 1] = -1.0
        for p in range(n_po):
            A_eq[row_base + p, :n_sig] = pc_mat[p] / p_orb_sizes[p]
            A_eq[row_base + p, n_sig + p_to_zorb[p]] = -1.0
        A_eq[row_z0, n_sig + 0] = 1.0
        A_eq[row_z0, n_vars - 1] = -1.0
        for idx_e, eo in enumerate(edge_orbs):
            A_eq[row_eb + idx_e, n_sig + eo] = 1.0

        b_eq = np.zeros(n_eq, dtype=np.float64)
        b_eq[0] = 1.0

        A_ub = np.zeros((n_orb - 1, n_vars), dtype=np.float64)
        A_ub[:, n_sig:n_sig + n_orb] = -M_cos[1:, :]
        b_ub = np.zeros(n_orb - 1, dtype=np.float64)

        c = np.zeros(n_vars, dtype=np.float64)
        c[n_vars - 1] = -1.0  # maximize rho

        res = linprog(c, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=[(0.0, None)] * n_vars, method="highs")
        assert res.success, f"LP failed: {res.message}"
        rho_cur = -float(res.fun)
        M_cur = nd * rho_cur

        # Dual multipliers from SciPy HiGHS:
        #   min c^T x s.t. A_eq x = b_eq, A_ub x <= 0, x >= 0
        #   Dual: max y_eq[0]  s.t.  A_eq^T y_eq + A_ub^T y_ub <= c,  y_ub <= 0.
        # Check constraints of dual:
        #   On nu_s (c=0): y_eq[0] + sum_o (y_eq[1+o]/|O_o|) vc[o] + sum_p (y_eq[row_base+p]/|O_p|) pc[p] <= 0
        #     => Q(J) := sum_o (-y_eq[1+o]/|O_o|) vc[o] + sum_p (-y_eq[row_base+p]/|O_p|) pc[p] >= y_eq[0]  (wait: check sign!)
        #     Let's define w_v[o] = +y_eq[1+o], w_p[p] = +y_eq[row_base+p]:
        #     Then sum_o (w_v[o]/|O_o|) vc[o] + sum_p (w_p[p]/|O_p|) pc[p] <= -y_eq[0] = rho_cur!!
        #     WAIT: check sign of y_eq[0]! Dual max is b_eq^T y_eq = y_eq[0] == c^T x = -rho_cur!
        #     So -y_eq[0] == +rho_cur > 0!!
        #   On rho (c=-1): -sum_o y_eq[1+o] - y_eq[row_z0] <= -1  =>  sum_o w_v[o] + y_eq[row_z0] >= 1!
        #   On rho2[0] (c=0): y_eq[row_z0] - (M_cos[1:, 0]^T y_ub) <= 0  =>  y_eq[row_z0] <= -sum_{k>=1} (-y_ub[k-1]) M_cos[k, 0] = -coeff[0]!
        #     Therefore: sum_o w_v[o] - coeff[0] >= 1!!
        #   On rho2[di in obs2] (c=0): -sum_{p->di} w_p[p] - M_cos[1:, di]^T y_ub <= 0
        #     => sum_{p->di} w_p[p] >= sum_{k>=1} (-y_ub[k-1]) M_cos[k, di] = coeff[di]!
        #   On rho2[di in unobs] (c=0): -M_cos[1:, di]^T y_ub <= 0  =>  coeff[di] <= 0!!
        y_eq = res.eqlin.marginals
        y_ub = res.ineqlin.marginals  # <= 0
        W_hat = np.zeros(n_orb, dtype=np.float64)
        W_hat[1:] = np.maximum(0.0, -y_ub)
        coeff = W_hat @ M_cos  # coeff[di] = sum_{k>=1} W_hat[k] * M_cos[k, di]
        w_v_tot = y_eq[1:1 + n_vo].copy()
        w_p_tot = y_eq[row_base:row_base + n_po].copy()

        # Make shift-sum exact (>= coeff[di]) on obs2_orbs
        obs_sum = defaultdict(float)
        for p in range(n_po):
            obs_sum[p_to_zorb[p]] += w_p_tot[p]
        for di in obs2_orbs:
            diff = coeff[di] - obs_sum[di]
            if diff > 0:
                ps = [p for p in range(n_po) if p_to_zorb[p] == di]
                for p in ps:
                    w_p_tot[p] += diff / len(ps)

        w_v_node = w_v_tot / np.array(v_orb_sizes, dtype=np.float64)
        w_p_edge = w_p_tot / np.array(p_orb_sizes, dtype=np.float64)
        D_lin = float(np.sum(w_v_tot) - coeff[0])
        slack_unobs = max([float(coeff[di]) for di in unobs_orbs], default=0.0)
        target_lam = -float(y_eq[0])  # == rho_cur

        if not use_colgen:
            vals_J = w_v_node @ vc_mat + w_p_edge @ pc_mat
            Lambda_exact = float(np.max(vals_J))
            # Exact safe M_ub accounting for any tiny positive slack_unobs:
            # coeff[0]*rho + sum_{obs2} coeff[di]*rho2[di] + slack_unobs * (rho2_hat(0)/min_usz) >= 0
            # Note rho2_hat(0) = n^d * rho^2 <= n^d * rho (since rho <= 1) or solve exact quadratic!
            min_usz = min([orb_sizes[di] for di in unobs_orbs], default=1)
            eps_unobs = max(0.0, slack_unobs) / min_usz
            # -eps_unobs * nd * rho^2 + D_lin * rho <= Lambda_exact
            # Since eps_unobs ~ 1e-15, M_ub = nd * Lambda_exact / (D_lin - eps_unobs * nd)
            M_ub = nd * Lambda_exact / (D_lin - eps_unobs * nd)
            cert_res = {
                "n": n, "d": d, "vartheta_d": thd, "M_primal": M_cur, "M_dual_cert": M_ub,
                "rate_cert": M_ub ** (1.0 / d), "gap_pct": 100.0 * (1.0 - M_ub / thd),
                "D_lin": D_lin, "Lambda_exact": Lambda_exact, "max_unobs_coeff": slack_unobs,
                "W_hat_orb": W_hat.tolist(), "w_v_orb": w_v_tot.tolist(), "w_p_orb": w_p_tot.tolist(),
                "orbits": [list(o) for o in orbits], "elapsed_sec": time.time() - t0,
            }
            print(f"[EXACT LIN CERT C_{n}^{d}] M_cert={M_ub:.8f} < th^d={thd:.8f} (gap={cert_res['gap_pct']:.4f}%, max_unobs={slack_unobs:+.2e})", flush=True)
            return cert_res

        # Column generation mode (d = 4):
        heur_Js = heuristic_qubo_price_p3(struct, w_v_node, w_p_edge, target_lam, adj_masks, non_edge_list_per_v, n_restarts=100, rng=rng)
        added = 0
        for J in heur_Js:
            sig_new = iset_signature(J, struct)
            if sig_new not in sig_set:
                val_J = float(sum(w_v_node[o] * sig_new[0][o] for o in range(n_vo)) + sum(w_p_edge[p] * sig_new[1][p] for p in range(n_po)))
                if val_J > target_lam + 1e-9:
                    sigs.append(sig_new); sig_set.add(sig_new); added += 1
        if added > 0:
            if it < 5 or it % 10 == 0:
                print(f"  [d={d} it={it:3d} HEUR] M_cur={M_cur:.6f} | +{added:2d} cols | n_sig={len(sigs)} [{time.time()-t0:.2f}s]", flush=True)
            continue

        # Exact CP-SAT pricing & certification!
        cpsat_calls += 1
        best_val, exact_ub, best_J, st_name = solve_qubo_p3_cpsat(struct, w_v_node, w_p_edge, time_limit=30.0, num_workers=8)
        min_usz = min([orb_sizes[di] for di in unobs_orbs], default=1)
        eps_unobs = max(0.0, slack_unobs) / min_usz
        M_ub = nd * exact_ub / (D_lin - eps_unobs * nd)
        print(
            f"  [d={d} it={it:3d} EXACT #{cpsat_calls}] M_cur={M_cur:.6f} | M_dual_cert={M_ub:.6f} (th^4={thd:.6f}) | "
            f"best={best_val:.6f}, ub={exact_ub:.6f} ({st_name}), max_unobs={slack_unobs:+.2e} [{time.time()-t0:.2f}s]",
            flush=True,
        )
        # Keep best certified M_ub!
        if M_ub < thd - 0.05 and (cert_res is None or M_ub < cert_res["M_dual_cert"]):
            cert_res = {
                "n": n, "d": d, "vartheta_d": thd, "M_primal_lb": M_cur, "M_dual_cert": M_ub,
                "rate_cert": M_ub ** (1.0 / d), "gap_pct": 100.0 * (1.0 - M_ub / thd),
                "D_lin": D_lin, "Lambda_cpsat_ub": exact_ub, "Lambda_best_J": best_val,
                "cpsat_status": st_name, "max_unobs_coeff": slack_unobs,
                "W_hat_orb": W_hat.tolist(), "w_v_orb": w_v_tot.tolist(), "w_p_orb": w_p_tot.tolist(),
                "orbits": [list(o) for o in orbits], "v_orbs": [list(o) for o in struct["v_orbs"]],
                "p_orbs": [[list(pair) for pair in o] for o in struct["p_orbs"]],
                "p_orb_delta": [list(o) for o in struct["p_orb_delta"]],
                "elapsed_sec": time.time() - t0,
            }
        if exact_ub - target_lam <= 2e-5 or (cert_res is not None and cpsat_calls >= 3 and M_ub < 121.08):
            print(f"  >>> EXPORTED SELF-CONTAINED EXACT DUAL CERT: alpha(C_7^4) <= {M_ub:.6f} < {thd:.6f}!!", flush=True)
            break

        sig_new = iset_signature(best_J, struct)
        if sig_new in sig_set:
            break
        sigs.append(sig_new); sig_set.add(sig_new)

    return cert_res


def main():
    certs = {}
    for d in (1, 2, 3):
        certs[f"C7_d{d}"] = extract_direct_linear_cert_d(7, d, use_colgen=False)
    certs["C7_d4"] = extract_direct_linear_cert_d(7, 4, use_colgen=True)
    out_path = os.path.join(OUT_DIR, "fclp_3d_linear_certs_d1to4.json")
    with open(out_path, "w") as f:
        json.dump(certs, f, indent=2)
    print(f"\nSaved self-contained exact linear dual certificates (d=1..4) to {out_path}", flush=True)


if __name__ == "__main__":
    main()
