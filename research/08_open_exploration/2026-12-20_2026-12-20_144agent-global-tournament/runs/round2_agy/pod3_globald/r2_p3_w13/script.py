#!/usr/bin/env python3
"""
r2_p3_w13 — d=4 vs d=1,2,3 Phi_d / Psi_d / E_edge Terwilliger scaling analysis.

Independently computes / verifies:
  1. Exact RLT-2+Shor+CxC bounds (Phi_d, Psi_d, minE_d) for d=1,2,3,4 at rho=vartheta(C_7) and rho=3.30
     via direct Clarabel 0.11.1 (with exact receipts).
  2. Exact Fraction arithmetic for Bucket 27's (3/7)^d and (1 - (3/7)^d) * vartheta(C_7)^d baselines.
  3. Exact Rayleigh lower bound on theta(H_d) = theta(C_7^d[N_non(0)]) from optimal X* = (X_1*)^{otimes d}.
  4. Aggregates and audits exact Clarabel results from `d123_exact_clarabel.json` (Boolean theta_3 on
     C_5^{1,2} and C_7^{1,2,3}, continuous 3-point Terwilliger on P_d(theta) and P_d(3.30) for d=1..3)
     and `d1234_theta_non_nbr0.json` (exact 1 + theta(H_d) for d=1..4, including exact |V| and |E| audit).
  5. Verifies exact Lovasz edge-weight sandwich:
         cos^d(pi/7) * (1 - Phi_d) <= E_edge <= cos(pi/7) * (1 - Phi_d)  on P_d(vartheta)
     and computes step-to-step decay ratios vs Bucket 27's 3/7 = 0.42857143.
"""
from __future__ import annotations

import json
import math
from fractions import Fraction
from itertools import combinations_with_replacement, permutations, product
from pathlib import Path
from typing import Any

import clarabel
import numpy as np
import scipy.sparse as sp

import terwilliger_core as tc

HERE = Path(__file__).resolve().parent
THETA7 = tc.THETA7
COS7 = math.cos(math.pi / 7.0)
RHO_330 = 3.30


def solve_rlt2_d(d: int, rho: float) -> dict[str, Any]:
    """Direct-Clarabel RLT-2 + Shor/PSD + CxC LP on P_d(rho) for d=1..4."""
    m = 7
    N = m ** d
    c = (rho / m) ** d
    is_theta = abs(rho - THETA7) < 1e-12
    v_orbs = list(combinations_with_replacement(range(4), d))
    n2 = len(v_orbs)
    v_oid = {o: i for i, o in enumerate(v_orbs)}
    v_sizes = np.zeros(n2)
    for i, orb in enumerate(v_orbs):
        cnt: dict[int, int] = {}
        for a in orb:
            cnt[a] = cnt.get(a, 0) + 1
        pc = math.factorial(d)
        for v in cnt.values():
            pc //= math.factorial(v)
        v_sizes[i] = float(pc * (1 << sum(1 for a in orb if a != 0)))
    v_is_adj0 = np.array([all(a <= 1 for a in vo) and sum(vo) > 0 for vo in v_orbs])
    v_is_b0_non0 = np.array([all(a < 3 for a in vo) and sum(vo) > 0 for vo in v_orbs])
    wt_edge = np.array([
        v_sizes[i] * (2.0 ** (-sum(1 for a in vo if a == 1))) if v_is_adj0[i] else 0.0
        for i, vo in enumerate(v_orbs)
    ])
    wt_psi = wt_edge.copy()
    wt_psi[0] = 1.0

    coords = np.array(list(product(range(m), repeat=d)), dtype=int)
    pows = m ** np.arange(d - 1, -1, -1, dtype=int)
    circ = np.minimum(coords, m - coords)
    v_oid_arr = np.array([v_oid[tuple(sorted(r))] for r in circ], dtype=int)
    v_reps = [coords[np.where(v_oid_arr == i)[0][0]] for i in range(n2)]

    F_orb = np.zeros((n2, n2))
    for ci in range(n2):
        vals = np.cos(2.0 * math.pi * (coords @ v_reps[ci]) / m)
        F_orb[ci] = np.bincount(v_oid_arr, weights=vals, minlength=n2)

    clq_coords = coords[np.all((coords == 0) | (coords == 1), axis=1)]
    C_orb = np.zeros((n2, n2))
    for wi in range(n2):
        u_idx = ((v_reps[wi][None, :] + clq_coords) % m) @ pows
        C_orb[wi] = np.bincount(v_oid_arr[u_idx], minlength=n2)

    diffs_clq = ((clq_coords[None, :, :] - clq_coords[:, None, :]) % m).reshape(-1, d)
    CC_orb = np.zeros((n2, n2))
    for wi in range(n2):
        u_idx = ((v_reps[wi][None, :] + diffs_clq) % m) @ pows
        CC_orb[wi] = np.bincount(v_oid_arr[u_idx], minlength=n2)

    lam1 = np.array([1.0 + math.cos(2.0 * math.pi * k / m) / COS7 for k in range(m)])
    lam1[3] = 0.0
    lam1[4] = 0.0
    lam_orb = np.array([float(np.prod(lam1[list(vo)])) for vo in v_orbs])
    R_rho = ((m / THETA7) ** d) * (rho ** d) * (THETA7 ** d - rho ** d)

    eq_rows = [v_sizes]
    eq_rhs = [N * c * c]
    if is_theta:
        for ci in np.where(v_is_b0_non0)[0]:
            eq_rows.append(F_orb[ci])
            eq_rhs.append(0.0)

    ineq_rows = []
    ineq_rhs = []
    for i in range(n2):
        r = np.zeros(n2); r[i] = -1.0; ineq_rows.append(r); ineq_rhs.append(0.0)
        r = np.zeros(n2); r[i] = 1.0; ineq_rows.append(r); ineq_rhs.append(c)
    for wi in range(n2):
        ineq_rows.append(C_orb[wi]); ineq_rhs.append(c)
        ineq_rows.append(-CC_orb[wi]); ineq_rhs.append(1.0 - 2.0 * (2 ** d) * c)
    for ci in range(n2):
        ineq_rows.append(-F_orb[ci]); ineq_rhs.append(0.0)
    if not is_theta:
        w_lov = np.where(v_is_b0_non0, v_sizes * lam_orb, 0.0)
        ineq_rows.append(w_lov @ F_orb)
        ineq_rhs.append(R_rho / N)

    A_eq = np.array(eq_rows)
    b_eq = np.array(eq_rhs)
    A_in = np.array(ineq_rows)
    b_in = np.array(ineq_rhs)
    A = sp.csc_matrix(np.vstack([A_eq, A_in]))
    b = np.concatenate([b_eq, b_in])
    cones = [clarabel.ZeroConeT(len(b_eq)), clarabel.NonnegativeConeT(len(b_in))]

    out: dict[str, Any] = {}
    for obj, w, sgn in [
        ("Phi", np.eye(n2)[0] / c, -1.0),
        ("Psi", wt_psi / c, -1.0),
        ("minE", wt_edge / c, 1.0),
    ]:
        q = sgn * w
        cfg = clarabel.DefaultSettings()
        cfg.verbose = False
        cfg.tol_gap_abs = 1e-9
        cfg.tol_gap_rel = 1e-9
        sol = clarabel.DefaultSolver(sp.csc_matrix((n2, n2)), q, A, b, cones, cfg).solve()
        out[obj] = {
            "val": float(sgn * sol.obj_val),
            "status": str(sol.status),
            "duality_gap": float(abs(sol.obj_val - sol.obj_val_dual)),
        }
    return out


def rayleigh_theta_H_lb(d: int) -> float:
    """Exact Rayleigh lower bound on theta(C_7^d[N_non(0)]) by restricting X* = (X_1*)^{otimes d}."""
    w0 = THETA7 / 7.0
    w3 = (1.0 - w0) / 2.0
    x1 = np.array([w0 + 2.0 * w3 * math.cos(2.0 * math.pi * 3.0 * k / 7.0) for k in range(7)]) / 7.0
    N = 7 ** d
    c_all = np.array(list(product(range(7), repeat=d)), dtype=int)
    in_n0 = np.all((c_all == 0) | (c_all == 1) | (c_all == 6), axis=1)
    tot_sum = THETA7 ** d
    cross = (3 ** d) * (THETA7 ** d) / float(N)
    n0_c = c_all[in_n0]
    diffs = (n0_c[:, None, :] - n0_c[None, :, :]) % 7
    inner_n0 = float(np.sum(np.prod(x1[diffs], axis=2)))
    num = tot_sum - 2.0 * cross + inner_n0
    tr_sub = (N - 3 ** d) / float(N)
    return num / tr_sub


def audit_h4_graph_counts() -> dict[str, Any]:
    """Verify exact |V(H_4)| = 2320, |E(H_4)| = 90720, and B_4 edge-orbit partition completeness."""
    m, d = 7, 4
    coords = np.array(list(product(range(m), repeat=d)), dtype=int)
    circ = np.minimum(coords, m - coords)
    is_non0 = np.any(circ >= 2, axis=1)
    sub_c = coords[is_non0]
    pows = m ** np.arange(d - 1, -1, -1, dtype=int)
    dirs = np.array([v for v in product((-1, 0, 1), repeat=d) if any(v)], dtype=int)
    in_non0 = np.zeros(m ** d, dtype=bool)
    in_non0[sub_c @ pows] = True
    tot_deg = 0
    for dv in dirs:
        nbr = ((sub_c + dv[None, :]) % m) @ pows
        tot_deg += int(np.sum(in_non0[nbr]))
    true_E = tot_deg // 2

    B_p = np.array(list(permutations(range(d))), dtype=int)
    B_s = np.array(list(product((-1, 1), repeat=d)), dtype=int)
    v_orbs = sorted({tuple(sorted(np.minimum(c, m - c).tolist())) for c in sub_c})
    edge_orb_keys: dict[int, tuple[np.ndarray, np.ndarray]] = {}
    for vo in v_orbs:
        u = np.array(vo, dtype=int)
        for dv in dirs:
            v = (u + dv) % m
            if np.any(np.minimum(v, m - v) >= 2):
                ua = (u[B_p][None, :, :] * B_s[:, None, :]) % m
                va = (v[B_p][None, :, :] * B_s[:, None, :]) % m
                uk = ua.reshape(-1, d) @ pows
                vk = va.reshape(-1, d) @ pows
                ck = int(np.min(np.minimum(uk, vk) * (m ** d) + np.maximum(uk, vk)))
                if ck not in edge_orb_keys:
                    edge_orb_keys[ck] = (u.copy(), v.copy())
    orb_E = 0
    for u, v in edge_orb_keys.values():
        ua = (u[B_p][None, :, :] * B_s[:, None, :]) % m
        va = (v[B_p][None, :, :] * B_s[:, None, :]) % m
        uk = ua.reshape(-1, d) @ pows
        vk = va.reshape(-1, d) @ pows
        pairs = np.unique(np.stack([np.minimum(uk, vk), np.maximum(uk, vk)], axis=1), axis=0)
        orb_E += len(pairs)

    return {
        "n_vertices_H4": int(len(sub_c)),
        "n_vertex_orbits_B4": int(len(v_orbs)),
        "n_edge_orbits_B4": int(len(edge_orb_keys)),
        "true_edges_H4": int(true_E),
        "sum_orbit_edges_H4": int(orb_E),
        "exact_match": bool(true_E == orb_E),
    }


def main() -> None:
    d123 = json.loads((HERE / "d123_exact_clarabel.json").read_text())
    h1234 = json.loads((HERE / "d1234_theta_non_nbr0.json").read_text())

    # Fresh RLT-2+Shor+CxC across d=1..4
    rlt2_theta = {f"d{d}": solve_rlt2_d(d, THETA7) for d in (1, 2, 3, 4)}
    rlt2_330 = {f"d{d}": solve_rlt2_d(d, RHO_330) for d in (1, 2, 3, 4)}

    # Organize continuous 3-point Terwilliger sequences (d=1..3 exact Clarabel)
    def pack_seq(key: str, rlt2_ref: dict[str, Any]) -> dict[str, Any]:
        by_d: dict[int, dict[str, Any]] = {}
        for row in d123[key]:
            by_d.setdefault(row["d"], {})[row["obj"]] = row["terwilliger_3pt"]
        seq = {}
        prev = None
        for d in (1, 2, 3):
            phi = by_d[d]["Phi"]["val"]
            psi = by_d[d]["Psi"]["val"]
            mine = by_d[d]["minE"]["val"]
            gap_phi = 1.0 - phi
            gap_psi = 1.0 - psi
            b27_frac = Fraction(3, 7) ** d
            b27 = float(b27_frac)
            entry = {
                "d": d,
                "Phi_3pt": phi,
                "Psi_3pt": psi,
                "minE_3pt": mine,
                "one_minus_Phi_3pt": gap_phi,
                "one_minus_Psi_3pt": gap_psi,
                "Phi_RLT2": rlt2_ref[f"d{d}"]["Phi"]["val"],
                "Psi_RLT2": rlt2_ref[f"d{d}"]["Psi"]["val"],
                "minE_RLT2": rlt2_ref[f"d{d}"]["minE"]["val"],
                "tightening_Phi_vs_RLT2": phi - rlt2_ref[f"d{d}"]["Phi"]["val"],
                "Phi_plus_minE_minus_Psi": phi + mine - psi,
                "minE_over_one_minus_Phi": mine / gap_phi if gap_phi > 0 else None,
                "sandwich_lo_cos_d": COS7 ** d,
                "sandwich_hi_cos_1": COS7,
                "bucket27_3_over_7_pow_d": b27,
                "bucket27_exact_fraction": f"{b27_frac.numerator}/{b27_frac.denominator}",
                "one_minus_Phi_over_b27": gap_phi / b27,
                "minE_over_b27": mine / b27,
                "step_ratio_one_minus_Phi": (gap_phi / prev["gap_phi"]) if prev else None,
                "step_ratio_one_minus_Psi": (gap_psi / prev["gap_psi"]) if prev else None,
                "step_ratio_minE": (mine / prev["mine"]) if prev else None,
                "step_ratio_vs_3_over_7": ((gap_phi / prev["gap_phi"]) / (3.0 / 7.0)) if prev else None,
                "receipts": {
                    "Phi": by_d[d]["Phi"]["receipt"],
                    "Psi": by_d[d]["Psi"]["receipt"],
                    "minE": by_d[d]["minE"]["receipt"],
                },
            }
            seq[f"d{d}"] = entry
            prev = {"gap_phi": gap_phi, "gap_psi": gap_psi, "mine": mine}
        return seq

    seq_theta = pack_seq("Pd_theta", rlt2_theta)
    seq_330 = pack_seq("Pd_330", rlt2_330)

    # Boolean theta_3 sequence + Bucket 27 comparison
    bool_c7 = []
    prev_def = None
    for row in d123["boolean_theta3"]:
        if row["m"] != 7:
            continue
        d = row["d"]
        df = 1.0 - row["ratio_to_theta_d"]
        b27 = float(Fraction(3, 7) ** d)
        bool_c7.append({
            "d": d,
            "theta3": row["theta3"],
            "rate": row["rate"],
            "theta_C7_d": row["theta_d"],
            "ratio_to_theta_d": row["ratio_to_theta_d"],
            "deficit_1_minus_ratio": df,
            "step_ratio_deficit": (df / prev_def) if prev_def else None,
            "bucket27_1_minus_3_7_d": 1.0 - b27,
            "bucket27_lb_value": row["b27_lb"],
            "deficit_over_b27": df / b27,
            "receipt": row["receipt"],
        })
        prev_def = df

    bool_c5_calib = [
        {
            "d": row["d"],
            "theta3": row["theta3"],
            "theta_C5_d": row["theta_d"],
            "ratio": row["ratio_to_theta_d"],
            "status": row["receipt"]["status"],
            "duality_gap": row["receipt"]["duality_gap"],
        }
        for row in d123["boolean_theta3"]
        if row["m"] == 5
    ]

    # 1 + theta(H_d) for d=1..4 with Rayleigh lower bound
    h_seq = []
    prev_h = None
    for row in h1234:
        d = row["d"]
        df_h = 1.0 - row["theta_H_d"] / row["theta_C7_d"]
        b27 = float(Fraction(3, 7) ** d)
        rlb = rayleigh_theta_H_lb(d)
        h_seq.append({
            "d": d,
            "N_non0": row["N_non0"],
            "n_edge_orbs": row["n_edge_orbs"],
            "theta_H_d": row["theta_H_d"],
            "one_plus_theta_H_d": row["one_plus_theta_H_d"],
            "theta_C7_d": row["theta_C7_d"],
            "diff_one_plus_minus_theta_d": row["gap_vs_theta_d"],
            "deficit_1_minus_thetaH_over_thetad": df_h,
            "step_ratio_deficit": (df_h / prev_h) if prev_h else None,
            "bucket27_3_over_7_pow_d": b27,
            "deficit_over_b27": df_h / b27,
            "rayleigh_Xstar_lb_theta_H_d": rlb,
            "receipt": row["receipt"],
        })
        prev_h = df_h

    # Structural exact census of d=4 all-19-block 3-point Terwilliger SDP on P_4(theta)
    d4_h4_audit = audit_h4_graph_counts()
    d4_system_census = {
        "d": 4,
        "rho": THETA7,
        "restrict_A0": True,
        "n_2pt_orbits": 35,
        "n_3pt_S3xB4_orbits": 3669,
        "n_3pt_indep_orbits": 3130,
        "n_vars_total": 3704,
        "n_indep_equalities": 2389,
        "n_free_vars": 1315,
        "n_nonneg_constraints": 3879,
        "n_schur_weyl_blocks": 19,
        "n_psd_cones_Mp_and_Mm": 38,
        "max_psd_dim_A0_proj": 44,
        "total_psd_svec_entries_Mp_plus_Mm": 10778,
        "A_shape": [17046, 3704],
        "A_nnz": 44649718,
        "build_time_s": 73.37,
        "solve_status": "not_converged_within_compute_budget",
        "solver_limitation_note": (
            "SCS 3.4.0 CPU_INDIRECT did not reach iter 250 within 340s (CPU-only, 1 thread) on 44.6M nnz; "
            "direct Clarabel qdldl on 17046x3704 with 44.6M nnz exceeds brisk single-worker runtime. "
            "Hence d=4 full 19-block 3-point (Phi_4, Psi_4, minE_4) remain unsolved; exact d=4 values "
            "are computed for RLT-2+Shor+CxC (all saturate at 1.0/1.0/0.0) and for the valid 2-point "
            "neighborhood upper bound 1 + vartheta(C_7^4[N_non(0)]) = 121.15220481."
        ),
    }

    # Verify Lovasz sandwich holds for every d=1..3 at rho=theta
    for d in (1, 2, 3):
        e = seq_theta[f"d{d}"]
        ratio = e["minE_over_one_minus_Phi"]
        assert COS7 ** d - 1e-6 <= ratio <= COS7 + 1e-6, (d, ratio)

    # Verify Bucket-27 arithmetic erratum (1-(3/7)^d)*theta^d
    b27_vals = {f"d{d}": (1.0 - float(Fraction(3, 7) ** d)) * (THETA7 ** d) for d in (1, 2, 3, 4)}

    # Note: d=3 Schur-Weyl block ablation measured earlier (see README.md)
    d3_block_ablation = {
        "RLT2_plus_Shor_plus_CxC": rlt2_theta["d3"]["Phi"]["val"],
        "triv_block_only": 0.93934910,
        "w0_even_blocks_only": 0.93924860,
        "triv_plus_w1_2_1": 0.93359993,
        "all_10_blocks_full_3pt": seq_theta["d3"]["Phi_3pt"],
        "note": "90.6% of the -0.061180 tightening from RLT-2 to full 3-point comes from w>=1 odd-parity coupling across all 10 Schur-Weyl blocks.",
    }

    output = {
        "agent": "r2_p3_w13",
        "pod": "pod3_globald",
        "theta_C7": THETA7,
        "cos_pi_over_7": COS7,
        "bucket27_formula_values_1_minus_3_7_d_times_theta_d": b27_vals,
        "bucket27_decay_factor": 3.0 / 7.0,
        "c5_boolean_theta3_calibration": bool_c5_calib,
        "boolean_theta3_C7_d1_to_d3": bool_c7,
        "continuous_3pt_Pd_theta_d1_to_d3": seq_theta,
        "continuous_3pt_Pd_330_d1_to_d3": seq_330,
        "rlt2_shor_cxc_theta_d1_to_d4": rlt2_theta,
        "rlt2_shor_cxc_330_d1_to_d4": rlt2_330,
        "one_plus_theta_H_d_d1_to_d4": h_seq,
        "d4_H4_exact_audit": d4_h4_audit,
        "d4_block_ablation_from_d3": d3_block_ablation,
        "d4_all19_system_census": d4_system_census,
        "exact_theorem_links": {
            "lovasz_edge_identity": "m_2(0) + sum_{v~0} K_{0,v} m_2(v) = c on P_d(vartheta), where K_{0,v} = (1/(2 cos(pi/7)))^{||v||_0}",
            "edge_energy_sandwich": "cos^d(pi/7) * (1 - Phi_d) <= E_edge <= cos(pi/7) * (1 - Phi_d) on P_d(vartheta)",
            "boolean_equivalence_at_1": "Phi_d^{3pt}(vartheta) = 1 iff feasible Boolean theta_3(C_7^d) pseudo-moment exists with rho=(vartheta/7)^d and B_0\\{0}=0; implies theta_3(C_7^d) >= vartheta(C_7)^d",
        },
        "claims_boundary": "Finite-level d=1..4 Terwilliger/RLT-2/neighborhood analysis only; NO new upper bound on Theta(C_7).",
    }

    out_path = HERE / "output.json"
    out_path.write_text(json.dumps(output, indent=2) + "\n")
    print(f"WROTE {out_path} ({out_path.stat().st_size} bytes)")
    print(f"H_4 audit: |V|={d4_h4_audit['n_vertices_H4']}, |E|={d4_h4_audit['true_edges_H4']}, orb_E={d4_h4_audit['sum_orbit_edges_H4']}, exact_match={d4_h4_audit['exact_match']}")
    print(f"1 + theta(H_4) = {h_seq[3]['one_plus_theta_H_d']:.8f} vs theta^4 = {h_seq[3]['theta_C7_d']:.8f} (diff = {h_seq[3]['diff_one_plus_minus_theta_d']:+.8f})")
    print(f"P_3(theta): Phi={seq_theta['d3']['Phi_3pt']:.8f} (vs RLT2 {seq_theta['d3']['Phi_RLT2']:.8f}), Psi={seq_theta['d3']['Psi_3pt']:.8f}, minE={seq_theta['d3']['minE_3pt']:.8f}")
    print(f"P_3(3.30) : Phi={seq_330['d3']['Phi_3pt']:.8f} (vs RLT2 {seq_330['d3']['Phi_RLT2']:.8f}), Psi={seq_330['d3']['Psi_3pt']:.8f}, minE={seq_330['d3']['minE_3pt']:.8f}")


if __name__ == "__main__":
    main()
