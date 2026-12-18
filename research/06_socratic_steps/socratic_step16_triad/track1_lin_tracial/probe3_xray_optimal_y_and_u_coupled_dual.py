r"""Track 1 — Probe 3: Exact CLARABEL CoreLP X-Ray of Optimal Dual y*(x) on r=4 and r=6 DenseV!

Inspects:
  1. Exact nonzero support of CoreLP y*(x) on r=4 DenseV shears (why was sum(y_0) == 1.0000?!).
  2. Exact CLARABEL CoreLP on ALL 4 worst r=6 DenseV shears from Step 15 probe7 (comparing exact
     vartheta'_Core(G(M)) vs bar_vartheta^3 = 9.3928 vs F_0^6 = 15.1149!).
  3. Layer ablation on r=4 and r=6 DenseV:
     - Full CoreLP (all layers g = 0, 1, 2, 3)
     - Nonzero-layer-only CoreLP (y_0(x) == 0 for x != 0!)
     - Layer-0-only CoreLP (when c*u notin Z)
     - Single-nonzero-layer CoreLP (e.g. ONLY g=3, or ONLY g=0,3)
  4. Exact optimal PRIMAL mu*(z) on Z(M) (the dual variables of CoreLP = optimal Schrijver primal
     independent-set surrogate on G(M)!): WHERE does mu*(z) concentrate inside Z(M) — on <u >,
     on u-cosets, on low-weight holes, or spread across Z(M)?!
  5. Exact B_3-column capacity check on r=6 DenseV (if th'_Core(G(M)) < bar_vartheta^3 = 9.3928,
     that PROVES m_3 <= 2 analytically for those shears!!).
"""

from __future__ import annotations

import json
import math
import sys
from itertools import product
from pathlib import Path

import cvxpy as cp
import numpy as np

OUT_DIR = Path("/home/callard/shannon/research/06_socratic_steps/socratic_step16_triad/track1_lin_tracial")
TRACK1_S14 = Path("/home/callard/shannon/research/06_socratic_steps/socratic_step14_triad/track1_core_l1")
sys.path.insert(0, str(TRACK1_S14))
from exp1_attack1a_l2l4_tiling_xray import build_soft_tile_and_core, gf7_rank_and_rref

Q = 7
BETA0 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VBAR7 = 1.0 + 2.0 * BETA0
TH7 = 7.0 / VBAR7
F0 = TH7 * TH7 / 7.0
COS7 = np.array([math.cos(2.0 * math.pi * k / 7.0) for k in range(7)], dtype=np.float64)
U1 = (1.0 + 2.0 * BETA0 * COS7[1]) / VBAR7
U2 = (1.0 + 2.0 * BETA0 * COS7[2]) / VBAR7
MU_HAT = np.array([1.0, U1, U2, 0.0, 0.0, U2, U1], dtype=np.float64)
M_H5 = np.array([[1, 1], [2, 4]], dtype=np.int64)


def solve_core_lp_ablations(M: np.ndarray, u: np.ndarray, lab: str, print_support: bool = False):
    data = build_soft_tile_and_core(M)
    r, N = data["r"], data["N"]
    coords, pows = data["coords"], data["pows"]
    Z_mask, core_idx, core_w = data["Z_mask"], data["core_idx"], data["core_w"]
    neg_idx = ((-coords) % Q) @ pows
    pos_z = np.array([i for i in range(1, N) if Z_mask[i] and i < int(neg_idx[i])], dtype=np.int64)
    pos_cm = np.array([int(idx) < int(neg_idx[int(idx)]) for idx in core_idx], dtype=bool)
    pos_ci = core_idx[pos_cm]
    pos_cw = core_w[pos_cm]
    C_cz = 2.0 * COS7[(coords[pos_ci] @ coords[pos_z].T) % Q]
    gam_ci = (coords[pos_ci] @ u) % Q
    gam_abs_ci = np.minimum(gam_ci, Q - gam_ci)

    # Full CoreLP (also recover dual variable = optimal primal measure mu*(z) on pos_z!)
    y = cp.Variable(len(pos_ci), nonneg=True)
    con_z = (1.0 + C_cz.T @ y <= 0.0)
    prob = cp.Problem(cp.Minimize(1.0 + 2.0 * cp.sum(y)), [con_z])
    prob.solve(solver=cp.CLARABEL)
    val_full = float(prob.value)
    y_val = np.maximum(0.0, y.value)
    dual_z = np.maximum(0.0, con_z.dual_value)  # sum(dual_z) * 2? Wait: dual of 1 + C^T y <= 0 has sum(dual_z) = val_full - 1?
    # Verify KKT!
    # Lagrangian: 1 + 2 sum(y) + lam^T (1 + C^T y) = (1 + sum(lam)) + (2*1 + C lam)^T y
    # So min_y gives 1 + sum(lam) = val_full, and 2 + (C lam)_i >= 0!
    lam_sum = float(np.sum(dual_z))
    assert abs((1.0 + lam_sum) - val_full) < 1e-5, f"Dual mismatch: {1+lam_sum} vs {val_full}"
    mu_z = dual_z / max(lam_sum, 1e-30)  # normalized probability on pos_z (each represents +-z pair)

    # Check support of y_val and mu_z
    n_supp_y = int(np.sum(y_val > 1e-6))
    n_supp_z = int(np.sum(mu_z > 1e-6))
    layer_y_mass = {g: float(2.0 * np.sum(y_val[gam_abs_ci == g])) for g in [0, 1, 2, 3]}
    layer_y_cnt = {g: int(np.sum((gam_abs_ci == g) & (y_val > 1e-6))) for g in [0, 1, 2, 3]}

    # Check how much of mu_z sits on <u > (c*u for c=1,2,3)!
    u_idxs = [int(((c * u) % Q) @ pows) for c in [1, 2, 3]]
    mu_on_u = {}
    for c_i, uidx in enumerate(u_idxs, start=1):
        uidx_canon = min(uidx, int(neg_idx[uidx]))
        matches = np.where(pos_z == uidx_canon)[0]
        mu_on_u[c_i] = float(mu_z[matches[0]]) if len(matches) > 0 else 0.0

    # Check how much of mu_z sits in Z(M0) vs Z(M) \ Z(M0)!
    t = r // 2
    M0 = np.kron(np.eye(t, dtype=np.int64), M_H5) % Q
    Z0_mask = build_soft_tile_and_core(M0)["Z_mask"]
    mu_in_Z0 = float(np.sum(mu_z[Z0_mask[pos_z]]))

    # Layer ablations!
    ablation = {}
    for ab_name, allowed_g in [
        ("g!=0_only", {1, 2, 3}),
        ("g=0_only", {0}),
        ("g=0,3_only", {0, 3}),
        ("g=1_only", {1}),
        ("g=2_only", {2}),
        ("g=3_only", {3}),
    ]:
        mask = np.isin(gam_abs_ci, list(allowed_g))
        if not np.any(mask):
            ablation[ab_name] = None
            continue
        ya = cp.Variable(int(np.sum(mask)), nonneg=True)
        pa = cp.Problem(cp.Minimize(1.0 + 2.0 * cp.sum(ya)), [1.0 + C_cz[mask].T @ ya <= 0.0])
        pa.solve(solver=cp.CLARABEL)
        if pa.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE) and pa.value is not None:
            ablation[ab_name] = float(pa.value)
        else:
            ablation[ab_name] = "INFEAS"

    print(
        f"\n  [{lab}] r={r}, |Z|={int(np.sum(Z_mask))}, |Core|={len(core_idx)}, F0^r={F0**r:.4f} | "
        f"th'_Core={val_full:.5f} ({val_full/F0**r:.4f} F0^r, vs vbar^{t}={VBAR7**t:.4f})"
    )
    print(f"    y* supp={n_supp_y}/{len(pos_ci)} pairs | per-layer mass (2*sum): { {k: round(v, 4) for k, v in layer_y_mass.items()} } | cnt: {layer_y_cnt}")
    print(f"    mu* supp={n_supp_z}/{len(pos_z)} pairs | mu* on [u,2u,3u]={ {k: round(v, 4) for k, v in mu_on_u.items()} } | mu* in Z(M0)={100*mu_in_Z0:.1f}%")
    print(f"    Ablations: { {k: (round(v, 5) if isinstance(v, float) else v) for k, v in ablation.items()} }")

    if print_support:
        top_idx = np.argsort(-y_val)[:12]
        print("    Top nonzero y* modes (x, xM, |x.u|, w(x), y*(x), y*/w):")
        for idx in top_idx:
            if y_val[idx] < 1e-6:
                break
            x = coords[pos_ci[idx]]
            xM = (x @ M) % Q
            print(f"      x={x.tolist()} xM={xM.tolist()} |x.u|={int(gam_abs_ci[idx])} w={pos_cw[idx]:.4f} y*={y_val[idx]:.4f} y*/w={y_val[idx]/pos_cw[idx]:.2f}")
        top_z = np.argsort(-mu_z)[:8]
        print("    Top primal mu* holes (z, in_Z0, c_u?, mu*(z)):")
        for idx in top_z:
            if mu_z[idx] < 1e-4:
                break
            z = coords[pos_z[idx]]
            in0 = bool(Z0_mask[pos_z[idx]])
            # Check if z is a multiple of u
            cu_str = ""
            for c in range(1, Q):
                if np.array_equal(z, (c * u) % Q):
                    cu_str = f"={c}u"
            print(f"      z={z.tolist()} in_Z0={in0} {cu_str:4s} mu*={mu_z[idx]:.4f}")

    return {
        "r": r, "nZ": int(np.sum(Z_mask)), "nCore": len(core_idx), "F0r": F0**r,
        "thp_core": val_full, "ratio_F0r": val_full / (F0**r),
        "n_supp_y": n_supp_y, "n_supp_z": n_supp_z,
        "layer_y_mass": layer_y_mass, "layer_y_cnt": layer_y_cnt,
        "mu_on_u": {str(k): v for k, v in mu_on_u.items()}, "mu_in_Z0": mu_in_Z0,
        "ablation": ablation,
    }


def main():
    print("=== PROBE 3: EXACT CLARABEL CoreLP X-RAY & LAYER ABLATIONS ON r=4 & r=6 DenseV ===", flush=True)
    M0_4 = np.kron(np.eye(2, dtype=np.int64), M_H5) % Q
    M0_6 = np.kron(np.eye(3, dtype=np.int64), M_H5) % Q
    v4 = np.array([1, 3, 1, 3], dtype=np.int64)

    out = {}
    # 2 r=4 cases with detailed support printout
    for u_list in [[5, 6, 3, 2], [1, 6, 5, 3]]:
        u = np.array(u_list, dtype=np.int64)
        M = (M0_4 + np.outer(u, v4)) % Q
        out[f"r4_{u_list}"] = solve_core_lp_ablations(M, u, f"r4 u={u_list}", print_support=True)

    # ALL 4 worst r=6 DenseV shears from probe7!
    with open("/home/callard/shannon/research/06_socratic_steps/socratic_step15_thm14_1_proof/probe7_densev_out.json") as f:
        p7 = json.load(f)
    for vb_str, vb in [("(1, 3)", (1, 3)), ("(1, 4)", (1, 4)), ("(1, 5)", (1, 5)), ("(1, 6)", (1, 6))]:
        u = np.array(p7["r6_bbad"][vb_str]["min"]["u"], dtype=np.int64)
        v = np.array(list(vb) * 3, dtype=np.int64)
        M = (M0_6 + np.outer(u, v)) % Q
        out[f"r6_min_{vb_str}"] = solve_core_lp_ablations(M, u, f"r6 min v={vb_str}^3", print_support=(vb == (1, 3)))

    # Also test a median r=6 (1,3) shear (where u might or might not be in Z)
    u_med = np.array(p7["r6_bbad"]["(1, 3)"]["median"]["u"], dtype=np.int64)
    M_med = (M0_6 + np.outer(u_med, np.array([1, 3] * 3, dtype=np.int64))) % Q
    out["r6_med_(1,3)"] = solve_core_lp_ablations(M_med, u_med, "r6 med v=(1,3)^3", print_support=False)

    with open(OUT_DIR / "probe3_xray_optimal_y_out.json", "w") as f:
        json.dump(out, f, indent=2)
    print("\nSaved probe3_xray_optimal_y_out.json")


if __name__ == "__main__":
    main()
