#!/usr/bin/env python3
r"""Move 140 Track 3 — m=4 Even-Parity r in {0,2,4} & mult==1 Sym-Block Ablation
(Conjecture 120.3) + Constant-Type Greedy/Turan vs Marton Benchmark Across Five Pentagons.

  Part 3A:
    - Exact m=4 Schur-Weyl block subsets on C_5^{\boxtimes 4}:
      * all (r in {0..4}, 16 blocks) — calibration: TH'+Gal=0.364607, N_++TH'+Gal=0.403046
      * r in {0, 2, 4} (all even-r blocks)
      * r in {0, 2, 4} & mult == 1 ONLY (totally symmetric blocks)
      * r in {0, 4} (pure even/odd)
      * r in {0, 2, 4} excl r=2 mult>1 (i.e. {0, 4} + r=2 mult==1!)
      * r in {0, 1, 3, 4} (drop r=2)
      * r in {0, 1, 2, 3} (drop r=4)
    - Tested under TH'+Gal, N_+(u1)+TH'+Gal, and N_+(u1+u2)+TH'+Gal.

  Part 3B:
    - For C_5_unw, P_star, P_R, P_tiny, P_pair at exact Lovasz p_opt:
      * Marton lambda(C_5, p_opt) = ln theta_w(P) - sum p_i ln w_i
      * Exact greedy/Turan lower bound C_GV(C_5; p_opt) = min_{Q on closed edges, Q_1=Q_2=p_opt} I_Q(X; Y)
        (calibration: C_GV(C_5; Unif) = ln(5/3) = 0.51082562)
      * Spacer-injectivity entropy bound (for P_star, P_R, P_pair)
      * Gap to Track 1's best finite-power rate (read from track1_results.json if present).
"""
from __future__ import annotations

import json
import math
import sys
import time
import warnings
from pathlib import Path

import cvxpy as cp
import numpy as np
import scipy.sparse as sp

REPO_ROOT = Path(__file__).resolve().parents[4]
M138_CHECKS = REPO_ROOT / "research/08_open_exploration/2027-01-01_move138-schur-weyl-c5-4-dual-nplus-c7-th3-envelope-and-h7-quotients/checks"
sys.path.insert(0, str(M138_CHECKS))
import check_track1_schur_weyl_c5_4_dual_and_nplus as m138_t1  # noqa: E402

CAMPAIGN_DIR = Path(__file__).resolve().parents[1]
OUT_JSON = CAMPAIGN_DIR / "data" / "track3_results.json"
TRACK1_JSON = CAMPAIGN_DIR / "data" / "track1_results.json"

PENTAGONS: list[tuple[str, list[int], tuple[int, ...] | None]] = [
    ("C_5_unw", [1, 1, 1, 1, 1], None),
    ("P_star", [359, 19, 8, 8, 348], (1, 2, 3)),
    ("P_R", [327, 316, 8, 8, 19], (2, 3, 4)),
    ("P_tiny", [2, 2, 2, 2, 3], None),
    ("P_pair", [10, 1, 1, 1, 10], (1, 2, 3)),
]


def solve_m4_subset(
    m4: dict[str, object],
    blk_subset: list[dict[str, object]],
    use_u1: bool,
    use_u2: bool,
) -> dict[str, object]:
    n_orb = int(m4["n_orb"])
    D_triv = m4["D_triv"]
    orb_size = np.array(m4["orb_size"], dtype=np.float64)
    col_sc = np.sqrt(orb_size)
    inv_sc = 1.0 / col_sc
    inv_diag = sp.diags(inv_sc)
    target_sum = 25.0

    y = cp.Variable(n_orb)
    cons = [y >= 0]
    for b in blk_subset:
        d_b = int(b["dim"])
        Bb = cp.reshape((b["P_mat"] @ inv_diag) @ y, (d_b, d_b), order="C")
        if b["is_triv"]:
            dt = (D_triv @ inv_diag) @ y
            A0 = cp.vstack([
                cp.hstack([cp.Constant(np.array([[1.0]])), cp.reshape(dt, (1, d_b), order="C")]),
                cp.hstack([cp.reshape(dt, (d_b, 1), order="C"), Bb]),
            ])
            cons.append(A0 >> 0)
        else:
            cons.append(Bb >> 0)
    G_M5 = m4["M5_d"] @ (m4["E_d"] @ inv_diag)
    G_tM5 = m4["tM5_d"] @ (m4["E_d"] @ inv_diag)
    cons.append(G_M5 @ y == 1.0)
    cons.append(G_tM5 @ y == 1.0)

    c1 = None
    if use_u1:
        c1 = (m4["A_nplus_1"] @ inv_diag) @ y <= 0.0
        cons.append(c1)
    c2 = None
    if use_u2:
        c2 = (m4["A_nplus_2"] @ inv_diag) @ y <= 1.0
        cons.append(c2)

    c_vz = (m4["w_var_z0"] * inv_sc) / target_sum
    t0 = time.perf_counter()
    prob = cp.Problem(cp.Minimize(c_vz @ y), cons)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8, max_iter=300)
    dt = time.perf_counter() - t0
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), f"status={prob.status}"
    vz = float(c_vz @ np.asarray(y.value, dtype=np.float64))
    u1_act = int(np.sum(np.asarray(c1.dual_value) > 1e-6)) if c1 is not None else 0
    u2_act = int(np.sum(np.asarray(c2.dual_value) > 1e-6)) if c2 is not None else 0
    return {
        "Var_z0": vz,
        "Var_z0_per_m": vz / 4.0,
        "status": str(prob.status),
        "solve_s": round(dt, 3),
        "u1_active": u1_act,
        "u2_active": u2_act,
    }


def part_3a_even_parity_ablation() -> dict[str, object]:
    m4 = m138_t1.build_schur_weyl_c5(4)
    blocks = list(m4["blocks"])
    blk_summary = [
        {
            "r": int(b["r"]),
            "cas_ev": int(b["cas_ev"]),
            "cas_od": int(b["cas_od"]),
            "mult": int(b["mult"]),
            "dim": int(b["dim"]),
            "is_triv": bool(b["is_triv"]),
        }
        for b in blocks
    ]

    subsets = [
        ("all", lambda b: True),
        ("r_in_{0,2,4}", lambda b: b["r"] in (0, 2, 4)),
        ("r_in_{0,2,4}_mult1", lambda b: b["r"] in (0, 2, 4) and b["mult"] == 1),
        ("r_in_{0,4}_plus_r2_mult1", lambda b: b["r"] in (0, 4) or (b["r"] == 2 and b["mult"] == 1)),
        ("r_in_{0,4}", lambda b: b["r"] in (0, 4)),
        ("r_in_{0,4}_plus_r2_ev_sym", lambda b: b["r"] in (0, 4) or (b["r"] == 2 and b["cas_ev"] == 2)),
        ("r_in_{0,4}_plus_r2_od_sym", lambda b: b["r"] in (0, 4) or (b["r"] == 2 and b["cas_od"] == 2)),
        ("r_in_{0,4}_plus_r2_sym_sym", lambda b: b["r"] in (0, 4) or (b["r"] == 2 and b["cas_ev"] == 2 and b["cas_od"] == 2)),
        ("r_in_{0,4}_plus_r2_alt_alt", lambda b: b["r"] in (0, 4) or (b["r"] == 2 and b["cas_ev"] < 2 and b["cas_od"] < 2)),
        ("r_in_{0,1,3,4}", lambda b: b["r"] in (0, 1, 3, 4)),
        ("r_in_{0,1,2,3}", lambda b: b["r"] in (0, 1, 2, 3)),
        ("r_in_{0,2}", lambda b: b["r"] in (0, 2)),
    ]

    rows = []
    for label, pred in subsets:
        sub = [b for b in blocks if pred(b)]
        if not any(b["is_triv"] for b in sub):
            continue
        r_thp = solve_m4_subset(m4, sub, use_u1=False, use_u2=False)
        r_u1 = solve_m4_subset(m4, sub, use_u1=True, use_u2=False)
        r_u12 = solve_m4_subset(m4, sub, use_u1=True, use_u2=True)
        row = {
            "label": label,
            "n_blocks": len(sub),
            "total_dim_sq": int(sum(b["dim"] ** 2 for b in sub)),
            "THp_Gal": r_thp,
            "Nplus_u1": r_u1,
            "Nplus_u1u2": r_u12,
        }
        rows.append(row)
        print(f"  {label:28s} ({len(sub):2d} blks): TH'={r_thp['Var_z0']:.6f} | "
              f"N+(u1)={r_u1['Var_z0']:.6f} (u1={r_u1['u1_active']:3d}) | "
              f"N+(u1u2)={r_u12['Var_z0']:.6f} (u1={r_u12['u1_active']:3d}, u2={r_u12['u2_active']:2d})",
              flush=True)
        if label == "all":
            assert abs(r_thp["Var_z0"] - 0.364607) < 1e-4, f"all TH' mismatch: {r_thp['Var_z0']}"
            assert abs(r_u12["Var_z0"] - 0.403046) < 1e-4, f"all N+ mismatch: {r_u12['Var_z0']}"

    return {"blocks": blk_summary, "ablation": rows}


def h_bin_nat(p: np.ndarray) -> float:
    return float(-sum(float(x) * math.log(float(x)) for x in p if x > 1e-15))


def compute_theta_w_and_p_opt(w: list[int]) -> tuple[float, np.ndarray]:
    wn = np.array(w, dtype=np.float64)
    s = np.sqrt(np.outer(wn, wn))
    X = cp.Variable((5, 5), PSD=True)
    cons = [cp.trace(X) == 1.0]
    for i in range(5):
        for j in range(i + 1, 5):
            if min(abs(i - j), 5 - abs(i - j)) == 1:
                cons.append(X[i, j] == 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(cp.multiply(s, X))), cons)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11)
    assert prob.status == cp.OPTIMAL
    tw = float(prob.value)
    p_opt = np.array([float(X.value[i, i]) for i in range(5)], dtype=np.float64)
    p_opt = np.maximum(p_opt, 1e-15)
    p_opt /= float(np.sum(p_opt))
    return tw, p_opt


def compute_c_gv(p: np.ndarray) -> float:
    """Exact greedy/Turan (Gilbert-Varshamov) constant-type lower bound on C_5:
    C_GV(C_5; p) = min_{Q on closed edges, Q_1 = Q_2 = p} I_Q(X; Y)
                 = 2 H(p) - max_{Q on closed edges, Q_1 = Q_2 = p} H(Q).
    """
    pairs = [(i, j) for i in range(5) for j in range(5) if min(abs(i - j), 5 - abs(i - j)) <= 1]
    q = cp.Variable(len(pairs), nonneg=True)
    cons = [cp.sum(q) == 1.0]
    for i in range(5):
        r_idx = [k for k, (a, _) in enumerate(pairs) if a == i]
        c_idx = [k for k, (_, b) in enumerate(pairs) if b == i]
        cons.append(cp.sum(q[r_idx]) == float(p[i]))
        cons.append(cp.sum(q[c_idx]) == float(p[i]))
    # Maximize sum entr(q) = H(Q)
    prob = cp.Problem(cp.Maximize(cp.sum(cp.entr(q))), cons)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE)
    h_q = float(prob.value)
    return 2.0 * h_bin_nat(p) - h_q


def spacer_injectivity_nat(p: np.ndarray, spacers: tuple[int, ...]) -> float:
    """Upper bound on C(C_5; p) via injectivity on spacer coordinates + binary choice on 2-symbol bg:
    Wait: for each word of type p, there are k*p_sp spacer positions; keeping only {spacer values, positions}
    gives rate <= H(p_0+p_4, p_{s1}, p_{s2}, p_{s3})!
    """
    sp_set = set(spacers)
    p_bg = float(sum(p[i] for i in range(5) if i not in sp_set))
    parts = [p_bg] + [float(p[i]) for i in spacers]
    return h_bin_nat(np.array(parts, dtype=np.float64))


def part_3b_type_capacity() -> dict[str, object]:
    best_t1: dict[str, dict[str, object]] = {}
    if TRACK1_JSON.exists():
        with TRACK1_JSON.open() as f:
            t1 = json.load(f)
        for rec in t1.get("part_1a_full_and_sparse", []) + t1.get("part_1b_cyclic_orbits", []):
            nm = rec["pentagon"]
            if nm not in best_t1 or rec["rate"] > best_t1[nm]["rate"]:
                best_t1[nm] = rec

    rows = []
    for name, w, spacers in PENTAGONS:
        tw, p_opt = compute_theta_w_and_p_opt(w)
        ln_tw = math.log(tw)
        e_ln_w = float(sum(float(p_opt[i]) * math.log(float(w[i])) for i in range(5)))
        lam_marton = ln_tw - e_ln_w
        c_gv = compute_c_gv(p_opt)
        inj = spacer_injectivity_nat(p_opt, spacers) if spacers is not None else None
        if name == "C_5_unw":
            assert abs(c_gv - math.log(5.0 / 3.0)) < 1e-6, f"Unif C_GV mismatch: {c_gv}"
        t1_rec = best_t1.get(name)
        t1_rate = float(t1_rec["rate"]) if t1_rec else None
        t1_gap_nat = (ln_tw - math.log(t1_rate)) if t1_rate is not None else None
        row = {
            "name": name,
            "w": w,
            "theta_w": tw,
            "p_opt": [float(x) for x in p_opt],
            "H_p_opt_nat": h_bin_nat(p_opt),
            "E_ln_w": e_ln_w,
            "marton_lambda_nat": lam_marton,
            "C_GV_nat": c_gv,
            "marton_minus_GV_nat": lam_marton - c_gv,
            "spacer_inj_nat": inj,
            "inj_minus_marton_nat": (inj - lam_marton) if inj is not None else None,
            "track1_best_mode": (f"k={t1_rec['k']} {t1_rec['mode']}" if t1_rec else None),
            "track1_best_rate": t1_rate,
            "track1_gap_to_theta_nat": t1_gap_nat,
        }
        rows.append(row)
        print(f"  {name:7s}: th={tw:.6f} | Marton={lam_marton:.6f} | C_GV={c_gv:.6f} "
              f"(M-GV={lam_marton-c_gv:.6f}) | inj={f'{inj:.6f}' if inj is not None else '  -     '} "
              f"| T1={f'{t1_rate:.6f}' if t1_rate else '  -  '} (gap={f'{t1_gap_nat:.6f}' if t1_gap_nat else '-'})")
    return {"pentagons": rows}


def main() -> None:
    t0 = time.perf_counter()
    print("=== Move 140 Track 3: m=4 Even-Parity Ablation & Constant-Type C_GV vs Marton ===")

    print("\nPart 3A: Exact m=4 Schur-Weyl Parity & mult==1 Ablation:")
    p3a = part_3a_even_parity_ablation()

    print("\nPart 3B: Constant-Type C_GV(C_5; p_opt) vs Marton lambda(C_5, p_opt):")
    p3b = part_3b_type_capacity()

    out = {
        "total_s": time.perf_counter() - t0,
        "part_3a_m4_parity_ablation": p3a,
        "part_3b_type_capacity": p3b,
    }
    with OUT_JSON.open("w") as f:
        json.dump(out, f, indent=2, allow_nan=False)
    print(f"\nTrack 3 DONE in {out['total_s']:.2f}s -> {OUT_JSON}")


if __name__ == "__main__":
    main()
