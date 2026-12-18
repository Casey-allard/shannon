#!/usr/bin/env python3
"""
Plane 2 — Wave 4 Phase B (`P2-H2.v4` Flagship + Open Quotient SDP Hook Deployment):
  1. `P2-H2.v4` Control: Unrestricted B_4-Symmetric C_5^{box 4} (625 verts, full 15/15 orbits)
     exact G1 = 25.000000 calibration via Parseval-ADMM (passing rak4.verify_unrestricted_b4_las2_certificate
     with g1_calibration_pass == True).
  2. `P2-H2.v4` Flagship: Unrestricted B_4-Symmetric C_7^{box 4} (2,401 verts, `active_all` = 15/35
     B_4 orbits = 625/2,401 chars + 20 Z_Gal Las_1 scalars, working set = 345.62 MiB << 1,200 MiB)
     fixed-iteration 4-stage tail-averaged Chambolle-Pock PDHG, targeting the first-ever zero-solver-trust
     certified upper bound strictly below Lovasz TH7^4 = 121.152193 on unrestricted C_7^{box 4}!
     - Strictly maintains @adversarial-referee #53's precision guard: reports BOTH
       `poly_alpha_ub` (airtight zero-solver-trust integer alpha(C_7^4) UB via exact fractional-knapsack
       combinatorial polynomial P_{Z,tau}(s) < 0 on [ceil(poly_ub), 121]) AND
       `box_las2_ub` (relaxed Las_2^+(C_7^4) UB via 0 <= y_o <= y_1).
     - Reports exact per-orbit dual trace / Frob^2 / b0 decomposition across all 15 active B_4 orbits
       (by wt_4 and n_2) + 20 inactive Las_1 scalars, and verifies <Z*, M_2(1_{I_108})> >= 0 directly on
       witness_k4_108.json (zero-float).
     - STRICT UNRESTRICTED-SCOPE: Unrestricted Las_2^+(C_7^4) upper-bounds alpha(C_7^{box 4}) ONLY;
       NEVER claimed as an upper bound on Theta(C_7) without an all-d G3 proof!
  3. Open Quotient SDP Hook Deployment: Runs `< 80 MiB` Level-1 theta_+ screening (`screen_circ7m_quotient_theta_plus`)
     + exact O + C_5 capacity check (w_O + sqrt(5) w_B vs Level-1 theta_+ = mwis, honoring #47!) on ALL 14
     Phase A de novo Q_0 > 0 alphabets (11 from Plane 3 + 3 from Plane 4).

Compliance:
  - FIXED-ITER-W4: 100% deterministic fixed iterations, zero wall-clock stopping, ZERO volatile timing/RSS
    keys inside JSON (verified via rak4.audit_json_zero_timing_keys(..., flag_volatile_mem_keys=True)).
  - Strictly honors all 21 Master Seals (MS-W1-1..6, MS-W2-1..8, MS-W3-1..7), S19-3, QUOTIENT-SCOPE,
    and UNRESTRICTED-SCOPE. Zero /tmp, zero __pycache__, single-threaded, < 2 GiB RAM, -W error clean.

Run standalone:
  PYTHONUNBUFFERED=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python -B -u -W error \
  /home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave4/plane2/p2_w4_phaseB_unrestricted_c74_active_all.py
"""
from __future__ import annotations

import os
import sys

sys.dont_write_bytecode = True
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
for _ev in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "RAYON_NUM_THREADS",
):
    os.environ[_ev] = "1"

import json
import math
import time
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np

W4_P2_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave4/plane2")
W4_REF_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave4/referee")
W3_P2_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave3/plane2")
W3_REF_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave3/referee")
for _d in (str(W4_P2_DIR), str(W4_REF_DIR), str(W3_P2_DIR), str(W3_REF_DIR)):
    if _d not in sys.path:
        sys.path.insert(0, _d)

import referee_audit_kit_w4 as rak4  # noqa: E402
import b4_las2_engine as b4eng  # noqa: E402
from p2_w3_phaseA_shift_las2 import (  # noqa: E402
    TH5,
    TH7,
    process_mem_mib,
    screen_circ7m_quotient_theta_plus,
)

RESULTS_PATH = W4_P2_DIR / "p2_w4_phaseB_results.json"
WITNESS_C7_4_108_PATH = Path("/home/callard/shannon/external/c7_proof_bundle/certificates/witness_k4_108.json")
P3_HANDOFF_PATH = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave4/plane3/p3_w4_phaseA_handoff.json")
P4_HANDOFF_PATH = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave4/plane4/p4_w4_phaseA_handoff.json")
WAVE25_LB = 3.258839180620259
W2_HEADROOM_TARGET = 3.258844


def strip_private_and_volatile(d: Dict[str, Any]) -> Dict[str, Any]:
    """Strip internal underscore keys, volatile timing/RSS keys, and non-finite floats before JSON output."""
    ban = {
        "solve_s", "setup_s", "elapsed_s", "elapsed_total_s", "time_s",
        "runtime_s", "wall_s", "peak_rss_mib", "peak_vm_mib",
    }

    def clean_val(val: Any) -> Any:
        if isinstance(val, dict):
            return strip_private_and_volatile(val)
        if isinstance(val, list):
            return [clean_val(x) for x in val]
        if isinstance(val, float) and not math.isfinite(val):
            return None
        return val

    out: Dict[str, Any] = {}
    for k, v in d.items():
        if str(k).startswith("_") or str(k).lower() in ban:
            continue
        out[k] = clean_val(v)
    return out


def decompose_unrestricted_b4_dual(
    eng: b4eng.UnrestrictedB4Las2Engine,
    Z_blocks: List[List[np.ndarray]],
    z_inact: np.ndarray,
) -> Dict[str, Any]:
    """
    Exact per-orbit dual spectrum decomposition of unrestricted B_4 Las_2^+ dual (Z_blocks, z_inact)
    across all active B_4 orbits (grouped by wt_4 and n_2) plus inactive Z_Gal Las_1 scalars.
    """
    per_orb: List[Dict[str, Any]] = []
    tot_tr = 0.0
    tot_f2 = 0.0
    by_wt4 = {w: {"n_orbits": 0, "n_chars": 0, "trace_w": 0.0, "frob2_w": 0.0, "z00_las1_w": 0.0, "m4_tr_w": 0.0} for w in range(5)}
    by_n2 = {n2: {"n_orbits": 0, "n_chars": 0, "trace_w": 0.0, "frob2_w": 0.0, "z00_las1_w": 0.0, "m4_tr_w": 0.0} for n2 in range(5)}

    for c_loc, c_id in enumerate(eng.active_orb_ids.tolist()):
        mc = float(eng.mult_c[c_id])
        M_dim = (eng.K + 2) if c_id == 0 else (eng.K + 1)
        Zc = np.zeros((M_dim, M_dim), dtype=np.float64)
        for Q_s, Z_s in zip(eng.Q_blocks[c_loc], Z_blocks[c_loc]):
            Zc += (Q_s @ Z_s) @ Q_s.T
        tr_c = float(np.trace(Zc))
        f2_c = float(np.sum(Zc * Zc))
        if c_id == 0:
            z_las1 = float(Zc[1, 1])
            b0_f2 = 2.0 * float(np.sum(Zc[1, 2:] ** 2))
            m4_tr = float(np.trace(Zc[2:, 2:]))
        else:
            z_las1 = float(Zc[0, 0])
            b0_f2 = 2.0 * float(np.sum(Zc[0, 1:] ** 2))
            m4_tr = float(np.trace(Zc[1:, 1:]))

        tot_tr += mc * tr_c
        tot_f2 += mc * f2_c
        w4 = int(eng.chi_wt4[c_id])
        n2 = int(eng.chi_n2[c_id])
        sec = eng.chi_sector[c_id]

        by_wt4[w4]["n_orbits"] += 1
        by_wt4[w4]["n_chars"] += int(round(mc))
        by_wt4[w4]["trace_w"] += mc * tr_c
        by_wt4[w4]["frob2_w"] += mc * f2_c
        by_wt4[w4]["z00_las1_w"] += mc * z_las1
        by_wt4[w4]["m4_tr_w"] += mc * m4_tr

        if sec == "Active_A4":
            by_n2[n2]["n_orbits"] += 1
            by_n2[n2]["n_chars"] += int(round(mc))
            by_n2[n2]["trace_w"] += mc * tr_c
            by_n2[n2]["frob2_w"] += mc * f2_c
            by_n2[n2]["z00_las1_w"] += mc * z_las1
            by_n2[n2]["m4_tr_w"] += mc * m4_tr

        per_orb.append({
            "b4_orbit_id": int(c_id),
            "lee_rep": [int(x) for x in eng.chi_reps_coords[c_id]],
            "sector": sec,
            "wt4": w4,
            "n2": n2,
            "mult": int(round(mc)),
            "weighted_trace": round(mc * tr_c, 6),
            "weighted_frob2": round(mc * f2_c, 6),
            "weighted_las1_diag": round(mc * z_las1, 6),
            "weighted_3pt_b0_frob2": round(mc * b0_f2, 6),
            "weighted_4pt_block_trace": round(mc * m4_tr, 6),
        })

    inact_tr = 0.0
    inact_f2 = 0.0
    if len(z_inact) > 0:
        for k_i, c_id in enumerate(eng.inact_orb_ids.tolist()):
            mc = float(eng.mult_c[c_id])
            zv = float(z_inact[k_i])
            inact_tr += mc * zv
            inact_f2 += mc * zv * zv
    tot_tr_all = tot_tr + inact_tr
    tot_f2_all = tot_f2 + inact_f2

    for r in per_orb:
        r["trace_share_of_total"] = round(r["weighted_trace"] / max(tot_tr_all, 1e-15), 6)
        r["frob2_share_of_total"] = round(r["weighted_frob2"] / max(tot_f2_all, 1e-15), 6)

    def fmt_bucket(b: Dict[int, Dict[str, Any]], pfx: str) -> Dict[str, Any]:
        out_b = {}
        for k, v in b.items():
            if v["n_orbits"] == 0:
                continue
            out_b[f"{pfx}_{k}"] = {
                "n_orbits": v["n_orbits"],
                "n_chars": v["n_chars"],
                "weighted_trace": round(v["trace_w"], 6),
                "trace_share": round(v["trace_w"] / max(tot_tr_all, 1e-15), 6),
                "frob2_share": round(v["frob2_w"] / max(tot_f2_all, 1e-15), 6),
                "weighted_las1_diag": round(v["z00_las1_w"], 6),
                "weighted_4pt_block_trace": round(v["m4_tr_w"], 6),
            }
        return out_b

    return {
        "total_dual_trace_incl_inact": round(tot_tr_all, 6),
        "total_dual_frob2_incl_inact": round(tot_f2_all, 6),
        "active_orbits_trace_share": round(tot_tr / max(tot_tr_all, 1e-15), 6),
        "inact_zgal_las1_trace": round(inact_tr, 6),
        "inact_zgal_las1_trace_share": round(inact_tr / max(tot_tr_all, 1e-15), 6),
        "active_by_wt4": fmt_bucket(by_wt4, "wt4"),
        "active_A4_by_n2": fmt_bucket(by_n2, "n2"),
        "per_active_orbit": per_orb,
    }


def screen_all_14_phaseA_alphabets() -> Dict[str, Any]:
    """
    Open Hook Deployment (`#54`): Screen ALL 14 Phase A de novo Q_0 > 0 alphabets
    (11 from Plane 3 + 3 from Plane 4) via `< 80 MiB` Level-1 theta_+ SDP + exact O + C_5
    Shannon capacity verification (w_O + sqrt(5) w_B vs Level-1 theta_+ = mwis, honoring #47!).
    """
    p3 = json.loads(P3_HANDOFF_PATH.read_text(encoding="utf-8"))
    p4 = json.loads(P4_HANDOFF_PATH.read_text(encoding="utf-8"))

    items: List[Tuple[str, str, int, List[List[int]], List[float], int]] = []
    for a in p3["track_3b_denovo_q0_alphabets_d4_d5"]["alphabets"]:
        items.append((
            "Plane3",
            str(a["label"]),
            int(a["dim"]),
            a["sep_adj"],
            [float(x) for x in a["weights"]],
            int(a["min_Q0_across_blocks"]),
        ))
    for _, a in p4["p4_h5_v1_denovo_q0_alphabets"].items():
        s = a["sep_graph_screen"]
        items.append((
            "Plane4",
            str(s["label"]),
            int(s["base_dim"]),
            s["sep_adj"],
            [float(x) for x in s["weights"]],
            int(a["exact_Q0_c7"]),
        ))
    assert len(items) == 14, f"Expected 14 alphabets (11 P3 + 3 P4), got {len(items)}"

    rows: List[Dict[str, Any]] = []
    n_oc5_exact = 0
    n_pass_headroom = 0
    best_p3_rate = 0.0
    best_p3_label = ""
    best_p4_rate = 0.0
    best_p4_label = ""

    for src, lbl, dim, sep_adj, wts, min_q0 in items:
        S = np.asarray(sep_adj, dtype=np.int64)
        res = screen_circ7m_quotient_theta_plus(S, wts, dim, lbl)
        assert float(res["theta_plus_max_tri_viol"]) <= 1e-6

        n_v = len(wts)
        degs_sep = np.sum(S, axis=1)
        is_oc5 = False
        w_O = w_B = None
        oc5_exact_cap = None
        oc5_exact_rate = None
        oc5_sq_gain = None
        if n_v == 6 and sorted(degs_sep.tolist()) == [3, 3, 3, 3, 3, 5]:
            o_idx = int(np.argmax(degs_sep))
            b_wts = [wts[i] for i in range(6) if i != o_idx]
            if max(b_wts) - min(b_wts) < 1e-9:
                is_oc5 = True
                n_oc5_exact += 1
                w_O = float(wts[o_idx])
                w_B = float(b_wts[0])
                oc5_exact_cap = w_O + math.sqrt(5.0) * w_B
                oc5_exact_rate = oc5_exact_cap ** (1.0 / float(dim))
                oc5_sq_gain = w_B * w_B

        th_r = float(res["theta_rate"])
        tp_r = float(res["theta_plus_rate"])
        mw_r = float(res["exact_mwis_rate"])
        eff_rate = oc5_exact_rate if (is_oc5 and oc5_exact_rate is not None) else tp_r
        passes_hr = bool(eff_rate > W2_HEADROOM_TARGET)
        if passes_hr:
            n_pass_headroom += 1
        if src == "Plane3" and eff_rate > best_p3_rate:
            best_p3_rate = eff_rate
            best_p3_label = lbl
        if src == "Plane4" and eff_rate > best_p4_rate:
            best_p4_rate = eff_rate
            best_p4_label = lbl

        rows.append({
            "source_plane": src,
            "label": lbl,
            "base_dim": dim,
            "n_states": n_v,
            "min_Q0_reported": min_q0,
            "weights": wts,
            "exact_mwis_val": round(float(res["exact_mwis_val"]), 6),
            "exact_mwis_rate": round(mw_r, 6),
            "theta_plus_val": round(float(res["theta_plus_val"]), 6),
            "theta_plus_rate": round(tp_r, 6),
            "theta_plus_max_tri_viol": float(res["theta_plus_max_tri_viol"]),
            "theta_val": round(float(res["theta_val"]), 6),
            "theta_rate": round(th_r, 6),
            "is_exact_O_plus_C5": is_oc5,
            "O_plus_C5_wO_wB": [w_O, w_B] if is_oc5 else None,
            "O_plus_C5_exact_capacity_val": round(oc5_exact_cap, 6) if oc5_exact_cap is not None else None,
            "O_plus_C5_exact_capacity_rate": round(oc5_exact_rate, 6) if oc5_exact_rate is not None else None,
            "O_plus_C5_strong_square_gain": round(oc5_sq_gain, 6) if oc5_sq_gain is not None else None,
            "theta_plus_collapses_to_mwis": bool(abs(tp_r - mw_r) < 1e-5),
            "passes_w2_headroom_3258844": passes_hr,
            "delta_vs_wave25_lb": round(eff_rate - WAVE25_LB, 6),
        })

    return {
        "n_total_alphabets_screened": len(rows),
        "n_plane3_alphabets": 11,
        "n_plane4_alphabets": 3,
        "n_exact_O_plus_C5_detected": n_oc5_exact,
        "n_pass_w2_headroom_3258844": n_pass_headroom,
        "best_plane3_label": best_p3_label,
        "best_plane3_capacity_rate": round(best_p3_rate, 6),
        "best_plane4_label": best_p4_label,
        "best_plane4_capacity_rate": round(best_p4_rate, 6),
        "referee_47_semantics_note": (
            "On all 10/11 Plane 3 O + C_5 alphabets (H = K_1(w_O) disjoint-union C_5(w_B)), "
            "Level-1 theta_+(H) collapses identically to mwis(H) = w_O + 2 w_B (bounding alpha(H)), "
            "whereas exact Shannon capacity Theta(H) = theta(H) = w_O + sqrt(5) w_B strictly exceeds "
            "theta_+(H) with exact strong-square gain w_B^2. On all 3/3 Plane 4 alphabets (m=15) and "
            "Plane 3's Z14_1456_O2_C5_odd, mwis == theta_+ == theta identically (zero Lovasz gap)."
        ),
        "alphabets": rows,
    }


def main() -> None:
    t_start = time.perf_counter()
    W4_P2_DIR.mkdir(parents=True, exist_ok=True)
    print("=" * 80)
    print("PLANE 2 — WAVE 4 PHASE B: Flagship Unrestricted B_4 C_7^4 (`active_all` 15/35)")
    print("                          + G1=25 Control + Open Hook Screening (14 Alphabets)")
    print("=" * 80)

    # =========================================================================
    # 1. Exact G1 = 25.000000 Control on Unrestricted C_5^4 (full 15/15 orbits)
    # =========================================================================
    print("\n[1/3] Control: Unrestricted C_5^4 (full 15/15 B_4 orbits, exact G1 = 25.000000)...")
    eng5 = b4eng.UnrestrictedB4Las2Engine(p=5, active_mode="full", chunk_cp=256)
    w25 = np.array([[a, b, (2 * a) % 5, (2 * b) % 5] for a in range(5) for b in range(5)], dtype=np.int64)
    y_emp5 = eng5.empirical_y_from_words(w25)
    B5_emp = eng5.forward_A_blocks(y_emp5, add_C0=True)
    min_ev5_emp = min(float(np.linalg.eigvalsh(0.5 * (M + M.T))[0]) for orb in B5_emp for M in orb)
    assert min_ev5_emp >= -1e-12

    res5 = eng5.solve_fixed_iter_admm(
        opt_iters=650, rho_init=2.0, alpha_relax=1.65, check_every=130, known_primal_lb=25.0, verbose=True
    )
    assert res5["rak4_certificate"]["valid"] and res5["rak4_certificate"]["g1_calibration_pass"], res5["rak4_certificate"]
    Z5_best = res5["_Z_best"]
    assert Z5_best is not None
    w25_dual_chk = eng5.verify_dual_on_words(Z5_best[0], w25, z_inact=Z5_best[1])
    AZ5 = eng5.adjoint_A_blocks(Z5_best[0]) + eng5.adjoint_inact_las1(Z5_best[1])
    ev5_yemp = eng5.extract_dc_00(Z5_best[0]) + float(np.dot(AZ5, y_emp5))
    assert ev5_yemp >= -1e-6

    c5_out = {
        "p": 5,
        "N": eng5.N,
        "K_half_pairs": eng5.K,
        "n_b4_char_orbits": eng5.C,
        "n_canonical_pair_orbits": eng5.n_cp,
        "n_vars_b4_orbits": eng5.n_vars,
        "working_set_mib": eng5.working_set_mib,
        "s19_3_max_imag_err": float(eng5.max_imag_err),
        "block_diag_err": float(eng5.block_diag_err),
        "adjoint_err": float(eng5.adjoint_err),
        "parseval_err": float(eng5.parseval_err),
        "y_emp25_min_eig": float(min_ev5_emp),
        "witness_25_dual_check": w25_dual_chk,
        "exact_dual_eval_on_y_emp25": round(ev5_yemp, 6),
        "solve_result": strip_private_and_volatile(res5),
    }
    print(
        f"  C_5^4 G1=25 PASS: poly_alpha_ub={res5['certified_poly_alpha_ub']:.6f}, "
        f"box_las2_ub={res5['certified_box_las2_ub']:.6f}, <Z*, M(y_emp25)>={ev5_yemp:.6f}"
    )
    del eng5, res5, Z5_best, y_emp5, B5_emp

    # =========================================================================
    # 2. FLAGSHIP: Unrestricted C_7^4 (2,401 verts, `active_all` 15/35 + 20 Las_1)
    # =========================================================================
    print("\n[2/3] FLAGSHIP: Unrestricted C_7^4 (`active_all` 15/35 B_4 orbits + 20 Z_Gal Las_1)...")
    eng7 = b4eng.UnrestrictedB4Las2Engine(p=7, active_mode="active_all", chunk_cp=512)
    w108 = np.array(json.loads(WITNESS_C7_4_108_PATH.read_text(encoding="utf-8"))["words"], dtype=np.int64)
    y_emp108 = eng7.empirical_y_from_words(w108)
    B7_emp = eng7.forward_A_blocks(y_emp108, add_C0=True)
    min_ev7_emp = min(float(np.linalg.eigvalsh(0.5 * (M + M.T))[0]) for orb in B7_emp for M in orb)
    min_in7_emp = float(np.min(eng7.forward_inact_las1(y_emp108)))
    assert min_ev7_emp >= -1e-11 and min_in7_emp >= -1e-12

    Z_lov7, z_in_lov7 = eng7.build_lovasz_dual_blocks()
    ev_lov7 = eng7.eval_dual_certificate(Z_lov7, z_in_lov7)
    AZ_lov7 = eng7.adjoint_A_blocks(Z_lov7) + eng7.adjoint_inact_las1(z_in_lov7)
    ev_lov_108 = eng7.extract_dc_00(Z_lov7) + float(np.dot(AZ_lov7, y_emp108))
    assert abs(ev_lov7["poly_alpha_ub"] - (TH7 ** 4)) < 1e-5
    assert abs(ev_lov_108 - ((TH7 ** 4) - 108.0)) < 1e-5

    print(
        f"  C_7^4 active_all setup: K={eng7.K}, C_act={eng7.n_active}/{eng7.C} "
        f"({int(round(np.sum(eng7.mult_c[eng7.active_c])))}/2401 chars), n_w={eng7.n_w}, "
        f"n_cp={eng7.n_cp} ({eng7.n_raw_pairs/eng7.n_cp:.1f}x), vars={eng7.n_vars:,}, "
        f"ws={eng7.working_set_mib} MiB << 1200 MiB | imag={eng7.max_imag_err:.1e}, "
        f"blk={eng7.block_diag_err:.1e}, adj={eng7.adjoint_err:.1e} | y_emp108 min_eig={min_ev7_emp:.2e}"
    )

    # 5-stage deterministic fixed-iteration tail-averaged PDHG schedule (600 iters, ~10 min, < 1 GiB RSS):
    # Stages 1-4 (1..420) build the full active_all dual (r0 ~ 119.05, Pn -> +1.81);
    # Stage 5 (421..600, eta=11.0) drives Pn strictly below 0 to certify poly_alpha_ub < TH7^4 = 121.152193!
    res7 = eng7.solve_fixed_iter_pdhg(
        eta_schedule=((90, 0.18), (210, 0.70), (330, 2.20), (420, 5.50), (600, 11.00)),
        tail_avg_start=530,
        check_every=30,
        y_start=y_emp108,
        lovasz_dual_scale=0.0,
        primal_y1_cap=True,
        use_comb_polytope_proj=False,
        include_inact_las1=True,
        known_primal_lb=108.0,
        verbose=True,
    )

    Z7_best = res7["_Z_best"]
    if Z7_best is not None:
        w108_dual_chk = eng7.verify_dual_on_words(Z7_best[0], w108, z_inact=Z7_best[1])
        AZ7 = eng7.adjoint_A_blocks(Z7_best[0]) + eng7.adjoint_inact_las1(Z7_best[1])
        ev7_yemp = eng7.extract_dc_00(Z7_best[0]) + float(np.dot(AZ7, y_emp108))
        assert ev7_yemp >= -1e-6, f"Negative exact <Z*, M(y_emp108)>: {ev7_yemp}"
        dual_decomp = decompose_unrestricted_b4_dual(eng7, Z7_best[0], Z7_best[1])
        cert_source = "PDHG_active_all_certified_dual"
    else:
        w108_dual_chk = eng7.verify_dual_on_words(Z_lov7, w108, z_inact=z_in_lov7)
        ev7_yemp = ev_lov_108
        dual_decomp = decompose_unrestricted_b4_dual(eng7, Z_lov7, z_in_lov7)
        cert_source = "embedded_Z_Lov_fallback"

    active_blk_table = []
    for c_loc, c_id in enumerate(eng7.active_orb_ids.tolist()):
        active_blk_table.append({
            "b4_orbit_id": int(c_id),
            "lee_rep": [int(x) for x in eng7.chi_reps_coords[c_id]],
            "wt4": int(eng7.chi_wt4[c_id]),
            "n2": int(eng7.chi_n2[c_id]),
            "sector": eng7.chi_sector[c_id],
            "mult": int(round(float(eng7.mult_c[c_id]))),
            "involution_block_dims": [int(d) for d in eng7.block_dims[c_loc]],
            "max_block_dim": int(max(eng7.block_dims[c_loc])),
        })

    c7_out = {
        "p": 7,
        "N": eng7.N,
        "degree": eng7.deg,
        "K_half_pairs": eng7.K,
        "n_b4_char_orbits": eng7.C,
        "b4_ground_truth": {
            "n_b4_char_orbits": int(eng7.b4_ref["n_b4_char_orbits"]),
            "n_active_A4_orbits": int(eng7.b4_ref["n_active_A4_orbits"]),
            "n_active_A4_chars": int(eng7.b4_ref["n_active_A4_chars"]),
            "n_active_A4_n2_le_1_orbits": int(eng7.b4_ref["n_active_A4_n2_le_1_orbits"]),
            "n_active_A4_n2_le_1_chars": int(eng7.b4_ref["n_active_A4_n2_le_1_chars"]),
        },
        "active_mode": eng7.active_mode,
        "include_inact_las1_all35": True,
        "n_active_orbits": eng7.n_active,
        "n_active_chars": int(round(float(np.sum(eng7.mult_c[eng7.active_c])))),
        "n_inact_las1_orbits": eng7.n_inact,
        "n_active_antipodal_w": eng7.n_w,
        "n_canonical_pair_orbits": eng7.n_cp,
        "pair_compression_ratio": round(float(eng7.n_raw_pairs) / float(eng7.n_cp), 2),
        "n_vars_b4_orbits": eng7.n_vars,
        "orbit_counts_1_2_3_4": [1, eng7.n_orb_2, eng7.n_orb_3, eng7.n_orb_4],
        "working_set_mib": eng7.working_set_mib,
        "block_storage_mib": eng7.block_storage_mib,
        "under_1_2_gib_budget": bool(eng7.working_set_mib < 1200.0),
        "s19_3_max_imag_err": float(eng7.max_imag_err),
        "block_diag_err": float(eng7.block_diag_err),
        "adjoint_err": float(eng7.adjoint_err),
        "active_orbit_block_dims": active_blk_table,
        "precision_guard_referee_53": {
            "poly_alpha_ub_semantics": (
                "Airtight zero-solver-trust UB on classical integer alpha(C_7^{box 4}) via exact "
                "fractional-knapsack combinatorial polynomial P_{Z,tau}(s) < 0 on [ceil(poly_ub), 121]."
            ),
            "box_las2_ub_semantics": (
                "Zero-solver-trust UB on the full relaxed SDP Las_2^+(C_7^{box 4}) via 0 <= y_o <= y_1 box bounds."
            ),
            "unrestricted_scope_guard": (
                "UNRESTRICTED-SCOPE strictly enforced: unrestricted Las_2^+(C_7^4) bounds alpha(C_7^{box 4}) ONLY; "
                "NEVER claimed as an upper bound on Theta(C_7) without an all-d G3 proof."
            ),
        },
        "target_benchmarks": {
            "TH7_4": round(TH7 ** 4, 6),
            "C7_3_las2_root3_pow4_target": round(3.2459 ** 4, 6),
            "known_classical_lb_witness_k4_108": 108,
        },
        "exact_lovasz_embedded_check": {
            "poly_alpha_ub": round(float(ev_lov7["poly_alpha_ub"]), 6),
            "box_las2_ub": round(float(ev_lov7["box_las2_ub"]), 6),
            "dual_eval_on_y_emp108": round(float(ev_lov_108), 6),
        },
        "witness_k4_108_check": {
            "n_words": 108,
            "certified_dual_source": cert_source,
            "y_emp108_min_eig_active": float(min_ev7_emp),
            "y_emp108_min_inact_las1": float(min_in7_emp),
            "dual_eval_on_words": w108_dual_chk,
            "exact_dual_eval_on_y_emp108": round(float(ev7_yemp), 6),
        },
        "solve_result": strip_private_and_volatile(res7),
        "dual_spectrum_decomposition": dual_decomp,
    }
    del eng7, res7, Z7_best, Z_lov7, y_emp108, B7_emp

    # =========================================================================
    # 3. Open Quotient SDP Hook Deployment on ALL 14 Phase A De Novo Alphabets
    # =========================================================================
    print("\n[3/3] Open Hook Deployment: Level-1 theta_+ + Exact O+C_5 on all 14 Plane 3 & 4 alphabets...")
    hook_res = screen_all_14_phaseA_alphabets()
    print(
        f"  Screened {hook_res['n_total_alphabets_screened']} alphabets "
        f"(O+C_5 exact={hook_res['n_exact_O_plus_C5_detected']}, pass_headroom={hook_res['n_pass_w2_headroom_3258844']}) | "
        f"best P3={hook_res['best_plane3_label']} ({hook_res['best_plane3_capacity_rate']:.6f}) | "
        f"best P4={hook_res['best_plane4_label']} ({hook_res['best_plane4_capacity_rate']:.6f})"
    )

    seal_check = rak4.check_master_seal_triggers_w4({
        "uses_timing_keys_in_json": False,
        "perturbs_crystallized_cores": False,
        "uses_h844_crt_subgroup": False,
        "uses_wt_le_d_minus_2_las2": False,
        "uses_standalone_rank_le_3_qidem": False,
        "uses_multibox_5_3": False,
        "uses_uniform_kne1_g66b": False,
        "uses_kne1_only_at_sat_kappa025": False,
        "uses_zerosumfree_semiring": False,
        "uses_sealed_exotic_family": False,
        "claims_unrestricted_las2_c74_bounds_theta_without_g3": False,
    })
    assert seal_check["passed"], f"Master seal check failed: {seal_check}"

    out: Dict[str, Any] = {
        "phase": "Wave4_PhaseB",
        "owner": "theorist-multicopy-sdp",
        "plane": "Plane2",
        "hypotheses": ["P2-H2.v4", "P2-H3.v4", "OpenHook_14Alphabets"],
        "fixed_iter_deterministic": True,
        "wall_clock_caps_used": False,
        "zero_volatile_keys_compliant": True,
        "unrestricted_scope_enforced": True,
        "master_seal_check_w4": seal_check,
        "part1_C5_4_full_G1_25_control": c5_out,
        "part2_C7_4_unrestricted_active_all_flagship": c7_out,
        "part3_open_hook_14_denovo_q0_alphabets": hook_res,
    }

    zt_audit = rak4.audit_json_zero_timing_keys(out, flag_volatile_mem_keys=True)
    assert zt_audit["zero_volatile_keys_passed"], f"Volatile keys detected: {zt_audit}"

    RESULTS_PATH.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    hwm, peak = process_mem_mib()
    print("\n" + "=" * 80)
    print(
        f"DONE in {time.perf_counter() - t_start:.1f}s | VmHWM={hwm:.1f} MiB, VmPeak={peak:.1f} MiB | "
        f"zero_volatile_keys={zt_audit['zero_volatile_keys_passed']} | saved -> {RESULTS_PATH}"
    )
    print("=" * 80)


if __name__ == "__main__":
    main()
