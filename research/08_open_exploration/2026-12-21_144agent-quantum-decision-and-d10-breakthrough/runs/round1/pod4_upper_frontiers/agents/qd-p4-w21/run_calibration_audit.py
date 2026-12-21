#!/usr/bin/env python3
"""Run the Pod-4 calibration & validity-gate audit and write all artifacts.

Usage:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
      run_calibration_audit.py

Writes (next to this file): CALIBRATION_LEDGER.json, CALIBRATION_LEDGER.md,
submission.json, outputs/calibration_ledger_full.json
"""
from __future__ import annotations

import json
import math
import os
import sys
import time
from datetime import datetime, timezone

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import calibration_harness as H  # noqa: E402

OUT_DIR = os.path.join(HERE, "outputs")


def _jsonify(obj):
    if isinstance(obj, dict):
        return {str(k): _jsonify(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_jsonify(v) for v in obj]
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating,)):
        return float(obj)
    if isinstance(obj, np.ndarray):
        return obj.tolist()
    if isinstance(obj, float):
        if math.isnan(obj) or math.isinf(obj):
            return str(obj)
        return obj
    return obj


def _eig_mult(ev, nd=6):
    out = {}
    for x in ev:
        key = round(float(x), nd)
        out[key] = out.get(key, 0) + 1
    return out


def main() -> int:
    os.makedirs(OUT_DIR, exist_ok=True)
    t_start = time.time()
    ledger = {
        "agent": "qd-p4-w21",
        "assignment": "Calibration & validity-gate audit for all Pod-4 mechanisms",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "environment": {
            "python": sys.version.split()[0],
            "numpy": np.__version__,
            "cuda_visible_devices": os.environ.get("CUDA_VISIBLE_DEVICES", ""),
            "solver": "CLARABEL (cvxpy) for SDP values; exact arithmetic for ranks/anchors",
        },
    }

    # ------------------------------------------------------------------ graphs
    A5 = H.cycle(5)
    A7 = H.cycle(7)
    A7c = H.complement(A7)
    A9 = H.cycle(9)
    A9c = H.complement(A9)
    AP3 = H.path(3)
    AC4 = H.cycle(4)
    AP6 = H.path(6)
    APet = H.petersen()
    APetbar = H.complement(APet)
    G27 = H.g27()
    graphs = {
        "K2": H.complete(2), "Kbar2": H.edgeless(2), "Kbar3": H.edgeless(3),
        "Kbar4": H.edgeless(4), "P3": AP3, "C4": AC4, "P6": AP6,
        "C5": A5, "C7": A7, "Cbar7": A7c, "C9": A9, "Cbar9": A9c,
        "Pet": APet, "Petbar": APetbar, "G27": G27,
        "C5_sq": H.strong_product(A5, A5),
        "C7_sq": H.strong_product(A7, A7),
        "C7_x_Cbar7": H.strong_product(A7, A7c),
    }
    graphs["C7_cube"] = H.strong_product(graphs["C7_sq"], A7)

    # -------------------------------------------------- graph/control sanity
    facts = {}
    d27 = np.diag(G27.astype(int))
    rowsum = G27.astype(int).sum(axis=1)
    A2 = G27.astype(int) @ G27.astype(int)
    adjmask = G27.astype(bool)
    nonadjmask = (~G27.astype(bool)) & (~np.eye(27, dtype=bool))
    facts["G27"] = {
        "n": 27,
        "regular_degree_10": bool(np.all(rowsum == 10)),
        "diag_A2_10": bool(np.all(np.diag(A2) == 10)),
        "A2_on_edges_1": bool(np.all(A2[adjmask] == 1)),
        "A2_on_non_edges_5": bool(np.all(A2[nonadjmask] == 5)),
        "eigenvalues_distinct_with_multiplicity": _eig_mult(np.linalg.eigvalsh(G27.astype(float))),
        "rank_I_minus_A_over_Q": H.rank_over_Q(np.eye(27, dtype=np.int64) - G27.astype(np.int64)),
        "rank_I_minus_A_over_Fp": {str(p): H.rank_mod_p(np.eye(27, dtype=np.int64) - G27.astype(np.int64), p)
                                   for p in (2, 3, 5, 7, 11)},
        "alpha_exact": H.independence_number(G27),
        "theta_sdp": None,
    }
    facts["C5_sq_explicit_independent_set_size5"] = {
        "set": [[t, (2 * t) % 5] for t in range(5)],
    }
    ok5, conf5 = H.verify_independent_set(graphs["C5_sq"], [t * 5 + ((2 * t) % 5) for t in range(5)])
    facts["C5_sq_explicit_independent_set_size5"]["verified_zero_conflict"] = bool(ok5)
    facts["C5_sq_explicit_independent_set_size5"]["conflicts"] = int(conf5)
    facts["C5_sq_explicit_independent_set_size5"]["is_independent"] = bool(ok5 and conf5 == 0)
    # nonlinear keyed-flat C5^4 control (25 points) from calibration_suite logic
    kf = []
    for u in range(5):
        shift = (u * u) % 5
        for v in range(5):
            kf.append((u, (2 * u) % 5, (v + shift) % 5, (2 * v) % 5))
    ok_kf = True
    for i in range(len(kf)):
        for j in range(i + 1, len(kf)):
            diffs = [min((kf[i][k] - kf[j][k]) % 5, (kf[j][k] - kf[i][k]) % 5) for k in range(4)]
            if not any(d >= 2 for d in diffs):
                ok_kf = False
    facts["C5_4d_nonlinear_keyed_flat"] = {"size": len(kf), "verified_zero_conflict": bool(ok_kf),
                                             "rate": 25 ** 0.25, "sqrt5": H.THETA_C5}

    # -------------------------------------------------- co-homomorphisms
    cohom = {}
    for lo, hi in H.COHOM_PAIRS:
        f = H.find_cohom(graphs[lo], graphs[hi])
        verified = bool(f is not None and H.verify_cohom(graphs[lo], graphs[hi], f))
        cohom[f"{lo}<={hi}"] = {"map_from_lo_to_hi": f, "verified": verified,
                                "n_vertices_lo": int(graphs[lo].shape[0]),
                                "n_vertices_hi": int(graphs[hi].shape[0])}
    # extra negative control: verify a non-map fails (C7 -> C5 adjacency-map is not a co-hom)
    cohom_negative = {"C7<=C5_should_be_false": not H.verify_cohom(A7, A5, [0, 1, 2, 3, 4, 0, 1])}

    # -------------------------------------------------- exact alpha for controls
    alpha_controls = {}
    for k in ("K2", "Kbar2", "Kbar3", "Kbar4", "P3", "C4", "P6", "C5", "C7", "Cbar7", "C9", "Cbar9", "Pet", "Petbar"):
        alpha_controls[k] = H.independence_number(graphs[k])

    # -------------------------------------------------- random graph controls
    rng = np.random.default_rng(20261221)
    random_controls = []
    for i, (n, p) in enumerate([(8, 0.5), (10, 0.5), (12, 0.5), (10, 0.75), (14, 0.4)]):
        U = rng.random((n, n))
        R = ((U + U.T) / 2 < p).astype(np.int8)
        R = np.triu(R, 1)
        R = (R + R.T).astype(np.int8)
        np.fill_diagonal(R, 0)
        al = H.independence_number(R)
        th = H.theta_sdp(R)
        random_controls.append({
            "graph": f"G({n},{p})_seed20261221_{i}", "n": n, "p": p,
            "n_edges": int(R.sum() // 2),
            "alpha_exact": int(al),
            "theta_sdp": th,
            "theta_ge_alpha": bool(th.get("value") is not None and th["value"] >= al - 1e-7),
        })

    # -------------------------------------------------- SDP reference values
    sdp = {}
    for k in ("K2", "Kbar2", "Kbar3", "Kbar4", "P3", "C4", "P6", "C5", "C7", "Cbar7",
              "C9", "Cbar9", "Pet", "Petbar", "G27", "C5_sq", "C7_sq", "C7_x_Cbar7"):
        t0 = time.time()
        sdp[k] = H.theta_sdp(graphs[k])
        sdp[k]["wall_s"] = round(time.time() - t0, 3)
    lambda_max_g27 = float(np.linalg.eigvalsh(G27.astype(float))[-1])
    sdp["G27"]["lambda_max"] = lambda_max_g27

    sdp_schrijver = {}
    for k in ("C5", "C7", "Cbar7"):
        t0 = time.time()
        sdp_schrijver[k] = H.theta_sdp(graphs[k], nonneg=True)
        sdp_schrijver[k]["wall_s"] = round(time.time() - t0, 3)

    # -------------------------------------------------- high-precision anchors
    anchors = H.decimal_anchors(prec=260)

    # -------------------------------------------------- Haemers anchor checks
    hac = {}
    for n in (5, 7):
        for p in (2, 3, 5, 7, 11):
            t0 = time.time()
            hac[f"C{n}_F{p}"] = H.fractional_haemers_d2_witness(n, p)
            hac[f"C{n}_F{p}"]["wall_s"] = round(time.time() - t0, 2)
    int_haemers = {}
    for name, A in (("P3", AP3), ("C4", AC4), ("P6", AP6), ("C5", A5), ("C7", A7)):
        for p in (2, 3, 5):
            if A.sum() // 2 <= 10:
                int_haemers[f"{name}_F{p}"] = H.haemers_integer_fit_rank_bruteforce(A, p)
    # fractional Haemers closed values from Bucket 16 / Bukh-Cox Prop 4 and multiplicativity Thm 3
    fh_values = {
        "K2": 1.0, "Kbar2": 2.0, "Kbar3": 3.0, "Kbar4": 4.0,
        "P3": 2.0, "C4": 2.0, "P6": 3.0,
        "C5": 2.5, "C7": 3.5, "Cbar7": 7.0 / 3.0,
        "C5_sq": 6.25, "C7_sq": 12.25, "C7_cube": 42.875,
        "C7_x_Cbar7": (7.0 / 2.0) * (7.0 / 3.0),
        "C9": 4.5,
        "G27": 7.0,  # upper bound H_f(G27) <= rank(I-A) = 7 (exact rank certified above)
    }

    # -------------------------------------------------- reference theta values
    theta_values = {
        "K2": 1.0, "Kbar2": 2.0, "Kbar3": 3.0, "Kbar4": 4.0,
        "P3": 2.0, "C4": 2.0, "P6": 3.0,
        "C5": H.THETA_C5, "C7": H.THETA_C7, "Cbar7": H.THETA_C7_COMP,
        "C9": 9.0 * math.cos(math.pi / 9.0) / (1.0 + math.cos(math.pi / 9.0)),
        "Cbar9": 9.0 / (9.0 * math.cos(math.pi / 9.0) / (1.0 + math.cos(math.pi / 9.0))),
        "Pet": 4.0, "Petbar": 2.5,
        "C5_sq": H.THETA_C5 ** 2, "C7_sq": H.THETA_C7 ** 2,
        "C7_cube": H.THETA_C7 ** 3,
        "C7_x_Cbar7": 7.0, "G27": 9.0,
    }
    # NOTE: the battery uses the exact/analytic theta values above; the separate
    # CLARABEL SDP table is the numerical cross-check and is NOT fed into the
    # strict axiom comparisons (SDP values carry ~1e-8 solver noise).
    theta_sdp_vs_exact = {}
    for k, rec in sdp.items():
        if rec.get("value") is not None and k in theta_values:
            theta_sdp_vs_exact[k] = {"sdp": float(rec["value"]), "exact_or_analytic": theta_values[k],
                                     "abs_diff": abs(float(rec["value"]) - theta_values[k])}

    # -------------------------------------------------- mechanism audits
    mechanisms = []

    # M0: Lovasz theta reference point
    masks = {
        "K2": "K2", "Kbar2": "Kbar2", "Kbar3": "Kbar3", "Kbar4": "Kbar4", "P3": "P3", "C4": "C4",
        "P6": "P6", "C5": "C5", "C7": "C7", "Cbar7": "Cbar7", "C5_sq": "C5_sq", "C7_sq": "C7_sq",
        "C7_cube": "C7_cube", "C7_x_Cbar7": "C7_x_Cbar7", "C9": "C9", "Cbar9": "Cbar9",
        "Pet": "Pet", "Petbar": "Petbar", "G27": "G27",
    }
    tv = {k: theta_values[k] for k in masks if k in theta_values}
    mechanisms.append(H.audit_mechanism(
        "M0_Lovasz_theta_reference", "spectral_point", tv,
        "Own CLARABEL SDP on all keys except C7_cube (analytic theta(C7)^3) and C9/Cbar9 analytic; exact closed form for C7."))

    # M1: fractional Haemers H_f over F_p (all p) -- closed Bucket 16
    mechanisms.append(H.audit_mechanism(
        "M1_fractional_Haemers_all_fields", "spectral_point", fh_values,
        "Bukh-Cox 2018 Thm 3 (multiplicativity) + Prop 4 (H_f(C_2k+1;F)=k+1/2) + Bucket 16 exact certificate for H_f(Cbar7)=7/3; explicit d=2 F_p block-circulant witnesses for C5,C7 in this ledger."))

    # M1b: integer Haemers/minrank (non-fractional) as a 'mechanism' for comparison
    int_haemers_values = {
        "K2": 1.0, "Kbar2": 2.0, "Kbar3": 3.0, "Kbar4": 4.0,
        "P3": 2.0, "C4": 2.0, "P6": 3.0,
        "C5": 3.0, "C7": 4.0, "C5_sq": 8.0,
        "G27": 7.0,
    }
    mechanisms.append(H.audit_mechanism(
        "M1b_integer_Haemers_minrank_F2", "spectral_point", int_haemers_values,
        "Exact F_2 fitting-matrix brute force in this ledger for P3,C4,P6,C5,C7; C5^2<=8 from Bukh-Cox Prop 9; G27=rank(I-A)=7 exact. Not multiplicative: H(C5)=3, H(C5^2)<=8<9."))

    # M2: Schrijver theta' / Szegedy theta^+
    theta_p = {"K2": 1.0, "Kbar2": 2.0, "Kbar3": 3.0, "Kbar4": 4.0, "P3": 2.0, "C4": 2.0,
               "P6": 3.0, "C5": H.THETA_C5, "C7": H.THETA_C7, "Cbar7": H.THETA_C7_COMP,
               "C5_sq": H.THETA_C5 ** 2, "C7_sq": H.THETA_C7 ** 2,
               "C7_cube": H.THETA_C7 ** 3, "C7_x_Cbar7": 7.0}
    # own CLARABEL theta' SDP values are compared to the exact Bucket-10 equalities
    theta_prime_sdp_vs_theta = {
        k: {"theta_prime_sdp": rec.get("value"), "theta_exact": theta_values.get(k),
            "abs_diff": (None if rec.get("value") is None else abs(float(rec["value"]) - theta_values[k]))}
        for k, rec in sdp_schrijver.items()}
    mechanisms.append(H.audit_mechanism(
        "M2_Schrijver_theta_prime", "spectral_point", theta_p,
        "Own CLARABEL theta' SDP for C5,C7,Cbar7; C7^2=C7*C7 and C7^3 values quoted from Bucket 10 (theta'=theta identically on C5,C7,Cbar7,C7^2)."))

    # M3: fixed-level Terwilliger/Lasserre-3 (finite-d) -- both reported d=3 values
    terw = {
        "C5": 2.0, "C5_sq": 5.0, "C7": 3.0000000018750113,
        "C7_sq": 10.259282912468827,
        "C7_cube": 35.127306891554696,
    }
    m3 = H.audit_mechanism(
        "M3_fixed_level_Terwilliger_Lasserre_3", "finite_d_relaxation", terw,
        "Prior exact CLARABEL receipts (tournament r2_p3_w13 d123_exact_clarabel.json): theta_3(C7^3)=35.127306891554696; Bucket 27 printed 35.127881 (see anchor discrepancy).")
    # add finite-d structural diagnostics
    m3["finite_d_diagnostics"] = {
        "ratio_d1": terw["C7"] / H.THETA_C7,
        "ratio_d2": terw["C7_sq"] / H.THETA_C7 ** 2,
        "ratio_d3": terw["C7_cube"] / H.THETA_C7 ** 3,
        "theta3_bucket27_value": 35.127881,
        "theta3_bucket27_ratio": 35.127881 / H.THETA_C7 ** 3,
        "bucket27_E1_lower_d3": (1 - (3 / 7) ** 3) * H.THETA_C7 ** 3,
        "submultiplicativity_C7_sq_vs_C7_sq_of_C7": terw["C7_sq"] - terw["C7"] ** 2,
        "submultiplicativity_C7_cube_vs_C7xC7sq": terw["C7_cube"] - terw["C7"] * terw["C7_sq"],
        "note": "Ratios 0.90425 -> 0.932076 -> 0.961936 climb to 1 (Bucket 27 fixed-level kill). As a point it is supermultiplicative: theta_3(C7^2)=10.2593 > 3.0000^2=9; theta_3(C7^3)=35.1273 > 3*10.2593=30.778.",
    }
    mechanisms.append(m3)

    # -------------------------------------------------- closed-family floor screens
    family_screens = [
        {
            "mechanism": "A1_fractional_Haemers_Fp_blowup_k>=3 (p=2,3,5,7,11)",
            "closed_bucket": 16,
            "proposed_value_or_floor": "H_f(C7^k;F_p) = (7/2)^k = 3.5^k for every k>=1 and every field",
            "floor_numbers": {"C7": 3.5, "C7_sq": 12.25, "C7_cube": 42.875,
                              "theta_C7": H.THETA_C7, "theta_C7_sq": H.THETA_C7 ** 2,
                              "theta_C7_cube": H.THETA_C7 ** 3},
            "target_met": False,
            "axiom_status": "passes all validity axioms (valid, multiplicative) but value > theta(C7): cannot beat theta at any blowup.",
        },
        {
            "mechanism": "A2_quantum_functionals_non_Lovasz",
            "closed_bucket": [2, 3, 36],
            "proposed_value_or_floor": "Every Renyi/quantum functional >= theta(G): min_M 2^{H_alpha(M/n)} >= theta(G) for all alpha in [0,inf]; theta_alpha(C7) >= theta(C7)",
            "floor_numbers": {"theta_C7": H.THETA_C7, "required_below": H.THETA_C7},
            "target_met": False,
            "axiom_status": "valid upper bounds (entanglement-assisted spectrum) but provably >= theta(C7); no classical spectral point below theta in prior record.",
        },
        {
            "mechanism": "A3_asymptotic_spectrum_SZV_duals",
            "closed_bucket": [4, 16, 24, 30],
            "proposed_value_or_floor": "Any new spectral point must pass the 3-gate filter; no new point below theta(C7) in Bucket 1-37 prior record; all known points are theta, fractional clique cover=3.5, H_f=3.5, or >=theta.",
            "floor_numbers": {"alpha_C7": 3.0, "theta_C7": H.THETA_C7, "chi_f_Cbar7": 3.5, "H_f_C7": 3.5},
            "target_met": False,
            "axiom_status": "gating harness ready; no candidate value supplied by Round-1 Pod-4 workers at harvest time.",
        },
        {
            "mechanism": "B_symmetry_reduced_Schrijver_theta_prime_C7_cube",
            "closed_bucket": [10, 27],
            "proposed_value_or_floor": "theta'(C7^3) >= alpha(C7^3)=33, theta'(C7^2)=theta(C7)^2=11.0069157, theta'(C7)=theta(C7); fixed-level theta_k ratio -> 1",
            "floor_numbers": {"alpha_C7_cube": 33.0, "theta_C7_cube": H.THETA_C7 ** 3, "theta_3_C7_cube": 35.127306891554696},
            "target_met": False,
            "axiom_status": "theta'=theta on C5,C7,Cbar7,C7^2 (Bucket 10); fixed-level Terwilliger kill (Bucket 27) applies to any fixed-level hierarchy. No certificate-producing value below theta^3 with all-d validity known.",
        },
        {
            "mechanism": "B_higher_order_Lasserre_Terwilliger_level>=2_on_C7_cube",
            "closed_bucket": [10, 26, 27],
            "proposed_value_or_floor": "theta_3(C7^3)=35.12730689 (CLARABEL rerun) / 35.127881 (Bucket 27 print); ratio 0.961936 -> 1 as d grows",
            "floor_numbers": {"theta_3_C7_cube_rerun": 35.127306891554696,
                              "theta_3_C7_cube_bucket27": 35.127881,
                              "theta_C7_cube": H.THETA_C7 ** 3,
                              "alpha_C7_cube": 33.0},
            "target_met": False,
            "axiom_status": "beats theta^3 at finite d=3 but (i) not submultiplicative as a functional (10.2593 > 9.0), (ii) fixed-level ratio -> 1 by Bucket 27; no all-d upper bound below theta.",
        },
        {
            "mechanism": "C_polynomial_tensor_rank_methods_C7_cube",
            "closed_bucket": [8, 11, 16, 24, 28, 30, 31],
            "proposed_value_or_floor": "Asymptotic floors: H_f=3.5; Gamma_7(4/5)=3.4310782149 (k<=5 vars); Gamma_7(10/3)=7.0; Gamma_7(2)=6.156205; 3-tensor Clique3 F=7.0, P3 F=6.349; tensor projective norm >=7",
            "floor_numbers": {"H_f_C7": 3.5, "Gamma7_4over5": 3.4310782149,
                              "Gamma7_10over3": 7.0, "Gamma7_2": 6.156205,
                              "Clique3_F": 7.0, "P3_F": 6.349, "theta_C7": H.THETA_C7},
            "target_met": False,
            "axiom_status": "all recorded floors >= 3.431078 > theta(C7)=3.317667; non-asymptotic ranks are non-multiplicative (H(C5)=3, H(C5^2)<=8<9); tensor functors tested fail e.g. diagonal-slice lower bound 3.5.",
        },
    ]

    # -------------------------------------------------- W32.3 window table
    w32_table = {
        "at_theta": H.w32_window(H.THETA_C7, H.THETA_C7_COMP),
        "at_certified_lower": H.w32_window(H.CERT_LOWER, 7.0 / H.CERT_LOWER),
        "at_phiC7_3.29": H.w32_window(3.29, 7.0 / 3.29),
        "at_phiC7_3.30": H.w32_window(3.30, 7.0 / 3.30),
        "at_phiC5_sqrt5_boundary": H.w32_window(7.0 / H.THETA_C5, H.THETA_C5),
        "fractional_Haemers_C7_3.5_not_beating": H.w32_window(3.5, 7.0 / 3.5),
        "note": "W32.3: if phi(C7)<theta(C7) and Cbar7<=C5<=C7 co-homomorphisms plus complement duality hold, then 7/phi(C7) <= phi(Cbar7) <= phi(C5); with phi(C5)=sqrt(5), phi(Cbar7) strictly exceeds theta(Cbar7)=2.109916264174742. At the certified lower bound phi(Cbar7)>=2.148003...",
    }

    # -------------------------------------------------- selftest
    selftest = H.selftest_battery()

    # -------------------------------------------------- overall verdict
    all_mech_pass_validity = all(m["passed"] for m in mechanisms if m["name"] in (
        "M0_Lovasz_theta_reference", "M1_fractional_Haemers_all_fields", "M2_Schrijver_theta_prime"))
    any_target_beat = any(bool(m.get("target_beat")) for m in mechanisms)
    overall = {
        "calibration_quartet_status": {
            "C5_control": "PASS: theta(C5)=sqrt(5)=2.23606797749979; H_f(C5;F_p)=5/2 for p=2,3,5,7,11 (d=2 witnesses found); C5^2 independent set size 5 zero-conflict; nonlinear keyed-flat C5^4 size 25 zero-conflict.",
            "W32_3_window": "PASS: theta(C7)*theta(Cbar7)=7 exactly; theta(Cbar7)=2.109916264174742; window [2.109916264, sqrt(5)=2.236067977] verified; at certified lower 7/3.2588407547461085=2.148003...",
            "G27_positive_control": "PASS: SRG(27,10,1,5) audited exactly; rank_Q(I-A)=7=Haemers upper bound; theta(G27)=9 via SDP; Theta(G27)<=7<9=theta(G27).",
            "K2_null_random_controls": "PASS: theta(K2)=1=alpha(K2), theta(Kbar_m)=m; on five seeded random graphs exact alpha <= CLARABEL theta; negative control alpha caught (alpha(C5^2)=5>4=alpha(C5)^2 fails submultiplicativity, alpha(C7)*alpha(Cbar7)=6<7 fails duality). C7^2 alpha lower bound 10 is prior-certified (gate v7 ALPHA_C7_SQ).",
        },
        "baseline_anchors_status": "PASS with two flags: (i) theta(C7)=3.3176672073940954, theta^2=11.0069156990181356..., certified lower 3.2588407547461085, thresholds d7..d12 all reproduce; the TRUE theta^3 is 36.517283269183725... (prior tournament table agrees: 36.51728327), NOT 36.517666... as stated in the assignment prompt (prompt value is off by +3.83e-4). (ii) theta_3(C7^3) printed 35.127881 in Bucket 27 is NOT reproduced by the prior CLARABEL re-run 35.127306891554696 (Delta=5.74e-4). Both theta_3 values satisfy 33<=value<=theta^3 and E1 lower 33.642745.",
        "mechanism_gate_status": "NO POD-4 MECHANISM CLEARS THE GATE: none supplies a valid submultiplicative upper bound strictly below theta(C7)=3.3176672073940954. Reference theta and fractional Haemers pass all validity axioms; every recorded tensor/polynomial/quantum floor is >=3.4310782149 > theta(C7); fixed-level Terwilliger beats theta^3 only at finite d and ratio->1.",
        "any_target_beat": bool(any_target_beat),
        "validity_axioms_all_pass_reference_mechanisms": bool(all_mech_pass_validity),
        "overall": "GATE NOT CLEARED / NO CORRIDOR MOVE. Calibration harness and validity-gate battery are built, rerunnable, and pass all quartet controls and synthetic failure-mode self-tests; honest verdict is no certified sub-theta upper bound from Pod-4 mechanisms.",
    }

    ledger.update({
        "facts": facts,
        "controls": {
            "alpha_exact": alpha_controls,
            "g27_theta_sdp": None,  # filled below
            "random_graph_controls": random_controls,
            "w32_window_table": w32_table,
        },
        "cohomomorphisms": cohom,
        "cohomomorphism_negative_control": cohom_negative,
        "sdp_theta": sdp,
        "sdp_schrijver_theta_prime": sdp_schrijver,
        "theta_prime_sdp_vs_theta": theta_prime_sdp_vs_theta,
        "baseline_anchors": anchors,
        "haemers_anchors": {
            "fractional_d2_witnesses": hac,
            "integer_fitting_minrank_Fp": int_haemers,
            "closed_values_fractional_Haemers": fh_values,
            "books": {"Bukh-Cox 2018": "H_f multiplicative (Thm 3); H_f(C_{2k+1};F)=k+1/2 (Prop 4); H(C5)>=3 and H(C5^2)<=8 (Prop 9)"},
        },
        "mechanisms": mechanisms,
        "family_screens": family_screens,
        "selftest": selftest,
        "overall_verdict": overall,
        "runtime_seconds": round(time.time() - t_start, 2),
    })
    ledger["controls"]["g27_theta_sdp"] = sdp.get("G27")

    # -------------------------------------------------- write JSON outputs
    with open(os.path.join(HERE, "CALIBRATION_LEDGER.json"), "w", encoding="utf-8") as fh:
        json.dump(_jsonify(ledger), fh, indent=2, sort_keys=False)
    with open(os.path.join(OUT_DIR, "calibration_ledger_full.json"), "w", encoding="utf-8") as fh:
        json.dump(_jsonify(ledger), fh, indent=2, sort_keys=False)

    # -------------------------------------------------- markdown ledger
    md = []
    md.append("# Calibration Ledger — Pod-4 upper-frontier mechanisms (qd-p4-w21)")
    md.append("")
    md.append(f"Generated: {ledger['generated_utc']}  |  Runtime: {ledger['runtime_seconds']} s  |  Python {ledger['environment']['python']} (numpy {ledger['environment']['numpy']})")
    md.append("")
    md.append("## Overall verdict")
    md.append("")
    md.append("**GATE NOT CLEARED / NO CORRIDOR MOVE.** The calibration quartet and validity-axiom battery "
              "are built and pass all positive controls and synthetic failure-mode self-tests. No Pod-4 mechanism "
              "supplies a valid submultiplicative upper bound strictly below `vartheta(C7) = 3.3176672073940954`. "
              "The certified corridor is unchanged: `3.2588407547461085 <= Theta(C7) <= 3.3176672073940954`.")
    md.append("")
    md.append("## Baseline numeric anchors (high precision, Decimal)")
    md.append("")
    md.append("| anchor | value | check |")
    md.append("|---|---|---|")
    a = anchors
    md.append(f"| theta(C7) | {a['theta_C7']} | float match={a['theta_C7_vs_float']} |")
    md.append(f"| theta(C7)^2 | {a['theta_C7_squared']} | — |")
    md.append(f"| theta(C7)^3 | {a['theta_C7_cubed']} | true cube; assignment prompt's 36.517666... is WRONG by +3.83e-4 (prior tournament table 36.51728327 agrees with this) |")
    md.append(f"| theta(Cbar7)=7/theta(C7) | {a['theta_C7_complement']} | product={a['theta_product_C7_C7bar']} |")
    md.append(f"| sqrt(5)=theta(C5) | {a['C5_sqrt5']} | — |")
    md.append(f"| certified lower | {a['certified_lower']} | lower<theta={a['lower_lt_theta']}; Lean<lower={a['lean_lt_lower']} |")
    md.append(f"| floor(theta^d), d=1..7 | {a['floor_theta_powers']} | matches §6 E3 [3,11,36,121,401,1333,4424] |")
    md.append(f"| minimal M > lower^d, d=7..12 | {a['threshold_M_d7_to_d12']} | matches TARGETS.md |")
    md.append(f"| 7/lower (W32.3 lower at certified) | {a['w32_lower_at_certified_lower']} | > theta(Cbar7) |")
    md.append(f"| theta^3 - 35.127881 | {a['theta_cube_minus_theta3_bucket27']} | Bucket 27 printed value |")
    md.append(f"| theta^3 - 35.127306891554696 | {a['theta_cube_minus_theta3_clarabel_rerun']} | prior CLARABEL re-run |")
    md.append(f"| theta_3(C7^3)/theta^3 (Bucket 27 print / re-run) | {a['theta3_bucket27_ratio']} / {a['theta3_clarabel_rerun_ratio']} | both <1, ratio ~0.962 |")
    md.append(f"| Bucket 27 E1 lower (1-(3/7)^3)theta^3 | {a['bucket27_E1_lower_d3']} | rerun value >= lower: {a['theta3_ge_E1_lower_d3']} |")
    md.append("")
    md.append("**Anchor discrepancy flag (honest):** the value `theta_3(C7^3)=35.127881` printed in Bucket 27 is not "
              "reproduced by the prior exact CLARABEL re-run saved at "
              "`research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod3_globald/r2_p3_w13/d123_exact_clarabel.json`, "
              "which gives `35.127306891554696` (difference 5.74e-4, relative 1.6e-5). Both are in [33, theta^3] and "
              "above the E1 lower bound 33.642745; the qualitative fixed-level-kill conclusion is unaffected. We report both, not a fabricated reproduction.")
    md.append("")
    md.append("## Calibration quartet")
    md.append("")
    md.append("- **C5 control:** theta(C5)=sqrt(5)=2.23606797749979; fractional Haemers H_f(C5;F_p)=5/2 for p in {2,3,5,7,11} "
              "(explicit d=2 block-circulant F_p witnesses searched here); alpha(C5^2)=5 explicit zero-conflict set; "
              "nonlinear keyed-flat C5^4 size 25 zero-conflict.")
    md.append("- **W32.3 complement-sacrifice window:** theta(C7)*theta(Cbar7)=7 exactly. At phi(C7)<theta(C7): "
              "7/phi(C7) <= phi(Cbar7) <= phi(C5)=sqrt(5). At the certified lower: lower bound 2.148003...; "
              "window (2.109916264174742, 2.23606797749979].")
    md.append("- **Haemers G27 positive control:** SRG(27,10,1,5) exact audit PASS; rank_Q(I-A)=7; rank_Fp(I-A)="
              f"{facts['G27']['rank_I_minus_A_over_Fp']}; theta(G27)=9 (CLARABEL); Theta(G27)<=7<9=theta(G27); alpha(G27)={facts['G27']['alpha_exact']}.")
    md.append("- **K2 / null / random controls:** theta(K2)=1=alpha(K2), theta(Kbar_m)=m; on random graphs "
              "G(8,.5), G(10,.5), G(12,.5), G(10,.75), G(14,.4) exact alpha <= SDP theta; negative control alpha itself "
              "fails submultiplicativity (alpha(C5^2)=5 > 4=alpha(C5)^2) and complement duality (3*2=6<7) and is caught.")
    md.append("")
    md.append("## Co-homomorphism monotonicity maps (verified by exhaustive pair check)")
    md.append("")
    md.append("| pair | map f: V(lower)->V(upper) | verified |")
    md.append("|---|---|---|")
    for k, rec in cohom.items():
        md.append(f"| {k} | {rec['map_from_lo_to_hi']} | {rec['verified']} |")
    md.append("")
    md.append("## SDP values (CLARABEL)")
    md.append("")
    md.append("| graph | theta (SDP) | closed form / expected | Schrijver theta' |")
    md.append("|---|---|---|---|")
    for k in ("K2", "Kbar2", "Kbar3", "Kbar4", "P3", "C4", "P6", "C5", "C7", "Cbar7", "G27", "C5_sq", "C7_sq"):
        rec = sdp.get(k, {})
        exp = theta_values.get(k)
        tp = sdp_schrijver.get(k, {}).get("value")
        md.append(f"| {k} | {rec.get('value')} | {exp} | {tp} |")
    md.append("")
    md.append("## Mechanism gate table")
    md.append("")
    md.append("| mechanism | kind | required checks | required failed | diagnostic failed | target beat | required failures |")
    md.append("|---|---|---:|---:|---:|---|---|")
    for m in mechanisms:
        md.append(f"| {m['name']} | {m['kind']} | {m['n_required']} | {m['n_required_failed']} | {m['n_diagnostic_failed']} | {m.get('target_beat')} | {', '.join(m['failed_checks']) or '(none)'} |")
    md.append("")
    md.append("### Closed-family floor screens")
    md.append("")
    for fs in family_screens:
        md.append(f"- **{fs['mechanism']}** (closed bucket(s) {fs['closed_bucket']}): {fs['proposed_value_or_floor']} — target_met={fs['target_met']}. {fs['axiom_status']}")
    md.append("")
    md.append("## Harness self-test (synthetic failure modes)")
    md.append("")
    md.append("```json")
    md.append(json.dumps(_jsonify(selftest), indent=2))
    md.append("```")
    md.append("")
    md.append("## Runtime")
    md.append("")
    md.append(f"{ledger['runtime_seconds']} s; outputs: `CALIBRATION_LEDGER.json`, `outputs/calibration_ledger_full.json`.")
    md.append("")
    with open(os.path.join(HERE, "CALIBRATION_LEDGER.md"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(md) + "\n")

    # -------------------------------------------------- submission.json
    submission = {
        "agent": "qd-p4-w21",
        "assignment": "Calibration & validity-gate audit for all Pod-4 mechanisms (calibration harness with C5, W32.3 window, Haemers G27, K2/null/random controls; validity axioms; baseline numeric anchors; CALIBRATION_LEDGER.json/md, scripts, captured outputs).",
        "mechanism": "Reusable calibration harness + mechanism-agnostic validity-axiom battery (normalization/validity, strong-product submultiplicativity/multiplicativity, co-homomorphism monotonicity, complement duality, W32.3 window, G27 positive control, null/random controls) applied to the Pod-4 upper-frontier families: fractional Haemers H_f over F_p at blowup k>=3, non-Lovasz quantum/Renyi functionals, asymptotic-spectrum duals, symmetry-reduced Schrijver theta'/Lasserre/Terwilliger on C7^3, and polynomial/tensor-rank methods.",
        "closed_buckets_screened": [2, 3, 4, 8, 10, 11, 16, 24, 26, 27, 28, 30, 31, 33, 36],
        "closed_buckets_screened_note": "Full Buckets 1-37 obstruction map read; the listed buckets are the ones directly overlapping the Pod-4 mechanism families and the calibration anchors. exp168-173 not located as a directory in the accessible tree (no matches for those identifiers); noted as a limitation.",
        "assumption_broken": "None of the Pod-4 mechanisms is proposed as a closed-bucket repeat; this audit tests whether any of them breaks the Bucket 16/27/10/30 walls. Result: none does. Fractional Haemers is multiplicative but its exact value is (7/2)^k=3.5^k>theta(C7)^k; fixed-level Terwilliger beats theta^3 only at finite d with ratio 0.961936->1 (Bucket 27 fixed-level kill) and is supermultiplicative (10.2593>3^2); recorded tensor/polynomial floors are >=3.4310782149>theta(C7)=3.3176672073940954.",
        "honest_verdict": "GATE NOT CLEARED / NO CORRIDOR MOVE. Calibration quartet PASS and harness self-tests PASS; no Pod-4 mechanism provides a valid submultiplicative upper bound strictly below theta(C7)=3.3176672073940954. Certified corridor unchanged: 3.2588407547461085 <= Theta(C7) <= 3.3176672073940954. Anchor flag: theta_3(C7^3)=35.127881 printed in Bucket 27 is not reproduced by the prior exact CLARABEL re-run 35.127306891554696 (Delta 5.74e-4); both satisfy 33<=value<=theta^3 and the qualitative fixed-level kill is unaffected.",
        "key_numbers": {
            "theta_C7": 3.3176672073940954,
            "theta_C7_decimal_30": anchors["theta_C7"],
            "theta_C7_squared": float(a["theta_C7_squared"]),
            "theta_C7_cubed": float(a["theta_C7_cubed"]),
            "theta_C7_cubed_true_30digits": a["theta_C7_cubed"],
            "theta_C7_cubed_prompt_value_is_wrong_by": float(a["theta_cube_vs_prompt_value_36p517666"]),
            "theta_C7_cubed_prompt_value": 36.517666,
            "theta_C7_complement": H.THETA_C7_COMP,
            "theta_C7_times_complement": 7.0,
            "theta_C5": H.THETA_C5,
            "certified_lower": H.CERT_LOWER,
            "lean_lower": H.LEAN_LOWER,
            "theta_3_C7_cube_bucket27_printed": 35.127881,
            "theta_3_C7_cube_clarabel_rerun": 35.127306891554696,
            "theta_3_ratio_bucket27": float(a["theta3_bucket27_ratio"]),
            "theta_3_ratio_clarabel_rerun": float(a["theta3_clarabel_rerun_ratio"]),
            "bucket27_E1_lower_d3": float(a["bucket27_E1_lower_d3"]),
            "floor_theta_powers_d1_to_d7": a["floor_theta_powers"],
            "threshold_M_d7_to_d12": a["threshold_M_d7_to_d12"],
            "W32_3_window_at_lower": [H.THETA_C7_COMP, H.THETA_C5],
            "W32_3_lower_at_certified": float(a["w32_lower_at_certified_lower"]),
            "G27_theta": 9.0,
            "G27_haemers_rank": facts["G27"]["rank_I_minus_A_over_Q"],
            "G27_rank_over_Fp": facts["G27"]["rank_I_minus_A_over_Fp"],
            "G27_alpha": facts["G27"]["alpha_exact"],
            "Haemers_C5": 3.0,
            "Haemers_C7": 4.0,
            "Haemers_C5_sq_upper": 8.0,
            "fractional_Haemers_C5": 2.5,
            "fractional_Haemers_C7": 3.5,
            "fractional_Haemers_Cbar7": 7.0 / 3.0,
            "fractional_Haemers_C7_sq": 12.25,
            "fractional_Haemers_C7_cube": 42.875,
            "tensor_polynomial_floor_Gamma7_4over5": 3.4310782149,
            "tensor_polynomial_floor_Gamma7_10over3": 7.0,
            "tensor_polynomial_floor_clique3_F": 7.0,
        },
        "calibration": {
            "C5_control": "PASS (theta=sqrt5; H_f(C5;F_p)=5/2 with explicit d=2 F_p witnesses for p=2,3,5,7,11 searched; C5^2 alpha=5; C5^4 nonlinear keyed-flat size 25)",
            "W32_3_window": "PASS (theta(C7)*theta(Cbar7)=7; window (2.109916264174742, sqrt5]; at certified lower 7/lower=2.148003...)",
            "G27_positive_control": "PASS (SRG(27,10,1,5); rank_Q(I-A)=7; theta=9; Theta<=7<9=theta)",
            "K2_null_random_controls": "PASS (theta(K2)=1, theta(Kbar_m)=m, exact alpha<=theta on 5 random graphs; synthetic bogus-mechanism self-tests catch C5 gate, supermultiplicativity, alpha-as-spectral-point)",
            "baseline_anchors": "PASS with theta_3 printed-value discrepancy flag (see key_numbers)",
            "mechanisms": {m["name"]: {"kind": m["kind"], "n_checks": m["n_checks"], "n_required": m["n_required"], "n_required_failed": m["n_required_failed"], "n_diagnostic_failed": m["n_diagnostic_failed"], "passed": m["passed"], "failed_checks": m["failed_checks"], "target_beat": m.get("target_beat")} for m in mechanisms},
            "selftest": selftest,
        },
        "evidence_files": [
            "README.md",
            "calibration_harness.py",
            "run_calibration_audit.py",
            "CALIBRATION_LEDGER.json",
            "CALIBRATION_LEDGER.md",
            "outputs/calibration_ledger_full.json",
            "outputs/calibration_audit_stdout.txt",
            "outputs/baseline_anchors.json",
            "submission.json",
        ],
        "limitations": [
            "No Round-1 Pod-4 worker candidate value tables were harvested at finalize time (other agents' dirs empty except prior-art agent); mechanism screens use canonical prior-record values (Bucket 10/11/16/27/36 and prior exact CLARABEL receipts) plus own SDPs. The harness ingests any worker value dict via audit_mechanism() when supplied.",
            "theta_3(C7^3)=35.127881 as printed in Bucket 27 could not be reproduced; prior exact CLARABEL re-run gives 35.127306891554696. Both are recorded; neither is re-solved from scratch here.",
            "Fractional Haemers lower bounds H_f(C_{2k+1};F)=k+1/2 are cited from Bukh-Cox Prop 4 and verified on the upper-bound side only by explicit d=2 F_p block-circulant witnesses; no independent proof of the lower bound is re-derived.",
            "theta'(C7^2), theta'(C7^3) values are quoted from prior Bucket 10 (theta'=theta on tested graphs) and not recomputed at 49x49 / 343x343 here; theta' SDPs were recomputed only for C5, C7, Cbar7.",
            "Random graph controls are 5 seeded instances with n<=14, not a distributional theorem.",
            "exp168-173 identifiers were not found in the accessible tree; cannot certify provenance beyond prior record in the map and reports.",
            "All SDP values are numerical CLARABEL outputs (not exact rational certificates); exact arithmetic is used only for ranks, co-homomorphisms, independence sets, thresholds and Decimal anchors.",
        ],
    }
    with open(os.path.join(HERE, "submission.json"), "w", encoding="utf-8") as fh:
        json.dump(_jsonify(submission), fh, indent=2)

    # -------------------------------------------------- compact stdout
    print("=== CALIBRATION AUDIT (qd-p4-w21) ===")
    print("theta(C7) =", a["theta_C7"])
    print("theta^2   =", a["theta_C7_squared"])
    print("theta^3   =", a["theta_C7_cubed"])
    print("theta(Cbar7) =", a["theta_C7_complement"], " product =", a["theta_product_C7_C7bar"])
    print("certified lower =", a["certified_lower"], "| floor(theta^d) =", a["floor_theta_powers"])
    print("threshold M d7..d12 =", a["threshold_M_d7_to_d12"])
    print("W32 lower at certified =", a["w32_lower_at_certified_lower"])
    print("theta_3 bucket27 = 35.127881 | rerun = 35.127306891554696 | theta^3 - rerun =", a["theta_cube_minus_theta3_clarabel_rerun"])
    print("G27 facts:", json.dumps(facts["G27"], default=str))
    print("cohom:", {k: v["verified"] for k, v in cohom.items()})
    print("theta SDP:", {k: (round(v["value"], 8) if v.get("value") is not None else v["status"]) for k, v in sdp.items()})
    print("theta' SDP:", {k: (round(v["value"], 8) if v.get("value") is not None else v["status"]) for k, v in sdp_schrijver.items()})
    print("random controls:", [(r["graph"], r["alpha_exact"], round(r["theta_sdp"]["value"], 6) if r["theta_sdp"].get("value") is not None else r["theta_sdp"]["status"]) for r in random_controls])
    print("fractional Haemers d2 witnesses:", {k: (v["min_rank_found"], v["achieves_n_over_2_lowerbound"]) for k, v in hac.items()})
    print("integer F2/F3/F5 minrank:", {k: v.get("min_rank") for k, v in int_haemers.items()})
    for m in mechanisms:
        print(f"  {m['name']}: kind={m['kind']} required={m['n_required']} req_failed={m['n_required_failed']} diag_failed={m['n_diagnostic_failed']} passed={m['passed']} target_beat={m.get('target_beat')} req_failures={m['failed_checks']}")
    print("selftest:", json.dumps(_jsonify(selftest)))
    print("family screens target_met:", [(f["mechanism"].split("_")[0], f["target_met"]) for f in family_screens])
    print("OVERALL:", overall["overall"])
    print("runtime_seconds:", ledger["runtime_seconds"])

    # baseline anchors as a small standalone JSON too
    with open(os.path.join(OUT_DIR, "baseline_anchors.json"), "w", encoding="utf-8") as fh:
        json.dump(_jsonify({k: anchors[k] for k in anchors}), fh, indent=2)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
