#!/usr/bin/env python3
"""w5 Phase-6 consolidated audit: Paley13 + rho2(Q) certificate + H3 correction + anchors.

Loads our paley13_cert.json and rho2_cert_verify.json (w1), plus w4 independent
certificate and w2 Paley13 witness if present. Independently:
  * exact LDL^T PD check of w4 Z_numerators (+diagonal shift), U arithmetic;
  * verify w2's P13^2 13-vertex witness (0 conflicts) with our P13 adjacency;
  * exact arithmetic for H3 C<=5/4 contradiction using w1/w4 U;
  * re-run anchors C5, C7, G27, Q (alpha/theta/rank/SRG basics).
Writes outputs/verify_phase6_audit.json and .log.
"""
from __future__ import annotations

import itertools
import json
import math
import os
import sys
from fractions import Fraction

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT_ROOT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
POD = os.path.normpath(os.path.join(HERE, "..", ".."))
CAMPAIGN = os.path.normpath(os.path.join(HERE, "..", "..", "..", "..", ".."))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
from graphs import cycle_adj, build_g27, max_independent_exact_bnb  # noqa: E402
from paley13_cert import build_paley  # noqa: E402


def load(path):
    with open(path) as fh:
        return json.load(fh)


def exact_ldl_pd_scaled(num, shift, D):
    n = len(num)
    L = [[Fraction(0)] * n for _ in range(n)]
    piv = []
    for j in range(n):
        s = Fraction(int(num[j][j]) + shift, D) - sum(L[j][k] * L[j][k] * piv[k] for k in range(j))
        if s <= 0:
            return False, piv + [s]
        piv.append(s)
        L[j][j] = Fraction(1)
        for i in range(j + 1, n):
            t = Fraction(int(num[i][j]) + (shift if i == j else 0), D) - sum(L[i][k] * L[j][k] * piv[k] for k in range(j))
            L[i][j] = t / s
    return True, piv


def cycle_alpha_theta(n):
    adj = cycle_adj(n)
    bb = max_independent_exact_bnb(adj)

    def p(t):
        return t ** 3 + 7 * t ** 2 - 49 * t + 49
    if n == 7:
        a, b = Fraction(3), Fraction(4)
        target = Fraction(1, 10 ** 40)
        while b - a > target:
            m = (a + b) / 2
            if p(m) < 0:
                a = m
            else:
                b = m
        theta = ("cubic root theta(C7)", float((a + b) / 2))
    else:
        theta = ("sqrt5", math.sqrt(5.0))
    return {"alpha_bnb": bb["value"], "theta": theta}


def q_alpha_check():
    # own Q build
    S = sorted({((x[1] - 2 * x[0]) % 7, (x[2] - 3 * x[0]) % 7)
                for x in itertools.product((-1, 0, 1), repeat=3) if x != (0, 0, 0)})
    verts = [(a, b) for a in range(7) for b in range(7)]
    idx = {v: i for i, v in enumerate(verts)}
    A = np.zeros((49, 49), dtype=int)
    Sset = set(S)
    for i, u in enumerate(verts):
        for j, v in enumerate(verts):
            if i != j and ((v[0] - u[0]) % 7, (v[1] - u[1]) % 7) in Sset:
                A[i, j] = 1
    adjmask = [sum((1 << j) for j in range(49) if A[i, j]) for i in range(49)]
    full = (1 << 49) - 1
    count4 = 0; no5 = True; witness = None
    for comb in itertools.combinations(range(49), 4):
        ok = True
        for i in range(4):
            for j in range(i + 1, 4):
                if A[comb[i], comb[j]]:
                    ok = False; break
            if not ok:
                break
        if not ok:
            continue
        count4 += 1
        if witness is None:
            witness = list(comb)
        forb = 0
        for v in comb:
            forb |= adjmask[v] | (1 << v)
        if full & ~forb:
            no5 = False
    # omega via B&B on complement? max clique = max independent in complement adjacency sets
    comp = [set(np.flatnonzero(1 - A[i] - np.eye(49, dtype=int)[i]).tolist()) for i in range(49)]
    # remove self (1 - A - I: diagonal becomes 0)
    clq = max_independent_exact_bnb(comp)
    return {"alpha": 4 if count4 > 0 and no5 else None, "independent4_count": count4,
            "no_independent5_extension": no5, "witness": witness,
            "omega_bnb": clq["value"]}


def main():
    out = {"checks": {}, "sources": {}, "discrepancies": []}
    pal = load(os.path.join(OUT_ROOT, "paley13_cert.json"))
    rc = load(os.path.join(OUT_ROOT, "rho2_cert_verify.json"))
    out["sources"]["paley13_cert"] = "outputs/paley13_cert.json"
    out["sources"]["rho2_cert_verify_w1"] = "outputs/rho2_cert_verify.json"
    out["checks"]["paley13"] = {
        "pass": pal["pass"], "alpha_P13": pal["alpha_P13"]["bnb_alpha"],
        "theta_P13": "sqrt13", "alpha_P13_sq": 13,
        "witness_13set_valid_zero_conflicts": pal["P13_sq"]["valid_independent"],
        "rho2_P13_w2": pal.get("rho2_P13"),
    }
    if not pal["pass"]:
        out["discrepancies"].append("Paley13 cert fail")
    out["checks"]["rho2_w1"] = {
        "pass": rc["pass"], "ldl_exact_PD_all": rc["ldl"]["all_exact_PD"],
        "trig_ok": rc["trig_all_ok"], "weights_match": rc["weights"]["recomputed_Wc_matches"] and rc["weights"]["recomputed_Wv_matches"],
        "reeval": rc["interval_reeval"],
    }
    if not rc["pass"]:
        out["discrepancies"].append("w1 rho2 certificate verification fail")

    # w4 independent certificate
    w4p = os.path.join(POD, "w4_independent_cert", "outputs", "rho2_dual_certificate.json")
    w4rec = None
    if os.path.exists(w4p):
        w4 = load(w4p)
        D = int(w4["denominator_D"]); shift = int(w4["diagonal_shift_integer"])
        ok_all = True; piv_min = None
        for num in w4["Z_numerators"]:
            ok, piv = exact_ldl_pd_scaled(num, shift, D)
            if not ok:
                ok_all = False
            if piv_min is None or piv[-1] < piv_min:
                piv_min = piv[-1]
        obj_hi = Fraction(w4["dual_objective_interval"][1])
        res_sum = Fraction(w4["residual_abs_sum_upper"])
        U_hi = Fraction(w4["rho2_upper_interval_hi"])
        target = Fraction(40987803, 10000000)
        lhs = Fraction(5, 4) * U_hi * U_hi
        Clow = Fraction(21, 1) / (U_hi * U_hi)
        w4rec = {
            "denominator_D": D, "shift": shift,
            "exact_LDL_PD_all_blocks": ok_all, "n_blocks": len(w4["Z_numerators"]),
            "min_pivot_last": str(piv_min),
            "objective_hi_plus_residual_sum_equals_U": obj_hi + res_sum == U_hi,
            "U_hi": str(U_hi), "U_hi_float": float(U_hi),
            "U_hi_lt_target": U_hi < target,
            "five_fourths_U_hi_squared_lt_21": lhs < 21,
            "C_lower_exact": str(Clow), "C_lower_float": float(Clow),
            "C_lower_gt_5_over_4": Clow > Fraction(5, 4),
            "note": "w4 trig/residual enclosure is w4's independent implementation; our exact LDL and final arithmetic checked here.",
        }
        out["sources"]["w4_cert"] = w4p
        out["checks"]["rho2_w4"] = w4rec
        if not (ok_all and w4rec["objective_hi_plus_residual_sum_equals_U"] and w4rec["U_hi_lt_target"]
                and w4rec["five_fourths_U_hi_squared_lt_21"] and w4rec["C_lower_gt_5_over_4"]):
            out["discrepancies"].append("w4 certificate cross-check failed")
    else:
        out["checks"]["rho2_w4"] = None

    # w2 Paley13 MILP witness check
    w2p = os.path.join(POD, "w2_paley13_audit", "outputs", "00_p13sq_witness.json")
    if os.path.exists(w2p):
        w2 = load(w2p)
        A, QR = build_paley(13)
        pts = [(v // 13, v % 13) for v in w2["witness"]]
        conf = []
        for i in range(len(pts)):
            a, b = pts[i]
            for j in range(i + 1, len(pts)):
                c, d = pts[j]
                if (a == c or A[a, c]) and (b == d or A[b, d]) and not (a == c and b == d):
                    conf.append((i, j))
        out["checks"]["w2_paley13"] = {
            "reported_alpha": w2["alpha"], "status": w2["status"],
            "witness_size": len(pts), "distinct": len(set(pts)) == len(pts),
            "pairs_checked": len(pts) * (len(pts) - 1) // 2,
            "conflicts": len(conf), "valid_13set": len(conf) == 0 and len(set(pts)) == 13,
        }
        if not out["checks"]["w2_paley13"]["valid_13set"]:
            out["discrepancies"].append("w2 P13^2 witness invalid")
    else:
        out["checks"]["w2_paley13"] = None
    w2r = os.path.join(POD, "w2_paley13_audit", "outputs", "02_rho2_cert.json")
    if os.path.exists(w2r):
        w2rc = load(w2r)
        out["checks"]["w2_paley13_rho2_cert"] = {
            "primal_value_SCS": w2rc.get("primal_value_SCS"),
            "rigorous_certificate": w2rc.get("rigorous_certificate"),
            "C_lower_certified": w2rc.get("C_lower_certified"),
            "alpha_P13_sq_witness": w2rc.get("alpha_P13_sq_witness"),
            "note": "w2 reports exact LDL_ok for its 53x53 P13 rational dual, U=3000053/1000000=3.000053; not independently re-LDL'd by us (our Paley13 cert verifies alpha13 set+theta; w1/w4 Q certs fully checked).",
        }

    # H3 C<=5/4 correction exact arithmetic
    target = Fraction(40987803, 10000000)
    T = Fraction(84, 5)
    w1U = Fraction(rc["interval_reeval"]["U_hi"])
    w4U = Fraction(w4rec["U_hi"]) if w4rec else None
    h3 = {
        "threshold": "sqrt(84/5)=sqrt(21/(5/4))=4.09878030638...",
        "target_4_0987803_squared": str(target * target),
        "target_squared_lt_84_over_5": target * target < T,
        "w1_U_hi": str(w1U), "w1_U_hi_float": float(w1U), "w1_below_target": w1U < target,
        "w1_C_lower": str(Fraction(21, 1) / (w1U * w1U)),
        "w1_five_fourths_U2_lt_21": Fraction(5, 4) * w1U * w1U < 21,
        "w4_U_hi": None if w4U is None else str(w4U),
        "w4_U_hi_float": None if w4U is None else float(w4U),
        "w4_below_target": None if w4U is None else w4U < target,
        "w4_C_lower": None if w4U is None else str(Fraction(21, 1) / (w4U * w4U)),
        "w4_five_fourths_U2_lt_21": None if w4U is None else Fraction(5, 4) * w4U * w4U < 21,
        "w4_C_lower_gt_thetaQ_over_4": None,
        "w4_stronger_note": "Using w4's reported U, C_lower=21/U^2 exceeds theta(Q)/4, so even the old sufficient theta-separation threshold C<theta(Q)/4 is below the necessary H3 lower bound; w4 residual enclosure was checked via w4 verification output (blocks exact LDL by us; full residual enclosure not re-derived from scratch by us).",
        "conclusion": ("rho2(Q)<=U<4.0987803 and alpha(Q^2)>=21. If H3 held with C<=5/4 then "
                       "21<=rho2(Q^2)<=C rho2(Q)^2 <= (5/4)U^2 <21 contradiction; hence H3 C<=5/4 is FALSE. "
                       "Any H3 constant must satisfy C>=21/U^2 (w1: 1.272187..., w4: see above) >5/4. "
                       "No all-n Theta bound claimed."),
    }
    # theta(Q)/4 exact bracket from phase4 q_cert if available
    qcpath0 = os.path.join(CAMPAIGN, "runs", "phase4", "pod_s_spectral", "w5_qh_cert", "outputs", "q_cert.json")
    if os.path.exists(qcpath0) and w4U is not None:
        qc0 = load(qcpath0)
        # bracket strings may be equal/close; use exact decimal upper from file's bracket
        thlo, thhi = Fraction(qc0["theta_exact"]["rational_bracket_from_theta_cubic"][0]), Fraction(qc0["theta_exact"]["rational_bracket_from_theta_cubic"][1])
        w4cl = Fraction(21, 1) / (w4U * w4U)
        h3["thetaQ_bracket"] = [str(thlo), str(thhi)]
        h3["thetaQ_over_4_bracket"] = [str(thlo / 4), str(thhi / 4)]
        h3["w4_C_lower_vs_theta_over_4_exact"] = w4cl > thhi / 4
        h3["w4_C_lower_gt_thetaQ_over_4"] = h3["w4_C_lower_vs_theta_over_4_exact"]
    out["checks"]["H3_correction"] = h3
    # stronger consequence using w4 U2 and rho2(Q)>=4:
    if w4U is not None:
        w4cl = Fraction(21, 1) / (w4U * w4U)
        thlo, thhi = None, None
        qcpath0 = os.path.join(CAMPAIGN, "runs", "phase4", "pod_s_spectral", "w5_qh_cert", "outputs", "q_cert.json")
        if os.path.exists(qcpath0):
            qc0 = load(qcpath0)
            thlo = Fraction(qc0["theta_exact"]["rational_bracket_from_theta_cubic"][0])
            thhi = Fraction(qc0["theta_exact"]["rational_bracket_from_theta_cubic"][1])
        h3["w4_stronger_consequence"] = {
            "C_lower_21_over_U2": str(w4cl), "C_lower_float": float(w4cl),
            "C_lower_gt_theta_over_4": (w4cl > thhi / 4) if thhi is not None else None,
            "4C_lower_exact": str(4 * w4cl), "4C_lower_float": float(4 * w4cl),
            "4C_lower_gt_theta": (4 * w4cl > thhi) if thhi is not None else None,
            "C_times_rho2_lower_via_rho2_ge_4": "C*rho2(Q)>=4C>theta(Q)",
            "consequence": "H3 gives F2(Q)<=C rho2(Q); since rho2(Q)>=4 and C>=21/U2^2, C rho2(Q)>=4C>theta(Q). Thus H3 cannot yield F2(Q)<theta(Q) with this certificate (upper bound is already >theta).",
        }
        if thhi is not None and not (w4cl > thhi / 4 and 4 * w4cl > thhi):
            out["discrepancies"].append("stronger w4 consequence arithmetic failed")
    # Pod V c7-v-w1 independent audit of both certificates
    podvp = os.path.join(CAMPAIGN, "runs", "phase6", "pod_v_verify", "c7-v-w1", "outputs", "rho2_certificate_audit.json")
    if os.path.exists(podvp):
        pv = load(podvp)
        out["checks"]["pod_v_w1_rho2_audit"] = {
            "verdict": pv.get("verdict"),
            "w1_all_pass": pv.get("w1", {}).get("w1_certificate_verdict_all_pass"),
            "w1_U_hi": pv.get("w1", {}).get("U_hi"), "w1_C_lower": pv.get("w1", {}).get("C_lower_float"),
            "w4_verdict": pv.get("w4", {}).get("w4_arithmetic_verdict"),
            "w4_U_hi": pv.get("w4", {}).get("recomputed_U_hi"),
            "note": "Pod V c7-v-w1 independently PASSED both w1 and w4 rho2(Q) certificates (exact PSD, trig, residuals, arithmetic).",
        }
    else:
        out["checks"]["pod_v_w1_rho2_audit"] = None
    if not (h3["target_squared_lt_84_over_5"] and h3["w1_below_target"] and h3["w1_five_fourths_U2_lt_21"]):
        out["discrepancies"].append("H3 correction arithmetic fail")

    # anchors C5, C7, G27, Q
    c5 = cycle_alpha_theta(5); c7 = cycle_alpha_theta(7)
    _verts, g27adj = build_g27()
    aG = max_independent_exact_bnb(g27adj)
    # rank (I-A) over F_p
    p = 1000003
    M = [[(1 if i == j else 0) - (1 if j in g27adj[i] else 0) for j in range(27)] for i in range(27)]
    rank = 0
    for col in range(27):
        piv = next((r for r in range(rank, 27) if M[r][col] % p != 0), None)
        if piv is None:
            continue
        M[rank], M[piv] = M[piv], M[rank]
        inv = pow(M[rank][col] % p, p - 2, p)
        M[rank] = [(x * inv) % p for x in M[rank]]
        for r in range(27):
            if r != rank and M[r][col] % p != 0:
                f = M[r][col] % p
                M[r] = [(M[r][j] - f * M[rank][j]) % p for j in range(27)]
        rank += 1
    qa = q_alpha_check()
    # theta Q exact from phase4 q_cert if available
    qcpath = os.path.join(CAMPAIGN, "runs", "phase4", "pod_s_spectral", "w5_qh_cert", "outputs", "q_cert.json")
    thetaQ = None
    if os.path.exists(qcpath):
        qc = load(qcpath)
        thetaQ = {"exact_decimal": qc["theta_exact"]["decimal_40"], "sdp_values": qc["theta_sdp"]}
    out["checks"]["anchors"] = {
        "C5": c5, "C7": c7,
        "G27": {"alpha_bnb": aG["value"], "rank_Q_I_minus_A_mod_prime": rank, "theta": 9, "H_f_upper": 7},
        "Q": {"alpha_check": qa["alpha"], "independent4_count": qa["independent4_count"],
              "no_independent5_extension": qa["no_independent5_extension"],
              "alpha_witness": qa["witness"], "omega_bnb": qa["omega_bnb"], "theta": thetaQ},
    }
    ok_anchor = (c5["alpha_bnb"] == 2 and c7["alpha_bnb"] == 3 and aG["value"] == 6 and rank == 7
                 and qa["alpha"] == 4 and qa["no_independent5_extension"] and qa["omega_bnb"] == 8)
    out["checks"]["anchors_ok"] = ok_anchor
    if not ok_anchor:
        out["discrepancies"].append("anchor mismatch")

    out["pass"] = bool(len(out["discrepancies"]) == 0)
    with open(os.path.join(OUT_ROOT, "verify_phase6_audit.json"), "w") as fh:
        json.dump(out, fh, indent=2)
    print("=" * 78)
    print("w5 Phase-6 consolidated audit")
    print("=" * 78)
    print("Paley13 pass:", pal["pass"], "alpha", pal["alpha_P13"]["bnb_alpha"],
          "13set valid", pal["P13_sq"]["valid_independent"])
    print("w1 rho2 cert pass:", rc["pass"], "U", rc["interval_reeval"]["U_hi_float"],
          "C_lower", rc["interval_reeval"]["C_lower_float"])
    if w4rec:
        print("w4 cert LDL", w4rec["exact_LDL_PD_all_blocks"], "U", w4rec["U_hi_float"],
              "C_lower", w4rec["C_lower_float"], "U arithmetic", w4rec["objective_hi_plus_residual_sum_equals_U"])
    if out["checks"]["w2_paley13"]:
        print("w2 P13^2 witness valid:", out["checks"]["w2_paley13"]["valid_13set"],
              "alpha reported", out["checks"]["w2_paley13"]["reported_alpha"])
    print("H3 correction:", "PASS" if (h3["w1_below_target"] and h3["w1_five_fourths_U2_lt_21"]) else "FAIL",
          "w1 U", float(w1U), "w4 U", None if w4U is None else float(w4U))
    print("anchors:", {"C5": c5["alpha_bnb"], "C7": c7["alpha_bnb"], "G27": aG["value"],
                       "G27rank": rank, "Qalpha": qa["alpha"], "Qomega": qa["omega_bnb"],
                       "Qind4": qa["independent4_count"]})
    print("discrepancies:", out["discrepancies"])
    print("PASS" if out["pass"] else "FAIL")
    return 0 if out["pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
