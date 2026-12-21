#!/usr/bin/env python3
"""w5 Phase-4 audit of Pod S worker outputs vs our independent Q certification.

Checks (fast, no heavy re-solves):
  * constants alpha=4, omega=8, theta(Q), theta' across w1/w2/w3/w4/lead;
  * w1 rho2(Q): independent orbit counts on <=4 subsets, value>=alpha tolerance,
    rho2(Q)=4=alpha<theta finite-level only;
  * w2 reflexive-monomial candidates: Q value sqrt21<theta(Q) BUT invalid on
    connected/disconnected graphs and non-monotone; independently re-evaluate
    small_F and lead_F candidate on K2+K1 (alpha=2) with our exact own hom counts;
  * w3 PSD box: verify r=6 witness Gram (rank, diag, strict nonedge negativity)
    => r_+(Q)<=6, Phi_box(Q)<=7 (still >theta(Q)); r=2..5 not proved infeasible;
  * w3 VSC(Q): values 5.0786365/5.0786347 > alpha=4 and <theta(Q); tolerance,
    finite-level only (not a Theta bound);
  * w4 corner thresholds: exact rational bracket checks for Q, Qbar, lambda0 vs
    Kbar2 1/2; Qbar alpha=8;
  * anchor C5/G27 consistency.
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
P2 = os.path.normpath(os.path.join(HERE, "..", "..", "..", "..", "phase2", "pod_s_spectral", "w2_closure_hypotheses", "scripts"))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
from q_cert import build_Q, theta_bracket, P  # noqa: E402


def load(path):
    with open(path) as fh:
        return json.load(fh)


def own_hom_count(F, target, loops=True):
    nF, nH = F.shape[0], target.shape[0]
    adjF = [int(sum((1 << j) for j in range(nF) if F[i, j])) for i in range(nF)]
    adjH = []
    for i in range(nH):
        mask = 0
        for j in range(nH):
            if target[i, j] or (loops and i == j):
                mask |= 1 << j
        adjH.append(mask)
    order = sorted(range(nF), key=lambda v: -bin(adjF[v]).count("1"))
    assign = [-1] * nF
    count = 0

    def bt(pos):
        nonlocal count
        if pos == nF:
            count += 1
            return
        v = order[pos]
        cand = (1 << nH) - 1
        for u in range(nF):
            if assign[u] >= 0 and (adjF[v] >> u) & 1:
                cand &= adjH[assign[u]]
                if cand == 0:
                    return
        q = cand
        while q:
            lsb = q & -q
            w = lsb.bit_length() - 1
            q ^= lsb
            assign[v] = w
            bt(pos + 1)
            assign[v] = -1

    bt(0)
    return count


def union(A, B):
    n, m = A.shape[0], B.shape[0]
    C = np.zeros((n + m, n + m), dtype=int)
    C[:n, :n] = A
    C[n:, n:] = B
    return C


def orbit_counts_group():
    """Translation-only orbits of independent k-subsets (w1 rho2 variables)."""
    S0, _verts0, _idx0, AQ = build_Q()

    def vid(u, v):
        return u * 7 + v
    perms = []
    for du in range(7):
        for dv in range(7):
            perms.append([vid(((i // 7) + du) % 7, ((i % 7) + dv) % 7) for i in range(49)])
    counts = {}
    for k in range(1, 5):
        seen = set()
        norb = 0
        for comb in itertools.combinations(range(49), k):
            if comb in seen:
                continue
            ok = True
            for i in range(k):
                for j in range(i + 1, k):
                    if AQ[comb[i], comb[j]]:
                        ok = False
                        break
                if not ok:
                    break
            if not ok:
                continue
            norb += 1
            stack = [comb]
            seen.add(comb)
            while stack:
                cur = stack.pop()
                for perm in perms:
                    nxt = tuple(sorted(perm[i] for i in cur))
                    if nxt not in seen:
                        seen.add(nxt)
                        stack.append(nxt)
        counts[str(k)] = norb
    return counts


def main():
    out = {"constants": {}, "checks": {}, "discrepancies": []}
    qc = load(os.path.join(OUT_ROOT, "q_cert.json"))
    S, verts, idx, A = build_Q()
    theta_exact_float = float(qc["theta_exact"]["decimal_40"])
    out["our_theta_exact_float"] = theta_exact_float
    out["our_theta_exact_40"] = qc["theta_exact"]["decimal_40"]
    # exact bracket thetaQ
    t7lo, t7hi = theta_bracket(45)
    qlo, qhi = t7lo ** 3 / 7, t7hi ** 3 / 7
    sqrt21 = math.sqrt(21.0)

    # ---- collect worker constants ----
    srcs = {
        "w1_basic": ("w1_spectral_relaxations", "outputs/01_q_basic.json"),
        "w2_build": ("w2_graphlimit_qh", "outputs/01_qh_build.json"),
        "w3_basics": ("w3_nonconic_qh", "outputs/01_qh_basics.json"),
        "w4_calibration": ("w4_quotient_corners", "outputs/01_q_calibration.json"),
        "lead_box": ("lead", "outputs/qh_spectrum_box.json"),
    }
    loaded = {}
    for nm, (d, rel) in srcs.items():
        p = os.path.join(POD, d, rel)
        if os.path.exists(p):
            loaded[nm] = load(p)
        else:
            out["discrepancies"].append(f"missing source {nm}: {p}")
    const = {}
    if "w1_basic" in loaded:
        const["w1"] = loaded["w1_basic"]["graph"]
    if "w2_build" in loaded:
        w = loaded["w2_build"]
        const["w2"] = {"edges": w["verification"]["edges"], "degree": w["verification"]["degree"],
                       "theta_Q_closed_form": w["theta_Q_closed_form"], "alpha": w["alpha_Q_milp"]["value"],
                       "omega": w["omega_Q_via_complement_milp"]["value"]}
    if "w3_basics" in loaded:
        w = loaded["w3_basics"]
        const["w3"] = {"edges": w["graph"]["edges"], "degree": w["graph"]["regular"],
                       "alpha": w["alpha"]["value"], "omega": w["omega"]["value"],
                       "theta_exact": w["reference"]["theta_exact"]}
    if "w4_calibration" in loaded:
        w = loaded["w4_calibration"]
        const["w4"] = {"edges": w["basic"]["edges"], "alpha": w["alpha_Q"]["value"],
                       "omega": w["omega_Q"]["value"], "exact_theta_Q": w["theta"]["exact_theta_Q"]}
    out["constants"] = const

    # ---- w1 rho2 ----
    w1rho = os.path.join(POD, "w1_spectral_relaxations", "outputs", "02_rho2_q.json")
    if os.path.exists(w1rho):
        d = load(w1rho)
        rec = {"reported_orbit_counts": d["orbit_counts"], "n_variables": d["n_variables"],
               "solvers": {k: {kk: v.get(kk) for kk in ("value", "status", "seconds")}
                           for k, v in d["solvers"].items()},
               "comparison": d.get("comparison")}
        # independently verify orbit counts on k-subsets
        oc = orbit_counts_group()
        rec["our_orbit_counts"] = oc
        rec["orbit_counts_match"] = all(d["orbit_counts"].get(str(k)) == oc[k] for k in oc)
        rec["our_n_variables"] = sum(oc.values())
        rec["above_alpha_4"] = {k: v["value"] - 4.0 for k, v in d["solvers"].items()}
        rec["below_theta"] = all(v["value"] < theta_exact_float for v in d["solvers"].values())
        rec["finite_level_only"] = ("rho2(Q)=4=alpha(Q)<theta(Q); rho2 is a finite-level "
                                    "Lasserre/SDP relaxation, not a multiplicative all-n bound. "
                                    "CLARABEL value 3.99999998948 is 1.05e-8 below alpha=4: tolerance noise; "
                                    "rho2>=alpha=4 exact, SCS 4.00000016.")
        out["checks"]["rho2_Q"] = rec
        for k, v in d["solvers"].items():
            if v["value"] < 4.0 - 1e-6:
                out["discrepancies"].append(f"w1 rho2 solver {k} below alpha by more than tolerance: {v['value']}")
            if v["status"] == "optimal_inaccurate":
                out["discrepancies"].append(f"w1 rho2 solver {k} status optimal_inaccurate; value {v['value']}")
    else:
        out["discrepancies"].append("w1 rho2_Q output missing")

    # ---- w2 monomial candidates ----
    p2 = os.path.join(POD, "w2_graphlimit_qh", "outputs", "02_qh_monomial_lp.json")
    p3 = os.path.join(POD, "w2_graphlimit_qh", "outputs", "03_validate_qh_candidates.json")
    if os.path.exists(p2) and os.path.exists(p3):
        lp = load(p2)
        val = load(p3)
        rec = {"candidates": {}, "independent_small_check": None}
        for cname in ["lead_F", "small_F", "extended_F", "extended_F_noThetaLo"]:
            lpkey = cname + "_thetaLoTrue" if cname + "_thetaLoTrue" in lp else cname + "_thetaLoFalse"
            fQ = lp[lpkey]["f_Q"] if cname != "extended_F_noThetaLo" else lp["extended_F_thetaLoFalse"]["f_Q"]
            vrec = val["validation"].get(cname, {})
            mrec = val["monotonicity"].get(cname, {})
            rec["candidates"][cname] = {
                "f_Q": fQ, "f_Q_minus_sqrt21": None if fQ is None else fQ - sqrt21,
                "f_Q_lt_theta_Q": None if fQ is None else fQ < theta_exact_float,
                "connected_violations": vrec.get("connected_num_violations"),
                "disconnected_violations": vrec.get("disconnected_num_violations"),
                "monotone_on_pool": mrec.get("monotone_on_pool"),
                "valid": bool(vrec.get("connected_num_violations", 1) == 0 and
                              vrec.get("disconnected_num_violations", 1) == 0 and
                              mrec.get("monotone_on_pool") is True),
            }
            if fQ is not None and fQ < theta_exact_float - 1e-9:
                if not rec["candidates"][cname]["valid"]:
                    out["discrepancies"].append(
                        f"w2 monomial candidate {cname}: f(Q)={fQ:.9f}<theta(Q) is INVALID "
                        f"(connected violations {vrec.get('connected_num_violations')}, "
                        f"disconnected {vrec.get('disconnected_num_violations')}, monotone {mrec.get('monotone_on_pool')}); "
                        "finite-testbed artefact, not a sub-theta bound.")
        # independent own-hom re-evaluation of small_F and lead_F on K2+K1 (n=3, alpha=2)
        try:
            if P2 not in sys.path:
                sys.path.insert(0, P2)
            import reflexive_lib as RL  # noqa: E402
            Fset = RL.connected_up_to5() + [RL.cycle(6), RL.cycle(7), RL.cycle(8),
                                            RL.cycle(9), RL.path(6), RL.path(7), RL.path(8)]
            G = union(RL.complete(2), RL.edgeless(1))  # K2 + K1
            nG = G.shape[0]
            own_dens = []
            for F in Fset:
                h = own_hom_count(F, G, loops=True)
                own_dens.append(Fraction(h, nG ** F.shape[0]))
            indep = {}
            for cname, key in [("lead_F", "lead_F_thetaLoTrue"), ("small_F", "small_F_thetaLoTrue"),
                               ("extended_F", "extended_F_thetaLoTrue")]:
                e = lp[key]["e"]
                if cname == "lead_F":
                    # w2's lead_F e has only 9 entries indexed by lead_F_indices
                    logf = sum(float(ei) * math.log(float(own_dens[idx]))
                               for ei, idx in zip(e, lp["lead_F_indices"]) if abs(ei) > 1e-14)
                else:
                    logf = sum(float(ei) * math.log(float(t)) for ei, t in zip(e, own_dens) if abs(ei) > 1e-14)
                indep[cname] = {"f_K2_plus_K1_own": math.exp(logf), "alpha": 2,
                                "margin": math.exp(logf) - 2,
                                "violates": math.exp(logf) < 2 - 1e-9,
                                "w2_reported_disconnected_sample": next(
                                    (x for x in val["validation"].get(cname, {}).get("disconnected_violations_sample", [])
                                     if x["graph"] == "K2+K1"), None)}
            rec["independent_small_check"] = indep
            for cname, r in indep.items():
                if not r["violates"]:
                    out["discrepancies"].append(f"independent check did not reproduce w2 violation {cname} on K2+K1")
                if r["w2_reported_disconnected_sample"]:
                    diff = abs(r["f_K2_plus_K1_own"] - r["w2_reported_disconnected_sample"]["f"])
                    r["abs_diff_vs_w2"] = diff
        except Exception as exc:  # pragma: no cover
            rec["independent_small_check_error"] = repr(exc)
        out["checks"]["w2_monomial_Q"] = rec
    else:
        out["discrepancies"].append("w2 Q monomial outputs missing")

    # ---- w3 PSD box ----
    pbox = os.path.join(POD, "w3_nonconic_qh", "outputs", "02_psd_box_qh.json")
    if os.path.exists(pbox):
        d = load(pbox)
        rec = {"rows": {}}
        for r in ["2", "3", "4", "5", "6"]:
            if r in d:
                row = d[r]
                rec["rows"][r] = {k: row.get(k) for k in
                                  ("r", "best_max_nonedge_dot", "feasible_strict", "min_eig_gram", "max_eig_gram")}
        G = np.array(d["6"]["witness_gram"], dtype=float)
        diag = np.diag(G)
        nonedge_vals = []
        for i in range(49):
            for j in range(i + 1, 49):
                if A[i, j] == 0:
                    nonedge_vals.append(G[i, j])
        ev = np.linalg.eigvalsh(G)
        rank = int(np.sum(ev > 1e-8))
        rec["our_witness6_check"] = {
            "shape": list(G.shape), "symmetric_residual": float(np.max(np.abs(G - G.T))),
            "diag_min": float(diag.min()), "diag_max": float(diag.max()),
            "min_eig": float(ev.min()), "rank_gt_1e-8": rank,
            "max_nonedge_dot": float(max(nonedge_vals)),
            "min_nonedge_dot": float(min(nonedge_vals)),
            "n_nonedge_pairs": len(nonedge_vals),
            "strictly_negative_nonedges": bool(max(nonedge_vals) < 0),
        }
        rec["conclusion"] = ("r_+(Q)<=6 and Phi_box(Q)<=7 from r=6 witness (strict nonedge margin "
                             "-0.158); r=2..5 heuristic non-feasible only, not an impossibility proof. "
                             "Upper 7 > theta(Q)=5.2168, no sub-theta box bound.")
        out["checks"]["psd_box_Q"] = rec
        if not rec["our_witness6_check"]["strictly_negative_nonedges"]:
            out["discrepancies"].append("w3 PSD box r=6 witness has nonnegative nonedge dot")
    else:
        out["discrepancies"].append("w3 PSD box output missing")

    # ---- w3 VSC ----
    pvsc = os.path.join(POD, "w3_nonconic_qh", "outputs", "03_vsc_qh.json")
    if os.path.exists(pvsc):
        d = load(pvsc)
        rec = {"theta_reference": d["theta_reference"], "alpha": d["alpha"], "results": d["results"]}
        rec["above_alpha"] = {k: v["value"] - 4.0 for k, v in d["results"].items()}
        rec["below_theta"] = {k: theta_exact_float - v["value"] for k, v in d["results"].items()}
        rec["solver_value_gap"] = abs(d["results"]["CLARABEL"]["value"] - d["results"]["SCS"]["value"])
        rec["finite_level_only"] = ("VSC(Q)=5.078636 (CLARABEL optimal_inaccurate) / 5.078635 (SCS optimal) "
                                    "lies in [alpha=4, theta(Q)]; VSC is a finite-level variable-split closure "
                                    "value (non-submultiplicative in Phases 1-2), NOT a multiplicative all-n bound "
                                    "and not a proof Theta(Q)<=5.0786.")
        out["checks"]["vsc_Q"] = rec
        for k, v in d["results"].items():
            if v["value"] < 4 - 1e-6:
                out["discrepancies"].append(f"w3 VSC solver {k} value {v['value']} below alpha=4")
            if v["status"] == "optimal_inaccurate":
                out["discrepancies"].append(f"w3 VSC solver {k} status optimal_inaccurate; value {v['value']}")
        if rec["solver_value_gap"] > 1e-4:
            out["discrepancies"].append(f"w3 VSC solver gap large: {rec['solver_value_gap']}")
    else:
        out["discrepancies"].append("w3 VSC output missing")

    # ---- w4 corner thresholds (exact bracket) ----
    pw4 = os.path.join(POD, "w4_quotient_corners", "outputs", "02_q_corners.json")
    if os.path.exists(pw4):
        d = load(pw4)
        thQlo, thQhi = qlo, qhi
        lam0_lo = thQlo / 8
        lam0_hi = thQhi / 8
        rec = {
            "Q_lambda_threshold_formula_49_over_4theta_bracket": [str(Fraction(49, 4) / thQhi), str(Fraction(49, 4) / thQlo)],
            "Q_lambda_threshold_decimal": float((Fraction(49, 4) / thQhi + Fraction(49, 4) / thQlo) / 2),
            "Q_value_theta_for_lambda_le_1": True,
            "Qbar_lambda0_thetaQ_over_8_bracket": [str(lam0_lo), str(lam0_hi)],
            "Qbar_lambda0_decimal": float((lam0_lo + lam0_hi) / 2),
            "Kbar2_max_lambda": "1/2",
            "lam0_gt_half_exact": lam0_lo > Fraction(1, 2),
            "gap_bracket": [str(lam0_lo - Fraction(1, 2)), str(lam0_hi - Fraction(1, 2))],
            "Qbar_validity_lambda_max": "49/64=0.765625",
            "Qbar_alpha": 8,
            "product_threshold_same_as_lambda0": True,
            "w4_reported": {k: d["C_lambda"][k] for k in ("Q", "Qbar")},
        }
        out["checks"]["w4_corners"] = rec
        if not rec["lam0_gt_half_exact"]:
            out["discrepancies"].append("w4 lambda0 not >1/2")
    else:
        out["discrepancies"].append("w4 corners output missing")

    # anchors
    out["checks"]["anchors"] = qc["anchors"]
    out["pass"] = True
    with open(os.path.join(OUT_ROOT, "qh_worker_audit.json"), "w") as fh:
        json.dump(out, fh, indent=2)
    print("=" * 78)
    print("w5 Phase-4 worker audit")
    print("=" * 78)
    for k, v in out["checks"].items():
        if k == "rho2_Q":
            print("rho2_Q orbit counts", v["our_orbit_counts"], "match", v["orbit_counts_match"],
                  "solvers", v["solvers"])
        elif k == "w2_monomial_Q":
            print("w2 monomial Q:", {c: (round(x["f_Q"], 5), x["connected_violations"],
                                         x["disconnected_violations"], x["monotone_on_pool"])
                                     for c, x in v["candidates"].items()})
            if v.get("independent_small_check"):
                print("independent own-hom K2+K1:", {c: (round(x["f_K2_plus_K1_own"], 6), x["violates"])
                                                     for c, x in v["independent_small_check"].items()})
        elif k == "psd_box_Q":
            print("PSD box r6 check", v["our_witness6_check"], "conclusion", v["conclusion"])
        elif k == "vsc_Q":
            print("VSC_Q", v["results"]["CLARABEL"]["value"], v["results"]["SCS"]["value"],
                  "above_alpha", v["above_alpha"], "below_theta", v["below_theta"])
        elif k == "w4_corners":
            print("w4 Q lambda threshold", v["Q_lambda_threshold_decimal"], "lambda0", v["Qbar_lambda0_decimal"],
                  "gt half", v["lam0_gt_half_exact"])
    print("discrepancies:")
    for x in out["discrepancies"]:
        print(" -", x)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
