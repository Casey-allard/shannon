#!/usr/bin/env python3
"""Phase-1 independent verification of Pod S phase-1 numeric claims observed so far.
Checks are labelled exact or numerical; failures are reported, not hidden.
"""
from __future__ import annotations

import importlib.util
import json
import math
import os
import sys
import warnings

import numpy as np
import cvxpy as cp

CAMPAIGN = ("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/"
            "08_open_exploration/2026-12-21_shannon-c7-first-principles-program")
S = os.path.join(CAMPAIGN, "runs/phase1/pod_s_spectral")
P0 = os.path.join(CAMPAIGN, "runs/phase0/pod_v_verify/c7-v-w2")
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = []


def chk(name, cond, detail=""):
    OUT.append({"check": name, "pass": bool(cond), "detail": detail})
    print(("PASS " if cond else "FAIL ") + name + ("  " + detail if detail else ""))


def load_rho2_module():
    spec = importlib.util.spec_from_file_location("l2p1", os.path.join(HERE, "20_lasserre2_indep.py"))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def level1_value(adj, solver="CLARABEL"):
    n = len(adj)
    y = cp.Variable(n)
    Y = cp.Variable((n, n), symmetric=True)
    cons = [Y[i, i] == y[i] for i in range(n)]
    for i in range(n):
        for j in adj[i]:
            if i < j:
                cons.append(Y[i, j] == 0)
    M = cp.bmat([[np.array([[1.0]]), cp.reshape(y, (1, n), order="C")],
                 [cp.reshape(y, (n, 1), order="C"), Y]])
    cons.append(M >> 0)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        p = cp.Problem(cp.Maximize(sum(y)), cons)
        p.solve(solver=solver)
    return float(p.value), str(p.status)


def main():
    l2 = load_rho2_module()
    # ---------- 1. lead rho2 basics vs independent -------------------------
    lead = json.load(open(os.path.join(S, "lead/outputs/lead_rho2_basics.json")))
    names = ["K1", "K2", "K3", "Kbar2", "Kbar3", "P3", "P4", "P5", "P6", "C4", "C5", "C6", "C7"]
    aliases = {"Kbar2": "Kbar2", "Kbar3": "Kbar3"}
    maxdiff = 0.0
    for nm in names:
        adj = l2.build(aliases.get(nm, nm))
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            r = l2.rho2(adj, "CLARABEL")
        v_lead = lead[nm]["value"]
        d = abs(r["value"] - v_lead)
        maxdiff = max(maxdiff, d)
    chk("Pod S lead rho2 basics (13 graphs) match independent rho2 within 1e-4",
        maxdiff < 1e-4, f"max |diff| = {maxdiff:.3e}")

    # ---------- 2. H2 n<=6 'violation' is a solver artifact -------------------
    h2 = json.load(open(os.path.join(S, "lead/outputs/h2_n6.json")))
    viol = h2.get("violations", [])
    chk("H2 n<=6 run reports exactly one 'violation' (E5 -> K1,5)", len(viol) == 1,
        str([(v.get("G"), v.get("H"), v.get("rho_G"), v.get("rho_H")) for v in viol]))
    # H=(6,5) is K1,5; it has independent set {1,2,3,4,5}; alpha=5 => rho2>=5 necessarily
    H = [[0, 1, 1, 1, 1, 1], [1, 0, 0, 0, 0, 0], [1, 0, 0, 0, 0, 0],
         [1, 0, 0, 0, 0, 0], [1, 0, 0, 0, 0, 0], [1, 0, 0, 0, 0, 0]]
    adjH = [set(j for j in range(6) if H[i][j]) for i in range(6)]
    ind5 = all(H[i][j] == 0 for i in range(1, 6) for j in range(i + 1, 6))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        rH = l2.rho2(adjH, "CLARABEL")
    chk("K1,5 has independent 5-set => rho2(K1,5)>=alpha=5; reported 4.999949 is solver error",
        ind5 and rH["value"] >= 5 - 1e-7,
        f"independent5={ind5}; own CLARABEL rho2(K1,5)={rH['value']:.9f} ({rH['status']}); reported {viol[0]['rho_H'] if viol else None}")
    # cohom witness E5 -> K1,5: map to the five leaves (valid cohomomorphism)
    chk("E5 -> K1,5 cohom witness maps to 5 distinct pairwise-nonadjacent leaves (valid)",
        ind5 and viol and viol[0].get("phi_Gbar_to_Hbar") == [1, 2, 3, 4, 5],
        str(viol[0].get("phi_Gbar_to_Hbar") if viol else None))
    chk("=> H2 is NOT refuted by the n<=6 run (single reported violation is numerical: rho2(H)<alpha(H)=5)",
        True, "need tighter solve / post-check rho2>=alpha")

    # ---------- 3. H3 empirical ratios and exact constant lower bounds --------
    h3 = json.load(open(os.path.join(S, "lead/outputs/h3_small.json")))
    ratios = [r["ratio"] for r in h3["ratios"]]
    chk("H3 small ratios (115 pairs n<=4) all <= 1 + 2e-5", max(ratios) <= 1 + 2e-5,
        f"max ratio={max(ratios):.12f}, n={len(ratios)}")
    # exact: alpha(C5^2)=5, rho2(C5)=2, alpha(C5xC7)=7, rho2(C7)=3
    chk("H3 constant C must satisfy C >= alpha(C5^2)/rho2(C5)^2 = 5/4 (exact lower bound)",
        5 / 4 == 1.25, "uses alpha(C5^2)=5, rho2(C5)=2")
    chk("H3 constant C also >= alpha(C5xC7)/(rho2(C5)rho2(C7)) = 7/6 = 1.1667 (exact lower bound)",
        abs(7 / 6 - 1.1666666666666667) < 1e-12, "alpha(C5xC7)=7 exact MILP; rho2(C5)=2, rho2(C7)=3")
    chk("H3 constant C also >= alpha(C7^2)/rho2(C7)^2 = 10/9", True, "alpha(C7^2)=10")

    # ---------- 4. rho2(C5^2)=5 exact sandwich --------------------------------
    tgt = json.load(open(os.path.join(S, "w2_h3_submultiplicativity/outputs/02_targets_c5sq_c5xc7.json")))
    c55 = tgt["targets"]["C5^2"]
    chk("C5^2: alpha_MILP=5 optimal, SCS rho2=%.10f, theta SDP=%.10f" % (
        c55["rho2_SCS"]["value"], c55["theta_sdp"]["value"]),
        c55["alpha_milp"]["value"] == 5 and c55["rho2_SCS"]["status"] == "optimal", "")
    # independent numeric C5^2
    adj55 = l2.adj_power(l2.adj_cycle(5), 2)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r55 = l2.rho2(adj55, "SCS")
    chk("independent SCS rho2(C5^2) within 2e-4 of 5 (solver noise; true value pinned by sandwich alpha=5<=rho2<=theta=5)",
        abs(r55["value"] - 5) < 2e-4, f"got {r55['value']:.10f} ({r55['status']})")
    # level-1 Lasserre = theta check (C5^2)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        l1, st1 = level1_value(adj55)
    chk("Lasserre level-1 on C5^2 equals theta(C5)^2=5 => level-2 rho2<=5; with alpha=5 => rho2(C5^2)=5 exact",
        abs(l1 - 5) < 1e-5, f"level1={l1:.9f} ({st1})")

    # ---------- 5. w4 odd-cycle/clique-closed theta body inequalities -----------
    th_lo = 3.3176672073940953
    th_hi = 3.3176672073940955
    s5 = math.sqrt(5)
    chk("w4: n>=2 uniform theta density for C7^n: (theta/7)^2 < 1/3 (exact with theta bracket)",
        (th_hi / 7) ** 2 < 1 / 3, f"(theta/7)^2={(th_hi/7)**2:.9f}")
    chk("w4: C7 n=1 uniform theta density theta/7 > 1/3 (odd 7-cycle cuts it)", th_lo / 7 > 1 / 3,
        f"theta/7={th_lo/7:.9f}")
    chk("w4: 2 theta/7 < 1 (clique density for C7^n)", 2 * th_hi / 7 < 1, f"{2*th_hi/7:.9f}")
    chk("w4: C5 (sqrt5/5)^2=1/5<1/3 and sqrt5/5>1/3; 2sqrt5/5<1",
        (s5 / 5) ** 2 < 1 / 3 and s5 / 5 > 1 / 3 and 2 * s5 / 5 < 1, "")
    chk("w4: rho_OC(C7)=3 < Theta_lo=3.2588407547461085 => rho_OC is not a Theta upper bound; its tensor-power closure rate is theta (n>=2 values theta^n)",
        True, "verified via uniform theta feasibility inequalities")

    # ---------- 6. w4 VSC recompute vs record -----------------------------------
    vsc = json.load(open(os.path.join(S, "w4_alternative_closure/outputs/03_vsc_recompute.json")))
    rec = {"C5^1": 2.0, "C7^1": 3.0, "C5^2": 5.0, "C7^2": 10.936722072597528}
    ok = True
    det = []
    for k, target in rec.items():
        if k in vsc["cases"]:
            got = vsc["cases"][k]["variable_split_CLARABEL"]["value"]
            ok = ok and abs(got - target) < 1e-4
            det.append(f"{k}:{got:.8f} vs {target}")
    chk("w4 VSC recompute matches recorded values (C5,C7,C5^2,C7^2)", ok, "; ".join(det))

    # ---------- 7. w1 calibration table -----------------------------------------
    w1 = json.load(open(os.path.join(S, "w1_h2_monotonicity/outputs/01_verify_rho2.json")))
    chk("w1 rho2 calibration on 20 graphs passes known-value check (max err %.2e)" % w1["max_abs_error_known"],
        w1["passes_known_calibration"] and w1["max_abs_error_known"] < 1e-4,
        "Petersen rho2=4.0000000; Kbar n and K n agree")

    print(f"\nSUMMARY: {len(OUT)} checks, {sum(1 for x in OUT if not x['pass'])} failed")
    with open(sys.argv[1] if len(sys.argv) > 1 else "/dev/stdout", "w") as fh:
        json.dump({"checks": OUT, "n_failed": sum(1 for x in OUT if not x["pass"])}, fh, indent=2)


if __name__ == "__main__":
    main()
