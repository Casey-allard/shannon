#!/usr/bin/env python3
"""w5 Phase-6 independent Paley13 certification.

P13 = Paley graph on F13: vertices 0..12, edges when difference is a nonzero
quadratic residue mod 13 (QR={1,3,4,9,10,12}); SRG(13,6,2,3), self-complementary
(map x->2x sends QR to NQR), vertex-transitive.

Proves/checks:
  * alpha(P13)=3: 3-set witness {0,2,7}; Hoffman bound sqrt(13)<4 => alpha<=3;
  * theta(P13)=sqrt(13): theta(P13)*theta(P13bar)=|V| for vertex-transitive
    graphs (Lovasz), and P13~P13bar => theta^2=13; also check theta SDP
    CLARABEL/SCS numerically;
  * alpha(P13^2)=13 exact: 13-set witness {(x,2x mod13)} in P13 boxtimes P13
    (0 conflicts) and theta(P13^2)=theta(P13)^2=13 by vertex-transitive strong
    product multiplicativity, so 13<=alpha<=theta=13.
  * w2's reported rho2(P13) numeric SCS value read from Phase-5 output; compute
    R=13/rho2^2 numerically and conservative rho2<=3.01 bound.

Run:
 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
   /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/paley13_cert.py
"""
from __future__ import annotations

import json
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT_ROOT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
CAMPAIGN = os.path.normpath(os.path.join(HERE, "..", "..", "..", "..", ".."))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
from graphs import max_independent_exact_bnb  # noqa: E402


def build_paley(p=13):
    QR = sorted({(x * x) % p for x in range(1, p)})
    A = np.zeros((p, p), dtype=int)
    for i in range(p):
        for j in range(p):
            if i != j and (j - i) % p in QR:
                A[i, j] = 1
    return A, QR


def theta_sdp(A, solver):
    import cvxpy as cp
    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j]:
                cons.append(X[i, j] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    t0 = time.time()
    prob.solve(solver=solver)
    return {"solver": solver, "status": str(prob.status), "value": float(prob.value),
            "seconds": round(time.time() - t0, 3)}


def main():
    p = 13
    A, QR = build_paley(p)
    NQR = sorted(set(range(1, p)) - set(QR))
    out = {"definition": "Paley13: Cay(F13, QR)", "QR": QR, "NQR": NQR,
           "n": p, "edges": int(A.sum() // 2), "degree": int(A.sum(1)[0])}
    # SRG checks
    A2 = A @ A
    srglam = int(A2[0, 1]); srgmu = int(A2[0, next(j for j in range(1, p) if not A[0, j])])
    out["SRG"] = {"lambda": srglam, "mu": srgmu}
    # self-complementary map x->2x: 2*QR=NQR; edges of P map to nonedges
    comp_ok = sorted((2 * x) % p for x in QR) == NQR
    # vertex transitive translations
    trans_ok = all(A[(i + t) % p, (j + t) % p] == A[i, j] for t in range(p) for i in range(p) for j in range(p))
    out["self_complementary_map_x_2x"] = comp_ok
    out["vertex_transitive_translations"] = trans_ok
    # alpha exact via B&B and witness
    adj_list = [set(np.flatnonzero(A[i]).tolist()) for i in range(p)]
    bb = max_independent_exact_bnb(adj_list)
    witness3 = [0, 2, 7]
    w3ok = all(A[witness3[i], witness3[j]] == 0 for i in range(3) for j in range(i + 1, 3))
    out["alpha_P13"] = {"bnb_alpha": bb["value"], "bnb_nodes": bb.get("nodes"),
                        "witness": witness3, "witness_independent": w3ok,
                        "hoffman_upper_floor": int(math.floor(math.sqrt(13))),
                        "hoffman_bound": math.sqrt(13)}
    # theta SDP
    out["theta_P13_sdp"] = {"CLARABEL": theta_sdp(A, "CLARABEL"), "SCS": theta_sdp(A, "SCS")}
    out["theta_P13_exact"] = {
        "value": "sqrt(13)",
        "decimal": math.sqrt(13),
        "proof": "P13 vertex-transitive (Cayley on F13) and self-complementary (x->2x sends QR to NQR), so theta(P13)*theta(P13bar)=13 and theta(P13bar)=theta(P13), hence theta(P13)=sqrt(13).",
    }
    # P13^2 witness {(x,2x mod13)}
    pts = [(x, (2 * x) % p) for x in range(p)]
    conflicts = []
    for i in range(p):
        a1, a2 = pts[i]
        for j in range(i + 1, p):
            b1, b2 = pts[j]
            same1 = a1 == b1; same2 = a2 == b2
            adj1 = bool(A[a1, b1]); adj2 = bool(A[a2, b2])
            if (same1 or adj1) and (same2 or adj2) and not (same1 and same2):
                conflicts.append((i, j))
    out["P13_sq"] = {
        "n": p * p, "candidate_13set": [list(x) for x in pts],
        "distinct": len(set(pts)) == p, "pairs_checked": p * (p - 1) // 2,
        "conflicts": len(conflicts), "valid_independent": len(conflicts) == 0 and len(set(pts)) == p,
        "alpha_lower": 13,
        "theta_P13_sq": 13.0,
        "alpha_exact_via_sandwich": 13,
        "proof": "13<=alpha(P13^2)<=theta(P13^2)=theta(P13)^2=13.",
    }
    # Phase-5 w2 rho2 numeric value
    w2p = os.path.join(CAMPAIGN, "runs", "phase5", "pod_s_spectral", "w2_unbounded_search", "outputs", "01_unbounded_ratio_report.json")
    rho_info = {}
    if os.path.exists(w2p):
        with open(w2p) as fh:
            w2 = json.load(fh)
        pal = w2.get("Paley13", {})
        rho = pal.get("rho2_P13_SCS")
        rho_info = {"w2_recorded_rho2_P13_SCS": rho, "w2_status": pal.get("rho2_P13_status"),
                    "w2_recorded_theta": pal.get("theta_P13"), "w2_alpha_sq_recorded": pal.get("alpha_P13_sq_exact_MILP"),
                    "note": "rho2(P13) SCS value read from Phase-5 w2 output, not independently re-solved here; alpha(P13^2)=13 is certified above by witness+theta sandwich."}
        if rho:
            rho_info["R_using_w2_rho2"] = 13.0 / (rho * rho)
            rho_info["R_with_conservative_rho2_le_3_01"] = 13.0 / (3.01 ** 2)
    out["rho2_P13"] = rho_info
    out["pass"] = bool(out["alpha_P13"]["bnb_alpha"] == 3 and w3ok and
                       out["P13_sq"]["valid_independent"] and comp_ok and trans_ok and srglam == 2 and srgmu == 3)
    with open(os.path.join(OUT_ROOT, "paley13_cert.json"), "w") as fh:
        json.dump(out, fh, indent=2)
    print("=" * 78)
    print("w5 Phase-6 Paley13 certification")
    print("=" * 78)
    print("P13 n", p, "edges", out["edges"], "degree", out["degree"], "SRG", out["SRG"],
          "self-comp", comp_ok, "transitive", trans_ok)
    print("alpha(P13) B&B", bb["value"], "witness", witness3, "valid", w3ok)
    print("theta SDP", out["theta_P13_sdp"], "exact", math.sqrt(13))
    print("13-set valid", out["P13_sq"]["valid_independent"], "conflicts", len(conflicts),
          "theta(P13^2)=13 => alpha=13 exact")
    print("rho2 P13:", rho_info)
    print("PASS" if out["pass"] else "FAIL")
    return 0 if out["pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
