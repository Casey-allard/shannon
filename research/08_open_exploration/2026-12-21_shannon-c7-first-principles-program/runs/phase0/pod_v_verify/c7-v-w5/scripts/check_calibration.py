#!/usr/bin/env python3
"""Independent calibration of the audit compass.

Checks exact small-graph facts by methods that share no code with any pod:
  * alpha(C5)=2, alpha(C7)=3 by MILP and explicit witnesses
  * Lovasz theta by SDP (CLARABEL) against exact closed forms
    theta(C5)=sqrt(5), theta(C7)=7cos(pi/7)/(1+cos(pi/7)), theta(G27)=9
  * G27 = SRG(27,10,1,5): exact integer spectrum identity, rank_Q(I-A)=7,
    explicit minrank-7 Haemers witness, alpha(G27) by MILP
  * exact Shannon-capacity lower codes in C5^2, C5^4, C7, C7^2, C7^3
  * auditing the task brief's phrase "G27 theta=6" against these facts
"""
from __future__ import annotations

import json
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import (  # noqa: E402
    alpha_milp,
    build_cycle,
    build_g27,
    exact_rank_Q,
    is_independent,
    strong_power,
    strong_product,
    theta_formula_odd_cycle,
    theta_sdp,
)

OUT = {}


def log(*a):
    print(*a, flush=True)


def check_theta(name, A, expected, tol):
    try:
        v_cl, st_cl = theta_sdp(A, "CLARABEL")
    except Exception as e:  # pragma: no cover
        v_cl, st_cl = float("nan"), f"ERR {type(e).__name__}: {e}"
    rec = {
        "sdp_clarabel": v_cl,
        "status": st_cl,
        "expected": expected,
        "abs_err": (abs(v_cl - expected) if isinstance(v_cl, float) and math.isfinite(v_cl) else None),
        "tol": tol,
    }
    log(f"theta({name}): CLARABEL={v_cl!r} ({st_cl}) expected={expected!r} err={rec['abs_err']}")
    assert rec["abs_err"] is not None and rec["abs_err"] < tol, rec
    OUT[f"theta_{name}"] = rec
    return rec


def code_record(A, vertices, label):
    ok, conf = is_independent(A, vertices)
    rec = {"label": label, "size": len(vertices), "independent": ok, "conflicts": conf}
    log(f"code {label}: size={len(vertices)} independent={ok} conflicts={conf}")
    assert ok, rec
    OUT.setdefault("codes", []).append(rec)
    return rec


def main():
    import cvxpy as cp

    log("cvxpy", cp.__version__, "solvers", cp.installed_solvers())
    A5, A7 = build_cycle(5), build_cycle(7)
    G27 = build_g27()

    # ---- exact SRG + integer spectrum identity for G27 ----
    deg = G27.sum(1)
    assert set(deg.tolist()) == {10}
    assert np.array_equal(G27, G27.T) and np.all(np.diag(G27) == 0)
    A2 = G27 @ G27
    assert np.all(np.diag(A2) == 10)
    assert np.all(A2[G27 == 1] == 1)
    nonadj = (G27 == 0) & (~np.eye(27, dtype=bool))
    assert np.all(A2[nonadj] == 5)
    I27 = np.eye(27, dtype=np.int64)
    ident = G27 @ G27 @ G27 - 6 * A2 - 45 * G27 + 50 * I27
    assert np.all(ident == 0), "minimal polynomial (x-10)(x-1)(x+5) identity failed"
    log("G27 SRG(27,10,1,5) verified; exact integer identity A^3-6A^2-45A+50I=0 holds")
    OUT["g27_srg"] = {"v": 27, "k": 10, "lam": 1, "mu": 5, "minpoly_identity": True}
    # spectrum multiplicities from trace identities: 10*1 + 1*m1 + (-5)*m5 = 0 and m1+m5=26
    # => m5=6, m1=20 ; rank(I-A)=1+6=7
    rank_IMA = exact_rank_Q(I27 - G27)
    log("exact rank_Q(I - A(G27)) =", rank_IMA, "(expect 7)")
    assert rank_IMA == 7
    OUT["g27_rank_I_minus_A_exact"] = rank_IMA
    # explicit minrank witness: M = I - A.  diagonal 1 != 0; nonedge off-diag 0; rank 7.
    assert np.all(np.diag(I27 - G27) != 0)
    assert np.all((I27 - G27)[nonadj] == 0)
    log("explicit Haemers minrank witness: M=I-A has rank 7_Q, diag=1, zero on nonedges => H(G27)<=7")

    # ---- alpha exact by MILP ----
    a5, s5, st5 = alpha_milp(A5)
    log("alpha(C5) MILP =", a5, st5, "witness", s5)
    assert a5 == 2 and st5 == "optimal"
    OUT["alpha_C5"] = a5

    a7, s7, st7 = alpha_milp(A7)
    log("alpha(C7) MILP =", a7, st7, "witness", s7)
    assert a7 == 3 and st7 == "optimal"
    OUT["alpha_C7"] = a7

    try:
        ag, sg, stg = alpha_milp(G27, time_limit=120.0)
    except Exception as e:
        ag, sg, stg = None, None, f"ERR {e}"
    log("alpha(G27) MILP =", ag, stg)
    OUT["alpha_G27"] = {"value": ag, "status": stg, "witness": sg}

    # ---- theta exact calibration ----
    check_theta("C5", A5, math.sqrt(5.0), 5e-9)
    check_theta("C7", A7, theta_formula_odd_cycle(7), 5e-9)
    check_theta("G27", G27, 9.0, 5e-8)
    log("theta(C7) formula =", repr(theta_formula_odd_cycle(7)))
    OUT["theta_C7_closed_form"] = theta_formula_odd_cycle(7)
    OUT["theta_C5_closed_form"] = math.sqrt(5.0)

    # ---- explicit theta primal witness for C5 in exact arithmetic ----
    # circulant X: x0=1/5, x_{+-1}=0, x_{+-2}=(sqrt5-1)/10.
    s5r = math.sqrt(5.0)
    x2 = (s5r - 1.0) / 10.0
    X5 = np.zeros((5, 5))
    for i in range(5):
        X5[i, i] = 0.2
        X5[i, (i + 2) % 5] = x2
        X5[i, (i - 2) % 5] = x2
    ev5 = np.linalg.eigvalsh(X5)
    obj5 = float(X5.sum())
    log("C5 explicit circulant theta witness: eigen min", ev5.min(), "obj", obj5, "sqrt5", s5r)
    assert ev5.min() > -1e-14 and abs(obj5 - s5r) < 1e-14
    assert np.all(np.abs(X5[A5 == 1]) < 1e-15) and abs(np.trace(X5) - 1) < 1e-15
    OUT["C5_theta_primal_witness"] = {"objective": obj5, "lambda_min": float(ev5.min()), "trace": float(np.trace(X5))}

    # ---- exact independent-set codes (lower bounds on Theta) ----
    # C5^2: {(t, 2t mod 5)}
    A25 = strong_power(A5, 2)
    code_record(A25, [(t, (2 * t) % 5) for t in range(5)], "C5^2 {t,2t} size 5")
    # C5^4: Cartesian product of the C5^2 code -> 25 vertices, rate sqrt(5)
    C2 = [(t, (2 * t) % 5) for t in range(5)]
    C4 = [(a, b, c, d) for (a, b) in C2 for (c, d) in C2]
    A54 = strong_power(A5, 4)
    code_record(A54, C4, "C5^4 product code size 25")
    # C5^2 exact alpha by MILP
    a52, s52, st52 = alpha_milp(A25)
    log("alpha(C5^2) MILP =", a52, st52)
    assert a52 == 5
    OUT["alpha_C5sq"] = a52

    # C7 single-copy code {0,2,4}
    code_record(A7, [0, 2, 4], "C7 {0,2,4} size 3")
    # C7^2 alpha exact by MILP
    A72 = strong_power(A7, 2)
    a72, s72, st72 = alpha_milp(A72, time_limit=120.0)
    log("alpha(C7^2) MILP =", a72, st72)
    if a72 is not None:
        code_record(A72, s72, f"C7^2 optimal code size {a72}")
    OUT["alpha_C7sq"] = {"value": a72, "status": st72}
    # C7^3 alpha exact by MILP is optional (slow); default: not attempted here,
    # prior record alpha(C7^3)=33 is NOT re-certified by this script.
    a73 = None
    st73 = "not attempted (slow MILP; prior record alpha(C7^3)=33)"
    if "--with-c7cube" in sys.argv:
        A73 = strong_power(A7, 3)
        a73, s73, st73 = alpha_milp(A73, time_limit=60.0)
        log("alpha(C7^3) MILP =", a73, st73)
        if a73 is not None:
            code_record(A73, s73, f"C7^3 code size {a73}")
    OUT["alpha_C7cube"] = {"value": a73, "status": st73}

    # ---- rates ----
    th7 = theta_formula_odd_cycle(7)
    rates = {
        "C5_1": {"alpha": 2, "alpha_over_theta_1": 2 / math.sqrt(5)},
        "C5_2": {"alpha": 5, "alpha_over_theta_2": 5 / 5.0},
        "C7_1": {"alpha": 3, "alpha_over_theta_1": 3 / th7},
        "C7_2": {"alpha": a72, "alpha_over_theta_2": (a72 ** 0.5) / th7 if a72 else None},
        "C7_3": {"alpha": a73, "alpha_over_theta_3": (a73 ** (1 / 3)) / th7 if a73 else None},
    }
    log("rate ratios (alpha(G^k))^(1/k)/theta:", json.dumps(rates, indent=1))
    OUT["rates"] = rates

    # ---- audit of the brief's "G27 theta=6" ----
    rem = {
        "brief_phrase": "G27 theta=6",
        "actual_theta_G27_sdp": OUT["theta_G27"]["sdp_clarabel"],
        "actual_alpha_G27": ag,
        "haemers_minrank_ub": 7,
        "note": "theta(G27) is 9 (and alpha(G27)=6); 'theta=6' in the brief matches alpha, not Lovasz theta nor the Haemers bound 7. See calibration_suite.py constants HAEMERS_G27_UB=7, VARTHETA_G27=9.",
    }
    log("calibration note:", json.dumps(rem))
    OUT["g27_brief_discrepancy"] = rem
    OUT["all_calibration_assertions_passed"] = True
    log("ALL CALIBRATION ASSERTIONS PASSED")


if __name__ == "__main__":
    main()
