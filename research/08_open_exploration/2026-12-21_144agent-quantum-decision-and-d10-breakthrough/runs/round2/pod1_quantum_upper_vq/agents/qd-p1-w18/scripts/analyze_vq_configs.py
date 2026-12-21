#!/usr/bin/env python3
"""Round-2 qd-p1-w18: scalar K_V tests on extremal Gap configurations.

Outputs outputs/vq_config_tests.json.
Configurations tested:
  (1) Hales n=7 classical protocol on C7^2 (d=1, m=10)
  (2) w20 d=7 cyclic-projection witness (P_b P_{b+1}=0, lambda_max(sum P_b)=22/7>3)
  (3) w19 d=4 sum13 subspace counterexample (SDL) -- converted to optimal
      strip-local PSD effects (per-message SDP, H=I_4/4)
  (4) exact m=11 scalar obstruction: H=I_d/d, V_Q=(44/49)H.

All quantities use tau(X)=Tr(X)/d.  Definitions:
  a = tau(H^2), b = tau(H V_Q), c = tau(V_Q^2).
K_V w=1 compression is [[a,b],[b,c]] >= 0, i.e. a*c >= b^2.
Protocol consequences: c <= b <= a (see GAP_STRIP_VQ.md).
"""
import json
import math
import os
from fractions import Fraction

import numpy as np
import cvxpy as cp

HERE = os.path.dirname(os.path.abspath(__file__))
AGENT = os.path.dirname(HERE)
OUT = os.path.join(AGENT, "outputs")
POD = os.path.dirname(os.path.dirname(AGENT))
os.makedirs(OUT, exist_ok=True)

HALES7 = [(0, 0), (0, 2), (1, 5), (2, 1), (2, 3), (3, 5),
          (4, 1), (4, 3), (5, 6), (6, 4)]


def tau(X, d):
    return float(np.trace(X).real) / d


def kv_scalar(H, VQ, d):
    a = tau(H @ H, d)
    b = tau(H @ VQ, d)
    c = tau(VQ @ VQ, d)
    return {"a_tau_H2": a, "b_tau_HVQ": b, "c_tau_VQ2": c,
            "ac_minus_b2": a * c - b * b,
            "b2_over_ac": (b * b / (a * c)) if a * c > 0 else None,
            "c_le_b": c <= b + 1e-12, "b_le_a": b <= a + 1e-12,
            "psd_2x2_min_eig": float(np.linalg.eigvalsh(
                np.array([[a, b], [b, c]])).min())}


def kv_full_min_eig(H, VQ, ops, d):
    """Min eig of K_V Gram on the list of self-adjoint operators `ops`."""
    M = len(ops)
    K = np.zeros((2 * M, 2 * M), dtype=complex)
    Hops = [H @ w for w in ops]
    Vops = [VQ @ w for w in ops]
    for i in range(M):
        for j in range(M):
            K[i, j] = np.trace(Hops[i].conj().T @ Hops[j]) / d
            K[i, M + j] = np.trace(Hops[i].conj().T @ Vops[j]) / d
            K[M + i, j] = np.trace(Vops[i].conj().T @ Hops[j]) / d
            K[M + i, M + j] = np.trace(Vops[i].conj().T @ Vops[j]) / d
    return float(np.linalg.eigvalsh(K).min())


def confusable(u, v, n=7):
    return (min((u[0] - v[0]) % n, (v[0] - u[0]) % n) <= 1 and
            min((u[1] - v[1]) % n, (v[1] - u[1]) % n) <= 1)


def test_hales():
    m = len(HALES7)
    assert m == 10
    indep = all(not confusable(HALES7[i], HALES7[j])
                for i in range(m) for j in range(i))
    assert indep
    H = np.array([[1.0]])
    squares = []
    for a in range(7):
        for b in range(7):
            Q = {(a, b), (a, (b + 1) % 7), ((a + 1) % 7, b),
                 ((a + 1) % 7, (b + 1) % 7)}
            cnt = sum(1 for u in HALES7 if u in Q)
            VQ = np.array([[float(cnt)]])
            s = kv_scalar(H, VQ, 1)
            s.update({"square": [a, b], "V_Q_value": cnt,
                      "lambda_max_KV": float(np.linalg.eigvalsh(
                          np.array([[1.0, float(cnt)], [float(cnt),
                                                        float(cnt ** 2)]])).max())})
            squares.append(s)
    strip_masses = []
    S_a = []
    for a in range(7):
        P = {(a, c) for c in range(7)} | {((a + 1) % 7, c) for c in range(7)}
        mass = sum(1 for u in HALES7 if u in P)
        strip_masses.append(mass)
        S_a.append(7 - 2 * mass)
    return {
        "name": "Hales n=7 classical protocol on C7^2",
        "d": 1, "m": m, "independent_set": HALES7,
        "independent_verified": indep,
        "strip_masses_Tr_VP": strip_masses,
        "S_a": S_a, "D": sum(S_a),
        "scalar_KV_all_squares_max_ac_minus_b2":
            max(s["ac_minus_b2"] for s in squares),
        "scalar_KV_all_squares_min_2x2_eig":
            min(s["psd_2x2_min_eig"] for s in squares),
        "sample_square_cases": {
            "occupied": next(s for s in squares if s["V_Q_value"] == 1),
            "empty": next(s for s in squares if s["V_Q_value"] == 0),
        },
        "full_KV_min_eig_toy_W": kv_full_min_eig(
            H, np.array([[1.0]]), [np.array([[1.0]])], 1),
        "note": "All squares have V_Q in {0,1}; scalar K_V is rank-one and "
                "saturated (ac=b^2). Strip inequality holds.",
    }


def test_w20():
    d = 7
    U = np.zeros((d, d), dtype=float)
    for k in range(d):
        U[(k + 1) % d, k] = 1.0  # cyclic shift (Ux)_?; exact cyclic either way
    w = np.array([4, 15, -5, 15, 0, 5, 10], dtype=float)
    assert abs(w @ (U @ w)) < 1e-12
    assert abs(w.sum() - 44) < 1e-12 and abs(w @ w - 616) < 1e-12
    P0 = np.outer(w, w) / 616.0
    Ps = [np.linalg.matrix_power(U, b) @ P0 @ np.linalg.matrix_power(U, b).T
          for b in range(d)]
    idem_err = max(float(np.linalg.norm(P @ P - P)) for P in Ps)
    adj_err = max(float(np.linalg.norm(Ps[b] @ Ps[(b + 1) % d]))
                  for b in range(d))
    ranks = [int(round(float(np.trace(P).real))) for P in Ps]
    Ssum = sum(Ps)
    lam_max = float(np.linalg.eigvalsh(Ssum).max())
    H = np.eye(d) / d
    # strip-local interpretation: message i=b at column b, C_b = P_b/d, tau=Tr/d
    C = [P / d for P in Ps]
    # square Q_{0,0}: rows {0,1}, cols {0,1}: messages 0 (col0) and 1 (col1)
    VQ = C[0] + C[1]
    scalar = kv_scalar(H, VQ, d)
    # toy full K_V on span{I,H,V_Q}
    ops = [np.eye(d), H, VQ]
    full_eig = kv_full_min_eig(H, VQ, ops, d)
    strip_mass = sum(float(np.trace(Cb).real) for Cb in C)
    return {
        "name": "w20 d=7 cyclic-projection witness",
        "d": d, "w": w.tolist(), "norm2": float(w @ w), "sum_w": float(w.sum()),
        "w_dot_Uw": float(w @ (U @ w)),
        "idempotence_max_err": idem_err,
        "adjacent_product_max_norm": adj_err,
        "ranks": ranks, "sum_ranks": sum(ranks),
        "lambda_max_sum_P_b": lam_max, "lambda_max_expected_22_7": 22 / 7,
        "strip_local_H": "I_7/7",
        "strip_mass_Tr_VP": strip_mass,
        "square_Q00_VQ": "C_0+C_1=(P_0+P_1)/7",
        "scalar_KV": scalar,
        "full_KV_min_eig_toy_W(1,H,VQ)": full_eig,
        "interpretation": "Operator bound sum_b P_b<=3I fails (22/7>3), "
                          "but scalar K_V holds strictly: a*c-b^2>0, c=b<a; "
                          "strip mass = 1 <= 3.",
    }


def load_w19():
    path = os.path.join(POD, "agents", "qd-p1-w19", "outputs",
                        "exact_d4_sum13.json")
    with open(path) as fh:
        return json.load(fh)


def test_w19():
    j = load_w19()
    active = j["active"]
    vecs = np.array(j["vectors"], dtype=float)
    d = 4
    U = [vecs[a] / np.linalg.norm(vecs[a]) for a in range(len(active))]
    orth_err = 0.0
    for a in range(len(active)):
        i, b, _ = active[a]
        for cidx in range(a + 1, len(active)):
            ii, bb, _ = active[cidx]
            if i != ii and min((b - bb) % 7, (bb - b) % 7) <= 1:
                orth_err = max(orth_err, abs(float(U[a] @ U[cidx])))
    # message spans dims
    dims = []
    for i in range(7):
        cols = [U[a] for a in range(len(active)) if active[a][0] == i]
        M = sum(np.outer(v, v) for v in cols) if cols else np.zeros((d, d))
        dims.append(int(np.sum(np.linalg.eigvalsh(M) > 1e-8)))
    assert dims == [1, 2, 2, 2, 2, 2, 2] and sum(dims) == 13

    H = np.eye(d) / d
    per_msg = []
    # analytic two-line optimum: max(1/4, 1/(2(1+|cos|))) but c<=1 always
    # gives 1/(2(1+|cos|)); for identical lines |cos|=1 -> 1/4.
    C_eff = {}  # (message, column) -> matrix
    total = 0.0
    for i in range(7):
        slots = [a for a, (ii, b, k) in enumerate(active) if ii == i]
        cosv = abs(float(U[slots[0]] @ U[slots[1]])) if len(slots) == 2 else 1.0
        val_analytic = 1.0 / (2.0 * (1.0 + cosv)) if len(slots) == 2 else 0.25
        # per-slot symmetric lambda: total=2t -> t=1/(4(1+cos))
        t = val_analytic / 2.0 if len(slots) == 2 else 0.25
        P = [np.outer(U[a], U[a]) for a in slots]
        lam = cp.Variable(len(slots), nonneg=True)
        Mv = sum(lam[tidx] * P[tidx] for tidx in range(len(slots)))
        prob = cp.Problem(cp.Maximize(cp.sum(lam)),
                          [Mv << np.eye(d) / d])
        prob.solve(solver=cp.CLARABEL, max_iter=500)
        sdp_val = float(prob.value)
        total += val_analytic
        for tidx, a in enumerate(slots):
            C_eff[(i, active[a][1])] = t * P[tidx]
        per_msg.append({
            "message": i,
            "columns": [active[a][1] for a in slots],
            "abs_cos_angle": cosv,
            "sdp_value": sdp_val,
            "formula_value": val_analytic,
            "sdp_minus_formula": sdp_val - val_analytic,
            "per_slot_weight": t,
            "solver_status": prob.status,
        })
    # V_Q for square Q_{0,0} = rows{0,1} x cols{0,1}: B_i(Q0)=C_i^0+C_i^1
    VQ = sum((C_eff.get((i, 0), np.zeros((d, d))) +
              C_eff.get((i, 1), np.zeros((d, d)))) for i in range(7))
    scalar = kv_scalar(H, VQ, d)
    # also total trace of effects on strip = strip mass
    strip_mass = sum(float(np.trace(C).real) for C in C_eff.values())
    # check each M_i <= H
    slack_min = 1e9
    for i in range(7):
        Mi = sum((C_eff.get((i, b), np.zeros((d, d))) for b in range(7)),
                 np.zeros((d, d)))
        slack_min = min(slack_min, float(np.linalg.eigvalsh(H - Mi).min()))
    # toy full K_V on span{I,H,V_Q}
    full_eig = kv_full_min_eig(H, VQ, [np.eye(d), H, VQ], d)
    return {
        "name": "w19 d=4 sum13 subspace counterexample (SDL refutation)",
        "d": d, "m": 7, "dims_V_i": dims, "sum_dims": sum(dims), "3d": 12,
        "max_forbidden_inner_product": orth_err,
        "max_strip_local_objective_over_ranges": total,
        "threshold_3": 3.0,
        "per_message": per_msg,
        "strip_mass_TrVP_at_optimum": strip_mass,
        "min_eig_H_minus_M_i": slack_min,
        "square_Q00_scalar_KV": scalar,
        "full_KV_min_eig_toy_W(1,H,VQ)": full_eig,
        "interpretation": "Refutes SDL (sum dim V_i=13>12) but the actual "
                          "strip-local PSD objective is only ~2.0137 < 3, "
                          "and scalar K_V is satisfied. Not a strip "
                          "counterexample.",
    }


def test_m11_scalar_replica():
    # exact rationals at d=4, m=11: H=I/4, V_Q=(44/49)H=(11/49)I
    d = 4
    a = Fraction(1, 16)
    b = Fraction(11, 196)
    c = Fraction(121, 2401)
    assert a * c == b * b
    assert c <= b <= a
    tau_VQ = Fraction(11, 49)
    assert tau_VQ == Fraction(44, 49 * d)
    # if replicated on all 7 squares of each strip: Tr V_P = 7/2 Tr V_Q = 22/7
    tr_VP = Fraction(7, 2) * d * tau_VQ
    assert tr_VP == Fraction(22, 7)
    # general formula
    return {
        "name": "abstract m=11 scalar K_V obstruction",
        "d": d, "m": 11,
        "H": "I_4/4", "V_Q": "(44/49) H = (11/49) I_4",
        "a_tau_H2": str(a), "b_tau_HVQ": str(b), "c_tau_VQ2": str(c),
        "a_times_c_equals_b_squared": True,
        "c_le_b_le_a": True,
        "tau_VQ": str(tau_VQ),
        "equals_44_over_49d": True,
        "replicated_strip_Tr_VP": str(tr_VP),
        "replicated_strip_Tr_VP_float": float(tr_VP),
        "interpretation": "All scalar K_V consequences (w=1 compression, "
                          "c<=b<=a) are satisfied/saturated at the exact "
                          "m=11 symmetric average, yet Tr V_P=22/7>3. "
                          "Scalar K_V alone cannot prove the strip bound.",
    }


def main():
    out = {
        "definitions": {
            "tau": "Tr(X)/d", "a": "tau(H^2)", "b": "tau(H V_Q)",
            "c": "tau(V_Q^2)", "K_V_w1": "[[a,b],[b,c]] >= 0",
            "protocol_consequences": "c <= b <= a (derived in GAP_STRIP_VQ.md)"
        },
        "hales": test_hales(),
        "w20_d7_witness": test_w20(),
        "w19_d4_sum13_counterexample": test_w19(),
        "m11_scalar_obstruction": test_m11_scalar_replica(),
    }
    with open(os.path.join(OUT, "vq_config_tests.json"), "w") as fh:
        json.dump(out, fh, indent=2)
    print("wrote outputs/vq_config_tests.json")
    print("Hales strip masses:", out["hales"]["strip_masses_Tr_VP"],
          "D=", out["hales"]["D"])
    print("w20 lambda_max:", out["w20_d7_witness"]["lambda_max_sum_P_b"],
          "scalar:", {k: out["w20_d7_witness"]["scalar_KV"][k]
                      for k in ("a_tau_H2", "b_tau_HVQ", "c_tau_VQ2",
                                "ac_minus_b2")})
    print("w19 dims:", out["w19_d4_sum13_counterexample"]["dims_V_i"],
          "strip objective:", out["w19_d4_sum13_counterexample"][
              "max_strip_local_objective_over_ranges"],
          "scalar:", {k: out["w19_d4_sum13_counterexample"]["square_Q00_scalar_KV"][k]
                      for k in ("a_tau_H2", "b_tau_HVQ", "c_tau_VQ2",
                                "ac_minus_b2")})
    print("m11 scalar replica Tr V_P:", out["m11_scalar_obstruction"][
        "replicated_strip_Tr_VP_float"])


if __name__ == "__main__":
    main()
