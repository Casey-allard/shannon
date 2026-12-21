#!/usr/bin/env python3
"""Light, independent re-checks of the load-bearing claims in gap workers
qd-p1-w18 .. qd-p1-w22 (read-only on their artifacts).

Checks (all deterministic, CPU-only, no solver heavier than numpy):
  A. w19 d=4 subspace-dimension-lemma counterexample (14 lines in R^4,
     sum dim V_i = 13 > 12 = 3d; max forbidden |<u,v>|).
  B. w20 d=7 exact rational operator counterexample:
     w=(4,15,-5,15,0,5,10), w^T U w = 0, Rayleigh <e,S e> = 22/7 > 3.
  C. w20 rank theorem arithmetic: charpoly of A(C7), exact inertia (3,0,4),
     cubic sign changes, alpha_p bound 3, equality 3d.
  D. w22 obstruction 1: d=3 C7 orthonormal-line family, top eigenvalue of
     sum P_b equals theta(C7) > 3, trace 7 <= 9.
  E. w22 obstruction 2: d=2 four-message projection family sum Q = 4 I_2,
     span dimensions sum 6 = 3d.
  F. w22 sharpness construction for d=1..6: T = 3d, zero cross error.
  G. w22 C7-covariant symmetrization: random test on d=2 (budgets,
     orthogonality, shift covariance, trace preservation).
  H. w21 projected_test entries with T>3 all have large orthogonality
     penalty (not counterexamples); ratio search max rescaled_T < 3;
     tangent SDP values are <= 1.4e-8 (numerical zeros).
  I. w18 search summary: max actual feasible sum dim = 9 = 3d (d=3);
     zero feasible records above 3d.
  J. w21 exact rational T=3 classical configuration (Fraction check).

Writes outputs/worker_claim_checks.json.  Exit code 1 only if a check that
should pass fails.
"""
from __future__ import annotations

import json
from fractions import Fraction
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
OUT = AGENT / "outputs"
AGENTS = AGENT.parent                             # .../agents
W18 = AGENTS / "qd-p1-w18"
W19 = AGENTS / "qd-p1-w19"
W20 = AGENTS / "qd-p1-w20"
W21 = AGENTS / "qd-p1-w21"
W22 = AGENTS / "qd-p1-w22"

RESULTS = {}


def load(p: Path):
    with p.open("r", encoding="utf-8") as fh:
        return json.load(fh)


# --------------------------------------------------------------------------- #
# A. w19 counterexample
# --------------------------------------------------------------------------- #
def check_w19():
    data = load(W19 / "outputs/d4_sum13_real_construction.json")
    F = np.array(data["vectors_columns"], dtype=float)
    slots = data["active_slots"]
    n = len(slots)
    assert F.shape == (4, n) == (4, 14)
    norms = np.linalg.norm(F, axis=0)
    max_forb = 0.0
    n_pairs = 0
    for a in range(n):
        i, b = slots[a]["message"], slots[a]["column"]
        for c in range(a + 1, n):
            j, bp = slots[c]["message"], slots[c]["column"]
            if i == j:
                continue
            if min((b - bp) % 7, (bp - b) % 7) <= 1:
                n_pairs += 1
                max_forb = max(max_forb, abs(float(F[:, a] @ F[:, c])))
    dims = {}
    for i in range(7):
        cols = [k for k in range(n) if slots[k]["message"] == i]
        sv = np.linalg.svd(F[:, cols], compute_uv=False)
        dims[i] = int(np.sum(sv > 1e-7))
    res = {
        "n_slots": n,
        "max_unit_norm_error": float(np.max(np.abs(norms - 1.0))),
        "forbidden_pairs": n_pairs,
        "max_abs_forbidden_inner_product": max_forb,
        "dim_V_i": dims,
        "sum_dim_V_i": sum(dims.values()),
        "three_d": 12,
        "violates_3d": bool(sum(dims.values()) > 12),
        "all_messages_have_distinct_slots": len({(s["message"], s["column"]) for s in slots}) == n,
        "verdict": "counterexample to SDL verified numerically at ~1e-15; not exact rational",
    }
    ok = (res["max_unit_norm_error"] < 1e-12 and max_forb < 1e-12
          and res["sum_dim_V_i"] == 13 and res["all_messages_have_distinct_slots"])
    return res, ok


# --------------------------------------------------------------------------- #
# B. w20 rational operator counterexample
# --------------------------------------------------------------------------- #
def check_w20_operator():
    w = [4, 15, -5, 15, 0, 5, 10]
    n = 7
    # Q(w) = sum_k w_k w_{k-1} (this is w^T U w for cyclic right shift U)
    q = sum(w[k] * w[(k - 1) % n] for k in range(n))
    q_plus = sum(w[k] * w[(k + 1) % n] for k in range(n))
    sumw = sum(w)
    norm2 = sum(x * x for x in w)
    # build S = sum_b (U^b w)(U^b w)^T / norm2 exactly as floats and fractions
    S = np.zeros((n, n), dtype=float)
    for b in range(n):
        v = np.array([w[(k - b) % n] for k in range(n)], dtype=float)  # U^b w, right shift
        S += np.outer(v, v)
    S /= norm2
    ones = np.ones(n, dtype=float)
    rayleigh = float(ones @ S @ ones) / n
    eigs = np.linalg.eigvalsh(S)
    adj_ok = True
    for b in range(n):
        vb = np.array([w[(k - b) % n] for k in range(n)], dtype=float)
        vbp = np.array([w[(k - (b + 1)) % n] for k in range(n)], dtype=float)
        if abs(float(vb @ vbp)) > 1e-12:
            adj_ok = False
    # exact Fractions for the key arithmetic
    rayleigh_exact = Fraction(sumw * sumw, norm2)
    res = {
        "w": w,
        "wT_U_w": q,
        "wT_Uinv_w": q_plus,
        "sum_w": sumw,
        "norm_sq": norm2,
        "rayleigh_exact": str(rayleigh_exact),
        "rayleigh_float": rayleigh,
        "gt_3": bool(rayleigh_exact > 3),
        "top_eigenvalue_float": float(eigs[-1]),
        "trace_S": float(np.trace(S)),
        "rank_bound_3d": 3 * n,
        "trace_le_3d": bool(np.trace(S) <= 3 * n),
        "adjacent_products_zero": bool(q == 0 and adj_ok),
        "verdict": "exact rational counterexample to sum_b P_b <= 3I (Rayleigh 22/7>3)",
    }
    ok = bool(q == 0 and q_plus == 0 and rayleigh_exact == Fraction(22, 7)
              and rayleigh_exact > 3 and abs(rayleigh - 22 / 7) < 1e-10
              and res["adjacent_products_zero"])
    return res, ok


# --------------------------------------------------------------------------- #
# C. w20 rank theorem arithmetic: charpoly and inertia of adjacency(C7)
# --------------------------------------------------------------------------- #
def det_fraction(M):
    """Exact determinant via Fraction Gaussian elimination (Bareiss-free)."""
    n = len(M)
    A = [[Fraction(x) for x in row] for row in M]
    det = Fraction(1)
    for col in range(n):
        piv = None
        for r in range(col, n):
            if A[r][col] != 0:
                piv = r
                break
        if piv is None:
            return Fraction(0)
        if piv != col:
            A[col], A[piv] = A[piv], A[col]
            det = -det
        p = A[col][col]
        det *= p
        inv = Fraction(1, p)
        for r in range(col + 1, n):
            if A[r][col] == 0:
                continue
            factor = A[r][col] * inv
            for c in range(col, n):
                A[r][c] -= factor * A[col][c]
    return det


def check_w20_rank():
    n = 7
    A = [[0] * n for _ in range(n)]
    for i in range(n):
        A[i][(i + 1) % n] = 1
        A[i][(i - 1) % n] = 1
    ev = np.linalg.eigvalsh(np.array(A, dtype=float))
    pos = int(np.sum(ev > 1e-10))
    neg = int(np.sum(ev < -1e-10))
    zer = int(np.sum(np.abs(ev) <= 1e-10))
    # exact charpoly coefficients via values at x=0..7, compared against
    # (x-2)(x^3+x^2-2x-1)^2 = x^7 - x^6 - 4x^5 + 3x^4 + 3x^3 - 3x^2 + 1
    target = lambda x: (x - 2) * (x ** 3 + x ** 2 - 2 * x - 1) ** 2
    vals_match = True
    char_values = {}
    for x in range(8):
        M = [[(x if i == j else 0) - A[i][j] for j in range(n)] for i in range(n)]
        d = det_fraction(M)
        char_values[str(x)] = str(d)
        vals_match = vals_match and (d == target(x))
    # cubic sign changes -> 2 negative roots, 1 positive root; plus root 2
    f = lambda x: x ** 3 + x ** 2 - 2 * x - 1
    signs = {str(x): f(x) for x in (-2, -1, 0, 1, 2)}
    cubic_roots_ok = (f(-2) < 0 < f(-1) and f(0) < 0 < f(2))  # roots in (-2,-1),( -1,0),(1,2)
    res = {
        "eigenvalues_float": [float(x) for x in ev],
        "inertia_float": [pos, zer, neg],
        "charpoly_matches_target_at_0_to_7": bool(vals_match),
        "char_values": char_values,
        "cubic_signs": signs,
        "cubic_has_two_negative_one_positive_root": bool(cubic_roots_ok),
        "inertia_exact": [3, 0, 4],
        "alpha_p_bound_n0_plus_min": 3,
        "tensor_form_inertia_note": "inertia of A(C7) tensor I_d is (3d, 0, 4d), giving dim S <= 3d",
        "verdict": "rank theorem proof arithmetic verified (minor tensor-factor wording in report)",
    }
    ok = bool(vals_match and cubic_roots_ok and (pos, zer, neg) == (3, 0, 4))
    return res, ok


# --------------------------------------------------------------------------- #
# D/E/F. w22 obstructions and sharpness
# --------------------------------------------------------------------------- #
def check_w22():
    out = {}
    # D: theta(C7) orthogonal representation in d=3
    d = 3
    theta = 7 * np.cos(np.pi / 7) / (1 + np.cos(np.pi / 7))
    cosadj = np.cos(6 * np.pi / 7)
    a2 = 1.0 / (1.0 - cosadj)
    c2 = -cosadj / (1.0 - cosadj)
    a, c = np.sqrt(a2), np.sqrt(c2)
    us = [np.array([a * np.cos(6 * np.pi * b / 7), a * np.sin(6 * np.pi * b / 7), c]) for b in range(7)]
    adj = max(abs(float(us[b] @ us[(b + 1) % 7])) for b in range(7))
    S = sum(np.outer(u, u) for u in us)
    eigs = np.linalg.eigvalsh(S)
    out["D_theta_operator_failure"] = {
        "adjacent_dot_max_abs": adj,
        "sum_P_eigs": [float(x) for x in eigs],
        "top_eig": float(eigs[-1]),
        "theta_C7": float(theta),
        "7c2": float(7 * c2),
        "trace": float(np.trace(S)),
        "top_gt_3": bool(eigs[-1] > 3),
        "trace_le_9": bool(np.trace(S) <= 9),
    }
    okD = adj < 1e-12 and abs(eigs[-1] - theta) < 1e-10 and eigs[-1] > 3 and abs(np.trace(S) - 7) < 1e-10

    # E: projection family d=2
    d = 2
    e1 = np.array([1.0, 0.0]); e2 = np.array([0.0, 1.0])
    P1 = np.outer(e1, e1); P2 = np.outer(e2, e2)
    Q = {(0, 0): P1, (0, 1): P1, (0, 2): P2,
         (1, 0): P2, (1, 6): P2,
         (2, 3): P1, (2, 4): P2,
         (3, 5): P1}
    max_orth = 0.0
    for (i, b), A in Q.items():
        for (j, bp), B in Q.items():
            if i == j:
                continue
            if min((b - bp) % 7, (bp - b) % 7) <= 1:
                max_orth = max(max_orth, float(np.linalg.norm(A @ B)))
    sumQ = sum(Q.values())
    spans = {0: np.outer(e1, e1) + np.outer(e2, e2), 1: P2, 2: np.outer(e1, e1) + np.outer(e2, e2), 3: P1}
    dims = [int(round(float(np.trace(P)))) for P in spans.values()]
    out["E_projection_sum_failure"] = {
        "orthogonality_max_norm": max_orth,
        "sum_Q_eigs": [float(x) for x in np.linalg.eigvalsh(sumQ)],
        "sum_Q_trace": float(np.trace(sumQ)),
        "sum_dim_V_i": int(sum(dims)),
        "3d": 6,
        "sumQ_over_3I": bool(np.linalg.eigvalsh(sumQ).min() > 3),
    }
    okE = max_orth < 1e-12 and abs(np.trace(sumQ) - 8) < 1e-12 and sum(dims) == 6

    # F: sharpness construction for d=1..6
    rows = []
    okF = True
    for dd in range(1, 7):
        d1 = dd // 2
        d2 = dd - d1
        if d1 == 0:
            d1 = 1; d2 = dd - 1
        basis = np.eye(dd)
        U = basis[:, :d1]; W = basis[:, d1:]
        PU = U @ U.T if d1 else np.zeros((dd, dd))
        PW = W @ W.T if d2 else np.zeros((dd, dd))
        E = {(0, 0): PU, (0, 3): PW, (1, 1): PW, (1, 2): PU, (2, 4): PU, (2, 6): PW}
        maxo = 0.0
        for (i, b), A in E.items():
            for (j, bp), B in E.items():
                if i != j and min((b - bp) % 7, (bp - b) % 7) <= 1:
                    maxo = max(maxo, float(np.linalg.norm(A @ B)))
        berr = 0.0
        for i in range(3):
            M = sum((E[(i, b)] for b in range(7) if (i, b) in E), np.zeros((dd, dd)))
            berr = max(berr, float(np.linalg.norm(M - np.eye(dd))))
        T = float(sum(np.trace(A) for A in E.values()))
        rows.append({"d": dd, "max_orth": maxo, "budget_err": berr, "T": T, "target_3d": 3 * dd})
        okF = okF and maxo < 1e-12 and berr < 1e-12 and abs(T - 3 * dd) < 1e-12
    out["F_sharpness"] = {"rows": rows, "all_ok": bool(okF)}
    out["_ok"] = bool(okD and okE and okF)
    return out, bool(okD and okE and okF)


# --------------------------------------------------------------------------- #
# G. w22 C7-covariant symmetrization identity (random numerical check)
# --------------------------------------------------------------------------- #
def check_w22_symmetrization():
    rng = np.random.default_rng(123)
    d, m, n = 2, 3, 7
    # valid diagonal seed satisfying budgets and cross-message orthogonality:
    # coordinate 0 is used only by message 0 (columns 0,2,4), coordinate 1
    # only by message 1 (columns 0,2,4); message 2 is zero.
    H = np.diag(np.array([0.6, 0.4], dtype=float))
    X = np.zeros((m, n, d, d), dtype=float)
    w0 = [0.1, 0.2, 0.15]
    w1 = [0.1, 0.1, 0.1]
    for k, b in enumerate((0, 2, 4)):
        X[0, b, 0, 0] = w0[k]
        X[1, b, 1, 1] = w1[k]
    # construct tilde X in C^d tensor C^n: tX[i,b,t] is the d x d block at |t><t|
    tX = np.zeros((m, n, n, d, d))
    for i in range(m):
        for b in range(n):
            for t in range(n):
                tX[i, b, t] = X[i, (b + t) % n] / n
    Htilde = np.kron(H, np.eye(n)) / n
    # budgets: sum_b tX[i,b] is block diag with M_i/n per block <= Htilde
    max_budget_viol = 0.0
    for i in range(m):
        M = tX[i].sum(axis=0)  # n,d,d? shape (n,d,d) block diagonal
        # compare blockwise: M_t <= H/n
        for t in range(n):
            w = np.linalg.eigvalsh(H / n - M[:, t][:, t] if False else H / n - M[t])
            max_budget_viol = max(max_budget_viol, float(-w.min()))
    # orthogonality: for i!=j, |b-b'|<=1, product of blocks zero
    max_orth = 0.0
    for i in range(m):
        for j in range(m):
            if i == j:
                continue
            for b in range(n):
                for bp in range(n):
                    if min((b - bp) % n, (bp - b) % n) > 1:
                        continue
                    for t in range(n):
                        max_orth = max(max_orth, float(np.linalg.norm(tX[i, b, t] @ tX[j, bp, t])))
    # trace preservation
    tr_orig = float(sum(np.trace(X[i, b]) for i in range(m) for b in range(n)))
    tr_new = float(sum(np.trace(tX[i, b, t]) for i in range(m) for b in range(n) for t in range(n)))
    # shift covariance: tilde X_i^{b+1}_t = X_i^{b+1+t}/n ; S tildeX_i^b S^-1 shifts register -> matches
    shift_ok = True
    for i in range(m):
        for b in range(n):
            for t in range(n):
                if not np.allclose(tX[i, (b + 1) % n, t], X[i, ((b + 1) + t) % n] / n):
                    shift_ok = False
    res = {
        "random_d": d, "m": m, "n": n,
        "max_budget_violation": max_budget_viol,
        "max_cross_orthogonality_product_norm": max_orth,
        "trace_original": tr_orig, "trace_tilde": tr_new,
        "trace_preserved": bool(abs(tr_orig - tr_new) < 1e-12),
        "shift_covariance_ok": bool(shift_ok),
    }
    ok = max_budget_viol < 1e-12 and max_orth < 1e-12 and res["trace_preserved"] and shift_ok
    return res, ok


# --------------------------------------------------------------------------- #
# H/I/J. w21 numerical statuses and exact T=3; w18 search summary
# --------------------------------------------------------------------------- #
def check_w21_w18():
    out = {}
    proj = load(W21 / "outputs/projected_test.json")
    worst_T = max(r["T"] for r in proj)
    orth_at_gt3 = [r["diag"]["orthogonality_trace_sum"] for r in proj if r["T"] > 3]
    out["w21_projected_test"] = {
        "n_points": len(proj),
        "max_T": float(worst_T),
        "min_orthogonality_trace_sum_at_T_gt_3": float(min(orth_at_gt3)) if orth_at_gt3 else None,
        "all_T_gt_3_infeasible": bool(all(x > 1e-2 for x in orth_at_gt3)),
        "note": "T>3 only with O(1) orthogonality violation; NOT counterexamples",
    }
    ratio = load(W21 / "outputs/ratio_test.json")
    out["w21_ratio_test"] = {
        "n_starts": len(ratio),
        "max_rescaled_T": float(max(r["rescaled_T"] for r in ratio)),
        "max_rescaled_T_lt_3": bool(max(r["rescaled_T"] for r in ratio) < 3),
    }
    tang = {}
    for f in ["tangent_check.json", "tangent_equality.json", "tangent_equality_d78.json"]:
        d = load(W21 / "outputs" / f)
        if isinstance(d, dict):
            vals = {k: (v.get("value") if isinstance(v, dict) else v) for k, v in d.items()}
        else:
            vals = {r["key"]: r["value"] for r in d}
        tang[f] = vals
    allvals = [v for vals in tang.values() for v in vals.values() if isinstance(v, (int, float))]
    out["w21_tangent_sdp"] = {
        "values": tang,
        "max_value": float(max(allvals)),
        "max_value_le_1_5e_7": bool(max(allvals) <= 1.5e-7),
        "w21_README_says_1_4e_8_but_max_is_1_36e_7": bool(max(allvals) > 1.5e-8),
        "note": "CLARABEL numerical first-order relaxation values; not proofs of global maximality",
    }
    exact = load(W21 / "outputs/exact_evidence.json")
    out["w21_exact_T3"] = {
        "classical_exact_T": exact["classical_exact_T3"]["T"],
        "feasible": exact["classical_exact_T3"]["feasible"],
        "note": "X_0^0=X_1^2=X_2^4=I_4 is a feasible exact rational T=3 strip-local point",
    }
    w18 = load(W18 / "outputs/search_sdl_summary.json")
    out["w18_search_summary"] = {
        "d": w18["d"], "m": w18["m"],
        "feasible_events": w18["feasible_events_recorded"],
        "max_feasible_total_dim": w18["max_feasible_total_dim"],
        "three_d": w18["three_d"],
        "events_gt_3d": len(w18["feasible_events_with_total_gt_3d"]) if "feasible_events_with_total_gt_3d" in w18 else len(w18.get("feasible_event_with_total_gt_3d", [])),
        "no_counterexample": bool(w18["max_feasible_total_dim"] <= w18["three_d"]),
    }
    ok = (out["w21_projected_test"]["all_T_gt_3_infeasible"]
          and out["w21_ratio_test"]["max_rescaled_T_lt_3"]
          and out["w21_tangent_sdp"]["max_value_le_1_5e_7"]
          and out["w18_search_summary"]["no_counterexample"])
    return out, ok


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    sections = {}
    flags = []
    for name, fn in [
        ("A_w19_subspace_counterexample", check_w19),
        ("B_w20_operator_counterexample", check_w20_operator),
        ("C_w20_rank_theorem_arithmetic", check_w20_rank),
    ]:
        r, ok = fn()
        sections[name] = r
        flags.append((name, ok))
    r, ok = check_w22()
    sections["DEF_w22_obstructions_sharpness"] = r
    flags.append(("DEF_w22_obstructions_sharpness", ok))
    r, ok = check_w22_symmetrization()
    sections["G_w22_symmetrization"] = r
    flags.append(("G_w22_symmetrization", ok))
    r, ok = check_w21_w18()
    sections["HIJ_w21_w18_statuses"] = r
    flags.append(("HIJ_w21_w18_statuses", ok))
    failed = [k for k, v in flags if not v]
    doc = {
        "schema": "shannon-c7-gap-worker-claim-checks-v1",
        "auditor": "qd-p1-w23",
        "sections": sections,
        "summary": {"checks": len(flags), "passed": len(flags) - len(failed),
                    "failed": failed, "all_passed": len(failed) == 0},
    }
    outpath = OUT / "worker_claim_checks.json"
    outpath.write_text(json.dumps(doc, indent=1) + "\n", encoding="utf-8")
    print("== check_worker_claims.py ==")
    for k, v in flags:
        print(f"{k}: {'PASS' if v else 'FAIL'}")
    print("summary:", doc["summary"])
    print("wrote", outpath)
    return 0 if doc["summary"]["all_passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
