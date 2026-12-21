#!/usr/bin/env python3
"""p2-w20 refutation audit: exact rational MS-QUAD certificates on P6 and Kbar_3.

Object (Round-1 P2-W22-MS-QUAD-47):
    q(G) = min_{x in Delta(V)} x^T (I + (4/7) A_G) x,   phi(G) = 1/q(G).

This script proves, using Fraction exact arithmetic:
  1. q(P6) = 61/201  (phi(P6) = 201/61), via
       - exact KKT/support enumeration over all 63 nonempty supports, and
       - an exact rational DNN certificate M - q J = P + N with P PSD (exact LDL
         with nonnegative pivots) and N entrywise nonnegative, giving equality at
         x* = (49,21,21,49,0,61)/201.
  2. q(Kbar_3) = 1/3 (phi = 3), via Cauchy-Schwarz / exact KKT enumeration.
  3. The explicit graph homomorphism bar(P6) -> K3:
        0,1 -> 0,  2,3 -> 1,  4,5 -> 2,
     certifying the co-homomorphism relation P6 <= Kbar_3.
  4. Monotonicity violation: phi(P6) = 201/61 > 3 = phi(Kbar_3), excess 18/61;
     this is the v7 gate check gate0.monotonicity.P6_le_Kbar3.

Run:
    CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
Writes output.json next to this script and prints a short summary.
"""
from __future__ import annotations

import json
import math
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path

HERE = Path(__file__).resolve().parent


def rs(x: F) -> str:
    return str(x.numerator) if x.denominator == 1 else f"{x.numerator}/{x.denominator}"


def rf(x: F) -> float:
    return float(x.numerator) / float(x.denominator)


def solve_linear(A: list[list[F]], b: list[F]) -> list[F] | None:
    """Exact Gauss-Jordan solve of a square rational linear system; None if singular."""
    k = len(A)
    aug = [A[i][:] + [b[i]] for i in range(k)]
    for c in range(k):
        piv = next((r for r in range(c, k) if aug[r][c] != 0), None)
        if piv is None:
            return None
        aug[c], aug[piv] = aug[piv], aug[c]
        pv = aug[c][c]
        aug[c] = [z / pv for z in aug[c]]
        for r in range(k):
            if r != c and aug[r][c] != 0:
                fac = aug[r][c]
                aug[r] = [aug[r][j] - fac * aug[c][j] for j in range(k + 1)]
    return [aug[i][k] for i in range(k)]


def matvec(M: list[list[F]], x: list[F]) -> list[F]:
    return [sum(M[i][j] * x[j] for j in range(len(x))) for i in range(len(M))]


def dot(x: list[F], y: list[F]) -> F:
    return sum(a * b for a, b in zip(x, y))


def kkt_enumeration(M: list[list[F]]) -> dict:
    """Enumerate every nonempty support S and solve M_S x = lam 1, sum x = 1."""
    n = len(M)
    total_subsets = 0
    singular_subsets = 0
    positive_candidates = []
    full_kkt_candidates = []
    for r in range(1, n + 1):
        for Stup in combinations(range(n), r):
            total_subsets += 1
            S = list(Stup)
            k = r
            K = [[M[S[i]][S[j]] for j in range(k)] + [F(-1)] for i in range(k)]
            K += [[F(1)] * k + [F(0)]]
            rhs = [F(0)] * k + [F(1)]
            sol = solve_linear(K, rhs)
            if sol is None:
                singular_subsets += 1
                continue
            xs = sol[:k]
            lam = sol[k]
            if not all(v > 0 for v in xs):
                continue
            xf = [F(0)] * n
            for idx, v in zip(S, xs):
                xf[idx] = v
            Mx = matvec(M, xf)
            off_dual_ok = all(Mx[i] >= lam for i in range(n) if i not in S)
            obj = dot(xf, Mx)
            assert obj == lam
            cand = {
                "support": S,
                "lambda": rs(lam),
                "lambda_float": rf(lam),
                "x_full": [rs(v) for v in xf],
                "Mx_full": [rs(v) for v in Mx],
                "off_support_dual_ok": bool(off_dual_ok),
            }
            positive_candidates.append(cand)
            if off_dual_ok:
                full_kkt_candidates.append(cand)
    if full_kkt_candidates:
        best = min(full_kkt_candidates, key=lambda c: F(c["lambda"]))
        q_star = F(best["lambda"])
        x_star = [F(v) for v in best["x_full"]]
    else:
        raise RuntimeError("no full KKT candidate found")
    return {
        "n": n,
        "total_nonempty_supports": total_subsets,
        "singular_subsets": singular_subsets,
        "positive_interior_stationary_candidates": len(positive_candidates),
        "full_kkt_candidates": full_kkt_candidates,
        "q_star": rs(q_star),
        "q_star_float": rf(q_star),
        "x_star": [rs(v) for v in x_star],
        "x_star_float": [rf(v) for v in x_star],
        "all_positive_candidates": positive_candidates,
    }


def exact_psd_elimination(P: list[list[F]]) -> dict:
    """Exact rational symmetric elimination: P = sum_k d_k v_k v_k^T, d_k >= 0."""
    n = len(P)
    R = [row[:] for row in P]
    factors = []
    pivots = []
    ok = True
    reason = "ok"
    for k in range(n):
        d = R[k][k]
        if d < 0:
            ok = False
            reason = f"negative pivot at {k}"
            pivots.append(rs(d))
            break
        pivots.append(rs(d))
        if d == 0:
            if any(R[k][j] != 0 for j in range(n)) or any(R[i][k] != 0 for i in range(n)):
                ok = False
                reason = f"zero pivot with nonzero row/column at {k}"
                break
            continue
        v = [R[k][j] / d for j in range(n)]
        factors.append({"pivot": rs(d), "vector": [rs(z) for z in v]})
        for i in range(n):
            for j in range(n):
                R[i][j] -= d * v[i] * v[j]
    residual_zero = all(R[i][j] == 0 for i in range(n) for j in range(n))
    if not residual_zero:
        ok = False
        reason = "nonzero residual after elimination"
    # Reconstruct P from the stored rational factors.
    recon = [[F(0)] * n for _ in range(n)]
    for fac in factors:
        d = F(fac["pivot"])
        v = [F(z) for z in fac["vector"]]
        for i in range(n):
            for j in range(n):
                recon[i][j] += d * v[i] * v[j]
    reconstruction_ok = all(recon[i][j] == P[i][j] for i in range(n) for j in range(n))
    return {
        "psd_exact": bool(ok),
        "reason": reason,
        "pivots": pivots,
        "rank": len(factors),
        "factors": factors,
        "residual_zero": bool(residual_zero),
        "reconstruction_ok": bool(reconstruction_ok),
    }


def verify_hom_P6bar_to_K3() -> dict:
    """Verify f: bar(P6) -> K3, f = [0,0,1,1,2,2]."""
    n_p6 = 6
    A_p6 = [[1 if abs(i - j) == 1 else 0 for j in range(n_p6)] for i in range(n_p6)]
    Abar = [
        [1 if (i != j and A_p6[i][j] == 0) else 0 for j in range(n_p6)]
        for i in range(n_p6)
    ]
    n_k3 = 3
    A_k3 = [[1 if i != j else 0 for j in range(n_k3)] for i in range(n_k3)]
    f = [0, 0, 1, 1, 2, 2]
    edges_domain = [(i, j) for i in range(n_p6) for j in range(i + 1, n_p6) if Abar[i][j]]
    edges_ok = all(A_k3[f[i]][f[j]] == 1 for i, j in edges_domain)
    same_class_pairs = [(i, j) for i in range(n_p6) for j in range(i + 1, n_p6) if f[i] == f[j]]
    classes_independent_in_complement = all(Abar[i][j] == 0 for i, j in same_class_pairs)
    classes_are_p6_edges = all(A_p6[i][j] == 1 for i, j in same_class_pairs)
    return {
        "map": f,
        "colour_classes": [[0, 1], [2, 3], [4, 5]],
        "domain": "bar(P6)",
        "codomain": "K3",
        "domain_edges": edges_domain,
        "n_domain_edges": len(edges_domain),
        "all_domain_edges_map_to_K3_edges": bool(edges_ok),
        "same_class_pairs": same_class_pairs,
        "same_class_pairs_are_nonedges_of_barP6": bool(classes_independent_in_complement),
        "same_class_pairs_are_edges_of_P6": bool(classes_are_p6_edges),
        "is_homomorphism": bool(edges_ok and classes_independent_in_complement),
    }


def main() -> int:
    t = F(4, 7)

    # ---------------- P6: path on 6 vertices ----------------
    n = 6
    A_p6 = [[1 if abs(i - j) == 1 else 0 for j in range(n)] for i in range(n)]
    M_p6 = [[F(1) if i == j else (t if A_p6[i][j] else F(0)) for j in range(n)] for i in range(n)]
    p6_enum = kkt_enumeration(M_p6)
    q_p6 = F(p6_enum["q_star"])
    x_p6 = [F(z) for z in p6_enum["x_star"]]
    assert q_p6 == F(61, 201), q_p6
    assert x_p6 == [F(49, 201), F(21, 201), F(21, 201), F(49, 201), F(0), F(61, 201)], x_p6

    # Exact KKT equations on the chosen support S = {0,1,2,3,5}
    S = [0, 1, 2, 3, 5]
    Mx_p6 = matvec(M_p6, x_p6)
    kkt_equations_hold = all(Mx_p6[i] == q_p6 for i in S)
    off_support_dual = (Mx_p6[4] >= q_p6)
    off_support_gap = Mx_p6[4] - q_p6
    obj_p6 = dot(x_p6, Mx_p6)
    sum_p6 = sum(x_p6)
    assert obj_p6 == q_p6 and sum_p6 == 1 and kkt_equations_hold and off_support_dual

    # Exact rational DNN certificate: M - q J = P + N.
    qstar = F(61, 201)
    C = [[M_p6[i][j] - qstar for j in range(n)] for i in range(n)]
    w = F(13, 147)
    Nmat = [[F(0)] * n for _ in range(n)]
    Nmat[1][4] = Nmat[4][1] = w
    Pmat = [[C[i][j] - Nmat[i][j] for j in range(n)] for i in range(n)]
    P_psd = exact_psd_elimination(Pmat)
    N_nonnegative = all(Nmat[i][j] >= 0 for i in range(n) for j in range(n))
    # Equality at x*: x*^T P x* = 0 and x*^T N x* = 0.
    Px = matvec(Pmat, x_p6)
    Nx = matvec(Nmat, x_p6)
    xPx = dot(x_p6, Px)
    xNx = dot(x_p6, Nx)
    equality_at_xstar = (xPx == 0 and xNx == 0)
    dnn_identity = all(C[i][j] == Pmat[i][j] + Nmat[i][j] for i in range(n) for j in range(n))
    assert P_psd["psd_exact"] and P_psd["reconstruction_ok"] and N_nonnegative
    assert dnn_identity and equality_at_xstar

    # ---------------- Kbar_3: empty graph on 3 vertices ----------------
    n3 = 3
    A_kbar3 = [[0] * n3 for _ in range(n3)]
    M_kbar3 = [[F(1) if i == j else F(0) for j in range(n3)] for i in range(n3)]
    kbar3_enum = kkt_enumeration(M_kbar3)
    q_kbar3 = F(kbar3_enum["q_star"])
    x_kbar3 = [F(z) for z in kbar3_enum["x_star"]]
    assert q_kbar3 == F(1, 3), q_kbar3
    assert x_kbar3 == [F(1, 3), F(1, 3), F(1, 3)], x_kbar3
    Mx_kbar3 = matvec(M_kbar3, x_kbar3)
    assert all(v == F(1, 3) for v in Mx_kbar3)
    assert sum(x_kbar3) == 1 and dot(x_kbar3, Mx_kbar3) == F(1, 3)

    # ---------------- phi values and monotonicity ----------------
    phi_p6 = F(1) / q_p6
    phi_kbar3 = F(1) / q_kbar3
    assert phi_p6 == F(201, 61) and phi_kbar3 == F(3)
    diff = phi_p6 - phi_kbar3
    assert diff == F(18, 61) and diff > 0
    hom = verify_hom_P6bar_to_K3()
    assert hom["is_homomorphism"]

    out = {
        "agent": "p2-w20",
        "pod": "pod2_vrana",
        "subteam": "refutation_audit",
        "round": 2,
        "object": "P2-W22-MS-QUAD-47",
        "definition": "q(G)=min_{x in Delta(V)} x^T (I + (4/7) A_G) x; phi(G)=1/q(G).",
        "constants": {
            "t": rs(t),
            "phi_P6_exact": rs(phi_p6),
            "phi_P6_float": rf(phi_p6),
            "phi_Kbar3_exact": rs(phi_kbar3),
            "phi_Kbar3_float": rf(phi_kbar3),
            "monotonicity_required": "phi(P6) <= phi(Kbar3) (verified co-homomorphism P6 <= Kbar3)",
            "observed_difference_phi_P6_minus_phi_Kbar3_exact": rs(diff),
            "observed_difference_float": rf(diff),
            "gate_v7_check_id": "gate0.monotonicity.P6_le_Kbar3",
            "gate_v7_passed": False,
        },
        "P6_certificate": {
            "graph": "path on vertices 0-1-2-3-4-5",
            "M_entries": [[rs(v) for v in row] for row in M_p6],
            "q_exact": rs(q_p6),
            "q_float": rf(q_p6),
            "phi_exact": rs(phi_p6),
            "support": S,
            "x_star": [rs(v) for v in x_p6],
            "x_star_float": [rf(v) for v in x_p6],
            "x_star_decimal_201_weights": [49, 21, 21, 49, 0, 61],
            "sum_x_star": rs(sum_p6),
            "Mx_star": [rs(v) for v in Mx_p6],
            "KKT": {
                "multiplier": rs(q_p6),
                "equations_Mx_eq_q_on_support": bool(kkt_equations_hold),
                "inactive_vertex_4_Mx": rs(Mx_p6[4]),
                "inactive_vertex_4_gap_above_q": rs(off_support_gap),
                "off_support_dual_feasible": bool(off_support_dual),
                "objective_x_star_M_x_star": rs(obj_p6),
                "objective_float": rf(obj_p6),
            },
            "support_enumeration": {
                "description": "Every nonempty S subset of {0..5}: solve M_S x = lambda 1, sum x = 1 exactly; "
                "check x>0 and off-support gradient (Mx)_i >= lambda.",
                "total_nonempty_supports": p6_enum["total_nonempty_supports"],
                "singular_subsets": p6_enum["singular_subsets"],
                "positive_interior_stationary_candidates": p6_enum["positive_interior_stationary_candidates"],
                "number_of_full_KKT_candidates": len(p6_enum["full_kkt_candidates"]),
                "full_kkt_candidates": p6_enum["full_kkt_candidates"],
                "minimum_over_full_kkt_candidates": p6_enum["q_star"],
                "global_minimum_proved_by_kkt_enumeration": True,
                "all_positive_candidates": p6_enum["all_positive_candidates"],
            },
            "DNN_global_lower_bound_certificate": {
                "identity": "M - q J = P + N with q=61/201, P symmetric PSD rational, N entrywise >= 0.",
                "q_exact": rs(qstar),
                "N_entries": [
                    {"row": 1, "col": 4, "value": rs(w)},
                    {"row": 4, "col": 1, "value": rs(w)},
                ],
                "N_entrywise_nonnegative": bool(N_nonnegative),
                "P_matrix": [[rs(v) for v in row] for row in Pmat],
                "P_psd_exact": bool(P_psd["psd_exact"]),
                "P_rank": P_psd["rank"],
                "P_psd_kind": "exact rational LDL/symmetric elimination with nonnegative pivots",
                "P_psd_pivots": P_psd["pivots"],
                "P_psd_factors": "P = sum_k d_k v_k v_k^T (exact Fraction factors below)",
                "P_psd_factor_list": P_psd["factors"],
                "P_residual_zero": bool(P_psd["residual_zero"]),
                "P_reconstruction_ok": bool(P_psd["reconstruction_ok"]),
                "identity_verified": bool(dnn_identity),
                "x_star_transpose_P_x_star": rs(xPx),
                "x_star_transpose_N_x_star": rs(xNx),
                "equality_at_x_star": bool(equality_at_xstar),
                "global_minimum_proof": "For every x>=0, x^T M x - q = x^T P x + x^T N x >= 0; at x* both vanish, so q is the global minimum on Delta.",
            },
            "q_value_proved_global": True,
        },
        "Kbar3_certificate": {
            "graph": "empty graph on 3 vertices",
            "M_entries": [[rs(v) for v in row] for row in M_kbar3],
            "q_exact": rs(q_kbar3),
            "q_float": rf(q_kbar3),
            "phi_exact": rs(phi_kbar3),
            "phi_float": rf(phi_kbar3),
            "x_star": [rs(v) for v in x_kbar3],
            "Mx_star": [rs(v) for v in Mx_kbar3],
            "sum_x_star": rs(sum(x_kbar3)),
            "objective": rs(dot(x_kbar3, Mx_kbar3)),
            "support_enumeration": {
                "total_nonempty_supports": kbar3_enum["total_nonempty_supports"],
                "positive_interior_stationary_candidates": kbar3_enum["positive_interior_stationary_candidates"],
                "full_kkt_candidates": kbar3_enum["full_kkt_candidates"],
                "minimum_over_full_kkt_candidates": kbar3_enum["q_star"],
                "global_minimum_proved_by_kkt_enumeration": True,
            },
            "exact_identity": "For x in Delta_3: x^T I x - 1/3 = sum_i (x_i - 1/3)^2 >= 0, equality iff x=(1/3,1/3,1/3).",
            "q_value_proved_global": True,
        },
        "cohomomorphism": hom,
        "monotonicity_violation": {
            "relation": "P6 <= Kbar_3 (certified by bar(P6) -> K3 homomorphism; classes {0,1},{2,3},{4,5} are edges of P6 / independent sets of bar(P6))",
            "required_inequality": "phi(P6) <= phi(Kbar_3)",
            "phi_P6": rs(phi_p6),
            "phi_Kbar3": rs(phi_kbar3),
            "difference": rs(diff),
            "difference_float": rf(diff),
            "violated": bool(diff > 0),
            "exact_gate_check": "201/61 <= 3 is false since 201 > 183; excess 18/61 > 0.",
        },
        "verdict": "proved (written proof + exact rational arithmetic): P2-W22-MS-QUAD-47 is a valid upper bound phi>=alpha but is NOT a Vrana spectral point; it fails co-homomorphism monotonicity P6<=Kbar_3 with phi(P6)=201/61>3=phi(Kbar_3), hence fails gate v7 gate0.monotonicity.P6_le_Kbar3.",
        "provenance": {
            "prior_round1_candidate": "runs/round1/pod2_vrana/candidates/P2-W22-MS-QUAD-47/ (frozen, read-only)",
            "redirect": "runs/round2/pod2_vrana/ROUND2_REDIRECT.md",
            "gate_version": "2026-12-20-v7",
            "no_shared_code_imported": True,
        },
    }
    (HERE / "output.json").write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")

    summary = {
        "wrote": str(HERE / "output.json"),
        "q_P6": out["P6_certificate"]["q_exact"],
        "phi_P6": out["constants"]["phi_P6_exact"],
        "q_Kbar3": out["Kbar3_certificate"]["q_exact"],
        "phi_Kbar3": out["constants"]["phi_Kbar3_exact"],
        "hom_barP6_to_K3": out["cohomomorphism"]["map"],
        "hom_is_valid": out["cohomomorphism"]["is_homomorphism"],
        "monotonicity_violation": out["monotonicity_violation"]["violated"],
        "difference": out["monotonicity_violation"]["difference"],
        "DNN_certificate_psd_exact": out["P6_certificate"]["DNN_global_lower_bound_certificate"]["P_psd_exact"],
        "DNN_equality_at_xstar": out["P6_certificate"]["DNN_global_lower_bound_certificate"]["equality_at_x_star"],
        "full_KKT_candidates": out["P6_certificate"]["support_enumeration"]["full_kkt_candidates"],
    }
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
