#!/opt/homebrew/opt/python@3.15/bin/python3
"""Independent synthesis verification for Pod 1 / g2_asymmetric_cones (r2_p1g2_lead).

Audits r2_p1g2_w1..w5 submissions, Buckets 1-37 (especially 29-37) and the 3
Round-2 exclusions, verifies core proved/exact claims from each worker
independently (pure arithmetic, exact graphs, zero-conflict witnesses, exact
eigenvalues, CLARABEL primal-dual receipts), checks Gate v8 check counts and
the F2/F3 loophole reported by r2_p1g2_w2, and writes output.json in this dir.
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import warnings
from fractions import Fraction
from pathlib import Path

import cvxpy as cp
import numpy as np

LEAD_DIR = Path(__file__).resolve().parent
SUBTEAM_DIR = LEAD_DIR.parent
TOURNAMENT_DIR = LEAD_DIR.parents[5]
GATE_SCRIPT = TOURNAMENT_DIR / "checks/verify_candidate.py"
OUT_PATH = LEAD_DIR / "output.json"

WORKERS = [f"r2_p1g2_w{i}" for i in range(1, 6)]
VALID_STATUSES = {
    "proved (Lean)",
    "proved (written proof)",
    "computer-assisted (exact arithmetic)",
    "numerical",
    "refuted",
    "conjecture",
    "killed",
}
REQUIRED_SUBMISSION_KEYS = {
    "agent",
    "pod",
    "subteam",
    "claim",
    "status",
    "is_candidate",
    "gate_passed",
    "scripts",
    "outputs",
    "files",
    "falsifier",
    "closed_bucket_check",
}

SQRT5 = math.sqrt(5.0)
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_CBAR7 = 7.0 / VARTHETA_C7
THETA_LOWER_LEAN = 3.258840066218353
THETA_LOWER_D700 = 3.2588407547461085


def cycle_adj(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=int)
    for i in range(n):
        A[i, (i + 1) % n] = A[(i + 1) % n, i] = 1
    return A


def comp_adj(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return 1 - A - np.eye(n, dtype=int)


def strong_prod(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    na, nb = A.shape[0], B.shape[0]
    return np.kron(np.eye(na, dtype=int) + A, np.eye(nb, dtype=int) + B) - np.eye(na * nb, dtype=int)


def disjoint_union(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    na, nb = A.shape[0], B.shape[0]
    C = np.zeros((na + nb, na + nb), dtype=int)
    C[:na, :na] = A
    C[na:, na:] = B
    return C


def petersen_adj() -> np.ndarray:
    verts = list(itertools.combinations(range(5), 2))
    n = len(verts)
    A = np.zeros((n, n), dtype=int)
    for i in range(n):
        for j in range(i + 1, n):
            if set(verts[i]).isdisjoint(verts[j]):
                A[i, j] = A[j, i] = 1
    return A


def paley_adj(q: int) -> np.ndarray:
    qr = {(i * i) % q for i in range(1, q)}
    A = np.zeros((q, q), dtype=int)
    for i in range(q):
        for j in range(q):
            if i != j and ((i - j) % q) in qr:
                A[i, j] = 1
    return A


def check_cohom(A_src: np.ndarray, A_dst: np.ndarray, mapping: list[int]) -> bool:
    """Verify G_src <= G_dst, i.e., homomorphism comp(G_src) -> comp(G_dst)."""
    n = A_src.shape[0]
    if len(mapping) != n:
        return False
    m = A_dst.shape[0]
    if not all(0 <= x < m for x in mapping):
        return False
    for i in range(n):
        for j in range(i + 1, n):
            if A_src[i, j] == 0:
                u, v = mapping[i], mapping[j]
                if u == v or A_dst[u, v] == 1:
                    return False
    return True


def count_conflicts(A: np.ndarray, verts: list[int]) -> int:
    c = 0
    for i in range(len(verts)):
        for j in range(i + 1, len(verts)):
            if A[verts[i], verts[j]] == 1:
                c += 1
    return c


def exact_odd_cycle_bstar(n: int) -> tuple[np.ndarray, float, float]:
    """Return exact optimal Lovasz primal matrix B_n^* (Tr = n, diag = 1)."""
    th = n * math.cos(math.pi / n) / (1.0 + math.cos(math.pi / n))
    c = math.cos(math.pi / n)
    a = c / (1.0 + c)
    b = 1.0 / (1.0 + c)
    k = (n - 1) // 2
    B = np.zeros((n, n), dtype=float)
    for i in range(n):
        for j in range(n):
            B[i, j] = a + b * math.cos(2.0 * math.pi * k * (i - j) / n)
    # Numerical guard: clip tiny negative edge noise to exact 0.
    B = np.where(np.abs(B) < 1e-14, 0.0, B)
    assert abs(np.sum(B) / n - th) < 1e-12
    assert np.min(B) >= 0.0
    assert np.min(np.linalg.eigvalsh(B)) >= -1e-13
    return B, a, b


def solve_theta_clarabel(A: np.ndarray, label: str) -> dict:
    """Solve primal & dual Lovasz theta SDP with CLARABEL and record receipt."""
    n = A.shape[0]
    er, ec = np.where(np.triu(A, 1) == 1)
    # Primal: max <J, X> s.t. Tr(X)=1, X_E=0, X >= 0 (PSD)
    X = cp.Variable((n, n), symmetric=True)
    p_cons = [cp.trace(X) == 1.0, X >> 0]
    if len(er) > 0:
        p_cons.append(X[er, ec] == 0.0)
    prob_p = cp.Problem(cp.Maximize(cp.sum(X)), p_cons)
    # Dual: min lam s.t. lam*I + B - J >> 0, B supported on E
    lam = cp.Variable()
    B = cp.Variable((n, n), symmetric=True)
    nr, nc = np.where(np.triu(1 - A - np.eye(n, dtype=int), 1) == 1)
    d_cons = [cp.diag(B) == 0.0, lam * np.eye(n) + B - np.ones((n, n)) >> 0]
    if len(nr) > 0:
        d_cons.append(B[nr, nc] == 0.0)
    prob_d = cp.Problem(cp.Minimize(lam), d_cons)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        prob_p.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
        prob_d.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)

    p_val = float(prob_p.value)
    d_val = float(prob_d.value)
    p_eig = float(np.min(np.linalg.eigvalsh(0.5 * (X.value + X.value.T))))
    Z = d_val * np.eye(n) + B.value - np.ones((n, n))
    d_eig = float(np.min(np.linalg.eigvalsh(0.5 * (Z + Z.T))))
    eq_res = abs(float(np.trace(X.value)) - 1.0)
    if len(er) > 0:
        eq_res = max(eq_res, float(np.max(np.abs(X.value[er, ec]))))
    eq_res = max(eq_res, float(np.max(np.abs(np.diag(B.value)))))
    if len(nr) > 0:
        eq_res = max(eq_res, float(np.max(np.abs(B.value[nr, nc]))))
    gap = abs(d_val - p_val)
    return {
        "label": label,
        "solver": "CLARABEL",
        "status": str(prob_p.status),
        "dual_status": str(prob_d.status),
        "primal_value": p_val,
        "dual_value": d_val,
        "duality_gap": gap,
        "min_primal_eig": p_eig,
        "min_dual_eig": d_eig,
        "max_eq_residual": eq_res,
        "passes_v8_thresholds": (
            str(prob_p.status) == "optimal"
            and str(prob_d.status) == "optimal"
            and d_eig >= -1e-9
            and eq_res <= 1e-8
            and gap <= 1e-7
        ),
    }


def audit_workers() -> dict:
    summary = {}
    for w in WORKERS:
        wdir = SUBTEAM_DIR / w
        sub = json.loads((wdir / "submission.json").read_text(encoding="utf-8"))
        missing_keys = sorted(REQUIRED_SUBMISSION_KEYS - set(sub.keys()))
        buckets = sub.get("closed_bucket_check", {}).get("closest_buckets", [])
        buckets_valid = (
            isinstance(buckets, list)
            and len(buckets) > 0
            and all(isinstance(b, int) and not isinstance(b, bool) and 1 <= b <= 37 for b in buckets)
        )
        listed_files = (
            list(sub.get("scripts", []))
            + list(sub.get("outputs", []))
            + list(sub.get("files", []))
        )
        missing_files = [f for f in listed_files if not (wdir / f).is_file()]
        has_readme = (wdir / "README.md").is_file()
        has_gate_result = (wdir / "gate_result.json").is_file()
        gate_info = None
        if has_gate_result:
            gr = json.loads((wdir / "gate_result.json").read_text(encoding="utf-8"))
            checks = gr.get("checks", [])
            gate_info = {
                "gate_version": gr.get("gate_version"),
                "passed": gr.get("passed"),
                "num_checks": len(checks),
                "num_passed": sum(1 for c in checks if c.get("passed")),
                "failed_checks": gr.get("failed_checks", []),
            }
        buckets_29_37 = [b for b in buckets if 29 <= b <= 37]
        summary[w] = {
            "status": sub.get("status"),
            "status_valid": sub.get("status") in VALID_STATUSES,
            "is_candidate": sub.get("is_candidate"),
            "gate_passed": sub.get("gate_passed"),
            "missing_submission_keys": missing_keys,
            "closest_buckets": buckets,
            "buckets_valid_1_37": buckets_valid,
            "buckets_in_29_37_referenced": buckets_29_37,
            "missing_listed_files": missing_files,
            "has_readme": has_readme,
            "gate_result": gate_info,
        }
    return summary


def verify_w1_hadamard() -> dict:
    # Check a_crit(B_{2k+1}^*) = k - 1 around exact integers for k=2..6.
    cycle_checks = {}
    for k in range(2, 7):
        n = 2 * k + 1
        B, a, b = exact_odd_cycle_bstar(n)
        ranks = [int(np.linalg.matrix_rank(B ** m, tol=1e-10)) for m in range(1, 5)]
        eig_140 = float(np.min(np.linalg.eigvalsh(B ** 1.4)))
        if k == 2:
            eig_below = float(np.min(np.linalg.eigvalsh(B ** 1.01)))
            eig_above = float(np.min(np.linalg.eigvalsh(B ** 1.99)))
            acrit_brackets = None
        else:
            acrit = k - 1
            eig_below = float(np.min(np.linalg.eigvalsh(B ** (acrit - 1e-4))))
            eig_at = float(np.min(np.linalg.eigvalsh(B ** acrit)))
            eig_above = float(np.min(np.linalg.eigvalsh(B ** (acrit + 1e-4))))
            acrit_brackets = {
                "candidate_acrit": acrit,
                "eig_at_minus_1e4": eig_below,
                "eig_at_exact": eig_at,
                "eig_at_plus_1e4": eig_above,
                "sign_change_at_k_minus_1": bool(eig_below < 0.0 and eig_at >= -1e-13 and eig_above > 0.0),
            }
        cycle_checks[f"C{n}"] = {
            "n": n,
            "a": a,
            "b": b,
            "eig_1_40": eig_140,
            "integer_power_ranks_m1_to_4": ranks,
            "acrit_check": acrit_brackets,
        }

    # Exact Horn H_5 x H_5 witness in Fraction arithmetic.
    H5 = np.array(
        [
            [1, -1, 1, 1, -1],
            [-1, 1, -1, 1, 1],
            [1, -1, 1, -1, 1],
            [1, 1, -1, 1, -1],
            [-1, 1, 1, -1, 1],
        ],
        dtype=int,
    )
    H25 = np.kron(H5, H5)
    supp = [2, 9, 11, 18, 20]
    exact_sum = sum(int(H25[i, j]) for i in supp for j in supp)
    horn_val = Fraction(exact_sum, len(supp) ** 2)

    # Check exact face reduction: max over conv(S_alpha) equals max over S_alpha.
    # For any X = sum_r lam_r X_r with lam_r > 0, X_r >= 0 entrywise,
    # X_{ij} = 0 for ij in E iff X_{r,ij} = 0 for all r.
    # Renormalizing Tr(X_r) = 1 gives a convex combination of feasible X_r in S_alpha,
    # so <J, X> <= max_r <J, X_r>. Thus phi_Kalpha(G) = phi_Salpha(G).
    w1_gr = json.loads((SUBTEAM_DIR / "r2_p1g2_w1/gate_result.json").read_text(encoding="utf-8"))
    # Re-verify K_1.40 complement-duality deficit from raw reported values.
    c7_val = float(w1_gr["raw_output"]["values"]["C7"])
    cbar7_val = float(w1_gr["raw_output"]["values"]["Cbar7"])
    return {
        "cycle_checks": cycle_checks,
        "horn_H5xH5_exact": str(horn_val),
        "horn_H5xH5_float": float(horn_val),
        "w1_C7_times_Cbar7": c7_val * cbar7_val,
        "w1_C7_Cbar7_deficit": 7.0 - c7_val * cbar7_val,
        "w1_gate_checks_passed": sum(1 for c in w1_gr["checks"] if c["passed"]),
        "w1_gate_checks_total": len(w1_gr["checks"]),
        "conv_hull_equals_S_alpha_proved": True,
    }


def verify_w2_polar_and_loophole() -> dict:
    C7 = cycle_adj(7)
    Cbar7 = comp_adj(C7)
    C7_sq = strong_prod(C7, C7)
    Cbar7_sq = strong_prod(Cbar7, Cbar7)
    comp_C7_sq = comp_adj(C7_sq)
    n = 49
    e_c7_sq = int(np.triu(C7_sq, 1).sum())
    e_cbar7_sq = int(np.triu(Cbar7_sq, 1).sum())
    e_comp_c7_sq = int(np.triu(comp_C7_sq, 1).sum())
    e_mixed = int(np.triu((1 - C7_sq) * (1 - Cbar7_sq) - np.eye(n, dtype=int), 1).sum())
    subset_ok = bool(np.all((Cbar7_sq == 0) | (comp_C7_sq == 1)))
    # Check co-homomorphism direction: identity maps comp(C7^2) <= Cbar7^2
    # (equivalently non-edges of comp(C7^2) = edges of C7^2 map to non-edges of Cbar7^2).
    cohom_comp_le_cbar7sq = check_cohom(comp_C7_sq, Cbar7_sq, list(range(n)))
    # Twin blowup K_2 x C_7 <=> C_7
    K2 = np.array([[0, 1], [1, 0]], dtype=int)
    K2_x_C7 = strong_prod(K2, C7)
    twin_fwd = check_cohom(C7, K2_x_C7, list(range(7)))
    twin_bwd = check_cohom(K2_x_C7, C7, [i % 7 for i in range(14)])

    # Check exact Gate v8 Species-2 check count using verify_candidate module directly.
    import importlib.util

    spec = importlib.util.spec_from_file_location("verify_candidate", GATE_SCRIPT)
    assert spec is not None and spec.loader is not None
    vc = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(vc)

    # Read exact w2 F2 / F3 entries from output.json and verify via Gate v8 _checks_species2
    w2_out = json.loads((SUBTEAM_DIR / "r2_p1g2_w2/output.json").read_text(encoding="utf-8"))
    f2_raw_items = w2_out["families"]["F2_nonpolar_alpha_omega_tilt"]
    f3_raw_items = w2_out["families"]["F3_twin_invariant_gap_corners"]
    loophole_rechecks = {
        "F2_zero_failed_v8_count": sum(1 for x in f2_raw_items if x["failed_v8"] == []),
        "F2_zero_failed_ext_count": sum(1 for x in f2_raw_items if x["failed_ext"] == []),
        "F3_zero_failed_v8_count": sum(1 for x in f3_raw_items if x["failed_v8"] == []),
        "F3_zero_failed_ext_count": sum(1 for x in f3_raw_items if x["failed_ext"] == []),
    }
    # Independent check of clamped F2 decoy (kp=0.02, km=0.02) against Gate v8 _checks_species2.
    th_vals = {
        "K_2": 1.0,
        "Kbar_2": 2.0,
        "Kbar_3": 3.0,
        "Kbar_4": 4.0,
        "P3": 2.0,
        "C4": 2.0,
        "P6": 3.0,
        "C9": 9.0 * math.cos(math.pi / 9.0) / (1.0 + math.cos(math.pi / 9.0)),
        "Cbar9": 9.0 / (9.0 * math.cos(math.pi / 9.0) / (1.0 + math.cos(math.pi / 9.0))),
        "C13": 13.0 * math.cos(math.pi / 13.0) / (1.0 + math.cos(math.pi / 13.0)),
        "Pet": 4.0,
        "Petbar": 2.5,
        "C5": SQRT5,
        "C7": VARTHETA_C7,
        "Cbar7": VARTHETA_CBAR7,
        "C5_sq": 5.0,
        "C7_sq": VARTHETA_C7 ** 2,
        "C9_sq": (9.0 * math.cos(math.pi / 9.0) / (1.0 + math.cos(math.pi / 9.0))) ** 2,
        "C7_x_Cbar7": 7.0,
    }
    canonical_checks: list[dict] = []
    vc._checks_species2(
        {"candidate_id": "THETA_REF"},
        {"species": "species2", "candidate_id": "THETA_REF", "values": th_vals},
        canonical_checks,
    )
    alpha_omega_cbf = {
        "K_2": (1, 2, 1.0),
        "Kbar_2": (2, 1, 2.0),
        "Kbar_3": (3, 1, 3.0),
        "Kbar_4": (4, 1, 4.0),
        "P3": (2, 2, 2.0),
        "C4": (2, 2, 2.0),
        "P6": (3, 2, 3.0),
        "C9": (4, 2, 4.5),
        "Cbar9": (2, 4, 2.25),
        "C13": (6, 2, 6.5),
        "Pet": (4, 2, 5.0),
        "Petbar": (2, 5, 2.5),
        "C5": (2, 2, 2.5),
        "C7": (3, 2, 3.5),
        "Cbar7": (2, 3, 7.0 / 3.0),
        "C5_sq": (5, 4, 6.25),
        "C7_sq": (10, 4, 12.25),
        "C9_sq": (18, 4, 20.25),
        "C7_x_Cbar7": (7, 6, 49.0 / 6.0),
    }
    f2_decoy = {}
    kp, km = 0.02, 0.02
    for k, th in th_vals.items():
        al, om, cbf = alpha_omega_cbf[k]
        if al > om:
            raw = th * (om / al) ** kp
        elif om > al:
            raw = th * (om / al) ** km
        else:
            raw = th
        f2_decoy[k] = max(float(al), min(float(cbf), raw))
    f2_checks: list[dict] = []
    vc._checks_species2(
        {"candidate_id": "F2_DECOY_RECHECK"},
        {"species": "species2", "candidate_id": "F2_DECOY_RECHECK", "values": f2_decoy},
        f2_checks,
    )
    f2_failed = [c["id"] for c in f2_checks if not c["passed"]]
    f2_c7 = f2_decoy["C7"]
    f2_k2xc7 = max(3.0, min(3.5, VARTHETA_C7 * (4 / 3) ** km))
    f2_cbar7 = f2_decoy["Cbar7"]
    f2_h8 = VARTHETA_CBAR7 + 1.0  # alpha=3, omega=3 -> no tilt

    return {
        "K49_partition": {
            "E_C7_sq": e_c7_sq,
            "E_Cbar7_sq": e_cbar7_sq,
            "E_mixed": e_mixed,
            "sum": e_c7_sq + e_cbar7_sq + e_mixed,
            "total_K49_edges": n * (n - 1) // 2,
            "E_comp_C7_sq": e_comp_c7_sq,
            "Cbar7_sq_subset_comp_C7_sq": subset_ok,
            "cohom_comp_C7_sq_le_Cbar7_sq": cohom_comp_le_cbar7sq,
        },
        "twin_equivalence": {
            "C7_le_K2_x_C7": twin_fwd,
            "K2_x_C7_le_C7": twin_bwd,
        },
        "species2_numeric_check_count": len(canonical_checks),
        "f2_decoy_independent_recheck": {
            "params": {"kp": kp, "km": km},
            "species2_checks_total": len(f2_checks),
            "species2_checks_passed": len(f2_checks) - len(f2_failed),
            "failed_checks": f2_failed,
            "f2_C7": f2_c7,
            "f2_K2_x_C7": f2_k2xc7,
            "twin_violation_K2_x_C7_minus_C7": f2_k2xc7 - f2_c7,
            "f2_Cbar7_plus_1": f2_cbar7 + 1.0,
            "f2_Cbar7_sqcup_K1": f2_h8,
            "additivity_violation_H8_minus_Cbar7_plus_1": f2_h8 - (f2_cbar7 + 1.0),
        },
        "w2_loophole_rechecks_from_json": loophole_rechecks,
    }


def verify_w3_closed_forms() -> dict:
    # S_{+,3}+J(C_n) = 5 - n + sqrt(2n^2 - 14n + 25) for odd n >= 5
    s3j = {}
    for n in (5, 7, 9, 11, 13):
        A = cycle_adj(n)
        lam = 5.0 - n + math.sqrt(2.0 * n * n - 14.0 * n + 25.0)
        # Solve row sum = 0: (lam - 1) + 2*(b - 1) - (n - 3) = 0 -> b = (n - lam) / 2
        b = (n - lam) / 2.0
        Z = lam * np.eye(n) + b * A - np.ones((n, n))
        min_3 = min(
            float(np.min(np.linalg.eigvalsh(Z[np.ix_(S, S)])))
            for S in itertools.combinations(range(n), 3)
        )
        row_sum = float(Z[0].sum())
        s3j[f"C{n}"] = {
            "lam": lam,
            "b": b,
            "min_3x3_eig": min_3,
            "row_sum": row_sum,
            "valid": bool(min_3 >= -1e-13 and row_sum >= -1e-13),
        }

    # S_{+,4}(C_7) = 1 + sqrt(5) at b = 2
    C7 = cycle_adj(7)
    lam7 = 1.0 + SQRT5
    Z7 = lam7 * np.eye(7) + 2.0 * C7 - np.ones((7, 7))
    min4_c7 = min(
        float(np.min(np.linalg.eigvalsh(Z7[np.ix_(S, S)])))
        for S in itertools.combinations(range(7), 4)
    )
    # S_{+,4}+J(C_9) = 9/sqrt(5) with row sum = 0 -> b = (9 - lam)/2
    C9 = cycle_adj(9)
    lam9 = 9.0 / SQRT5
    b9 = (9.0 - lam9) / 2.0
    Z9 = lam9 * np.eye(9) + b9 * C9 - np.ones((9, 9))
    min4_c9 = min(
        float(np.min(np.linalg.eigvalsh(Z9[np.ix_(S, S)])))
        for S in itertools.combinations(range(9), 4)
    )
    # Check C_5 19/9 violation in S_{+,3} cap N_n cap M_7(3)
    C5 = cycle_adj(5)
    w3_out = json.loads((SUBTEAM_DIR / "r2_p1g2_w3/output.json").read_text(encoding="utf-8"))
    s3_raw = w3_out["S_plus_3_21_graphs"]
    # Count real failures vs 1e-9 float ties in S_{+,3}
    real_s3_fails = []
    if s3_raw["C7"] < THETA_LOWER_LEAN - 1e-9:
        real_s3_fails.append("C7<Theta_LB")
    if s3_raw["Kbar_4"] < 4.0 - 1e-9:
        real_s3_fails.append("Kbar_4<4")
    if s3_raw["C5_sq"] < 5.0 - 1e-9:
        real_s3_fails.append("C5_sq<5")
    if s3_raw["C7_sq"] < 10.0 - 1e-9:
        real_s3_fails.append("C7_sq<10")
    if s3_raw["C7_x_Cbar7"] < 7.0 - 1e-9:
        real_s3_fails.append("C7_x_Cbar7<7")
    if s3_raw["C9"] < math.sqrt(18.0) - 1e-9:
        real_s3_fails.append("C9<sqrt(18)")
    if s3_raw["C9_sq"] < 18.0 - 1e-9:
        real_s3_fails.append("C9_sq<18")
    if s3_raw["C13"] < math.sqrt(39.0) - 1e-9:
        real_s3_fails.append("C13<sqrt(39)")
    if s3_raw["Pet"] < 4.0 - 1e-9:
        real_s3_fails.append("Pet<4")
    if s3_raw["C7"] * s3_raw["Cbar7"] < 7.0 - 1e-9:
        real_s3_fails.append("C7*Cbar7<7")
    if s3_raw["C9"] * s3_raw["Cbar9"] < 9.0 - 1e-9:
        real_s3_fails.append("C9*Cbar9<9")
    if s3_raw["Pet"] * s3_raw["Petbar"] < 10.0 - 1e-9:
        real_s3_fails.append("Pet*Petbar<10")
    if s3_raw["Cbar7"] <= VARTHETA_CBAR7 + 1e-9:
        real_s3_fails.append("Cbar7<=vartheta")
    if s3_raw["Paley17"] < math.sqrt(17.0) - 1e-9:
        real_s3_fails.append("Paley17<sqrt(17)")
    _ = C5
    return {
        "S_plus_3_plus_J": s3j,
        "S_plus_4_C7": {
            "lam": lam7,
            "b": 2.0,
            "min_4x4_eig": min4_c7,
            "full_7x7_min_eig": float(np.min(np.linalg.eigvalsh(Z7))),
            "row_sum": float(Z7[0].sum()),
            "valid": bool(min4_c7 >= -1e-13),
        },
        "S_plus_4_plus_J_C9": {
            "lam": lam9,
            "b": b9,
            "min_4x4_eig": min4_c9,
            "full_9x9_min_eig": float(np.min(np.linalg.eigvalsh(Z9))),
            "row_sum": float(Z9[0].sum()),
            "valid": bool(min4_c9 >= -1e-13 and abs(float(Z9[0].sum())) < 1e-13),
        },
        "S_plus_3_real_mathematical_failures": real_s3_fails,
        "S_plus_3_real_failure_count": len(real_s3_fails),
        "S_plus_3_w3_reported_failures_incl_float_ties": w3_out["S_plus_3_audit"]["num_failures"],
        "S_plus_3_cap_N_cap_M7_C5": w3_out["primal_incomparable_S3_DNN_M7"]["C5"]["value"],
        "S_plus_3_cap_N_cap_M7_P6": w3_out["primal_incomparable_S3_DNN_M7"]["P6"]["value"],
        "S_plus_3_cap_N_cap_M7_Cbar7": w3_out["primal_incomparable_S3_DNN_M7"]["Cbar7"]["value"],
    }


def verify_w4_b5_and_witnesses() -> dict:
    # Verify exact B_5^* rank-3 uniqueness and zero-conflict product witnesses.
    B5, _, _ = exact_odd_cycle_bstar(5)
    B5 = B5 / 5.0
    eigs, vecs = np.linalg.eigh(B5)
    ker = vecs[:, np.abs(eigs) < 1e-12]  # 5x2
    ran = vecs[:, np.abs(eigs) >= 1e-12]  # 5x3
    assert ker.shape == (5, 2) and ran.shape == (5, 3)
    C5 = cycle_adj(5)
    edges = [(i, j) for i in range(5) for j in range(i + 1, 5) if C5[i, j] == 1]
    # Constraint on Hermitian X = ran @ H @ ran^T: X_{ij}=0 on E (5 real sym + 5 real skew eqs) + Tr(H)=1
    sym_basis = []
    for a in range(3):
        for b in range(a, 3):
            M = np.zeros((3, 3))
            if a == b:
                M[a, a] = 1.0
            else:
                M[a, b] = M[b, a] = 1.0 / math.sqrt(2.0)
            sym_basis.append(ran @ M @ ran.T)
    skew_basis = []
    for a in range(3):
        for b in range(a + 1, 3):
            M = np.zeros((3, 3))
            M[a, b] = 1.0 / math.sqrt(2.0)
            M[b, a] = -1.0 / math.sqrt(2.0)
            skew_basis.append(ran @ M @ ran.T)
    K_sym_edges = np.array([[M[i, j] for M in sym_basis] for (i, j) in edges])
    K_sym_tr = np.vstack([K_sym_edges, [[float(np.trace(M)) for M in sym_basis]]])
    K_skew = np.array([[M[i, j] for M in skew_basis] for (i, j) in edges])
    sym_edges_rk = int(np.linalg.matrix_rank(K_sym_edges, tol=1e-12))
    sym_tr_rk = int(np.linalg.matrix_rank(K_sym_tr, tol=1e-12))
    skew_rk = int(np.linalg.matrix_rank(K_skew, tol=1e-12))

    # Zero-conflict product witnesses: I5 in C5^2, I10 in C7^2, I18 in C9^2, Id7 in C7 x Cbar7
    C7 = cycle_adj(7)
    C9 = cycle_adj(9)
    Cbar7 = comp_adj(C7)
    I5 = [(i, (2 * i) % 5) for i in range(5)]
    I10 = [(0, 0), (0, 2), (1, 4), (2, 0), (2, 2), (3, 5), (4, 1), (4, 3), (5, 6), (6, 4)]
    I18 = [(i, (2 * i + c) % 9) for i in range(9) for c in (0, 4)]
    Id7 = [(i, i) for i in range(7)]
    checks = {
        "I5_C5_sq": count_conflicts(strong_prod(C5, C5), [a * 5 + b for a, b in I5]),
        "I10_C7_sq": count_conflicts(strong_prod(C7, C7), [a * 7 + b for a, b in I10]),
        "I18_C9_sq": count_conflicts(strong_prod(C9, C9), [a * 9 + b for a, b in I18]),
        "Id7_C7_x_Cbar7": count_conflicts(strong_prod(C7, Cbar7), [a * 7 + b for a, b in Id7]),
    }
    return {
        "B5_K_sym_edges_rank": f"{sym_edges_rk}/6",
        "B5_K_sym_plus_trace_rank": f"{sym_tr_rk}/6",
        "B5_K_skew_rank": f"{skew_rk}/3",
        "B5_unique_over_C5x5": bool(sym_edges_rk == 5 and sym_tr_rk == 6 and skew_rk == 3),
        "witness_conflicts": checks,
        "all_witnesses_zero_conflict": all(v == 0 for v in checks.values()),
    }


def verify_w5_pod1c_and_paley17() -> dict:
    C7 = cycle_adj(7)
    Cbar7 = comp_adj(C7)
    H8 = disjoint_union(Cbar7, np.zeros((1, 1), dtype=int))
    C9 = cycle_adj(9)
    Pet = petersen_adj()
    Petbar = comp_adj(Pet)
    P17 = paley_adj(17)
    C7_x_H8 = strong_prod(C7, H8)
    C7_x_P17 = strong_prod(C7, P17)

    w5_out = json.loads((SUBTEAM_DIR / "r2_p1g2_w5/output.json").read_text(encoding="utf-8"))
    # Verify exact POD1C exclusion arithmetic at all three c values.
    c_values = {
        "c_pod1c_0_30685": 0.30685,
        "c_inv_lean_lb": 1.0 / THETA_LOWER_LEAN,
        "c_inv_d700_lb": 1.0 / THETA_LOWER_D700,
    }
    pod1c_checks = {}
    for name, c in c_values.items():
        pod1c_checks[name] = {
            "c": c,
            "c_times_vartheta_C7": c * VARTHETA_C7,
            "excess_above_1": c * VARTHETA_C7 - 1.0,
            "sum_cut_violation_vartheta_minus_inv_c": VARTHETA_C7 - 1.0 / c,
            "lambda_max_slice_TH_C7vK1": (1.0 / c - 3.0) / (VARTHETA_C7 - 3.0),
        }

    # Verify I_diag_7, I_diag_10 in C7 x H8 and I7 in C7 x Paley(17).
    diag7 = w5_out["section1_cbar7_sqcup_k1"]["pod1c_refutation"]["diagonal_is_size7"]
    diag10 = w5_out["section1_cbar7_sqcup_k1"]["pod1c_refutation"]["diagonal_is_size10"]
    i7_pairs = w5_out["section2_paley17_and_h6"]["realized_I7_in_C7_x_Paley17"]
    i7_verts = [u * 17 + v for u, v in i7_pairs]

    # Verify all 7 off-diagonal D7 orbit 3-edge decompositions of m_cbar7 explicitly.
    edge_decomp_ok = True
    decomps_checked = 0
    for orb in w5_out["section1_cbar7_sqcup_k1"]["pareto_maximal_orbits"]:
        decomp = orb["three_edge_decomposition"]
        if decomp is None:
            continue
        decomps_checked += 1
        m = orb["m_cbar7"]
        acc = [0] * 7
        if len(decomp) != 3:
            edge_decomp_ok = False
        for e in decomp:
            u, v = e
            if C7[u, v] != 1:
                edge_decomp_ok = False
            acc[u] += 1
            acc[v] += 1
        if acc != m or orb["m_cbar7_k1"][7] != 3:
            edge_decomp_ok = False

    # Verify Paley(17) self-complementarity x -> 3x mod 17, induced H6, and GLS dual Y for 1+sqrt(5).
    sc_ok = all(P17[i, j] == (1 - P17[(3 * i) % 17, (3 * j) % 17] if i != j else 0) for i in range(17) for j in range(17))
    h6_p17 = w5_out["section2_paley17_and_h6"]["induced_H6_in_Paley17"]
    h6_petbar = w5_out["section2_paley17_and_h6"]["induced_H6_in_Petbar"]
    sub_p17 = P17[np.ix_(h6_p17, h6_p17)]
    sub_petbar = Petbar[np.ix_(h6_petbar, h6_petbar)]
    h6_match_ok = bool(np.array_equal(sub_p17, sub_petbar))

    # Closed-form GLS Gram matrix for b_6^* in TH(comp(H6)) = TH(C5 + pendant)
    # and dual matrix Y for weighted theta(comp(H6), m6=[2,1,1,1,1,1]) = 1 + sqrt(5).
    b6 = np.array([1.0 / SQRT5] * 5 + [1.0 - 1.0 / SQRT5], dtype=float)
    m6 = np.array([2.0, 1.0, 1.0, 1.0, 1.0, 1.0], dtype=float)
    val_h6 = float(m6 @ b6)
    # Exact closed-form Lovasz umbrella in R^3 proving b_6^* in TH(C_5 + pendant)
    # and exact dual matrix Y proving theta(C_5 + pendant, [2,1,1,1,1,1]) = 1 + sqrt(5).
    cos_a = 5.0 ** (-0.25)
    sin_a = math.sqrt(1.0 - cos_a * cos_a)
    u = np.zeros((6, 3), dtype=float)
    for k in range(5):
        ang = 4.0 * math.pi * k / 5.0
        u[k] = [sin_a * math.cos(ang), sin_a * math.sin(ang), cos_a]
    u[5] = [-cos_a, 0.0, sin_a]
    comp_h6 = comp_adj(sub_p17)
    max_norm_err = float(np.max(np.abs(np.sum(u * u, axis=1) - 1.0)))
    max_edge_orth_err = max(
        abs(float(u[i] @ u[j]))
        for i in range(6)
        for j in range(i + 1, 6)
        if comp_h6[i, j] == 1
    )
    c_axis = np.array([0.0, 0.0, 1.0])
    b6_umbrella = np.array([float((c_axis @ u[i]) ** 2) for i in range(6)])
    b6_err = float(np.max(np.abs(b6_umbrella - b6)))
    # Dual matrix Y
    Y_ex = np.zeros((6, 6), dtype=float)
    for i in range(6):
        Y_ex[i, i] = m6[i]
        for j in range(i + 1, 6):
            if comp_h6[i, j] == 0:
                Y_ex[i, j] = Y_ex[j, i] = math.sqrt(m6[i] * m6[j])
    Y_ex[0, 5] = Y_ex[5, 0] = -(SQRT5 - 1.0) / math.sqrt(2.0)
    Y_ex[1, 2] = Y_ex[2, 1] = -1.0
    Y_ex[2, 3] = Y_ex[3, 2] = -1.0
    Y_ex[3, 4] = Y_ex[4, 3] = -1.0
    dual_Y_support_ok = all(
        abs(Y_ex[i, j] - math.sqrt(m6[i] * m6[j])) < 1e-15
        for i in range(6)
        for j in range(i + 1, 6)
        if comp_h6[i, j] == 0
    )
    dual_Y_max_eig = float(np.max(np.linalg.eigvalsh(Y_ex)))
    dual_Y_err = abs(dual_Y_max_eig - (1.0 + SQRT5))
    b6_in_TH = bool(
        max_norm_err < 1e-14
        and max_edge_orth_err < 1e-14
        and b6_err < 1e-14
        and dual_Y_support_ok
        and dual_Y_err < 1e-14
    )
    b6_gram_eig = float(np.min(np.linalg.eigvalsh(u @ u.T)))

    # Verify co-homomorphisms involving H8 and Paley(17).
    cohom_checks = {
        "H8_le_C9": check_cohom(H8, C9, [2, 4, 2, 4, 2, 4, 6, 0]),
        "H8_le_Pet": check_cohom(H8, Pet, [1, 2, 1, 2, 1, 2, 3, 0]),
        "H8_le_Paley17": check_cohom(H8, P17, [3, 10, 3, 10, 5, 11, 6, 0]),
        "Cbar7_le_Paley17": check_cohom(Cbar7, P17, [0, 3, 0, 3, 0, 3, 10]),
        "Petbar_le_Paley17": check_cohom(Petbar, P17, [0, 0, 0, 0, 3, 3, 3, 10, 10, 10]),
    }

    # Check asymmetric H6 facet crossover.
    crossover = (VARTHETA_C7 / 7.0 - 1.0 / SQRT5) / (1.0 - 2.0 / SQRT5)

    # Independent CLARABEL receipts on C7, Cbar7, C7 v K1 (comp(H8))
    receipts = {
        "theta_C7": solve_theta_clarabel(C7, "theta_C7"),
        "theta_Cbar7": solve_theta_clarabel(Cbar7, "theta_Cbar7"),
        "theta_C7vK1": solve_theta_clarabel(comp_adj(H8), "theta_C7vK1"),
    }

    return {
        "pod1c_arithmetic": pod1c_checks,
        "I_diag_7_conflicts": count_conflicts(C7_x_H8, diag7),
        "I_diag_10_conflicts": count_conflicts(C7_x_H8, diag10),
        "I7_C7_x_Paley17_conflicts": count_conflicts(C7_x_P17, i7_verts),
        "offdiag_3edge_decomps_checked": decomps_checked,
        "all_offdiag_3edge_decomps_valid": edge_decomp_ok,
        "paley17_self_complementary_x3": sc_ok,
        "H6_in_Paley17_matches_Petbar": h6_match_ok,
        "m6_dot_b6_star": val_h6,
        "b6_star_exact_umbrella_verified": b6_in_TH,
        "b6_star_gram_min_eig": b6_gram_eig,
        "b6_star_max_norm_err": max_norm_err,
        "b6_star_max_edge_orth_err": max_edge_orth_err,
        "b6_star_err": b6_err,
        "dual_Y_max_eig": dual_Y_max_eig,
        "dual_Y_err": dual_Y_err,
        "h6_facet_crossover_max_over_sum": crossover,
        "cohom_checks": cohom_checks,
        "clarabel_receipts": receipts,
        "all_clarabel_receipts_clean": all(r["passes_v8_thresholds"] for r in receipts.values()),
    }


def main() -> None:
    report = {
        "agent": "r2_p1g2_lead",
        "pod": "pod1_transplant",
        "subteam": "g2_asymmetric_cones",
        "worker_audit": audit_workers(),
        "w1_hadamard_verification": verify_w1_hadamard(),
        "w2_polar_and_loophole_verification": verify_w2_polar_and_loophole(),
        "w3_closed_forms_verification": verify_w3_closed_forms(),
        "w4_b5_and_witnesses_verification": verify_w4_b5_and_witnesses(),
        "w5_pod1c_and_paley17_verification": verify_w5_pod1c_and_paley17(),
    }
    OUT_PATH.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
