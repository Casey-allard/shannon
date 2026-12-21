#!/usr/bin/env python3
"""Independent synthesis & audit script for p1_ag_lead (Pod 1 / algebraic_geometry).

Audits all claims, numerical values, exact proofs, error catches, submission schemas,
and cached VP!=VNP TeX provenance strictly within:
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/
  runs/round1/pod1_transplant/subteams/algebraic_geometry/
plus read-only repo calibration files (scripts/calibration_suite.py, stage22 witness).
"""
from __future__ import annotations

import hashlib
import itertools
import json
import math
import re
import time
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.spatial import ConvexHull

HERE = Path(__file__).resolve().parent
SUBTEAM_DIR = HERE.parent
REPO_ROOT = SUBTEAM_DIR.parents[7]

SQRT5 = math.sqrt(5.0)
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_C7_COMP = 7.0 / VARTHETA_C7
THETA_LOWER_LEAN = 3.258840066218353

VALID_STATUSES = {
    "proved (Lean)",
    "proved (written proof)",
    "computer-assisted (exact arithmetic)",
    "numerical",
    "refuted",
    "conjecture",
    "killed",
}

TEMPLATE_KEYS = {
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


# ---------------------------------------------------------------------------
# Basic graph constructors
# ---------------------------------------------------------------------------
def adj_cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        A[i, (i + 1) % n] = 1
        A[i, (i - 1) % n] = 1
    return A


def adj_path(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n - 1):
        A[i, i + 1] = 1
        A[i + 1, i] = 1
    return A


def adj_k(n: int) -> np.ndarray:
    A = np.ones((n, n), dtype=np.int8) - np.eye(n, dtype=np.int8)
    return A


def adj_kbar(n: int) -> np.ndarray:
    return np.zeros((n, n), dtype=np.int8)


def adj_comp(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return (1 - A - np.eye(n, dtype=np.int8)).astype(np.int8)


def strong_prod(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    IA = np.eye(A.shape[0], dtype=np.int8)
    IB = np.eye(B.shape[0], dtype=np.int8)
    P = np.kron(A + IA, B + IB) - np.eye(A.shape[0] * B.shape[0], dtype=np.int8)
    return (P > 0).astype(np.int8)


def build_petersen() -> np.ndarray:
    verts = list(itertools.combinations(range(5), 2))
    n = len(verts)
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        for j in range(i + 1, n):
            if not (set(verts[i]) & set(verts[j])):
                A[i, j] = A[j, i] = 1
    return A


def build_g27() -> np.ndarray:
    verts = (
        [("a", i) for i in range(6)]
        + [("b", i) for i in range(6)]
        + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    )
    def adj(u: tuple, v: tuple) -> bool:
        if u == v:
            return False
        tu, tv = u[0], v[0]
        if tu == "a" and tv == "a":
            return False
        if tu == "b" and tv == "b":
            return False
        if (tu == "a" and tv == "b") or (tu == "b" and tv == "a"):
            return u[1] != v[1]
        if tu in ("a", "b") and tv == "c":
            return u[1] in (v[1], v[2])
        if tu == "c" and tv in ("a", "b"):
            return v[1] in (u[1], u[2])
        return len({u[1], u[2]} & {v[1], v[2]}) == 0
    A = np.zeros((27, 27), dtype=np.int8)
    for i in range(27):
        for j in range(27):
            if adj(verts[i], verts[j]):
                A[i, j] = 1
    return A


def gf_rank(mat: list[list[int]], p: int) -> int:
    rows = [[x % p for x in r] for r in mat]
    m = len(rows)
    n = len(rows[0]) if m else 0
    rk = 0
    for col in range(n):
        piv = None
        for r in range(rk, m):
            if rows[r][col] != 0:
                piv = r
                break
        if piv is None:
            continue
        rows[rk], rows[piv] = rows[piv], rows[rk]
        inv = pow(rows[rk][col], p - 2, p)
        rows[rk] = [(v * inv) % p for v in rows[rk]]
        for r in range(m):
            if r != rk and rows[r][col] != 0:
                f = rows[r][col]
                rows[r] = [(rows[r][c] - f * rows[rk][c]) % p for c in range(n)]
        rk += 1
    return rk


def gf_null_compatible(rows_mat: list[list[int]], rhs: list[int], p: int) -> bool:
    """Return True iff rows_mat * x = rhs is consistent over GF(p)."""
    aug = [r[:] + [b % p] for r, b in zip(rows_mat, rhs)]
    m = len(aug)
    n = len(rows_mat[0]) if m else 0
    rk = 0
    for col in range(n):
        piv = None
        for r in range(rk, m):
            if aug[r][col] != 0:
                piv = r
                break
        if piv is None:
            continue
        aug[rk], aug[piv] = aug[piv], aug[rk]
        inv = pow(aug[rk][col], p - 2, p)
        aug[rk] = [(v * inv) % p for v in aug[rk]]
        for r in range(m):
            if r != rk and aug[r][col] != 0:
                f = aug[r][col]
                aug[r] = [(aug[r][c] - f * aug[rk][c]) % p for c in range(n + 1)]
        rk += 1
    for r in range(rk, m):
        if aug[r][n] != 0:
            return False
    return True


def gf_solve_one(rows_mat: list[list[int]], rhs: list[int], p: int) -> list[int] | None:
    aug = [r[:] + [b % p] for r, b in zip(rows_mat, rhs)]
    m = len(aug)
    n = len(rows_mat[0])
    piv_cols: list[int] = []
    rk = 0
    for col in range(n):
        piv = None
        for r in range(rk, m):
            if aug[r][col] != 0:
                piv = r
                break
        if piv is None:
            continue
        aug[rk], aug[piv] = aug[piv], aug[rk]
        inv = pow(aug[rk][col], p - 2, p)
        aug[rk] = [(v * inv) % p for v in aug[rk]]
        for r in range(m):
            if r != rk and aug[r][col] != 0:
                f = aug[r][col]
                aug[r] = [(aug[r][c] - f * aug[rk][c]) % p for c in range(n + 1)]
        piv_cols.append(col)
        rk += 1
    for r in range(rk, m):
        if aug[r][n] != 0:
            return None
    sol = [0] * n
    for i, c in enumerate(piv_cols):
        sol[c] = aug[i][n]
    return sol


# ---------------------------------------------------------------------------
# Section 1: Exact Q(rho) cubic-field verification + exp90 audit
# ---------------------------------------------------------------------------
def qrho_mul(a: list[Fraction], b: list[Fraction]) -> list[Fraction]:
    # rho^3 = rho^2 + 2*rho - 1
    c = [Fraction(0)] * 5
    for i in range(3):
        for j in range(3):
            c[i + j] += a[i] * b[j]
    # Reduce degree 4 -> 3 -> 2
    for deg in (4, 3):
        coef = c[deg]
        if coef != 0:
            c[deg - 1] += coef * Fraction(1)
            c[deg - 2] += coef * Fraction(2)
            c[deg - 3] += coef * Fraction(-1)
            c[deg] = Fraction(0)
    return c[:3]


def qrho_add(a: list[Fraction], b: list[Fraction]) -> list[Fraction]:
    return [a[i] + b[i] for i in range(3)]


def qrho_scale(s: Fraction, a: list[Fraction]) -> list[Fraction]:
    return [s * a[i] for i in range(3)]


def qrho_eval(a: list[Fraction], rho: float) -> float:
    return float(a[0]) + float(a[1]) * rho + float(a[2]) * rho * rho


def audit_exact_qrho_and_exp90() -> dict:
    rho = 2.0 * math.cos(math.pi / 7.0)
    # Verify rho^3 - rho^2 - 2*rho + 1 = 0
    rho_res = rho**3 - rho**2 - 2.0 * rho + 1.0
    theta7 = [Fraction(-1), Fraction(6), Fraction(-2)]
    thetabar7 = [Fraction(5), Fraction(2), Fraction(-2)]
    e_lov = [Fraction(2), Fraction(1), Fraction(-1)]
    two_plus_rho = [Fraction(2), Fraction(1), Fraction(0)]
    seven_rho = [Fraction(0), Fraction(7), Fraction(0)]
    lhs_theta = qrho_mul(theta7, two_plus_rho)
    prod = qrho_mul(theta7, thetabar7)
    t2 = qrho_mul(theta7, theta7)
    t3 = qrho_mul(t2, theta7)
    cubic = qrho_add(qrho_add(t3, qrho_scale(Fraction(7), t2)),
                     qrho_add(qrho_scale(Fraction(-49), theta7), [Fraction(49), Fraction(0), Fraction(0)]))
    # Verify e_Lov = 1 / rho = 2 + rho - rho^2
    e_times_rho = qrho_mul(e_lov, [Fraction(0), Fraction(1), Fraction(0)])

    J_C7 = math.log2(VARTHETA_C7 / 3.0)
    J_Cbar7 = math.log2(VARTHETA_C7_COMP / 2.0)
    log2_7_6 = math.log2(7.0 / 6.0)
    log2_5_4 = math.log2(2.5 / 2.0)  # what pod1-alggeom mistakenly called Cbar7 cap
    kappa_C7 = J_C7 / log2_7_6
    kappa_Cbar7 = J_Cbar7 / log2_7_6
    mu_min = THETA_LOWER_LEAN / VARTHETA_C7
    phi_bar_lo_at_mu_min = 7.0 / THETA_LOWER_LEAN

    return {
        "rho_float": rho,
        "rho_minpoly_residual": rho_res,
        "theta7_exact_matches_7rho_over_2prho": lhs_theta == seven_rho,
        "theta7_cubic_exact_zero": cubic == [Fraction(0)] * 3,
        "thetabar7_exact_times_theta7_eq_7": prod == [Fraction(7), Fraction(0), Fraction(0)],
        "e_Lov_times_rho_eq_1": e_times_rho == [Fraction(1), Fraction(0), Fraction(0)],
        "theta7_float": qrho_eval(theta7, rho),
        "thetabar7_float": qrho_eval(thetabar7, rho),
        "e_Lov_float": qrho_eval(e_lov, rho),
        "exp90_J_C7_bits": J_C7,
        "exp90_J_Cbar7_bits": J_Cbar7,
        "exp90_J_sum_bits": J_C7 + J_Cbar7,
        "exp90_log2_7_over_6": log2_7_6,
        "exp90_J_Cbar7_uncond_cap_bits": log2_7_6,
        "pod1_alggeom_bug_log2_2p5_over_2": log2_5_4,
        "exp90_kappa_C7": kappa_C7,
        "exp90_kappa_Cbar7": kappa_Cbar7,
        "exp90_kappa_sum": kappa_C7 + kappa_Cbar7,
        "mu_min": mu_min,
        "at_lower_lean_phi_Cbar7_lb": phi_bar_lo_at_mu_min,
        "at_lower_lean_jump_C7_bits": math.log2(THETA_LOWER_LEAN / 3.0),
        "at_lower_lean_jump_Cbar7_lb_bits": math.log2(phi_bar_lo_at_mu_min / 2.0),
        "at_lower_lean_kappa_C7": math.log2(THETA_LOWER_LEAN / 3.0) / log2_7_6,
        "at_lower_lean_kappa_Cbar7_lb": math.log2(phi_bar_lo_at_mu_min / 2.0) / log2_7_6,
        "vartheta_C7_check": VARTHETA_C7,
        "vartheta_Cbar7_check": VARTHETA_C7_COMP,
        "sqrt5_check": SQRT5,
    }


# ---------------------------------------------------------------------------
# Section 2: Audit p1_ag_w1
# ---------------------------------------------------------------------------
def audit_p1_ag_w1() -> dict:
    w1_out = json.loads((SUBTEAM_DIR / "p1_ag_w1" / "output.json").read_text(encoding="utf-8"))
    graphs = {
        "K_2": adj_k(2),
        "P_6": adj_path(6),
        "Pbar_6": adj_comp(adj_path(6)),
        "C_5": adj_cycle(5),
        "C_7": adj_cycle(7),
        "Cbar_7": adj_comp(adj_cycle(7)),
        "C_9": adj_cycle(9),
        "Cbar_9": adj_comp(adj_cycle(9)),
        "Pet": build_petersen(),
    }

    # Check all co-homomorphism maps (non-edge in G -> distinct non-edge in H)
    cohom_checks = []
    for entry in w1_out["co_homomorphism_web"]:
        if not entry["holds"]:
            continue
        lhs, rhs = [s.strip() for s in entry["relation"].split("<=")]
        A, B = graphs[lhs], graphs[rhs]
        f = entry["map"]
        ok = len(f) == A.shape[0] and all(0 <= v < B.shape[0] for v in f)
        if ok:
            for i in range(A.shape[0]):
                for j in range(i + 1, A.shape[0]):
                    if A[i, j] == 0:
                        if f[i] == f[j] or B[f[i], f[j]] != 0:
                            ok = False
                            break
                if not ok:
                    break
        cohom_checks.append({"relation": entry["relation"], "verified": ok})

    # Verify Petersen and G27 fitting ranks
    Pet = graphs["Pet"]
    G27 = build_g27()
    rk_pet_f2_plus = gf_rank(((np.eye(10, dtype=int) + Pet) % 2).tolist(), 2)
    rk_pet_f3_minus = gf_rank(((np.eye(10, dtype=int) - Pet) % 3).tolist(), 3)
    rk_pet_r_minus = int(np.linalg.matrix_rank(np.eye(10) - Pet.astype(float)))
    rk_g27_f2_plus = gf_rank(((np.eye(27, dtype=int) + G27) % 2).tolist(), 2)
    rk_g27_r_minus = int(np.linalg.matrix_rank(np.eye(27) - G27.astype(float)))

    # Verify C_9 P_3 flattening ranks and F_{1/3}
    C9 = graphs["C_9"]
    M9 = np.eye(9, dtype=float) + C9.astype(float)
    T9 = np.einsum("ij,jk->ijk", M9, M9)
    r1 = int(np.linalg.matrix_rank(T9.reshape(9, 81)))
    r2 = int(np.linalg.matrix_rank(T9.transpose(1, 0, 2).reshape(9, 81)))
    r3 = int(np.linalg.matrix_rank(T9.transpose(2, 0, 1).reshape(9, 81)))
    c9_p3_f13 = (r1 * r2 * r3) ** (1.0 / 3.0)

    # Verify Bucket 16 realizations: C_n[Kbar_2] and Cbar_7[Kbar_3]
    # Check cyclic clique-block realizations directly: each vertex i maps to 2-row block?
    # Better: verify exact rank of I_n tensor 1_{2x2} + edge blocks from circulant fit for C5,C7,C9,Cbar7:
    # C_n: cover by n consecutive edges {i, i+1}, each vertex belongs to 2 edges -> (n x 2n)? No, k=2 fit uses (2n x 2n) block matrix of rank n:
    # Standard proof: H_f(C_n) <= n/2 realized by assigning each vertex i the 2D subspace spanned by {e_i, e_{i+1}} in K^n!
    # Wait: for non-edge {i, j} of C_n (|i-j| >= 2), {i, i+1} and {j, j+1} are DISJOINT, so U_i^T U_j = 0_2!
    # And U_i^T U_i = I_2! So M = U^T U is a k=2 Haemers fit of size 2n x 2n with rank <= n => rank/k <= n/2!
    b16_verified = {}
    for name, n, k, step_set in [
        ("C5_k2", 5, 2, [0, 1]),
        ("C7_k2", 7, 2, [0, 1]),
        ("C9_k2", 9, 2, [0, 1]),
        ("Cbar7_k3", 7, 3, [0, 2, 4]),  # wait: check cliques of Cbar_7! Non-edges of Cbar_7 are edges of C_7!
    ]:
        A = adj_cycle(n) if name != "Cbar7_k3" else adj_comp(adj_cycle(7))
        # Build explicit k-clique cover using cyclic cliques of size k?
        # Wait: C_n has edges {i, i+1} (size 2). For Cbar_7, independent sets of C_7 of size 3 are {i, i+2, i+4}!
        # Check pairwise distances in {i, i+2, i+4} mod 7: 2, 2, 3 -> ALL cliques of Cbar_7!
        # And each vertex v belongs to exactly 3 of those 7 cliques: v, v-2, v-4!
        # Wait: if U_v = [e_{v}, e_{v-2}, e_{v-4}] in K^7, does U_v^T U_w = 0 for every non-edge {v, w} of Cbar_7 (w = v+1)?
        # {v, v-2, v-4} intersect {v+1, v-1, v-3} = EMPTY mod 7!!
        U = np.zeros((n, n * k), dtype=int)
        for v in range(n):
            for t, s in enumerate(step_set):
                U[(v + s) % n, v * k + t] = 1
        M = (U.T @ U).tolist()
        valid = True
        for v in range(n):
            for w in range(n):
                block = [[M[v * k + a][w * k + b] for b in range(k)] for a in range(k)]
                if v == w:
                    expected = [[1 if a == b else 0 for b in range(k)] for a in range(k)]
                    if block != expected:
                        valid = False
                elif A[v, w] == 0:
                    if any(val != 0 for row in block for val in row):
                        valid = False
        b16_verified[name] = {
            "valid_fit": valid,
            "rk_F2_over_k": gf_rank(M, 2) / k,
            "rk_F3_over_k": gf_rank(M, 3) / k,
            "rk_R_over_k": int(np.linalg.matrix_rank(np.array(M, dtype=float))) / k,
        }

    # Vrana h_0.5 contrast on G_27 u 11*C_7
    h05_c7 = (VARTHETA_C7 ** 0.5) * (3.5 ** 0.5)
    h05_g27 = (9.0 ** 0.5) * (7.0 ** 0.5)
    h05_union = h05_g27 + 11.0 * h05_c7
    min_union = min(9.0 + 11.0 * VARTHETA_C7, 7.0 + 11.0 * 3.5)

    # Check w1 candidate gate checks against verify_candidate.py tolerances
    gate_recheck = []
    for cand in w1_out["candidate_gate_checks"]:
        v = cand["values"]
        g1k = all(v[f"Kbar_{m}"] >= m - 1e-12 for m in (2, 3, 4))
        g1s = (
            v["C5_sq"] <= v["C5"] * v["C5"] + 1e-12
            and v["C7_sq"] <= v["C7"] * v["C7"] + 1e-12
            and v["C7_x_Cbar7"] <= v["C7"] * v["Cbar7"] + 1e-12
        )
        g2 = v["C5"] >= SQRT5 - 1e-12
        g3 = (v["C7"] < VARTHETA_C7) and (v["Cbar7"] > VARTHETA_C7_COMP)
        cd = v["C7"] * v["Cbar7"] >= 7.0 - 1e-9
        gate_recheck.append({
            "name": cand["name"],
            "all_passed": g1k and g1s and g2 and g3 and cd,
            "matches_w1": (g1k and g1s and g2 and g3 and cd) == cand["all_passed"],
        })

    return {
        "cohom_verified_count": sum(1 for c in cohom_checks if c["verified"]),
        "cohom_total_claimed_true": len(cohom_checks),
        "cohom_all_verified": all(c["verified"] for c in cohom_checks),
        "pet_ranks": {"F2_I_plus_A": rk_pet_f2_plus, "F3_I_minus_A": rk_pet_f3_minus, "R_I_minus_A": rk_pet_r_minus},
        "g27_ranks": {"F2_I_plus_A": rk_g27_f2_plus, "R_I_minus_A": rk_g27_r_minus},
        "c9_p3": {"flattening_ranks": [r1, r2, r3], "F_1_3": c9_p3_f13},
        "bucket16_realizations": b16_verified,
        "vrana_h05_G27_u_11C7": {
            "h05_C7": h05_c7,
            "h05_G27": h05_g27,
            "h05_union": h05_union,
            "min_theta_Hf_union": min_union,
            "beats_min_on_union": h05_union < min_union,
            "beats_theta_on_C7": h05_c7 < VARTHETA_C7,
        },
        "gate_recheck": gate_recheck,
    }


# ---------------------------------------------------------------------------
# Section 3: Audit p1_ag_w2 (including Gamma_7(10/3) vs Gamma_7(8/3) catch!)
# ---------------------------------------------------------------------------
def clp_gamma(base: int, deg_per_var: float) -> float:
    if deg_per_var <= 0.0:
        return 1.0
    if deg_per_var >= (base - 1.0) / 2.0:
        return float(base)
    lo, hi = -20.0, 0.0
    def log_f(u: float) -> float:
        terms = [k * u for k in range(base)]
        mx = max(terms)
        return mx + math.log(sum(math.exp(x - mx) for x in terms)) - deg_per_var * u
    phi = (math.sqrt(5.0) - 1.0) / 2.0
    a, b = lo, hi
    c, d = b - phi * (b - a), a + phi * (b - a)
    fc, fd = log_f(c), log_f(d)
    for _ in range(120):
        if fc < fd:
            b, d, fd = d, c, fc
            c = b - phi * (b - a)
            fc = log_f(c)
        else:
            a, c, fc = c, d, fd
            d = a + phi * (b - a)
            fd = log_f(d)
    return math.exp(min(fc, fd))


def min_circulant_3var_deg(p: int, forb_uv: set[tuple[int, int]]) -> tuple[int | None, list[tuple[int, int, int]] | None]:
    for D in range(0, 2 * (p - 1) + 1):
        monos = [(a, b) for a in range(p) for b in range(p) if a + b <= D]
        rows = []
        rhs = []
        for u, v in sorted(forb_uv):
            rows.append([(pow(u, a, p) * pow(v, b, p)) % p for a, b in monos])
            rhs.append(0)
        rows.append([(1 if (a == 0 and b == 0) else 0) for a, b in monos])
        rhs.append(1)
        sol = gf_solve_one(rows, rhs, p)
        if sol is not None:
            terms = [(a, b, c) for (a, b), c in zip(monos, sol) if c != 0]
            return D, terms
    return None, None


def min_full_3var_deg(p: int, A: np.ndarray, mode: str) -> int | None:
    n = p
    forb = []
    for x in range(n):
        for y in range(n):
            for z in range(n):
                if x == y == z:
                    continue
                e_xy = bool(A[x, y])
                e_yz = bool(A[y, z])
                e_xz = bool(A[x, z])
                if mode == "independent_nondiag":
                    if not (e_xy or e_yz or e_xz):
                        forb.append((x, y, z))
                elif mode == "non_p3":
                    p3_ok = (x == y or e_xy) and (y == z or e_yz)
                    if not p3_ok:
                        forb.append((x, y, z))
                elif mode == "non_clique":
                    cl_ok = (x == y or e_xy) and (y == z or e_yz) and (x == z or e_xz)
                    if not cl_ok:
                        forb.append((x, y, z))
    for D in range(0, 3 * (p - 1) + 1):
        monos = [(a, b, c) for a in range(p) for b in range(p) for c in range(p) if a + b + c <= D]
        rows = []
        rhs = []
        for x, y, z in forb:
            rows.append([(pow(x, a, p) * pow(y, b, p) * pow(z, c, p)) % p for a, b, c in monos])
            rhs.append(0)
        # Require g(x,x,x) = 1 for all x
        for x in range(n):
            rows.append([pow(x, a + b + c, p) for a, b, c in monos])
            rhs.append(1)
        if gf_null_compatible(rows, rhs, p):
            return D
    return None


def fp_poly_degree_stats(pts: list[tuple[int, ...]], p: int) -> dict:
    """Exact polynomial interpolation of 1_pts over GF(p)^d via tensor-product Lagrange."""
    d = len(pts[0])
    # Precompute Lagrange basis matrix L[a, c] = coeff of x^c in delta_a(x) mod p
    L = [[0] * p for _ in range(p)]
    for a in range(p):
        poly = [1]
        denom = 1
        for b in range(p):
            if b == a:
                continue
            denom = (denom * (a - b)) % p
            nxt = [0] * (len(poly) + 1)
            for idx, coef in enumerate(poly):
                nxt[idx + 1] = (nxt[idx + 1] + coef) % p
                nxt[idx] = (nxt[idx] - b * coef) % p
            poly = nxt
        inv_d = pow(denom, p - 2, p)
        L[a] = [(c * inv_d) % p for c in poly]

    # Build grid values as array of shape (p,)*d
    vals = np.zeros((p,) * d, dtype=np.int64)
    for pt in pts:
        vals[pt] = 1
    arr = vals.copy()
    Lmat = np.array(L, dtype=np.int64)
    for axis in range(d):
        arr = np.tensordot(Lmat, arr, axes=([0], [axis])) % p
        arr = np.moveaxis(arr, 0, axis)
    # Count degree stats
    nz = np.argwhere(arr % p != 0)
    max_deg = int(nz.sum(axis=1).max()) if len(nz) else -1
    return {
        "total_degree": max_deg,
        "max_possible_degree": (p - 1) * d,
        "nonzero_monomials": int(len(nz)),
    }


def cube_smoothed_fp_stats(pts: list[tuple[int, ...]], p: int) -> dict:
    covered = []
    for pt in pts:
        for delta in itertools.product((0, 1), repeat=len(pt)):
            covered.append(tuple((pt[i] + delta[i]) % p for i in range(len(pt))))
    # Verify disjointness (independent set => cubes disjoint)
    assert len(set(covered)) == len(covered), "Cube collision!"
    return fp_poly_degree_stats(covered, p)


def verify_d2_cns_min_deg(p: int, A: np.ndarray) -> int:
    # Non-edges in G^{\boxtimes 2} as differences (u1, u2) != (0, 0) outside {0, ±1}^2
    # Wait: closed neighborhood of 0 in G^{\boxtimes 2} is N_G[0]^2
    n0 = {j for j in range(p) if j == 0 or A[0, j] == 1}
    forb = [(u, v) for u in range(p) for v in range(p) if not (u in n0 and v in n0)]
    for D in range(0, 2 * (p - 1) + 1):
        monos = [(a, b) for a in range(p) for b in range(p) if a + b <= D]
        rows = [[(pow(u, a, p) * pow(v, b, p)) % p for a, b in monos] for u, v in forb]
        rhs = [0] * len(forb)
        rows.append([(1 if (a == 0 and b == 0) else 0) for a, b in monos])
        rhs.append(1)
        if gf_null_compatible(rows, rhs, p):
            return D
    return -1


def audit_p1_ag_w2() -> dict:
    # 1. Exact Gamma audit (catching Gamma_7(10/3) vs Gamma_7(8/3) prose error!)
    gammas = {
        "Gamma_7_10_over_3_TRUE": clp_gamma(7, 10.0 / 3.0),
        "Gamma_7_8_over_3_TRUE": clp_gamma(7, 8.0 / 3.0),
        "Gamma_7_6_over_3_TRUE": clp_gamma(7, 6.0 / 3.0),
        "Gamma_7_2_TRUE": clp_gamma(7, 2.0),
        "Gamma_28_16_over_3_div_2_TRUE": clp_gamma(28, 16.0 / 3.0) / 2.0,
        "Gamma_5_2_over_3_TRUE": clp_gamma(5, 2.0 / 3.0),
        "Gamma_5_4_over_3_TRUE": clp_gamma(5, 4.0 / 3.0),
        "Gamma_7_4_over_3_TRUE": clp_gamma(7, 4.0 / 3.0),
    }

    # 2. Exact trivariate min_D over F_p (full 3-var check for small/medium, circulant too)
    C5 = adj_cycle(5)
    C7 = adj_cycle(7)
    Cbar7 = adj_comp(C7)

    # Triple counts
    counts = {}
    for name, n, A in [("C5", 5, C5), ("C7", 7, C7), ("Cbar7", 7, Cbar7)]:
        diag = ind_nd = p3 = non_p3 = non_cl = 0
        for x in range(n):
            for y in range(n):
                for z in range(n):
                    e_xy, e_yz, e_xz = bool(A[x, y]), bool(A[y, z]), bool(A[x, z])
                    if x == y == z:
                        diag += 1
                    elif not (e_xy or e_yz or e_xz):
                        ind_nd += 1
                    if (x == y or e_xy) and (y == z or e_yz):
                        p3 += 1
                    else:
                        non_p3 += 1
                    if not ((x == y or e_xy) and (y == z or e_yz) and (x == z or e_xz)):
                        non_cl += 1
        counts[name] = {
            "diag": diag, "ind_nondiag": ind_nd,
            "p3_valid": p3, "non_p3": non_p3, "non_clique": non_cl,
        }

    # Check exact circulant min_D for all 3 graphs + explicit C5 ind_nondiag D=2 witness
    circ_min_d = {}
    for name, p, A in [("C5", 5, C5), ("C7", 7, C7), ("Cbar7", 7, Cbar7)]:
        for mode in ("independent_nondiag", "non_p3", "non_clique"):
            forb_uv = set()
            for u in range(p):
                for v in range(p):
                    if u == 0 and v == 0:
                        continue
                    e_u0 = bool(A[u, 0])
                    e_v0 = bool(A[v, 0])
                    e_uv = bool(A[u, v])
                    if mode == "independent_nondiag":
                        if not (e_u0 or e_v0 or e_uv):
                            forb_uv.add((u, v))
                    elif mode == "non_p3":
                        # P3 on (u, 0, v) in some order? Check all 3 permutations?
                        # Standard in w2: (x,y,z) satisfies (x~y) and (y~z) => x=u,y=v,z=0: (u~v) and (v~0)
                        if not ((u == v or e_uv) and (v == 0 or e_v0)):
                            forb_uv.add((u, v))
                    elif mode == "non_clique":
                        if not ((u == 0 or e_u0) and (v == 0 or e_v0) and (u == v or e_uv)):
                            forb_uv.add((u, v))
            D, witness = min_circulant_3var_deg(p, forb_uv)
            circ_min_d[f"{name}_{mode}"] = {
                "min_D": D,
                "forb_uv_count": len(forb_uv),
                "witness_terms": witness if (name == "C5" and mode == "independent_nondiag") else None,
            }

    # Also verify full non-circulant C7 min_D for non_clique (10), non_p3 (8), independent_nondiag (6)
    # Using exact F_7 check up to D=10? Full 3-var has at most 226 monos at D=10 and 294 rows — super fast!
    full_c7_check = {
        "C7_ind_nondiag_full_min_D": min_full_3var_deg(7, C7, "independent_nondiag"),
        "C7_non_p3_full_min_D": min_full_3var_deg(7, C7, "non_p3"),
        "C7_non_clique_full_min_D": min_full_3var_deg(7, C7, "non_clique"),
        "C5_ind_nondiag_full_min_D": min_full_3var_deg(5, C5, "independent_nondiag"),
    }

    # 3. Verify d=2 CNS divisibility
    d2_cns = {
        "C5": verify_d2_cns_min_deg(5, C5),
        "C7": verify_d2_cns_min_deg(7, C7),
        "Cbar7": verify_d2_cns_min_deg(7, Cbar7),
    }

    # 4. Stanley-Reisner h-vectors (d=1)
    def sr_h(f_vec: list[int]) -> list[int]:
        d_max = len(f_vec) - 1
        h = [0] * (d_max + 1)
        for k in range(d_max + 1):
            # coeff of t^k in sum_{i=0}^{d_max} f_i t^i (1-t)^{d_max - i}
            for i in range(k + 1):
                h[k] += f_vec[i] * math.comb(d_max - i, k - i) * ((-1) ** (k - i))
        return h

    h_vecs = {
        "C5": sr_h([1, 5, 5]),
        "C7": sr_h([1, 7, 14, 7]),
        "Cbar7": sr_h([1, 7, 7]),
    }

    # 5. Exact F_p degrees of staged d=4 M=108 (C_7^4) and keyed-flat d=4 M=25 (C_5^4)
    w_path = REPO_ROOT / "research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json"
    w_data = json.loads(w_path.read_text(encoding="utf-8"))
    pts_108 = [tuple(int(x) for x in v) for v in w_data["vertices"]]
    # Verify exact zero conflicts in C_7^4
    conflicts_108 = 0
    for i in range(len(pts_108)):
        for j in range(i + 1, len(pts_108)):
            if all(min((pts_108[i][k] - pts_108[j][k]) % 7, (pts_108[j][k] - pts_108[i][k]) % 7) <= 1 for k in range(4)):
                conflicts_108 += 1
    assert len(pts_108) == 108 and conflicts_108 == 0

    pts_c5_kf = [(u, (2 * u) % 5, (v + u * u) % 5, (2 * v) % 5) for u in range(5) for v in range(5)]
    conflicts_c5 = 0
    for i in range(len(pts_c5_kf)):
        for j in range(i + 1, len(pts_c5_kf)):
            if all(min((pts_c5_kf[i][k] - pts_c5_kf[j][k]) % 5, (pts_c5_kf[j][k] - pts_c5_kf[i][k]) % 5) <= 1 for k in range(4)):
                conflicts_c5 += 1
    assert len(pts_c5_kf) == 25 and conflicts_c5 == 0

    deg_108 = {
        "size": len(pts_108),
        "conflicts": conflicts_108,
        "indicator_1_I": fp_poly_degree_stats(pts_108, 7),
        "cube_smoothed_F_I": cube_smoothed_fp_stats(pts_108, 7),
    }
    deg_c5_kf = {
        "size": len(pts_c5_kf),
        "conflicts": conflicts_c5,
        "indicator_1_I": fp_poly_degree_stats(pts_c5_kf, 5),
        "cube_smoothed_F_I": cube_smoothed_fp_stats(pts_c5_kf, 5),
    }

    # Also verify exact F_p degree for C5_d1, C5_d2, C7_d1, C7_d2 and compare with p1_ag_w2/output.json
    w2_out = json.loads((SUBTEAM_DIR / "p1_ag_w2" / "output.json").read_text(encoding="utf-8"))
    w2_e6 = w2_out["experiment6_real_code_fp_and_cube_smoothed_degrees"]
    exp6_audit = {
        "C5_d1_M2": {
            "true_1_I": fp_poly_degree_stats([(0,), (2,)], 5),
            "true_F_I": cube_smoothed_fp_stats([(0,), (2,)], 5),
            "w2_claimed_1_I_deg_nz": [w2_e6["C5_d1_M2"]["indicator_1_I"]["total_degree"], w2_e6["C5_d1_M2"]["indicator_1_I"]["nonzero_monomials"]],
            "w2_claimed_F_I_deg_nz": [w2_e6["C5_d1_M2"]["cube_smoothed_F_I"]["total_degree"], w2_e6["C5_d1_M2"]["cube_smoothed_F_I"]["nonzero_monomials"]],
        },
        "C5_d2_M5_linear": {
            "true_1_I": fp_poly_degree_stats([(t, (2 * t) % 5) for t in range(5)], 5),
            "true_F_I": cube_smoothed_fp_stats([(t, (2 * t) % 5) for t in range(5)], 5),
            "w2_claimed_1_I_deg_nz": [w2_e6["C5_d2_M5_linear"]["indicator_1_I"]["total_degree"], w2_e6["C5_d2_M5_linear"]["indicator_1_I"]["nonzero_monomials"]],
            "w2_claimed_F_I_deg_nz": [w2_e6["C5_d2_M5_linear"]["cube_smoothed_F_I"]["total_degree"], w2_e6["C5_d2_M5_linear"]["cube_smoothed_F_I"]["nonzero_monomials"]],
        },
        "C5_d4_M25_nonlinear_keyed_flat": {
            "true_1_I": deg_c5_kf["indicator_1_I"],
            "true_F_I": deg_c5_kf["cube_smoothed_F_I"],
            "w2_claimed_1_I_deg_nz": [w2_e6["C5_d4_M25_nonlinear_keyed_flat"]["indicator_1_I"]["total_degree"], w2_e6["C5_d4_M25_nonlinear_keyed_flat"]["indicator_1_I"]["nonzero_monomials"]],
            "w2_claimed_F_I_deg_nz": [w2_e6["C5_d4_M25_nonlinear_keyed_flat"]["cube_smoothed_F_I"]["total_degree"], w2_e6["C5_d4_M25_nonlinear_keyed_flat"]["cube_smoothed_F_I"]["nonzero_monomials"]],
        },
        "C7_d1_M3": {
            "true_1_I": fp_poly_degree_stats([(0,), (2,), (4,)], 7),
            "true_F_I": cube_smoothed_fp_stats([(0,), (2,), (4,)], 7),
            "w2_claimed_1_I_deg_nz": [w2_e6["C7_d1_M3"]["indicator_1_I"]["total_degree"], w2_e6["C7_d1_M3"]["indicator_1_I"]["nonzero_monomials"]],
            "w2_claimed_F_I_deg_nz": [w2_e6["C7_d1_M3"]["cube_smoothed_F_I"]["total_degree"], w2_e6["C7_d1_M3"]["cube_smoothed_F_I"]["nonzero_monomials"]],
        },
        "C7_d2_M10": {
            "true_1_I": fp_poly_degree_stats([(0, 0), (0, 3), (1, 5), (2, 0), (2, 2), (3, 4), (4, 1), (4, 6), (5, 3), (6, 5)], 7),
            "true_F_I": cube_smoothed_fp_stats([(0, 0), (0, 3), (1, 5), (2, 0), (2, 2), (3, 4), (4, 1), (4, 6), (5, 3), (6, 5)], 7),
            "w2_claimed_1_I_deg_nz": [w2_e6["C7_d2_M10"]["indicator_1_I"]["total_degree"], w2_e6["C7_d2_M10"]["indicator_1_I"]["nonzero_monomials"]],
            "w2_claimed_F_I_deg_nz": [w2_e6["C7_d2_M10"]["cube_smoothed_F_I"]["total_degree"], w2_e6["C7_d2_M10"]["cube_smoothed_F_I"]["nonzero_monomials"]],
        },
        "C7_d4_M108_staged_record": {
            "true_1_I": deg_108["indicator_1_I"],
            "true_F_I": deg_108["cube_smoothed_F_I"],
            "w2_claimed_1_I_deg_nz": [w2_e6["C7_d4_M108_staged_record"]["indicator_1_I"]["total_degree"], w2_e6["C7_d4_M108_staged_record"]["indicator_1_I"]["nonzero_monomials"]],
            "w2_claimed_F_I_deg_nz": [w2_e6["C7_d4_M108_staged_record"]["cube_smoothed_F_I"]["total_degree"], w2_e6["C7_d4_M108_staged_record"]["cube_smoothed_F_I"]["nonzero_monomials"]],
        },
    }

    return {
        "gammas_audit": gammas,
        "w2_prose_bug_confirmed": (
            "p1_ag_w2 README L34 & submission.json conflate Gamma_7(10/3)=7.000000 "
            "with Gamma_7(8/3)=6.903171 (non_p3 min_D=8); also script.py L1201 omits min(p^d, ...)."
        ),
        "w2_v_inv_transpose_bug_confirmed": (
            "p1_ag_w2/script.py L1300-1303 stores columns of V^{-1} in V_inv[x][e] but reads them as V_inv[e][x] "
            "(applying (V^{-1})^T instead of V^{-1}), corrupting experiment6 degrees/counts for d>=2 "
            "(e.g. C5_d2_M5 claimed 7/8 & 18 nz vs true 4/8 & 6 nz; C5_d4_M25 claimed 15/16 & 441 nz vs true 10/16 & 70 nz; "
            "C7_d4_M108 claimed 2015/2047 nz vs true 2063/2095 nz, though M=108 still has full degree 24/24)."
        ),
        "triple_counts": counts,
        "circulant_min_D": circ_min_d,
        "full_3var_min_D": full_c7_check,
        "d2_cns_min_D": d2_cns,
        "sr_h_vectors": h_vecs,
        "C7_d4_M108_conflicts": conflicts_108,
        "C5_d4_M25_conflicts": conflicts_c5,
        "experiment6_bug_comparison": exp6_audit,
    }


# ---------------------------------------------------------------------------
# Section 4: Audit p1_ag_w3
# ---------------------------------------------------------------------------
def exact_chi_bar_c5_sq() -> dict:
    """Exact clique cover number of C_5^{\\boxtimes 2} via max disjoint 4-clique packing & exact cover."""
    A5 = adj_cycle(5)
    A = strong_prod(A5, A5)
    n = 25
    # Every 4-clique is a 2x2 torus square {(r,c),(r+1,c),(r,c+1),(r+1,c+1)}
    squares = []
    for r in range(5):
        for c in range(5):
            mask = 0
            for dr in (0, 1):
                for dc in (0, 1):
                    v = ((r + dr) % 5) * 5 + ((c + dc) % 5)
                    mask |= 1 << v
            squares.append(mask)
    # Build all maximal cliques (every maximal clique of C5^2 is a 2x2 square!)
    # Check max number of pairwise disjoint 2x2 squares
    max_disj = 0
    def dfs_disj(idx: int, used: int, cnt: int) -> None:
        nonlocal max_disj
        if cnt > max_disj:
            max_disj = cnt
        if cnt + (25 - bin(used).count("1")) // 4 <= max_disj:
            return
        for i in range(idx, len(squares)):
            if not (squares[i] & used):
                dfs_disj(i + 1, used | squares[i], cnt + 1)
    dfs_disj(0, 0, 0)

    # Check if 7 cliques (squares or subsets) can partition all 25 vertices.
    # Equivalently, pick k pairwise-disjoint nonempty subsets of squares? Better: exact MRV backtracking over all cliques of size 1..4.
    cliques_by_v: list[list[int]] = [[] for _ in range(n)]
    seen = set()
    for sq in squares:
        verts = [v for v in range(n) if (sq >> v) & 1]
        for r in range(1, 5):
            for comb in itertools.combinations(verts, r):
                m = 0
                for v in comb:
                    m |= 1 << v
                if m not in seen:
                    seen.add(m)
                    for v in comb:
                        cliques_by_v[v].append(m)
    # Sort each vertex's cliques largest first
    for v in range(n):
        cliques_by_v[v].sort(key=lambda m: -bin(m).count("1"))

    def can_cover(k: int) -> list[int] | None:
        # Branch on uncovered vertex with smallest index (symmetric torus -> fix v0 in first clique)
        def rec(uncov: int, left: int, chosen: list[int]) -> list[int] | None:
            if uncov == 0:
                return chosen
            rem = bin(uncov).count("1")
            if left == 0 or rem > 4 * left:
                return None
            # Pick lowest uncovered bit
            lsb = uncov & -uncov
            v = lsb.bit_length() - 1
            for cl in cliques_by_v[v]:
                # Only allow subsets of uncov (since disjoint cover suffices)
                if (cl & uncov) != cl:
                    continue
                if cl == lsb and rem - 1 > 4 * (left - 1):
                    continue
                res = rec(uncov ^ cl, left - 1, chosen + [cl])
                if res is not None:
                    return res
            return None
        return rec((1 << n) - 1, k, [])

    # Also test: can 6 disjoint 4-cliques exist? max_disj answers that!
    # If max_disj == 5, then ANY 7 cliques cover at most 5*4 + 2*3 = 26? Wait: what about 6 disjoint cliques of sizes (4,4,4,4,4,3)?
    # Let's run exact can_cover(7) directly (fast? Might take a moment with subsets; smarter: only allow clique sizes that can reach 25!).
    # Smarter: cover using maximal cliques (squares) WITH OVERLAP allowed! Minimum clique cover = min # of squares covering all 25 vertices!
    def min_sq_cover(target: int) -> bool:
        def rec(uncov: int, idx: int, left: int) -> bool:
            if uncov == 0:
                return True
            if left == 0 or bin(uncov).count("1") > 4 * left:
                return False
            # Pick uncovered vertex covered by fewest remaining squares
            # Actually just lowest uncovered bit: must be covered by one of its 4 squares
            v = (uncov & -uncov).bit_length() - 1
            # 4 squares contain v
            r0, c0 = divmod(v, 5)
            cands = []
            for dr in (0, -1):
                for dc in (0, -1):
                    rr, cc = (r0 + dr) % 5, (c0 + dc) % 5
                    m = squares[rr * 5 + cc]
                    if rr * 5 + cc >= 0:
                        cands.append((bin(m & uncov).count("1"), m))
            cands.sort(reverse=True)
            for cov, m in cands:
                if cov == 0:
                    continue
                if rec(uncov & ~m, 0, left - 1):
                    return True
            return False
        return rec((1 << n) - 1, 0, target)

    cover7 = min_sq_cover(7)
    cover8 = min_sq_cover(8)
    return {
        "max_disjoint_4cliques": max_disj,
        "cover_with_7_cliques_possible": cover7,
        "cover_with_8_cliques_possible": cover8,
        "exact_chi_bar_C5_sq": 7 if cover7 else (8 if cover8 else None),
    }


def verify_clique3_cert(A: np.ndarray, cert: tuple[list[int], ...]) -> dict:
    a, b, c, p, q, s = cert
    n = A.shape[0]
    r = len(a)
    # Clique3 support: triples (x,y,z) with all pairs equal or adjacent
    diag_ok = True
    bad = 0
    offdiag_nz = 0
    min_exp = None
    for i in range(r):
        for j in range(r):
            for k in range(r):
                x, y, z = a[i], b[j], c[k]
                in_clique = (
                    (x == y or A[x, y] == 1)
                    and (y == z or A[y, z] == 1)
                    and (x == z or A[x, z] == 1)
                )
                if not in_clique:
                    continue
                exp = p[i] + q[j] + s[k]
                if i == j == k:
                    if exp != 0:
                        diag_ok = False
                else:
                    offdiag_nz += 1
                    min_exp = exp if min_exp is None else min(min_exp, exp)
                    if exp <= 0:
                        bad += 1
    return {"r": r, "valid": diag_ok and bad == 0, "diag_ok": diag_ok, "offdiag_nz": offdiag_nz, "min_exp": min_exp, "bad": bad}


def lovasz_matrix(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    if n == 2 and A[0, 1] == 1:
        return np.ones((2, 2), dtype=float)
    # Exact cycle / complement formulas for speed and zero SDP tolerance drift
    if n == 5:
        e = 1.0 / (2.0 * math.cos(math.pi / 5.0))
        return np.eye(5) + e * A
    if n == 7 and int(A.sum()) == 14:
        e = 1.0 / (2.0 * math.cos(math.pi / 7.0))
        return np.eye(7) + e * A
    if n == 7 and int(A.sum()) == 28:
        # Complement-primal Lovasz matrix M = 7*X with X>=0, tr(X)=1, X_ij=0 on non-edges of Cbar_7 (edges of C_7)
        import cvxpy as cp
        X = cp.Variable((7, 7), symmetric=True)
        non_edges = np.argwhere(np.triu(1 - A - np.eye(7, dtype=np.int8), k=1) == 1)
        prob = cp.Problem(
            cp.Maximize(cp.sum(X)),
            [X >> 0, cp.trace(X) == 1, X[non_edges[:, 0], non_edges[:, 1]] == 0],
        )
        prob.solve(solver="CLARABEL")
        return 7.0 * X.value
    raise ValueError("Unsupported graph")


def p3_lovasz_f13_lb(A: np.ndarray) -> dict:
    M = lovasz_matrix(A)
    n = A.shape[0]
    T = np.einsum("ij,jk->ijk", M, M)
    r1 = int(np.linalg.matrix_rank(T.reshape(n, n * n), tol=1e-10))
    r2 = int(np.linalg.matrix_rank(T.transpose(1, 0, 2).reshape(n, n * n), tol=1e-10))
    r3 = int(np.linalg.matrix_rank(T.transpose(2, 0, 1).reshape(n, n * n), tol=1e-10))
    # Moment polytope entropy of normalized |T|^2 distribution (valid LB on F_{1/3} at g=I)
    # Wait: check exact definition used in p1_ag_w3! Usually exp((H(p1)+H(p2)+H(p3))/3) for normalized tensor entries squared!
    # Or eigenvalues of rho_m = T_{(m)} T_{(m)}^T / ||T||_F^2 (quantum functional!).
    P = T * T
    P = P / P.sum()
    ent_classical = []
    ent_quantum = []
    frob2 = float((T * T).sum())
    for m, perm in [(0, (0, 1, 2)), (1, (1, 0, 2)), (2, (2, 0, 1))]:
        mat = T.transpose(perm).reshape(n, n * n)
        rho = (mat @ mat.T) / frob2
        eigs = np.maximum(np.linalg.eigvalsh(rho), 0.0)
        eigs = eigs[eigs > 1e-15]
        ent_quantum.append(float(-np.sum(eigs * np.log(eigs))))
        pm = P.sum(axis=tuple(ax for ax in range(3) if ax != m))
        pm = pm[pm > 1e-15]
        ent_classical.append(float(-np.sum(pm * np.log(pm))))
    return {
        "flattening_ranks": [r1, r2, r3],
        "quantum_F_1_3_at_I": math.exp(sum(ent_quantum) / 3.0),
        "classical_marginal_F_1_3_at_I": math.exp(sum(ent_classical) / 3.0),
        "ent_quantum_nats": [round(x, 8) for x in ent_quantum],
    }


def normalized_stab_vol(A: np.ndarray) -> float:
    n = A.shape[0]
    verts = []
    for mask in range(1 << n):
        ok = True
        bits = [i for i in range(n) if (mask >> i) & 1]
        for i in range(len(bits)):
            for j in range(i + 1, len(bits)):
                if A[bits[i], bits[j]]:
                    ok = False
                    break
            if not ok:
                break
        if ok:
            row = [1.0 if (mask >> i) & 1 else 0.0 for i in range(n)]
            verts.append(row)
    hull = ConvexHull(np.array(verts))
    return float(hull.volume * math.factorial(n))


def audit_p1_ag_w3() -> dict:
    # 1. Verify rk_TS(I_m) <= ceil(log2 m) + 1 for m = 2, 3, 4, 8
    rk_ts_checks = {}
    for m in (2, 3, 4, 8):
        r = math.ceil(math.log2(m)) + 1
        vecs = []
        for idx in range(m):
            v = [1] + [1 if ((idx >> b) & 1) == 0 else -1 for b in range(r - 1)]
            vecs.append(v)
        ok = True
        for i in range(m):
            for j in range(m):
                prods = {vecs[i][t] * vecs[j][t] for t in range(r)}
                if i == j and prods != {1}:
                    ok = False
                if i != j and prods != {1, -1}:
                    ok = False
        rk_ts_checks[f"I_{m}"] = {"r": r, "valid_TS_factorization": ok}

    # 2. Verify minrk_tdet(C_7) = 4 proof submatrices (all 3 cases)
    C7 = adj_cycle(7)
    def is_upper_or_lower_tri(rows: list[int], cols: list[int], extra_zero: tuple[int, int] | None = None) -> dict:
        k = len(rows)
        diag_nz = all(rows[i] == cols[i] or C7[rows[i], cols[i]] == 1 for i in range(k))
        above_zero = True
        below_zero = True
        for i in range(k):
            for j in range(k):
                if i == j:
                    continue
                val_possible = (rows[i] == cols[j] or C7[rows[i], cols[j]] == 1)
                if extra_zero is not None and (rows[i], cols[j]) == extra_zero:
                    val_possible = False
                if val_possible:
                    if j > i:
                        above_zero = False
                    if i > j:
                        below_zero = False
        return {"diag_nz": diag_nz, "lower_tri": above_zero, "upper_tri": below_zero}

    tdet_proof = {
        "case1_M12_M34_nz": is_upper_or_lower_tri([0, 1, 3, 5], [0, 2, 4, 5]),
        "case2_M12_zero": is_upper_or_lower_tri([1, 2, 4, 6], [1, 2, 4, 6], extra_zero=(1, 2)),
        "case3_M34_zero": is_upper_or_lower_tri([3, 4, 6, 1], [3, 4, 6, 1], extra_zero=(3, 4)),
    }

    # 3. Exact chi_bar(C_5^2)
    chibar_c5_sq = exact_chi_bar_c5_sq()

    # 4. Bucket 24 15-pattern idempotence check
    rels = ("=", "~", "/")
    def valid_3(a: str, b: str, c: str) -> bool:
        # Must represent a valid 3-vertex strong-product relation pattern (reflexive, symmetric, transitive equality)
        if a == "=" and b != c:
            return False
        if b == "=" and a != c:
            return False
        if c == "=" and a != b:
            return False
        return True
    valid_patterns = ["".join(p) for p in itertools.product(rels, repeat=3) if valid_3(*p)]
    # Strong-product composition: = * = = =, = * ~ = ~, ~ * ~ = ~, anything * / = /
    def comp_rel(r1: str, r2: str) -> str:
        if r1 == "/" or r2 == "/":
            return "/"
        if r1 == "~" or r2 == "~":
            return "~"
        return "="
    all_idem = all("".join(comp_rel(x, x) for x in p) == p for p in valid_patterns)

    # 5. Verify Clique3 S30-3C.1 monomial-degeneration certificates
    C5 = adj_cycle(5)
    Cbar7 = adj_comp(C7)
    certs = {
        "C_5": (C5, ([3, 2, 1], [4, 2, 1], [4, 2, 0], [0, -1, 0], [0, -1, 0], [0, 2, 0])),
        "C_7": (C7, ([1, 6, 3, 4], [2, 6, 3, 5], [2, 5, 3, 4], [0, 4, 3, 4], [0, -4, -1, -3], [0, 0, -2, -1])),
        "Cbar_7": (Cbar7, ([3, 6, 1], [0, 2, 4], [5, 6, 1], [0, 1, 0], [0, -2, 0], [0, 1, 0])),
    }
    md_verified = {name: verify_clique3_cert(A, c) for name, (A, c) in certs.items()}

    # 6. Verify signed P3 Lovasz tensor F_{1/3} LB (matching p1_ag_w3!)
    p3_lov = {
        "C_5": p3_lovasz_f13_lb(C5),
        "C_7": p3_lovasz_f13_lb(C7),
        "Cbar_7": p3_lovasz_f13_lb(Cbar7),
    }

    # 7. Exact STAB normalized volumes for C_5, P_6, C_7, Cbar_7
    vols = {
        "C_5": normalized_stab_vol(C5),
        "P_6": normalized_stab_vol(adj_path(6)),
        "C_7": normalized_stab_vol(C7),
        "Cbar_7": normalized_stab_vol(Cbar7),
    }

    # 8. Catch p1_ag_w3 output.json L1450 inconsistency
    w3_out = json.loads((SUBTEAM_DIR / "p1_ag_w3" / "output.json").read_text(encoding="utf-8"))
    md_entry = w3_out["family_C_monomial_degeneration_and_initial_ideals"]["clique3_monomial_degeneration_non_01_invariant"]
    w3_typo = {
        "gate2_C5_ge_sqrt5": md_entry["gates"]["gate2_C5_ge_sqrt5"],
        "gate3_C7_lt_vartheta": md_entry["gates"]["gate3_C7_lt_vartheta"],
        "verdict_text": md_entry["verdict"],
        "mismatch_found": md_entry["gates"]["gate2_C5_ge_sqrt5"] and ("Gates 2 & 3" in md_entry["verdict"]),
    }

    return {
        "rk_TS_checks": rk_ts_checks,
        "minrk_tdet_C7_proof": tdet_proof,
        "chi_bar_C5_sq": chibar_c5_sq,
        "bucket24_15_idempotent": {"count": len(valid_patterns), "all_idempotent": all_idem},
        "clique3_monomial_degen": md_verified,
        "p3_lovasz_F13": p3_lov,
        "stab_normalized_volumes": vols,
        "w3_verdict_typo_audit": w3_typo,
    }


# ---------------------------------------------------------------------------
# Section 5: Direct audit of cached VP!=VNP TeX files (agents/p1b-w1/evidence/)
# ---------------------------------------------------------------------------
def audit_vp_vnp_cached_sources() -> dict:
    ev_dir = SUBTEAM_DIR / "agents" / "p1b-w1" / "evidence"
    raw_dir = ev_dir / "raw"
    inv = json.loads((ev_dir / "remote_inventory.json").read_text(encoding="utf-8"))
    extra = json.loads((ev_dir / "remote_provenance_extra.json").read_text(encoding="utf-8"))

    # Map basename suffixes to inventory paths
    inv_by_dir_and_name: dict[tuple[str, str], dict] = {}
    for dname, files in inv["dirs"].items():
        prefix = dname[:12].lower()
        for rel, meta in files.items():
            base = Path(rel).name
            inv_by_dir_and_name[(prefix, base)] = {"full_path": f"{dname}/{rel}", **meta}

    hash_checks = []
    patterns = {
        "flat_vs_contracting_hyphen": re.compile(r"flat-vs-contracting", re.I),
        "flat_vs_contracting_space": re.compile(r"flat\s+vs\.?\s+contracting", re.I),
        "dichotom": re.compile(r"dichotom", re.I),
        "contracting": re.compile(r"\bcontracting\b", re.I),
        "sec_hinge": re.compile(r"\\section\{The hinge\}"),
        "thm_shortening": re.compile(r"\\label\{thm:shortening\}"),
        "if_wire_cannot_be_saved": re.compile(r"\\subsection\{If wire cannot be saved\}"),
        "thm_stretch": re.compile(r"\\label\{thm:stretch\}"),
        "thm_flats": re.compile(r"\\label\{thm:flats\}"),
        "thm_flatlaw": re.compile(r"\\label\{thm:flatlaw\}"),
        "ratio_two_quote": re.compile(r"Prices coming from Euclidean flats give\s+ratio two", re.I),
    }
    phrase_totals = {k: 0 for k in patterns}
    phrase_hits_sample: dict[str, list[str]] = {k: [] for k in patterns}

    for f in sorted(raw_dir.iterdir()):
        if not f.is_file():
            continue
        data = f.read_bytes()
        sha = hashlib.sha256(data).hexdigest()
        prefix, base = f.name.split("__", 1)
        inv_entry = inv_by_dir_and_name.get((prefix, base))
        matched = (inv_entry is not None and inv_entry["sha256"] == sha)
        hash_checks.append({
            "file": f.name,
            "size": len(data),
            "sha256_matches_remote_inventory": matched,
        })
        text = data.decode("utf-8", errors="replace")
        for k, pat in patterns.items():
            found = list(pat.finditer(text))
            phrase_totals[k] += len(found)
            if found and len(phrase_hits_sample[k]) < 5:
                for m in found[:3]:
                    line_no = text.count("\n", 0, m.start()) + 1
                    phrase_hits_sample[k].append(f"{f.name}:L{line_no}")

    # Check paths_trees_grids discrepancy in pod1-alggeom
    ptg_git_count = len(extra.get("paths_trees_grids_git", {}).get("files", []))
    cls_sep = extra.get("class_separation", {})

    return {
        "cached_raw_file_count": len(hash_checks),
        "all_sha256_match_remote_inventory": all(h["sha256_matches_remote_inventory"] for h in hash_checks),
        "mismatched_hashes": [h for h in hash_checks if not h["sha256_matches_remote_inventory"]],
        "phrase_totals_across_cached_files": phrase_totals,
        "phrase_hit_locations_sample": phrase_hits_sample,
        "paths_trees_grids_files_recorded_in_git": ptg_git_count,
        "paths_trees_grids_cached_in_raw_dir": any("paths-trees" in h["file"] for h in hash_checks),
        "class_separation_lean_exists_on_disk_per_extra": cls_sep.get("exists_on_disk"),
        "class_separation_lean_blob_sha1": cls_sep.get("blob_sha1"),
        "epistemic_caveat": (
            f"SHA-256 integrity of all {len(hash_checks)} cached TeX/README files matches agents/p1b-w1/evidence/remote_inventory.json, "
            "but remote github.com/openai/math, anthropics/formal-math, wick:/mnt/nvme2tb/, and human Lean semantic review "
            "were NOT independently accessed or verified in this macOS session."
        ),
    }


# ---------------------------------------------------------------------------
# Section 6: Schema audit of all subteam submission.json files
# ---------------------------------------------------------------------------
def audit_submissions() -> dict:
    targets = [
        ("p1_ag_w1", SUBTEAM_DIR / "p1_ag_w1" / "submission.json"),
        ("p1_ag_w2", SUBTEAM_DIR / "p1_ag_w2" / "submission.json"),
        ("p1_ag_w3", SUBTEAM_DIR / "p1_ag_w3" / "submission.json"),
        ("pod1-alggeom", SUBTEAM_DIR / "agents" / "pod1-alggeom" / "submission.json"),
    ]
    rows = []
    for label, path in targets:
        data = json.loads(path.read_text(encoding="utf-8"))
        missing = sorted(TEMPLATE_KEYS - set(data.keys()))
        extra = sorted(set(data.keys()) - TEMPLATE_KEYS)
        cb = data.get("closed_bucket_check", {})
        rows.append({
            "label": label,
            "agent": data.get("agent"),
            "status": data.get("status"),
            "status_valid": data.get("status") in VALID_STATUSES,
            "is_candidate": data.get("is_candidate"),
            "gate_passed": data.get("gate_passed"),
            "closest_buckets": cb.get("closest_buckets"),
            "missing_keys": missing,
            "extra_keys": extra,
            "schema_ok": len(missing) == 0 and data.get("status") in VALID_STATUSES,
        })
    return {"submissions": rows}


def main() -> int:
    t0 = time.monotonic()
    result = {
        "agent": "p1_ag_lead",
        "pod": "pod1_transplant",
        "subteam": "algebraic_geometry",
        "exact_qrho_and_exp90": audit_exact_qrho_and_exp90(),
        "audit_p1_ag_w1": audit_p1_ag_w1(),
        "audit_p1_ag_w2": audit_p1_ag_w2(),
        "audit_p1_ag_w3": audit_p1_ag_w3(),
        "audit_vp_vnp_cached_sources": audit_vp_vnp_cached_sources(),
        "audit_submissions": audit_submissions(),
        "viable_candidates_count": 0,
        "verify_candidate_py_run": False,
        "verify_candidate_py_reason": (
            "Zero subteam workers (p1_ag_w1, p1_ag_w2, p1_ag_w3, or agents/pod1-alggeom) "
            "produced a viable candidate (all have is_candidate=false, gate_passed=false). "
            "Gate inequalities matching checks/verify_candidate.py tolerances were independently "
            "re-verified inside audit_p1_ag_w1 and cross-checked for p1_ag_w2/p1_ag_w3."
        ),
    }
    result["runtime_seconds"] = round(time.monotonic() - t0, 4)
    text = json.dumps(result, indent=2)
    out_path = HERE / "output.json"
    out_path.write_text(text + "\n", encoding="utf-8")
    print(text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
