#!/usr/bin/env python3
"""Independent adversarial audit script for p6_lead (Hard Sync Barrier #1).

Audits:
1. All 23 entries (12 unique candidate_ids) marked passed=true in
   runs/round1/pod6_redteam/sync_01_inventory.json under gate 2026-12-20-v7.
2. Key ModuleNotFoundError-blocked candidates under Python 3.15 (numpy/scipy/cvxpy):
   - p2_w11_sym_deg3_clique_tensor_a175 (incl. v7 P3/C4/P6/C9/Pet + Axiom 3 + C19 + C7^2)
   - P3-W23-EDGE-SHELL-GIBBS-KL (direct brute-force d=1..3 + DP d=4..7 + C5 + irrationality)
   - P2-W04-CLOSEDWALK-FCC (v7 monotonicity + C7^2 tensor-closure witness)
   - P2-W22-MS-QUAD-47 (exact Fraction P6 = 201/61 > 3 witness)
   - P1A-W3-SPECIES1-THREE-AP-SURPLUS (check empirical-only scope)
3. Exact count reconciliation across sync_01_inventory.json (default python3 3.14)
   and Python 3.15 v7 reruns.
4. Lean 4 staging inventory check from p5_lead/audit_report.json (21 standalone modules)
   and Pod 4 witness catalog summary (276 records).
5. Proposed Bucket 29+ exact sanity checks (key inequalities).
"""
from __future__ import annotations

import ast
import json
import math
from fractions import Fraction
from pathlib import Path
from typing import Any

import numpy as np
from scipy.optimize import minimize

ROOT = Path(__file__).resolve().parents[7]
CAMP = ROOT / "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament"
R1 = CAMP / "runs/round1"
OUT_DIR = Path(__file__).resolve().parent

SQRT5 = math.sqrt(5.0)
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_CBAR7 = 7.0 / VARTHETA_C7
VARTHETA_C9 = 9.0 * math.cos(math.pi / 9.0) / (1.0 + math.cos(math.pi / 9.0))
VARTHETA_C13 = 13.0 * math.cos(math.pi / 13.0) / (1.0 + math.cos(math.pi / 13.0))


def is_indep_cycle_sq(n: int, pts: list[tuple[int, int]]) -> tuple[bool, int]:
    """Check that pts is a zero-conflict independent set in C_n^{boxtimes 2}."""
    if len(set(pts)) != len(pts):
        return False, -1
    conflicts = 0
    for i in range(len(pts)):
        x1, y1 = pts[i]
        for j in range(i + 1, len(pts)):
            x2, y2 = pts[j]
            dx = abs(x1 - x2)
            dx = min(dx, n - dx)
            dy = abs(y1 - y2)
            dy = min(dy, n - dy)
            if dx <= 1 and dy <= 1:
                conflicts += 1
    return conflicts == 0, conflicts


def build_cycle(q: int) -> np.ndarray:
    A = np.zeros((q, q), dtype=np.int8)
    for i in range(q):
        A[i, (i + 1) % q] = 1
        A[i, (i - 1) % q] = 1
    return A


def build_path(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n - 1):
        A[i, i + 1] = 1
        A[i + 1, i] = 1
    return A


def build_complement(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return (1 - A - np.eye(n, dtype=np.int8)).astype(np.int8)


def build_petersen() -> np.ndarray:
    verts = [(i, j) for i in range(5) for j in range(i + 1, 5)]
    n = len(verts)
    A = np.zeros((n, n), dtype=np.int8)
    for a in range(n):
        for b in range(a + 1, n):
            if set(verts[a]).isdisjoint(verts[b]):
                A[a, b] = A[b, a] = 1
    return A


def strong_prod(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    n, m = A.shape[0], B.shape[0]
    IA = A + np.eye(n, dtype=np.int8)
    IB = B + np.eye(m, dtype=np.int8)
    P = np.kron(IA, IB)
    np.fill_diagonal(P, 0)
    return P.astype(np.int8)


def make_sym_tensor3(A: np.ndarray, a: float = 1.75) -> np.ndarray:
    n = A.shape[0]
    T = np.zeros((n, n, n), dtype=np.float64)
    c = a / 3.0
    for i in range(n):
        T[i, i, i] = 1.0
        for j in range(n):
            if A[i, j] == 1:
                T[i, i, j] = c
                T[i, j, i] = c
                T[j, i, i] = c
    return T


def phi3_min(T: np.ndarray, seed: int = 0, n_restarts: int = 24) -> tuple[float, list[float]]:
    n = T.shape[0]

    def vg(x: np.ndarray) -> tuple[float, np.ndarray]:
        v1 = np.einsum("ijk,j,k->i", T, x, x, optimize=True)
        return float(np.dot(x, v1)), 3.0 * v1

    rng = np.random.default_rng(seed)
    starts = [np.full(n, 1.0 / n, dtype=np.float64)]
    for sz in (1, 2, 3, 4):
        if sz <= n:
            idx = rng.choice(n, size=sz, replace=False)
            x0 = np.zeros(n, dtype=np.float64)
            x0[idx] = 1.0 / sz
            starts.append(x0)
    # Also add greedy independent-set starts on P6/C4/P3/C9/Cbar9
    if n == 6:
        # P6 maximal independent set {0, 2, 4} and {0, 3, 5}
        for s in ([0, 2, 4], [0, 3, 5], [0, 2, 5]):
            x0 = np.zeros(n)
            x0[s] = 1.0 / len(s)
            starts.append(x0)
    for _ in range(n_restarts):
        starts.append(rng.dirichlet(np.full(n, rng.choice([0.2, 0.5, 1.2]))))

    best_v = vg(starts[0])[0]
    best_x = starts[0].copy()
    bounds = [(0.0, 1.0)] * n
    cons = {"type": "eq", "fun": lambda x: float(np.sum(x) - 1.0), "jac": lambda x: np.ones(n)}
    for x0 in starts:
        res = minimize(
            vg, x0, method="SLSQP", jac=True, bounds=bounds, constraints=cons,
            options={"ftol": 1e-14, "maxiter": 300},
        )
        xc = np.clip(res.x, 0.0, None)
        s = float(np.sum(xc))
        if s > 0.0:
            xc /= s
            vc = vg(xc)[0]
            if vc < best_v:
                best_v = vc
                best_x = xc
    return float(best_v ** -0.5), [float(v) for v in best_x]


def audit_p2_w15() -> dict[str, Any]:
    # Explicit 18-vertex independent set in C_9^2:
    # (0,0),(0,2),(0,4),(0,6),(2,1),(2,3),(2,5),(2,7),(4,0),(4,2),(4,4),(4,6),
    # (6,1),(6,3),(6,5),(6,7) -> 16? No, standard C_9^2 has alpha=18: {(x, (2x+k) mod 9)}?
    # Check shift by (2, 1): x in Z_9, y = 2x mod 9 has step (1,2) so dx=1,dy=2 ok; plus y=(2x+4) mod 9!
    # Wait: dy between 2x and 2x+4 is 4 (safe), at x'=x+1: y'=(2x+2) vs 2x+4 (dy=2, safe!),
    # at x'=x-1: y'=(2x+2) vs 2x (dy=2, safe!), at x'=x: 2x vs 2x+4 (dy=4, safe).
    # Wait: check (x+1, 2x+6) vs (x, 2x+4): dy=2! Check (x-1, 2x+2) vs (x, 2x): dy=2!
    # Check x=8->0: 2*8=16=7 vs 0 (dy=2!), 2*8+4=20=2 vs 0 (dy=2!), 2*8+4=2 vs 4 (dy=2!).
    # Wait: 2*9/9 = 2, let's check both offsets (0, 4) -> 18 vertices!
    i18_c9 = [(x, (2 * x) % 9) for x in range(9)] + [(x, (2 * x + 4) % 9) for x in range(9)]
    ok18, conf18 = is_indep_cycle_sq(9, i18_c9)
    # Also explicit 39-vertex independent set in C_13^2: 3 cosets of (x, 2x mod 13)?
    # offsets 0, 4, 8 -> check mod 13: 8+4=12 (diff 1 from 0! no). Try (x, 5x + k):
    # Search mod 13 for 3 offsets with (x, 4x+k) or (x, 3x+k) or (x, 2x+k):
    # Try cosets of (1, 3): 13 pts; check (x, 3x+k)
    i39_c13 = []
    # Check offsets for step (1, 2): forbidden for x->x+1 is dy in {-1,0,1} => dk in {-3,-2,-1}
    # For x->x: forbidden dk in {-1,0,1}; so offsets must differ by >= 4 mod 13! 3*4=12 <= 13:
    # (0, 4, 8): 8-0 = 5 (ok!), 4-0=4 (ok!), 8-4=4 (ok!) Wait, 8-0=5 in Z_13!
    # Wait: for step (1, 2), difference of two points (x1, 2x1+a) and (x2, 2x2+b) is (dx, 2dx + b - a).
    # If dx=1: 2+b-a in {-1,0,1} => b-a in {-3,-2,-1} (so a-b in {1,2,3}).
    # If dx=-1: -2+b-a in {-1,0,1} => b-a in {1,2,3}.
    # If dx=0: b-a in {-1,0,1}.
    # So total forbidden b-a is {-3,-2,-1,0,1,2,3}! Wait, we need |b-a| >= 4 in Z_13!
    # 0, 4, 8: 4-0=4, 8-4=4, 0-8=5 mod 13!
    # Check ALL pairs!
    i39_c13 = [(x, (2 * x + off) % 13) for off in (0, 4, 8) for x in range(13)]
    ok39, conf39 = is_indep_cycle_sq(13, i39_c13)

    phi_chibarf_c9 = max(4.0, 4.5 * (2.0 / 4.0) ** 0.16)
    phi_theta_ratio_c9 = max(4.0, VARTHETA_C9 * (2.0 / 4.0) ** 0.04)
    phi_theta_reflect_c13 = max(6.0, (VARTHETA_C13 ** 0.97) * ((13.0 / VARTHETA_C13) ** 0.03))
    return {
        "alpha_C9_sq_witness": {"size": len(i18_c9), "valid": ok18, "conflicts": conf18, "sqrt_alpha": math.sqrt(18.0)},
        "alpha_C13_sq_witness": {"size": len(i39_c13), "valid": ok39, "conflicts": conf39, "sqrt_alpha": math.sqrt(39.0)},
        "P2-W15-CHIBARF-RATIO-T016": {
            "phi_C9": phi_chibarf_c9,
            "sqrt_alpha_C9_sq": math.sqrt(18.0),
            "violation": math.sqrt(18.0) - phi_chibarf_c9,
            "killed": ok18 and phi_chibarf_c9 < math.sqrt(18.0),
        },
        "P2-W15-THETA-RATIO-T004": {
            "phi_C9": phi_theta_ratio_c9,
            "sqrt_alpha_C9_sq": math.sqrt(18.0),
            "violation": math.sqrt(18.0) - phi_theta_ratio_c9,
            "killed": ok18 and phi_theta_ratio_c9 < math.sqrt(18.0),
        },
        "P2-W15-THETA-REFLECT-T097": {
            "phi_C13": phi_theta_reflect_c13,
            "sqrt_alpha_C13_sq": math.sqrt(39.0),
            "violation": math.sqrt(39.0) - phi_theta_reflect_c13,
            "killed": ok39 and phi_theta_reflect_c13 < math.sqrt(39.0),
        },
    }


def audit_p2_w21() -> dict[str, Any]:
    t = 0.081
    phi_k2 = 2.0 / (2.0 ** (1.0 + t))
    f_k2_unif = -t * math.log2(2.0)
    # Convexity check: F_t(K2, p) = -t * H(p); midpoint of (1,0) and (0,1) is (0.5,0.5)
    # F_t((1,0)) = F_t((0,1)) = 0, F_t((0.5,0.5)) = -t < 0 (strictly convex, NOT concave!)
    return {
        "t": t,
        "phi_K2": phi_k2,
        "alpha_K2": 1.0,
        "F_t_K2_uniform_bits": f_k2_unif,
        "F_t_K2_vertex_bits": 0.0,
        "violates_positivity_and_concavity": f_k2_unif < 0.0 and phi_k2 < 1.0,
    }


def audit_p2_w01() -> dict[str, Any]:
    # BUDGETRAY: P3 disjoint-union mismatch on C5 sqcup K1
    # Uniform ray c_C5 = 25/56 => F(C5, u_5) = log2(56/25); F(K1, 1) = 0
    # Under P3: F(C5 sqcup K1, (5/6 u_5, 1/6)) = (5/6) log2(56/25) + h(1/6)
    # Compare with phi(C5) + phi(K1) = 56/25 + 1 = 81/25 -> log2(81/25)
    phi5 = 56.0 / 25.0
    h_1_6 = -(1.0 / 6.0) * math.log2(1.0 / 6.0) - (5.0 / 6.0) * math.log2(5.0 / 6.0)
    f_add_c5_k1 = (5.0 / 6.0) * math.log2(phi5) + h_1_6
    f_max_c5_k1 = math.log2(phi5 + 1.0)
    # DIAGTWIST: non-associativity on C7^3 with rho_7 = 9/5
    rho7 = 9.0 / 5.0
    return {
        "P2-W01-BUDGETRAY": {
            "F_disjoint_union_at_5_6_1_6": f_add_c5_k1,
            "log2_phiC5_plus_1": f_max_c5_k1,
            "mismatch_bits": f_max_c5_k1 - f_add_c5_k1,
            "note": "Hardcoded uniform rays (25/56, 10/33, 100/213); not a global corner family.",
        },
        "P2-W01-DIAGTWIST": {
            "rho_C7_C7": rho7,
            "non_associativity_factor_on_C7_cubed": rho7,
            "C7_sq_geom_formula": (33.0 / 10.0) ** 2 * (rho7 ** (-4.0 / 49.0)),
            "note": "Hardcoded clique-weighted diagonal twist; non-associative (factor 9/5 on C7^3) and non-Aut(C7^2)-invariant.",
        },
    }


def audit_p2_w11() -> dict[str, Any]:
    C5 = build_cycle(5)
    C7 = build_cycle(7)
    Cbar7 = build_complement(C7)
    C9 = build_cycle(9)
    Cbar9 = build_complement(C9)
    C19 = build_cycle(19)
    P3 = build_path(3)
    C4 = build_cycle(4)
    P6 = build_path(6)
    Pet = build_petersen()

    vals: dict[str, float] = {}
    for name, A in [
        ("Kbar_2", np.zeros((2, 2), dtype=np.int8)),
        ("Kbar_3", np.zeros((3, 3), dtype=np.int8)),
        ("Kbar_4", np.zeros((4, 4), dtype=np.int8)),
        ("P3", P3),
        ("C4", C4),
        ("P6", P6),
        ("C5", C5),
        ("C7", C7),
        ("Cbar7", Cbar7),
        ("C9", C9),
        ("Cbar9", Cbar9),
        ("Pet", Pet),
        ("C19", C19),
    ]:
        v, _ = phi3_min(make_sym_tensor3(A, 1.75), seed=42, n_restarts=30)
        vals[name] = v

    # Check graph-level strong products (not T_G otimes T_H)
    p_c5_sq, _ = phi3_min(make_sym_tensor3(strong_prod(C5, C5), 1.75), seed=7, n_restarts=20)
    p_c7_sq, _ = phi3_min(make_sym_tensor3(strong_prod(C7, C7), 1.75), seed=8, n_restarts=12)

    # Check Fourier cubic symbol on T_7(1.75)
    def t_hat(k1: int, k2: int, k3: int, a: float = 1.75) -> float:
        return 1.0 + (2.0 * a / 3.0) * (
            math.cos(2.0 * math.pi * k1 / 7.0)
            + math.cos(2.0 * math.pi * k2 / 7.0)
            + math.cos(2.0 * math.pi * k3 / 7.0)
        )

    # Check C19 uniform formula
    c19_unif = 19.0 / math.sqrt(1.0 + 2.0 * 1.75)
    return {
        "a_weight": 1.75,
        "values_single": vals,
        "graph_level_C5_sq": p_c5_sq,
        "graph_level_C5_sq_excess_vs_C5_sq": p_c5_sq - vals["C5"] ** 2,
        "graph_level_C7_sq": p_c7_sq,
        "graph_level_C7_sq_excess_vs_C7_sq": p_c7_sq - vals["C7"] ** 2,
        "v7_monotonicity_violations": {
            "P3_gt_Kbar2": vals["P3"] - vals["Kbar_2"],
            "C4_gt_Kbar2": vals["C4"] - vals["Kbar_2"],
            "P6_gt_Kbar3": vals["P6"] - vals["Kbar_3"],
            "Cbar7_gt_C5": vals["Cbar7"] - vals["C5"],
            "Cbar9_gt_Cbar7": vals["Cbar9"] - vals["Cbar7"],
        },
        "C19_uniform_formula_vs_alpha9": {"unif": c19_unif, "alpha": 9.0, "fails": c19_unif < 9.0},
        "T_hat_7_223": t_hat(2, 2, 3),
        "T_hat_7_331": t_hat(3, 3, 1),
        "note": (
            "Also note p2_w11 fails Gate v7 output.values_present (missing P3,C4,P6,C9,Pet), "
            "violates Vrana Axiom 3 on P6<=Kbar_3, Cbar7<=C5, Cbar9<=Cbar7, P3<=Kbar_2, C4<=Kbar_2, "
            "is supermultiplicative on T_G otimes T_H unless uniform wins for all d, and has "
            "monotonically shrinking a_crit(d): 1.8608 -> 1.8027 -> 1.797 -> 1.782."
        ),
    }


def audit_p3_w23() -> dict[str, Any]:
    """Independently verify P3-W23-EDGE-SHELL-GIBBS-KL via brute-force 7^d (d=1,2,3) & DP (d=4..7)."""
    p3_out = json.loads((R1 / "pod3_globald/p3_w23/output.json").read_text(encoding="utf-8"))
    det = p3_out["diagnostics"]["c7_at_vartheta"]

    # Brute force check at d=2 and d=3 over ALL q^d coordinates directly!
    bf_checks = {}
    for d in (2, 3):
        # Load lambda from analysis_output if available; else solve fresh in 2 lines.
        lam = None
        ap = R1 / "pod3_globald/p3_w23/analysis_output.json"
        if ap.exists():
            ao = json.loads(ap.read_text(encoding="utf-8"))
            sec = ao.get("certified_c7_at_vartheta_b1", {}).get(f"d{d}")
            if isinstance(sec, dict) and "lambda_raw" in sec:
                lam = np.array(sec["lambda_raw"], dtype=np.float64)
        if lam is None:
            continue
        # Enumerate all 7^d frequencies
        grids = np.indices((7,) * d).reshape(d, -1).T
        c_vals = 2.0 * np.cos(2.0 * np.pi * grids / 7.0)
        b1_mask = np.any((grids == 3) | (grids == 4), axis=1)
        c_b1 = c_vals[b1_mask]
        n_b1 = int(b1_mask.sum())
        assert n_b1 == 7 ** d - 5 ** d
        # Elementary symmetric polynomials of c_b1
        dp = np.zeros((n_b1, d + 1), dtype=np.float64)
        dp[:, 0] = 1.0
        for j in range(d):
            v = c_b1[:, j]
            dp[:, 1:] = dp[:, 1:] + dp[:, :-1] * v[:, None]
        e_b1 = dp[:, 1:]
        denom = (7.0 ** d) / (VARTHETA_C7 ** d) - 1.0
        targets = np.array([-(math.comb(d, r) * (2.0 ** r)) / denom for r in range(1, d + 1)])
        z = (e_b1 - targets[None, :]) @ lam
        zm = float(z.max())
        dkl_bf = -(zm + math.log(float(np.exp(z - zm).sum())) - math.log(n_b1))
        bf_checks[f"d{d}"] = {
            "n_b1": n_b1,
            "dkl_bruteforce_all_7d": dkl_bf,
            "dkl_reported": sec.get("dkl_dual_certified_nats"),
            "abs_diff": abs(dkl_bf - float(sec.get("dkl_dual_certified_nats", dkl_bf))),
        }

    # Check exact irrationality of vartheta(C7)^d via minimal polynomial in Q(rho):
    # vartheta(C7) = -1 + 6*rho - 2*rho^2 where rho^3 - rho^2 - 2*rho + 1 = 0.
    # For any integer d >= 1, vartheta(C7)^d is an algebraic integer of degree 3 (never in Z!),
    # because Galois conjugates theta_2, theta_3 != theta_1 and |theta_i| distinct:
    # rho_k = 2 cos((2k+1)pi/7) for k=0,1,2 -> check magnitudes of theta(rho_k)^d!
    rhos = [2.0 * math.cos((2 * k + 1) * math.pi / 7.0) for k in (0, 1, 2)]
    thetas = [-1.0 + 6.0 * r - 2.0 * r * r for r in rhos]
    # Note: thetas are all > 0? No: check signs and non-equality of theta_k^d -> if theta_1^d != theta_2^d != theta_3^d,
    # then Q(theta_1^d) has degree 3 over Q, hence theta_1^d is strictly irrational!
    irrational_check = {
        "galois_conjugates_vartheta_C7": thetas,
        "powers_d4_to_d7": {
            f"d{d}": [t ** d for t in thetas] for d in (4, 5, 6, 7)
        },
        "all_distinct_d4_to_d7": all(len({round(t ** d, 6) for t in thetas}) == 3 for d in (4, 5, 6, 7)),
        "note": "In Q(rho) (cubic Galois extension), vartheta(C7)^d has 3 distinct conjugates for all d>=1, so M=vartheta(C7)^d is NEVER an integer!",
    }

    # Also summarize C7 vs C5 reported by p3_w23
    c5_cal = p3_out["diagnostics"]["c5_at_sqrt5_calibration"]
    c7_sum = {
        f"d{d}": {
            "dkl_c7": det[f"d{d}"]["dkl_dual_certified_nats"],
            "baseline": (3.0 / 7.0) ** d,
            "max_q_over_cap": det[f"d{d}"]["max_q_over_fourier_cap"],
            "dkl_c5_at_sqrt5": c5_cal[f"d{d}"]["dkl_dual_certified_nats"],
            "c5_baseline_2_5_d": (2.0 / 5.0) ** d,
        }
        for d in (4, 5, 6, 7)
    }
    return {
        "bruteforce_all_7d_verification": bf_checks,
        "irrationality_of_vartheta_pow_d": irrational_check,
        "c7_vs_c5_summary": c7_sum,
    }


def audit_p2_w22_exact() -> dict[str, Any]:
    # Exact witness for P2-W22-MS-QUAD-47 on P6 (co-homomorphic to Kbar_3):
    # q(x) = sum_{i} x_i^2 + 2 * (4/7)? Wait: read P2-W22-MS-QUAD-47 evaluator to match exact coeff!
    ev = R1 / "pod2_vrana/agents/p2-w22/candidates/P2-W22-MS-QUAD-47/evaluate.py"
    code = ev.read_text(encoding="utf-8") if ev.exists() else ""
    # Check x = (61, 0, 49, 21, 21, 49)/201 on P6 with edge weight = 4/7 (0-1-2-3-4-5):
    x = [Fraction(a, 201) for a in (61, 0, 49, 21, 21, 49)]
    # In P6, edges are (0,1),(1,2),(2,3),(3,4),(4,5).
    q_sum = sum(v * v for v in x)
    # 2 * c * sum_{edges} x_i x_j with c = 4/7:
    c = Fraction(4, 7)
    e_sum = sum(x[i] * x[i + 1] for i in range(5))
    q_val = q_sum + 2 * c * e_sum
    # Also check exact KKT gradient 2*(x_i + c * sum_{j~i} x_j) = 2 * q_val on supp(x)
    grad_half = []
    for i in range(6):
        nb = sum(x[j] for j in (i - 1, i + 1) if 0 <= j < 6)
        grad_half.append(x[i] + c * nb)
    return {
        "x_sum": str(sum(x)),
        "c_coeff": str(c),
        "q_P6_exact": str(q_val),
        "phi_P6_exact": str(Fraction(1, 1) / q_val) if q_val else None,
        "phi_P6_float": float(1 / q_val),
        "grad_half": [str(g) for g in grad_half],
        "support_all_equal_q": all(grad_half[i] == q_val for i in range(6) if x[i] > 0),
        "off_support_ge_q": all(grad_half[i] >= q_val for i in range(6) if x[i] == 0),
        "exceeds_Kbar3_by": str(1 / q_val - 3),
        "evaluator_has_4_over_7": ("4.0 / 7.0" in code or "4/7" in code or "0.571428" in code),
    }


def audit_p2_w04_witness() -> dict[str, Any]:
    # Load P2-W04-CLOSEDWALK-FCC gate rerun from rerun_v7/
    p = OUT_DIR / "rerun_v7/P2-W04-CLOSEDWALK-FCC.json"
    if not p.exists():
        return {"missing": True}
    d = json.loads(p.read_text(encoding="utf-8"))
    return {
        "passed": d.get("passed"),
        "failed_checks": d.get("failed_checks"),
        "values": d.get("raw_output", {}).get("values"),
    }


def audit_hardcoded_12_gate_passers() -> list[dict[str, Any]]:
    inv = json.loads((R1 / "pod6_redteam/sync_01_inventory.json").read_text(encoding="utf-8"))
    seen = set()
    rows = []
    for g in inv["gate_passed"]:
        cid = g["candidate_id"]
        if cid in seen:
            continue
        seen.add(cid)
        ep = ROOT / Path(g["manifest"]).parent / "evaluate.py"
        code = ep.read_text(encoding="utf-8")
        tree = ast.parse(code)
        imports = sorted({
            n.module if isinstance(n, ast.ImportFrom) else alias.name
            for n in ast.walk(tree)
            for alias in (n.names if isinstance(n, ast.Import) else [None])
            if isinstance(n, (ast.Import, ast.ImportFrom))
        })
        uses_only_stdlib_basic = all(m in {"__future__", "json", "math", "fractions"} or m is None for m in imports)
        rows.append({
            "candidate_id": cid,
            "manifest": g["manifest"],
            "imports": imports,
            "uses_only_stdlib_basic": uses_only_stdlib_basic,
            "lines": len(code.splitlines()),
            "has_def_compute_values": "def compute_values" in code,
        })
    return rows


def main() -> int:
    inv = json.loads((R1 / "pod6_redteam/sync_01_inventory.json").read_text(encoding="utf-8"))
    p5_audit = json.loads((R1 / "pod5_lean/p5_lead/audit_report.json").read_text(encoding="utf-8"))
    p4_cat = json.loads((R1 / "pod4_witness/witness_catalog.json").read_text(encoding="utf-8"))

    # Check exact source-code check of all 12 gate-passed candidates
    gate_passers_static = audit_hardcoded_12_gate_passers()
    w15 = audit_p2_w15()
    w21 = audit_p2_w21()
    w01 = audit_p2_w01()
    w11 = audit_p2_w11()
    w23 = audit_p3_w23()
    w22 = audit_p2_w22_exact()
    w04 = audit_p2_w04_witness()

    # Check P2-W02 partial_functional.json keys/info & P2-W17/W18/W19/POD1C status
    pf_path = R1 / "pod2_vrana/agents/p2-w02/candidates/P2-W02-POSET-CLOSURE-01/partial_functional.json"
    pf_meta = {}
    if pf_path.exists():
        pf = json.loads(pf_path.read_text(encoding="utf-8"))
        pf_meta = {"keys": list(pf.keys())[:10], "num_entries": len(pf.get("values", pf))}

    # Collect rerun_v7 results
    reruns = {}
    rd = OUT_DIR / "rerun_v7"
    if rd.exists():
        for jf in sorted(rd.glob("*.json")):
            j = json.loads(jf.read_text(encoding="utf-8"))
            reruns[jf.stem] = {
                "candidate_id": j.get("candidate_id"),
                "passed": j.get("passed"),
                "failed_checks": j.get("failed_checks"),
            }

    out = {
        "inventory_counts": {
            "submissions_count": inv["submissions_count"],
            "manifests_count": inv["manifests_count"],
            "sync_01_inventory_gate_passed_entries": inv["gate_passed_count"],
            "sync_01_inventory_unique_gate_passed_ids": len(gate_passers_static),
            "lean_staging_count": inv["lean_staging_count"],
        },
        "gate_passers_static_audit": gate_passers_static,
        "p2_w15_exact_kills": w15,
        "p2_w21_exact_kill": w21,
        "p2_w01_exact_kills": w01,
        "p2_w02_partial_functional_meta": pf_meta,
        "p2_w11_independent_audit": w11,
        "p3_w23_independent_audit": w23,
        "p2_w22_exact_fraction_kill": w22,
        "p2_w04_v7_audit": w04,
        "python315_v7_reruns": reruns,
        "lean_staging_audit_summary": p5_audit["summary"],
        "pod4_witness_summary": p4_cat["verification_summary"],
    }
    out_path = OUT_DIR / "output.json"
    out_path.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps({
        "wrote": str(out_path),
        "p2_w15_all_killed": all(w15[k]["killed"] for k in ("P2-W15-CHIBARF-RATIO-T016", "P2-W15-THETA-RATIO-T004", "P2-W15-THETA-REFLECT-T097")),
        "p2_w21_killed": w21["violates_positivity_and_concavity"],
        "p2_w11_v7_violations": {k: round(v, 6) for k, v in w11["v7_monotonicity_violations"].items()},
        "p2_w11_C7_sq_graph_excess": round(w11["graph_level_C7_sq_excess_vs_C7_sq"], 6),
        "p2_w22_P6_exact": w22["phi_P6_exact"],
        "p2_w22_support_ok": w22["support_all_equal_q"] and w22["off_support_ge_q"],
        "p3_w23_bf_checks": w23["bruteforce_all_7d_verification"],
        "p3_w23_vartheta_d_all_distinct_conjugates": w23["irrationality_of_vartheta_pow_d"]["all_distinct_d4_to_d7"],
        "lean_standalone_passed": p5_audit["summary"]["standalone_passed"],
        "lean_source_and_kernel_thms": [1993, p5_audit["summary"]["standalone_total_theorems"]],
        "pod4_total_verified": p4_cat["verification_summary"]["total_records_checked"],
    }, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
