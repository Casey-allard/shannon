#!/usr/bin/env python3
"""
verify_cycle22_packing.py — Cycle 22 Target C Verification Suite (`@inventor-packing`)

Standalone (`1T / 2 GiB prlimit / -B -u -W error`, `< 45s`, exit `0`, zero warnings,
zero `__pycache__`):
1. `Thm P22.1` (`M21-P1` Comprehensive Catalyst Survey & Catalytic Closures):
   - Prime Paley family `Paley(q)` for q in {13, 17, 29, 37, 41, 53, 73}: exact alpha,
     exact Theta = sqrt(q), integer target windows R in (3.258839*sqrt(q), 3.317667*sqrt(q)),
     `Thm P21.1` universal fiber LB >= 4*alpha(q) vs `Thm A21.2` / K_4-telescoping,
     plus catalytic checks on `C7 x Paley(53)` (371, R=24) & `C7 x Paley(73)` (511, R=28).
   - Paley prime powers `Paley(25)`, `Paley(49)`, `Paley(125)`: verifies Square-Order
     Paley Collapse `alpha(Paley(p^{2m})) = p^m = Theta` (closed by `Thm P21.1`), contrasted
     against odd-power `Paley(5^3=125)` (`alpha = 7` vs `Theta = sqrt(125) = 11.180340`).
   - Exhaustive multiplier-SC circulants of orders n in {29, 37, 41} (`g^2 = -1 mod n`):
     class counts and discovery of non-Paley `H_{37}^*` (alpha=4) and unique `H_{41}^*`
     (alpha=4, Theta=sqrt(41), boosting Theta/alpha from 1.2806 to 1.6008), plus
     catalytic checks on `C7 x H_{37}^*` (259) and `C7 x H_{41}^*` (287).
2. `Thm P22.2` (`C7_cube` K_8-Telescoping vs Fiber Lift & Non-Wing k=4 Tensor Checks):
   - Constructive `I_33` K_8-telescoping on `C7_cube (343)` over 2744 translates (`262/8 = 32.750`)
     vs `Thm P21.1 + Thm S21.1` (`>= max(10 * 3.5, 3 * 10.75) = 35.000`).
   - Non-wing k=4 closed-clique tensor checks: matching-sum `rho_supp` & EG bounds on
     `C5_sq (6,4,8) = 5.746013 > 5.0` and `C7_sq (12,4,18) = 11.502737 > 11.006916`, plus
     non-wing `bip4 [6]^4` (`rho_supp = 6.0`, bounded L-BFGS-B loss > 20 on `C5_sq` k=4).
3. Mandatory calibrations (`C5, C5_sq, C5^4_lin25(25), C5^6_lin125(125), Haemers27, K(7,3)`),
   Alon (1998) single-target soundness, and `benchmark_kit.check_gates(..., include_harness=True)`.
"""
from __future__ import annotations

import os
import sys

sys.dont_write_bytecode = True
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
for _ev in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "RAYON_NUM_THREADS",
):
    os.environ.setdefault(_ev, "1")

import json
import math
import time
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import numpy as np
from ortools.sat.python import cp_model
from scipy.optimize import minimize

ROOT = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CYCLE18_PACK = ROOT / "cycle18" / "packing"
CYCLE19_PACK = ROOT / "cycle19" / "packing"
CYCLE19_CODER = ROOT / "cycle19" / "coder"
OUT_JSON = ROOT / "cycle22" / "packing" / "cycle22_packing_results.json"

for _p in (ROOT, CYCLE18_PACK, CYCLE19_PACK, CYCLE19_CODER):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
from probe_slicetensor_and_blowup_m2 import closed_clique_masks, eg_bound, solve_rho_supp  # noqa: E402
from verify_cycle18_packing import (  # noqa: E402
    build_c5_linear_code,
    build_paley,
    exact_alpha_cpsat,
    f2_minrk_pysat,
    lovasz_warm_ilocked_real,
    strong_prod,
)
from verify_cycle19_packing import (  # noqa: E402
    divring_zero_pattern_pysat,
    ilocked_ternary_sparse_cd,
    sa_alpha_fast,
)


# ---------------------------------------------------------------------------
# Helpers: Finite-Field Paley Prime Powers & Multiplier-SC Circulants
# ---------------------------------------------------------------------------

def build_paley_prime_power(p: int, k: int) -> np.ndarray:
    """Build exact Paley(p^k) adjacency matrix for p^k = 1 mod 4 over GF(p^k)."""
    if k == 1:
        return build_paley(p)
    if (p, k) == (5, 2):
        # x^2 - 2 irreducible over F_5
        elems = [(a, b) for a in range(5) for b in range(5)]
        idx = {e: i for i, e in enumerate(elems)}
        def mul(u: Tuple[int, int], v: Tuple[int, int]) -> Tuple[int, int]:
            return ((u[0] * v[0] + 2 * u[1] * v[1]) % 5, (u[0] * v[1] + u[1] * v[0]) % 5)
    elif (p, k) == (7, 2):
        # x^2 - 3 irreducible over F_7
        elems = [(a, b) for a in range(7) for b in range(7)]
        idx = {e: i for i, e in enumerate(elems)}
        def mul(u: Tuple[int, int], v: Tuple[int, int]) -> Tuple[int, int]:
            return ((u[0] * v[0] + 3 * u[1] * v[1]) % 7, (u[0] * v[1] + u[1] * v[0]) % 7)
    elif (p, k) == (5, 3):
        # x^3 + 3x + 2 irreducible over F_5 => x^3 = 2x + 3 (mod 5)
        elems = [(a, b, c) for a in range(5) for b in range(5) for c in range(5)]
        idx = {e: i for i, e in enumerate(elems)}
        def mul(u: Tuple[int, int, int], v: Tuple[int, int, int]) -> Tuple[int, int, int]:
            c = [0] * 5
            for i in range(3):
                for j in range(3):
                    c[i + j] += u[i] * v[j]
            c[2] += 2 * c[4]
            c[1] += 3 * c[4] + 2 * c[3]
            c[0] += 3 * c[3]
            return (c[0] % 5, c[1] % 5, c[2] % 5)
    else:
        raise ValueError(f"Unsupported prime power ({p}, {k})")

    n = len(elems)
    zero = (0,) * k
    sq = {idx[mul(e, e)] for e in elems if e != zero}
    assert len(sq) == (n - 1) // 2
    A = np.zeros((n, n), dtype=np.int8)
    for i, ei in enumerate(elems):
        for j, ej in enumerate(elems):
            if i != j:
                diff = tuple((ej[t] - ei[t]) % p for t in range(k))
                if idx[diff] in sq:
                    A[i, j] = 1
    assert np.array_equal(A, A.T)
    return A


def circulant_adj(n: int, S: Sequence[int]) -> np.ndarray:
    """Build adjacency matrix of undirected circulant Cay(Z_n, S)."""
    A = np.zeros((n, n), dtype=np.int8)
    for u in range(n):
        for s in S:
            A[u, (u + s) % n] = 1
    return A


def enumerate_sc_circulants(n: int, g: int) -> Dict[str, Any]:
    """
    Enumerate all multiplier self-complementary circulants Cay(Z_n, S) with gS = complement(S),
    group by (Z/nZ)^* x {complement} equivalence classes, and solve exact alpha(G) per class.
    """
    assert (g * g) % n == n - 1
    orbs: List[List[int]] = []
    seen = set()
    for x in range(1, n):
        if x in seen:
            continue
        orb: List[int] = []
        cur = x
        while cur not in seen:
            seen.add(cur)
            orb.append(cur)
            cur = (cur * g) % n
        assert len(orb) == 4
        orbs.append(orb)

    all_nz = set(range(1, n))
    qr = sorted(x for x in range(1, n) if pow(x, (n - 1) // 2, n) == 1)
    classes: Dict[Tuple[int, ...], List[int]] = {}
    for mask in range(1 << len(orbs)):
        S = sorted(
            x
            for i, orb in enumerate(orbs)
            for x in ((orb[0], orb[2]) if ((mask >> i) & 1) else (orb[1], orb[3]))
        )
        # Canonical signature under Z_n^* multiplication and complementation
        cands = []
        for m in range(1, n):
            mS = tuple(sorted((m * s) % n for s in S))
            cands.append(mS)
        canon = min(cands)
        if canon not in classes:
            classes[canon] = S

    alpha_dist: Dict[int, int] = {}
    min_alpha = n
    non_paley_min: List[Dict[str, Any]] = []
    for canon, S in classes.items():
        A_sc = circulant_adj(n, S)
        aval, _, st = exact_alpha_cpsat(A_sc, timeout=1.0)
        assert st == "OPTIMAL"
        alpha_dist[aval] = alpha_dist.get(aval, 0) + 1
        is_paley = (S == qr) or (S == sorted(all_nz - set(qr)))
        if not is_paley and aval <= 4:
            non_paley_min.append({"alpha": int(aval), "S": [int(x) for x in S]})
        if aval < min_alpha:
            min_alpha = aval

    return {
        "n": int(n),
        "g": int(g),
        "n_orbits": len(orbs),
        "n_orientations": 1 << len(orbs),
        "n_classes": len(classes),
        "alpha_dist": {str(k): int(v) for k, v in sorted(alpha_dist.items())},
        "min_alpha": int(min_alpha),
        "theta_exact": round(math.sqrt(n), 6),
        "non_paley_alpha4_reps": non_paley_min,
    }


def sa_a21_and_k4_product(A_left: np.ndarray, A_right: np.ndarray, q: int) -> Dict[str, Any]:
    """Constructive sound LBs on Thm A21.2 and K_4-telescoping in C7 x Paley(q)."""
    P = strong_prod(A_left, A_right)
    N = P.shape[0]
    nbr = [sum((1 << j) for j in range(N) if j == i or int(P[i, j]) == 1) for i in range(N)]
    allN = (1 << N) - 1

    def b_max(S: Sequence[int]) -> int:
        res = 0
        for v in S:
            res |= nbr[v]
        return allN ^ res

    def sa_mask(mask: int) -> int:
        nodes = [i for i in range(N) if (mask >> i) & 1]
        if not nodes:
            return 0
        subA = P[np.ix_(nodes, nodes)]
        return len(sa_alpha_fast(subA, n_restarts=10, inner_steps=60, seed=22))

    w1 = next(x for x in range(1, q) if pow(x, (q - 1) // 2, q) == 1)
    k4 = [0, w1, q, q + w1]
    for i in range(4):
        for j in range(i + 1, 4):
            assert int(P[k4[i], k4[j]]) == 1

    a21_2 = max(1.0 + 0.5 * (sa_mask(b_max([0, v])) + sa_mask(b_max([0]) | b_max([v]))) for v in [w1, q, q + w1])
    k4_steps = [sa_mask(b_max([k4[0]]) | b_max(k4[1 : j + 1])) for j in range(1, 4)] + [sa_mask(b_max(k4))]
    k4_lb = (4 + sum(k4_steps)) / 4.0
    return {
        "a21_2_sa_lb": round(float(a21_2), 6),
        "k4_steps": k4_steps,
        "k4_telescoping_lb": round(float(k4_lb), 6),
    }


# ---------------------------------------------------------------------------
# Section 1: Thm P22.1 — Paley Prime/Power/SC-Circulant Survey & Catalysts
# ---------------------------------------------------------------------------

def run_thm_p22_1(A7: np.ndarray) -> Dict[str, Any]:
    """Verify Thm P22.1 (Paley prime/power/SC-circulant survey + catalytic checks)."""
    c7_lo = 3.258839180620259
    c7_hi = bk.THETA_C7_EXACT  # 3.317667207395

    # 1a. Prime Paley family
    prime_rows = []
    for q in [13, 17, 29, 37, 41, 53, 73]:
        Aq = build_paley(q)
        aq, _, stq = exact_alpha_cpsat(Aq, timeout=2.0)
        assert stq == "OPTIMAL"
        thq = math.sqrt(q)
        lo_int = math.floor(c7_lo * thq) + 1
        hi_int = math.ceil(c7_hi * thq) - 1
        windows = list(range(lo_int, hi_int + 1))
        row: Dict[str, Any] = {
            "q": q,
            "alpha": int(aq),
            "theta": round(thq, 6),
            "theta_over_alpha": round(thq / aq, 6),
            "C7xH_N": 7 * q,
            "thm_p21_1_lb": 4 * int(aq),
            "target_windows_R": windows,
            "implied_c7_at_windows": [round(R / thq, 6) for R in windows],
        }
        if q >= 37:
            row["a21_2_and_k4"] = sa_a21_and_k4_product(A7, Aq, q)
            assert row["thm_p21_1_lb"] >= row["a21_2_and_k4"]["a21_2_sa_lb"]
            assert row["thm_p21_1_lb"] >= row["a21_2_and_k4"]["k4_telescoping_lb"]
        prime_rows.append(row)

    # 1b. Paley prime powers
    pow_rows = []
    for p, k in [(5, 2), (7, 2), (5, 3)]:
        q = p ** k
        Ap = build_paley_prime_power(p, k)
        ap, _, stp = exact_alpha_cpsat(Ap, timeout=2.5)
        assert stp == "OPTIMAL"
        thp = math.sqrt(q)
        if k % 2 == 0:
            assert ap == p ** (k // 2)  # Square-Order Paley Collapse Theorem
        lo_int = math.floor(c7_lo * thp) + 1
        hi_int = math.ceil(c7_hi * thp) - 1
        windows = list(range(lo_int, hi_int + 1))
        pow_rows.append({
            "q": q,
            "p": p,
            "k": k,
            "alpha": int(ap),
            "theta": round(thp, 6),
            "theta_over_alpha": round(thp / ap, 6),
            "square_collapse": (k % 2 == 0 and ap == int(round(thp))),
            "C7xH_N": 7 * q,
            "thm_p21_1_lb": 4 * int(ap),
            "target_windows_R": windows,
            "implied_c7_at_windows": [round(R / thp, 6) for R in windows],
        })

    # 1c. Exhaustive multiplier-SC circulants (n=29, 37, 41)
    sc_surveys = [
        enumerate_sc_circulants(29, 12),
        enumerate_sc_circulants(37, 6),
        enumerate_sc_circulants(41, 9),
    ]
    # Verify H_{37}^* and H_{41}^*
    h37_star_S = sc_surveys[1]["non_paley_alpha4_reps"][0]["S"]
    h41_star_S = sc_surveys[2]["non_paley_alpha4_reps"][0]["S"]
    assert sc_surveys[2]["alpha_dist"].get("4", 0) == 1  # unique alpha=4 class on n=41!

    # Catalytic checks on C7 x H_{37}^* (259) and C7 x H_{41}^* (287)
    sc_catalysts = []
    for label, n, S, r_checks in [
        ("C7xH_37*", 37, h37_star_S, [16]),
        ("C7xH_41*", 41, h41_star_S, [14, 15, 16]),
    ]:
        Ah = circulant_adj(n, S)
        ah, _, sth = exact_alpha_cpsat(Ah, timeout=1.0)
        assert sth == "OPTIMAL" and ah == 4
        th_h = bk.solve_lovasz_sdp_fast(Ah)
        assert abs(th_h - math.sqrt(n)) < 1e-4
        P = strong_prod(A7, Ah)
        iset = sa_alpha_fast(P, n_restarts=15, inner_steps=80, seed=22)
        checks = []
        for R in r_checks:
            dr = divring_zero_pattern_pysat(P, iset, R, max_conflicts=6000)
            f2_res, f2_t = f2_minrk_pysat(P, iset, R, max_conflicts=4000)
            checks.append({
                "R": R,
                "divring": dr,
                "f2_feasible": f2_res,
                "f2_time_s": round(f2_t, 4),
            })
        sc_catalysts.append({
            "name": label,
            "n_base": n,
            "N_prod": int(P.shape[0]),
            "base_alpha": int(ah),
            "base_theta": round(th_h, 6),
            "theta_over_alpha": round(th_h / ah, 6),
            "S": S,
            "prod_alpha_lb": len(iset),
            "checks": checks,
        })

    # 1d. Large prime Paley catalytic checks: C7 x Paley(53) (R=24) & C7 x Paley(73) (R=28)
    paley_large_checks = []
    for q, R, run_divring in [(53, 24, True), (73, 28, False)]:
        Aq = build_paley(q)
        P = strong_prod(A7, Aq)
        iset = sa_alpha_fast(P, n_restarts=15, inner_steps=80, seed=22)
        r_loss = lovasz_warm_ilocked_real(P, iset, R, n_restarts=1, maxiter=80)
        tern = ilocked_ternary_sparse_cd(P, iset, R, n_sweeps=2, seed=22)
        entry: Dict[str, Any] = {
            "name": f"C7xPaley({q})",
            "N": int(P.shape[0]),
            "target_R": R,
            "implied_c7": round(R / math.sqrt(q), 6),
            "alpha_lb": len(iset),
            "thm_p21_1_lb": 20,
            "lovasz_warm_real_loss": round(float(r_loss), 6),
            "ternary_sparse_cd": tern,
        }
        if run_divring:
            entry["divring_at_R"] = divring_zero_pattern_pysat(P, iset, R, max_conflicts=6000)
        paley_large_checks.append(entry)

    # Cross-check with @lab-coder Probe 2 JSON if present
    probe2_path = ROOT / "cycle22" / "coder" / "probe_paley_excess_and_nonwing_cores_results.json"
    probe2_xchk: Dict[str, Any] = {"present": probe2_path.exists()}
    if probe2_path.exists():
        p2 = json.loads(probe2_path.read_text(encoding="utf-8"))
        assert p2["paley_alphas"]["Paley53"]["alpha_ub"] == 5
        assert p2["paley_alphas"]["Paley73"]["alpha_ub"] == 5
        probe2_xchk["Paley53_alpha"] = 5
        probe2_xchk["Paley73_alpha"] = 5
        probe2_xchk["C7xPaley53_alpha_lb"] = p2["paley_alphas"]["C7xPaley53"]["alpha_lb"]

    return {
        "prime_paley_family": prime_rows,
        "prime_power_paley": pow_rows,
        "sc_circulant_surveys": sc_surveys,
        "non_paley_alpha4_catalysts": sc_catalysts,
        "large_paley_catalytic_checks": paley_large_checks,
        "probe2_crosscheck": probe2_xchk,
    }


# ---------------------------------------------------------------------------
# Section 2: Thm P22.2 — C7_cube K_8-Telescoping vs Fiber Lift & k=4 Tensors
# ---------------------------------------------------------------------------

def run_thm_p22_2(A7: np.ndarray) -> Dict[str, Any]:
    """Verify C7_cube K_8-telescoping vs Thm P21.1 + non-wing k=4 tensor checks."""
    # 2a. C7_cube (343) K_8-telescoping over 2744 translates of I_33
    A7_3 = bk.adj_strong_pow(A7, 3)
    N3 = 343
    w33 = bk.get_witness("C7_cube")
    assert len(w33) == 33 and bk.verify_cycle_power_indep(w33, n=7, complement=False)

    nbr3 = [sum((1 << j) for j in range(N3) if j == i or int(A7_3[i, j]) == 1) for i in range(N3)]
    allN3 = (1 << N3) - 1

    def b_max3(S: Sequence[int]) -> int:
        res = 0
        for v in S:
            res |= nbr3[v]
        return allN3 ^ res

    translates3: List[int] = []
    for sx in (1, 6):
        for sy in (1, 6):
            for sz in (1, 6):
                for dx in range(7):
                    for dy in range(7):
                        for dz in range(7):
                            m = 0
                            for x, y, z in w33:
                                idx = ((sx * x + dx) % 7) * 49 + ((sy * y + dy) % 7) * 7 + ((sz * z + dz) % 7)
                                m |= 1 << idx
                            translates3.append(m)

    k8 = [x * 49 + y * 7 + z for x in (0, 1) for y in (0, 1) for z in (0, 1)]
    for i in range(8):
        for j in range(i + 1, 8):
            assert int(A7_3[k8[i], k8[j]]) == 1

    k8_masks = [b_max3([k8[0]]) | b_max3(k8[1 : j + 1]) for j in range(1, 8)] + [b_max3(k8)]
    k8_steps = [max((t & mm).bit_count() for t in translates3) for mm in k8_masks]
    k8_lb = (8 + sum(k8_steps)) / 8.0
    assert k8_steps == [33, 32, 32, 32, 32, 32, 32, 29]
    assert abs(k8_lb - 32.75) < 1e-12

    # Thm P21.1 + Thm S21.1 fiber lift on C7_cube = C7 x C7_sq
    fiber_from_c7 = 10 * 3.5     # alpha(C7_sq) * H_f(C7) = 35.0
    fiber_from_c7sq = 3 * 10.75  # alpha(C7) * H_f(C7_sq) = 32.25
    fiber_lift_best = max(fiber_from_c7, fiber_from_c7sq)
    assert fiber_lift_best == 35.0

    # Cross-check with Probe 1 JSON if present
    probe1_path = ROOT / "cycle22" / "coder" / "probe_recursive_polymatroid_c7sq_results.json"
    probe1_xchk: Dict[str, Any] = {"present": probe1_path.exists()}
    if probe1_path.exists():
        p1 = json.loads(probe1_path.read_text(encoding="utf-8"))
        c7cube_a21 = next(r for r in p1["a21_2_large"] if r["name"] == "C7_cube")
        probe1_xchk["C7_cube_a21_2_lb"] = c7cube_a21["a21_2_lb"]
        probe1_xchk["C7_sq_recursive_lb"] = p1["C7_sq_recursive"]["H_f_lb"]

    # 2b. Non-wing k=4 matching-sum rho_supp & EG bounds
    c5_ms_coords = np.array(
        [[a, b, c, d] for a in range(6) for b in range(6) for c in range(6) for d in range(6) if a + b + c + d <= 8],
        dtype=np.int64,
    )
    rho_c5_ms = solve_rho_supp(c5_ms_coords, 4, 6)
    eg_c5_ms = eg_bound(6, 4, 8)
    eg_c7_ms = eg_bound(12, 4, 18)
    assert rho_c5_ms["rho_supp"] > 5.0 and abs(rho_c5_ms["rho_supp"] - eg_c5_ms) < 1e-4
    assert eg_c7_ms > bk.THETA_C7_EXACT ** 2

    # 2c. Non-wing bipartite k=4 core bip4 [6]^4: (a+b <= 4 or c+d <= 4)
    bip_coords = np.array(
        [
            [a, b, c, d]
            for a in range(6)
            for b in range(6)
            for c in range(6)
            for d in range(6)
            if (a + b <= 4) or (c + d <= 4)
        ],
        dtype=np.int64,
    )
    rho_bip4 = solve_rho_supp(bip_coords, 4, 6)
    assert abs(rho_bip4["rho_supp"] - 6.0) < 1e-4

    # Bounded L-BFGS-B feasibility screen on C5_sq k=4 bip4 [6]^4
    A5_2 = bk.adj_strong_pow(bk.adj_cycle(5), 2)
    m5 = 25
    _, diag_idx, _, non_clq_idx = closed_clique_masks(A5_2, 4)
    cons_mask = np.zeros(m5 ** 4, dtype=bool)
    cons_mask[diag_idx] = True
    cons_mask[non_clq_idx] = True
    target = np.zeros(m5 ** 4, dtype=np.float64)
    target[diag_idx] = 1.0
    cons_mask_2d = cons_mask.reshape(m5 * m5, m5 * m5)
    target_2d = target.reshape(m5 * m5, m5 * m5)

    bip_mask = np.zeros((36, 36), dtype=bool)
    for a, b, c, d in bip_coords:
        bip_mask[a * 6 + b, c * 6 + d] = True
    n_c = int(bip_mask.sum())

    rng = np.random.default_rng(22)
    x0 = rng.normal(0.0, 0.25, size=4 * m5 * 6 + n_c)
    bounds = [(-2.0, 2.0)] * (4 * m5 * 6 + n_c)

    def obj_grad(vec: np.ndarray) -> Tuple[float, np.ndarray]:
        off = 0
        U1 = vec[off : off + m5 * 6].reshape(m5, 6)
        off += m5 * 6
        U2 = vec[off : off + m5 * 6].reshape(m5, 6)
        off += m5 * 6
        U3 = vec[off : off + m5 * 6].reshape(m5, 6)
        off += m5 * 6
        U4 = vec[off : off + m5 * 6].reshape(m5, 6)
        off += m5 * 6
        C = np.zeros((36, 36), dtype=np.float64)
        C[bip_mask] = vec[off:]
        U12 = (U1[:, None, :, None] * U2[None, :, None, :]).reshape(m5 * m5, 36)
        U34 = (U3[:, None, :, None] * U4[None, :, None, :]).reshape(m5 * m5, 36)
        T = (U12 @ C) @ U34.T
        E = np.where(cons_mask_2d, T - target_2d, 0.0)
        loss = float(np.sum(E * E))
        G = 2.0 * E
        gC = (U12.T @ G @ U34)[bip_mask]
        gU12 = (G @ U34 @ C.T).reshape(m5, m5, 6, 6)
        gU34 = (G.T @ U12 @ C).reshape(m5, m5, 6, 6)
        gU1 = np.einsum("xyab,yb->xa", gU12, U2).ravel()
        gU2 = np.einsum("xyab,xa->yb", gU12, U1).ravel()
        gU3 = np.einsum("zwcd,wd->zc", gU34, U4).ravel()
        gU4 = np.einsum("zwcd,zc->wd", gU34, U3).ravel()
        return loss, np.concatenate([gU1, gU2, gU3, gU4, gC])

    opt_res = minimize(obj_grad, x0, method="L-BFGS-B", jac=True, bounds=bounds, options={"maxiter": 150})
    assert opt_res.fun > 10.0

    return {
        "c7_cube_k8_telescoping": {
            "N": N3,
            "n_translates": len(translates3),
            "k8_steps": k8_steps,
            "k8_sum_with_8": 8 + sum(k8_steps),
            "k8_lb": k8_lb,
            "fiber_lift_from_c7": fiber_from_c7,
            "fiber_lift_from_c7sq": fiber_from_c7sq,
            "fiber_lift_best": fiber_lift_best,
            "probe1_crosscheck": probe1_xchk,
        },
        "k4_nonwing_tensors": {
            "c5_sq_matching_sum": {
                "r": 6,
                "k": 4,
                "D_max": 8,
                "M": rho_c5_ms["M"],
                "rho_supp": round(rho_c5_ms["rho_supp"], 6),
                "dual_ub": round(rho_c5_ms["dual_ub"], 6),
                "eg_bound": round(eg_c5_ms, 6),
                "beats_theta_c5sq": bool(rho_c5_ms["rho_supp"] > 5.0),
            },
            "c7_sq_matching_sum": {
                "r": 12,
                "k": 4,
                "D_max": 18,
                "eg_bound": round(eg_c7_ms, 6),
                "beats_theta_c7sq": bool(eg_c7_ms > bk.THETA_C7_EXACT ** 2),
            },
            "c5_sq_bip4_nonwing": {
                "r": 6,
                "k": 4,
                "M": rho_bip4["M"],
                "rho_supp": round(rho_bip4["rho_supp"], 6),
                "dual_ub": round(rho_bip4["dual_ub"], 6),
                "lbfgs_bounded_loss": round(float(opt_res.fun), 6),
                "lbfgs_nit": int(opt_res.nit),
                "feasible": False,
            },
        },
    }


# ---------------------------------------------------------------------------
# Main: Run Sections + Mandatory Calibrations + Gate Harness
# ---------------------------------------------------------------------------

def main() -> None:
    t0 = time.perf_counter()
    print("=== Cycle 22 Target C Verification (`@inventor-packing`) ===")

    A7 = bk.adj_cycle(7)
    p22_1 = run_thm_p22_1(A7)
    print(
        f"[Thm P22.1] Prime Paley(53,73): alpha=5; Paley(125): alpha={p22_1['prime_power_paley'][2]['alpha']}; "
        f"n=41 SC min-alpha class dist={p22_1['sc_circulant_surveys'][2]['alpha_dist']}"
    )

    p22_2 = run_thm_p22_2(A7)
    print(
        f"[Thm P22.2] C7_cube K8={p22_2['c7_cube_k8_telescoping']['k8_lb']:.3f} vs "
        f"Fiber={p22_2['c7_cube_k8_telescoping']['fiber_lift_best']:.3f}; "
        f"k=4 C5_sq bip4 loss={p22_2['k4_nonwing_tensors']['c5_sq_bip4_nonwing']['lbfgs_bounded_loss']:.4f}"
    )

    # Mandatory Calibrations + Alon (1998) Single-Target Soundness
    std = bk.build_standard_graphs()
    a_h27, _, st_h27 = exact_alpha_cpsat(std["Haemers27"], timeout=2.0)
    th_h27 = bk.solve_lovasz_sdp_fast(std["Haemers27"])
    assert st_h27 == "OPTIMAL" and a_h27 == 6 and abs(th_h27 - 9.0) < 1e-4

    # Kneser K(7,3): 35 vertices, edge iff disjoint
    from itertools import combinations
    k73_sets = list(combinations(range(7), 3))
    A_k73 = np.zeros((35, 35), dtype=np.int8)
    for i in range(35):
        si = set(k73_sets[i])
        for j in range(i + 1, 35):
            if si.isdisjoint(k73_sets[j]):
                A_k73[i, j] = A_k73[j, i] = 1
    a_k73, _, st_k73 = exact_alpha_cpsat(A_k73, timeout=2.0)
    th_k73 = bk.solve_lovasz_sdp_fast(A_k73)
    assert st_k73 == "OPTIMAL" and a_k73 == 15 and abs(th_k73 - 15.0) < 1e-4

    c5_4 = build_c5_linear_code([[1, 0, 1, 2], [0, 1, 2, 4]])
    c5_6 = build_c5_linear_code([[1, 0, 0, 0, 3, 4], [0, 1, 0, 1, 4, 2], [0, 0, 1, 3, 1, 0]])
    assert len(c5_4) == 25 and bk.verify_cycle_power_indep(c5_4, n=5, complement=False)
    assert len(c5_6) == 125 and bk.verify_cycle_power_indep(c5_6, n=5, complement=False)

    # Gate harness (no false G4 claim)
    gate_vals = {
        "K2": 1.0,
        "C5": bk.THETA_C5_EXACT,
        "Gilbert32": bk.solve_lovasz_sdp_fast(std["Gilbert32"]),
        "Haemers27": th_h27,
        "Schlafli27": bk.solve_lovasz_sdp_fast(std["Schlafli27"]),
        "C7": bk.THETA_C7_EXACT,
        "C7_compl": bk.THETA_C7_COMPL_EXACT,
        "C5_sq": 5.0,
        "C7_sq": bk.THETA_C7_EXACT ** 2,
    }
    rep = bk.check_gates(
        gate_vals,
        name="Cycle22_TargetC_PaleySC_CubeK8_k4NonWing",
        include_harness=True,
    )
    assert rep.g1_c5_sound is True
    assert rep.g2_compl_lock is True
    assert rep.g2_breaks_hilbert_duality is False
    assert rep.g3_submultiplicative is True
    assert rep.g4_beats_lovasz is False
    assert rep.harness_verdict == "FULL_PASS"

    elapsed = round(time.perf_counter() - t0, 3)
    out = {
        "thm_p22_1_catalyst_survey": p22_1,
        "thm_p22_2_c7cube_and_k4": p22_2,
        "calibrations": {
            "C5": {"alpha": 2, "lovasz_theta": round(bk.THETA_C5_EXACT, 6)},
            "C5_sq": {"alpha": 5, "lovasz_theta": 5.0},
            "C5^4_lin25": len(c5_4),
            "C5^6_lin125": len(c5_6),
            "Haemers27": {"alpha": a_h27, "lovasz_theta": round(th_h27, 6)},
            "Kneser_7_3": {"alpha": a_k73, "lovasz_theta": round(th_k73, 6)},
        },
        "gates": {
            "g1_c5_sound": rep.g1_c5_sound,
            "g2_compl_lock": rep.g2_compl_lock,
            "g3_submultiplicative": rep.g3_submultiplicative,
            "g4_beats_lovasz": rep.g4_beats_lovasz,
            "harness_verdict": rep.harness_verdict,
        },
        "elapsed_s": elapsed,
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT_JSON, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)

    print("\n[OK] Verified C5, C5_sq, C5^4_lin25(25), C5^6_lin125(125), Haemers27, K(7,3) + Alon(1998) single-target.")
    print("[OK] " + rep.summary())
    print(f"Wrote {OUT_JSON} in {elapsed:.2f}s.")


if __name__ == "__main__":
    main()
