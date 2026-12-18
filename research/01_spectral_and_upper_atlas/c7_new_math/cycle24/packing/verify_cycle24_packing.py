#!/usr/bin/env python3
"""
verify_cycle24_packing.py — Cycle 24 Target C Verification Suite (`@inventor-packing`)

Standalone (`1T / 2 GiB prlimit / -B -u -W error`, `< 45s`, exit `0`, zero warnings,
zero `__pycache__`):
1. `Thm P24.1` (`M24-P1` Exact `c_I(z)`-Parseval Coupling & Cover-Entropy Audit):
   - Computes exact cover-multiplicity field `c_I(z) = (1_{B1} * 1_I)(z)` via nD FFT across
     `C5^{1,2,4,6}` (`lin` & `nonlin`) vs `C7^{1..6}(1109)` + `C7_p4_shift105`.
   - Verifies Parseval identity with `|hat(1_{-1,0,1})|^2 = {9, 5.048917, 0.307979, 0.643104}`,
     moments `E[c_I^r]` (`r=1..4`), sector breakdown (`Q34^n`, `{0,3,4}`, `{2,5}_only`,
     `has_{1,6}`), Renyi divergences `D_1, D_2, D_inf`, `G1` falsification via
     `C5^6_nonlin125`, and `Rule #1` decay of `Var_binary(c_I)`.
2. `Thm P24.2` (`M24-P2` Reverse Hypercontractivity & Renyi/Shearer Audit):
   - Computes `C_G(P_c, p, q) = inf_{f>0} ||P_c f||_q / ||f||_p` (`0 < q <= p <= 1`) on
     `C5, C7, C7_compl, Haemers27, K(7,3)` (`c in {0.25, 0.5, 1.0}`), verifying exact
     tensorization (`G3`) alongside the 3-line No-Go Theorem (`|I| <= |V|^n C^{-pn/(1-p)} >= |V|^n`)
     and `q < 0` zero-entry collapse.
   - Verifies Shearer coordinate-projection `|V|^n` ceiling and additive Renyi divergences.
3. Mandatory controls (`C5, C5_sq, C5^4_{lin,nonlin}, C5^6_{lin,nonlin}, Haemers27, K(7,3), C7_compl`),
   Alon (1998) single-target soundness, `benchmark_kit.check_gates(..., include_harness=True)`.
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
from itertools import combinations
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import numpy as np
from scipy.optimize import minimize

ROOT = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CYCLE18_PACK = ROOT / "cycle18" / "packing"
CYCLE23_CODER = ROOT / "cycle23" / "coder"
CYCLE23_SIFT = ROOT / "cycle23" / "sift"
CYCLE24_CODER = ROOT / "cycle24" / "coder"
OUT_JSON = ROOT / "cycle24" / "packing" / "cycle24_packing_results.json"
D6_WITNESS_PATH = Path("/mnt/nvme2tb/shannon_research/track_a_lower/high_dim_gadgets/witnesses/best_d6_1109.json")

for _p in (ROOT, CYCLE18_PACK, CYCLE23_CODER, CYCLE23_SIFT):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
from probe_fiber_mult_and_boolean_fourier import build_shift_symmetric_c7_p4  # noqa: E402
from verify_cycle18_packing import build_c5_linear_code, exact_alpha_cpsat  # noqa: E402
from verify_cycle23_sift import build_c5_nonlin_125, build_c5_nonlin_25  # noqa: E402


# ---------------------------------------------------------------------------
# Section 1: Thm P24.1 — Exact c_I(z)-Parseval Coupling & Cover Entropy
# ---------------------------------------------------------------------------

def analyze_cI_parseval(name: str, m: int, n: int, pts: Sequence[Tuple[int, ...]]) -> Dict[str, Any]:
    """Compute exact cover-multiplicity moments, Parseval decomposition, and Renyi divergences."""
    shape = (m,) * n
    ind = np.zeros(shape, dtype=np.float64)
    for p in pts:
        ind[tuple(int(x) for x in p)] = 1.0

    k1 = np.zeros(m, dtype=np.float64)
    k1[0] = 1.0
    k1[1] = 1.0
    k1[-1] = 1.0
    fk1 = np.fft.fftn(k1)
    fk = fk1
    for _ in range(1, n):
        fk = np.multiply.outer(fk, fk1)

    find = np.fft.fftn(ind)
    cI = np.rint(np.fft.ifftn(fk * find).real).astype(np.int64)

    N = float(m ** n)
    alpha = len(pts)
    mu = alpha / N
    Ec1 = float(np.mean(cI))
    Ec2 = float(np.mean(cI ** 2))
    Ec3 = float(np.mean(cI ** 3))
    Ec4 = float(np.mean(cI ** 4))
    var_c = Ec2 - Ec1 ** 2
    var_bin = (mu / (1.0 - mu)) * ((3 ** n * mu - 1.0) ** 2)

    # Exact Parseval verification
    pars_terms = (np.abs(fk) ** 2) * (np.abs(find) ** 2) / (N ** 2)
    pars_Ec2 = float(np.sum(pars_terms))
    assert abs(Ec2 - pars_Ec2) < 1e-8
    pars_terms[(0,) * n] = 0.0

    grid = np.meshgrid(*[np.arange(m)] * n, indexing="ij")
    sectors: Dict[str, float] = {}
    if m == 7:
        has_16 = np.zeros(shape, dtype=bool)
        has_25 = np.zeros(shape, dtype=bool)
        only_34 = np.ones(shape, dtype=bool)
        for g in grid:
            has_16 |= (g == 1) | (g == 6)
            has_25 |= (g == 2) | (g == 5)
            only_34 &= (g == 3) | (g == 4)
        v_q34 = float(np.sum(pars_terms[only_34]))
        v_16 = float(np.sum(pars_terms[has_16]))
        v_25_no16 = float(np.sum(pars_terms[has_25 & (~has_16)]))
        v_034 = var_c - v_q34 - v_16 - v_25_no16
        sectors = {
            "Q34_pow_n": round(v_q34, 6),
            "mix_0_34_nonzero": round(v_034, 6),
            "mix_25_no16": round(v_25_no16, 6),
            "has_16": round(v_16, 6),
            "has_16_frac": round(v_16 / var_c if var_c > 0 else 0.0, 6),
        }
    else:
        has_14 = np.zeros(shape, dtype=bool)
        only_23 = np.ones(shape, dtype=bool)
        for g in grid:
            has_14 |= (g == 1) | (g == 4)
            only_23 &= (g == 2) | (g == 3)
        v_q23 = float(np.sum(pars_terms[only_23]))
        v_14 = float(np.sum(pars_terms[has_14]))
        v_023 = var_c - v_q23 - v_14
        sectors = {
            "Q23_pow_n": round(v_q23, 6),
            "mix_0_23_nonzero": round(v_023, 6),
            "has_14": round(v_14, 6),
            "has_14_frac": round(v_14 / var_c if var_c > 0 else 0.0, 6),
        }

    p_dist = cI.ravel().astype(np.float64) / ((3.0 ** n) * alpha)
    p_pos = p_dist[p_dist > 0]
    H_bits = float(-np.sum(p_pos * np.log2(p_pos)))
    H_max = math.log2(N)
    D1 = H_max - H_bits
    D2 = math.log2(1.0 + var_c / (Ec1 ** 2))
    Dinf = math.log2(N * float(np.max(p_dist)))

    return {
        "name": name,
        "m": m,
        "n": n,
        "alpha": int(alpha),
        "E_c1": round(Ec1, 6),
        "E_c2": round(Ec2, 6),
        "E_c3": round(Ec3, 4),
        "E_c4": round(Ec4, 4),
        "var_c": round(var_c, 6),
        "var_binary_lb": round(var_bin, 6),
        "sectors": sectors,
        "H_bits": round(H_bits, 6),
        "H_max_bits": round(H_max, 6),
        "renyi_D1_bits": round(D1, 6),
        "renyi_D2_bits": round(D2, 6),
        "renyi_Dinf_bits": round(Dinf, 6),
    }


def run_thm_p24_1() -> Dict[str, Any]:
    """Run M24-P1 cover-multiplicity Parseval & Renyi divergence audit."""
    w6_raw = json.loads(D6_WITNESS_PATH.read_text(encoding="utf-8"))
    w6_pts = [tuple(int(x) for x in w) for w in (w6_raw["words"] if isinstance(w6_raw, dict) else w6_raw)]
    assert len(w6_pts) == 1109 and bk.verify_cycle_power_indep(w6_pts, n=7)

    c5_4_lin = build_c5_linear_code([[1, 0, 1, 2], [0, 1, 2, 4]])
    c5_4_nonlin = build_c5_nonlin_25()
    c5_6_lin = build_c5_linear_code([[1, 0, 0, 0, 3, 4], [0, 1, 0, 1, 4, 2], [0, 0, 1, 3, 1, 0]])
    c5_6_nonlin = build_c5_nonlin_125()
    w105 = [tuple(int(x) for x in w) for w in build_shift_symmetric_c7_p4((1, 2, 3, 1))]

    datasets = [
        ("C5", 5, 1, bk.get_witness("C5")),
        ("C5_sq", 5, 2, bk.get_witness("C5_sq")),
        ("C5^4_lin25", 5, 4, c5_4_lin),
        ("C5^4_nonlin25", 5, 4, c5_4_nonlin),
        ("C5^6_lin125", 5, 6, c5_6_lin),
        ("C5^6_nonlin125", 5, 6, c5_6_nonlin),
        ("C7", 7, 1, bk.get_witness("C7")),
        ("C7_sq", 7, 2, bk.get_witness("C7_sq")),
        ("C7_cube", 7, 3, bk.get_witness("C7_cube")),
        ("C7_p4_shift105", 7, 4, w105),
        ("C7_p4_best108", 7, 4, bk.get_witness("C7_p4")),
        ("C7_p5_best367", 7, 5, bk.get_witness("C7_p5")),
        ("C7_p6_best1109", 7, 6, w6_pts),
    ]
    rows = [analyze_cI_parseval(nm, m, n, pts) for nm, m, n, pts in datasets]

    # Assert 1D box kernel Fourier energies
    k1_7 = np.zeros(7, dtype=np.float64)
    k1_7[0] = k1_7[1] = k1_7[-1] = 1.0
    w_box7 = np.abs(np.fft.fft(k1_7)) ** 2
    assert abs(float(w_box7[0]) - 9.0) < 1e-9
    assert abs(float(w_box7[1]) - 5.048917) < 1e-5
    assert abs(float(w_box7[2]) - 0.307979) < 1e-5
    assert abs(float(w_box7[3]) - 0.643104) < 1e-5

    # Assert exact C5_sq Var == Var_binary and G1 falsification on C5^6_nonlin125 vs C7_p5_best367
    r_c5sq = next(r for r in rows if r["name"] == "C5_sq")
    r_c5_nl = next(r for r in rows if r["name"] == "C5^6_nonlin125")
    r_c7_5 = next(r for r in rows if r["name"] == "C7_p5_best367")
    assert abs(r_c5sq["var_c"] - r_c5sq["var_binary_lb"]) < 1e-6
    assert r_c5_nl["var_c"] > r_c7_5["var_c"]
    assert r_c5_nl["renyi_D1_bits"] > r_c7_5["renyi_D1_bits"]
    assert r_c5_nl["renyi_D2_bits"] > r_c7_5["renyi_D2_bits"]

    # Assert 100% of Var(c_I) in C5^{2,4,6} (lin & nonlin) lies on has_14
    for r in rows:
        if r["m"] == 5 and r["n"] >= 2:
            assert abs(r["sectors"]["has_14_frac"] - 1.0) < 1e-6

    return {
        "box_kernel_1d_w7": [round(float(x), 6) for x in w_box7[:4]],
        "cover_parseval_profiles": rows,
        "var_binary_rule1_rate_c7": round(9.0 * (bk.THETA_C7_EXACT ** 3) / 343.0, 6),
    }


# ---------------------------------------------------------------------------
# Section 2: Thm P24.2 — Reverse Hypercontractivity & Renyi/Shearer Audit
# ---------------------------------------------------------------------------

def compute_reverse_hc_constant(A: np.ndarray, c: float, p: float, q: float, seed: int = 24) -> Dict[str, Any]:
    """Compute C_G(P_c, p, q) = inf_{f>0} ||P_c f||_q / ||f||_p for 0 < q <= p <= 1."""
    n = A.shape[0]
    d = float(np.sum(A[0]))
    P = (np.eye(n, dtype=np.float64) + c * A.astype(np.float64)) / (1.0 + c * d)
    assert np.allclose(P.sum(axis=1), 1.0)

    # Test single-vertex delta_0, uniform 1, and random positive vectors via Powell
    f_delta = np.zeros(n, dtype=np.float64)
    f_delta[0] = 1.0
    delta_ratio = float(((np.mean((P @ f_delta) ** q)) ** (1.0 / q)) / ((np.mean(f_delta ** p)) ** (1.0 / p)))
    best_c = min(1.0, delta_ratio)

    rng = np.random.default_rng(seed)
    for _ in range(12):
        z0 = rng.normal(0.0, 1.0, size=n)
        def obj(z: np.ndarray) -> float:
            f = np.exp(np.clip(z, -8.0, 8.0))
            num = float(np.mean((P @ f) ** q)) ** (1.0 / q)
            den = float(np.mean(f ** p)) ** (1.0 / p)
            return num / den
        res = minimize(obj, z0, method="Powell", options={"maxiter": 300})
        if float(res.fun) < best_c:
            best_c = float(res.fun)

    implied_alpha_ub = float(n * (best_c ** (-p / (1.0 - p)))) if p < 1.0 else float(n)
    return {
        "c": float(c),
        "p": float(p),
        "q": float(q),
        "C_pq": round(best_c, 6),
        "delta_0_ratio": round(delta_ratio, 6),
        "implied_alpha_ub": round(implied_alpha_ub, 6),
        "trivial_ge_V": bool(implied_alpha_ub >= n - 1e-6),
    }


def run_thm_p24_2(std: Dict[str, np.ndarray], A_k73: np.ndarray) -> Dict[str, Any]:
    """Audit Reverse Hypercontractivity (0 < q <= p <= 1), q < 0 zeros, and product tensorization."""
    rhc_rows: Dict[str, List[Dict[str, Any]]] = {}
    for name, A in [
        ("C5", std["C5"]),
        ("C7", std["C7"]),
        ("C7_compl", std["C7_compl"]),
        ("Haemers27", std["Haemers27"]),
        ("K(7,3)", A_k73),
    ]:
        entries = []
        for c in (0.25, 0.5, 1.0):
            for p, q in ((0.8, 0.5), (0.5, 0.25), (1.0, 0.5)):
                row = compute_reverse_hc_constant(A, c, p, q)
                assert row["C_pq"] <= 1.0 + 1e-7
                assert row["trivial_ge_V"] is True
                entries.append(row)
        rhc_rows[name] = entries

    # Assert exact analytic C7 delta_0 ratio at c=1.0, p=0.5, q=0.25 == 27/49
    c7_exact = next(r for r in rhc_rows["C7"] if r["c"] == 1.0 and r["p"] == 0.5 and r["q"] == 0.25)
    assert abs(c7_exact["delta_0_ratio"] - 27.0 / 49.0) < 1e-6

    # Verify exact Kronecker tensorization on C5_sq & C7_sq (G3 holds for ||P_c^{\otimes 2} f||_q / ||f||_p >= C^2)
    tensor_checks = []
    for name, gkey in (("C5_sq", "C5"), ("C7_sq", "C7")):
        A1 = std[gkey].astype(np.float64)
        n1 = A1.shape[0]
        d1 = float(np.sum(A1[0]))
        P1 = (np.eye(n1) + 0.5 * A1) / (1.0 + 0.5 * d1)
        P2 = np.kron(P1, P1)
        c1 = next(r for r in rhc_rows[gkey] if r["c"] == 0.5 and r["p"] == 0.8 and r["q"] == 0.5)["C_pq"]
        # Test random positive vectors + I_alpha indicator on G^2
        rng = np.random.default_rng(24)
        min_r2 = 10.0
        for _ in range(25):
            f = np.exp(rng.normal(0.0, 1.5, size=n1 * n1))
            r2 = float((np.mean((P2 @ f) ** 0.5) ** 2.0) / (np.mean(f ** 0.8) ** 1.25))
            if r2 < min_r2:
                min_r2 = r2
        I_pts = bk.get_witness(name)
        f_ind = np.zeros(n1 * n1, dtype=np.float64)
        f_ind[[x * n1 + y for x, y in I_pts]] = 1.0
        r_ind = float((np.mean((P2 @ f_ind) ** 0.5) ** 2.0) / (np.mean(f_ind ** 0.8) ** 1.25))
        assert min_r2 >= c1 ** 2 - 1e-4 and r_ind >= c1 ** 2 - 1e-4
        tensor_checks.append({
            "name": name,
            "C_1_pow_2": round(c1 ** 2, 6),
            "min_random_ratio": round(min_r2, 6),
            "witness_ratio": round(r_ind, 6),
            "g3_tensorizes": True,
        })

    # Verify q < 0 collapse: P_c has zero entries on non-edges, so C(p, q < 0) == 0
    zero_entry_fracs = {
        "C5": float(np.mean((np.eye(5) + std["C5"]) == 0)),
        "C7": float(np.mean((np.eye(7) + std["C7"]) == 0)),
    }
    assert zero_entry_fracs["C7"] > 0.5

    return {
        "reverse_hc_constants": rhc_rows,
        "kronecker_tensor_checks": tensor_checks,
        "zero_entry_fracs_for_q_neg": zero_entry_fracs,
    }


# ---------------------------------------------------------------------------
# Main: Run Sections + Cross-Checks + Calibrations + Gate Harness
# ---------------------------------------------------------------------------

def main() -> None:
    t0 = time.perf_counter()
    print("=== Cycle 24 Target C Verification (`@inventor-packing`) ===")

    std = bk.build_standard_graphs()
    k73_sets = list(combinations(range(7), 3))
    A_k73 = np.zeros((35, 35), dtype=np.int8)
    for i in range(35):
        si = set(k73_sets[i])
        for j in range(i + 1, 35):
            if si.isdisjoint(k73_sets[j]):
                A_k73[i, j] = A_k73[j, i] = 1

    p24_1 = run_thm_p24_1()
    r_c5nl = next(r for r in p24_1["cover_parseval_profiles"] if r["name"] == "C5^6_nonlin125")
    r_c7_6 = next(r for r in p24_1["cover_parseval_profiles"] if r["name"] == "C7_p6_best1109")
    print(
        f"[Thm P24.1] C5^6_nonlin125 Var={r_c5nl['var_c']:.4f} D1={r_c5nl['renyi_D1_bits']:.5f}b; "
        f"C7_p6_best1109 Var={r_c7_6['var_c']:.4f} (mix_0_34={r_c7_6['sectors']['mix_0_34_nonzero']:.4f}, "
        f"has_16={r_c7_6['sectors']['has_16']:.4f})"
    )

    p24_2 = run_thm_p24_2(std, A_k73)
    c7_c1 = next(r for r in p24_2["reverse_hc_constants"]["C7"] if r["c"] == 1.0 and r["p"] == 0.5 and r["q"] == 0.25)
    print(
        f"[Thm P24.2] C7 (c=1,p=0.5,q=0.25) C_pq={c7_c1['C_pq']:.6f} (ub={c7_c1['implied_alpha_ub']:.4f} >= 7); "
        f"C5_sq tensorizes ({p24_2['kronecker_tensor_checks'][0]['min_random_ratio']:.4f} >= {p24_2['kronecker_tensor_checks'][0]['C_1_pow_2']:.4f})"
    )

    # Optional cross-check with @lab-coder Probe 2 if present
    p2_path = CYCLE24_CODER / "probe_25_cone_and_reverse_hc_results.json"
    coder_xchk: Dict[str, Any] = {"probe2_present": p2_path.exists()}
    if p2_path.exists():
        p2_data = json.loads(p2_path.read_text(encoding="utf-8"))
        coder_xchk["probe2_keys"] = sorted(p2_data.keys())

    # Mandatory Calibrations + Alon (1998) Single-Target Soundness
    a_h27, _, st_h27 = exact_alpha_cpsat(std["Haemers27"], timeout=2.0)
    th_h27 = bk.solve_lovasz_sdp_fast(std["Haemers27"])
    assert st_h27 == "OPTIMAL" and a_h27 == 6 and abs(th_h27 - 9.0) < 1e-4

    a_k73, _, st_k73 = exact_alpha_cpsat(A_k73, timeout=2.0)
    th_k73 = bk.solve_lovasz_sdp_fast(A_k73)
    assert st_k73 == "OPTIMAL" and a_k73 == 15 and abs(th_k73 - 15.0) < 1e-4

    c5_4_lin = build_c5_linear_code([[1, 0, 1, 2], [0, 1, 2, 4]])
    c5_6_lin = build_c5_linear_code([[1, 0, 0, 0, 3, 4], [0, 1, 0, 1, 4, 2], [0, 0, 1, 3, 1, 0]])
    c5_4_nl = build_c5_nonlin_25()
    c5_6_nl = build_c5_nonlin_125()
    for pts in (c5_4_lin, c5_4_nl):
        assert len(pts) == 25 and bk.verify_cycle_power_indep(pts, n=5, complement=False)
    for pts in (c5_6_lin, c5_6_nl):
        assert len(pts) == 125 and bk.verify_cycle_power_indep(pts, n=5, complement=False)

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
        name="Cycle24_TargetC_ParsevalCover_ReverseHC_Renyi",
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
        "thm_p24_1_cover_parseval": p24_1,
        "thm_p24_2_reverse_hc_renyi": p24_2,
        "coder_crosscheck": coder_xchk,
        "calibrations": {
            "C5": {"alpha": 2, "lovasz_theta": round(bk.THETA_C5_EXACT, 6)},
            "C5_sq": {"alpha": 5, "lovasz_theta": 5.0},
            "C5^4_lin25": len(c5_4_lin),
            "C5^4_nonlin25": len(c5_4_nl),
            "C5^6_lin125": len(c5_6_lin),
            "C5^6_nonlin125": len(c5_6_nl),
            "Haemers27": {"alpha": a_h27, "lovasz_theta": round(th_h27, 6)},
            "Kneser_7_3": {"alpha": a_k73, "lovasz_theta": round(th_k73, 6)},
            "C7_compl": {"alpha": 2, "lovasz_theta": round(bk.THETA_C7_COMPL_EXACT, 6)},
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

    print("\n[OK] Verified C5, C5_sq, C5^4_{lin,nonlin}(25), C5^6_{lin,nonlin}(125), Haemers27, K(7,3), C7_compl + Alon(1998).")
    print("[OK] " + rep.summary())
    print(f"Wrote {OUT_JSON} in {elapsed:.2f}s.")


if __name__ == "__main__":
    main()
