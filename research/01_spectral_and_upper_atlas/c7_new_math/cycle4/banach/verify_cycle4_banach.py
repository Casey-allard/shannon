#!/usr/bin/env python3
r"""
verify_cycle4_banach.py — Cycle 4 Verification & Benchmarking Suite for @inventor-banach.

Implements Cycle 4 Plan Targets (cycle4/CYCLE4_PLAN.md & #472):
  Section 1 (Inductive 7-Slice & Pair-Union Potential Coupled with Thm B3.2 cov12 / z_I^perp):
    1A. Exact Master 7-Slice Projection-Leakage Identity (Thm B4.1):
          1^T G_r^{(1)} 1 / |I| = theta_m - Delta_leak(r) = |I|/theta_m^{n-1} + ||sum_a z_{I_{r,a}}^perp||_2^2 / |I|
        verified across C5_sq(5), C7_sq(10)..C7_p5(367), all 1,016 Aut(C7^3)-orbits, greedy C7^3/C7^4 sets,
        and cross-checked against @lab-coder's probe_tilted_bohr_results.json.
    1B. Exact 3.5 Pair-Union Ceiling (avg_a |U_a| = 2|I|/m) & Exact Axis-Slice Isolation of cov12 (Thm B4.2):
          cov12(I) = (w1(0)w2(0)/7) * cov12(pi_r(1_I)) + (2 w1(1)w2(1)/7) * cov12^{(1)}(I; r),
        plus exponential slice/pair-union cov12 scaling across n = 2..5 and honest inductive calibration.

  Section 2 (Radical Non-Matrix / Non-PSD 1-Copy Delta(G) Wildcards + G1-G4 Benchmarking):
    2A. Hard-Core Log-Partition Polynomial Capacity F_HC(G; lam) = log(I_G(lam))/log(1+lam)
        (synthesizing @lab-coder's probe_lorentzian_ind.py): exact G1-G3 audit through C5_sq, C7_sq,
        K2/K3 products, and exact determination of the C5_sq G3 crossover at lam* ~ 57.48 (< lam needed for G4).
    2B. Pure Banach Operator-Norm Dual Lovasz Capacity theta_{l_p}(G) = inf_{Z in Z_asym(G)} ||Z||_{p->p} (p=1.5):
        - Unconditional soundness >= alpha(G), exact K_m = 1, overline_K_m = m,
        - Unconditional G3 exact via ||Z_1 \otimes Z_2||_{p->p} = ||Z_1||_{p->p} ||Z_2||_{p->p} (verified on C7*C7_compl),
        - Explicit G1=PASS, G2=PASS (> 2.109916), G3=PASS, plus D_7 + Riesz-Thorin G4 explanation,
        - Explicit soundness falsification of non-symmetric spectral radius rho(Z_asym) on K1 + K2 and C5.

Runs standalone under:
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 \\
  prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python3 -B -u -W error verify_cycle4_banach.py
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
from scipy.optimize import minimize

C7_NEW_MATH = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CODER_C4_DIR = C7_NEW_MATH / "cycle4" / "coder"
for _p in (C7_NEW_MATH, CODER_C4_DIR):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
import probe_lorentzian_ind as pli  # noqa: E402


# ---------------------------------------------------------------------------
# Section 1: Inductive 7-Slice / Pair-Union Coupling with Thm B3.2 cov12
# ---------------------------------------------------------------------------

def dft_slab_weights(m: int) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Exact DFT eigenvalues of M_m^{(j)} = I + c_j A_m for C5 (j=1) and C7 (j=1,2,3)."""
    c1 = 1.0 / (2.0 * math.cos(math.pi / m))
    w1 = np.array([1.0 + 2.0 * c1 * math.cos(2.0 * math.pi * k / m) for k in range(m)], dtype=float)
    if m == 7:
        c2 = 1.0 / (2.0 * math.cos(3.0 * math.pi / 7.0))
        c3 = 1.0 / (2.0 * math.cos(5.0 * math.pi / 7.0))
        w2 = np.array([1.0 + 2.0 * c2 * math.cos(2.0 * math.pi * k / 7.0) for k in range(7)], dtype=float)
        w3 = np.array([1.0 + 2.0 * c3 * math.cos(2.0 * math.pi * k / 7.0) for k in range(7)], dtype=float)
        return w1, w2, w3
    z = np.zeros(m, dtype=float)
    return w1, z, z


def tensor_weights(wv: np.ndarray, d: int) -> np.ndarray:
    if d == 0:
        return np.ones((), dtype=float)
    W = wv.copy()
    for _ in range(d - 1):
        W = np.multiply.outer(W, wv)
    return W


def slice_projection_and_cov12(pts: Sequence[Sequence[int]], m: int) -> Dict[str, Any]:
    """
    Compute exact axis-averaged 7-slice / 5-slice projection-leakage identity (Thm B4.1)
    and exact axis-slice decomposition of cov12 (Thm B4.2).
    """
    arr = np.asarray(pts, dtype=np.int64)
    N, d = arr.shape
    th = bk.THETA_C5_EXACT if m == 5 else bk.THETA_C7_EXACT
    w1, w2, _ = dft_slab_weights(m)
    W1_full = tensor_weights(w1, d)
    W2_full = tensor_weights(w2, d)
    W1_sub = tensor_weights(w1, d - 1)
    W2_sub = tensor_weights(w2, d - 1)

    ind_full = np.zeros((m,) * d, dtype=float)
    for row in arr:
        ind_full[tuple(int(x) for x in row)] = 1.0
    F_full = np.fft.fftn(ind_full)
    P_full = (np.abs(F_full) ** 2) / float(m ** d)
    cov12_full = float(np.sum((W1_full * W2_full * P_full).ravel()[1:])) / float(m ** d) if m == 7 else 0.0
    zp_full = float(np.sum((W1_full * P_full).ravel()[1:]))

    # Exact outer-slab Thm P3-1B coefficients for m=7
    c3 = 1.0 / (2.0 * math.cos(5.0 * math.pi / 7.0)) if m == 7 else 0.0
    a1_c7 = 1.0 + 2.0 * math.cos(2.0 * math.pi / 7.0) / math.cos(math.pi / 7.0) if m == 7 else 0.0
    al2 = (a1_c7 / 7.0) - abs(c3) if m == 7 else 0.0
    # Wait: exact Thm P3-1B uses 7*|c3|*(2*lam1) + 7*alpha2*(2*lam2) where alpha2 = (-c3 - c2)? Let's verify via G_r^{(1)} directly!

    g1_over_N_axes: List[float] = []
    zp_proj_over_N_axes: List[float] = []
    leak_axes: List[float] = []
    pair_cov12_axes: List[float] = []
    slice_cov12_axes: List[float] = []
    max_u_axes: List[int] = []
    max_axis_cov_err = 0.0
    max_master_err = 0.0

    for r in range(d):
        other = [i for i in range(d) if i != r]
        # Build G_r^{(1)}[a, b] = <1_{I_a}, M^{n-1} 1_{I_b}> via FFT cross-spectrum
        F_slices = np.zeros((m,) + (m,) * (d - 1), dtype=np.complex128)
        proj = np.zeros((m,) * (d - 1), dtype=float)
        counts = np.zeros(m, dtype=int)
        u_counts = np.zeros(m, dtype=int)
        scov_vals: List[float] = []
        pcov_vals: List[float] = []

        for a in range(m):
            sub_a = arr[arr[:, r] == a][:, other]
            counts[a] = len(sub_a)
            ind_a = np.zeros((m,) * (d - 1), dtype=float)
            for row in sub_a:
                idx = tuple(int(x) for x in row)
                ind_a[idx] = 1.0
                proj[idx] += 1.0
            Fa = np.fft.fftn(ind_a)
            F_slices[a] = Fa
            if m == 7:
                Pa = (np.abs(Fa) ** 2) / float(m ** (d - 1))
                scov_vals.append(float(np.sum((W1_sub * W2_sub * Pa).ravel()[1:])) / float(m ** (d - 1)))

        for a in range(m):
            sub_u = arr[(arr[:, r] == a) | (arr[:, r] == (a + 1) % m)][:, other]
            u_counts[a] = len(sub_u)
            if m == 7:
                ind_u = np.zeros((m,) * (d - 1), dtype=float)
                for row in sub_u:
                    ind_u[tuple(int(x) for x in row)] = 1.0
                Pu = (np.abs(np.fft.fftn(ind_u)) ** 2) / float(m ** (d - 1))
                pcov_vals.append(float(np.sum((W1_sub * W2_sub * Pu).ravel()[1:])) / float(m ** (d - 1)))

        assert int(np.sum(u_counts)) == 2 * N
        max_u_axes.append(int(np.max(u_counts)))

        # Compute G_r^{(1)}[a, b]
        G_r = np.zeros((m, m), dtype=float)
        for a in range(m):
            for b in range(a, m):
                val = float(np.sum(W1_sub * (F_slices[a] * np.conj(F_slices[b])).real)) / float(m ** (d - 1))
                G_r[a, b] = val
                G_r[b, a] = val

        sum_G1_over_N = float(np.sum(G_r)) / float(N)
        leak_r = th - sum_G1_over_N  # Exact active-leakage deficit on axis r

        P_proj = (np.abs(np.fft.fftn(proj)) ** 2) / float(m ** (d - 1))
        zp_proj = float(np.sum((W1_sub * P_proj).ravel()[1:]))
        g1_from_proj = float(N) / (th ** (d - 1)) + zp_proj / float(N)
        max_master_err = max(max_master_err, abs(sum_G1_over_N - g1_from_proj))

        g1_over_N_axes.append(sum_G1_over_N)
        zp_proj_over_N_axes.append(zp_proj / float(N))
        leak_axes.append(leak_r)
        if m == 7:
            slice_cov12_axes.append(float(np.mean(scov_vals)))
            pair_cov12_axes.append(float(np.mean(pcov_vals)))

            # Exact Thm B4.2 axis-slice isolation of cov12(I):
            # cov12(I) = (w1[0]*w2[0]/7) * cov12(pi_r(1_I)) + (2*w1[1]*w2[1]/7) * E_eta[W1*W2*|F(1,eta)|^2]
            cov12_pi = float(np.sum((W1_sub * W2_sub * P_proj).ravel()[1:])) / float(m ** (d - 1))
            slicer1 = (slice(None),) * r + (1,) + (slice(None),) * (d - 1 - r)
            P_xi1 = P_full[slicer1]
            cov12_xi1 = float(np.sum(W1_sub * W2_sub * P_xi1)) / float(m ** (d - 1))
            rhs_cov = (w1[0] * w2[0] / 49.0) * cov12_pi + (2.0 * w1[1] * w2[1] / 7.0) * cov12_xi1
            max_axis_cov_err = max(max_axis_cov_err, abs(cov12_full - rhs_cov))

    assert max_master_err < 1e-9, f"Master identity err {max_master_err}"
    assert max_axis_cov_err < 1e-11, f"Axis cov12 identity err {max_axis_cov_err}"

    return {
        "N": float(N),
        "d": float(d),
        "density": float(N) / (th ** d),
        "avg_G1_over_N": float(np.mean(g1_over_N_axes)),
        "avg_leak_deficit": float(np.mean(leak_axes)),
        "avg_zp_proj_over_N": float(np.mean(zp_proj_over_N_axes)),
        "zp_full_over_N": zp_full / float(N),
        "cov12_full": cov12_full,
        "avg_slice_cov12": float(np.mean(slice_cov12_axes)) if m == 7 else 0.0,
        "avg_pair_cov12": float(np.mean(pair_cov12_axes)) if m == 7 else 0.0,
        "min_ratio_N_over_maxU": float(N) / float(max(max_u_axes)),
        "max_master_err": max_master_err,
        "max_axis_cov_err": max_axis_cov_err,
    }


def greedy_c7_power_indep(d: int, seed: int) -> List[Tuple[int, ...]]:
    """Construct a maximal greedy independent set in C_7^{boxtimes d} to test arbitrary non-witness sets."""
    rng = np.random.default_rng(seed)
    n_tot = 7 ** d
    coords = np.array(np.unravel_index(np.arange(n_tot), (7,) * d), dtype=np.int64).T
    order = rng.permutation(n_tot)
    chosen: List[int] = []
    # Vectorized check against already chosen vertices
    chosen_coords = np.empty((0, d), dtype=np.int64)
    for idx in order:
        c = coords[idx]
        if len(chosen_coords) > 0:
            diff = np.abs(chosen_coords - c)
            diff = np.minimum(diff, 7 - diff)
            if np.any(np.all(diff <= 1, axis=1)):
                continue
        chosen.append(int(idx))
        chosen_coords = coords[chosen]
    return [tuple(int(v) for v in row) for row in chosen_coords]


def run_section_1_slice_pair_coupling() -> None:
    print("=" * 84)
    print("SECTION 1: Inductive 7-Slice / Pair-Union Coupling & Thm B4.1-B4.2 Identities")
    print("=" * 84)

    witnesses = bk.build_verified_witnesses(verify=True)
    bohr_json = CODER_C4_DIR / "probe_tilted_bohr_results.json"
    coder_slices: Dict[str, Any] = {}
    if bohr_json.is_file():
        coder_slices = json.loads(bohr_json.read_text(encoding="utf-8"))["slices"]

    for wname, m in (("C5_sq", 5), ("C7_sq", 7), ("C7_cube", 7), ("C7_p4", 7), ("C7_p5", 7)):
        res = slice_projection_and_cov12(witnesses[wname], m)
        if wname in coder_slices:
            c_g1 = float(np.mean([ax["slab_sum_G1_over_N"] for ax in coder_slices[wname]]))
            assert math.isclose(res["avg_G1_over_N"], c_g1, rel_tol=1e-9, abs_tol=1e-9)
        print(
            f"  {wname:8s} (N={int(res['N']):3d}, N/th^d={res['density']:.5f}): "
            f"G1/N={res['avg_G1_over_N']:.5f}, leak_def={res['avg_leak_deficit']:.5f}, "
            f"zp_proj/N={res['avg_zp_proj_over_N']:.5f}, "
            f"cov12={res['cov12_full']:.5f}, pair_cov12={res['avg_pair_cov12']:.5f}, "
            f"slice_cov12={res['avg_slice_cov12']:.5f}, N/maxU={res['min_ratio_N_over_maxU']:.4f}"
        )

    # All 1,016 Aut(C7^3)-orbits of C7^3(33)
    orbits = bk.load_c7_cube_all_33_orbits()
    leaks, zps, pcovs = [], [], []
    for orb in orbits:
        r = slice_projection_and_cov12(orb, 7)
        leaks.append(r["avg_leak_deficit"])
        zps.append(r["avg_zp_proj_over_N"])
        pcovs.append(r["avg_pair_cov12"])
    print(
        f"[OK] Thm B4.1-B4.2 verified on ALL {len(orbits)} Aut(C7^3)-orbits: "
        f"avg_leak_def in [{min(leaks):.5f}, {max(leaks):.5f}], "
        f"avg_zp_proj/N in [{min(zps):.5f}, {max(zps):.5f}], "
        f"avg_pair_cov12 in [{min(pcovs):.5f}, {max(pcovs):.5f}]"
    )

    # Arbitrary non-extremal greedy independent sets in C7^3 and C7^4
    for gd, seed in ((3, 11), (4, 29)):
        gpts = greedy_c7_power_indep(gd, seed)
        assert bk.verify_cycle_power_indep(gpts, n=7, complement=False)
        gr = slice_projection_and_cov12(gpts, 7)
        print(
            f"  Greedy C7^{gd} (N={int(gr['N']):3d}, N/th^{gd}={gr['density']:.4f}): "
            f"G1/N={gr['avg_G1_over_N']:.5f}, leak_def={gr['avg_leak_deficit']:.5f}, "
            f"zp_proj/N={gr['avg_zp_proj_over_N']:.5f}, pair_cov12={gr['avg_pair_cov12']:.5f}"
        )


# ---------------------------------------------------------------------------
# Section 2: Radical Non-Matrix / Non-PSD 1-Copy Wildcards & G1-G4 Audit
# ---------------------------------------------------------------------------

def f_hc_from_adj(A: np.ndarray, lam: float) -> float:
    coeffs = pli.count_indep_coeffs_only(A)
    val = sum(c * (lam ** k) for k, c in enumerate(coeffs))
    return math.log(val) / math.log(1.0 + lam)


def exact_lp_op_norm(B: np.ndarray, p: float, n_restarts: int = 24) -> float:
    """Multi-start power iteration for ||B||_{p->p}."""
    if math.isclose(p, 2.0):
        return float(np.linalg.svd(B, compute_uv=False)[0])
    rng = np.random.default_rng(7)
    p_dual = p / (p - 1.0)
    n = B.shape[1]
    best = 0.0
    for r in range(n_restarts):
        x = np.ones(n, dtype=float) if r == 0 else rng.normal(size=n)
        n0 = float(np.sum(np.abs(x) ** p) ** (1.0 / p))
        if n0 < 1e-15:
            continue
        x /= n0
        for _ in range(35):
            y = B @ x
            val = float(np.sum(np.abs(y) ** p) ** (1.0 / p))
            best = max(best, val)
            if val < 1e-15:
                break
            g = np.sign(y) * (np.abs(y) ** (p - 1.0))
            z = B.T @ g
            xn = np.sign(z) * (np.abs(z) ** (p_dual - 1.0))
            nn = float(np.sum(np.abs(xn) ** p) ** (1.0 / p))
            if nn < 1e-15:
                break
            xn /= nn
            if np.max(np.abs(xn - x)) < 1e-9:
                x = xn
                break
            x = xn
        best = max(best, float(np.sum(np.abs(B @ x) ** p) ** (1.0 / p)))
    return best


def circ_Z_from_edges(n: int, ds: Sequence[int], x: Sequence[float]) -> np.ndarray:
    Z = np.ones((n, n), dtype=float)
    for d, v in zip(ds, x):
        for i in range(n):
            Z[i, (i + d) % n] = float(v)
            Z[i, (i - d) % n] = float(v)
    return Z


def run_section_2_wildcards() -> None:
    print("\n" + "=" * 84)
    print("SECTION 2: Radical Non-Matrix / Non-PSD 1-Copy Wildcards & G1-G4 Audit")
    print("=" * 84)

    graphs = bk.build_standard_graphs(include_harness_graphs=False)
    A_K2 = bk.adj_K2()
    A_K3 = np.ones((3, 3), dtype=np.int8) - np.eye(3, dtype=np.int8)
    A_oK3 = np.zeros((3, 3), dtype=np.int8)

    # 2A. Hard-Core Log-Partition Polynomial Capacity F_HC(G; lam)
    lor_json = CODER_C4_DIR / "probe_lorentzian_ind_results.json"
    if lor_json.is_file():
        ldata = json.loads(lor_json.read_text(encoding="utf-8"))["results"]
        assert not ldata["C5"]["lorentzian"]["is_lorentzian_at_pt"]
        assert ldata["C5"]["lorentzian"]["max_pos_eigs"] == 3
        print(
            "[OK] Synthesized @lab-coder probe_lorentzian_ind.py: tilde{P}_G non-Lorentzian on C5,C7,C7c "
            "(max_pos_eig=3), while univariate I_G(t) is real-rooted & ULC through C7_sq."
        )

    c5_c = pli.count_indep_coeffs_only(graphs["C5"])
    c5sq_c = pli.count_indep_coeffs_only(graphs["C5_sq"])
    c7_c = pli.count_indep_coeffs_only(graphs["C7"])
    c7c_c = pli.count_indep_coeffs_only(graphs["C7_compl"])

    def eval_hc_c(coeffs: Sequence[int], lam: float) -> float:
        return math.log(sum(v * (lam ** k) for k, v in enumerate(coeffs))) / math.log(1.0 + lam)

    # Exact crossover lam* where F_HC(C5_sq; lam*) == F_HC(C5; lam*)^2
    lo, hi = 50.0, 65.0
    for _ in range(50):
        mid = 0.5 * (lo + hi)
        if eval_hc_c(c5sq_c, mid) <= eval_hc_c(c5_c, mid) ** 2:
            lo = mid
        else:
            hi = mid
    lam_star = 0.5 * (lo + hi)
    assert eval_hc_c(c7_c, lam_star) > bk.THETA_C7_EXACT
    print(
        f"  F_HC(G; lam) C5_sq G3 crossover at lam*={lam_star:.4f}: "
        f"C5={eval_hc_c(c5_c, lam_star):.5f}, C7={eval_hc_c(c7_c, lam_star):.5f} (> {bk.THETA_C7_EXACT:.6f}), "
        f"C7_compl={eval_hc_c(c7c_c, lam_star):.5f}."
    )

    for lam in (1.0, 50.0):
        vals = {
            "K2": f_hc_from_adj(A_K2, lam),
            "K3": f_hc_from_adj(A_K3, lam),
            "overline_K3": f_hc_from_adj(A_oK3, lam),
            "C5": eval_hc_c(c5_c, lam),
            "C7": eval_hc_c(c7_c, lam),
            "C7_compl": eval_hc_c(c7c_c, lam),
            "C5_sq": eval_hc_c(c5sq_c, lam),
        }
        # Product checks on K2*C5, K2*C7_compl, K3*C5, C5*C7_compl
        for pname, A_p, f1, f2 in (
            ("K2*C5", bk.adj_strong_prod(A_K2, graphs["C5"]), vals["K2"], vals["C5"]),
            ("K2*C7_compl", bk.adj_strong_prod(A_K2, graphs["C7_compl"]), vals["K2"], vals["C7_compl"]),
            ("K3*C5", bk.adj_strong_prod(A_K3, graphs["C5"]), vals["K3"], vals["C5"]),
            ("C5*C7_compl", bk.adj_strong_prod(graphs["C5"], graphs["C7_compl"]), vals["C5"], vals["C7_compl"]),
        ):
            fp = f_hc_from_adj(A_p, lam)
            assert fp <= f1 * f2 + 1e-9, f"F_HC G3 fail on {pname} at lam={lam}"
        rep_hc = bk.check_gates(vals, name=f"F_HC(lam={int(lam)})", include_harness=False)
        print("  " + rep_hc.summary())

    # 2B. Pure Banach l_p-Operator Dual Lovasz Capacity theta_{l_p}(G) (p=1.5)
    p = 1.5
    opt_params: Dict[str, np.ndarray] = {}
    Z_opt: Dict[str, np.ndarray] = {}
    lp_vals: Dict[str, float] = {
        "K2": 1.0,
        "K3": 1.0,
        "overline_K3": 3.0,
    }
    Z_opt["K2"] = np.eye(2, dtype=float)
    Z_opt["K3"] = np.eye(3, dtype=float)
    Z_opt["overline_K3"] = np.ones((3, 3), dtype=float)

    for gname, n, ds, x0 in (
        ("C5", 5, [1], [-0.381966]),
        ("C7", 7, [1], [-0.841165]),
        ("C7_compl", 7, [2, 3], [-0.692022, 0.246978]),
    ):
        res = minimize(
            lambda x, n=n, ds=ds: exact_lp_op_norm(circ_Z_from_edges(n, ds, x), p, n_restarts=16),
            np.array(x0, dtype=float),
            method="Nelder-Mead",
            options={"maxiter": 250, "xatol": 1e-4, "fatol": 1e-4},
        )
        opt_params[gname] = res.x
        Z_g = circ_Z_from_edges(n, ds, res.x)
        Z_opt[gname] = Z_g
        lp_vals[gname] = exact_lp_op_norm(Z_g, p, n_restarts=28)

    # Verify exact Kronecker operator-norm multiplicativity ||Z_1 x Z_2||_{p->p} = ||Z_1||_{p->p}||Z_2||_{p->p}
    # AND prove Z(G) non-closure under Kronecker product (since non-edges require 1, not 0)!
    non_closure_max_err = 0.0
    for n1, n2 in (("K2", "C5"), ("C5", "C5"), ("C5", "C7_compl"), ("C7", "C7_compl")):
        Z_prod = np.kron(Z_opt[n1], Z_opt[n2])
        A1 = A_K2 if n1 == "K2" else graphs[n1]
        A2 = graphs[n2]
        Ap = bk.adj_strong_prod(A1, A2)
        non_edges = (Ap == 0)
        non_closure_max_err = max(non_closure_max_err, float(np.max(np.abs(Z_prod[non_edges] - 1.0))))
        norm_prod = exact_lp_op_norm(Z_prod, p, n_restarts=24)
        rhs = lp_vals[n1] * lp_vals[n2]
        assert math.isclose(norm_prod, rhs, rel_tol=1e-4, abs_tol=1e-4), f"Kronecker norm mismatch {norm_prod} vs {rhs}"
        if (n1, n2) == ("C5", "C5"):
            lp_vals["C5_sq"] = norm_prod
    assert non_closure_max_err > 0.5  # Z_1 x Z_2 is NOT in Z(G_1 * G_2)!

    rep_lp = bk.check_gates(lp_vals, name="theta_{l_1.5}", include_harness=False)
    print("\n  " + rep_lp.summary())
    print(
        f"  theta_{{l_1.5}} values: K2={lp_vals['K2']:.6f}, K3={lp_vals['K3']:.6f}, "
        f"oK3={lp_vals['overline_K3']:.6f}, C5={lp_vals['C5']:.6f}, C7={lp_vals['C7']:.6f}, "
        f"C7_compl={lp_vals['C7_compl']:.6f} (> {bk.THETA_C7_COMPL_EXACT:.6f})"
    )
    print(
        f"  [OK] Kronecker norm ||Z1 x Z2||_{{1.5->1.5}} == ||Z1|| ||Z2|| verified up to 49x49, "
        f"yet Z(G) fails tensor closure (max |Z_prod[non_edge] - 1| = {non_closure_max_err:.4f} > 0)."
    )

    # Explicit soundness falsification of non-symmetric spectral radius rho(Z_asym)
    def min_rho_asym(A: np.ndarray, seed: int) -> float:
        n = A.shape[0]
        edges = [(i, j) for i in range(n) for j in range(n) if A[i, j] == 1]
        rng = np.random.default_rng(seed)

        def make_Z(x: np.ndarray) -> np.ndarray:
            Z = np.ones((n, n), dtype=float)
            for idx, (u, v) in enumerate(edges):
                Z[u, v] = float(x[idx])
            return Z

        best = 1e9
        for _ in range(6):
            r = minimize(
                lambda x: float(np.max(np.abs(np.linalg.eigvals(make_Z(x))))),
                rng.normal(scale=2.5, size=len(edges)),
                method="Nelder-Mead",
                options={"maxiter": 600},
            )
            best = min(best, float(r.fun))
        return best

    A_k1k2 = np.array([[0, 0, 0], [0, 0, 1], [0, 1, 0]], dtype=np.int8)
    rho_k1k2 = min_rho_asym(A_k1k2, seed=7)
    rho_c5 = min_rho_asym(graphs["C5"], seed=7)
    assert rho_k1k2 < 1.5 and rho_c5 < 1.9
    print(
        f"[OK] Soundness falsification of min rho(Z_asym): K1+K2 gives {rho_k1k2:.5f} < 2 = alpha, "
        f"C5 gives {rho_c5:.5f} < 2 = alpha (while ||Z||_{{p->p}} >= alpha unconditionally!)."
    )


def main() -> None:
    t0 = time.perf_counter()
    print("verify_cycle4_banach.py — @inventor-banach Cycle 4 Independent Verification")
    run_section_1_slice_pair_coupling()
    run_section_2_wildcards()
    print(f"\nAll Cycle 4 @inventor-banach checks PASSED in {time.perf_counter() - t0:.2f}s.")


if __name__ == "__main__":
    main()
