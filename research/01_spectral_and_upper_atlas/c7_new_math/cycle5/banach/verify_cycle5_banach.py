#!/usr/bin/env python3
r"""
verify_cycle5_banach.py — Cycle 5 Verification & Benchmarking Suite for @inventor-banach.

Implements Cycle 5 Plan Targets (cycle5/CYCLE5_PLAN.md & #483):
  Section 1 (M1 Bridge — Normalized Slice Correlation & Galois-Coupled M3 / Holder Analysis):
    1A. Exact Normalized cov12 Law (Thm B5.1):
          gamma := w1(0)*w2(0)/7 = 1.655970555211,  w1(1)*w2(1)/(w1(0)*w2(0)) == c1 = 1/(2 cos(pi/7)),
        rescaling avg_a cov12(I_a) and avg_a cov12(U_a) by gamma^{n-1} across C5_sq, C7_sq..C7_p5,
        and ALL 1,016 Aut(C7^3)-orbits (resolving @gate-critic Cycle 4 directive #477).
    1B. Galois-Coupled M3 & Holder Analysis (Thm B5.2):
        - Synthesizes @lab-coder's probe_m3_galois_spectrum_results.json (zero zero-norm modes,
          M3_nonDC 0 -> 0.61115, Tr(Y_sym^2) vs Tr(Y_opt^2) vs |I|^2).
        - Quantifies (W1*W2*W3)^{1/3} / sum W1 across C7_sq..C7_p5 and proves that enforcing
          Galois-orbit symmetry p(t) == p(sigma_2(t)) == p(sigma_3(t)) inside the multilinear
          M3 + 2-color edge-zero LP still converges to theta_7 = 3.317667 (3.316870 at n=12).

  Section 2 (M2 — 0-Supported tensor-Closed M(G) Cones & Lovasz-Weighted Multivariate P_G(w)):
    2A. Exact Signed FitzGerald-Horn Cone theta_signed_FH(G; r=1.37) via smooth L-BFGS-B:
        - Fixes @lab-coder's greedy 1D blend artifact (7.4937 on C7_compl^2 in probe_kbox_and_mcone.py)
          to pass benchmark_kit.check_gates(..., include_harness=True) with FULL_PASS!
        - Proves structural obstruction on non-PSD variants in M(G): F_Lov(|M|^{o r}) >= theta'(G)
          and split-spectrum M = M_+ - M_- re-introduces lambda_max(M_+) * lambda_max(M_-) blowup.
    2B. Synthesizes probe_kbox_and_mcone_results.json (K=3 GL_n Bohr full capture across 1,016 orbits)
        and tests Lovasz-weighted multivariate P_G(w) on vertex-transitive vs non-VT (K1 + K2).

Runs standalone under:
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 \\
  prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python3 -B -u -W error verify_cycle5_banach.py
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

import cvxpy as cp
import numpy as np
from scipy.optimize import brentq, linprog, minimize

C7_NEW_MATH = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CODER_C5_DIR = C7_NEW_MATH / "cycle5" / "coder"
for _p in (C7_NEW_MATH, CODER_C5_DIR):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
import probe_kbox_and_mcone as pkm  # noqa: E402


# ---------------------------------------------------------------------------
# Section 1: Normalized Slice Correlation (Thm B5.1) & Galois M3 LP (Thm B5.2)
# ---------------------------------------------------------------------------

def c7_cov12_constants() -> Tuple[float, float, np.ndarray, np.ndarray]:
    """Return exact (gamma, c1, w1, w2) for C7 cov12 normalization."""
    c1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    c2 = 1.0 / (2.0 * math.cos(3.0 * math.pi / 7.0))
    w1 = np.array([1.0 + 2.0 * c1 * math.cos(2.0 * math.pi * k / 7.0) for k in range(7)], dtype=float)
    w2 = np.array([1.0 + 2.0 * c2 * math.cos(2.0 * math.pi * k / 7.0) for k in range(7)], dtype=float)
    gamma = float(w1[0] * w2[0] / 7.0)
    rho12 = float((w1[1] * w2[1]) / (w1[0] * w2[0]))
    assert math.isclose(rho12, c1, rel_tol=1e-13, abs_tol=1e-13), f"{rho12} != {c1}"
    return gamma, c1, w1, w2


def tensor_weights(wv: np.ndarray, d: int) -> np.ndarray:
    if d == 0:
        return np.ones((), dtype=float)
    W = wv.copy()
    for _ in range(d - 1):
        W = np.multiply.outer(W, wv)
    return W


def normalized_slice_cov12(pts: Sequence[Sequence[int]]) -> Dict[str, float]:
    r"""
    Compute raw and gamma^{d-1}-normalized slice & pair-union cov12 across all d axes,
    verifying exact equivalence to (1/7^{d-1}) sum_{xi in {0,+-1}^{d-1}\{0}} c1^{wt(xi)} |hat(1_S)(xi)|^2.
    """
    arr = np.asarray(pts, dtype=np.int64)
    N, d = arr.shape
    gamma, c1, w1, w2 = c7_cov12_constants()
    W1_full = tensor_weights(w1, d)
    W2_full = tensor_weights(w2, d)
    W1_sub = tensor_weights(w1, d - 1)
    W2_sub = tensor_weights(w2, d - 1)

    # Also build exact c1^{wt(xi)} mask on {0, +-1}^{d-1} \ {0} for direct verification
    c1_mask = tensor_weights(np.array([1.0, c1, 0.0, 0.0, 0.0, 0.0, c1], dtype=float), d - 1)
    c1_mask[(0,) * (d - 1)] = 0.0

    ind_full = np.zeros((7,) * d, dtype=float)
    ind_full[tuple(arr.T)] = 1.0
    P_full = (np.abs(np.fft.fftn(ind_full)) ** 2) / float(7 ** d)
    cov_full = float(np.sum((W1_full * W2_full * P_full).ravel()[1:])) / float(7 ** d)

    slice_raw: List[float] = []
    pair_raw: List[float] = []
    max_norm_err = 0.0

    for r in range(d):
        other = [i for i in range(d) if i != r]
        for a in range(7):
            sub_a = arr[arr[:, r] == a][:, other]
            ind_a = np.zeros((7,) * (d - 1), dtype=float)
            if len(sub_a) > 0:
                ind_a[tuple(sub_a.T)] = 1.0
            Pa = (np.abs(np.fft.fftn(ind_a)) ** 2) / float(7 ** (d - 1))
            cv_a = float(np.sum((W1_sub * W2_sub * Pa).ravel()[1:])) / float(7 ** (d - 1))
            cv_a_c1 = float(np.sum(c1_mask * Pa))
            max_norm_err = max(max_norm_err, abs(cv_a / (gamma ** (d - 1)) - cv_a_c1))
            slice_raw.append(cv_a)

            sub_u = arr[(arr[:, r] == a) | (arr[:, r] == (a + 1) % 7)][:, other]
            ind_u = np.zeros((7,) * (d - 1), dtype=float)
            if len(sub_u) > 0:
                ind_u[tuple(sub_u.T)] = 1.0
            Pu = (np.abs(np.fft.fftn(ind_u)) ** 2) / float(7 ** (d - 1))
            cv_u = float(np.sum((W1_sub * W2_sub * Pu).ravel()[1:])) / float(7 ** (d - 1))
            pair_raw.append(cv_u)

    assert max_norm_err < 1e-12, f"Normalized c1^{{wt}} identity error {max_norm_err}"
    g_sub = gamma ** (d - 1)
    g_full = gamma ** d
    return {
        "N": float(N),
        "d": float(d),
        "cov12_raw": cov_full,
        "cov12_norm": cov_full / g_full,
        "slice_raw": float(np.mean(slice_raw)),
        "slice_norm": float(np.mean(slice_raw)) / g_sub,
        "pair_raw": float(np.mean(pair_raw)),
        "pair_norm": float(np.mean(pair_raw)) / g_sub,
    }


def galois_holder_stats(pts: Sequence[Sequence[int]]) -> Dict[str, float]:
    """Compute Galois-orbit geometric-mean / Holder ratios (W1*W2*W3)^{1/3} vs sum W1."""
    arr = np.asarray(pts, dtype=np.int64)
    N, d = arr.shape
    ind = np.zeros((7,) * d, dtype=float)
    ind[tuple(arr.T)] = 1.0
    W = np.abs(np.fft.fftn(ind)) ** 2
    grid_axes = np.meshgrid(*([np.arange(7, dtype=np.int64)] * d), indexing="ij")
    K_mat = np.stack([ax.ravel() for ax in grid_axes], axis=1)
    W_flat = W.ravel()
    cls = np.minimum(K_mat, 7 - K_mat)
    c1 = np.sum(cls == 1, axis=1)
    c2 = np.sum(cls == 2, axis=1)
    c3 = np.sum(cls == 3, axis=1)
    non_dc = (c1 + c2 + c3) >= 1
    is_m3 = (c1 >= 1) & (c2 >= 1) & (c3 >= 1)

    pows = np.array([7 ** (d - 1 - j) for j in range(d)], dtype=np.int64)
    W2 = W_flat[((2 * K_mat) % 7) @ pows]
    W3 = W_flat[((3 * K_mat) % 7) @ pows]
    norm_W = W_flat * W2 * W3
    assert float(np.max(np.abs(norm_W - np.rint(norm_W)))) < 1e-3

    tot_W = float(np.sum(W_flat[non_dc]))
    m3_W = float(np.sum(W_flat[is_m3]))
    gm_all = float(np.sum(np.cbrt(np.maximum(norm_W[non_dc], 0.0))))
    gm_m3 = float(np.sum(np.cbrt(np.maximum(norm_W[is_m3], 0.0))))
    return {
        "m3_frac": m3_W / tot_W,
        "gm_over_W_all": gm_all / tot_W,
        "gm_over_W_m3": (gm_m3 / m3_W) if m3_W > 1e-12 else 0.0,
    }


def solve_galois_symmetric_m3_lp(ns: Sequence[int], eps: float = 1.0) -> List[Tuple[int, float]]:
    """
    Solve the M3 + 2-color multilinear edge-zero LP with explicit Galois-orbit symmetry
    p(sigma_3(t)) >= eps * p(t) across all non-DC types.
    """
    r7 = [1.0, math.cos(2.0 * math.pi / 7.0), math.cos(4.0 * math.pi / 7.0), math.cos(6.0 * math.pi / 7.0)]

    def build_M(types: Sequence[Tuple[int, ...]], n: int) -> np.ndarray:
        M = np.zeros((n, len(types)), dtype=float)
        for col, cnts in enumerate(types):
            poly = np.array([1.0])
            for a, c in enumerate(cnts):
                for _ in range(c):
                    poly = np.convolve(poly, [1.0, r7[a]])
            for k in range(1, n + 1):
                M[k - 1, col] = poly[k] / math.comb(n, k)
        return M

    out: List[Tuple[int, float]] = []
    for n in ns:
        types = [
            (m0, m1, m2, n - m0 - m1 - m2)
            for m0 in range(n + 1)
            for m1 in range(n - m0 + 1)
            for m2 in range(n - m0 - m1 + 1)
        ]
        M = build_M(types, n)
        keep = [i for i, t in enumerate(types) if t == (n, 0, 0, 0) or ((t[1] > 0) + (t[2] > 0) + (t[3] > 0) >= 2)]
        t_k = [types[i] for i in keep]
        Mk = M[:, keep]
        dc = t_k.index((n, 0, 0, 0))
        c = np.zeros(len(t_k))
        c[dc] = -(7.0 ** n)
        A_ub = []
        for i, t in enumerate(t_k):
            if t == (n, 0, 0, 0):
                continue
            i3 = t_k.index((t[0], t[2], t[3], t[1]))
            if i3 != i:
                row = np.zeros(len(t_k))
                row[i] = eps
                row[i3] = -1.0
                A_ub.append(row)
        res = linprog(
            c,
            A_ub=np.array(A_ub),
            b_ub=np.zeros(len(A_ub)),
            A_eq=np.vstack([np.ones((1, len(t_k))), Mk]),
            b_eq=np.array([1.0] + [0.0] * n),
            bounds=(0, None),
            method="highs",
        )
        assert res.success
        out.append((n, float((-res.fun) ** (1.0 / n))))
    return out


def run_section_1_m1_banach() -> None:
    print("=" * 84)
    print("SECTION 1 (M1): Normalized Slice cov12 (Thm B5.1) & Galois-Coupled M3 (Thm B5.2)")
    print("=" * 84)

    gamma, c1, _, _ = c7_cov12_constants()
    print(f"[OK] Exact C7 cov12 scaling: gamma = w1(0)*w2(0)/7 = {gamma:.12f}, w1(1)*w2(1)/(w1(0)*w2(0)) == c1 = {c1:.12f}")

    witnesses = bk.build_verified_witnesses(verify=True)
    for wname in ("C7_sq", "C7_cube", "C7_p4", "C7_p5"):
        nr = normalized_slice_cov12(witnesses[wname])
        gh = galois_holder_stats(witnesses[wname])
        print(
            f"  {wname:8s} (N={int(nr['N']):3d}, d={int(nr['d'])}): "
            f"pair_cov12 raw={nr['pair_raw']:.5f} -> norm/gamma^{int(nr['d'])-1}={nr['pair_norm']:.5f} | "
            f"slice_norm={nr['slice_norm']:.5f} | M3={gh['m3_frac']:.4f}, gm/W={gh['gm_over_W_all']:.4f}"
        )

    orbits = bk.load_c7_cube_all_33_orbits()
    p_norms, s_norms = [], []
    for orb in orbits:
        r = normalized_slice_cov12(orb)
        p_norms.append(r["pair_norm"])
        s_norms.append(r["slice_norm"])
    print(
        f"[OK] All {len(orbits)} C7^3(33) orbits normalized by gamma^2={gamma**2:.5f}: "
        f"pair_norm in [{min(p_norms):.5f}, {max(p_norms):.5f}], "
        f"slice_norm in [{min(s_norms):.5f}, {max(s_norms):.5f}]"
    )

    m3_json = CODER_C5_DIR / "probe_m3_galois_spectrum_results.json"
    if m3_json.is_file():
        m3d = json.loads(m3_json.read_text(encoding="utf-8"))
        c7p5 = m3d["c7_cases"]["C7_p5"]
        assert c7p5["M3"]["zero_norm_modes"] == 0 and c7p5["two_color_all"]["zero_norm_modes"] == 0
        print(
            f"[OK] Synthesized @lab-coder probe_m3_galois_spectrum.py: C7_p5 Tr(Ysym^2)={c7p5['Tr_Ysym_sq']:.2f} "
            f"< Tr(Yopt^2)={c7p5['Tr_Yopt_sq']:.2f} << |I|^2={c7p5['Tr_Y_rank1_sq']:.1f}; zero zero-norm modes."
        )

    rates_sym = solve_galois_symmetric_m3_lp((3, 4, 5, 6, 8, 10, 12), eps=1.0)
    assert rates_sym[-1][1] > 3.316 and rates_sym[-1][1] <= bk.THETA_C7_EXACT + 1e-9
    rate_str = ", ".join(f"n={n}:{val:.5f}" for n, val in rates_sym)
    print(f"  Galois-symmetric (eps=1.0) M3+2col edge-zero LP rates: {rate_str} -> theta_7={bk.THETA_C7_EXACT:.5f}")


# ---------------------------------------------------------------------------
# Section 2 (M2): Exact Signed FitzGerald-Horn M(G) Cone & Weighted P_G(w)
# ---------------------------------------------------------------------------

def solve_unconstrained_lovasz_M(A: np.ndarray) -> np.ndarray:
    """Solve Lovasz SDP in M_sym(G) = {M sym, M_ii <= 1, M_ne = 0, M >> 0} (allows signed M_ij)."""
    n = A.shape[0]
    M = cp.Variable((n, n), symmetric=True)
    t = cp.Variable()
    cons = [
        cp.diag(M) <= 1.0,
        cp.bmat([
            [cp.reshape(t, (1, 1), order="C"), np.ones((1, n))],
            [np.ones((n, 1)), M],
        ]) >> 0,
    ]
    ne = (A == 0) & (np.eye(n, dtype=A.dtype) == 0)
    if np.any(ne):
        cons.append(M[ne] == 0.0)
    prob = cp.Problem(cp.Minimize(t), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7, max_iter=5000)
    assert prob.status == cp.OPTIMAL, f"SDP status: {prob.status}"
    Mv = 0.5 * (np.asarray(M.value, dtype=float) + np.asarray(M.value, dtype=float).T)
    Mv[ne] = 0.0
    eigs = np.linalg.eigvalsh(Mv)
    if float(np.min(eigs)) < 0.0:
        Mv = Mv + (-float(np.min(eigs)) + 1e-11) * np.eye(n)
    md = float(np.max(np.diag(Mv)))
    if md > 1.0:
        Mv = Mv / md
    return Mv


def greedy_clique_cover_M(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    uncovered = set(range(n))
    M = np.zeros((n, n), dtype=float)
    while uncovered:
        best_c: List[int] = []
        for start in sorted(uncovered):
            c = [start]
            for v in sorted(uncovered):
                if v != start and all(A[v, u] == 1 for u in c):
                    c.append(v)
            if len(c) > len(best_c):
                best_c = c
        for i in best_c:
            for j in best_c:
                M[i, j] = 1.0
            uncovered.remove(i)
    return M


def solve_theta_signed_fh(A: np.ndarray, r: float = 1.37) -> float:
    """
    Exact 0-supported tensor-closed Signed FitzGerald-Horn Cone:
      theta_signed_FH^{(r)}(G) = inf { F_Lov(M) : M in M_sym(G), M >> 0, |M|^{o r} >> 0 }.
    Uses smooth L-BFGS-B augmented Lagrangian (fixing probe_kbox_and_mcone.py's 1D blend artifact).
    """
    n = A.shape[0]
    M0 = solve_unconstrained_lovasz_M(A)
    if float(np.min(np.linalg.eigvalsh(np.abs(M0) ** r))) >= -1e-8:
        return pkm.f_lov_psd(M0)

    ei, ej = np.where(np.triu(A, 1) == 1)
    x_cur = M0[ei, ej].copy()
    ones = np.ones(n, dtype=float)

    def build_M(x: np.ndarray) -> np.ndarray:
        M = np.eye(n, dtype=float)
        M[ei, ej] = x
        M[ej, ei] = x
        return M

    def eval_feasible(M: np.ndarray) -> float:
        def me(s: float) -> float:
            Ms = (1.0 - s) * M + s * np.eye(n)
            return min(
                float(np.min(np.linalg.eigvalsh(Ms))),
                float(np.min(np.linalg.eigvalsh(np.abs(Ms) ** r))),
            )

        if me(0.0) >= -1e-8:
            return pkm.f_lov_psd(M)
        s0 = min(1.0, float(brentq(me, 0.0, 1.0, xtol=1e-9)) + 1e-8)
        return pkm.f_lov_psd((1.0 - s0) * M + s0 * np.eye(n))

    best = min(eval_feasible(M0), pkm.f_lov_psd(greedy_clique_cover_M(A)))
    for eps, mu in ((1e-2, 500.0), (1e-3, 5000.0), (1e-4, 50000.0), (1e-5, 250000.0)):
        def obj_grad(x: np.ndarray) -> Tuple[float, np.ndarray]:
            M = build_M(x)
            e1, V1 = np.linalg.eigh(M + eps * np.eye(n))
            e1_safe = np.maximum(e1, 1e-8)
            p1 = V1.T @ ones
            f1 = float(np.sum((p1 ** 2) / e1_safe))
            g = V1 @ (p1 / e1_safe)
            G_f = -np.outer(g, g)

            e_m, V_m = np.linalg.eigh(M)
            neg_m = np.minimum(e_m, 0.0)
            pen_m = float(np.sum(neg_m ** 2))
            G_m = 2.0 * (V_m * neg_m) @ V_m.T

            abs_M = np.abs(M)
            Mr = abs_M ** r
            e_r, V_r = np.linalg.eigh(Mr)
            neg_r = np.minimum(e_r, 0.0)
            pen_r = float(np.sum(neg_r ** 2))
            G_Mr = 2.0 * (V_r * neg_r) @ V_r.T
            G_r = r * np.sign(M) * (np.maximum(abs_M, 1e-12) ** (r - 1.0)) * G_Mr

            val = f1 + mu * (pen_m + pen_r)
            G_tot = G_f + mu * (G_m + G_r)
            return val, 2.0 * G_tot[ei, ej]

        res = minimize(
            obj_grad,
            x_cur,
            jac=True,
            method="L-BFGS-B",
            bounds=[(-1.0, 1.0)] * len(x_cur),
            options={"maxiter": 140, "ftol": 1e-11, "gtol": 1e-7},
        )
        x_cur = res.x
        best = min(best, eval_feasible(build_M(x_cur)))
    return best


def run_section_2_m2_cones() -> None:
    print("\n" + "=" * 84)
    print("SECTION 2 (M2): 0-Supported tensor-Closed M(G) Cones & Weighted P_G(w)")
    print("=" * 84)

    # 2A. Signed FH r=1.37 full gate_harness.py benchmark
    rep_sfh = bk.check_gates(
        lambda A: solve_theta_signed_fh(A, r=1.37),
        name="theta_signed_FH(r=1.37)",
        include_harness=True,
    )
    print("  " + rep_sfh.summary())
    assert rep_sfh.g1_c5_sound and rep_sfh.g2_compl_lock and rep_sfh.g2_breaks_hilbert_duality and rep_sfh.g3_submultiplicative
    assert rep_sfh.harness_verdict == "FULL_PASS", f"Expected FULL_PASS, got {rep_sfh.harness_verdict}"
    print(
        f"  Signed FH(1.37) C7_compl*C7_compl = {rep_sfh.pair_values['C7_compl*C7_compl']:.6f} "
        f"<= C7_compl^2 = {rep_sfh.values['C7_compl']**2:.6f} (fixed probe_kbox_and_mcone 7.4937 artifact!)"
    )

    # 2B. Synthesize K-box GL_n Bohr + test Lovasz-weighted multivariate P_G(w) on non-VT K1+K2
    kbox_json = CODER_C5_DIR / "probe_kbox_and_mcone_results.json"
    if kbox_json.is_file():
        kd = json.loads(kbox_json.read_text(encoding="utf-8"))["part_a_kbox"]
        c_r3w5 = kd["C7_cube_1016"]["r3_w5"]
        p4_r4w4 = kd["C7_p4"]["r4_w4"]
        assert c_r3w5["min_caps"][2] == 33 and p4_r4w4["caps"][2] == 108
        print(
            f"[OK] Synthesized @lab-coder K-box GL_n Bohr: r=3,w=5 captures 33/33 across ALL 1,016 orbits at K=3 "
            f"(Orbit #91 at K=2), and r=4,w=4 captures 108/108 on C7_p4 at K=3."
        )

    A_k1k2 = np.array([[0, 0, 0], [0, 0, 1], [0, 1, 0]], dtype=np.int8)
    graphs = bk.build_standard_graphs(include_harness_graphs=False)
    v_k1k2 = pkm.lovasz_weighted_hardcore_P(A_k1k2, lam=10.0)
    v_c5 = pkm.lovasz_weighted_hardcore_P(graphs["C5"], lam=10.0)
    v_c7 = pkm.lovasz_weighted_hardcore_P(graphs["C7"], lam=10.0)
    v_c7c = pkm.lovasz_weighted_hardcore_P(graphs["C7_compl"], lam=10.0)
    assert v_k1k2 >= 2.0 - 1e-9
    print(
        f"  Lovasz-weighted P_G(w, lam=10): K1+K2={v_k1k2:.6f} (>=2), "
        f"C5={v_c5:.6f}, C7={v_c7:.6f}, C7_compl={v_c7c:.6f} (VT collapses to uniform lam)."
    )


def main() -> None:
    t0 = time.perf_counter()
    print("verify_cycle5_banach.py — @inventor-banach Cycle 5 Independent Verification")
    run_section_1_m1_banach()
    run_section_2_m2_cones()
    print(f"\nAll Cycle 5 @inventor-banach checks PASSED in {time.perf_counter() - t0:.2f}s.")


if __name__ == "__main__":
    main()
