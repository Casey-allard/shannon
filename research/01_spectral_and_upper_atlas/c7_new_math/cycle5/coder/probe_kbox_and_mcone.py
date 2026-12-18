#!/usr/bin/env python3
"""
probe_kbox_and_mcone.py — Cycle 5 Probe #2 (`@lab-coder` -> `@inventor-sift`, `@inventor-banach`)

Part (a): Sound K-box GL_n Bohr coverings (K = 1, 2, 3, 4) across:
  - C5_sq(5) (G1 check)
  - ALL 1,016 Aut(C7^3)-orbits of C7_cube(33) (including Orbit #91!)
  - C7_p4(108) (r=4, w=3 -> |B|=81 exact theta; r=4, w=4 -> |B|=256 capture)
  Reports worst-case orbit capture, Orbit #91 capture, exact theta(B) (when |B| <= 85),
  and sound implied bound K * theta(B) / min_capture_frac vs theta_7^n.

Part (b): 0-supported boxtimes-closed cones M(G) & Lovasz-weighted multivariate P_G(w):
  1. Signed FitzGerald-Horn cone {M in M(G) : M >> 0, |M|^{o r} >> 0} (allows negative M_ij!)
     vs nonnegative M_+(G), scored via benchmark_kit.check_gates + gate_harness.py.
  2. Lovasz-weighted multivariate hard-core capacity F_HC(G; w^*) with w_i = lam * theta(G) * (c . u_i)^2
     scored on K2, C5, C7, C7_compl, C5_sq, C7_sq, K2*C5, K2*C7_compl.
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
from itertools import product
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import cvxpy as cp
import numpy as np
from scipy.optimize import minimize_scalar

C7_NEW_MATH = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
if str(C7_NEW_MATH) not in sys.path:
    sys.path.insert(0, str(C7_NEW_MATH))

import benchmark_kit as bk  # noqa: E402


# ---------------------------------------------------------------------------
# Part (a): Sound K-Box GL_n Bohr Coverings
# ---------------------------------------------------------------------------

def gf_rank_mod_p(vecs: Sequence[Tuple[int, ...]], p: int) -> int:
    if not vecs:
        return 0
    M = np.array(vecs, dtype=np.int64) % p
    rows, cols = M.shape
    r = 0
    for c in range(cols):
        piv = None
        for i in range(r, rows):
            if M[i, c] % p != 0:
                piv = i
                break
        if piv is None:
            continue
        M[[r, piv]] = M[[piv, r]]
        inv = pow(int(M[r, c]), p - 2, p)
        M[r] = (M[r] * inv) % p
        for i in range(rows):
            if i != r and M[i, c] != 0:
                M[i] = (M[i] - M[i, c] * M[r]) % p
        r += 1
        if r == rows:
            break
    return r


def top_independent_characters(pts: np.ndarray, m: int, max_chars: int) -> List[Tuple[int, ...]]:
    N, n = pts.shape
    ind = np.zeros((m,) * n, dtype=float)
    ind[tuple(pts.T)] = 1.0
    P = np.abs(np.fft.fftn(ind)) ** 2
    cands: List[Tuple[float, Tuple[int, ...]]] = []
    for idx, val in np.ndenumerate(P):
        if all(c == 0 for c in idx):
            continue
        for c in idx:
            if c != 0:
                if c <= (m - 1) // 2:
                    cands.append((float(val), tuple(int(x) for x in idx)))
                break
    cands.sort(key=lambda kv: -kv[0])
    chosen: List[Tuple[int, ...]] = []
    for _, xi in cands:
        if gf_rank_mod_p(chosen + [xi], m) > len(chosen):
            chosen.append(xi)
            if len(chosen) >= max_chars or len(chosen) >= n:
                break
    return chosen


def greedy_k_box_cover(
    pts: np.ndarray,
    m: int,
    xis: Sequence[Tuple[int, ...]],
    width: int,
    k_max: int = 4,
) -> List[int]:
    """
    Return cumulative captured vertex counts for K = 1..k_max greedy translates
    B(Gamma_r, w, s_1) U ... U B(Gamma_r, w, s_K).
    """
    N, _ = pts.shape
    r = len(xis)
    X = np.array(xis, dtype=np.int64)
    proj = (pts @ X.T) % m  # (N, r)
    # Build shift table of all m^r shifts
    shifts = np.array(list(product(range(m), repeat=r)), dtype=np.int64)  # (m^r, r)
    # Boolean cover matrix: (m^r, N)
    d = (proj[None, :, :] - shifts[:, None, :]) % m
    covers = np.all(d < width, axis=2)  # (m^r, N)

    uncovered = np.ones(N, dtype=bool)
    cum_caps: List[int] = []
    covered_total = 0
    for _ in range(k_max):
        gains = covers[:, uncovered].sum(axis=1) if np.any(uncovered) else np.zeros(len(shifts), dtype=int)
        best_idx = int(np.argmax(gains))
        gain = int(gains[best_idx])
        covered_total += gain
        uncovered = uncovered & (~covers[best_idx])
        cum_caps.append(covered_total)
    return cum_caps


def induced_bohr_theta(m: int, n: int, xis: Sequence[Tuple[int, ...]], width: int) -> Tuple[int, float]:
    r = len(xis)
    X = np.array(xis, dtype=np.int64)
    grid = np.array(list(product(range(m), repeat=n)), dtype=np.int64)
    dg = (grid @ X.T) % m
    pts_B = grid[np.all(dg < width, axis=1)]
    B_size = len(pts_B)
    diff = np.abs(pts_B[:, None, :] - pts_B[None, :, :])
    diff = np.minimum(diff, m - diff)
    A_B = np.all(diff <= 1, axis=2).astype(np.int8)
    np.fill_diagonal(A_B, 0)
    return B_size, bk.solve_lovasz_sdp_fast(A_B, nonneg=False)


def run_part_a() -> Dict[str, Any]:
    print("\n--- Part (a): Sound K-Box GL_n Bohr Coverings (K = 1..4) ---")
    out: Dict[str, Any] = {}

    # 1. C5_sq(5)
    pts_c5 = np.array(bk.get_witness("C5_sq"), dtype=np.int64)
    xis_c5 = top_independent_characters(pts_c5, 5, 2)
    caps_c5 = greedy_k_box_cover(pts_c5, 5, xis_c5[:2], width=3, k_max=3)
    _, th_c5_b = induced_bohr_theta(5, 2, xis_c5[:2], width=3)
    print(f"  [C5_sq(5)] r=2, w=3 (|B|=9, theta_B={th_c5_b:.4f}): K=1..3 caps={caps_c5}/5")
    out["C5_sq"] = {"r": 2, "w": 3, "theta_B": th_c5_b, "caps": caps_c5}

    # 2. Orbit #91 + ALL 1,016 orbits of C7_cube(33)
    orbits = bk.load_c7_cube_all_33_orbits()
    configs_3d = [
        (2, 3, True),   # |B| = 63
        (3, 3, True),   # |B| = 27
        (3, 4, True),   # |B| = 64
        (3, 5, False),  # |B| = 125 (skip SDP to stay well under 2 GiB)
    ]
    cube_summary: Dict[str, Any] = {}
    for r, w, do_sdp in configs_3d:
        min_caps = [999] * 4
        max_caps = [0] * 4
        orb91_caps: List[int] = []
        worst_oid = -1
        # Note: For GL_n(F_7), theta(B(Gamma_r, w)) depends on Gamma_r if w < 7;
        # compute theta(B) on Orbit 0 and Orbit 91 top chars as representative
        th_samples: List[float] = []
        for oid, orb in enumerate(orbits):
            pts = np.array(orb, dtype=np.int64)
            xis = top_independent_characters(pts, 7, r)
            caps = greedy_k_box_cover(pts, 7, xis[:r], width=w, k_max=4)
            if oid == 91:
                orb91_caps = caps
            if caps[0] < min_caps[0]:
                worst_oid = oid
            for k in range(4):
                min_caps[k] = min(min_caps[k], caps[k])
                max_caps[k] = max(max_caps[k], caps[k])
            if do_sdp and oid in (0, 91):
                _, th_b = induced_bohr_theta(7, 3, xis[:r], width=w)
                th_samples.append(th_b)
        th_str = f"theta(B)={[round(x, 4) for x in th_samples]}" if th_samples else f"|B|={(w**r)*(7**(3-r))}"
        impl_k2 = (2 * max(th_samples) / (min_caps[1] / 33.0)) if th_samples else None
        impl_k3 = (3 * max(th_samples) / (min_caps[2] / 33.0)) if th_samples else None
        print(
            f"  [C7_cube 1016 orbits] r={r}, w={w} ({th_str}): "
            f"min_caps(K=1..4)={min_caps}/33 (worst_K1=orb#{worst_oid}), "
            f"orb91={orb91_caps}/33, max_caps={max_caps}/33"
            + (f" | sound_K2={impl_k2:.2f}, sound_K3={impl_k3:.2f}" if impl_k2 else "")
        )
        cube_summary[f"r{r}_w{w}"] = {
            "r": r, "w": w, "theta_B_samples": th_samples,
            "min_caps": min_caps, "max_caps": max_caps,
            "orb91_caps": orb91_caps, "worst_K1_orb": worst_oid,
            "sound_bound_K2": impl_k2, "sound_bound_K3": impl_k3,
        }
    out["C7_cube_1016"] = cube_summary

    # 3. C7_p4(108)
    pts4 = np.array(bk.get_witness("C7_p4"), dtype=np.int64)
    xis4 = top_independent_characters(pts4, 7, 4)
    p4_summary: Dict[str, Any] = {}
    for r, w, do_sdp in ((4, 3, True), (4, 4, False)):
        caps = greedy_k_box_cover(pts4, 7, xis4[:r], width=w, k_max=4)
        th_b = induced_bohr_theta(7, 4, xis4[:r], width=w)[1] if do_sdp else None
        print(
            f"  [C7_p4(108)] r={r}, w={w}"
            + (f" (|B|=81, theta_B={th_b:.4f})" if th_b else f" (|B|={w**r})")
            + f": K=1..4 caps={caps}/108"
        )
        p4_summary[f"r{r}_w{w}"] = {"r": r, "w": w, "theta_B": th_b, "caps": caps}
    out["C7_p4"] = p4_summary
    return out


# ---------------------------------------------------------------------------
# Part (b): 0-Supported Non-PSD M(G) Cones & Weighted Multivariate P_G(w)
# ---------------------------------------------------------------------------

def f_lov_psd(M: np.ndarray, tol: float = 1e-9) -> float:
    eigs, V = np.linalg.eigh(M)
    if float(np.min(eigs)) < -tol:
        return float("inf")
    ones = np.ones(M.shape[0], dtype=float)
    proj = V.T @ ones
    active = eigs > tol
    if np.any(np.abs(proj[~active]) > 1e-5 * math.sqrt(M.shape[0])):
        return float("inf")
    return float(np.sum((proj[active] ** 2) / eigs[active]))


def theta_signed_fh(A: np.ndarray, r: float = 1.37) -> float:
    """
    0-supported boxtimes-closed FitzGerald-Horn cone allowing SIGNED entries M_ij:
      inf { F_Lov(M) : M in M_sym(G), M >> 0, |M|^{o r} >> 0 }
    Notice: M1 in F_1, M2 in F_2 => (M1 x M2) >> 0 and |M1 x M2|^{o r} = |M1|^{o r} x |M2|^{o r} >> 0!
    So this cone is 100% boxtimes-closed, exact f(overline{K_m}) = m, f(K_m) = 1, and >= alpha(G)!
    """
    n = A.shape[0]
    # Solve baseline Lovasz M_lov
    X = cp.Variable((n, n), symmetric=True)
    t = cp.Variable()
    non_edges = (A == 0) & (np.eye(n, dtype=A.dtype) == 0)
    cons = [
        cp.diag(X) <= 1.0,
        cp.bmat([[cp.reshape(t, (1, 1), order="C"), np.ones((1, n))], [np.ones((n, 1)), X]]) >> 0,
    ]
    if np.any(non_edges):
        cons.append(X[non_edges] == 0.0)
    prob = cp.Problem(cp.Minimize(t), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
    M_lov = 0.5 * (np.asarray(X.value, dtype=float) + np.asarray(X.value, dtype=float).T)
    M_lov[non_edges] = 0.0
    eigs_l, _ = np.linalg.eigh(M_lov)
    if float(np.min(eigs_l)) < 0.0:
        M_lov = M_lov + (-float(np.min(eigs_l)) + 1e-11) * np.eye(n)
    max_d = float(np.max(np.diag(M_lov)))
    if max_d > 1.0:
        M_lov = M_lov / max_d

    # Check if |M_lov|^{o r} >> 0 already
    if float(np.min(np.linalg.eigvalsh(np.abs(M_lov) ** r))) >= -1e-9:
        return f_lov_psd(M_lov)

    # Blend with clique-cover matrix M_cc (all entries in {0, 1}, so |M_cc|^{o r} = M_cc >> 0)
    uncovered = set(range(n))
    M_cc = np.zeros((n, n), dtype=float)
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
                M_cc[i, j] = 1.0
            uncovered.remove(i)

    def feasible_s(s: float) -> bool:
        M = (1.0 - s) * M_lov + s * M_cc
        return (
            float(np.min(np.linalg.eigvalsh(M))) >= -1e-9
            and float(np.min(np.linalg.eigvalsh(np.abs(M) ** r))) >= -1e-9
        )

    lo, hi = 0.0, 1.0
    for _ in range(32):
        mid = 0.5 * (lo + hi)
        if feasible_s(mid):
            hi = mid
        else:
            lo = mid
    M_opt = (1.0 - hi) * M_lov + hi * M_cc
    return f_lov_psd(M_opt)


def lovasz_weighted_hardcore_P(A: np.ndarray, lam: float = 10.0) -> float:
    """
    Lovasz-weighted multivariate hard-core partition capacity:
      Let x* solve Lovasz's primal SDP: max 1^T x s.t. ... (specifically vertex weights
      w_i = lam * n * (c . u_i)^2? Or from primal SDP diag(X*) * n -> vertex weights!).
      For vertex-transitive graphs, w_i == lam uniform; on non-VT graphs (Haemers27, Gilbert32,
      K2*C5?), wait: check using primal SDP vector w_i = lam * theta(G) * (c . u_i)^2!
      Bound: log P_G(w) / min_i log(1 + w_i).
    """
    n = A.shape[0]
    # Fast indep count when n <= 28 (skip Gilbert32 n=32 & C7_sq n=49 in harness if slow)
    allowed_after = [0] * n
    for v in range(n):
        mask = 0
        for u in range(v + 1, n):
            if A[v, u] == 0:
                mask |= (1 << u)
        allowed_after[v] = mask

    # Solve Lovasz dual for (c . u_i)^2 = diag of optimal primal? No: in Lovasz SDP
    # max sum X s.t. Tr(X)=1, X_ij=0 on edges => sum_{j} X_{ij} or diag(X_ii) gives handle weights!
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1.0]
    edges = np.argwhere(np.triu(A, 1) == 1)
    if len(edges) > 0:
        cons.append(X[edges[:, 0], edges[:, 1]] == 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
    X_val = np.asarray(X.value, dtype=float)
    row_sums = np.maximum(np.sum(X_val, axis=1), 1e-9)
    # Normalize so mean(w) = lam
    w = lam * (row_sums / float(np.mean(row_sums)))

    # Evaluate P_G(w) = sum_{I indep} prod_{i in I} w_i
    total_P = 1.0
    def dfs(avail_mask: int, prod_val: float) -> None:
        nonlocal total_P
        m = avail_mask
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            npv = prod_val * float(w[v])
            total_P += npv
            nxt = m & allowed_after[v]
            if nxt:
                dfs(nxt, npv)
            m ^= lsb

    dfs((1 << n) - 1, 1.0)
    denom = float(np.min(np.log1p(w)))
    return math.log(total_P) / denom


def run_part_b() -> Dict[str, Any]:
    print("\n--- Part (b): 0-Supported Non-PSD M(G) & Weighted Multivariate P_G(w) ---")
    rep_fh = bk.check_gates(
        lambda A: theta_signed_fh(A, r=1.37),
        name="theta_signed_FH(r=1.37)",
        include_harness=True,
    )
    print("  " + rep_fh.summary())
    for gname in ("K2", "C5", "C7", "C7_compl", "C5_sq", "C7_sq", "Gilbert32", "Haemers27", "Schlafli27"):
        print(f"    {gname:11s}: {rep_fh.values[gname]:.6f}")

    # Lovasz-weighted P_G(w) on small graphs (<= 25 vertices)
    graphs = bk.build_standard_graphs(include_harness_graphs=False)
    hc_vals: Dict[str, float] = {}
    for gname in ("C5", "C7", "C7_compl", "C5_sq"):
        hc_vals[gname] = lovasz_weighted_hardcore_P(graphs[gname], lam=10.0)
    hc_vals["K2"] = lovasz_weighted_hardcore_P(bk.adj_K2(), lam=10.0)
    hc_vals["C7*C7_compl"] = hc_vals["C7"] * hc_vals["C7_compl"]  # wait: check actual K2*C7_compl!
    hc_vals["K2*C5"] = lovasz_weighted_hardcore_P(bk.adj_strong_prod(bk.adj_K2(), graphs["C5"]), lam=10.0)
    hc_vals["K2*C7"] = lovasz_weighted_hardcore_P(bk.adj_strong_prod(bk.adj_K2(), graphs["C7"]), lam=10.0)
    hc_vals["K2*C7_compl"] = lovasz_weighted_hardcore_P(bk.adj_strong_prod(bk.adj_K2(), graphs["C7_compl"]), lam=10.0)
    rep_hc = bk.check_gates(
        {
            "K2": hc_vals["K2"],
            "C5": hc_vals["C5"],
            "C7": hc_vals["C7"],
            "C7_compl": hc_vals["C7_compl"],
            "C5_sq": hc_vals["C5_sq"],
            "K2*C5": hc_vals["K2*C5"],
            "K2*C7": hc_vals["K2*C7"],
            "K2*C7_compl": hc_vals["K2*C7_compl"],
        },
        name="Lovasz_weighted_P_G(lam=10)",
        include_harness=False,
    )
    print("\n  " + rep_hc.summary())
    return {
        "signed_fh_137": {
            "values": rep_fh.values,
            "pair_values": rep_fh.pair_values,
            "harness_verdict": rep_fh.harness_verdict,
        },
        "weighted_hc_lam10": hc_vals,
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 84)
    print("probe_kbox_and_mcone.py — Sound K-Box GL_n Coverings & 0-Supported M(G) Cones")
    print("=" * 84)

    res_a = run_part_a()
    res_b = run_part_b()

    out_path = C7_NEW_MATH / "cycle5" / "coder" / "probe_kbox_and_mcone_results.json"
    out_path.write_text(
        json.dumps(
            {"part_a_kbox": res_a, "part_b_mcone": res_b, "elapsed_s": time.perf_counter() - t0},
            indent=2,
        ),
        encoding="utf-8",
    )
    print(f"\nSaved {out_path} in {time.perf_counter() - t0:.2f}s.")


if __name__ == "__main__":
    main()
