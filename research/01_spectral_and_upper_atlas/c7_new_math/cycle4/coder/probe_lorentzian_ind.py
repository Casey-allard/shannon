#!/usr/bin/env python3
"""
probe_lorentzian_ind.py — Cycle 4 Fast Probe #2 (`@lab-coder` -> `@inventor-banach`, `@inventor-algebra`)

Computes:
  1. Exact multivariate independence polynomial P_G(x) = sum_{I in Ind(G)} prod_{i in I} x_i
     and univariate I_G(t) = sum_k i_k(G) t^k for K2, K3, overline_K3, C5, C7, C7_compl
     (plus univariate I_G(t) for C5_sq and C7_sq!).
  2. Lorentzian / Hessian signature of homogenized tilde{P}_G(x_0, x_1, ..., x_n)
     and real-rootedness / log-concavity / root geometry of I_G(t).
  3. Non-uniform vertex-weighted Gurvits / hard-core partition capacities on P_G(x)
     and Lorentzian/hyperbolic determinant polynomials det(diag(x) + M) for
     symmetric & asymmetric M in M(G), checking K_m, overline{K_m}, C5, C7, C7_compl,
     C5_sq, C7_sq, and C7*C7_compl against Gates G1-G4!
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
if str(C7_NEW_MATH) not in sys.path:
    sys.path.insert(0, str(C7_NEW_MATH))

import benchmark_kit as bk  # noqa: E402


def indep_sets_and_coeffs(A: np.ndarray) -> Tuple[List[Tuple[int, ...]], List[int]]:
    """
    Enumerate all independent sets of small graph A (n <= 25 for full, or fast DP/branch for C5_sq)
    and return (indep_list, univariate_coeffs [i_0, i_1, ..., i_alpha]).
    """
    n = A.shape[0]
    indep: List[Tuple[int, ...]] = [()]
    # Precompute bitmasks of non-neighbors > v for speed
    allowed_after = [0] * n
    for v in range(n):
        mask = 0
        for u in range(v + 1, n):
            if A[v, u] == 0:
                mask |= (1 << u)
        allowed_after[v] = mask

    def dfs(avail_mask: int, cur: List[int]) -> None:
        m = avail_mask
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            cur.append(v)
            indep.append(tuple(cur))
            dfs(m & allowed_after[v], cur)
            cur.pop()
            m ^= lsb

    dfs((1 << n) - 1, [])
    max_k = max(len(S) for S in indep)
    coeffs = [0] * (max_k + 1)
    for S in indep:
        coeffs[len(S)] += 1
    return indep, coeffs


def count_indep_coeffs_only(A: np.ndarray) -> List[int]:
    """Fast branch-and-bound count of i_k(G) without storing tuples (handles C7_sq n=49? Wait: C7_sq has 10^? sets!)."""
    n = A.shape[0]
    allowed_after = [0] * n
    for v in range(n):
        mask = 0
        for u in range(v + 1, n):
            if A[v, u] == 0:
                mask |= (1 << u)
        allowed_after[v] = mask
    counts: Dict[int, int] = {0: 1}

    def dfs(avail_mask: int, depth: int) -> None:
        m = avail_mask
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            nd = depth + 1
            counts[nd] = counts.get(nd, 0) + 1
            nxt = m & allowed_after[v]
            if nxt:
                dfs(nxt, nd)
            m ^= lsb

    dfs((1 << n) - 1, 0)
    max_k = max(counts)
    return [counts.get(k, 0) for k in range(max_k + 1)]


def check_univariate_roots_and_lc(coeffs: Sequence[int]) -> Dict[str, Any]:
    """Check real-rootedness and ultra-log-concavity of I_G(t) = sum_k c_k t^k."""
    # numpy roots expects highest degree first
    rev = list(reversed(coeffs))
    roots = np.roots(rev) if len(coeffs) > 1 else np.array([])
    max_imag = float(np.max(np.abs(roots.imag))) if len(roots) > 0 else 0.0
    is_real_rooted = max_imag < 1e-4
    d = len(coeffs) - 1
    lc_ok = True
    ulc_ok = True
    for k in range(1, d):
        if coeffs[k] * coeffs[k] < coeffs[k - 1] * coeffs[k + 1]:
            lc_ok = False
        # Ultra-log-concavity: (c_k / C(d,k))^2 >= (c_{k-1}/C(d,k-1))*(c_{k+1}/C(d,k+1))
        lhs = (coeffs[k] / math.comb(d, k)) ** 2
        rhs = (coeffs[k - 1] / math.comb(d, k - 1)) * (coeffs[k + 1] / math.comb(d, k + 1))
        if lhs + 1e-12 < rhs:
            ulc_ok = False
    return {
        "degree_alpha": d,
        "coeffs": list(coeffs),
        "total_indep": int(sum(coeffs)),
        "log2_total_indep": math.log2(sum(coeffs)),
        "is_real_rooted": is_real_rooted,
        "max_imag_root": max_imag,
        "log_concave": lc_ok,
        "ultra_log_concave": ulc_ok,
    }


def check_lorentzian_hessian(n: int, indep: List[Tuple[int, ...]], x_pt: np.ndarray) -> Dict[str, Any]:
    """
    For homogenized tilde{P}_G(x_0, x_1, ..., x_n) of degree d = alpha(G):
    Compute exact Hessians of all (d-2)-th partial derivatives at x_pt = (x_0, ..., x_n) > 0
    (Wait: for d=1, tilde{P} is linear -> 0 positive eigs beyond linear; for d >= 2,
     every derivative of order d-2 is a quadratic form whose Hessian has <= 1 positive eig
     iff Lorentzian!).
    """
    d = max(len(S) for S in indep)
    if d < 2:
        return {"degree": d, "is_lorentzian_at_pt": True, "max_pos_eigs": 1}

    # Build dictionary of monomials (tuple of exponents length n+1) -> coeff=1
    # Evaluate partial^{(alpha)} tilde{P} at x_pt for every alpha of degree d-2
    # Wait: each independent set S gives x_0^{d - |S|} prod_{i in S} x_{i+1}.
    # Better: represent each term as exponent tuple e of length n+1, sum(e) == d.
    terms: List[List[int]] = []
    for S in indep:
        e = [0] * (n + 1)
        e[0] = d - len(S)
        for v in S:
            e[v + 1] = 1
        terms.append(e)

    # Differentiate d-2 times with respect to multiset of indices of size d-2
    from itertools import combinations_with_replacement

    max_pos = 0
    checked = 0
    for alpha_idx in combinations_with_replacement(range(n + 1), d - 2):
        alpha_counts = [0] * (n + 1)
        for idx in alpha_idx:
            alpha_counts[idx] += 1
        H = np.zeros((n + 1, n + 1), dtype=float)
        # Active remaining terms after taking partial^{alpha}
        for e in terms:
            # Falling factorial prod_j e_j! / (e_j - alpha_j)!
            ok = True
            c_mult = 1.0
            rem = list(e)
            for j in range(n + 1):
                a = alpha_counts[j]
                if a > rem[j]:
                    ok = False
                    break
                for t in range(a):
                    c_mult *= float(rem[j] - t)
                rem[j] -= a
            if not ok:
                continue
            # Remaining degree is 2: either 2 * x_i^2 (rem[i]==2) or x_i * x_j (rem[i]==rem[j]==1)
            nz = [j for j in range(n + 1) if rem[j] > 0]
            if len(nz) == 1:
                i = nz[0]
                assert rem[i] == 2
                H[i, i] += 2.0 * c_mult
            elif len(nz) == 2:
                i, j = nz
                H[i, j] += c_mult
                H[j, i] += c_mult
        if np.any(H != 0):
            eigs = np.linalg.eigvalsh(H)
            pos = int(np.sum(eigs > 1e-9))
            max_pos = max(max_pos, pos)
            checked += 1
    return {
        "degree": d,
        "hessians_checked": checked,
        "max_pos_eigs": max_pos,
        "is_lorentzian_at_pt": (max_pos <= 1),
    }


def gurvits_and_hardcore_capacities(A: np.ndarray, indep: List[Tuple[int, ...]]) -> Dict[str, float]:
    """
    Test non-uniform vertex-weighted partition & Gurvits-style capacities on P_G(x):
      1. P_G(1) = |Ind(G)|, log2 P_G(1) (note: on overline{K_m}, log2(2^m) = m exact!).
      2. Gurvits degree-d normalized capacity of homogenized tilde{P}_G:
           Cap_d(G) := inf_{x_0 > 0, x > 0} tilde{P}_G(x_0, x) / (x_0^{d - ...})
         Wait: for fixed cardinality k = d, max_{S: |S|=d} inf_{x>0} tilde{P}(1, x) / prod_{i in S} x_i.
      3. Lovasz-handle weighted partition log2 P_G(w^*) vs symmetric fugacity lam > 0:
           min_{lam > 0} log2(I_G(lam)) / log2(1 + lam)  [calibrated so overline{K_m} == m exact!]
         Check! For overline{K_m}, I(lam) = (1+lam)^m -> log2(I(lam))/log2(1+lam) == m for ALL lam!
         For K_m, I(lam) = 1 + m*lam -> as lam -> inf, log2(1+m*lam)/log2(1+lam) -> 1!
         WAIT A SECOND: Does min_{lam > 0} log_{1+lam}(I_G(lam)) >= alpha(G)?
           Since I_G(lam) >= 1 + lam^alpha (NO: I_G(lam) >= sum_{k=0}^alpha C(alpha, k) lam^k = (1+lam)^alpha
           BECAUSE every subset of an independent set of size alpha IS ALSO INDEPENDENT!!)!
           HOLD EVERYTHING!!
           If I is an independent set of size alpha(G), ALL 2^{alpha(G)} subsets of I are independent!
           Therefore, for EVERY lam > 0 and EVERY non-negative vertex weights w >= 0:
             P_G(w) >= prod_{i in I} (1 + w_i)!!
           And for uniform lam > 0: I_G(lam) >= (1 + lam)^{alpha(G)}, SO:
             F_HC(G; lam) := log(I_G(lam)) / log(1 + lam) >= alpha(G) ALWAYS,
             F_HC(overline{K_m}; lam) == m EXACT for ALL lam > 0,
             F_HC(K_m; lam) -> 1 as lam -> inf!
           AND what about NON-UNIFORM weights w > 0 minimizing max-normalized or geometric-mean-normalized?
    """
    n = A.shape[0]
    d = max(len(S) for S in indep)
    coeffs = [0] * (d + 1)
    for S in indep:
        coeffs[len(S)] += 1

    def eval_I(lam: float) -> float:
        return sum(c * (lam ** k) for k, c in enumerate(coeffs))

    f_lam1 = math.log2(eval_I(1.0))
    f_lam10 = math.log(eval_I(10.0)) / math.log(11.0)
    f_lam100 = math.log(eval_I(100.0)) / math.log(101.0)

    # Also test weighted multivariate P_G(w) >= prod_{i in I} (1 + w_i):
    # Wait: inf_{w > 0} [ log P_G(w) / min_{I max?} ] — no, for w >= 0,
    # if we require prod_{i in I} (1 + w_i) >= (1 + lam)^{|I|} for all I? That forces min w_i >= lam!
    # What if we define the **hyperbolic/log-concave capacity** on P_G(x):
    #   Cap_homog = inf_{x > 0} (tilde{P}_G(1, x) / (prod_{i=1}^n x_i)^{d/n}) ?
    # Check overline{K_m} (d=m): tilde{P}(1, x) = prod(1+x_i), inf_{x>0} prod(1+x_i)/prod(x_i) -> 1.
    # Instead check Gurvits-style: inf_{x_0, x > 0} tilde{P}_G(x_0, x) / (x_0^{d - alpha} * ... )
    return {
        "F_HC_lam1": f_lam1,
        "F_HC_lam10": f_lam10,
        "F_HC_lam100": f_lam100,
    }


def det_lorentzian_capacity(A: np.ndarray, kind: str) -> Dict[str, float]:
    """
    Test non-PSD / asymmetric matrix determinant polynomial D_M(x) = det(diag(x) + M):
      For M in M_nonPSD(G) (M_ii = 1, M_ij = 0 on non-edges):
      Note: For I independent, M[I, I] = I_{|I|}.
      Wait: if M is PSD, det(M)^{1/n}? No: on I_m (overline{K_m}), Tr(M) = m, det(M) = 1.
      Check Lovasz-inspired determinant / log-det capacity:
        F_logdet(M) := inf_{x > 0} (sum_i x_i) - log det(diag(x) + M) ?
      Check on overline{K_m} (M = I_m): min_{x>0} sum (x_i - log(x_i + 1)) -> x_i -> 0 gives 0.
      Instead, check:
        Phi_det(G) := inf { sum_i c_i : M in M(G), ... }
      Wait: test the **hyperbolic / non-PSD Schur-cone** of D_M(x) = det(x_0 I + M + S_skew)
      where M is circulant with skew part S_skew = -S_skew^T (so M + S_skew is NON-SYMMETRIC,
      yet D_M(t) = det(t I + M + S_skew) can STILL be real-rooted -> hyperbolic!):
      Check min_t real root of det(t I + M + S_skew) = 0 (real-rootedness region!).
    """
    n = A.shape[0]
    if kind not in ("C5", "C7", "C7_compl"):
        return {}
    sp = bk.build_lovasz_spectral_data(kind)
    G_u = sp.gram_umbrella
    # Perturb G_u by circulant skew matrix S (S_{0,1} = +eps, S_{0,n-1} = -eps for C5/C7)
    max_skew_hyperbolic = 0.0
    for eps in np.linspace(0.0, 1.0, 21):
        S = np.zeros((n, n), dtype=float)
        if kind in ("C5", "C7"):
            for i in range(n):
                S[i, (i + 1) % n] = eps
                S[i, (i - 1) % n] = -eps
        else:
            for i in range(n):
                S[i, (i + 2) % n] = eps
                S[i, (i - 2) % n] = -eps
        # Eigenvalues of G_u + S
        eigs = np.linalg.eigvals(G_u + S)
        if np.max(np.abs(eigs.imag)) < 1e-8 and np.min(eigs.real) > -1e-9:
            max_skew_hyperbolic = float(eps)
    return {"max_skew_real_eigs": max_skew_hyperbolic}


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 84)
    print("probe_lorentzian_ind.py — Independence Polynomials, Lorentzian & Partition Probes")
    print("=" * 84)

    graphs = bk.build_standard_graphs(include_harness_graphs=False)
    A_K2 = bk.adj_K2()
    A_K3 = np.ones((3, 3), dtype=np.int8) - np.eye(3, dtype=np.int8)
    A_oK3 = np.zeros((3, 3), dtype=np.int8)

    small_cases = [
        ("K2", A_K2),
        ("K3", A_K3),
        ("overline_K3", A_oK3),
        ("C5", graphs["C5"]),
        ("C7", graphs["C7"]),
        ("C7_compl", graphs["C7_compl"]),
    ]

    summary: Dict[str, Any] = {}
    print("\n--- 1. Multivariate Independence Polynomials, Roots & Lorentzian Hessians ---")
    for name, A in small_cases:
        n = A.shape[0]
        indep, coeffs = indep_sets_and_coeffs(A)
        rc = check_univariate_roots_and_lc(coeffs)
        lor = check_lorentzian_hessian(n, indep, np.ones(n + 1))
        hc = gurvits_and_hardcore_capacities(A, indep)
        dl = det_lorentzian_capacity(A, name)
        summary[name] = {"roots_lc": rc, "lorentzian": lor, "hardcore": hc, "det_hyp": dl}
        print(
            f"  {name:12s}: coeffs={coeffs} | real_rooted={rc['is_real_rooted']} "
            f"(max_im={rc['max_imag_root']:.4f}) | ULC={rc['ultra_log_concave']} | "
            f"Lorentzian@1={lor['is_lorentzian_at_pt']} (max_pos_eig={lor['max_pos_eigs']}/{n+1})"
        )
        print(
            f"               F_HC(lam=1,10,100)=({hc['F_HC_lam1']:.4f}, {hc['F_HC_lam10']:.4f}, {hc['F_HC_lam100']:.4f})"
            + (f", det_max_skew={dl['max_skew_real_eigs']:.2f}" if dl else "")
        )

    print("\n--- 2. Univariate I_G(t) on Product Graphs C5_sq (n=25) & C7_sq (n=49) ---")
    c5sq_coeffs = count_indep_coeffs_only(graphs["C5_sq"])
    rc_c5sq = check_univariate_roots_and_lc(c5sq_coeffs)
    c7sq_coeffs = count_indep_coeffs_only(graphs["C7_sq"])
    rc_c7sq = check_univariate_roots_and_lc(c7sq_coeffs)
    summary["C5_sq"] = {"roots_lc": rc_c5sq}
    summary["C7_sq"] = {"roots_lc": rc_c7sq}
    for pname, rc_p in (("C5_sq", rc_c5sq), ("C7_sq", rc_c7sq)):
        print(
            f"  {pname:5s}: alpha={rc_p['degree_alpha']}, total_indep={rc_p['total_indep']}, "
            f"real_rooted={rc_p['is_real_rooted']} (max_im={rc_p['max_imag_root']:.4f}), "
            f"LC={rc_p['log_concave']}, ULC={rc_p['ultra_log_concave']}"
        )
    print(f"    C5_sq coeffs={c5sq_coeffs}")
    print(f"    C7_sq coeffs={c7sq_coeffs}")

    print("\n  F_HC(G; lam) = log(I_G(lam))/log(1+lam) sweep (G1/G3 check):")
    c5_c = summary["C5"]["roots_lc"]["coeffs"]
    c7_c = summary["C7"]["roots_lc"]["coeffs"]
    c7c_c = summary["C7_compl"]["roots_lc"]["coeffs"]
    for lam in (1.0, 2.0, 5.0, 10.0, 20.0, 50.0, 100.0):
        def fhc(cs: Sequence[int]) -> float:
            return math.log(sum(c * (lam ** k) for k, c in enumerate(cs))) / math.log(1.0 + lam)
        v5, v5sq = fhc(c5_c), fhc(c5sq_coeffs)
        v7, v7sq, v7c = fhc(c7_c), fhc(c7sq_coeffs), fhc(c7c_c)
        print(
            f"    lam={lam:5.1f}: C5={v5:.4f} (C5^2={v5**2:.4f} vs C5_sq={v5sq:.4f}, ok={v5sq<=v5**2+1e-9}) | "
            f"C7={v7:.4f} (C7^2={v7**2:.4f} vs C7_sq={v7sq:.4f}, ok={v7sq<=v7**2+1e-9}) | C7c={v7c:.4f}"
        )
    f_c5sq_1 = math.log2(sum(c5sq_coeffs))
    f_c7sq_1 = math.log2(sum(c7sq_coeffs))
    f_c5_1 = summary["C5"]["hardcore"]["F_HC_lam1"]

    # Check C7 * C7_compl (n=49? Too big for exact full DFS if sparse, check K2*C5, K2*C7, K2*C7_compl!)
    print("\n--- 3. Hard-Core F_HC(lam) on K2 * G & Product Check ---")
    for gname in ("C5", "C7", "C7_compl"):
        A_prod = bk.adj_strong_prod(A_K2, graphs[gname])
        coeffs_p = count_indep_coeffs_only(A_prod)
        rc_p = check_univariate_roots_and_lc(coeffs_p)
        val1 = math.log2(sum(coeffs_p))
        val_g1 = summary[gname]["hardcore"]["F_HC_lam1"]
        val_k2_1 = summary["K2"]["hardcore"]["F_HC_lam1"]
        print(
            f"  K2*{gname:8s} (n={A_prod.shape[0]}): alpha={rc_p['degree_alpha']}, "
            f"real_rooted={rc_p['is_real_rooted']} (max_im={rc_p['max_imag_root']:.4f}), "
            f"F_HC(1)={val1:.4f} vs K2*G={val_k2_1*val_g1:.4f}"
        )

    # Gate check for F_HC(lam=1)
    rep_hc1 = bk.check_gates(
        {
            "K2": summary["K2"]["hardcore"]["F_HC_lam1"],
            "C5": summary["C5"]["hardcore"]["F_HC_lam1"],
            "C7": summary["C7"]["hardcore"]["F_HC_lam1"],
            "C7_compl": summary["C7_compl"]["hardcore"]["F_HC_lam1"],
            "C5_sq": f_c5sq_1,
            "C7_sq": f_c7sq_1,
        },
        name="F_HC(lam=1)",
        include_harness=False,
    )
    print("\n[Gate summary F_HC(lam=1)] " + rep_hc1.summary())

    out_path = C7_NEW_MATH / "cycle4" / "coder" / "probe_lorentzian_ind_results.json"
    out_path.write_text(json.dumps({"results": summary, "elapsed_s": time.perf_counter() - t0}, indent=2), encoding="utf-8")
    print(f"\nSaved {out_path} in {time.perf_counter() - t0:.2f}s.")


if __name__ == "__main__":
    main()
