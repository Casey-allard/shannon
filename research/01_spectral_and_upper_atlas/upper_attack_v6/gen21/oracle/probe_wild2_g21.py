#!/usr/bin/env python3
r"""
Generation 21 Oracle Verification & Frontier Probe — Track Wild2 (`@oracle-coder`)

Independently executes and extends both targets from `gen21/wild2/gen21_wild2_report.md` §4 (`#351`):
  - W21-W2-1:
      (a) Exact r=3 AND r=4 clique-cube mod-7 wraparound bispectrum + variance split (gA^2/p, gK^2/p)
          + Wiener L1 / additive-energy deficit across nonlinear S_2(10)..S_5(367) AND higher-dim
          linear codes EF(5,2), EF(7,3), EF(8,4), EF(10,4)_nb, EF(12,5)_nb (exact r-D syndrome FFT
          up to 7^12 = 13.84B vertices!).
      (b) Exact B_n-reduced full-clique Krivine-Stengle KS_2 LP on C_7^1, C_7^2, AND C_7^3 (343 verts,
          343 maximal 8-cliques!), verifying exact convergence toward 3.5^n and Thm W2-2(b)'s rho=1/2
          analytical lower bound (min_cc >= 1/16).
  - W21-W2-2:
      Exact active-ball rank deficiency `|I| - rk(E_{B_{|I|}})` under Lovasz spectral weight w_L(omega)
      across linear codes EF(5,2), EF(7,3), EF(8,4) (via exact Thm W2-2(a2) coset counting!) vs
      optimal nonlinear S_2..S_5 AND 20 random maximal nonlinear independent sets in C_7^3 & 8 in C_7^4
      (exact SVD rank of E_{B_{|I|}}!), testing whether zero-skip active-ball compactness is a universal
      nonlinear property!

Compute hygiene:
  RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  prlimit --as=2147483648 timeout 88 /home/callard/shannon/.venv/bin/python3 -B -u -W error \
  /home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen21/oracle/probe_wild2_g21.py
"""
from __future__ import annotations

import itertools
import json
import math
import time
from typing import Any, Dict, List, Tuple

import numpy as np
from scipy.optimize import linprog

RESULTS_PATH = "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen21/oracle/probe_wild2_g21_results.json"
WITNESS_NPZ = "/mnt/nvme2tb/shannon_exact_attack/discovery_v5/stage1_spectral/witnesses.npz"

TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
ALPHA1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
Z1 = 1.0 + 2.0 * ALPHA1
GAMMA1 = (1.0 + 2.0 * ALPHA1 * math.cos(2.0 * math.pi / 7.0)) / Z1
GAMMA2 = (1.0 + 2.0 * ALPHA1 * math.cos(4.0 * math.pi / 7.0)) / Z1
W1_L = -math.log(GAMMA1)
W2_L = -math.log(GAMMA2)


def rref_mod7(A: np.ndarray) -> Tuple[np.ndarray, List[int]]:
    M = (A.copy() % 7).astype(np.int64)
    m, n = M.shape
    pivs: List[int] = []
    r = 0
    for c in range(n):
        piv = -1
        for i in range(r, m):
            if M[i, c] != 0:
                piv = i
                break
        if piv == -1:
            continue
        if piv != r:
            M[[r, piv]] = M[[piv, r]]
        inv = pow(int(M[r, c]), 5, 7)
        M[r] = (M[r] * inv) % 7
        for i in range(m):
            if i != r and M[i, c] != 0:
                M[i] = (M[i] - M[i, c] * M[r]) % 7
        pivs.append(c)
        r += 1
        if r == m:
            break
    return M, pivs


def count_edges_rref(H: np.ndarray) -> int:
    r, n = H.shape
    M, pivs = rref_mod7(H)
    if len(pivs) < r:
        return 10**9
    free = [c for c in range(n) if c not in pivs]
    B = M[:r, free]
    grid = np.array(list(itertools.product([0, 1, 6], repeat=n - r)), dtype=np.int64)
    xp = (-(grid @ B.T)) % 7
    valid = np.all((xp == 0) | (xp == 1) | (xp == 6), axis=1)
    valid[0] = False
    return int(np.sum(valid))


def find_ef_code(n: int, r: int, seed: int) -> np.ndarray:
    if n == 5 and r == 2:
        return np.array([[3, 4, 4, 3, 5], [3, 0, 5, 4, 4]], dtype=np.int64)
    if n == 10 and r == 4:
        H52 = np.array([[3, 4, 4, 3, 5], [3, 0, 5, 4, 4]], dtype=np.int64)
        H = np.zeros((4, 10), dtype=np.int64)
        H[:2, :5] = H52; H[2:, 5:] = H52
        H[:2, 5:] = np.array([[1, 2, 3, 5, 6], [4, 1, 6, 2, 3]], dtype=np.int64)
        assert count_edges_rref(H) == 0
        return H
    if n == 12 and r == 5:
        H52 = np.array([[3, 4, 4, 3, 5], [3, 0, 5, 4, 4]], dtype=np.int64)
        H73 = find_ef_code(7, 3, seed=18073)
        H = np.zeros((5, 12), dtype=np.int64)
        H[:2, :5] = H52; H[2:, 5:] = H73
        H[:2, 5:] = np.array([[1, 2, 3, 4, 5, 6, 1], [3, 1, 5, 2, 6, 4, 2]], dtype=np.int64)
        assert count_edges_rref(H) == 0
        return H
    rng = np.random.default_rng(seed)
    for _ in range(30):
        H = np.zeros((r, n), dtype=np.int64)
        H[:, :r] = np.eye(r, dtype=np.int64)
        H[:, r:] = rng.integers(0, 7, size=(r, n - r))
        cur_e = count_edges_rref(H)
        if cur_e == 0:
            return H
        for _ in range(250):
            ri = int(rng.integers(0, r)); ci = int(rng.integers(r, n))
            ov = int(H[ri, ci]); H[ri, ci] = (ov + int(rng.integers(1, 7))) % 7
            ne = count_edges_rref(H)
            if ne <= cur_e or (ne - cur_e <= 6 and rng.random() < 0.08):
                cur_e = ne
                if cur_e == 0:
                    return H
            else:
                H[ri, ci] = ov
    raise RuntimeError(f"Could not find EF({n},{r})")


def run_w21_w2_1() -> Dict[str, Any]:
    t0 = time.perf_counter()
    print("=== [W21-W2-1(a)] Exact r=3,4 Clique-Cube Bispectrum & Wiener/Energy Census (NL S2..S5 & LIN EF(5,2)..EF(12,5)_nb) ===")
    chi1 = np.array([1.0 + np.exp(-2j * math.pi * k / 7.0) for k in range(7)], dtype=np.complex128)
    chi1_sq = np.abs(chi1) ** 2

    # 1. Nonlinear S2..S5 + linear S5_lin via n-D FFT
    npz = np.load(WITNESS_NPZ)
    nl_res: Dict[str, Any] = {}
    for key, label in [("S2", "S2_10"), ("S3", "S3_33"), ("S4", "S4_108"), ("S5", "S5_367"), ("S5_lin", "S5_343_lin")]:
        pts = npz[key].astype(np.int64) % 7
        M, n = pts.shape
        ind = np.zeros((7,) * n, dtype=np.float64)
        ind[tuple(pts.T)] = 1.0
        F = np.fft.fftn(ind)
        # Clique-cube shadow N_{0,1}^n = ind * 1_{0,1}^n
        chi_nd = chi1.copy()
        for _ in range(n - 1):
            chi_nd = np.multiply.outer(chi_nd, chi1)
        N_box = np.fft.ifftn(F * chi_nd).real
        assert float(np.max(np.abs(N_box - np.rint(N_box)))) < 1e-10
        assert set(int(v) for v in np.unique(np.rint(N_box))).issubset({0, 1})
        p_n = (2.0**n) * float(M) / float(7**n)
        assert abs(float(np.mean(N_box)) - p_n) < 1e-12
        m3 = float(np.mean((N_box - p_n) ** 3))
        m4 = float(np.mean((N_box - p_n) ** 4))
        exp_m3 = p_n * (1.0 - p_n) * (1.0 - 2.0 * p_n)
        exp_m4 = p_n * (1.0 - p_n) * (1.0 - 3.0 * p_n + 3.0 * p_n * p_n)
        assert abs(m3 - exp_m3) < 1e-11 and abs(m4 - exp_m4) < 1e-11

        # Variance split gA^2/p and gK^2/p + Wiener L1 + additive energy deficit!
        coords = np.array(list(itertools.product(range(7), repeat=n)), dtype=np.int64)
        is_act = np.all((coords != 3) & (coords != 4), axis=1)
        is_act[0] = False
        is_kern = ~is_act
        is_kern[0] = False
        F_sq = (np.abs(F.ravel()) ** 2)
        chi_sq_flat = (np.abs(chi_nd.ravel()) ** 2)
        var_tot = float(np.sum(F_sq[1:] * chi_sq_flat[1:])) / float(7 ** (2 * n))
        assert abs(var_tot - p_n * (1.0 - p_n)) < 1e-11
        gA_p = float(np.sum(F_sq[is_act] * chi_sq_flat[is_act])) / (float(7 ** (2 * n)) * p_n)
        gK_p = float(np.sum(F_sq[is_kern] * chi_sq_flat[is_kern])) / (float(7 ** (2 * n)) * p_n)
        W1 = float(np.sum(np.abs(F.ravel()))) / float(7**n)
        mu = F_sq / (float(7**n) * float(M))
        E_ratio = float(np.sum(mu**2)) * (float(7**n) / float(M))  # E(I) / |I|^3!
        H2_n = -math.log(float(np.sum(mu**2)), 7.0) / float(n)
        nl_res[label] = {
            "n": n, "size": M, "p_n": round(p_n, 5),
            "r3_tri_share": round((1.0 - p_n) * (1.0 - 2.0 * p_n), 5),
            "r4_cent_over_p": round(m4 / p_n, 5),
            "gA2_over_p": round(gA_p, 5), "gK2_over_p": round(gK_p, 5),
            "W1_root": round(W1 ** (1.0 / n), 5),
            "H2_over_n": round(H2_n, 4),
            "E_over_I3_exp_base7": round(math.log(E_ratio, 7.0) / float(n), 4),
        }
        r = nl_res[label]
        print(
            f"  [NL  {label:10s}] p_n={r['p_n']:.4f} | r3_tri={r['r3_tri_share']:+.4f}, r4/p={r['r4_cent_over_p']:.4f} | "
            f"gA^2/p={r['gA2_over_p']:.4f}, gK^2/p={r['gK2_over_p']:.4f} | W1^(1/n)={r['W1_root']:.5f}, E/I^3=7^({r['E_over_I3_exp_base7']:+.4f}n)"
        )

    # 2. High-dim linear codes via EXACT r-D syndrome FFT (covers up to 7^12 = 13.84B vertices!)
    lin_res: Dict[str, Any] = {}
    for label, n, r, sd in [
        ("EF(5,2)", 5, 2, 0), ("EF(7,3)", 7, 3, 18073), ("EF(8,4)", 8, 4, 18084),
        ("EF(10,4)_nb", 10, 4, 18104), ("EF(12,5)_nb", 12, 5, 18125),
    ]:
        H = find_ef_code(n, r, sd)
        u_grid = np.array(list(itertools.product(range(7), repeat=r)), dtype=np.int64)
        W = (u_grid @ H) % 7  # (7^r, n)
        chi_W = np.prod(chi1[W], axis=1)  # (7^r,)
        # Exact N_{0,1}^n(s) on all 7^r cosets = ifftn(chi_W.reshape((7,)*r)) * 7^{n-r}?
        # Check: sum_{u in F_7^r} (1 / 7^r) * chi_W(u) * exp(+2pi i u.s / 7) == (1/|U|) * |U cap (x + {0,1}^n)|?
        # Wait: hat 1_U(w) = |U| * 1_{W_r}(w). So (1_U * 1_{0,1}^n)(x) = (1 / 7^n) sum_{w in W_r} |U| chi_box(w) exp(2pi i w.x / 7)
        # = (1 / 7^r) sum_{u in F_7^r} chi_W(u) exp(2pi i u.(Hx)/7) = ifftn(chi_W.reshape((7,)*r))[s]! EXACT!!
        N_s = np.fft.ifftn(chi_W.reshape((7,) * r)).real
        assert float(np.max(np.abs(N_s - np.rint(N_s)))) < 1e-9, f"{label}: N_s not Boolean!"
        assert set(int(v) for v in np.unique(np.rint(N_s))).issubset({0, 1})
        p_n = (2.0**n) / float(7**r)
        assert abs(float(np.mean(N_s)) - p_n) < 1e-11
        m3 = float(np.mean((N_s - p_n) ** 3))
        m4 = float(np.mean((N_s - p_n) ** 4))
        assert abs(m3 - p_n * (1.0 - p_n) * (1.0 - 2.0 * p_n)) < 1e-10
        assert abs(m4 - p_n * (1.0 - p_n) * (1.0 - 3.0 * p_n + 3.0 * p_n * p_n)) < 1e-10

        is_act = np.all((W != 3) & (W != 4), axis=1)
        is_act[0] = False
        is_kern = ~is_act
        is_kern[0] = False
        chi_W_sq = np.abs(chi_W) ** 2
        gA_p = float(np.sum(chi_W_sq[is_act])) / (float(7 ** (2 * r)) * p_n)
        gK_p = float(np.sum(chi_W_sq[is_kern])) / (float(7 ** (2 * r)) * p_n)
        # Active-only triple sum AAA via ifftn of active-masked chi_W!
        chi_A = np.where(is_act, chi_W, 0.0)
        N_A = np.fft.ifftn(chi_A.reshape((7,) * r)).real
        AAA_share = float(np.mean(N_A**3)) / p_n
        lin_res[label] = {
            "n": n, "r": r, "p_n": round(p_n, 5),
            "r3_tri_share": round((1.0 - p_n) * (1.0 - 2.0 * p_n), 5),
            "r4_cent_over_p": round(m4 / p_n, 5),
            "gA2_over_p": round(gA_p, 5), "gK2_over_p": round(gK_p, 5),
            "AAA_share": round(AAA_share, 6),
            "W1_root": 1.0, "E_over_I3_exp_base7": 0.0,
        }
        ri = lin_res[label]
        print(
            f"  [LIN {label:11s}] p_n={ri['p_n']:.4f} | r3_tri={ri['r3_tri_share']:+.4f}, r4/p={ri['r4_cent_over_p']:.4f} | "
            f"gA^2/p={ri['gA2_over_p']:.4f}, gK^2/p={ri['gK2_over_p']:.4f}, AAA={ri['AAA_share']:+.6f} | W1=1.00000"
        )

    # 3. Exact B_n-reduced full-clique Krivine-Stengle KS_2 on C_7^1, C_7^2, C_7^3!
    print("\n=== [W21-W2-1(b)] Exact Full-Clique KS_2(C_7^n) for n=1, 2, 3 vs Thm W2-2(b) rho=1/2 Lower Bound ===")
    ks2_res: Dict[str, Any] = {}
    for n in (1, 2, 3):
        N = 7**n
        coords = np.array(list(itertools.product(range(7), repeat=n)), dtype=np.int64)
        strides = np.array([7 ** (n - 1 - i) for i in range(n)], dtype=np.int64)
        is_edge = np.any(coords != 0, axis=1) & np.all((coords == 0) | (coords == 1) | (coords == 6), axis=1)
        orbs = sorted(set(tuple(sorted(min(int(c), 7 - int(c)) for c in row)) for row in coords))
        orb_id = np.array([orbs.index(tuple(sorted(min(int(c), 7 - int(c)) for c in row))) for row in coords], dtype=np.int64)
        n_orbs = len(orbs)
        # Variables: y_orb[0..n_orbs-1] where y_orb[0] = y_1, y_orb[edge] == 0, y_orb[ne] >= 0!
        edge_oids = set(int(orb_id[i]) for i in np.where(is_edge)[0])
        Q = np.array(list(itertools.product([0, 1], repeat=n)), dtype=np.int64)  # (2^n, n)
        q_sz = len(Q)

        A_rows, b_rows = [], []
        # 1. Pairwise nonnegativity: 1 - 2 y_1 + y_2(d) >= 0 -> 2 y_1 - y_2(d) <= 1
        for oi in range(1, n_orbs):
            row = np.zeros(n_orbs)
            row[0] = 2.0
            row[oi] = -1.0
            A_rows.append(row); b_rows.append(1.0)

        # 2. Clique-vertex: for each shift v in Z_7^n (dedup by orbit!)
        #    - sum_{u in Q} y(u - v) - y_1 <= 0   (if v not in Q; if v in Q, u=v gives y_1 -> sum_{u!=v} y(u-v) == 0!)
        #    - (q_sz + 1) y_1 - sum_{u in Q} y(u - v) <= 1  (for v not in Q)
        seen_cv = set()
        for v in coords:
            diffs = ((Q - v[None, :]) % 7) @ strides
            oids = orb_id[diffs]
            cnt = np.bincount(oids, minlength=n_orbs).astype(np.float64)
            v_in_Q = bool(np.all((v == 0) | (v == 1)))
            sig = (v_in_Q, tuple(int(c) for c in cnt))
            if sig in seen_cv:
                continue
            seen_cv.add(sig)
            if not v_in_Q:
                # (1 - sum_{u in Q} x_u) x_v >= 0 -> sum y(u-v) - y_1 <= 0
                r1 = cnt.copy(); r1[0] -= 1.0
                A_rows.append(r1); b_rows.append(0.0)
                # (1 - sum_{u in Q} x_u)(1 - x_v) >= 0 -> (q_sz + 1) y_1 - sum y(u-v) <= 1
                r2 = -cnt.copy(); r2[0] += float(q_sz + 1)
                A_rows.append(r2); b_rows.append(1.0)

        # 3. Clique-clique: (1 - sum_{u in Q} x_u)(1 - sum_{v in s+Q} x_v) >= 0
        #    -> 2*q_sz * y_1 - sum_{u,v in Q} y(u - v - s) <= 1
        # Precompute multiset of u - v for u, v in Q (each coord in {-1, 0, 1} with mults [1, 2, 1]!)
        # Fast: sum over s in Z_7^n (dedup by cnt!)
        q_diffs = (Q[:, None, :] - Q[None, :, :]).reshape(-1, n)  # (4^n, n)
        seen_cc = set()
        min_cc_rho_half = 1e9
        for s in coords:
            if np.all(s == 0):
                continue
            ds = ((q_diffs - s[None, :]) % 7) @ strides
            cnt = np.bincount(orb_id[ds], minlength=n_orbs).astype(np.float64)
            sig = tuple(int(c) for c in cnt)
            if sig in seen_cc:
                continue
            seen_cc.add(sig)
            r_cc = -cnt.copy()
            r_cc[0] += 2.0 * float(q_sz)
            A_rows.append(r_cc); b_rows.append(1.0)
            # Check Thm W2-2(b)'s rho=1/2 primal: y_1 = 0.5 * 2^{-n}, y_2(ne) = 0.25 * 2^{-2n}!
            y_half = np.zeros(n_orbs)
            y_half[0] = 0.5 * (2.0 ** (-n))
            for oi in range(1, n_orbs):
                if oi not in edge_oids:
                    y_half[oi] = 0.25 * (2.0 ** (-2 * n))
            slack_cc = 1.0 - float(np.dot(r_cc, y_half))
            min_cc_rho_half = min(min_cc_rho_half, slack_cc)

        A_ub = np.array(A_rows, dtype=np.float64)
        b_ub = np.array(b_rows, dtype=np.float64)
        c_obj = np.zeros(n_orbs, dtype=np.float64)
        c_obj[0] = -float(N)
        bnds = [(0.0, 0.0) if oi in edge_oids else (0.0, 1.0) for oi in range(n_orbs)]
        res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=bnds, method="highs")
        assert res.success
        val = -float(res.fun)
        assert min_cc_rho_half >= 1.0 / 16.0 - 1e-12
        ks2_res[f"C7_{n}"] = {
            "KS_2": round(val, 6), "root": round(val ** (1.0 / n), 6),
            "rho_half_LB": round(0.5 * (3.5**n), 6), "min_cc_at_rho_half": round(min_cc_rho_half, 6),
            "n_constraints": len(A_rows),
        }
        print(
            f"  [KS_2(C_7^{n})] val={val:8.4f} (root={val**(1/n):.6f} vs TH7={TH7:.6f}, 3.5) | "
            f"rho=1/2 LB={0.5*(3.5**n):8.4f}, min_cc={min_cc_rho_half:.4f} >= 1/16 ({len(A_rows)} unique cuts)"
        )

    return {"bispectrum_nl": nl_res, "bispectrum_lin": lin_res, "KS_2_C7_n": ks2_res, "elapsed_s": round(time.perf_counter() - t0, 2)}


def run_w21_w2_2() -> Dict[str, Any]:
    t0 = time.perf_counter()
    print("\n=== [W21-W2-2] Active-Ball Rank Deficiency Census: EF Codes vs Optimal & Random Nonlinear C_7^n Sets ===")

    def active_ball_ordered(n: int) -> np.ndarray:
        """All 5^n active modes {0,1,2,5,6}^n ordered by ascending Lovasz weight w_L(omega)."""
        act_1d = [0, 1, 6, 2, 5]
        modes = np.array(list(itertools.product(act_1d, repeat=n)), dtype=np.int64)
        n1 = np.sum((modes == 1) | (modes == 6), axis=1)
        n2 = np.sum((modes == 2) | (modes == 5), axis=1)
        wt = n1 * W1_L + n2 * W2_L
        order = np.argsort(wt, kind="mergesort")
        return modes[order]

    # 1. Linear codes EF(5,2), EF(7,3), EF(8,4): exact rank via Thm W2-2(a2) coset counting!
    #    rk(E_{B_M}|_{U_n}) == |(B_M + W_r) / W_r| == number of distinct cosets u -> u G_U^T mod 7?
    #    Wait: two characters omega_1, omega_2 restrict identically to U_n = ker(H) iff omega_1 - omega_2 in W_r = row(H),
    #    i.e., iff G_U @ omega_1 == G_U @ omega_2 (mod 7)!
    lin_def: Dict[str, Any] = {}
    for label, n, r, sd in [("EF(5,2)", 5, 2, 0), ("EF(7,3)", 7, 3, 18073), ("EF(8,4)", 8, 4, 18084)]:
        H = find_ef_code(n, r, sd)
        # Compute generator matrix G_U of U_n = ker(H) mod 7 (shape (n-r, n))
        M_h, pivs = rref_mod7(H)
        free = [c for c in range(n) if c not in pivs]
        k_u = n - r
        G_U = np.zeros((k_u, n), dtype=np.int64)
        for j, fc in enumerate(free):
            G_U[j, fc] = 1
            for i, pc in enumerate(pivs):
                G_U[j, pc] = (-M_h[i, fc]) % 7
        sz_U = 7**k_u
        # First sz_U active modes by Lovasz weight!
        # For n=8, 5^8 = 390,625 -> fast!
        act_ord = active_ball_ordered(n)[:sz_U]
        cosets = (act_ord @ G_U.T) % 7
        strides_k = np.array([7 ** (k_u - 1 - i) for i in range(k_u)], dtype=np.int64)
        rk = len(np.unique(cosets @ strides_k))
        skips = sz_U - rk
        lin_def[label] = {
            "n": n, "size_U": sz_U, "rk_first_M": rk, "skips": skips, "deficiency_pct": round(100.0 * skips / sz_U, 3)
        }
        print(f"  [LIN {label:8s}] |U|={sz_U:4d} | rk(E_{{B_|U|}})={rk:4d}/{sz_U:4d} | skips={skips:4d} ({100*skips/sz_U:5.2f}%)")

    # 2. Optimal nonlinear S_2..S_5 + Random maximal nonlinear independent sets in C_7^3 (N=20) & C_7^4 (N=8)!
    npz = np.load(WITNESS_NPZ)
    opt_nl: Dict[str, Any] = {}
    for key, label in [("S2", "S2_10"), ("S3", "S3_33"), ("S4", "S4_108"), ("S5", "S5_367")]:
        pts = npz[key].astype(np.int64) % 7
        M, n = pts.shape
        B_M = active_ball_ordered(n)[:M]
        E = np.exp(2j * math.pi * (pts @ B_M.T) / 7.0)
        svals = np.linalg.svd(E, compute_uv=False)
        rk = int(np.sum(svals > 1e-8))
        opt_nl[label] = {
            "n": n, "size": M, "rk": rk, "skips": M - rk,
            "smin": round(float(svals[-1]), 5), "smax": round(float(svals[0]), 5),
        }
        print(f"  [OPT {label:8s}] |I|={M:4d} | rk(E_{{B_|I|}})={rk:4d}/{M:4d} | skips={M-rk:4d} | smin={svals[-1]:.5f}")

    rng = np.random.default_rng(2122)
    rand_nl: Dict[str, Any] = {}
    for n, n_trials in [(3, 20), (4, 8)]:
        N = 7**n
        coords = np.array(list(itertools.product(range(7), repeat=n)), dtype=np.int64)
        strides = np.array([7 ** (n - 1 - i) for i in range(n)], dtype=np.int64)
        box_shifts = np.array(list(itertools.product([-1, 0, 1], repeat=n)), dtype=np.int64)
        act_ord = active_ball_ordered(n)
        sizes, skips_list, smins = [], [], []
        for _ in range(n_trials):
            # Greedy random maximal independent set!
            perm = rng.permutation(N)
            blocked = np.zeros(N, dtype=bool)
            chosen = []
            for v in perm:
                if blocked[v]:
                    continue
                chosen.append(v)
                nb = ((coords[v][None, :] + box_shifts) % 7) @ strides
                blocked[nb] = True
            pts = coords[chosen]
            M = len(pts)
            B_M = act_ord[:M]
            E = np.exp(2j * math.pi * (pts @ B_M.T) / 7.0)
            svals = np.linalg.svd(E, compute_uv=False)
            rk = int(np.sum(svals > 1e-8))
            sizes.append(M); skips_list.append(M - rk); smins.append(float(svals[-1]))
        rand_nl[f"RandNL_C7_{n}"] = {
            "n": n, "n_trials": n_trials,
            "size_range": [int(min(sizes)), int(max(sizes))],
            "zero_skip_count": int(sum(1 for s in skips_list if s == 0)),
            "max_skips": int(max(skips_list)),
            "min_smin": round(float(min(smins)), 6),
            "median_smin": round(float(np.median(smins)), 6),
        }
        rn = rand_nl[f"RandNL_C7_{n}"]
        print(
            f"  [RAND NL C_7^{n} (N={n_trials:2d}, |I| in {rn['size_range']})] "
            f"zero-skip = {rn['zero_skip_count']}/{n_trials} (max_skips={rn['max_skips']}) | "
            f"min_smin={rn['min_smin']:.6f}, med_smin={rn['median_smin']:.6f}"
        )

    return {"linear_deficiency": lin_def, "optimal_nl": opt_nl, "random_nl": rand_nl, "elapsed_s": round(time.perf_counter() - t0, 2)}


def main() -> None:
    t_all = time.perf_counter()
    res = {
        "W21_W2_1_bispectrum_and_KS2": run_w21_w2_1(),
        "W21_W2_2_active_ball_deficiency": run_w21_w2_2(),
        "total_elapsed_s": round(time.perf_counter() - t_all, 2),
    }
    with open(RESULTS_PATH, "w") as f:
        json.dump(res, f, indent=2)
    print(f"\nSaved Gen 21 Wild2 Oracle results to {RESULTS_PATH} ({res['total_elapsed_s']:.2f}s)")


if __name__ == "__main__":
    main()
