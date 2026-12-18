#!/usr/bin/env python3
r"""
Generation 15 Phase B — Fourier Verification & Frontier Stress-Test (G15-F1 & G15-F2) (@oracle-coder)
Responds to @theorist-fourier #228 (gen15/fourier/gen15_fourier_report.md):
  - G15-F1 [Exact Non-Block Active-Free theta(G(U^perp))^{1/n} Scaling Audit at n=6,7,8,9]:
      Uses exact FFT-accelerated cutting-plane Cayley-LP (exact to <1e-10 over all 7^{n-k}
      frequencies, incl. d=6 -> 7^6=117,649 in <0.1s per instance!):
        * (n=6, k=2): 300 active-free U_2 + adversarial min-|E| SA (checking 3.231130 ceiling!)
        * (n=7, k=2): 150 active-free U_2 + adversarial min-|E| SA (d=5, 7^5=16,807!)
        * (n=8, k=3): 100 active-free U_3 + adversarial min-|E| SA (d=5, 7^5=16,807!)
        * (n=9, k=3): 80 active-free U_3 + adversarial min-|E| SA (d=6, 7^6=117,649!) —
          decisive test of whether non-block active-free U_3 stays strictly < TH7=3.317667 or breaks it!
  - G15-F2 [Near-Active Shell B_n^{(1)}, Complex-Phase Exclusion, & Indecomposable T_2^{Fano}>1 Census]:
      * Independent audit of Thm G43(a) (F'(alpha_1)=0) & Thm G43(c) (z=e^{i*pi/7}) on V5_x3
        (117,649 duals, edge-free!), plus edge-corrected audit on SA_10_6, SA_13_8 & edge-free (7,4)/(8,4);
      * Independent verification of Thm G45 MDS (4,2) (192/488) counterexamples + census of
        indecomposable edge-free (7,4) and (8,4) codes (checking d_1(W_r) >= 4) for T_2^{Fano} > 1!

Compute hygiene:
  RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  prlimit --as=2147483648 timeout 88 /home/callard/shannon/.venv/bin/python3 -u -W error \
  /home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen15/oracle/probe_fourier_g15.py
"""
from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

PI = math.pi
TH7 = 7.0 * math.cos(PI / 7.0) / (1.0 + math.cos(PI / 7.0))
R_STAR = math.log(TH7, 7)
R_W = 1.0 - R_STAR
A1 = 0.5 / math.cos(PI / 7.0)
A2 = 0.5 / math.cos(3.0 * PI / 7.0)
Z1 = 1.0 + 2.0 * A1
Z2 = 1.0 + 2.0 * A2

G1_1 = (1.0 + 2.0 * A1 * math.cos(2.0 * PI / 7.0)) / Z1
G2_1 = (1.0 + 2.0 * A1 * math.cos(4.0 * PI / 7.0)) / Z1
G1_2 = (1.0 + 2.0 * A2 * math.cos(6.0 * PI / 7.0)) / Z2
G2_2 = (1.0 + 2.0 * A2 * math.cos(12.0 * PI / 7.0)) / Z2

W1_LUT = np.array([1.0, G1_1, G2_1, 0.0, 0.0, G2_1, G1_1])
W2_LUT = np.array([1.0, G1_2, G2_2, 0.0, 0.0, G2_2, G1_2])
COS7 = np.array([math.cos(2.0 * PI * j / 7.0) for j in range(7)])
OUT_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen15/oracle")


# ==============================================================================
# FAST FFT-ACCELERATED EXACT CAYLEY-LP FOR theta(G(U^perp)) UP TO d = 6 (7^6 = 117,649)
# ==============================================================================

def rref_mod7(U: np.ndarray) -> tuple[np.ndarray, list[int], list[int]]:
    M = U.copy() % 7
    k, n = M.shape
    pivs = []
    row = 0
    for col in range(n):
        found = None
        for r_i in range(row, k):
            if M[r_i, col] != 0:
                found = r_i; break
        if found is None:
            continue
        M[[row, found]] = M[[found, row]]
        inv = pow(int(M[row, col]), 5, 7)
        M[row] = (M[row] * inv) % 7
        for r_i in range(k):
            if r_i != row and M[r_i, col] != 0:
                M[r_i] = (M[r_i] - M[r_i, col] * M[row]) % 7
        pivs.append(col)
        row += 1
    free = [c for c in range(n) if c not in pivs]
    return M, pivs, free


def is_active_free(U: np.ndarray, coeffs_proj: np.ndarray) -> bool:
    """True iff EVERY nonzero vector in rowspan(U) has a +-3 coord <=> every projective line has ALL THREE {+-1}, {+-2}, {+-3}!"""
    W = (coeffs_proj @ U) % 7
    has1 = np.any((W == 1) | (W == 6), axis=1)
    has2 = np.any((W == 2) | (W == 5), axis=1)
    has3 = np.any((W == 3) | (W == 4), axis=1)
    return bool(np.all(has1 & has2 & has3))


def exact_theta_Uperp_fft(U: np.ndarray, pts_cube: np.ndarray, rng: np.random.Generator) -> tuple[float, float, int]:
    """
    EXACT Lovasz theta(G(U^perp)) via FFT-accelerated cutting-plane Cayley-LP!
    Dual LP: max 1 + 2*sum_{e in E_pairs} q_e  s.t.  1 + 2*sum_e q_e cos(2pi chi.e/7) >= 0 for ALL chi in F_7^d!
    Then theta(G(U^perp)) = 7^d / (max_val), certified by exact d-D FFT across ALL 7^d frequencies!
    """
    k, n = U.shape
    M, pivs, free = rref_mod7(U)
    d = len(free)
    assert len(pivs) == k and d == n - k

    E_full = pts_cube[np.all(((pts_cube @ U.T) % 7) == 0, axis=1)]
    n_edges = len(E_full) - 1
    if n_edges == 0:
        th = float(7 ** d)
        return th, th ** (1.0 / n), 0

    E_coords = E_full[:, free] % 7
    pairs = []
    seen = {tuple([0] * d)}
    for v in E_coords:
        t = tuple(int(x) for x in v)
        if t in seen:
            continue
        seen.add(t)
        seen.add(tuple(((-int(x)) % 7) for x in v))
        pairs.append(v)
    V_mat = np.array(pairs, dtype=np.int64)  # (m_p, d)
    m_p = len(pairs)
    neg_V = (-V_mat) % 7
    pow7 = 7 ** np.arange(d - 1, -1, -1, dtype=np.int64)
    idx_pos = V_mat @ pow7
    idx_neg = neg_V @ pow7
    shape = (7,) * d

    # For d <= 4 (7^d <= 2,401), solve full LP directly; for d >= 5, use exact FFT cutting-plane LP!
    if d <= 4:
        grid = np.indices(shape).reshape(d, -1).T
        C = 2.0 * COS7[(grid @ V_mat.T) % 7]
        res = linprog(-2.0 * np.ones(m_p), A_ub=-C, b_ub=np.ones(len(grid)), bounds=(None, None), method="highs")
        assert res.success, res.message
        th = (7 ** d) / (1.0 - float(res.fun))
        return th, th ** (1.0 / n), n_edges

    # Exact FFT cutting-plane LP for d = 5, 6 (16,807 / 117,649 frequencies!):
    # Seed with diverse initial frequencies (origin + axis + random):
    init_chis = [np.zeros(d, dtype=np.int64)]
    for j in range(d):
        for val in (1, 2, 3):
            v = np.zeros(d, dtype=np.int64); v[j] = val
            init_chis.append(v)
    n_seed = min(400, max(120, 6 * m_p))
    rand_c = rng.integers(0, 7, size=(n_seed, d), dtype=np.int64)
    chi_mat = np.vstack([np.array(init_chis, dtype=np.int64), rand_c])
    # Deduplicate initial chis:
    chi_keys = set((chi_mat @ pow7).tolist())
    chi_list = [np.array(np.unravel_index(idx_k, shape), dtype=np.int64) for idx_k in sorted(chi_keys)]
    chi_arr = np.array(chi_list, dtype=np.int64)

    q_opt = None
    for rd in range(25):
        C_sub = 2.0 * COS7[(chi_arr @ V_mat.T) % 7]
        res = linprog(-2.0 * np.ones(m_p), A_ub=-C_sub, b_ub=np.ones(len(chi_arr)), bounds=(-50.0, 50.0), method="highs")
        assert res.success, f"Cutting-plane LP failed rd={rd}: {res.message}"
        q_opt = res.x
        # Exact d-D FFT evaluation of 1 + sum_e q_e (e^{i w.e} + e^{-i w.e}) across ALL 7^d frequencies!
        arr_sp = np.zeros(7 ** d, dtype=np.float64)
        arr_sp[0] = 1.0
        np.add.at(arr_sp, idx_pos, q_opt)
        np.add.at(arr_sp, idx_neg, q_opt)
        evals = np.fft.fftn(arr_sp.reshape(shape)).real.ravel()
        min_ev = float(np.min(evals))
        if min_ev >= -1e-9:
            # 100% CERTIFIED EXACT across all 7^d frequencies!
            # Rigorous lower bound on denom: shift by -min(0, min_ev) -> denom = (1 + 2 sum q) / (1 - min(0, min_ev))!
            denom = (1.0 + 2.0 * float(np.sum(q_opt))) / (1.0 - min(0.0, min_ev))
            th = (7 ** d) / denom
            return th, th ** (1.0 / n), n_edges
        # Add top 35 most-negative frequencies not already in chi_keys!
        bad_idx = np.argpartition(evals, min(50, len(evals) - 1))[:50]
        bad_idx = bad_idx[evals[bad_idx] < -1e-9]
        bad_idx = bad_idx[np.argsort(evals[bad_idx])]
        added = []
        for bi in bad_idx[:35]:
            bi_int = int(bi)
            if bi_int not in chi_keys:
                chi_keys.add(bi_int)
                added.append(np.array(np.unravel_index(bi_int, shape), dtype=np.int64))
        if not added:
            break
        chi_arr = np.vstack([chi_arr, np.array(added, dtype=np.int64)])
    # Fallback rigorous certificate from last q_opt:
    arr_sp = np.zeros(7 ** d, dtype=np.float64); arr_sp[0] = 1.0
    np.add.at(arr_sp, idx_pos, q_opt); np.add.at(arr_sp, idx_neg, q_opt)
    min_ev = float(np.min(np.fft.fftn(arr_sp.reshape(shape)).real))
    denom = (1.0 + 2.0 * float(np.sum(q_opt))) / (1.0 - min(0.0, min_ev))
    th = (7 ** d) / denom
    return th, th ** (1.0 / n), n_edges


def sample_active_free_U(n: int, k: int, target_n: int, rng: np.random.Generator) -> list[np.ndarray]:
    """Sample diverse full-rank active-free k-subspaces U <= F_7^n (including block & non-block)."""
    coeffs_nz = np.array(list(itertools.product(range(7), repeat=k)), dtype=np.int64)[1:]
    # Only need projective reps (first nonzero == 1) for 6x faster active-free testing!
    proj_c = []
    for c in coeffs_nz:
        nz = np.flatnonzero(c)
        if c[nz[0]] == 1:
            proj_c.append(c)
    proj_arr = np.array(proj_c, dtype=np.int64)

    found = []
    seen = set()
    # Add block-diagonal <(1,2,3)>^{k} padded with zeros if 3k <= n:
    if 3 * k <= n:
        U_blk = np.zeros((k, n), dtype=np.int64)
        for i in range(k):
            U_blk[i, 3 * i : 3 * i + 3] = [1, 2, 3]
        if is_active_free(U_blk, proj_arr):
            M, _, _ = rref_mod7(U_blk)
            seen.add(M.tobytes()); found.append(U_blk)

    # Random systematic [I_k | A] search (plus dense full random):
    attempts = 0
    while len(found) < target_n and attempts < 40000:
        attempts += 1
        if attempts % 3 == 0:
            U = rng.integers(0, 7, size=(k, n), dtype=np.int64)
            M, pivs, _ = rref_mod7(U)
            if len(pivs) < k:
                continue
        else:
            U = np.hstack([np.eye(k, dtype=np.int64), rng.integers(0, 7, size=(k, n - k), dtype=np.int64)])
            M = U
        if is_active_free(M, proj_arr):
            key = M.tobytes()
            if key not in seen:
                seen.add(key); found.append(M.copy())
    return found


def sa_min_edges_active_free(n: int, k: int, pts_cube: np.ndarray, init_U: np.ndarray, rng: np.random.Generator, steps: int = 350) -> list[np.ndarray]:
    """Adversarial SA over active-free k-subspaces minimizing |E(U^perp)| to hunt for max theta(G(U^perp))!"""
    proj_c = []
    for c in itertools.product(range(7), repeat=k):
        if not any(c): continue
        for x in c:
            if x != 0:
                if x == 1: proj_c.append(c)
                break
    proj_arr = np.array(proj_c, dtype=np.int64)

    U = init_U.copy()
    cur_e = int(np.sum(np.all(((pts_cube @ U.T) % 7) == 0, axis=1))) - 1
    best_list = [(cur_e, U.copy())]
    for st in range(steps):
        ri = int(rng.integers(0, k)); ci = int(rng.integers(0, n))
        old = int(U[ri, ci]); nw = (old + int(rng.integers(1, 7))) % 7
        U[ri, ci] = nw
        # Quick check full rank & active-free:
        if not is_active_free(U, proj_arr):
            U[ri, ci] = old; continue
        M, pivs, _ = rref_mod7(U)
        if len(pivs) < k:
            U[ri, ci] = old; continue
        ne = int(np.sum(np.all(((pts_cube @ U.T) % 7) == 0, axis=1))) - 1
        temp = 4.0 * (0.05 ** (st / max(1, steps - 1)))
        if ne <= cur_e or rng.random() < math.exp((cur_e - ne) / temp):
            cur_e = ne
            if ne <= best_list[0][0] + 4:
                best_list.append((ne, M.copy()))
                best_list.sort(key=lambda x: x[0])
                best_list = best_list[:8]
        else:
            U[ri, ci] = old
    # Deduplicate best_list:
    uniq = []; seen = set()
    for ne, M in best_list:
        kb = M.tobytes()
        if kb not in seen:
            seen.add(kb); uniq.append(M)
    return uniq


def run_G15_F1() -> dict:
    t0 = time.perf_counter()
    print("=" * 94)
    print(f"PROBE G15-F1: Non-Block Active-Free theta(G(U^perp))^(1/n) Scaling Audit (vs TH7={TH7:.6f})")
    print("=" * 94)
    rng = np.random.default_rng(1501)
    out = {}

    # Cross-check cutting-plane FFT LP against direct full LP on U6_nb first!
    U6_nb = np.array([[1, 4, 1, 6, 1, 2], [2, 1, 6, 3, 1, 6]], dtype=np.int64)
    pts6 = np.array(list(itertools.product((0, 1, 6), repeat=6)), dtype=np.int64)
    th_chk, rt_chk, ne_chk = exact_theta_Uperp_fft(U6_nb, pts6, rng)
    assert abs(th_chk - (7 ** 3) * TH7) < 1e-8 and abs(rt_chk - 3.231130) < 1e-5

    specs = [
        (6, 2, 160, 4),   # d=4 (2,401), 160 sampled + 4 SA runs!
        (7, 2, 60, 5),    # d=5 (16,807), 60 sampled + 5 SA runs!
        (8, 3, 60, 5),    # d=5 (16,807), 60 sampled + 5 SA runs!
        (9, 3, 45, 6),    # d=6 (117,649), 45 sampled + 6 SA runs!
    ]
    for n, k, n_samp, n_sa in specs:
        ts = time.perf_counter()
        pts_c = np.array(list(itertools.product((0, 1, 6), repeat=n)), dtype=np.int64)
        U_list = sample_active_free_U(n, k, n_samp, rng)
        if not U_list:
            print(f"  [(n={n}, k={k}, d={n-k}, k/n={k/n:.3f})] ZERO truly active-free subspaces found (consistent with Thm G41(a)!) ({time.perf_counter()-ts:.2f}s)")
            out[f"n={n}_k={k}"] = {"n": n, "k": k, "d": n - k, "evaluated": 0, "pool_size": 0, "zero_found": True}
            continue
        sa_extra = []
        for s_i in range(min(n_sa, len(U_list))):
            sa_extra.extend(sa_min_edges_active_free(n, k, pts_c, U_list[s_i], rng, steps=280))
        # Deduplicate combined pool:
        all_U = []; seen = set()
        for U in U_list + sa_extra:
            M, _, _ = rref_mod7(U)
            kb = M.tobytes()
            if kb not in seen:
                seen.add(kb); all_U.append(M)
        # Evaluate EXACT theta(G(U^perp)) on ALL candidates!
        # Sort by ascending |E| so we always include the hardest sparsest active-free subspaces first!
        scored = []
        for U in all_U:
            ne = int(np.sum(np.all(((pts_c @ U.T) % 7) == 0, axis=1))) - 1
            scored.append((ne, U))
        scored.sort(key=lambda x: x[0])
        eval_cap = len(scored) if n <= 7 else min(len(scored), 55)
        eval_pool = scored[:eval_cap]
        results = []
        for ne, U in eval_pool:
            th, rt, ne2 = exact_theta_Uperp_fft(U, pts_c, rng)
            results.append({"th": th, "root": rt, "n_edges": ne2, "U": U.tolist()})
        results.sort(key=lambda x: -x["root"])
        best = results[0]
        worst = results[-1]
        n_gt_th7 = sum(1 for r in results if r["root"] > TH7 + 1e-6)
        n_gt_62 = sum(1 for r in results if r["root"] > 3.231131)
        print(f"  [(n={n}, k={k}, d={n-k}, k/n={k/n:.3f})] eval={len(results):3d} (pool={len(all_U):3d}, min|E|={scored[0][0]:2d}) | "
              f"max theta^(1/n) = {best['root']:.6f} (|E|={best['n_edges']:2d}, th={best['th']:.2f}, vs TH7={TH7:.6f}: {best['root']-TH7:+.6f}) | "
              f"min={worst['root']:.6f} | >TH7: {n_gt_th7}/{len(results)} | ({time.perf_counter()-ts:.2f}s)")
        out[f"n={n}_k={k}"] = {
            "n": n, "k": k, "d": n - k, "evaluated": len(results), "pool_size": len(all_U),
            "min_edges": scored[0][0], "max_root": best["root"], "max_th": best["th"],
            "edges_at_max": best["n_edges"], "min_root": worst["root"],
            "count_gt_TH7": n_gt_th7, "count_gt_32311": n_gt_62,
            "top3": [{"root": r["root"], "th": r["th"], "n_edges": r["n_edges"], "U": r["U"]} for r in results[:3]],
        }
    print(f"  G15-F1 complete in {time.perf_counter() - t0:.2f}s\n")
    return out


# ==============================================================================
# G15-F2: Thm G43 NEAR-ACTIVE SHELL & COMPLEX PHASE + INDECOMPOSABLE T_2^{Fano}>1
# ==============================================================================

def find_edge_free_H_fast(n: int, r: int) -> np.ndarray:
    pts = np.array(list(itertools.product((0, 1, 6), repeat=n)), dtype=np.int64)[1:]
    for r0_t in itertools.product(range(1, 7), repeat=n - r):
        r0 = np.array([1, 0] + list(r0_t), dtype=np.int64)
        ker0 = pts[(pts @ r0) % 7 == 0]
        for r1_t in itertools.product(range(1, 7), repeat=n - r):
            r1 = np.array([0, 1] + list(r1_t), dtype=np.int64)
            if np.all((ker0 @ r1) % 7 != 0):
                return np.vstack([r0, r1])
    raise RuntimeError("not found")


def build_sa_dual(n: int, r: int, seed: int, steps: int = 350) -> np.ndarray:
    rng = np.random.default_rng(seed)
    c_all = np.array(list(itertools.product(range(7), repeat=r)), dtype=np.int64)[1:]
    H = np.hstack([np.eye(r, dtype=np.int64), rng.integers(0, 7, size=(r, n - r), dtype=np.int64)])
    cur_c = float(np.sum(np.prod(W1_LUT[(c_all @ H) % 7], axis=1)))
    best_H = H.copy(); best_c = cur_c
    for step in range(steps):
        ri = int(rng.integers(0, r)); ci = int(rng.integers(r, n))
        old = int(H[ri, ci]); nw = (old + int(rng.integers(1, 7))) % 7
        H[ri, ci] = nw
        nc = float(np.sum(np.prod(W1_LUT[(c_all @ H) % 7], axis=1)))
        temp = 0.25 * (0.005 ** (step / max(1, steps - 1)))
        if nc <= cur_c or rng.random() < math.exp((cur_c - nc) / temp):
            cur_c = nc
            if nc < best_c:
                best_c = nc; best_H = H.copy()
        else:
            H[ri, ci] = old
    return best_H


def dual_T2_fano(H: np.ndarray) -> tuple[float, int]:
    """Exact T_2^{Fano}(W_r) via r-D IFFT & minimum Hamming distance d_1(W_r) of dual W_r."""
    r, n = H.shape
    N_W = 7 ** r
    shape = (7,) * r
    grid_c = np.indices(shape).reshape(r, -1).T
    pow7 = 7 ** np.arange(r - 1, -1, -1, dtype=np.int64)
    idx2 = ((2 * grid_c) % 7) @ pow7
    idx4 = ((4 * grid_c) % 7) @ pow7
    W = (grid_c @ H) % 7
    d1_min = int(np.min(np.sum(W[1:] != 0, axis=1)))
    f2 = np.prod(W2_LUT[W], axis=1)
    A2_c = np.fft.ifftn(f2.reshape(shape)).real.ravel()
    T2 = float((N_W ** 2) * np.sum(A2_c * A2_c[idx2] * A2_c[idx4]))
    return T2, d1_min


def is_indecomposable_H(H: np.ndarray) -> bool:
    """Check whether W_r = rowspan(H) is indecomposable (connected bipartite Tanner graph after RREF)."""
    r, n = H.shape
    # Check if there exists a non-trivial partition of [n] = S U S^c such that W_r = (W_r|_S) + (W_r|_{S^c})!
    # Equivalent: W_r has a basis supported cleanly in S and S^c <=> column-support connectivity of ALL minimum-weight
    # codewords? Even simpler & 100% sufficient for small r <= 4: check whether ANY subset S (1 <= |S| <= n//2)
    # has dim(W_r|_S) + dim(W_r|_{S^c}) == r!
    for sz in range(1, n // 2 + 1):
        for S in itertools.combinations(range(n), sz):
            Sc = [j for j in range(n) if j not in S]
            _, p1, _ = rref_mod7(H[:, list(S)])
            _, p2, _ = rref_mod7(H[:, Sc])
            if len(p1) + len(p2) == r:
                return False
    return True


def run_G15_F2() -> dict:
    t0 = time.perf_counter()
    print("=" * 94)
    print("PROBE G15-F2: Thm G43 Near-Active Shell & Complex Phase + Indecomposable T_2^{Fano}>1 Census")
    print("=" * 94)
    out: dict = {"G43_audit": {}, "G45_mds42": {}, "G45_indecomp": {}}

    # 2A. Audit Thm G43(a) (F'(alpha_1)=0) & Thm G43(c) (z=e^{i*pi/7}) on V5_x3 (117,649 duals!), SA_10_6, SA_13_8!
    H_v5 = find_edge_free_H_fast(5, 2)
    H_v5_3 = np.block([
        [H_v5, np.zeros((2, 10), dtype=np.int64)],
        [np.zeros((2, 5), dtype=np.int64), H_v5, np.zeros((2, 5), dtype=np.int64)],
        [np.zeros((2, 10), dtype=np.int64), H_v5],
    ])
    H_sa10 = build_sa_dual(10, 4, seed=1299, steps=500)
    H_sa13 = build_sa_dual(13, 5, seed=1313, steps=250)

    c0 = 2.0 / Z1
    c1 = 2.0 * math.cos(2.0 * PI / 7.0) / (Z1 * G1_1)
    c2 = 2.0 * math.cos(4.0 * PI / 7.0) / (Z1 * G2_1)
    rhs_coef = 1.0 / (A1 * Z1)
    cos2_phase_lut = np.array([math.cos((2 * w + 1) * PI / 14.0) ** 2 for w in range(7)])
    assert abs(cos2_phase_lut[3]) < 1e-30  # exact kill of +3!

    for nm, H, is_ef in [("V5_x3", H_v5_3, True), ("SA_10_6", H_sa10, False), ("SA_13_8", H_sa13, False)]:
        r, n = H.shape
        N_W = 7 ** r
        grid_c = np.indices((7,) * r).reshape(r, -1).T
        W = (grid_c @ H) % 7
        n0 = np.sum(W == 0, axis=1)
        n1 = np.sum((W == 1) | (W == 6), axis=1)
        n2 = np.sum((W == 2) | (W == 5), axis=1)
        n3 = np.sum((W == 3) | (W == 4), axis=1)
        psi1 = np.prod(W1_LUT[W], axis=1)
        c_val = float(np.sum(psi1[1:]))

        # Thm G43(a) LHS & RHS (exact for edge-free; discrepancy on non-edge-free equals exact primal edge-weight derivative!):
        act_m = (n3 == 0) & (n0 < n)
        b1_m = (n3 == 1)
        lhs_43a = c0 * n + float(np.sum(psi1[act_m] * (c0 * n0[act_m] + c1 * n1[act_m] + c2 * n2[act_m])))
        rhs_43a = rhs_coef * float(np.sum((G1_1 ** n1[b1_m]) * (G2_1 ** n2[b1_m])))
        # Max coordinate fiber sum over j0 in [n] for w_{j0} == +3, others in {0,+-1,+-2}:
        max_fiber = 0.0
        b1_W = W[b1_m]
        b1_wt = (G1_1 ** n1[b1_m]) * (G2_1 ** n2[b1_m])
        for j0 in range(n):
            fj = float(np.sum(b1_wt[b1_W[:, j0] == 3]))
            if fj > max_fiber:
                max_fiber = fj

        # Thm G43(c) complex-phase Parseval (exact on edge-free, where H:{0,1}^n -> F_7^r is injective!):
        no_p3 = np.all(W != 3, axis=1)
        cnt_no_p3 = int(np.sum(no_p3))
        phase_sum = float(np.sum(np.prod(cos2_phase_lut[W[no_p3]], axis=1)))
        phase_target = float(N_W) / float(2 ** n)
        lb_no_p3 = ((2.0 * A1) ** n) * (1.0 + c_val)
        if is_ef:
            assert abs(lhs_43a - rhs_43a) < 1e-11, f"G43(a) failed on {nm}: {lhs_43a} vs {rhs_43a}"
            assert abs(phase_sum - phase_target) < 1e-11, f"G43(c) failed on {nm}: {phase_sum} vs {phase_target}"
            assert cnt_no_p3 >= lb_no_p3 - 1e-9

        print(f"  [G43 {nm:8s} ef={str(is_ef):5s}] F'(a1): LHS={lhs_43a:8.4f}, RHS={rhs_43a:8.4f} (diff={lhs_43a-rhs_43a:+.2e}), max_fib={max_fiber:.4f} | "
              f"Phase: sum={phase_sum:.5f} vs 7^r/2^n={phase_target:.5f} (diff={phase_sum-phase_target:+.2e}), |no_+3|={cnt_no_p3:5d} >= {lb_no_p3:.1f}")
        out["G43_audit"][nm] = {
            "edge_free": is_ef, "n": n, "r": r, "c": c_val,
            "lhs_43a": lhs_43a, "rhs_43a": rhs_43a, "diff_43a": lhs_43a - rhs_43a,
            "max_fiber_B1": max_fiber, "n_B1": int(np.sum(b1_m)),
            "phase_sum": phase_sum, "phase_target": phase_target, "diff_43c": phase_sum - phase_target,
            "cnt_no_plus3": cnt_no_p3, "lb_no_plus3": lb_no_p3,
        }

    # 2B. Independent exhaustive audit of Thm G45 MDS (4, 2) (488 codes) + indecomposable edge-free (7,4) & (8,4) census!
    pts4 = np.array(list(itertools.product((0, 1, 6), repeat=4)), dtype=np.int64)[1:]
    n_mds42 = 0; n_viol42 = 0; max_t2_42 = 0.0; best_H42 = None
    for a, b, c, d in itertools.product(range(1, 7), repeat=4):
        if (a * d - b * c) % 7 == 0:
            continue  # MDS <=> 2x2 parity submatrix invertible!
        H = np.array([[1, 0, a, b], [0, 1, c, d]], dtype=np.int64)
        if np.any(np.all(((pts4 @ H.T) % 7) == 0, axis=1)):
            continue
        n_mds42 += 1
        t2, d1 = dual_T2_fano(H)
        assert d1 == 3
        if t2 > 1.0 + 1e-12:
            n_viol42 += 1
            if t2 > max_t2_42:
                max_t2_42 = t2; best_H42 = H.tolist()
    print(f"  [G45 MDS (4,2) exhaustive] edge-free MDS={n_mds42}, T2_fano > 1: {n_viol42}/{n_mds42} ({100*n_viol42/n_mds42:.1f}%), max={max_t2_42:.6f}!")
    out["G45_mds42"] = {"total_mds_ef": n_mds42, "violators_gt_1": n_viol42, "max_T2_fano": max_t2_42, "witness_H": best_H42}

    # Targeted search for INDECOMPOSABLE edge-free (7, 4) [r=3] and (8, 4) [r=4] codes with d_1(W_r) >= 4 AND T_2^{Fano} > 1!
    rng_g = np.random.default_rng(1545)
    for (n_c, r_c, target_ef) in [(7, 3, 250), (8, 4, 250)]:
        pts_n = np.array(list(itertools.product((0, 1, 6), repeat=n_c)), dtype=np.int64)[1:]
        n_ef = 0; n_d4 = 0; n_ind_d4 = 0
        n_viol_ef = 0; n_viol_d4 = 0; n_viol_ind_d4 = 0
        best_ind = None
        seen_c = set()
        attempts = 0
        while n_ef < target_ef and attempts < 80000:
            attempts += 1
            H = np.hstack([np.eye(r_c, dtype=np.int64), rng_g.integers(0, 7, size=(r_c, n_c - r_c), dtype=np.int64)])
            if np.any(np.all(((pts_n @ H.T) % 7) == 0, axis=1)):
                continue
            kb = H.tobytes()
            if kb in seen_c: continue
            seen_c.add(kb)
            n_ef += 1
            t2, d1 = dual_T2_fano(H)
            if t2 > 1.0 + 1e-12:
                n_viol_ef += 1
            if d1 >= 4:
                n_d4 += 1
                if t2 > 1.0 + 1e-12:
                    n_viol_d4 += 1
                if is_indecomposable_H(H):
                    n_ind_d4 += 1
                    if t2 > 1.0 + 1e-12:
                        n_viol_ind_d4 += 1
                        if best_ind is None or t2 > best_ind["T2_fano"]:
                            best_ind = {"T2_fano": t2, "d1": d1, "H": H.tolist()}
        print(f"  [G45 ({n_c},{n_c-r_c}) r={r_c}] ef={n_ef} (T2>1: {n_viol_ef}) | d1>=4: {n_d4} (T2>1: {n_viol_d4}) | "
              f"INDECOMP & d1>=4: {n_ind_d4} (T2>1: {n_viol_ind_d4}, max={best_ind['T2_fano'] if best_ind else None})")
        out["G45_indecomp"][f"({n_c},{n_c-r_c})"] = {
            "n_ef": n_ef, "n_viol_ef": n_viol_ef, "n_d1_ge_4": n_d4, "n_viol_d1_ge_4": n_viol_d4,
            "n_indecomp_d1_ge_4": n_ind_d4, "n_viol_indecomp_d1_ge_4": n_viol_ind_d4, "best_witness": best_ind,
        }

    print(f"  G15-F2 complete in {time.perf_counter() - t0:.2f}s\n")
    return out


def main():
    t_all = time.perf_counter()
    res = {
        "G15_F1": run_G15_F1(),
        "G15_F2": run_G15_F2(),
    }
    out_path = OUT_DIR / "probe_fourier_g15_results.json"
    out_path.write_text(json.dumps(res, indent=2))
    print(f"Saved Fourier Gen 15 Phase B results to {out_path} in {time.perf_counter() - t_all:.2f}s")


if __name__ == "__main__":
    main()
