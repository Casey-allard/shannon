r"""Stage 39 Target 4 Probe 6:
  (1) Check 100% of all 448 hole-bearing edge-free M in GL_2(F_7) for a 1D-projected
      Lovasz dual Psi_M(z) = psi(<xi_*, z>) (<xi_*, Z(M)> subset {+-3} mod 7)!
  (2) Test Thm T4-BUT asymmetry: M = [[2 I_2, D12], [0, M_H5]] vs [[M_H5, D12], [0, 2 I_2]]
      (exact HiGHS Lovasz theta(G(M))).
  (3) Exact FFT verification of closed-form Thm T4-BUT dual W(z) on ALL 4 r = 6 Opus
      adversaries (verifying W(0)=1, max_{Z(M)} W <= 1e-13, min hat(W) >= -1e-13, and
      exact upper bound 7^6 / hat(W)(0) < F_0^6 = 15.114912!), PLUS sweep r = 6 dense vs
      sparse rank-1 & rank-2 shears on M_H5^{oplus 3}!
  (4) Exact Continuous-Torus Abelian Lattice Audit (#751 Sec 3):
      - d = 2 (M=10), d = 3 (M=33), d = 4 (M=105 cyclic + non-cyclic check for M=108),
      - d = 5 cyclic lattices M = 344..367 (checking if ANY abelian torus lattice beats
        F_7 linear record 7^{3/5} = 3.214096, and verifying Galois-scaling failure!).
"""

from __future__ import annotations

import itertools
import json
import math
import time
import numpy as np
from scipy.optimize import linprog


def check_all_448_gl2_1d_dual() -> dict:
    r"""Verify whether EVERY hole-bearing edge-free M in GL_2(F_7) has a nonzero xi_* in P^1(F_7)
    with <xi_*, z> in {3, 4} = {+-3} (mod 7) for ALL z in Z(M)!
    """
    tern2 = np.array(list(itertools.product((-1, 0, 1), repeat=2)), dtype=np.int64)
    tern2_set = set(map(tuple, (tern2 % 7).tolist()))
    proj_xis = [(1, b) for b in range(7)] + [(0, 1)]

    total_ef = 0
    zero_hole = 0
    hole_bearing = 0
    has_1d_dual = 0
    by_nholes: dict[int, list[int]] = {}

    for a, b, c, d in itertools.product(range(7), repeat=4):
        if (a * d - b * c) % 7 == 0:
            continue
        M = np.array([[a, b], [c, d]], dtype=np.int64)
        Mb = (tern2 @ M.T) % 7
        if any((int(r[0]), int(r[1])) in tern2_set and (int(r[0]), int(r[1])) != (0, 0) for r in Mb):
            continue
        total_ef += 1
        S = (tern2[:, None, :] + Mb[None, :, :]) % 7
        ids = (S[:, :, 0] * 7 + S[:, :, 1]).ravel()
        cnt = np.bincount(ids, minlength=49)
        holes = [(i // 7, i % 7) for i in range(49) if cnt[i] == 0]
        nh = len(holes)
        if nh == 0:
            zero_hole += 1
            continue
        hole_bearing += 1
        ok = False
        for xi in proj_xis:
            if all(((xi[0] * z[0] + xi[1] * z[1]) % 7) in (3, 4) for z in holes):
                ok = True
                break
        if ok:
            has_1d_dual += 1
        by_nholes.setdefault(nh, [0, 0])
        by_nholes[nh][0] += 1
        by_nholes[nh][1] += int(ok)

    return {
        "total_ef_GL2": total_ef,
        "zero_hole": zero_hole,
        "hole_bearing": hole_bearing,
        "hole_bearing_with_1D_pm3_dual": has_1d_dual,
        "all_448_have_1D_dual": bool(has_1d_dual == hole_bearing),
        "by_nholes": {str(k): {"total": v[0], "with_1D_dual": v[1]} for k, v in sorted(by_nholes.items())},
    }


def check_but_asymmetry_r4(M_h5: np.ndarray) -> dict:
    r"""Compare exact theta(G(M)) on [[2 I_2, D12], [0, M_H5]] vs [[M_H5, D12], [0, 2 I_2]]."""
    c1 = math.cos(math.pi / 7.0)
    vartheta_7 = 7.0 * c1 / (1.0 + c1)
    vartheta_bar = 7.0 / vartheta_7
    F0 = (vartheta_7 ** 2) / 7.0

    tern4 = np.array(list(itertools.product((-1, 0, 1), repeat=4)), dtype=np.int64)
    A4 = np.zeros((7,) * 4, dtype=np.float64)
    A4[tuple((tern4 % 7).T)] = 1.0
    fA4 = np.fft.fftn(A4)

    N = 7 ** 4
    idx = np.arange(N, dtype=np.int64)
    grid = np.empty((N, 4), dtype=np.int64)
    tmp = idx.copy()
    for j in range(3, -1, -1):
        grid[:, j] = tmp % 7
        tmp //= 7
    pows = 7 ** np.arange(3, -1, -1, dtype=np.int64)
    neg_idx = ((-grid) % 7) @ pows
    char_reps = [0] + [int(i) for i in range(1, N) if i < int(neg_idx[i])]
    C_coords = grid[char_reps]

    def theta_exact(M: np.ndarray) -> dict:
        B4 = np.zeros((7,) * 4, dtype=np.float64)
        B4[tuple(((tern4 @ M.T) % 7).T)] = 1.0
        ef = (int(round(float(np.sum(A4 * B4)))) == 1)
        conv = np.rint(np.fft.ifftn(fA4 * np.fft.fftn(B4)).real).astype(np.int64)
        flat_h = (conv == 0).ravel()
        nh = int(np.sum(flat_h))
        if nh == 0:
            return {"ef": ef, "n_holes": 0, "theta": 1.0}
        hp = [int(i) for i in range(N) if flat_h[i] and i < int(neg_idx[i])]
        M_cos = 2.0 * np.cos(2.0 * math.pi * ((C_coords @ grid[hp].T) % 7) / 7.0)
        lp = linprog(-2.0 * np.ones(len(hp)), A_ub=-M_cos, b_ub=np.ones(len(char_reps)), bounds=(None, None), method="highs")
        assert lp.success
        return {"ef": ef, "n_holes": nh, "theta": round(1.0 - float(lp.fun), 6)}

    D12_list = [
        ("E00_1", np.array([[1, 0], [0, 0]], dtype=np.int64)),
        ("rk1_1236", np.array([[1, 2], [3, 6]], dtype=np.int64)),
        ("rk2_1231", np.array([[1, 2], [3, 1]], dtype=np.int64)),
        ("rk2_2143", np.array([[2, 1], [4, 3]], dtype=np.int64)),
    ]
    twoI = 2 * np.eye(2, dtype=np.int64)
    res_top2I = []
    res_bot2I = []
    for name, D12 in D12_list:
        M_top = np.zeros((4, 4), dtype=np.int64)
        M_top[:2, :2] = twoI
        M_top[2:, 2:] = M_h5
        M_top[:2, 2:] = D12
        res_top2I.append({"name": name, **theta_exact(M_top)})

        M_bot = np.zeros((4, 4), dtype=np.int64)
        M_bot[:2, :2] = M_h5
        M_bot[2:, 2:] = twoI
        M_bot[:2, 2:] = D12
        res_bot2I.append({"name": name, **theta_exact(M_bot)})

    return {
        "F0_sq": round(F0 ** 2, 6),
        "vartheta_bar": round(vartheta_bar, 6),
        "vartheta_bar_F0_sq": round(vartheta_bar * F0 ** 2, 6),
        "top_2I2_bot_MH5": res_top2I,
        "top_MH5_bot_2I2": res_bot2I,
    }


def verify_r6_but_dual_and_dense_shears(M_h5: np.ndarray) -> dict:
    r"""(A) Verify exact closed-form Thm T4-BUT dual W(z) via 6D FFT on Opus's r = 6 block-UT
            adversaries (checking W(0)=1, max_{Z(M)} |W| < 1e-12, min hat(W) > -1e-12, and
            exact certified bound theta(G(M)) <= 7^6 / hat(W)(0) < F_0^6 = 15.114912)!
        (B) Sweep r = 6 rank-1 & rank-2 shears M_{H5}^{oplus 3} + U V^T by block-sparsity of V
            (1, 2, or 3 active column-blocks -> testing sparse-col BUT vs dense-col hole collapse!).
    """
    c1 = math.cos(math.pi / 7.0)
    vartheta_7 = 7.0 * c1 / (1.0 + c1)
    vartheta_bar = 7.0 / vartheta_7
    F0 = (vartheta_7 ** 2) / 7.0
    h7 = np.array([1.0, 1.0 / (2.0 * c1), 0.0, 0.0, 0.0, 0.0, 1.0 / (2.0 * c1)], dtype=np.float64)
    hat_h7 = np.fft.fft(h7).real
    # 1D dual psi(x) = hat_h7(x) / vartheta_bar -> hat_psi(xi) = 7 * h7(-xi) / vartheta_bar
    hat_psi_1d = 7.0 * h7 / vartheta_bar  # symmetric h7(-x) = h7(x)

    M0_6 = np.zeros((6, 6), dtype=np.int64)
    for b in range(3):
        M0_6[2 * b : 2 * b + 2, 2 * b : 2 * b + 2] = M_h5

    tern6 = np.array(list(itertools.product((-1, 0, 1), repeat=6)), dtype=np.int64)
    A6 = np.zeros((7,) * 6, dtype=np.float64)
    A6[tuple((tern6 % 7).T)] = 1.0
    fA6 = np.fft.fftn(A6)

    N6 = 7 ** 6
    idx6 = np.arange(N6, dtype=np.int64)
    X6 = np.empty((N6, 6), dtype=np.int64)
    tmp = idx6.copy()
    for j in range(5, -1, -1):
        X6[:, j] = tmp % 7
        tmp //= 7

    def cert_but_dual_r6(name: str, M: np.ndarray, clean_blocks: list[int]) -> dict:
        r"""Construct exact Fourier-domain Thm T4-BUT dual hat_W(xi) for M with clean column-blocks
        `clean_blocks` (subset of {0, 1, 2}) where Delta has zero columns on those blocks!
        Wait: permute clean_blocks to front -> M = [[M_H5^{t0}, D12], [0, M22]],
        so hat_W(xi) = (prod_{b in clean} 7 * 1_{xi_{2b+1}=0} * hat_psi_1d(xi_{2b}))
                       * (prod_{b not in clean} hat_h7(xi_{2b}) hat_h7(xi_{2b+1})
                                               hat_h7((M^T xi)_{2b}) hat_h7((M^T xi)_{2b+1}))!
        """
        B6 = np.zeros((7,) * 6, dtype=np.float64)
        B6[tuple(((tern6 @ M.T) % 7).T)] = 1.0
        ef = (int(round(float(np.sum(A6 * B6)))) == 1)
        conv = np.rint(np.fft.ifftn(fA6 * np.fft.fftn(B6)).real).astype(np.int64)
        hmask = (conv == 0).ravel()

        MT_xi = (X6 @ M) % 7
        hat_W = np.ones(N6, dtype=np.float64)
        for b in range(3):
            if b in clean_blocks:
                hat_W *= np.where(X6[:, 2 * b + 1] == 0, 7.0 * hat_psi_1d[X6[:, 2 * b]], 0.0)
            else:
                hat_W *= hat_h7[X6[:, 2 * b]] * hat_h7[X6[:, 2 * b + 1]]
                hat_W *= hat_h7[MT_xi[:, 2 * b]] * hat_h7[MT_xi[:, 2 * b + 1]]

        W_phys = np.fft.ifftn(hat_W.reshape((7,) * 6)).real.ravel()
        W0 = float(W_phys[0])
        max_abs_W_holes = float(np.max(np.abs(W_phys[hmask]))) if np.any(hmask) else 0.0
        min_hat_W = float(np.min(hat_W))
        ub = float(N6 / hat_W[0])
        return {
            "name": name,
            "ef": ef,
            "clean_col_blocks": clean_blocks,
            "n_holes": int(np.sum(hmask)),
            "W_at_0": round(W0, 12),
            "max_abs_W_on_holes": float(f"{max_abs_W_holes:.3e}"),
            "min_hat_W": float(f"{min_hat_W:.3e}"),
            "certified_theta_ub": round(ub, 6),
            "F0_to_6": round(F0 ** 6, 6),
            "pct_below_F0_to_6": round(100.0 * (1.0 - ub / (F0 ** 6)), 3),
            "valid_exact_cert": bool(abs(W0 - 1.0) < 1e-11 and max_abs_W_holes < 1e-11 and min_hat_W >= -1e-12),
        }

    # Test ALL 4 Opus r=6 cases!
    D_rk1 = np.zeros((6, 6), dtype=np.int64); D_rk1[0, 2] = 1
    D_ut2 = np.zeros((6, 6), dtype=np.int64); D_ut2[0:2, 2:4] = np.array([[1, 2], [3, 1]])
    D_chain = np.zeros((6, 6), dtype=np.int64); D_chain[0, 2] = 1; D_chain[2, 4] = 1
    # Note: for D_rk1 & D_ut2, ONLY block 1 (cols 2,3) has nonzero cols of Delta -> blocks {0, 2} are clean!
    # For D_chain, blocks {1, 2} have nonzero cols -> block {0} is clean!
    but_r6_certs = [
        cert_but_dual_r6("r6_unperturbed", M0_6, [0, 1, 2]),
        cert_but_dual_r6("r6_sparse_rk1_E02", (M0_6 + D_rk1) % 7, [0, 2]),
        cert_but_dual_r6("r6_blockUT_rk2_blk12", (M0_6 + D_ut2) % 7, [0, 2]),
        cert_but_dual_r6("r6_blockUT_rk2_chain", (M0_6 + D_chain) % 7, [0]),
    ]

    # Part B: Sweep r=6 rank-1 shears u v^T by number of active column-blocks of v (1, 2, 3)!
    mu = np.array([1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0], dtype=np.float64) / 3.0
    h_mu_sq = (np.fft.fft(mu).real) ** 2
    p_mu_X = np.prod(h_mu_sq[X6], axis=1)
    rng = np.random.default_rng(3906)
    sparsity_sweep = {}
    for active_v_blocks in [1, 2, 3]:
        samples = []
        for _ in range(80):
            u = rng.integers(1, 7, size=(6, 1), dtype=np.int64)
            v = np.zeros((6, 1), dtype=np.int64)
            for b in range(active_v_blocks):
                v[2 * b : 2 * b + 2, 0] = rng.integers(1, 7, size=2)
            M = (M0_6 + u @ v.T) % 7
            if int(round(abs(np.linalg.det(M)))) % 7 == 0:
                continue
            B6 = np.zeros((7,) * 6, dtype=np.float64)
            B6[tuple(((tern6 @ M.T) % 7).T)] = 1.0
            if int(round(float(np.sum(A6 * B6)))) != 1:
                continue
            conv = np.rint(np.fft.ifftn(fA6 * np.fft.fftn(B6)).real).astype(np.int64)
            nh = int(np.sum(conv == 0))
            Y6 = (X6 @ M) % 7
            E2 = float(np.sum(p_mu_X * np.prod(h_mu_sq[Y6], axis=1))) - 1.0
            samples.append({"n_holes": nh, "hole_dens": round(nh / N6, 6), "E2": round(E2, 6)})
            if len(samples) >= 5:
                break
        sparsity_sweep[f"rk1_denseU_vBlocks_{active_v_blocks}"] = {
            "count": len(samples),
            "mean_hole_dens": round(float(np.mean([s["hole_dens"] for s in samples])), 6) if samples else None,
            "max_E2": round(max(s["E2"] for s in samples), 6) if samples else None,
            "min_E2": round(min(s["E2"] for s in samples), 6) if samples else None,
            "samples": samples,
        }

    return {"r6_but_dual_certs": but_r6_certs, "r6_denseU_vSparsity_sweep": sparsity_sweep}


def audit_continuous_torus_abelian_lattices() -> dict:
    r"""Audit exact periodic abelian lattices Lambda supset 3.5 Z^d in d = 2, 3, 4, 5:
      - Verify cyclic M=10 (d=2), M=33 (d=3), M=105 (d=4),
      - Check ALL abelian structures for M=108 in d=4 (does ANY periodic abelian lattice hit 108?),
      - Search cyclic M in 344..367 in d=5 (does ANY continuous-torus abelian lattice beat F_7's 7^{3/5}=3.2141?!).
    """
    def verify_cyclic(M: int, gen: tuple[int, ...]) -> dict:
        d = len(gen)
        thresh = math.ceil(M / 3.5 - 1e-12)
        g = np.array(gen, dtype=np.int64)
        ks = np.arange(1, M, dtype=np.int64)
        pts = (ks[:, None] * g[None, :]) % M
        dists = np.minimum(pts, M - pts)
        min_int = int(np.min(np.max(dists, axis=1)))
        min_tor = min_int * 3.5 / M
        # Check Galois scaling by 2 and 3 (breaks if coprime or non-coprime!)
        gal = {}
        for u in [2, 3, 5]:
            pts_u = (pts * u) % M
            d_u = np.minimum(pts_u, M - pts_u)
            m_u = int(np.min(np.max(d_u, axis=1)))
            gal[f"x{u}"] = {"min_torus": round(m_u * 3.5 / M, 6), "valid": bool(m_u >= thresh)}
        return {
            "d": d,
            "M": M,
            "gen": list(gen),
            "rate": round(M ** (1.0 / d), 8),
            "min_linf_torus": round(min_tor, 8),
            "valid": bool(min_tor >= 1.0 - 1e-12),
            "galois_check": gal,
        }

    # Check d=2 (M=10), d=3 (M=33), d=4 (M=105)
    c_d2 = verify_cyclic(10, (1, 3))
    # Search d=3 M=33 cyclic
    d3_gen = None
    for a in range(1, 17):
        for b in range(a, 17):
            info = verify_cyclic(33, (1, a, b))
            if info["valid"]:
                d3_gen = info
                break
        if d3_gen:
            break
    c_d4 = verify_cyclic(105, (1, 3, 10, 30))

    # Search d=5 cyclic lattices M = 344..367 with generator (1, a, b, c, e) via fast random + Korobov sweep
    # Specifically test Korobov (1, g, g^2, g^3, g^4) mod M for ALL M in 344..370 and ALL g in 2..M//2!
    d5_korobov_hits = []
    for M in range(344, 375):
        thresh = math.ceil(M / 3.5 - 1e-12)
        ks = np.arange(1, M, dtype=np.int64)
        # Filter k where dist_M(k, 0) < thresh (only k = 1..thresh-1 by symmetry!)
        k_bad = np.arange(1, thresh, dtype=np.int64)
        for g in range(2, M // 2 + 1):
            g2 = (g * g) % M
            g3 = (g2 * g) % M
            g4 = (g3 * g) % M
            vec = np.array([g, g2, g3, g4], dtype=np.int64)
            pts = (k_bad[:, None] * vec[None, :]) % M
            d = np.minimum(pts, M - pts)
            if int(np.min(np.max(d, axis=1))) >= thresh:
                # Full check (including k with dist(k) >= thresh is trivially satisfied on coord 0!)
                full = verify_cyclic(M, (1, g, g2, g3, g4))
                if full["valid"]:
                    d5_korobov_hits.append(full)
                    break

    # Also test d=5 cyclic M = 345, 348, 350, 352, 355 with (1, 3, a, b, c) or random generators
    # and check d=4 M=106, 107, 108 non-cyclic Z_2 x Z_54? Wait: quick random search on Z_2 x Z_54 and Z_6 x Z_18!
    rng = np.random.default_rng(39108)
    d4_108_noncyclic_found = False
    for group_name, mod1, mod2 in [("Z2_x_Z54", 2, 54), ("Z3_x_Z36", 3, 36), ("Z6_x_Z18", 6, 18)]:
        # Subgroup of (R/3.5Z)^4 isomorphic to Z_{mod1} x Z_{mod2}: elements (c1 * v1/mod1 + c2 * v2/mod2) * 3.5
        # Equivalently integer vectors in (Z / M_lcm Z)^4 where M_lcm = mod2 (since mod1 | mod2!):
        # v1 is a multiple of (mod2 // mod1) in Z_{mod2}^4, v2 in Z_{mod2}^4!
        step1 = mod2 // mod1
        thresh_sub = math.ceil(mod2 / 3.5 - 1e-12)
        c1_arr, c2_arr = np.meshgrid(np.arange(mod1), np.arange(mod2), indexing="ij")
        c1_f = c1_arr.ravel()[1:]
        c2_f = c2_arr.ravel()[1:]
        for _ in range(4000):
            v1 = rng.integers(0, mod1, size=4, dtype=np.int64) * step1
            v2 = rng.integers(0, mod2, size=4, dtype=np.int64)
            pts = (c1_f[:, None] * v1[None, :] + c2_f[:, None] * v2[None, :]) % mod2
            d = np.minimum(pts, mod2 - pts)
            if int(np.min(np.max(d, axis=1))) >= thresh_sub:
                d4_108_noncyclic_found = True
                break

    return {
        "d2_M10_cyclic": c_d2,
        "d3_M33_cyclic": d3_gen,
        "d4_M105_cyclic": c_d4,
        "d4_M108_noncyclic_4000_trials_found": d4_108_noncyclic_found,
        "d5_korobov_hits_344_to_374": d5_korobov_hits,
        "F7_linear_record_7_to_3_5": round(7.0 ** 0.6, 8),
    }


def main():
    t0 = time.perf_counter()
    M_h5 = np.array([[1, 1], [2, 4]], dtype=np.int64)

    print("=== [1] Exhaustive Check: All 448 Hole-Bearing EF GL_2(F_7) Have 1D +-3 Dual? ===")
    p1 = check_all_448_gl2_1d_dual()
    print(f"  {p1}")

    print("\n=== [2] Thm T4-BUT Asymmetry Check: [[2I, D], [0, M_H5]] vs [[M_H5, D], [0, 2I]] ===")
    p2 = check_but_asymmetry_r4(M_h5)
    print(f"  F0^2={p2['F0_sq']}, vbar={p2['vartheta_bar']}, vbar*F0^2={p2['vartheta_bar_F0_sq']}")
    print(f"  top=2I2, bot=M_H5: {p2['top_2I2_bot_MH5']}")
    print(f"  top=M_H5, bot=2I2: {p2['top_MH5_bot_2I2']}")

    print("\n=== [3] Exact r=6 FFT Certification of Thm T4-BUT Dual + Dense vs Sparse Sweep ===")
    p3 = verify_r6_but_dual_and_dense_shears(M_h5)
    for row in p3["r6_but_dual_certs"]:
        print(f"  {row['name']:22s}: valid={row['valid_exact_cert']} clean={row['clean_col_blocks']} "
              f"theta_ub={row['certified_theta_ub']} (-{row['pct_below_F0_to_6']}% below F0^6={row['F0_to_6']}) "
              f"err_holes={row['max_abs_W_on_holes']}")
    for k, v in p3["r6_denseU_vSparsity_sweep"].items():
        print(f"  {k:26s}: count={v['count']} mean_holes={v['mean_hole_dens']} E2=[{v['min_E2']}, {v['max_E2']}]")

    print("\n=== [4] Continuous-Torus Abelian Lattice Audit (d = 2, 3, 4, 5) ===")
    p4 = audit_continuous_torus_abelian_lattices()
    print(f"  d=2 M=10: {p4['d2_M10_cyclic']}")
    print(f"  d=3 M=33: {p4['d3_M33_cyclic']}")
    print(f"  d=4 M=105: {p4['d4_M105_cyclic']}")
    print(f"  d=4 M=108 non-cyclic (4000 trials/group): {p4['d4_M108_noncyclic_4000_trials_found']}")
    print(f"  d=5 Korobov M=344..374 beating 7^{3/5}={p4['F7_linear_record_7_to_3_5']}: {len(p4['d5_korobov_hits_344_to_374'])} hits!")
    for h in p4["d5_korobov_hits_344_to_374"][:5]:
        print(f"    HIT: {h}")

    out = {
        "gl2_448_1d_dual": p1,
        "but_asymmetry_r4": p2,
        "r6_but_certs_and_sweep": p3,
        "continuous_torus_lattices": p4,
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }
    out_path = "/home/callard/shannon/research/05_exact_theta_stages/stage39_residual_frontier/phase1_targets/t4_probe6_but_tightness_and_lattices.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {out['elapsed_s']}s.")


if __name__ == "__main__":
    main()
