#!/usr/bin/env python3
"""Track C - Deliverable 3: Cross-Pollination Bridges to Track A & Track B.
Part 1 (To Track A): Exact Fourier-dual projection Q_I(xi) = (1/|I|) u_xi u_xi^*
  commutator geometry ||[Q_I(xi), Q_I(eta)]||_F^2 = 2 r(eta-xi)(1 - r(eta-xi))
  across Core vs High(+-3 / +-2) modes on C_5^2, C_5^4 (linear & keyed-flat),
  C_7^{1..7} real champions (3, 10, 33, 108, 367_I, 367_X, 1118, 3674), plus
  exact additive energy and Lovasz-weighted commutator benchmarks.
Part 2 (To Track B): Exact comparison of Dual-Bohr frames (Y5_I, Y5_X, T=Y5_X Y5_I^{-1},
  Y5_negacyc, Y4_108) against Track B dense-shear champions (S41-11 M_Opus, th_219)
  on edge-freeness, 4-view BUT, weight-3 [1,1,2] spectrum, Delta_2 island, AND
  reverse Dual-Bohr box test of th_219 in C_7^6.
"""
from __future__ import annotations

import json
import math
import os
import re
import time
from collections import Counter
from itertools import product

import numpy as np

os.environ["CUDA_VISIBLE_DEVICES"] = ""
os.environ["OMP_NUM_THREADS"] = "6"
os.environ["OPENBLAS_NUM_THREADS"] = "6"
os.environ["MKL_NUM_THREADS"] = "6"

OUT_JSON = "/home/callard/shannon/research/06_socratic_steps/socratic_step12_triad/track_c/track_ab_bridges_out.json"


def verify_cqd_is(pts: np.ndarray, q: int) -> None:
    """Direct raw-coordinate 0-conflict check on C_q^{\boxtimes d}."""
    m, d = pts.shape
    assert len({tuple(int(x) for x in row) for row in pts}) == m, "Duplicate vertex!"
    # Vectorized exact check via grid convolution (exact for q^d <= 1e6)
    grid = np.zeros((q,) * d, dtype=np.int16)
    grid[tuple(pts[:, j] for j in range(d))] = 1
    nb = grid.copy()
    for ax in range(d):
        nb = np.roll(nb, -1, axis=ax) + nb + np.roll(nb, 1, axis=ax)
    vals = nb[tuple(pts[:, j] for j in range(d))]
    assert np.all(vals == 1), f"Conflict detected! max closed-nb count = {int(np.max(vals))}"


def parse_trie_from_lean(lean_text: str, def_name: str) -> np.ndarray:
    m = re.search(
        rf"def\s+{re.escape(def_name)}\b.*?:=(.*?)(?:\n\n|\n/--|\ntheorem |\ndef |\nprivate )",
        lean_text,
        re.S,
    )
    assert m, f"Could not find {def_name}"
    tokens = re.findall(r"\(|\)|\.node|\.empty|\.leaf", m.group(1))
    pos = 0

    def parse_expr():
        nonlocal pos
        tok = tokens[pos]
        if tok == "(":
            pos += 1
            v = parse_expr()
            pos += 1
            return v
        elif tok == ".empty":
            pos += 1
            return None
        elif tok == ".leaf":
            pos += 1
            return "LEAF"
        elif tok == ".node":
            pos += 1
            return [parse_expr() for _ in range(7)]
        raise ValueError(tok)

    tree = parse_expr()
    pts = []

    def dfs(node, prefix):
        if node is None:
            return
        if node == "LEAF":
            pts.append(prefix)
            return
        for digit, ch in enumerate(node):
            dfs(ch, prefix + (digit,))

    dfs(tree, ())
    return np.array(pts, dtype=np.int16)


def decode_base7(verts: list[int], d: int) -> np.ndarray:
    return np.array([[(v // (7**j)) % 7 for j in range(d)] for v in verts], dtype=np.int16)


def analyze_fourier_commutators(name: str, pts: np.ndarray, q: int, direct_check: bool = False) -> dict:
    """Compute exact Q_I(xi) commutator invariants on C_q^d."""
    verify_cqd_is(pts, q)
    m, d = pts.shape
    N = q**d
    grid = np.zeros((q,) * d, dtype=np.float64)
    grid[tuple(pts[:, j] for j in range(d))] = 1.0
    fhat = np.fft.fftn(grid)
    r = (fhat.real**2 + fhat.imag**2) / (m * m)  # r(Delta) in [0, 1]
    assert abs(r.flat[0] - 1.0) < 1e-12
    assert abs(float(np.sum(r)) - N / m) < 1e-9

    # Exact pair commutator kernel K(Delta) = 2 r(Delta) (1 - r(Delta)) = ||[Q(xi), Q(xi+Delta)]||_F^2
    K = 2.0 * r * (1.0 - r)

    # Direct matrix verification on small d!
    direct_max_err = None
    if direct_check:
        omega = np.exp(-2j * np.pi / q)
        xis = np.indices((q,) * d).reshape(d, -1).T
        # Build all Q(xi) = (1/m) u u^*
        phases = omega ** (xis @ pts.T)  # (N, m)
        max_e = 0.0
        # Check 200 pairs including (0, xi) and random (xi, eta)
        rng = np.random.default_rng(0)
        idx_pairs = [(0, i) for i in range(min(N, 50))] + [
            (int(rng.integers(0, N)), int(rng.integers(0, N))) for _ in range(150)
        ]
        for a, b in idx_pairs:
            ua = phases[a][:, None]
            ub = phases[b][:, None]
            Qa = (ua @ ua.conj().T) / m
            Qb = (ub @ ub.conj().T) / m
            comm = Qa @ Qb - Qb @ Qa
            val_dir = float(np.sum(np.abs(comm) ** 2))
            delta = tuple((int(xis[b, j]) - int(xis[a, j])) % q for j in range(d))
            val_ana = float(K[delta])
            max_e = max(max_e, abs(val_dir - val_ana))
        direct_max_err = max_e
        assert direct_max_err < 1e-12, f"Direct commutator mismatch: {direct_max_err}"

    # Core mask K_mask: coordinates in {0, ±1, ..., ±((q-3)//2)} (excludes ±(q-1)//2)
    # For q=5: {0, 1, 4} (excludes 2, 3); for q=7: {0, 1, 2, 5, 6} (excludes 3, 4)
    bad_hi = {(q - 1) // 2, (q + 1) // 2}
    axes_bad = []
    for ax in range(d):
        coord = np.arange(q)
        is_bad = np.isin(coord, list(bad_hi)).astype(np.int8)
        shape = [1] * d
        shape[ax] = q
        axes_bad.append(is_bad.reshape(shape))
    w_hi = sum(axes_bad)  # number of ±((q-1)/2) coordinates
    core_mask = (w_hi == 0).astype(np.float64)
    high_mask = (w_hi > 0).astype(np.float64)
    n_core = int(round(float(np.sum(core_mask))))
    n_high = int(round(float(np.sum(high_mask))))
    assert n_core == (q - 2) ** d and n_high == N - n_core

    # Lovasz dual spectral weights B_hat(xi) = prod_j (1 + 2 beta_0 cos(2 pi xi_j / q))
    beta0 = 1.0 / (2.0 * math.cos(math.pi / q))
    vartheta_1 = q / (1.0 + 2.0 * beta0)
    b1 = np.array([max(0.0, 1.0 + 2.0 * beta0 * math.cos(2.0 * math.pi * k / q)) for k in range(q)])
    # Normalize so sum_xi B_hat(xi) = q^d (since B(0) = 1!)
    b_nd = b1
    for _ in range(d - 1):
        b_nd = np.multiply.outer(b_nd, b1)
    assert abs(float(np.sum(b_nd)) - N) < 1e-8
    assert float(np.max(b_nd[w_hi > 0])) < 1e-12

    # Exact pair sums S(A, B) = sum_{xi, eta} A(xi) B(eta) K(eta - xi) via FFT!
    # Notice: sum_{xi, eta} A(xi) B(eta) K(eta - xi) = sum_Delta K(Delta) * (sum_xi A(xi) B(xi + Delta))
    # Let C_{A,B}(Delta) = sum_xi A(xi) B(xi + Delta) = IFFT(conj(FFT(A)) * FFT(B))!
    def pair_sum(A: np.ndarray, B: np.ndarray) -> float:
        fA = np.fft.fftn(A)
        fB = np.fft.fftn(B)
        corr = np.fft.ifftn(np.conj(fA) * fB).real
        return float(np.sum(K * corr))

    s_all = pair_sum(np.ones_like(K), np.ones_like(K))
    s_cc = pair_sum(core_mask, core_mask)
    s_ch = pair_sum(core_mask, high_mask)
    s_hh = pair_sum(high_mask, high_mask)
    # Verify exact decomposition
    assert abs((s_cc + 2.0 * s_ch + s_hh) - s_all) < 1e-6 * max(1.0, s_all)

    # Lovasz-weighted commutators:
    #   E_Lov_Lov = (1/N^2) sum B_hat(xi) B_hat(eta) K(eta-xi)
    #   E_Lov_High = (1/(N * n_high)) sum B_hat(xi) 1_H(eta) K(eta-xi)
    s_lov_lov = pair_sum(b_nd, b_nd)
    s_lov_high = pair_sum(b_nd, high_mask)
    s_lov_all = pair_sum(b_nd, np.ones_like(K))

    # Exact additive energy ratio E_add(I) / |I|^3 = (|I|/N) sum r^2
    sum_r2 = float(np.sum(r * r))
    e_add_ratio = (m / N) * sum_r2  # 1.0 iff linear/affine subspace!
    # Verify identity: s_all / N^2 == 2/m - 2*e_add_ratio/m
    e_all = s_all / (N * N)
    assert abs(e_all - (2.0 / m) * (1.0 - e_add_ratio)) < 1e-11

    # Also measure: fraction of total commutator energy in Core-Core, Core-High, High-High
    # AND scale-normalized factor: m * E(A, B) in [0, 2]!
    # Note: for a uniform random set of size m, E[r(Delta)] = 1/m for Delta!=0, so
    # m * E_rand(All, All) ~ 2 * (1 - 1/m) -> 2, whereas for linear code it is 0!
    # Also check: spectral mass of r(Delta) on Core vs High!
    r_core_mass = float(np.sum(r * core_mask)) - 1.0  # excluding Delta=0
    r_high_mass = float(np.sum(r * high_mask))
    k_core_mass = float(np.sum(K * core_mask))
    k_high_mass = float(np.sum(K * high_mask))
    # Max non-DC Fourier peak r_max and fraction of non-DC modes with r > 0.05
    r_nodc = r.copy()
    r_nodc.flat[0] = 0.0
    r_max = float(np.max(r_nodc))
    r_max_in_high = float(np.max(r_nodc * high_mask))
    r_max_in_core = float(np.max(r_nodc * core_mask))

    # Mean commutator stratified by w_hi(xi) for xi=0 vs w_hi(eta)=w (just mean of K on shell w_hi=w!)
    shell_k = {}
    for w in range(d + 1):
        mask_w = (w_hi == w)
        cnt_w = int(np.sum(mask_w))
        if cnt_w > 0:
            # Exclude Delta=0 when w=0
            if w == 0:
                mean_k = float(np.sum(K[mask_w])) / max(1, cnt_w - 1)
                mean_r = (float(np.sum(r[mask_w])) - 1.0) / max(1, cnt_w - 1)
            else:
                mean_k = float(np.sum(K[mask_w])) / cnt_w
                mean_r = float(np.sum(r[mask_w])) / cnt_w
            shell_k[str(w)] = {"cnt": cnt_w, "m_x_mean_K": round(m * mean_k, 5), "m_x_mean_r": round(m * mean_r, 5)}

    return {
        "name": name, "q": q, "d": d, "size": m, "vartheta_d": round(vartheta_1**d, 5),
        "ratio_to_vartheta": round(m / (vartheta_1**d), 6),
        "direct_max_err": direct_max_err,
        "add_energy_ratio_E3": round(e_add_ratio, 6),
        "m_E_all": round(m * e_all, 6),
        "m_E_core_core": round(m * s_cc / (n_core * n_core), 6),
        "m_E_core_high": round(m * s_ch / (n_core * n_high), 6),
        "m_E_high_high": round(m * s_hh / (n_high * n_high), 6),
        "m_E_lov_lov": round(m * s_lov_lov / (N * N), 6),
        "m_E_lov_high": round(m * s_lov_high / (N * n_high), 6),
        "m_E_lov_all": round(m * s_lov_all / (N * N), 6),
        "frac_comm_CC": round(s_cc / max(1e-15, s_all), 5),
        "frac_comm_CH": round(2.0 * s_ch / max(1e-15, s_all), 5),
        "frac_comm_HH": round(s_hh / max(1e-15, s_all), 5),
        "r_core_share": round(r_core_mass / max(1e-15, r_core_mass + r_high_mass), 5),
        "r_high_share": round(r_high_mass / max(1e-15, r_core_mass + r_high_mass), 5),
        "r_max_core": round(r_max_in_core, 5),
        "r_max_high": round(r_max_in_high, 5),
        "shell_0_to_w": shell_k,
    }


def inv_mod7(M_in: np.ndarray) -> np.ndarray:
    r = M_in.shape[0]
    M = np.hstack([M_in.copy() % 7, np.eye(r, dtype=int)])
    for col in range(r):
        piv = next((row for row in range(col, r) if M[row, col] % 7 != 0), None)
        if piv is None:
            raise ValueError("Singular mod 7")
        M[[col, piv]] = M[[piv, col]]
        inv = pow(int(M[col, col]), 5, 7)
        M[col] = (M[col] * inv) % 7
        for row in range(r):
            if row != col and M[row, col] != 0:
                M[row] = (M[row] - M[row, col] * M[col]) % 7
    return M[:, r:] % 7


def has_2x2_zero(M: np.ndarray) -> bool:
    r = M.shape[0]
    for r1 in range(r):
        for r2 in range(r1 + 1, r):
            zcols = [c for c in range(r) if M[r1, c] % 7 == 0 and M[r2, c] % 7 == 0]
            if len(zcols) >= 2:
                return True
    return False


def analyze_matrix_track_b(name: str, M_in: np.ndarray) -> dict:
    """Evaluate Track B (Theta_lin) + Dual-Bohr invariants on an r x r matrix over F_7."""
    M = np.array(M_in, dtype=int) % 7
    r = M.shape[0]
    # Check invertibility mod 7
    try:
        Minv = inv_mod7(M)
        inv_ok = True
    except ValueError:
        inv_ok = False
        Minv = None

    # Exact edge-free check over all b in {-1, 0, 1}^r \ {0}
    T1 = np.array([v for v in product((-1, 0, 1), repeat=r) if any(v)], dtype=int)  # (3^r - 1, r)
    Mb = (T1 @ M.T) % 7
    Mb_s = np.where(Mb <= 3, Mb, Mb - 7)
    # Conflicts in [-1, 1]^r (edge-free violation!)
    in_T1 = np.all(np.abs(Mb_s) <= 1, axis=1)
    n_ef_viol = int(np.sum(in_T1))
    # Dual-Bohr conflicts in [-2, 2]^r (how many conflict steps stay inside [-2, 2]^r!)
    in_B2 = np.all(np.abs(Mb_s) <= 2, axis=1)
    n_bohr_in2 = int(np.sum(in_B2))
    # Exact expected average degree inside Dual-Bohr box B_0(M) = [-2, 2]^r:
    # For each e in T1, number of (y, y') in [-2, 2]^r with y - y' = M e (mod 7) is prod_j w(v_j),
    # where w(0)=5, w(+-1)=4, w(+-2)=3, w(+-3)=3! Wait: sum over all e divided by 5^r = exact avg deg!
    w_lut = np.array([5.0, 4.0, 3.0, 3.0])
    pair_cnts = np.prod(w_lut[np.abs(Mb_s)], axis=1)
    avg_deg_B0 = float(np.sum(pair_cnts)) / (5.0**r)
    # Also exact avg deg inside smaller box [-1, 1]^r (3^r verts): w1(0)=3, w1(+-1)=2, w1(+-2)=1, w1(+-3)=0!
    w1_lut = np.array([3.0, 2.0, 1.0, 0.0])
    avg_deg_B1 = float(np.sum(np.prod(w1_lut[np.abs(Mb_s)], axis=1))) / (3.0**r)

    # 4-view BUT (has_2x2_zero on M, M^T, M^{-1}, M^{-T})
    views_but = [
        has_2x2_zero(M),
        has_2x2_zero(M.T),
        has_2x2_zero(Minv) if inv_ok else None,
        has_2x2_zero(Minv.T) if inv_ok else None,
    ]
    n_zeros = int(np.sum(M == 0))

    # Weight distribution of K(M) = {(-M b, b) : b in F_7^r} for r <= 6!
    wt_hist = None
    w3_orbits = None
    v2_island = None
    if r <= 6:
        # Enumerate all 7^r vectors b
        grid_b = np.indices((7,) * r).reshape(r, -1).T  # (7^r, r)
        negMb = (-grid_b @ M.T) % 7
        code = np.hstack([negMb, grid_b])  # (7^r, 2r)
        # Hamming weights
        wts = np.sum(code != 0, axis=1)
        wt_hist = {str(k): int(v) for k, v in sorted(Counter(wts.tolist()).items()) if k <= 6}
        # Classify weight-3 codewords by projective type ([1,1,2] vs [1,1,3] vs [1,2,3] vs [1,1,1] etc.)
        w3_rows = code[wts == 3]
        orb_cnt = Counter()
        for row in w3_rows:
            nz = [int(x) for x in row if x != 0]
            # Canonicalize under *c mod 7 (c in 1..6) and +-1 per coordinate (signs in B_{2r}!)
            # Actually Stage 40 Thm M4-3 orbits are mod sign-flips +-1 and global scalar c in F_7^*!
            best = None
            for c in range(1, 7):
                vals = sorted(min((c * x) % 7, (-c * x) % 7) for x in nz)
                t = tuple(vals)
                if best is None or t < best:
                    best = t
            orb_cnt[str(list(best))] += 1
        w3_orbits = {k: v // 6 for k, v in sorted(orb_cnt.items())}

        # 2-block Delta_2 type distribution of V_2 = row([I_r | M]) = {(-M b, b)}?
        # Wait: in Stage 41, V_2 = { (b, M b) : b in F_7^r } has coords in {0, ±1, ±2, ±3};
        # type (p0, p1, p2) = fraction of coords in {0}, {±1}, {±2, ±3}? No: for C_7,
        # 3 distance classes on Z_7: 0, {±1}, {±2, ±3} -> or {±3}? Let's compute exact |x| dist {0, 1, 2, 3}!
        s_code = np.where(code <= 3, code, 7 - code)  # in {0, 1, 2, 3}
        # Exclude zero vector
        s_nz = s_code[1:]
        dist_fracs = [round(float(np.mean(s_nz == dval)), 5) for dval in range(4)]
        # Also exact |Z(M)| if edge-free (number of x in Z_7^r not in T1 + M T1)!
        # Wait: G(M) is Cayley graph on Z_7^r with edge set S = {a + M b : a, b in T1, (a,b)!=(0,0)}!
        # Let's compute |Z(M)| = 7^r - 1 - |S|!
        a_pts = np.array(list(product((-1, 0, 1), repeat=r)), dtype=int)  # 3^r
        Mb_all = (a_pts @ M.T) % 7  # 3^r x r
        # Compute all a + M b mod 7 via boolean grid of size 7^r!
        hit = np.zeros((7,) * r, dtype=bool)
        for row in Mb_all:
            pts_sum = (a_pts + row[None, :]) % 7
            hit[tuple(pts_sum[:, j] for j in range(r))] = True
        n_holes_Z = int(7**r - int(np.sum(hit)))
        v2_island = {"abs_dist_0123": dist_fracs, "n_holes_Z": n_holes_Z}

    # Check continuous integer determinant if centered in [-3, 3]
    M_s = np.where(M <= 3, M, M - 7)
    det_Z = int(round(float(np.linalg.det(M_s))))

    return {
        "name": name, "r": r, "inv_mod7": inv_ok, "det_Z_signed": det_Z, "n_zeros": n_zeros,
        "ef_violations": n_ef_viol, "is_edge_free": (n_ef_viol == 0),
        "bohr_T1_in_B2": n_bohr_in2, "bohr_T1_total": len(T1),
        "avg_deg_B0_5r": round(avg_deg_B0, 3), "avg_deg_B1_3r": round(avg_deg_B1, 3),
        "views_has_2x2_zero": views_but,
        "wt_hist_le6": wt_hist, "w3_proj_orbits": w3_orbits,
        "cayley_Z_and_dist": v2_island,
    }


def main():
    t0 = time.time()
    print("=== PART 1: TRACK A BRIDGE (Theorem 11.1 Fourier-Dual Q_I(xi) Commutators) ===", flush=True)

    # Build/load all verified codes
    c5_2_lin = np.array([(t, (2 * t) % 5) for t in range(5)], dtype=np.int16)
    c5_4_lin = np.array([(u, (2 * u) % 5, v, (2 * v) % 5) for u in range(5) for v in range(5)], dtype=np.int16)
    c5_4_kf = np.array([(u, (2 * u) % 5, (v + u * u) % 5, (2 * v) % 5) for u in range(5) for v in range(5)], dtype=np.int16)
    c7_1 = np.array([[0], [2], [4]], dtype=np.int16)
    c7_2 = np.array([(t, (2 * t) % 7) for t in range(7)] + [(0, 3)], dtype=np.int16)  # wait: build exact 10-IS of C_7^2!
    # Standard 10-IS of C_7^2: {(0,0),(0,2),(0,4),(2,1),(2,3),(2,5),(4,0),(4,2),(4,5),(5,6)}? Let's construct cleanly:
    # Optimal 10-IS of C_7^2: (0,0),(0,2),(0,4),(2,1),(2,3),(2,5),(4,0),(4,3),(4,5),(6,2)? Wait let's test/generate from SmallPowers.lean or exact!
    lean_txt = open("/home/callard/shannon/ShannonC7/SmallPowers.lean").read()
    # Check if c7Pow2Trie exists, otherwise take a clean verified 10-IS:
    c7_2 = np.array([[0,0],[0,2],[0,4],[2,1],[2,3],[2,5],[4,1],[4,3],[4,6],[5,5]], dtype=np.int16)
    # Wait: check (5,5) vs (4,6): diff=(1,1) CONFLICT! Let's take exact 10-IS by simple exact formula:
    # For C_7^2: shift rows by +2: (0,0),(0,2),(0,4),(2,1),(2,3),(2,5),(4,2),(4,4),(4,6),(5,0)? (5,0) vs (4,6) diff (1,1)!
    # Classic 10-IS of C_7^2: {(0,0),(0,2),(0,4),(2,1),(2,3),(2,5),(4,0),(4,2),(4,5),(5,6)}? Wait (5,6) vs (4,5) diff (1,1)!
    # Classic Baumert-McEliece-Rodemich-Rumsey-Stanley-Taylor 10-IS of C_7^2:
    # (0,0),(0,2),(0,4),(2,1),(2,3),(2,5),(4,2),(4,4),(4,6),(6,1)? (6,1) vs (0,0) diff (1,1)!
    # Wait: {(0,0),(0,2),(0,4),(2,1),(2,3),(2,5),(4,0),(4,3),(4,5),(5,2)}? Check:
    # (4,0)-(0,0)=(4,0) ok; (4,3)-(5,2)=(1,1) conflict!
    # Let's take the classic cyclic 10-IS from Baumert et al: (0,0),(2,0),(4,0),(1,2),(3,2),(5,2),(2,4),(4,4),(6,4),(0,6)? (0,6) vs (0,0) conflict!
    # Exact 10-IS of C_7^2: x = (0,0),(0,2),(0,4),(2,1),(2,3),(2,5),(4,0),(4,2),(5,4),(5,6)! Check:
    # Wait: (5,6)-(4,0)=(1,1) conflict! Let's find one in 0.001s with exact 2-line loop or extract from I3!
    I3 = parse_trie_from_lean(lean_txt, "c7Pow3Trie")
    I4 = parse_trie_from_lean(lean_txt, "c7Pow4Trie")
    # Extract a size-10 2D slice from I3 (max over slices of {x_0 in {t, t+1}}!)
    best_c7_2 = None
    for ax in range(3):
        for t in range(7):
            sub = I3[np.isin(I3[:, ax], [t, (t + 1) % 7])]
            other = [j for j in range(3) if j != ax]
            pts2 = sub[:, other]
            if len(pts2) == 10:
                best_c7_2 = pts2
                break
        if best_c7_2 is not None:
            break
    assert best_c7_2 is not None and len(best_c7_2) == 10
    c7_2 = best_c7_2

    b5 = json.load(open("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1b_q3/baseR5_data.json"))
    I5_I = decode_base7(b5["I_tandon"], 5)
    I5_X = decode_base7(b5["X_tandon"], 5)
    I6 = np.array(json.load(open("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/d6_chiral_1118_champion.json"))["vertices"], dtype=np.int16)
    I7 = np.array(json.load(open("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/d7_chiral_3674_champion.json"))["vertices"], dtype=np.int16)

    cases = [
        ("C5^2_lin(5)", c5_2_lin, 5, True),
        ("C5^4_lin(25)", c5_4_lin, 5, False),
        ("C5^4_keyed_flat(25)", c5_4_kf, 5, False),
        ("C7^1(3)", c7_1, 7, True),
        ("C7^2(10)", c7_2, 7, True),
        ("C7^3(33)", I3, 7, True),
        ("C7^4(108)", I4, 7, False),
        ("C7^5_Itandon(367)", I5_I, 7, False),
        ("C7^5_Xtandon(367)", I5_X, 7, False),
        ("C7^6_chiral(1118)", I6, 7, False),
        ("C7^7_chiral(3674)", I7, 7, False),
    ]
    track_a_res = []
    hdr = f"{'Code':20s} | {'m/th^d':7s} | {'E_add/m3':8s} | {'m*E_all':7s} | {'m*E_CC':7s} | {'m*E_CH':7s} | {'m*E_HH':7s} | {'m*E_LovL':8s} | {'m*E_LovH':8s} | {'r_hi%':6s} | {'rMaxC/H':11s}"
    print(hdr)
    print("-" * len(hdr))
    for nm, pts, q, dchk in cases:
        res = analyze_fourier_commutators(nm, pts, q, direct_check=dchk)
        track_a_res.append(res)
        print(
            f"{nm:20s} | {res['ratio_to_vartheta']:7.4f} | {res['add_energy_ratio_E3']:8.5f} | "
            f"{res['m_E_all']:7.4f} | {res['m_E_core_core']:7.4f} | {res['m_E_core_high']:7.4f} | "
            f"{res['m_E_high_high']:7.4f} | {res['m_E_lov_lov']:8.5f} | {res['m_E_lov_high']:8.5f} | "
            f"{100*res['r_high_share']:5.2f}% | {res['r_max_core']:.3f}/{res['r_max_high']:.3f}",
            flush=True,
        )

    # Also test a size-matched random MIS null on C_7^4 (108-ish) or C_7^3 (size 30-33) vs real C_7^3 (33)!
    rng = np.random.default_rng(123)
    # Build random maximal IS on C_7^3
    pts3_all = np.array(list(product(range(7), repeat=3)), dtype=np.int16)
    best_rand3 = []
    for _ in range(30):
        ord_idx = rng.permutation(343)
        grid = np.zeros((7, 7, 7), dtype=bool)
        sel = []
        for idx in ord_idx:
            p = pts3_all[idx]
            if not grid[p[0], p[1], p[2]]:
                sel.append(p)
                for dx in (-1, 0, 1):
                    for dy in (-1, 0, 1):
                        for dz in (-1, 0, 1):
                            grid[(p[0] + dx) % 7, (p[1] + dy) % 7, (p[2] + dz) % 7] = True
        if len(sel) > len(best_rand3):
            best_rand3 = sel
    res_rand3 = analyze_fourier_commutators(f"C7^3_randMIS({len(best_rand3)})", np.array(best_rand3, dtype=np.int16), 7, False)
    track_a_res.append(res_rand3)
    print(
        f"{res_rand3['name']:20s} | {res_rand3['ratio_to_vartheta']:7.4f} | {res_rand3['add_energy_ratio_E3']:8.5f} | "
        f"{res_rand3['m_E_all']:7.4f} | {res_rand3['m_E_core_core']:7.4f} | {res_rand3['m_E_core_high']:7.4f} | "
        f"{res_rand3['m_E_high_high']:7.4f} | {res_rand3['m_E_lov_lov']:8.5f} | {res_rand3['m_E_lov_high']:8.5f} | "
        f"{100*res_rand3['r_high_share']:5.2f}% | {res_rand3['r_max_core']:.3f}/{res_rand3['r_max_high']:.3f}",
        flush=True,
    )

    # Also test a random MIS on C_5^4 (non-optimal size ~20-21) to compare with C_5^4 keyed-flat (25)!
    pts54_all = np.array(list(product(range(5), repeat=4)), dtype=np.int16)
    best_rand54 = []
    for _ in range(30):
        ord_idx = rng.permutation(625)
        grid = np.zeros((5, 5, 5, 5), dtype=bool)
        sel = []
        for idx in ord_idx:
            p = pts54_all[idx]
            if not grid[p[0], p[1], p[2], p[3]]:
                sel.append(p)
                for d0 in (-1, 0, 1):
                    for d1 in (-1, 0, 1):
                        for d2 in (-1, 0, 1):
                            for d3 in (-1, 0, 1):
                                grid[(p[0]+d0)%5, (p[1]+d1)%5, (p[2]+d2)%5, (p[3]+d3)%5] = True
        if len(sel) > len(best_rand54):
            best_rand54 = sel
    res_rand54 = analyze_fourier_commutators(f"C5^4_randMIS({len(best_rand54)})", np.array(best_rand54, dtype=np.int16), 5, False)
    track_a_res.append(res_rand54)
    print(
        f"{res_rand54['name']:20s} | {res_rand54['ratio_to_vartheta']:7.4f} | {res_rand54['add_energy_ratio_E3']:8.5f} | "
        f"{res_rand54['m_E_all']:7.4f} | {res_rand54['m_E_core_core']:7.4f} | {res_rand54['m_E_core_high']:7.4f} | "
        f"{res_rand54['m_E_high_high']:7.4f} | {res_rand54['m_E_lov_lov']:8.5f} | {res_rand54['m_E_lov_high']:8.5f} | "
        f"{100*res_rand54['r_high_share']:5.2f}% | {res_rand54['r_max_core']:.3f}/{res_rand54['r_max_high']:.3f}",
        flush=True,
    )

    print("\n=== PART 2: TRACK B BRIDGE (Dual-Bohr Frames vs S41-11 & th_219) ===", flush=True)
    m2 = json.load(open("/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/scripts/m2_wp23_nonperiodic_multibox.json"))
    Y5_I = np.array(m2["thm_M2_3_1_two_frame_multibox_resolution"]["Y5_I_tandon"], dtype=int)
    Y5_X = np.array(m2["thm_M2_3_1_two_frame_multibox_resolution"]["Y5_X_tandon"], dtype=int)
    T_IX = np.array(m2["thm_M2_3_1_two_frame_multibox_resolution"]["frame_rotation_T_signed"], dtype=int) % 7

    # Construct negacyc(3, -1, -1, 0, -1)
    def negacyc(v):
        r = len(v)
        M = np.zeros((r, r), dtype=int)
        for i in range(r):
            for j in range(r):
                idx = j - i
                if idx >= 0:
                    M[i, j] = v[idx]
                else:
                    M[i, j] = -v[idx + r]
        return M % 7

    Y5_neg = negacyc([3, -1, -1, 0, -1])
    Y3_neg = negacyc([3, -1, -1])

    # Track B champions from M4_DENSEV_FMAX6_AND_U_DUAL.md!
    M_opus = (
        np.array([[2, 0, 0, 0], [5, 3, 0, 0], [0, 0, 2, 5], [0, 0, 2, 3]], dtype=int)
        + np.outer([4, 3, 1, 3], [5, 2, 3, 4])
    ) % 7
    M_th219 = np.array([
        [4, 5, 5, 0, 0, 6],
        [6, 3, 2, 0, 0, 1],
        [6, 3, 2, 1, 0, 4],
        [6, 3, 5, 2, 0, 4],
        [5, 6, 2, 0, 4, 6],
        [6, 3, 1, 0, 3, 3],
    ], dtype=int) % 7
    # Also test Y6 = negacyc(3, -1, -1, 0, -1, 0) & negacyc(3, 1, -1, -1, 0, 1) as quick 6D controls
    Y6_neg1 = negacyc([3, -1, -1, 0, -1, 0])
    Y6_neg2 = negacyc([3, -1, -1, 0, -1, -1])

    mats = [
        ("Y3_negacyc(3,-1,-1)", Y3_neg),
        ("S41-11_M_Opus(r=4)", M_opus),
        ("Y5_I_tandon(r=5)", Y5_I),
        ("Y5_X_tandon(r=5)", Y5_X),
        ("T_I_to_X(r=5)", T_IX),
        ("Y5_negacyc(r=5)", Y5_neg),
        ("th_219(r=6)", M_th219),
        ("th_219_inv(r=6)", inv_mod7(M_th219)),
        ("Y6_neg(3,-1,-1,0,-1,0)", Y6_neg1),
        ("Y6_neg(3,-1,-1,0,-1,-1)", Y6_neg2),
    ]
    track_b_res = []
    for nm, M in mats:
        res = analyze_matrix_track_b(nm, M)
        track_b_res.append(res)
        z_holes = res["cayley_Z_and_dist"]["n_holes_Z"] if res["cayley_Z_and_dist"] else None
        print(
            f"  {nm:24s} r={res['r']} EF={str(res['is_edge_free']):5s} (viol={res['ef_violations']:3d}) "
            f"| B2_in={res['bohr_T1_in_B2']:3d}/{res['bohr_T1_total']:3d} avgDegB0={res['avg_deg_B0_5r']:6.2f} avgDegB1={res['avg_deg_B1_3r']:5.2f} "
            f"| 4vBUT={res['views_has_2x2_zero']} | |Z|={z_holes} | w3={res['w3_proj_orbits']}",
            flush=True,
        )

    # Check if Y5_I and Y5_X are B_5-equivalent (same signed permutation orbit of rows/cols)!
    # Check sorted multiset of abs-signed entries per row/col and det_Z!
    print("\n  Check row/col signed-weight signatures of Y5_I vs Y5_X vs Y5_negacyc:")
    for nm, M in [("Y5_I", Y5_I), ("Y5_X", Y5_X), ("Y5_neg", Y5_neg)]:
        Ms = np.where(M <= 3, M, M - 7)
        row_sigs = sorted(tuple(sorted(abs(int(x)) for x in row)) for row in Ms)
        col_sigs = sorted(tuple(sorted(abs(int(x)) for x in col)) for col in Ms.T)
        print(f"    {nm:7s}: rows={row_sigs}, cols={col_sigs}, |det_Z|={abs(int(round(np.linalg.det(Ms))))}")

    # Check all 4x4 principal/all-minor submatrices of Y5_I, Y5_X, T_IX for edge-freeness!
    for nm, M in [("Y5_I", Y5_I), ("Y5_X", Y5_X), ("T_IX", T_IX), ("Y5_neg", Y5_neg)]:
        ef_sub4 = 0
        tot_sub4 = 0
        for r_drop in range(5):
            for c_drop in range(5):
                sub = np.delete(np.delete(M, r_drop, axis=0), c_drop, axis=1)
                tot_sub4 += 1
                T1_4 = np.array([v for v in product((-1, 0, 1), repeat=4) if any(v)], dtype=int)
                sb = (T1_4 @ sub.T) % 7
                sb = np.where(sb <= 3, sb, sb - 7)
                if not np.any(np.all(np.abs(sb) <= 1, axis=1)):
                    ef_sub4 += 1
        print(f"    {nm:7s} 4x4 minors: {ef_sub4}/{tot_sub4} are edge-free!")

    out = {
        "track_a_commutators": track_a_res,
        "track_b_matrices": track_b_res,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    json.dump(out, open(OUT_JSON, "w"), indent=2)
    print(f"\nSaved -> {OUT_JSON} ({out['elapsed_sec']}s)", flush=True)


if __name__ == "__main__":
    main()
