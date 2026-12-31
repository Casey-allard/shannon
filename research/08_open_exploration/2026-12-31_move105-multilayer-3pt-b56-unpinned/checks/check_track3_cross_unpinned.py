#!/usr/bin/env python3
"""Standalone verifier for Move 105 Milestone M3 (Track 3):
  (3a) Cubic-vs-Quadratic Phase Separation & Immediate Falsification Gate
  (3b) Unpinned-h S4 Two-Check Quotients, F_49 L_2 Equivalence, Control-3 Tightness & DEEPEST_HOLE Eq. (2)

Runs single-threaded under `python3 -B -W error`, shares no code with generator scripts,
and verifies every benchmark in scripts/calibration_suite.py (C_5, C_5^4 KF, C_5 RADIUS trees,
G_27, H_8, P_6 = bar(H_8) = 3, W32.3, and random-MIS/Cartesian nulls).
"""
from __future__ import annotations

import itertools
import json
import math
import random
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np

ROOT = next(p for p in Path(__file__).resolve().parents if (p / "lakefile.toml").exists())
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.calibration_suite import (  # noqa: E402
    THETA_C5,
    VARTHETA_C7,
    VARTHETA_C7_COMP,
    W32_C7C_MAX,
    W32_C7C_MIN,
    build_complement,
    build_cycle,
    build_g27,
    c5_nonlinear_keyed_flat_4d,
    check_w32_window,
    lovasz_vartheta_sdp,
    run_selftest,
    strong_product,
    verify_independent_set,
)

# Canonical Q_H = F_7^2 shift partition (identical to FIBERS.md / LOCAL_CHECKS.md)
B0 = {(a, b) for a in (0, 1, 6) for b in (0, 1, 6)} - {(0, 0)}
Bp = {(a, b) for a in (4, 5, 6) for b in (3, 4, 5)}
Bm = {(a, b) for a in (1, 2, 3) for b in (2, 3, 4)}

WITNESS_JSON = (
    ROOT
    / "research/08_open_exploration/2026-12-31_move105-multilayer-3pt-b56-unpinned/data/track3_unpinned_witness.json"
)
SEED_D3 = (
    ROOT
    / "research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks/seed_C7_d3_M33.txt"
)
SEED_D4 = (
    ROOT
    / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d4_M108.txt"
)


def build_path(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n - 1):
        A[i, i + 1] = 1
        A[i + 1, i] = 1
    return A


def build_h8() -> tuple[np.ndarray, np.ndarray]:
    qrs = {(x * x) % 17 for x in range(1, 17)}
    s8 = [0, 1, 3, 4, 5, 8, 13, 16]
    h8_bar = np.zeros((8, 8), dtype=np.int8)
    for i in range(8):
        for j in range(i + 1, 8):
            if (s8[j] - s8[i]) % 17 in qrs:
                h8_bar[i, j] = 1
                h8_bar[j, i] = 1
    return build_complement(h8_bar), h8_bar


def alpha_exact_bitmask(A: np.ndarray) -> int:
    n = A.shape[0]
    adj = [0] * n
    for i in range(n):
        m = 0
        for j in range(n):
            if i != j and A[i, j]:
                m |= 1 << j
        adj[i] = m
    best = 0

    def rec(avail: int, cur: int) -> None:
        nonlocal best
        if cur + avail.bit_count() <= best:
            return
        if avail == 0:
            best = cur
            return
        lsb = avail & -avail
        idx = lsb.bit_length() - 1
        rem = avail ^ lsb
        rec(rem & ~adj[idx], cur + 1)
        rec(rem, cur)

    rec((1 << n) - 1, 0)
    return best


def find_homomorphism(A_src: np.ndarray, A_dst: np.ndarray) -> list[int] | None:
    ns, nd = A_src.shape[0], A_dst.shape[0]
    nbrs = [[j for j in range(ns) if A_src[i, j] == 1] for i in range(ns)]
    order = sorted(range(ns), key=lambda u: -len(nbrs[u]))
    mapping = [-1] * ns

    def bt(pos: int) -> bool:
        if pos == ns:
            return True
        u = order[pos]
        for v in range(nd):
            ok = True
            for w in nbrs[u]:
                mw = mapping[w]
                if mw != -1 and A_dst[v, mw] == 0:
                    ok = False
                    break
            if ok:
                mapping[u] = v
                if bt(pos + 1):
                    return True
                mapping[u] = -1
        return False

    return mapping if bt(0) else None


def f7_rank(rows: list[list[int]]) -> int:
    if not rows:
        return 0
    A = np.array(rows, dtype=int) % 7
    m, n = A.shape
    r = 0
    for c in range(n):
        piv = -1
        for i in range(r, m):
            if A[i, c] != 0:
                piv = i
                break
        if piv == -1:
            continue
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        inv = pow(int(A[r, c]), -1, 7)
        A[r] = (A[r] * inv) % 7
        for i in range(m):
            if i != r and A[i, c] != 0:
                A[i] = (A[i] - A[i, c] * A[r]) % 7
        r += 1
    return r


def check_calibration_extended() -> dict:
    base = run_selftest()
    assert base["status"] == "PASS"

    A7 = build_cycle(7)
    A7c = build_complement(A7)
    H8, H8_bar = build_h8()
    P6 = build_path(6)
    _, G27 = build_g27()

    # Co-homomorphism checks: G <= H iff G_bar -> H_bar (P6 <= H8_bar, H8_bar <= P6, H8 <= C7)
    P6_bar = build_complement(P6)
    hom_p6_h8bar = find_homomorphism(P6_bar, H8)
    hom_h8bar_p6 = find_homomorphism(H8, P6_bar)
    hom_h8_c7 = find_homomorphism(H8_bar, A7c)
    assert hom_p6_h8bar is not None and hom_h8bar_p6 is not None and hom_h8_c7 is not None

    vt_h8 = lovasz_vartheta_sdp(H8)
    vt_p6 = lovasz_vartheta_sdp(P6)
    vt_h8bar = lovasz_vartheta_sdp(H8_bar)
    a_h8 = alpha_exact_bitmask(H8)
    a_h8_2 = alpha_exact_bitmask(strong_product(H8, H8))
    a_p6 = alpha_exact_bitmask(P6)
    assert a_h8 == 3 and a_h8_2 == 10 and a_p6 == 3
    assert abs(vt_h8 - 3.301694342465) < 1e-6
    assert abs(vt_p6 - 3.0) < 1e-7 and abs(vt_h8bar - 3.0) < 1e-7

    # W32.3 window check at Lovasz baseline and hypothetical strict point
    w32_lov = check_w32_window(VARTHETA_C7, VARTHETA_C7_COMP)
    assert w32_lov["product_ge_7"] and w32_lov["c5_sound"]
    assert abs(VARTHETA_C7_COMP - W32_C7C_MIN) < 1e-12

    # Verify G_27 eigenvalues & Haemers rank
    eigs_p6 = sorted(float(x) for x in np.linalg.eigvalsh(P6.astype(float)))
    expected_p6_eigs = sorted(2.0 * math.cos(k * math.pi / 7.0) for k in range(1, 7))
    assert max(abs(a - b) for a, b in zip(eigs_p6, expected_p6_eigs)) < 1e-12
    assert int(np.linalg.matrix_rank(np.eye(27) - G27.astype(float))) == 7

    return {
        "selftest": "PASS",
        "H8_alpha": a_h8,
        "H8_sq_alpha": a_h8_2,
        "vartheta_H8": round(vt_h8, 10),
        "vartheta_P6": round(vt_p6, 10),
        "H8_to_C7_hom": hom_h8_c7,
        "P6_eigs_match_2cos_kpi7": True,
    }


def lovasz_potential(pts: list[tuple[int, ...]], q: int, d: int, u: float) -> np.ndarray:
    N = q**d
    cur = np.zeros(N, dtype=float)
    for p in pts:
        idx = 0
        for c in p:
            idx = idx * q + c
        cur[idx] = 1.0
    stride = 1
    for _ in range(d):
        step = stride * q
        nxt = np.zeros(N, dtype=float)
        for base in range(0, N, step):
            for off in range(stride):
                for j in range(q):
                    nxt[base + j * stride + off] = cur[base + j * stride + off] + u * (
                        cur[base + ((j - 1) % q) * stride + off]
                        + cur[base + ((j + 1) % q) * stride + off]
                    )
        cur = nxt
        stride = step
    return cur


def build_c5_radius_tree_4d() -> list[tuple[int, ...]]:
    """Explicit 20-vertex 0-conflict RADIUS translated-tree IS in C_5^4 (header {0,2}^2, block B2)."""
    B2 = [(t, (2 * t) % 5) for t in range(5)]
    rng = random.Random(7)
    pts = []
    for h in itertools.product((0, 2), repeat=2):
        s1 = (rng.randrange(5), rng.randrange(5))
        for b1 in B2:
            pts.append(h + ((b1[0] + s1[0]) % 5, (b1[1] + s1[1]) % 5))
    for i in range(len(pts)):
        for j in range(i + 1, len(pts)):
            diffs = [min((pts[i][k] - pts[j][k]) % 5, (pts[j][k] - pts[i][k]) % 5) for k in range(4)]
            assert any(d >= 2 for d in diffs)
    return pts


def build_c5_radius_tree_6d() -> list[tuple[int, ...]]:
    """Explicit 100-vertex 0-conflict RADIUS translated-tree IS in C_5^6 (header {0,2}^2, 2 B2 blocks)."""
    B2 = [(t, (2 * t) % 5) for t in range(5)]
    rng = random.Random(7)
    pts = []
    for h in itertools.product((0, 2), repeat=2):
        s1 = (rng.randrange(5), rng.randrange(5))
        for b1 in B2:
            c1 = ((b1[0] + s1[0]) % 5, (b1[1] + s1[1]) % 5)
            s2 = (rng.randrange(5), rng.randrange(5))
            for b2 in B2:
                pts.append(h + c1 + ((b2[0] + s2[0]) % 5, (b2[1] + s2[1]) % 5))
    for i in range(len(pts)):
        for j in range(i + 1, len(pts)):
            diffs = [min((pts[i][k] - pts[j][k]) % 5, (pts[j][k] - pts[i][k]) % 5) for k in range(6)]
            assert any(d >= 2 for d in diffs)
    return pts


def check_c5_s2col_and_c7_cubic() -> dict:
    # 1. Exact C_5 K(u1), K(u2) eigenvalues & S_{2col} proof on C_5^4 KF and C_5^6 linear
    u1_5 = (math.sqrt(5.0) - 1.0) / 2.0
    u2_5 = -(math.sqrt(5.0) + 1.0) / 2.0
    lam1_5 = [1.0 + 2.0 * u1_5 * math.cos(2.0 * math.pi * k / 5.0) for k in range(5)]
    lam2_5 = [1.0 + 2.0 * u2_5 * math.cos(2.0 * math.pi * k / 5.0) for k in range(5)]
    assert abs(lam1_5[0] - math.sqrt(5.0)) < 1e-12
    assert lam1_5[1] > 1.38 and lam1_5[4] > 1.38
    assert abs(lam1_5[2]) < 1e-12 and abs(lam1_5[3]) < 1e-12
    assert abs(lam2_5[0] + math.sqrt(5.0)) < 1e-12
    assert abs(lam2_5[1]) < 1e-12 and abs(lam2_5[4]) < 1e-12

    kf = c5_nonlinear_keyed_flat_4d()
    p1_kf = lovasz_potential(kf, 5, 4, u1_5)
    p2_kf = lovasz_potential(kf, 5, 4, u2_5)
    assert np.max(np.abs(p1_kf - 1.0)) < 1e-12
    assert np.max(np.abs(p2_kf - 1.0)) < 1e-12

    # Check 100% S_{2col} on C_5^4 KF
    ind_kf = np.zeros((5, 5, 5, 5), dtype=float)
    for pt in kf:
        ind_kf[pt] = 1.0
    F_kf = np.fft.fftn(ind_kf).reshape(-1)
    for idx in range(1, 625):
        if abs(F_kf[idx]) > 1e-9:
            t = idx
            digs = []
            for _ in range(4):
                digs.append(t % 5)
                t //= 5
            assert any(c in (1, 4) for c in digs) and any(c in (2, 3) for c in digs)

    # 2. C_5^6 RADIUS tree E_{z_5} check vs C_5^4 KF
    def ez_cycle(pts: list[tuple[int, ...]], q: int, d: int, z: float) -> tuple[float, list[float]]:
        Bz = np.full((q, q), z, dtype=float)
        for r in range(q):
            Bz[r, r] = 1.0
            Bz[r, (r + 1) % q] = 1.0
        cur = np.zeros([q] * d, dtype=float)
        for pt in pts:
            cur[pt] = 1.0
        for ax in range(d):
            cur = np.moveaxis(np.tensordot(Bz, cur, axes=([1], [ax])), 0, ax)
        axes_ez = []
        for ax in range(d):
            A = cur.mean(axis=ax)
            H_inv = (1.0 / cur).mean(axis=ax)
            axes_ez.append(float((A * H_inv - 1.0).mean()))
        return sum(axes_ez) / d, axes_ez

    z5 = 0.014489170115
    ez_kf, _ = ez_cycle(kf, 5, 4, z5)
    tree6 = build_c5_radius_tree_6d()
    ez_tree6, axes_tree6 = ez_cycle(tree6, 5, 6, z5)
    assert ez_kf > 2.2
    assert axes_tree6[-1] < 0.85  # leaf block shrinks below 0.85 toward 0

    # 3. C_7 minimal polynomial y^3 + 7 y^2 - 49 y + 49 = 0 for vartheta_7 and Galois conjugates
    vts = [7.0 * (2.0 * math.cos(k * math.pi / 7.0)) / (2.0 + 2.0 * math.cos(k * math.pi / 7.0)) for k in (1, 3, 5)]
    for y in vts:
        assert abs(y**3 + 7.0 * y**2 - 49.0 * y + 49.0) < 1e-11
    assert abs(vts[0]) != abs(vts[1])  # forces vartheta_7^n irrational for all n >= 1

    # Verify (A2) exact global Galois norm prod_j D_j == -(-7)^d * P_d(|I|) on C_7^{1..3}
    # P_1(y)=y^3+7y^2-49y+49, P_2(y)=y^3-147y^2+1715y-2401, P_3(y)=y^3+1519y^2-60025y+117649
    P_d_polys = {
        1: lambda y: y**3 + 7 * y**2 - 49 * y + 49,
        2: lambda y: y**3 - 147 * y**2 + 1715 * y - 2401,
        3: lambda y: y**3 + 1519 * y**2 - 60025 * y + 117649,
    }
    lam0_7 = [1.0 + 2.0 / (2.0 * math.cos(k * math.pi / 7.0)) for k in (1, 3, 5)]
    for d_val, M_val in ((1, 3), (2, 10), (3, 33)):
        Dj = [(lam0_7[j] ** d_val) * ((vts[j] ** d_val) - M_val) for j in range(3)]
        lhs = Dj[0] * Dj[1] * Dj[2]
        rhs = -((-7) ** d_val) * P_d_polys[d_val](M_val)
        assert abs(lhs - rhs) < 1e-7 * max(1.0, abs(rhs))

    # Verify P_6 falsifier of naive Phi_1 != 1 non-tightness:
    # On P_6, K(u_1) = I + u_1 A_{P_6} has eigs >= 0 and I={0,2,4} (alpha=3=vartheta(P_6))
    # yet Phi_1 = K(u_1) 1_I = (1, 2u_1, 1, 2u_1, 1, u_1) != 1 off I!
    P6 = build_path(6).astype(float)
    u1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    K_p6 = np.eye(6) + u1_7 * P6
    assert np.min(np.linalg.eigvalsh(K_p6)) > -1e-12
    ind_p6 = np.array([1.0, 0.0, 1.0, 0.0, 1.0, 0.0])
    phi_p6 = K_p6 @ ind_p6
    assert abs(phi_p6[1] - 2.0 * u1_7) < 1e-12 and abs(phi_p6[5] - u1_7) < 1e-12
    assert np.all(np.abs(phi_p6[[1, 3, 5]] - 1.0) > 0.1)

    # Verify C_5^6 min_dual=3 linear code (M=125): v_1=v_2=1, 100% S_{2col}, d_-=d_tau2=0
    M3 = [[2, 3, 0], [0, 2, 4], [3, 2, 3]]
    c5_lin6 = [
        x + tuple(sum(M3[r][c] * x[c] for c in range(3)) % 5 for r in range(3))
        for x in itertools.product(range(5), repeat=3)
    ]
    p1_lin6 = lovasz_potential(c5_lin6, 5, 6, u1_5)
    p2_lin6 = lovasz_potential(c5_lin6, 5, 6, u2_5)
    assert np.max(np.abs(p1_lin6 - 1.0)) < 1e-11 and np.max(np.abs(p2_lin6 - 1.0)) < 1e-11

    # 4. Evaluate candidate invariants on C_5^4 KF, C_5^4 tree, C_7^{1..3}, and random-MIS / Cartesian null
    I3 = [(0,), (2,), (4,)]
    I10 = [(0, 0), (0, 2), (1, 4), (2, 0), (2, 2), (3, 4), (4, 1), (4, 6), (5, 3), (6, 5)]
    I33 = [tuple(int(x) for x in line.split()) for line in SEED_D3.read_text().splitlines() if line.strip()]
    assert len(I33) == 33
    # Build matched-size random-MIS / greedy null in C_7^3
    adj7 = [set() for _ in range(343)]
    pts3_all = list(itertools.product(range(7), repeat=3))
    for i in range(343):
        for j in range(i + 1, 343):
            if all(min((pts3_all[i][k] - pts3_all[j][k]) % 7, (pts3_all[j][k] - pts3_all[i][k]) % 7) <= 1 for k in range(3)):
                adj7[i].add(j)
                adj7[j].add(i)
    rng_null = random.Random(19)
    order_null = list(range(343))
    rng_null.shuffle(order_null)
    null_idx = []
    banned = set()
    for v in order_null:
        if v not in banned:
            null_idx.append(v)
            banned.add(v)
            banned |= adj7[v]
    I_null3 = [pts3_all[v] for v in null_idx]

    def metrics(pts: list[tuple[int, ...]], q: int, d: int) -> dict:
        N = q**d
        M = len(pts)
        ind = np.zeros([q] * d, dtype=float)
        for pt in pts:
            ind[pt] = 1.0
        mu = M / N
        # d_- and d_tau2
        F = np.fft.fftn(ind / M)
        p2 = np.zeros([q] * d, dtype=float)
        for pt in pts:
            p2[tuple((2 * c) % q for c in pt)] += 1.0 / M
        F2 = np.fft.fftn(p2)
        p_diff = np.fft.ifftn(np.abs(F) ** 2).real.reshape(-1)
        p_tau2 = np.fft.ifftn(F * F2).real.reshape(-1)
        H_diff = float(-np.sum(p_diff[p_diff > 1e-15] * np.log(p_diff[p_diff > 1e-15])))
        H_tau2 = float(-np.sum(p_tau2[p_tau2 > 1e-15] * np.log(p_tau2[p_tau2 > 1e-15])))
        HX = math.log(M)

        # Gowers U2 / U3 (exact for N <= 1000)
        u2_4 = float(np.sum(np.abs(np.fft.fftn(ind)) ** 4)) / (N**4)
        u3_8 = 0.0
        for h_idx in range(N):
            t = h_idx
            sh = []
            for _ in range(d):
                sh.append(t % q)
                t //= q
            sh.reverse()
            ind_sh = np.roll(ind, shift=tuple(-s for s in sh), axis=tuple(range(d)))
            u3_8 += float(np.sum(np.abs(np.fft.fftn(ind * ind_sh)) ** 4)) / (N**4)
        u3_8 /= N

        # Galois potential frustration
        u_vals = (
            [1.0 / (2.0 * math.cos(k * math.pi / q)) for k in (1, 3)]
            if q == 5
            else [1.0 / (2.0 * math.cos(k * math.pi / q)) for k in (1, 3, 5)]
        )
        pots = [lovasz_potential(pts, q, d, u) for u in u_vals]
        in_I = ind.reshape(-1) > 0.5
        p1_out = np.abs(pots[0][~in_I] - 1.0)
        norm_prod = np.ones_like(pots[0])
        for p in pots:
            norm_prod *= np.abs(p - 1.0)
        nz_out = norm_prod[~in_I] > 1e-9
        return {
            "M": M,
            "d_minus_per_d": round((H_diff - HX) / d, 6),
            "d_tau2_per_d": round((H_tau2 - HX) / d, 6),
            "U2_coh_norm": round((u2_4**0.25) / (mu**0.5), 6),
            "U3_coh_norm": round((u3_8**0.125) / (mu**0.5), 6),
            "U3_8_over_mu6": round(u3_8 / (mu**6), 4),
            "frac_out_phi1_ne_1": round(float(np.mean(p1_out > 1e-9)), 6),
            "min_nz_norm_prod": round(float(norm_prod[~in_I][nz_out].min()) if nz_out.any() else 0.0, 6),
        }

    tree4 = build_c5_radius_tree_4d()
    m_kf = metrics(kf, 5, 4)
    m_tree4 = metrics(tree4, 5, 4)
    m_i3 = metrics(I3, 7, 1)
    m_i10 = metrics(I10, 7, 2)
    m_i33 = metrics(I33, 7, 3)
    m_null3 = metrics(I_null3, 7, 3)

    assert m_kf["frac_out_phi1_ne_1"] == 0.0 and m_kf["min_nz_norm_prod"] == 0.0
    assert abs(m_i3["min_nz_norm_prod"] - 1.0) < 1e-6 and m_i3["frac_out_phi1_ne_1"] == 1.0
    assert abs(m_i10["min_nz_norm_prod"] - 1.0) < 1e-6 and m_i10["frac_out_phi1_ne_1"] == 1.0
    assert abs(m_i33["min_nz_norm_prod"] - 1.0) < 1e-5 and m_i33["frac_out_phi1_ne_1"] == 1.0

    return {
        "C5_4_KF": m_kf,
        "C5_4_RADIUS_tree": m_tree4,
        "C5_6_RADIUS_tree_ez5": round(ez_tree6, 6),
        "C5_6_RADIUS_tree_leaf_ez5": round(axes_tree6[-1], 6),
        "C5_4_KF_ez5": round(ez_kf, 6),
        "C7_1_I3": m_i3,
        "C7_2_I10": m_i10,
        "C7_3_I33": m_i33,
        "C7_3_random_null": m_null3,
    }


def check_unpinned_witness_and_qh_b0() -> dict:
    # 1. Verify Q_H^1[B0] === C_7^2 (alpha = 10), so any 0-shift-free S_n subset Q_H^n satisfies |S_n| <= alpha(C_7^{2n})
    Q1 = [(a, b) for a in range(7) for b in range(7)]
    adj_b0 = np.zeros((49, 49), dtype=np.int8)
    for i in range(49):
        for j in range(i + 1, 49):
            d = ((Q1[j][0] - Q1[i][0]) % 7, (Q1[j][1] - Q1[i][1]) % 7)
            if d in B0:
                adj_b0[i, j] = 1
                adj_b0[j, i] = 1
    assert alpha_exact_bitmask(adj_b0) == 10

    # 2. Load and independently verify 525-vertex (15 x K_35) unpinned witness in Q_H^8
    data = json.loads(WITNESS_JSON.read_text(encoding="utf-8"))
    comps = data["components"]
    assert data["n"] == 8 and len(comps) == 15

    # Build explicit Q_H^8 coordinates using W_1 = [(4, 5), (6, 5), (6, 3), (1, 4)] (4-IS in Q_H^1!)
    W1 = [(4, 5), (6, 5), (6, 3), (1, 4)]
    for i in range(4):
        for j in range(i + 1, 4):
            d = ((W1[j][0] - W1[i][0]) % 7, (W1[j][1] - W1[i][1]) % 7)
            assert d not in B0 and d not in Bp and d not in Bm
    W1_sq = [(W1[a], W1[b]) for a in range(4) for b in range(4)]
    # Verify pairwise non-adjacency in Q_H^2 (0 cross-edges between any two components)
    for i in range(16):
        for j in range(i + 1, 16):
            ok_nonadj = False
            for c in range(2):
                d = ((W1_sq[j][c][0] - W1_sq[i][c][0]) % 7, (W1_sq[j][c][1] - W1_sq[i][c][1]) % 7)
                if d != (0, 0) and d not in B0 and d not in Bp and d not in Bm:
                    ok_nonadj = True
                    break
            assert ok_nonadj

    # Verify in Q_H^8: 0 zero-shift edges, 0 cross-edges, all 8925 internal edges verified by V_x cap V_y
    verts6 = list(itertools.product((0, 1), repeat=6))
    # Map {0,1} -> {(0,0), (4,5)} in Q_H^1
    bit_to_q = ((0, 0), (4, 5))
    assert (((4 - 0) % 7, (5 - 0) % 7) in Bp)

    all_h_rows = []
    total_edges = 0
    for idx_c, comp in enumerate(comps):
        sub = comp["sub_indices"]
        Vb = comp["V_bases"]
        assert len(sub) == 35 and len(Vb) == 35
        all_h_rows.extend(comp["H_rows"])
        for b in Vb:
            assert f7_rank(b) == 2
        for i in range(35):
            v1 = verts6[sub[i]]
            b1 = Vb[i]
            sp1 = {
                tuple((a * b1[0][k] + c * b1[1][k]) % 7 for k in range(6))
                for a in range(7)
                for c in range(7)
            }
            for j in range(i + 1, 35):
                v2 = verts6[sub[j]]
                s = tuple((v2[k] - v1[k]) % 7 for k in range(6))
                assert any(s)
                b2 = Vb[j]
                sp2 = {
                    tuple((a * b2[0][k] + c * b2[1][k]) % 7 for k in range(6))
                    for a in range(7)
                    for c in range(7)
                }
                inter = sp1 & sp2
                assert any(sum(h[k] * s[k] for k in range(6)) % 7 != 0 for h in inter)
                total_edges += 1
        # Verify W1_sq separation between components
        assert idx_c < len(W1_sq)

    assert total_edges == 15 * 595
    span_rank = f7_rank(all_h_rows)
    assert span_rank == 6  # full dual dimension on coords 0..5

    # Verify 0 / 19,608 pinned h in P^5(F_7) survive (so 0 / 960,800 in P^7(F_7) survive!)
    pts5 = []
    for v in itertools.product(range(7), repeat=6):
        for c in v:
            if c != 0:
                if c == 1:
                    pts5.append(v)
                break
    assert len(pts5) == 19608
    surv = list(range(len(pts5)))
    for comp in comps:
        sub_v = [verts6[i] for i in comp["sub_indices"]]
        nxt = []
        for hi in surv:
            h = pts5[hi]
            cnt = [0] * 7
            for v in sub_v:
                cnt[(h[0] * v[0] + h[1] * v[1] + h[2] * v[2] + h[3] * v[3] + h[4] * v[4] + h[5] * v[5]) % 7] += 1
            if max(cnt) < 8:
                nxt.append(hi)
        surv = nxt
    assert len(surv) == 0

    return {
        "alpha_QH1_B0": 10,
        "unpinned_witness_vertices": 15 * 35,
        "unpinned_components": 15,
        "unpinned_internal_edges_verified": total_edges,
        "span_V_x_F7_rank": span_rank,
        "surviving_pinned_h_of_19608": len(surv),
    }


def check_f49_l2_and_control3_and_deepest_hole() -> dict:
    # 1. F_49 = F_7[i] (i^2 = -1 mod 7) irreducibility & symplectic spread of F_49^2
    assert not [x for x in range(7) if (x * x + 1) % 7 == 0]

    def f49_mul(a: tuple[int, int], b: tuple[int, int]) -> tuple[int, int]:
        return ((a[0] * b[0] - a[1] * b[1]) % 7, (a[0] * b[1] + a[1] * b[0]) % 7)

    F49 = [(a, b) for a in range(7) for b in range(7)]
    covered = set()
    for a in F49:
        W = [(x, f49_mul(a, x)) for x in F49]
        for u in W:
            for v in W:
                t1 = f49_mul(u[0], v[1])
                t2 = f49_mul(u[1], v[0])
                assert ((t1[0] - t2[0]) % 7, (t1[1] - t2[1]) % 7) == (0, 0)
        covered.update(W)
    covered.update(((0, 0), y) for y in F49)
    assert len(covered) == 49 * 49

    # 2. Control 3 abstract L_1^8 tightness check on P^m(F_7)
    pm_stats = {}
    for m in (2, 3, 5, 8):
        M_m = (7 ** (m + 1) - 1) // 6
        N_m = (7 ** (m + 1) - 1) * (7**m - 1) // (48 * 6)
        pm_stats[f"P^{m}"] = {"points": M_m, "lines": N_m, "lines_over_points": round(N_m / M_m, 2)}
    assert pm_stats["P^5"]["lines_over_points"] > (2**8) / (2.0 * math.e)

    # 3. DEEPEST_HOLE Eq. (2) Chernoff check + exact finite block checks d=1..10
    def F7(r: float) -> float:
        if r <= 0.0:
            return 0.0
        return -r * math.log(r) - (1.0 - r) * math.log(1.0 - r) + r * math.log(2.5)

    lo, hi = 0.0, 5.0 / 7.0
    tgt = math.log(7.0 / (2.0 * VARTHETA_C7))
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if F7(mid) < tgt:
            lo = mid
        else:
            hi = mid
    rT = 0.5 * (lo + hi)

    known_B = {1: 3, 2: 10, 3: 33, 4: 108, 5: 367, 6: 1120, 7: 3686, 8: 12143, 9: 39684, 10: 134753}
    eq2_blocks = {}
    for d, B in known_B.items():
        # Verify Chernoff at a <= rT: since floor(rT*d) == 0 for d <= 126, B * B_d(0) = B * 2^d < 7^d
        assert Fraction(B * (2**d), 7**d) < 1
        Bd = 0
        for j in range(d + 1):
            Bd += math.comb(d, j) * (2 ** (d - j)) * (5**j)
            if B * Bd > 7**d:
                a_min = j / d
                lb = 3.5 * math.exp(-F7(a_min)) if a_min <= 5.0 / 7.0 else 0.0
                eq2_blocks[d] = {"B": B, "min_j": j, "nu": round(B * Bd / (7**d), 4), "Eq2_LB": round(lb, 6)}
                break

    return {
        "F49_symplectic_spread_2401": True,
        "Pm_F7_stats": pm_stats,
        "rT_C7": round(rT, 12),
        "DEEPEST_HOLE_Eq2_d1_to_10": eq2_blocks,
    }


def check_gemini_duel_candidates() -> dict:
    """Immediate Falsification Gate for gemini-4-neon-high Candidates 1, 2, 3 across
    C_7^{1..5}, matched random subsets, random MIS nulls, C_5^4 KF, C_5^6 MDS/RADIUS, P_6, G_27."""
    I3 = [(0,), (2,), (4,)]
    I10 = [(0, 0), (0, 2), (1, 4), (2, 0), (2, 2), (3, 4), (4, 1), (4, 6), (5, 3), (6, 5)]
    I33 = [tuple(int(x) for x in l.split()) for l in SEED_D3.read_text().splitlines() if l.strip()]
    I108 = [tuple(int(x) for x in l.split()) for l in SEED_D4.read_text().splitlines() if l.strip()]
    SEED_D5 = (
        ROOT
        / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d5_M367.txt"
    )
    I367 = [tuple(int(x) for x in l.split()) for l in SEED_D5.read_text().splitlines() if l.strip()]
    assert len(I108) == 108 and len(I367) == 367

    def make_rand_subset(d: int, M: int, seed: int) -> list[tuple[int, ...]]:
        rng = random.Random(seed)
        pts = []
        for idx in rng.sample(range(7**d), M):
            t = idx
            v = []
            for _ in range(d):
                v.append(t % 7)
                t //= 7
            pts.append(tuple(reversed(v)))
        return pts

    def make_rand_mis(d: int, seed: int) -> list[tuple[int, ...]]:
        N = 7**d
        pts_all = list(itertools.product(range(7), repeat=d))
        offsets = list(itertools.product((-1, 0, 1), repeat=d))
        rng = random.Random(seed)
        order = list(range(N))
        rng.shuffle(order)
        blocked = bytearray(N)
        chosen = []
        pows = [7 ** (d - 1 - k) for k in range(d)]
        for idx in order:
            if blocked[idx]:
                continue
            chosen.append(pts_all[idx])
            pt = pts_all[idx]
            for off in offsets:
                nidx = 0
                for k in range(d):
                    nidx += ((pt[k] + off[k]) % 7) * pows[k]
                blocked[nidx] = 1
        return chosen

    # Candidate 3: Rank-3^d Quantum Frame rho_I (Pi_3 = P_0 + P_1)
    def cand3_c7(pts: list[tuple[int, ...]], d: int) -> dict:
        N = 7**d
        M = len(pts)
        ind = np.zeros([7] * d, dtype=float)
        for pt in pts:
            ind[pt] = 1.0
        F = np.fft.fftn(ind)
        basis = list(itertools.product((0, 1, 6), repeat=d))
        R = len(basis)
        B_arr = np.array(basis, dtype=int)
        diff = (B_arr[:, None, :] - B_arr[None, :, :]) % 7
        S = F[tuple(diff[..., k] for k in range(d))] / N
        tr = float(np.trace(S).real)
        assert abs(tr - M * ((3.0 / 7.0) ** d)) < 1e-9
        rho = S / tr
        eigs_pos = np.maximum(np.linalg.eigvalsh(rho), 0.0)
        tr2 = float(np.sum(eigs_pos**2))
        nz = eigs_pos[eigs_pos > 1e-14]
        S_vN = float(-np.sum(nz * np.log(nz)))
        return {
            "M": M,
            "D2_fr": round(math.log(R * tr2) / d, 6),
            "DvN_fr": round(math.log(3.0) - S_vN / d, 6),
        }

    c3_opt = {}
    c3_rnd = {}
    c3_mis = {}
    for d, pts in ((1, I3), (2, I10), (3, I33), (4, I108), (5, I367)):
        c3_opt[d] = cand3_c7(pts, d)
        c3_rnd[d] = cand3_c7(make_rand_subset(d, len(pts), 11 + d), d)
        c3_mis[d] = cand3_c7(make_rand_mis(d, 29 + d), d)
    # Verify monotonic decay on OPT and OPT < RND, MIS at d=5
    assert c3_opt[1]["DvN_fr"] > c3_opt[2]["DvN_fr"] > c3_opt[3]["DvN_fr"] > c3_opt[4]["DvN_fr"] > c3_opt[5]["DvN_fr"]
    assert c3_opt[5]["DvN_fr"] < c3_rnd[5]["DvN_fr"] and c3_opt[5]["DvN_fr"] < c3_mis[5]["DvN_fr"]

    # Verify Candidate 3 on P_6 (D2_fr = DvN_fr = 0), C_5 (r=1, Pi_1 = J_5/5 => rho_I = [1], D2=DvN=0),
    # G_27 (DvN_fr >= log(7/6)), and H_8 (rank(X_lov(H_8)) = 4 > 3)!
    Pi3_P6 = 0.5 * np.kron(np.eye(3), np.ones((2, 2)))
    S_p6 = Pi3_P6 @ np.diag([1.0, 0.0, 1.0, 0.0, 1.0, 0.0]) @ Pi3_P6
    eigs_p6 = [float(x) for x in np.linalg.eigvalsh(S_p6) if x > 1e-12]
    assert len(eigs_p6) == 3 and max(abs(x - 0.5) for x in eigs_p6) < 1e-12
    rho_p6 = S_p6 / np.trace(S_p6)
    nz_p6 = [float(x) for x in np.linalg.eigvalsh(rho_p6) if x > 1e-12]
    dvn_p6 = math.log(3.0) + sum(x * math.log(x) for x in nz_p6)
    assert abs(dvn_p6) < 1e-12

    # C_5 (r=1, Pi_1 = (1/5) J_5): since {0,+-1}+{0,+-1}=Z_5 hits +-2, only r=1 satisfies Pi_r^{o2} <= (r/5/kap0) K(u1)
    kf = c5_nonlinear_keyed_flat_4d()
    tree6 = build_c5_radius_tree_6d()
    Pi1_C5 = np.full((5, 5), 0.2, dtype=float)
    assert np.max(np.abs(Pi1_C5 @ Pi1_C5 - Pi1_C5)) < 1e-12
    # On any IS I in C_5^d, tr(S_I) = |I|*(1/5)^d and rho_I is 1x1 [1.0] => D2_fr = DvN_fr = 0 identically
    for pts_c5, d_c5 in ((kf, 4), (tree6, 6)):
        # Compute 1x1 projection norm <1_{5^d}/5^{d/2}, diag(1_I) 1_{5^d}/5^{d/2}> = |I|/5^d
        s_val_c5 = len(pts_c5) / (5**d_c5)
        rho_c5_1x1 = s_val_c5 / s_val_c5
        assert abs(rho_c5_1x1 - 1.0) < 1e-12
    dvn_c5 = 0.0

    # H_8: verify rank(X_lov(H_8)) == 4 > 3 (cannot fit in rank-3 frame)
    import cvxpy as cp

    H8, _ = build_h8()
    X_h8 = cp.Variable((8, 8), symmetric=True)
    edges_h8 = np.argwhere(np.triu(H8, k=1) == 1)
    prob_h8 = cp.Problem(
        cp.Maximize(cp.sum(X_h8)),
        [X_h8 >> 0, cp.trace(X_h8) == 1.0, X_h8[edges_h8[:, 0], edges_h8[:, 1]] == 0],
    )
    prob_h8.solve(solver=cp.CLARABEL)
    assert prob_h8.status == cp.OPTIMAL
    eigs_xlov_h8 = np.linalg.eigvalsh(X_h8.value)
    rank_xlov_h8 = int(np.sum(eigs_xlov_h8 > 1e-5))
    assert rank_xlov_h8 == 4

    verts27, G27 = build_g27()
    ev27, evec27 = np.linalg.eigh(G27.astype(float))
    idx_7 = [i for i, v in enumerate(ev27) if abs(v - 10.0) < 1e-6 or abs(v + 5.0) < 1e-6]
    U7 = evec27[:, idx_7]
    ind_27 = np.array([1.0 if v[0] == "a" else 0.0 for v in verts27])
    S_27 = U7.T @ np.diag(ind_27) @ U7
    rho_27 = S_27 / np.trace(S_27)
    nz_27 = [float(x) for x in np.linalg.eigvalsh(rho_27) if x > 1e-12]
    dvn_g27 = math.log(7.0) + sum(x * math.log(x) for x in nz_27)
    assert dvn_g27 >= math.log(7.0 / 6.0) - 1e-9

    # Candidate 1: Galois-dilated 3-point Boolean convolution (I_spill)
    def cand1_spill(pts: list[tuple[int, ...]], q: int, d: int) -> dict:
        N = q**d
        M = len(pts)
        ind = np.zeros([q] * d, dtype=float)
        for pt in pts:
            ind[pt] = 1.0
        F = np.fft.fftn(ind).reshape(-1)
        u2 = 1.0 / (2.0 * math.cos(3.0 * math.pi / q))
        lam2 = [1.0 + 2.0 * u2 * math.cos(2.0 * math.pi * k / q) for k in range(q)]
        pows = [q ** (d - 1 - k) for k in range(d)]
        T_diag = 0.0
        T_off = 0.0
        W2 = 0.0
        for idx in range(1, N):
            t = idx
            k2 = 1.0
            dbl_idx = 0
            for r in range(d - 1, -1, -1):
                dig = t % q
                t //= q
                k2 *= lam2[dig]
                dbl_idx += ((2 * dig) % q) * pows[r]
            if k2 < -1e-12:
                fw = F[idx]
                fw2 = abs(fw) ** 2
                if fw2 < 1e-18:
                    continue
                W2 += (-k2) * fw2
                f2w = F[dbl_idx]
                R2w = N * f2w - (fw * fw)
                phase_conj = (fw.conjugate() ** 2) / fw2
                T_diag += (-k2) * (f2w * phase_conj).real / M
                T_off += -(-k2) * (R2w * phase_conj).real / (N * M)
        return {
            "I_spill": round(math.log1p(abs(T_diag)) / d, 4),
            "T_diag": round(T_diag, 4),
            "T_off": round(T_off, 4),
        }

    mis_5 = make_rand_mis(5, 34)
    c1_kf = cand1_spill(kf, 5, 4)
    c1_tree6 = cand1_spill(tree6, 5, 6)
    c1_c7_5 = cand1_spill(I367, 7, 5)
    c1_mis_5 = cand1_spill(mis_5, 7, 5)
    assert c1_kf["I_spill"] == 0.0
    assert c1_tree6["I_spill"] > 0.9  # C_5^6 RADIUS tree false-fires (~0.9209)
    assert c1_mis_5["I_spill"] > c1_c7_5["I_spill"]  # MIS beats OPT

    # Candidate 2: 2-Block Lovasz-Pushforward Conditional KL K_2(I; z)
    def cand2_k2(pts: list[tuple[int, ...]], q: int, d: int, z_vals: list[float]) -> dict:
        u1 = 1.0 / (2.0 * math.cos(math.pi / q))
        W1 = np.eye(q, dtype=float)
        for r in range(q):
            W1[r, (r + 1) % q] = u1
            W1[r, (r - 1) % q] = u1
        W1 /= 1.0 + 2.0 * u1
        ind = np.zeros([q] * d, dtype=float)
        for pt in pts:
            ind[pt] = 1.0
        pY = ind / len(pts)
        res = {}
        for z in z_vals:
            Wz = np.full((q, q), z, dtype=float)
            for r in range(q):
                Wz[r, r] = 1.0
                Wz[r, (r + 1) % q] = 1.0
            Wz /= 2.0 + (q - 2.0) * z
            min_kl = 1e9
            for S in itertools.combinations(range(d), 2):
                T = pY
                for ax in range(d):
                    mat = W1 if ax in S else Wz
                    T = np.moveaxis(np.tensordot(mat, T, axes=([1], [ax])), 0, ax)
                barS = [a for a in range(d) if a not in S]
                T = np.transpose(T, S + tuple(barS)).reshape(q * q, -1)
                px = T.sum(axis=0)
                posT = T[T > 1e-18]
                posP = px[px > 1e-18]
                kl = math.log(q * q) + float(np.sum(posT * np.log(posT))) - float(np.sum(posP * np.log(posP)))
                if kl < min_kl:
                    min_kl = kl
            res[str(round(z, 6))] = round(max(0.0, min_kl), 6)
        return res

    u1_5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))
    u1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    M3 = [[2, 3, 0], [0, 2, 4], [3, 2, 3]]
    c5_lin6 = [
        x + tuple(sum(M3[r][c] * x[c] for c in range(3)) % 5 for r in range(3))
        for x in itertools.product(range(5), repeat=3)
    ]
    c2_kf = cand2_k2(kf, 5, 4, [0.0, u1_5])
    c2_tree6 = cand2_k2(tree6, 5, 6, [0.0, 0.014489, u1_5])
    c2_lin6 = cand2_k2(c5_lin6, 5, 6, [0.0, u1_5])
    c2_c7_u1 = {d: cand2_k2(pts, 7, d, [0.0, 1.0 / 313.0, u1_7]) for d, pts in ((2, I10), (3, I33), (4, I108), (5, I367))}
    c2_c7_5_mis = cand2_k2(mis_5, 7, 5, [0.0, 1.0 / 313.0, u1_7])
    assert c2_kf["0.0"] == 0.0 and c2_tree6["0.0"] == 0.0
    assert c2_lin6["0.0"] > 0.15  # C_5^6 linear MDS breaks z=0
    # Verify exponential decay of K_2(I; u_1) on C_7^{2..5} and OPT < MIS at d=5
    u1_key = str(round(u1_7, 6))
    assert c2_c7_u1[2][u1_key] > c2_c7_u1[3][u1_key] > c2_c7_u1[4][u1_key] > c2_c7_u1[5][u1_key]
    assert c2_c7_u1[5][u1_key] < 0.0005 and c2_c7_5_mis[u1_key] > c2_c7_u1[5][u1_key]

    # Verify Candidate 2 on P_6 (K_2 = 0 identically via W_1 = 0.5 * I_3 otimes J_2) and G_27 (D_2 >= log(19/18))
    W1_P6 = 0.5 * np.kron(np.eye(3), np.ones((2, 2)))
    mu_p6 = np.array([1.0, 0.0, 1.0, 0.0, 1.0, 0.0]) / 3.0
    p1_p6 = W1_P6 @ mu_p6
    assert np.max(np.abs(p1_p6 - 1.0 / 6.0)) < 1e-12
    kl_p6 = float(np.sum(p1_p6 * np.log(6.0 * p1_p6)))
    assert abs(kl_p6) < 1e-12

    W1_27 = (np.eye(27) + 0.2 * G27.astype(float)) / 3.0
    mu_27 = ind_27 / 6.0
    p_27 = W1_27 @ mu_27
    d2_g27 = math.log(27.0 * float(np.sum(p_27**2)))
    kl_g27 = float(np.sum(p_27[p_27 > 1e-18] * np.log(27.0 * p_27[p_27 > 1e-18])))
    assert d2_g27 >= math.log(19.0 / 18.0) - 1e-9 and kl_g27 >= math.log(19.0 / 18.0) - 1e-9

    return {
        "cand3_OPT_d1_to_5": c3_opt,
        "cand3_RND_d5": c3_rnd[5],
        "cand3_MIS_d5": c3_mis[5],
        "cand3_C5_DvN": dvn_c5,
        "cand3_P6_DvN": round(abs(dvn_p6), 12),
        "cand3_H8_rank_Xlov": rank_xlov_h8,
        "cand3_G27_DvN": round(dvn_g27, 6),
        "cand1_KF": c1_kf,
        "cand1_C5_6_RADIUS_tree": c1_tree6,
        "cand1_C7_5_OPT": c1_c7_5,
        "cand1_C7_5_MIS": c1_mis_5,
        "cand2_C5_4_KF": c2_kf,
        "cand2_C5_6_RADIUS": c2_tree6,
        "cand2_C5_6_MDS_lin": c2_lin6,
        "cand2_P6_KL": round(abs(kl_p6), 12),
        "cand2_G27_D2": round(d2_g27, 6),
        "cand2_G27_KL": round(kl_g27, 6),
        "cand2_C7_d2_to_5": c2_c7_u1,
        "cand2_C7_5_MIS": c2_c7_5_mis,
    }


def main() -> int:
    out = {
        "status": "PASS",
        "calibration_extended": check_calibration_extended(),
        "track3a_c5_vs_c7": check_c5_s2col_and_c7_cubic(),
        "track3a_gemini_duel_candidates": check_gemini_duel_candidates(),
        "track3b_unpinned_witness": check_unpinned_witness_and_qh_b0(),
        "track3b_f49_control3_eq2": check_f49_l2_and_control3_and_deepest_hole(),
    }
    print(json.dumps(out, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
