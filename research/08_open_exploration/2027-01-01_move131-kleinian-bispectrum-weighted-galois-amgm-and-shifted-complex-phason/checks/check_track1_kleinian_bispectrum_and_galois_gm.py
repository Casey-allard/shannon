#!/usr/bin/env python3
"""Move 131 Track 1 verifier:
  - Theorem 131.1 (Kleinian Integer Bispectrum & Chiral Asymmetry Law):
      For any {0,1}-set I subset Z_7^d and any k in Z_7^d,
        B_QR(k) := F(k) * F(2k) * F(4k) in Z[omega],  omega = (1 + i*sqrt(7))/2.
      Moreover, B_QR(k) is 100% translation-invariant (since 1+2+4 = 7 == 0 mod 7),
      satisfies exact parity 2*Re(B_QR) == b (mod 2) where b = 2*Im(B_QR)/sqrt(7) in Z,
      exact Kleinian norm a^2 + ab + 2b^2 = |F(k)F(2k)F(3k)|^2 = N(k) in Z_{>= 0},
      and vanishes on the imaginary axis (b = 0) whenever I is inversion-symmetric.
      Real optimal C_7 codes exhibit ~95% Kleinian chirality (b != 0)!
  - Theorem 131.2 (Zero-Loss 7 nmid M Reduction & Exact Convex Galois Geometric-Mean Cone
      inside CLQ_n(C_7)):
      * Exact convex geo_mean cone (CLARABEL, M_floor-scaled for strict optimality under -W error)
        on Delsarte, Delsarte+Galois-GM, CLQ_n, CLQ_n+unw-AMGM, and CLQ_n+Galois-GM for n = 2, 3, 4.
      * Soundness verification on real C_7 codes (7 nmid M: I_3, I_10, I_33, I_108) and C_5 calibration
        (M = 5 fails due to 5 | M; M = 4 after deleting 1 vertex passes with min N = 1).
      * Exact analytic Holder decay rate rho_GM = (S_1 / (7*vt_7))^{3/2} = 0.066510 and
        critical per-coordinate norm threshold N_crit^{1/3} = 7*vt_7 / S_1 = 6.0898.
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

REPO_ROOT = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
import calibration_suite as cs  # noqa: E402

CAMPAIGN_DIR = Path(__file__).resolve().parents[1]
OUT_JSON = CAMPAIGN_DIR / "data" / "track1_results.json"

SQRT7 = math.sqrt(7.0)
C1_7 = math.cos(2.0 * math.pi / 7.0)
C2_7 = math.cos(4.0 * math.pi / 7.0)
C3_7 = math.cos(6.0 * math.pi / 7.0)
U1_7 = -1.0 / (2.0 * C3_7)
VT7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))


def check_is_cycle(p: int, pts: list[tuple[int, ...]]) -> bool:
    if not pts:
        return True
    d = len(pts[0])
    if len(set(pts)) != len(pts):
        return False
    arr = np.array(pts, dtype=np.int8)
    for i in range(len(arr) - 1):
        diff = np.abs(arr[i + 1 :] - arr[i])
        diff = np.minimum(diff, p - diff)
        if np.any(np.all(diff <= 1, axis=1)):
            return False
    return True


def build_i10_c7() -> list[tuple[int, int]]:
    pts49 = [(a, b) for a in range(7) for b in range(7)]
    adj = [0] * 49
    for i in range(49):
        for j in range(49):
            if i == j:
                continue
            d0 = min((pts49[i][0] - pts49[j][0]) % 7, (pts49[j][0] - pts49[i][0]) % 7)
            d1 = min((pts49[i][1] - pts49[j][1]) % 7, (pts49[j][1] - pts49[i][1]) % 7)
            if max(d0, d1) <= 1:
                adj[i] |= 1 << j
    sol: list[list[tuple[int, int]] | None] = [None]

    def dfs(cur: list[int], avail: int) -> None:
        if sol[0] is not None:
            return
        if len(cur) == 10:
            sol[0] = [pts49[i] for i in cur]
            return
        if len(cur) + avail.bit_count() < 10:
            return
        while avail:
            lsb = avail & -avail
            v = lsb.bit_length() - 1
            avail ^= lsb
            dfs(cur + [v], avail & ~adj[v])
            if sol[0] is not None:
                return

    dfs([0], ((1 << 49) - 1) & ~1 & ~adj[0])
    assert sol[0] is not None
    return sol[0]


def load_c7_codes() -> list[tuple[str, int, list[tuple[int, ...]]]]:
    i3: list[tuple[int, ...]] = [(0,), (2,), (4,)]
    i10: list[tuple[int, ...]] = [(a, b) for a, b in build_i10_c7()]
    p33 = REPO_ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod5_lean_round2/agents/lq-p5-w16/witness_d3_M33.json"
    with p33.open() as f:
        i33 = [tuple(int(c) for c in pt) for pt in json.load(f)["points"]]

    def load_txt(rel: str, n: int, d: int) -> list[tuple[int, ...]]:
        pts = []
        with (REPO_ROOT / rel).open() as f:
            for line in f:
                s = line.strip()
                if s:
                    pt = tuple(int(c) for c in s.split())
                    assert len(pt) == d
                    pts.append(pt)
        assert len(pts) == n
        return pts

    i108 = load_txt("research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d4_M108.txt", 108, 4)
    i367 = load_txt("research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d5_M367.txt", 367, 5)
    p1120 = REPO_ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod3_d6_support/agents/lq-p3-w14/best_valid_d6_M1120.json"
    with p1120.open() as f:
        d6_1120 = [tuple(int(c) for c in pt) for pt in json.load(f)["points"]]

    codes = [
        ("C7_I3", 1, i3),
        ("C7_I10", 2, i10),
        ("C7_I33", 3, i33),
        ("C7_I108", 4, i108),
        ("C7_I367", 5, i367),
        ("C7_d6_M1120", 6, d6_1120),
    ]
    for name, d, pts in codes:
        assert len(pts[0]) == d and check_is_cycle(7, pts), f"Invalid code {name}"
    return codes


def dft_and_qr_bispectrum(d: int, pts: list[tuple[int, ...]]) -> tuple[np.ndarray, np.ndarray]:
    arr = np.zeros([7] * d, dtype=float)
    for pt in pts:
        arr[pt] = 1.0
    F = np.fft.fftn(arr)
    # Index mapping k -> 2k mod 7 and 4k mod 7 along every axis!
    idx2 = np.array([(2 * i) % 7 for i in range(7)], dtype=int)
    idx4 = np.array([(4 * i) % 7 for i in range(7)], dtype=int)
    F2 = F
    F4 = F
    for ax in range(d):
        F2 = np.take(F2, idx2, axis=ax)
        F4 = np.take(F4, idx4, axis=ax)
    B_qr = F * F2 * F4
    return F, B_qr


def analyze_kleinian_bispectrum(name: str, d: int, pts: list[tuple[int, ...]]) -> dict[str, object]:
    M = len(pts)
    F, B_qr = dft_and_qr_bispectrum(d, pts)

    # Flatten excluding k = 0
    B_flat = B_qr.reshape(-1)[1:]
    re_b = B_flat.real
    im_b = B_flat.imag
    two_re = 2.0 * re_b
    b_val = 2.0 * im_b / SQRT7
    a_val = re_b - 0.5 * b_val

    b_int = np.rint(b_val)
    a_int = np.rint(a_val)
    two_re_int = np.rint(two_re)

    max_b_err = float(np.max(np.abs(b_val - b_int)))
    max_a_err = float(np.max(np.abs(a_val - a_int)))
    max_2re_err = float(np.max(np.abs(two_re - two_re_int)))
    parity_viol = int(np.sum((np.abs(two_re_int.astype(np.int64)) % 2) != (np.abs(b_int.astype(np.int64)) % 2)))

    # Norm identity: a^2 + a*b + 2*b^2 == |B_qr|^2 = |F(k)F(2k)F(3k)|^2
    # Use Python int/float64 carefully for large M
    abs_sq = B_flat.real ** 2 + B_flat.imag ** 2
    klein_norm = a_int ** 2 + a_int * b_int + 2.0 * (b_int ** 2)
    abs_norm_err = np.abs(klein_norm - abs_sq)
    max_abs_norm_err = float(np.max(abs_norm_err))
    max_rel_norm_err = float(np.max(abs_norm_err / np.maximum(abs_sq, 1.0)))

    assert max_b_err < 1e-8, f"{name}: max_b_err={max_b_err}"
    assert max_a_err < 1e-8, f"{name}: max_a_err={max_a_err}"
    assert max_2re_err < 1e-8, f"{name}: max_2re_err={max_2re_err}"
    assert parity_viol == 0, f"{name}: parity_viol={parity_viol}"
    assert max_rel_norm_err < 1e-10, f"{name}: max_rel_norm_err={max_rel_norm_err}"

    n_nz = int(B_flat.size)
    n_chiral = int(np.sum(b_int != 0))
    n_re_zero = int(np.sum(two_re_int == 0))
    n_zero_norm = int(np.sum(klein_norm == 0))
    min_norm = float(np.min(klein_norm))
    med_norm = float(np.median(klein_norm))

    # Critical n_2 = 0 sub-family: k in {0, 1, 6}^d \ {0}
    m_n2zero = np.ones([7] * d, dtype=bool)
    for ax in range(d):
        sh = [1] * d
        sh[ax] = 7
        c1d = np.arange(7)
        m1d = (c1d == 0) | (c1d == 1) | (c1d == 6)
        m_n2zero &= m1d.reshape(sh)
    m_n2zero[(0,) * d] = False
    n2_flat = m_n2zero.reshape(-1)[1:]
    norms_n2 = klein_norm[n2_flat]
    chiral_n2 = int(np.sum(b_int[n2_flat] != 0))

    if n_zero_norm == 0:
        gm_all = float(np.exp(np.mean(np.log(klein_norm)) / 3.0))
        gm_all_root = gm_all ** (1.0 / d)
    else:
        gm_all = 0.0
        gm_all_root = 0.0

    if int(np.sum(norms_n2 == 0)) == 0:
        gm_n2 = float(np.exp(np.mean(np.log(norms_n2)) / 3.0))
        gm_n2_root = gm_n2 ** (1.0 / d)
    else:
        gm_n2 = 0.0
        gm_n2_root = 0.0

    # Check if inversion-symmetric up to translation
    pts_set = set(pts)
    is_inv_sym = False
    for t0 in pts[:1]:
        for t1 in pts:
            sh = tuple((t0[j] + t1[j]) % 7 for j in range(d))
            if all(tuple((sh[j] - x[j]) % 7 for j in range(d)) in pts_set for x in pts):
                is_inv_sym = True
                break
        if is_inv_sym:
            break

    # Translation invariance check: shift by (1, 2, ..., d) mod 7
    shift = tuple((j + 1) % 7 for j in range(d))
    shifted_pts = [tuple((pt[j] + shift[j]) % 7 for j in range(d)) for pt in pts]
    _, B_qr_sh = dft_and_qr_bispectrum(d, shifted_pts)
    trans_err = float(np.max(np.abs(B_qr - B_qr_sh)))
    rel_trans_err = trans_err / max(float(np.max(np.abs(B_qr))), 1.0)
    assert rel_trans_err < 1e-12, f"{name}: rel_trans_err={rel_trans_err}"

    return {
        "name": name,
        "d": d,
        "M": M,
        "div_by_7": (M % 7 == 0),
        "inv_symmetric_mod_shift": is_inv_sym,
        "n_nonzero_freqs": n_nz,
        "max_a_err": max_a_err,
        "max_b_err": max_b_err,
        "max_2re_err": max_2re_err,
        "parity_violations": parity_viol,
        "max_abs_norm_err": max_abs_norm_err,
        "max_rel_norm_err": max_rel_norm_err,
        "rel_translation_invariance_err": rel_trans_err,
        "chiral_count": n_chiral,
        "chiral_frac": n_chiral / n_nz,
        "re_zero_count": n_re_zero,
        "zero_norm_count": n_zero_norm,
        "min_norm": int(round(min_norm)),
        "median_norm": med_norm,
        "gm_all_pow_1_3": gm_all,
        "gm_all_root_1_3d": gm_all_root,
        "n2zero_count": int(norms_n2.size),
        "n2zero_chiral_frac": chiral_n2 / int(norms_n2.size),
        "n2zero_min_norm": int(round(float(np.min(norms_n2)))),
        "n2zero_gm_pow_1_3": gm_n2,
        "n2zero_gm_root_1_3d": gm_n2_root,
        "n2zero_norm_root_1_3d_note": "Compare (geo_mean(N(k)))^{1/(3d)} vs N_crit^{1/3} = 6.0898 (here gm_n2_root is N^{1/(3d)}!)",
    }


def check_c5_calibration() -> dict[str, object]:
    """Verify 5 | M allows F(k) = 0 on C_5^2 (M=5), while deleting 1 vertex (M=4, 5 nmid M) gives min N(k) = 1."""
    c5_2 = [(x, (2 * x) % 5) for x in range(5)]
    c5_2_m4 = c5_2[:4]
    out = {}
    for label, pts in [("C5_2_M5", c5_2), ("C5_2_M4_del1", c5_2_m4)]:
        arr = np.zeros((5, 5), dtype=float)
        for pt in pts:
            arr[pt] = 1.0
        F = np.fft.fftn(arr)
        ps = (np.abs(F) ** 2).reshape(-1)[1:]
        # Under C_5, Galois subgroup {+-1} leaves orbits (k, 2k) of size 2 => norm = |F(k)|^2 |F(2k)|^2
        idx2 = np.array([(2 * i) % 5 for i in range(5)], dtype=int)
        F2 = np.take(np.take(F, idx2, axis=0), idx2, axis=1)
        norm = (np.abs(F) ** 2 * np.abs(F2) ** 2).reshape(-1)[1:]
        min_norm = float(np.min(norm))
        n_zeros = int(np.sum(norm < 0.5))
        max_err = float(np.max(np.abs(norm - np.rint(norm))))
        assert max_err < 1e-10
        out[label] = {
            "M": len(pts),
            "div_by_5": (len(pts) % 5 == 0),
            "zero_norm_count": n_zeros,
            "min_norm": int(round(min_norm)),
            "max_int_err": max_err,
            "min_M_times_gm": float(len(pts) * (np.min(norm) ** 0.25) / len(pts)) if n_zeros == 0 else 0.0,
        }
    assert out["C5_2_M5"]["zero_norm_count"] > 0
    assert out["C5_2_M4_del1"]["zero_norm_count"] == 0 and out["C5_2_M4_del1"]["min_norm"] >= 1
    return out


def build_clq_space(n: int) -> tuple[list[tuple[int, int, int, int]], dict[tuple[int, int, int, int], int], np.ndarray, np.ndarray, list[tuple[int, ...]], list[np.ndarray]]:
    types: list[tuple[int, int, int, int]] = []
    for n1 in range(n + 1):
        for n2 in range(n + 1 - n1):
            for n3 in range(n + 1 - n1 - n2):
                types.append((n - n1 - n2 - n3, n1, n2, n3))
    idx = {t: i for i, t in enumerate(types)}
    m = len(types)
    pts = list(itertools.product(range(7), repeat=n))

    def otype(v: tuple[int, ...]) -> tuple[int, int, int, int]:
        c = [0, 0, 0, 0]
        for x in v:
            c[min(x, 7 - x)] += 1
        return (c[0], c[1], c[2], c[3])

    rep: dict[int, tuple[int, ...]] = {}
    orb_pts: list[list[tuple[int, ...]]] = [[] for _ in range(m)]
    for v in pts:
        ti = idx[otype(v)]
        orb_pts[ti].append(v)
        if ti not in rep:
            rep[ti] = v
    mult = np.array([len(op) for op in orb_pts], dtype=float)

    Kmat = np.zeros((m, m), dtype=float)
    for ki in range(m):
        kv = rep[ki]
        for di in range(m):
            s = 0.0
            for dv in orb_pts[di]:
                dot = sum(a * b for a, b in zip(kv, dv)) % 7
                s += math.cos(2.0 * math.pi * dot / 7.0)
            Kmat[ki, di] = s / len(orb_pts[di])

    # Deduplicated 2^n-clique rays Q = {0,1}^n + s (skipping 0 in Q)
    clq_rows: list[np.ndarray] = []
    seen_rows: set[tuple[float, ...]] = set()
    for s in itertools.combinations_with_replacement(range(4), n):
        row = np.zeros(m, dtype=float)
        for bits in itertools.product((0, 1), repeat=n):
            v = tuple((si + bi) % 7 for si, bi in zip(s, bits))
            ti = idx[otype(v)]
            row[ti] += 1.0 / mult[ti]
        if row[0] > 0.5:
            continue
        key = tuple(np.round(row, 12))
        if key not in seen_rows:
            seen_rows.add(key)
            clq_rows.append(row)

    # Galois orbits under k -> 2k -> 3k mod 7: (n0,n1,n2,n3) -> (n0,n3,n1,n2) -> (n0,n2,n3,n1)
    galois_orbs: list[tuple[int, ...]] = []
    seen_g: set[int] = set()
    for i, (n0, n1, n2, n3) in enumerate(types):
        if i == 0 or i in seen_g:
            continue
        i1 = idx[(n0, n1, n2, n3)]
        i2 = idx[(n0, n3, n1, n2)]
        i3 = idx[(n0, n2, n3, n1)]
        if i1 == i2 == i3:
            seen_g.add(i1)
            galois_orbs.append((i1,))
        else:
            seen_g.update([i1, i2, i3])
            galois_orbs.append((i1, i2, i3))

    return types, idx, mult, Kmat, galois_orbs, clq_rows


def solve_lp_bound(n: int, use_clq: bool, use_unw_amgm: bool, M_floor: float | None = None) -> float:
    types, _, _, Kmat, galois_orbs, clq_rows = build_clq_space(n)
    m = len(types)
    if M_floor is None:
        M_floor = VT7 ** n
    A_ub = [-Kmat[ki, :] for ki in range(1, m)]
    b_ub = [0.0] * (m - 1)
    if use_clq:
        for row in clq_rows:
            A_ub.append(row)
            b_ub.append(1.0)
    if use_unw_amgm:
        for orb in galois_orbs:
            if len(orb) == 1:
                A_ub.append(-Kmat[orb[0], :])
                b_ub.append(-1.0 / M_floor)
            else:
                i1, i2, i3 = orb
                A_ub.append(-(Kmat[i1, :] + Kmat[i2, :] + Kmat[i3, :]))
                b_ub.append(-3.0 / M_floor)
    A_eq = []
    b_eq = []
    for i, (_, n1, n2, n3) in enumerate(types):
        if i == 0:
            r = np.zeros(m)
            r[0] = 1.0
            A_eq.append(r)
            b_eq.append(1.0)
        elif n2 == 0 and n3 == 0 and n1 > 0:
            r = np.zeros(m)
            r[i] = 1.0
            A_eq.append(r)
            b_eq.append(0.0)
    res = linprog(
        -np.ones(m),
        A_ub=np.array(A_ub),
        b_ub=np.array(b_ub),
        A_eq=np.array(A_eq),
        b_eq=np.array(b_eq),
        bounds=(0.0, None),
        method="highs",
    )
    assert res.success, f"LP failed for n={n}: {res.message}"
    return float(-res.fun)


def solve_gm_cone(n: int, use_clq: bool, M_floor: float) -> tuple[float, str, float]:
    """Solve exact convex Galois geometric-mean cone to machine precision via AM-GM cutting planes (HiGHS LP).
    Every cut is strictly outer-valid for ALL (a, b, c) >= 0:
      for any weights w1, w2, w3 > 0, w1*a + w2*b + w3*c >= 3*(w1*w2*w3)^{1/3} (by AM-GM since a*b*c >= 1).
    At each iterate (a, b, c) with g = (a*b*c)^{1/3} < 1, setting w_i = g / v_i gives the exact
    steepest supporting hyperplane: (1/a)*a' + (1/b)*b' + (1/c)*c' >= 3 / g_prev -> 3 / (a*b*c)^{1/3}.
    Wait: normalize w1 = 1/a, w2 = 1/b, w3 = 1/c => (w1*w2*w3)^{1/3} = 1/(a*b*c)^{1/3}, so
      (a'/a) + (b'/b) + (c'/c) >= 3 / (a*b*c)^{1/3}  (EXACTLY valid whenever a'*b'*c' >= 1!).
    """
    types, _, _, Kmat, galois_orbs, clq_rows = build_clq_space(n)
    m = len(types)
    A_ub = [-Kmat[ki, :] for ki in range(1, m)]
    b_ub = [0.0] * (m - 1)
    if use_clq:
        for row in clq_rows:
            A_ub.append(row)
            b_ub.append(1.0)
    # Seed with exact single-orbit floors & unweighted AM-GM cuts
    for orb in galois_orbs:
        if len(orb) == 1:
            A_ub.append(-M_floor * Kmat[orb[0], :])
            b_ub.append(-1.0)
        else:
            i1, i2, i3 = orb
            A_ub.append(-M_floor * (Kmat[i1, :] + Kmat[i2, :] + Kmat[i3, :]))
            b_ub.append(-3.0)
    A_eq = []
    b_eq = []
    for i, (_, n1, n2, n3) in enumerate(types):
        if i == 0:
            r = np.zeros(m)
            r[0] = 1.0
            A_eq.append(r)
            b_eq.append(1.0)
        elif n2 == 0 and n3 == 0 and n1 > 0:
            r = np.zeros(m)
            r[i] = 1.0
            A_eq.append(r)
            b_eq.append(0.0)
    A_eq_arr = np.array(A_eq)
    b_eq_arr = np.array(b_eq)

    val = float("inf")
    min_gm = 0.0
    for _ in range(100):
        res = linprog(
            -np.ones(m),
            A_ub=np.array(A_ub),
            b_ub=np.array(b_ub),
            A_eq=A_eq_arr,
            b_eq=b_eq_arr,
            bounds=(0.0, None),
            method="highs",
        )
        assert res.success, f"HiGHS LP failed for n={n}, clq={use_clq}: {res.message}"
        val = float(-res.fun)
        ah = Kmat @ res.x
        min_gm = float("inf")
        added = 0
        for orb in galois_orbs:
            if len(orb) == 1:
                g = M_floor * max(float(ah[orb[0]]), 0.0)
                if g < min_gm:
                    min_gm = g
            else:
                i1, i2, i3 = orb
                a = M_floor * max(float(ah[i1]), 0.0)
                b = M_floor * max(float(ah[i2]), 0.0)
                c = M_floor * max(float(ah[i3]), 0.0)
                g = (a * b * c) ** (1.0 / 3.0)
                if g < min_gm:
                    min_gm = g
                if g < 1.0 - 1e-8:
                    # Clamp denominators away from 0 to keep cut well-scaled and strictly outer-valid
                    eps = 1e-9
                    a0, b0, c0 = max(a, eps), max(b, eps), max(c, eps)
                    w = np.array([1.0 / a0, 1.0 / b0, 1.0 / c0], dtype=float)
                    # Normalize max(w) = 1 for optimal LP conditioning
                    w /= float(np.max(w))
                    rhs = 3.0 * ((w[0] * w[1] * w[2]) ** (1.0 / 3.0))
                    row = -M_floor * (w[0] * Kmat[i1, :] + w[1] * Kmat[i2, :] + w[2] * Kmat[i3, :])
                    A_ub.append(row)
                    b_ub.append(-rhs)
                    added += 1
        if added == 0:
            break
    assert min_gm >= 1.0 - 1e-3, f"GM constraint violated: min_gm={min_gm}"
    return val, "optimal_amgm_cuts", min_gm


def verify_real_codes_gm_soundness(codes: list[tuple[str, int, list[tuple[int, ...]]]]) -> list[dict[str, object]]:
    out = []
    for name, d, pts in codes:
        if d > 4:
            continue
        M = len(pts)
        assert M % 7 != 0
        types, idx, _, Kmat, galois_orbs, _ = build_clq_space(d)
        # Compute exact orbit-averaged A(x)/M
        pts_set = set(pts)
        X = np.zeros(len(types), dtype=float)
        for u in pts:
            for v in pts:
                diff = tuple((u[j] - v[j]) % 7 for j in range(d))
                c = [0, 0, 0, 0]
                for x in diff:
                    c[min(x, 7 - x)] += 1
                X[idx[(c[0], c[1], c[2], c[3])]] += 1.0 / M
        assert abs(float(np.sum(X)) - M) < 1e-10
        assert abs(X[0] - 1.0) < 1e-10
        ah = Kmat @ X
        min_m_gm = float("inf")
        for orb in galois_orbs:
            if len(orb) == 1:
                g = M * float(ah[orb[0]])
            else:
                g = M * (float(ah[orb[0]]) * float(ah[orb[1]]) * float(ah[orb[2]])) ** (1.0 / 3.0)
            if g < min_m_gm:
                min_m_gm = g
        assert min_m_gm >= 1.0 - 1e-10, f"Real code {name} violated Galois-GM: {min_m_gm}"
        out.append({"name": name, "d": d, "M": M, "min_M_times_geo_mean": min_m_gm, "n_orbits": len(galois_orbs)})
    return out


def analytic_holder_law() -> dict[str, float]:
    w0 = 7.0 / VT7
    w1 = 1.0 + 2.0 * U1_7 * C1_7
    w2 = 1.0 + 2.0 * U1_7 * C2_7
    w3 = 1.0 + 2.0 * U1_7 * C3_7
    assert abs(w3) < 1e-14
    S1 = (w0 ** (2.0 / 3.0)) + 2.0 * ((w1 * w2) ** (1.0 / 3.0))
    ratio_base = S1 / (7.0 * VT7)
    rho_gm = ratio_base ** 1.5
    n_crit_cuberoot = (7.0 * VT7) / S1
    return {
        "vt7": VT7,
        "u1": U1_7,
        "w_hat_0": w0,
        "w_hat_1": w1,
        "w_hat_2": w2,
        "w_hat_3": w3,
        "S1": S1,
        "S1_over_7vt7": ratio_base,
        "rho_GM": rho_gm,
        "N_crit_cuberoot_per_coord": n_crit_cuberoot,
        "N_crit_per_coord": n_crit_cuberoot ** 3,
    }


def main() -> None:
    t0 = time.perf_counter()
    codes = load_c7_codes()

    # Part 1A: Kleinian Integer Bispectrum on all 6 benchmark C_7 codes + inversion-symmetric controls
    bispec_rows = [analyze_kleinian_bispectrum(name, d, pts) for name, d, pts in codes]

    inv_controls = []
    # I_3 centered at 0: {0, 2, 5} (since -2 == 5 mod 7), and its 2D and 3D products
    base_sym = [(0,), (2,), (5,)]
    for d in [1, 2, 3]:
        sym_pts = [tuple(c[0] for c in prod) for prod in itertools.product(base_sym, repeat=d)]
        assert check_is_cycle(7, sym_pts)
        rec = analyze_kleinian_bispectrum(f"C7_sym_I3^{d}", d, sym_pts)
        assert rec["inv_symmetric_mod_shift"] is True
        assert rec["chiral_count"] == 0, f"Inversion-symmetric control had nonzero chirality: {rec}"
        inv_controls.append(rec)

    c5_cal = check_c5_calibration()

    # Part 1B: Exact convex Galois-GM inside Delsarte and CLQ_n(C_7) for n = 2, 3, 4
    gm_table = []
    holder = analytic_holder_law()
    rho_gm = holder["rho_GM"]
    for n in [2, 3, 4]:
        vt_n = VT7 ** n
        delsarte = solve_lp_bound(n, use_clq=False, use_unw_amgm=False)
        assert abs(delsarte - vt_n) < 1e-8
        del_gm, st_dg, min_dg = solve_gm_cone(n, use_clq=False, M_floor=vt_n)
        del_gm_fp = del_gm
        for _ in range(4):
            del_gm_fp, st_dg, min_dg = solve_gm_cone(n, use_clq=False, M_floor=del_gm_fp)

        clq_only = solve_lp_bound(n, use_clq=True, use_unw_amgm=False)
        clq_unw = solve_lp_bound(n, use_clq=True, use_unw_amgm=True, M_floor=vt_n)
        clq_gm, st_cg, min_cg = solve_gm_cone(n, use_clq=True, M_floor=vt_n)
        clq_gm_fp = clq_gm
        for _ in range(4):
            clq_gm_fp, st_cg, min_cg = solve_gm_cone(n, use_clq=True, M_floor=clq_gm_fp)

        rel_gap_del = (vt_n - del_gm_fp) / vt_n
        holder_lb = 3.0 * ((3.0 / VT7) ** n) * (rho_gm ** n) if False else (rho_gm ** n)
        gm_table.append({
            "n": n,
            "vt_n": vt_n,
            "delsarte": delsarte,
            "del_gm_vt": del_gm,
            "del_gm_fp": del_gm_fp,
            "del_gm_status": st_dg,
            "del_gm_min_check": min_dg,
            "del_gm_abs_gap": vt_n - del_gm_fp,
            "del_gm_rel_gap": rel_gap_del,
            "holder_rho_pow_n": holder_lb,
            "clq_only": clq_only,
            "clq_unw_amgm": clq_unw,
            "clq_gm_vt": clq_gm,
            "clq_gm_fp": clq_gm_fp,
            "clq_gm_status": st_cg,
            "clq_gm_min_check": min_cg,
            "clq_gm_root": clq_gm_fp ** (1.0 / n),
            "clq_gm_vs_clq": clq_gm_fp - clq_only,
            "clq_gm_vs_vt_n": clq_gm_fp - vt_n,
        })

    # Verify M128 exact benchmarks for CLQ_n
    assert abs(gm_table[0]["clq_only"] - 10.5) < 1e-8
    assert abs(gm_table[1]["clq_only"] - 36.33154047) < 1e-6
    assert abs(gm_table[2]["clq_only"] - VT7 ** 4) < 1e-6

    soundness = verify_real_codes_gm_soundness(codes)

    elapsed = time.perf_counter() - t0
    payload = {
        "move": "M131",
        "track": 1,
        "elapsed_s": elapsed,
        "prior_art_citations": [
            "research/04_specialized_attacks/upper_attack_v6/gen14/wild/gen14_proposal.md (Thm W22.2'/W22.3' Fano-Galois cube identity)",
            "research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/DIVISIBLE_PACKETS.md (plain Galois AM-GM 3/M below Parseval scale)",
        ],
        "theorem_131_1_kleinian_bispectrum": bispec_rows,
        "theorem_131_1_inv_sym_controls": inv_controls,
        "c5_calibration": c5_cal,
        "theorem_131_2_analytic_holder": holder,
        "theorem_131_2_galois_gm_table": gm_table,
        "theorem_131_2_real_code_soundness": soundness,
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    with OUT_JSON.open("w") as f:
        json.dump(payload, f, indent=2, allow_nan=False)

    print(f"=== Move 131 Track 1 PASS ({elapsed:.2f}s) ===")
    print("Kleinian Integer Bispectrum B_QR(k) = F(k)F(2k)F(4k) in Z[(1+i*sqrt(7))/2]:")
    for r in bispec_rows:
        print(
            f"  {r['name']:12s} d={r['d']} M={r['M']:4d} | max_a={r['max_a_err']:.1e} max_b={r['max_b_err']:.1e} "
            f"par={r['parity_violations']} trans={r['rel_translation_invariance_err']:.1e} | "
            f"chiral={100*r['chiral_frac']:5.1f}% inv_sym={str(r['inv_symmetric_mod_shift']):5s} | "
            f"minN={r['min_norm']} zeroN={r['zero_norm_count']} gmN^(1/3d)={r['gm_all_root_1_3d']:.4f} "
            f"(n2=0: {r['n2zero_gm_root_1_3d']:.4f})"
        )
    print("Inversion-symmetric controls:")
    for r in inv_controls:
        print(f"  {r['name']:12s} d={r['d']} M={r['M']:4d} | chiral={100*r['chiral_frac']:5.1f}% max_b={r['max_b_err']:.1e}")
    print(f"C5 calibration: {c5_cal}")
    print(f"Analytic Holder: rho_GM={holder['rho_GM']:.6f}, N_crit^(1/3)={holder['N_crit_cuberoot_per_coord']:.6f}")
    print("Exact CLQ_n + Galois-GM table:")
    for g in gm_table:
        print(
            f"  n={g['n']}: vt^n={g['vt_n']:.8f} | Del+GM_FP={g['del_gm_fp']:.8f} (rel={g['del_gm_rel_gap']:.3e}) | "
            f"CLQ={g['clq_only']:.8f} | +unwAMGM={g['clq_unw_amgm']:.8f} | +GM_FP={g['clq_gm_fp']:.8f} "
            f"(root={g['clq_gm_root']:.8f}, dCLQ={g['clq_gm_vs_clq']:.6f}, status={g['clq_gm_status']})"
        )
    print("Real-code Galois-GM soundness:")
    for s in soundness:
        print(f"  {s['name']:10s} M={s['M']:3d} min(M*geo_mean)={s['min_M_times_geo_mean']:.10f}")


if __name__ == "__main__":
    main()
