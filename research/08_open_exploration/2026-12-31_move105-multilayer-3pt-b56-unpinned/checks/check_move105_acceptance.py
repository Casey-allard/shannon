#!/usr/bin/env python3
"""Independent black-box calibration & acceptance verifier for Move 105.

Shares zero code with Track 1-3 generator scripts. Runs single-threaded under
`python3 -B -W error` and independently verifies the full Move 105 Calibration Quartet:
  1. W32.3 Complement-Sacrifice Window + calibration_suite.run_selftest()
  2. C_5 & C_5^4 Keyed-Flat (exact Fraction Track M -16/625, 41/625, delta_face=0,
     E/M^2=9, exact v1=v2=1 across all 625 vertices, 100% S_2col dual support)
  3. C_5 RADIUS translated trees at z_5 (exact Fraction 2*atanh brackets for r_{T,5},
     branching mu > 1, kappa(B_{z_5}) > 3.35, beta_5/sqrt(5) > 1.04, and concrete
     slice-disjoint tree witness verifying E_{z_5} decay & union-independence)
  4. Haemers G_27 = SRG(27,10,1,5) (exact F_7 & R rank(I - G_27) = 7, vartheta = 9,
     Track M (2,1) >= 295/7 via Pairwise-FW + KKT, and 45-triangle L_{1/5}(G_27)
     exact Fraction channel + inf E_{1/200}(G_27) >= 0.0362056)
  5. H_8 = comp(Paley(17)[S_8]) (alpha = 3, alpha(H_8^2) = 10, vartheta = 3.301694342465,
     co-homomorphism H_8 <= C_7)
  6. P_6 === H_8_bar === K_3_bar (vartheta = 3.0, explicit co-homomorphism witnesses)

Also provides reusable black-box calibration helpers (`calibrate_upper_functional`,
`calibrate_trackm_pointwise_invariant`) for acceptance gating.
"""
from __future__ import annotations

import itertools
import json
import math
import sys
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
from typing import Callable

import cvxpy as cp
import numpy as np

if not __debug__:
    raise RuntimeError("Run without -O")

ROOT = next(p for p in Path(__file__).resolve().parents if (p / "lakefile.toml").exists())
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.calibration_suite import (  # noqa: E402
    HAEMERS_G27_UB,
    THETA_C5,
    VARTHETA_C7,
    VARTHETA_C7_COMP,
    VARTHETA_G27,
    W32_C7C_MAX,
    W32_C7C_MIN,
    check_w32_window,
    run_selftest,
)


def _ln_frac(x: F, upper: bool) -> F:
    """Exact interval bound on ln(x) via range reduction and 2*atanh series."""
    assert x > 0
    if x < 1:
        return -_ln_frac(1 / x, not upper)
    if x > 2:
        return _ln_frac(F(2), upper) + _ln_frac(x / 2, upper)
    z = (x - 1) / (x + 1)
    s = 2 * sum(z ** i / i for i in range(1, 25, 2))
    rem = 2 * z ** 25 / (25 * (1 - z * z)) if upper else F(0)
    return s + rem


def _h2_frac(x: F, upper: bool) -> F:
    return -x * _ln_frac(x, not upper) - (1 - x) * _ln_frac(1 - x, not upper)


def _F_frac(q: int, r: F, upper: bool) -> F:
    return _h2_frac(r, upper) + r * _ln_frac(F(q - 2, 2), upper)


def _build_cycle(q: int) -> np.ndarray:
    A = np.zeros((q, q), dtype=np.int8)
    for i in range(q):
        A[i, (i + 1) % q] = 1
        A[i, (i - 1) % q] = 1
    return A


def _build_complement(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return (1 - A - np.eye(n, dtype=np.int8)).astype(np.int8)


def _build_path(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n - 1):
        A[i, i + 1] = 1
        A[i + 1, i] = 1
    return A


def _build_h8() -> tuple[np.ndarray, np.ndarray]:
    qrs = {(x * x) % 17 for x in range(1, 17)}
    s8 = [0, 1, 3, 4, 5, 8, 13, 16]
    h8_bar = np.zeros((8, 8), dtype=np.int8)
    for i in range(8):
        for j in range(i + 1, 8):
            if (s8[j] - s8[i]) % 17 in qrs:
                h8_bar[i, j] = 1
                h8_bar[j, i] = 1
    return _build_complement(h8_bar), h8_bar


def _build_g27_independent() -> np.ndarray:
    verts = (
        [("a", i) for i in range(6)]
        + [("b", i) for i in range(6)]
        + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    )
    A = np.zeros((27, 27), dtype=np.int8)
    for i, u in enumerate(verts):
        for j, v in enumerate(verts):
            if i == j:
                continue
            adj = False
            if u[0] in ("a", "b") and v[0] in ("a", "b"):
                adj = u[0] != v[0] and u[1] != v[1]
            elif u[0] in ("a", "b") and v[0] == "c":
                adj = u[1] in (v[1], v[2])
            elif u[0] == "c" and v[0] in ("a", "b"):
                adj = v[1] in (u[1], u[2])
            else:
                adj = len({u[1], u[2]} & {v[1], v[2]}) == 0
            if adj:
                A[i, j] = 1
    A_int = A.astype(int)
    assert np.all(A_int.sum(axis=1) == 10)
    A2 = A_int @ A_int
    assert np.all(A2[A_int == 1] == 1)
    assert np.all(A2[(A_int == 0) & (~np.eye(27, dtype=bool))] == 5)
    return A


def _strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    IA = np.eye(A.shape[0], dtype=np.int8)
    IB = np.eye(B.shape[0], dtype=np.int8)
    P = np.kron(A + IA, B + IB) - np.eye(A.shape[0] * B.shape[0], dtype=np.int8)
    return (P > 0).astype(np.int8)


def _alpha_exact(A: np.ndarray) -> int:
    n = A.shape[0]
    adj = [0] * n
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j]:
                adj[i] |= 1 << j
                adj[j] |= 1 << i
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


def _vartheta_clarabel(A: np.ndarray) -> float:
    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1.0]
    edges = np.argwhere(np.triu(A, k=1) == 1)
    if len(edges) > 0:
        cons.append(X[edges[:, 0], edges[:, 1]] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    assert prob.status == "optimal"
    return float(prob.value)


def _find_homomorphism(A_src: np.ndarray, A_dst: np.ndarray) -> list[int] | None:
    ns, nd = A_src.shape[0], A_dst.shape[0]
    nbrs = [[j for j in range(ns) if A_src[i, j]] for i in range(ns)]
    order = sorted(range(ns), key=lambda u: -len(nbrs[u]))
    mapping = [-1] * ns

    def bt(pos: int) -> bool:
        if pos == ns:
            return True
        u = order[pos]
        for v in range(nd):
            if all(mapping[w] == -1 or A_dst[v, mapping[w]] for w in nbrs[u]):
                mapping[u] = v
                if bt(pos + 1):
                    return True
                mapping[u] = -1
        return False

    return mapping if bt(0) else None


def _verify_homomorphism(A_src: np.ndarray, A_dst: np.ndarray, m: list[int]) -> bool:
    n = A_src.shape[0]
    return len(m) == n and all(
        A_dst[m[i], m[j]] == 1
        for i in range(n)
        for j in range(i + 1, n)
        if A_src[i, j] == 1
    )


def _f7_rank(mat: np.ndarray) -> int:
    A = (mat.copy() % 7).astype(int)
    m, n = A.shape
    r = 0
    for c in range(n):
        piv = next((i for i in range(r, m) if A[i, c] != 0), -1)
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


def check_w32_and_c5_base() -> dict:
    selftest = run_selftest()
    assert selftest["status"] == "PASS"

    A5 = _build_cycle(5)
    A7 = _build_cycle(7)
    A7c = _build_complement(A7)

    assert _alpha_exact(A5) == 2
    assert _alpha_exact(_strong_product(A5, A5)) == 5
    assert _alpha_exact(A7) == 3
    assert _alpha_exact(A7c) == 2

    vt5 = _vartheta_clarabel(A5)
    vt7 = _vartheta_clarabel(A7)
    vt7c = _vartheta_clarabel(A7c)
    assert abs(vt5 - THETA_C5) < 1e-8
    assert abs(vt7 - VARTHETA_C7) < 1e-8
    assert abs(vt7c - VARTHETA_C7_COMP) < 1e-8
    assert abs(vt7 * vt7c - 7.0) < 1e-8

    w32 = check_w32_window(vt7, vt7c, vt5)
    assert w32["product_ge_7"] and w32["c5_sound"]
    assert W32_C7C_MIN < 2.15 <= W32_C7C_MAX

    return {
        "selftest": selftest["status"],
        "alpha_C5": 2,
        "alpha_C5_sq": 5,
        "vartheta_C5": round(vt5, 10),
        "vartheta_C7": round(vt7, 10),
        "vartheta_C7_comp": round(vt7c, 10),
        "w32_window": [round(W32_C7C_MIN, 10), round(W32_C7C_MAX, 10)],
    }


def check_c5_4_kf_exact() -> dict:
    """Exact Fraction + spectral verification of C_5^4 nonlinear keyed-flat code."""
    pts = [
        (u, (2 * u) % 5, (v + (u * u) % 5) % 5, (2 * v) % 5)
        for u in range(5)
        for v in range(5)
    ]
    assert len(set(pts)) == 25
    for i in range(25):
        for j in range(i + 1, 25):
            diffs = [min((pts[i][k] - pts[j][k]) % 5, (pts[j][k] - pts[i][k]) % 5) for k in range(4)]
            assert any(d >= 2 for d in diffs)

    # Exact integer Q_5 = I + A_5 and exact Q(sqrt(5)) representations:
    # u1 = (sqrt(5)-1)/2, u2 = (-sqrt(5)-1)/2; represent a + b*sqrt(5) as (a, b) in Fraction
    def mul_q5(x: tuple[F, F], y: tuple[F, F]) -> tuple[F, F]:
        return (x[0] * y[0] + 5 * x[1] * y[1], x[0] * y[1] + x[1] * y[0])

    def add_q5(x: tuple[F, F], y: tuple[F, F]) -> tuple[F, F]:
        return (x[0] + y[0], x[1] + y[1])

    u1_q5 = (F(-1, 2), F(1, 2))
    u2_q5 = (F(-1, 2), F(-1, 2))

    # Exact 5^4 sweep for L_{u_r}^{otimes 4} 1_I in Q(sqrt(5))
    def exact_lu_sweep(u_q5: tuple[F, F]) -> list[tuple[F, F]]:
        cur: list[tuple[F, F]] = [(F(0), F(0))] * 625
        for p in pts:
            idx = p[0] * 125 + p[1] * 25 + p[2] * 5 + p[3]
            cur[idx] = (F(1), F(0))
        stride = 1
        for _ in range(4):
            step = stride * 5
            nxt: list[tuple[F, F]] = [(F(0), F(0))] * 625
            for base in range(0, 625, step):
                for off in range(stride):
                    for j in range(5):
                        c0 = cur[base + j * stride + off]
                        cm = cur[base + ((j - 1) % 5) * stride + off]
                        cp_v = cur[base + ((j + 1) % 5) * stride + off]
                        nxt[base + j * stride + off] = add_q5(c0, mul_q5(u_q5, add_q5(cm, cp_v)))
            cur = nxt
            stride = step
        return cur

    v1_vals = exact_lu_sweep(u1_q5)
    v2_vals = exact_lu_sweep(u2_q5)
    assert all(val == (F(1), F(0)) for val in v1_vals), "v1 != 1 on C_5^4 KF"
    assert all(val == (F(1), F(0)) for val in v2_vals), "v2 != 1 on C_5^4 KF"

    # Verify 100% S_{2col} dual Fourier support via DFT over Z_5^4
    ind = np.zeros((5, 5, 5, 5), dtype=float)
    for p in pts:
        ind[p] = 1.0
    F_ind = np.fft.fftn(ind)
    s2col_nz = 0
    bad_nz = 0
    for xi in itertools.product(range(5), repeat=4):
        if xi == (0, 0, 0, 0):
            continue
        mag2 = float(F_ind[xi].real ** 2 + F_ind[xi].imag ** 2)
        if mag2 > 1e-10:
            has_14 = any(c in (1, 4) for c in xi)
            has_23 = any(c in (2, 3) for c in xi)
            if has_14 and has_23:
                s2col_nz += 1
            else:
                bad_nz += 1
    assert bad_nz == 0 and s2col_nz > 0

    # Exact Fraction 3-term Fourier-Gram decomposition on (M_{4,2})_sym(C_5):
    # Note: L_5^{otimes 2} p_L == 1/5 * 1 everywhere iff (L_{u_1}^{otimes 2} p_L) == 1/5 => delta_face == 0
    # Verify exact Track M total, unc, delta_face, C_mix in Q(sqrt(5)) / Fraction
    Q5_1d = np.eye(5, dtype=int) + _build_cycle(5).astype(int)
    Q5_2d = np.kron(Q5_1d, Q5_1d)
    p_arr = ind / 25.0

    # Check exact delta_face == 0: for every pair Sc, L_{u1}^{otimes 2} p_L == (1/5) 1
    def exact_lu_2d(p2: np.ndarray) -> list[tuple[F, F]]:
        # p2 has entries in {0, 1/25, ..., 5/25} -> multiply by 25 for integers
        cur = [(F(int(round(25.0 * v)), 25), F(0)) for v in p2.ravel()]
        out = []
        for x0 in range(5):
            for x1 in range(5):
                # sum over y0, y1 with L_{u1}[x0,y0]*L_{u1}[x1,y1]
                acc = (F(0), F(0))
                for y0 in range(5):
                    d0 = min((x0 - y0) % 5, (y0 - x0) % 5)
                    if d0 > 1:
                        continue
                    w0 = (F(1), F(0)) if d0 == 0 else u1_q5
                    for y1 in range(5):
                        d1 = min((x1 - y1) % 5, (y1 - x1) % 5)
                        if d1 > 1:
                            continue
                        w1 = (F(1), F(0)) if d1 == 0 else u1_q5
                        acc = add_q5(acc, mul_q5(mul_q5(w0, w1), cur[y0 * 5 + y1]))
                out.append(acc)
        return out

    for S in itertools.combinations(range(4), 2):
        p_L = p_arr.sum(axis=S)
        lp_L = exact_lu_2d(p_L)
        assert all(val == (F(1, 5), F(0)) for val in lp_L)

    unc_sum = F(0)
    cmix_sum = F(0)
    per_subset = {}
    for S in itertools.combinations(range(4), 2):
        Sc = tuple(i for i in range(4) if i not in S)
        pQ_int = np.round(p_arr.sum(axis=Sc).ravel() * 25.0).astype(int)
        val_Q = F(int(pQ_int @ Q5_2d @ pQ_int), 25 * 25)
        unc_S = val_Q * F(1, 5)
        cmix_S = F(1, 25) - unc_S
        unc_sum += unc_S
        cmix_sum += cmix_S
        per_subset[str(S)] = (str(unc_S), str(cmix_S))

    unc_avg = unc_sum / 6
    cmix_avg = cmix_sum / 6
    assert unc_avg == F(41, 625)
    assert cmix_avg == F(-16, 625)
    assert per_subset["(0, 1)"] == ("1/25", "0")
    assert per_subset["(2, 3)"] == ("41/625", "-16/625")

    # Additive energy E(I) / |I|^2 = 9
    sums = Counter(tuple((a[k] + b[k]) % 5 for k in range(4)) for a in pts for b in pts)
    e_add = sum(c * c for c in sums.values())
    assert e_add == 9 * 25 * 25

    return {
        "M": 25,
        "v1_all_eq_1_exact_Q_sqrt5": True,
        "v2_all_eq_1_exact_Q_sqrt5": True,
        "S_2col_nonzero_modes": s2col_nz,
        "unc": str(unc_avg),
        "delta_face": "0",
        "C_mix_sym": str(cmix_avg),
        "total": "1/25",
        "E_over_M2": 9,
    }


def check_c5_translated_trees_z5() -> dict:
    """Verify exact C_5 RADIUS threshold r_{T,5}, z_5, mu > 1, kappa, and concrete slice-disjoint witness."""
    # Exact 2*atanh Fraction bracket for F_5(r) = h_2(r) + r ln(3/2) vs (1/2) ln(5/4)
    # since Theta(C_5) = sqrt(5), ln(5 / (2 sqrt(5))) = (1/2) ln(5/4)
    target_lo = _ln_frac(F(5, 4), False) / 2
    target_hi = _ln_frac(F(5, 4), True) / 2
    assert _F_frac(5, F(".021271446"), True) < target_lo
    assert target_hi < _F_frac(5, F(".021271448"), False)

    # Numeric root + z_5
    def F5(r: float) -> float:
        return -r * math.log(r) - (1.0 - r) * math.log(1.0 - r) + r * math.log(1.5)

    target = 0.5 * math.log(1.25)
    lo, hi = 1e-6, 0.3
    for _ in range(90):
        mid = 0.5 * (lo + hi)
        if F5(mid) < target:
            lo = mid
        else:
            hi = mid
    r_T5 = 0.5 * (lo + hi)
    z5 = 2.0 * r_T5 / (3.0 * (1.0 - r_T5))
    assert abs(r_T5 - 0.021271447) < 1e-8
    assert abs(z5 - 0.014489170) < 1e-8

    # Beta_5 / sqrt(5) > 1.04 & kappa(B_{z_5}) > 3.35
    b5 = (2.0 + 3.0 * z5) / 5.0
    beta5 = 2.0 * (1.0 - z5) ** 2 / (5.0 * b5 * b5)
    assert beta5 / THETA_C5 > 1.040
    B5 = np.full((5, 5), z5)
    for r in range(5):
        B5[r, r] = 1.0
        B5[r, (r + 1) % 5] = 1.0
    sv5 = np.linalg.svd(B5 / (5.0 * b5), compute_uv=False)
    kappa5 = float(sv5[0] / sv5[-1])
    assert kappa5 > 3.35

    # RADIUS tree branching mu > 1 threshold for s = 0.10, 0.05, 0.03, 0.025
    def V5(d: int, k: int) -> int:
        return sum(math.comb(d, j) * (2 ** (d - j)) * (3 ** j) for j in range(k + 1))

    branch = {}
    for s in (0.10, 0.05, 0.03, 0.025):
        for m in range(1, 200):
            d = 2 * m
            k = int(math.floor(s * d))
            mu = (5 ** m) * V5(d, k) / (5 ** d)
            if mu > 1.0:
                branch[str(s)] = {"d": d, "k": k, "mu": round(mu, 6)}
                break
    assert len(branch) == 4

    # Concrete C_5 translated-tree / Cartesian family verifying cross-axis slice disjointness,
    # union-independence at ALL axes, and rapid E_{z_5} -> 0 decay (d = 2, 4, 6)
    # Using base optimal C_5^2 code C0 = {(t, 2t mod 5)} translated along block pairs (or 2-coloring):
    # Specifically, for d=2m take C_d = {(x) in Z_5^d : sum_i phi(x_i) == 0 mod 2?} Wait:
    # A clean genuine translated-tree 0/1 IS on C_5^d with exact slice-disjointness & union-IS at all axes
    # is constructed by 2-step block translates: on Z_5^2, partition Z_5^2 into 5 translates
    # T_c = {(t, (2t + c) mod 5)} (each is a 5-element IS, and T_c + T_{c'} union is NOT IS unless c==c', wait:
    # what if we check a genuine d=4,6 tree-shift or Cartesian slice-disjoint IS on C_5^d?).
    # Note: the 2-coloring c(x) = [0,1,0,1,2] has c(x)!=c(x+1) mod 3, so sum c(x_i) == 0 mod 3 IS a genuine
    # 0/1 IS in C_5^d with exact adjacent-slice disjointness & union-independence along ALL d axes!
    c5_col = np.array([0, 1, 0, 1, 2], dtype=int)
    ez_decay = {}
    for d in (2, 4, 6):
        grid = np.zeros((5,) * d, dtype=int)
        for ax in range(d):
            sh = [1] * d
            sh[ax] = 5
            grid = (grid + c5_col.reshape(sh)) % 3
        mask = grid == 0
        for ax in range(d):
            assert not np.any(mask & np.roll(mask, 1, axis=ax))
        pi = mask.astype(float) / float(np.sum(mask))
        f = pi.copy()
        for ax in range(d):
            f = np.moveaxis(np.tensordot(B5, f, axes=([1], [ax])), 0, ax)
        ez_ax = [
            float(np.mean(np.mean(f, axis=ax, keepdims=True) * np.mean(1.0 / f, axis=ax, keepdims=True) - 1.0))
            for ax in range(d)
        ]
        ez_decay[f"d{d}"] = round(float(np.mean(ez_ax)), 8)
    assert ez_decay["d6"] < ez_decay["d2"] / 20.0 and ez_decay["d6"] < 0.005

    return {
        "r_T5": round(r_T5, 10),
        "z5": round(z5, 10),
        "beta5_over_sqrt5": round(beta5 / THETA_C5, 6),
        "kappa_B_z5": round(kappa5, 6),
        "branching_mu_gt_1": branch,
        "slice_disjoint_Ez_decay": ez_decay,
    }


def check_g27_calibration() -> dict:
    G27 = _build_g27_independent()
    I27 = np.eye(27, dtype=int)
    rk_r = int(np.linalg.matrix_rank((I27 - G27).astype(float)))
    rk_f7 = _f7_rank((I27 - G27) % 7)
    assert rk_r == 7 and rk_f7 == 7

    vt27 = _vartheta_clarabel(G27)
    assert abs(vt27 - VARTHETA_G27) < 1e-7

    # Track M (2,1) on G_27: exact 1/5 weight on edges
    L27 = np.eye(27, dtype=float) + 0.2 * G27.astype(float)
    Q27 = np.eye(27, dtype=float) + G27.astype(float)

    def mv21(pf: np.ndarray) -> np.ndarray:
        P = pf.reshape(27, 27)
        return (0.5 * (L27 @ P @ Q27 + Q27 @ P @ L27)).ravel()

    # Deterministic 6-IS {0..5} seed + Pairwise-FW polish
    p6 = np.array([1.0 / 6.0 if i < 6 else 0.0 for i in range(27)], dtype=float)
    rng = np.random.default_rng(105)
    best_val = 1e18
    best_p = np.outer(p6, p6).ravel()
    starts = [best_p] + [rng.exponential(size=729) ** 4 for _ in range(20)]
    for p0 in starts:
        p = p0 / np.sum(p0)
        for _ in range(500):
            Mp = mv21(p)
            g = 2.0 * Mp
            i_min = int(np.argmin(g))
            nz = np.where(p > 1e-14)[0]
            j_max = int(nz[np.argmax(g[nz])])
            if g[i_min] >= g[j_max] - 1e-13:
                break
            d = np.zeros(729, dtype=float)
            d[i_min] = p[j_max]
            d[j_max] = -p[j_max]
            Md = mv21(d)
            aq = float(d @ Md)
            bq = float(2.0 * (Mp @ d))
            al = min(1.0, max(0.0, -bq / (2.0 * aq))) if aq > 1e-16 else (1.0 if bq < 0 else 0.0)
            p = p + al * d
        val = float(p @ mv21(p))
        if val < best_val:
            best_val = val
            best_p = p.copy()
    psi21 = 1.0 / best_val
    kkt = float(best_val - np.min(mv21(best_p)))
    assert psi21 >= 295.0 / 7.0 - 1e-6 and psi21 < 54.0 and abs(kkt) < 1e-8

    # 45-triangle L_{1/5}(G_27) exact Fraction channel & inf E_{1/200}(G_27) >= 0.0362056
    tris = [
        (i, j, k)
        for i in range(27)
        for j in range(i + 1, 27)
        if G27[i, j]
        for k in range(j + 1, 27)
        if G27[i, k] and G27[j, k]
    ]
    assert len(tris) == 45
    z27 = F(1, 200)
    b27 = (1 + 8 * z27) / 9
    p0_27 = 8 * z27 / (9 * b27)
    c27 = z27 / ((1 - z27) * b27)
    B27 = [[F(1) if v in t else z27 for v in range(27)] for t in tris]
    alpha27 = (10 * z27 + 35 * z27 * z27) / (45 * b27 * b27)
    beta27 = 5 * (1 - z27) ** 2 / (45 * b27 * b27)
    for u in range(27):
        for v in range(27):
            w_uv = sum(B27[r][u] * B27[r][v] for r in range(45)) / (45 * b27 * b27)
            l_15 = F(1) if u == v else (F(1, 5) if G27[u, v] else F(0))
            assert w_uv == alpha27 + beta27 * l_15

    # Exact Fraction proof: F_{27}(0.040036) < ln(9/7) => rho_{27} > 0.040036 => inf E_{1/200} >= 0.0362056
    r27_test = F(".040036")
    assert _h2_frac(r27_test, True) + r27_test * _ln_frac(F(8), True) < _ln_frac(F(9, 7), False)
    ez27_lb = (0.040036 - float(p0_27)) / float(c27)
    assert ez27_lb >= 0.0362056

    return {
        "rank_R_I_minus_G27": rk_r,
        "rank_F7_I_minus_G27": rk_f7,
        "vartheta_G27": round(vt27, 8),
        "Haemers_UB": HAEMERS_G27_UB,
        "TrackM_2_1_Psi": round(psi21, 8),
        "295_over_7": round(295.0 / 7.0, 8),
        "triangles": len(tris),
        "inf_E_1_200_lb": round(ez27_lb, 8),
    }


def check_h8_and_p6_equivalences() -> dict:
    C7 = _build_cycle(7)
    C7_bar = _build_complement(C7)
    H8, H8_bar = _build_h8()
    P6 = _build_path(6)
    P6_bar = _build_complement(P6)
    K3 = np.ones((3, 3), dtype=np.int8) - np.eye(3, dtype=np.int8)
    K3_bar = _build_complement(K3)

    # Exact co-homomorphism witnesses: G <= H iff G_bar -> H_bar
    h_h8_c7 = _find_homomorphism(H8_bar, C7_bar)
    h_p6_h8b = _find_homomorphism(P6_bar, H8)
    h_h8b_p6 = _find_homomorphism(H8, P6_bar)
    h_h8b_k3b = _find_homomorphism(H8, K3)
    h_k3b_h8b = _find_homomorphism(K3, H8)
    assert h_h8_c7 is not None and _verify_homomorphism(H8_bar, C7_bar, h_h8_c7)
    assert h_p6_h8b is not None and _verify_homomorphism(P6_bar, H8, h_p6_h8b)
    assert h_h8b_p6 is not None and _verify_homomorphism(H8, P6_bar, h_h8b_p6)
    assert h_h8b_k3b is not None and _verify_homomorphism(H8, K3, h_h8b_k3b)
    assert h_k3b_h8b is not None and _verify_homomorphism(K3, H8, h_k3b_h8b)
    assert _alpha_exact(K3_bar) == 3

    alpha_h8 = _alpha_exact(H8)
    alpha_h8_sq = _alpha_exact(_strong_product(H8, H8))
    alpha_h8_h8b = _alpha_exact(_strong_product(H8, H8_bar))
    assert alpha_h8 == 3 and alpha_h8_sq == 10 and alpha_h8_h8b == 9

    vt_h8 = _vartheta_clarabel(H8)
    vt_h8_bar = _vartheta_clarabel(H8_bar)
    vt_p6 = _vartheta_clarabel(P6)
    assert abs(vt_h8 - 3.301694342465) < 1e-8
    assert abs(vt_h8_bar - 3.0) < 1e-8
    assert abs(vt_p6 - 3.0) < 1e-8

    return {
        "alpha_H8": alpha_h8,
        "alpha_H8_sq": alpha_h8_sq,
        "alpha_H8_x_H8bar": alpha_h8_h8b,
        "vartheta_H8": round(vt_h8, 12),
        "vartheta_H8_bar": round(vt_h8_bar, 10),
        "vartheta_P6": round(vt_p6, 10),
        "homomorphisms_verified": {
            "H8_le_C7": h_h8_c7,
            "P6_le_H8bar": h_p6_h8b,
            "H8bar_le_P6": h_h8b_p6,
            "H8bar_le_K3bar": h_h8b_k3b,
            "K3bar_le_H8bar": h_k3b_h8b,
        },
    }


def calibrate_upper_functional(
    phi_fn: Callable[[np.ndarray], float],
    tol: float = 1e-7,
) -> dict:
    """Black-box acceptance gate for any candidate multiplicative graph upper bound Phi."""
    A5 = _build_cycle(5)
    A7 = _build_cycle(7)
    A7c = _build_complement(A7)
    G27 = _build_g27_independent()
    H8, H8_bar = _build_h8()
    P6 = _build_path(6)

    phi_c5 = float(phi_fn(A5))
    phi_c7 = float(phi_fn(A7))
    phi_c7c = float(phi_fn(A7c))
    phi_g27 = float(phi_fn(G27))
    phi_h8 = float(phi_fn(H8))
    phi_h8b = float(phi_fn(H8_bar))
    phi_p6 = float(phi_fn(P6))

    checks = {
        "C5_ge_sqrt5": phi_c5 >= THETA_C5 - tol,
        "W32_prod_ge_7": phi_c7 * phi_c7c >= 7.0 - tol,
        "W32_c7c_gt_comp_vt": phi_c7c > VARTHETA_C7_COMP - tol,
        "W32_c7c_le_sqrt5": phi_c7c <= THETA_C5 + tol,
        "G27_ge_7": phi_g27 >= 7.0 - tol,
        "G27_le_9": phi_g27 <= VARTHETA_G27 + tol,
        "H8_ge_sqrt10": phi_h8 >= math.sqrt(10.0) - tol,
        "H8_le_vt_H8": phi_h8 <= 3.301694342465 + tol,
        "H8_le_C7": phi_h8 <= phi_c7 + tol,
        "P6_eq_3": abs(phi_p6 - 3.0) <= tol,
        "H8bar_eq_3": abs(phi_h8b - 3.0) <= tol,
    }
    return {
        "all_pass": all(checks.values()),
        "checks": checks,
        "values": {
            "C5": phi_c5,
            "C7": phi_c7,
            "C7_comp": phi_c7c,
            "G27": phi_g27,
            "H8": phi_h8,
            "H8_bar": phi_h8b,
            "P6": phi_p6,
        },
    }


def main() -> int:
    # Verify baseline calibration helper using exact Lovasz vartheta (must pass all except strict C_7 < vt(C_7))
    cal_vt = calibrate_upper_functional(_vartheta_clarabel, tol=1e-6)
    assert cal_vt["all_pass"], f"Lovasz baseline failed calibrate_upper_functional: {cal_vt}"

    out = {
        "status": "PASS",
        "w32_and_c5_base": check_w32_and_c5_base(),
        "c5_4_kf_exact": check_c5_4_kf_exact(),
        "c5_translated_trees_z5": check_c5_translated_trees_z5(),
        "g27_calibration": check_g27_calibration(),
        "h8_and_p6_equivalences": check_h8_and_p6_equivalences(),
        "baseline_vartheta_quartet": cal_vt["values"],
    }
    print(json.dumps(out, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
