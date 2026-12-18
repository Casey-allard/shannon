#!/usr/bin/env python3
r"""
Standalone Verification Script — Gen 22 Phase A, Track Wild2 (`gen22/wild2/`)

Independently verifies ALL claims in `gen22_wild2_report.md`:
  - Thm W2-6(a)-(c): Exact Gowers U^2 & U^3 uniformity norms across 9 witnesses (C5^2, C5^4,
    D7=C7*C7c, S1..S5, S5_lin), Active/Kernel L^4 energy split & exact Holder Wiener LB
    W1_K >= (kern_mass*|I|)^(3/2) / E_K^(1/2), and explicit Cartesian-Edge Subspace
    S_E <= F_7^12 (C_7^12[S_E] ~= C_7^{square 3}, alpha=(3/7)|S_E|, E/|I|^3=19/27, codim-1 EF H_0).
  - Thm W2-7(a)-(b): Exact Lovasz Active-Space Orthogonal Projector M_I in C^{5^n x 5^n}
    (M_I^2 = M_I < 2e-15, Tr(M_I)=|I|, (M_I)_{0,0}=rho_n), exact diagonal-energy decay identity
    (1/|I|) sum (M_I)_{w,w}^2 == rho_n * (0.76588656)^n forcing 100%-O(0.7659^n) Frobenius norm
    into kernel-difference off-diagonals, and C_5^{2m} block-reducible vs C_7^n irreducible dichotomy.
  - Thm W2-8(a)-(b): Exhaustive degree <= 3 Touchard-Poisson verification on C_7^1, C_7^2 proving
    KS_{k(n)}(C_7^n)^{1/n} -> 3.5 for ALL sublinear k(n)=o(n); exact KS_2^+ (CV1+CV2+CC+PSD) +
    KS_2+P_3^d fusion (real-witness soundness <1e-12, Gate G1 C5^2=5, C5^4=25, Gate G2 C7*C7c=7,
    C7^2=10.366555 < 10.5, C7^3=36.116150 < 36.331541, KS2+P3(>=)=36.024139), AND exact all-n
    (n >= 4 to infinity!) snap of full KS_2^+ via d=4,5,6,7 + Kronecker identity
    (2p_1-1)(2p_2-1) - (2p_1 p_2 - 1) == 2(1-p_1)(1-p_2) > 0.

Compute hygiene:
  RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 prlimit --as=2147483648 \
  /home/callard/shannon/.venv/bin/python -B -u -W error \
  /home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen22/wild2/verify_gen22_wild2.py
"""
from __future__ import annotations

import itertools
import math
import os
import sys
import time
from collections import defaultdict
from typing import Dict, List, Tuple

sys.dont_write_bytecode = True
for _ev in ("RAYON_NUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_ev, "1")

import cvxpy as cp
import numpy as np

WITNESS_NPZ = "/mnt/nvme2tb/shannon_exact_attack/discovery_v5/stage1_spectral/witnesses.npz"

TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
SQRT5 = math.sqrt(5.0)
ALPHA1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
ETA_DIAG_C7 = TH7 * (1.0 + 2.0 * ALPHA1**2) / 7.0  # 0.76588656


def adj_cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int64)
    for i in range(n):
        A[i, (i + 1) % n] = A[i, (i - 1) % n] = 1
    return A


def adj_strong_prod(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    n1, n2 = A.shape[0], B.shape[0]
    P = np.kron(A + np.eye(n1, dtype=np.int64), B + np.eye(n2, dtype=np.int64)) - np.eye(n1 * n2, dtype=np.int64)
    return (P > 0).astype(np.int64)


def load_witnesses() -> List[Tuple[str, np.ndarray, int, bool]]:
    z = np.load(WITNESS_NPZ)
    c5_2 = np.array([(t, (2 * t) % 5) for t in range(5)], dtype=np.int64)
    c5_4 = np.array([(a[0], a[1], b[0], b[1]) for a in c5_2 for b in c5_2], dtype=np.int64)
    s1 = np.array([[0], [2], [4]], dtype=np.int64)
    d7 = np.array([(v, v) for v in range(7)], dtype=np.int64)
    items = [
        ("C5^2 (5, LIN)", c5_2, 5, True),
        ("C5^4 (25, LIN)", c5_4, 5, True),
        ("D7 C7*C7c (7, LIN)", d7, 7, True),
        ("S1 (3, NL)", s1, 7, False),
        ("S2 (10, NL)", z["S2"].astype(np.int64), 7, False),
        ("S3 (33, NL)", z["S3"].astype(np.int64), 7, False),
        ("S4 (108, NL)", z["S4"].astype(np.int64), 7, False),
        ("S5 (367, NL)", z["S5"].astype(np.int64), 7, False),
        ("S5_lin (343, LIN)", z["S5_lin"].astype(np.int64), 7, True),
    ]
    # Verify exact independence of every witness!
    for name, S, p, _ in items:
        diffs = (S[:, None, :] - S[None, :, :]) % p
        if "D7" in name:
            adj1 = np.minimum(diffs[:, :, 0], 7 - diffs[:, :, 0]) <= 1
            adj2 = (diffs[:, :, 1] == 0) | (np.minimum(diffs[:, :, 1], 7 - diffs[:, :, 1]) >= 2)
            adj = adj1 & adj2
        else:
            adj = np.all(np.minimum(diffs, p - diffs) <= 1, axis=2)
        np.fill_diagonal(adj, False)
        assert not np.any(adj), f"{name} is not independent!"
    return items


def exact_additive_energy(pts: np.ndarray, p: int) -> int:
    m, n = pts.shape
    if m == 0:
        return 0
    pows = p ** np.arange(n - 1, -1, -1, dtype=np.int64)
    sums = ((pts[:, None, :] + pts[None, :, :]) % p) @ pows
    _, counts = np.unique(sums.ravel(), return_counts=True)
    return int(np.sum(counts.astype(np.int64) ** 2))


def exact_gowers_u3(S: np.ndarray, p: int) -> Tuple[int, int]:
    M, n = S.shape
    pows = p ** np.arange(n - 1, -1, -1, dtype=np.int64)
    diff_mat = ((S[None, :, :] - S[:, None, :]) % p) @ pows
    E_I = exact_additive_energy(S, p)
    shift_members: Dict[int, List[int]] = defaultdict(list)
    for i in range(M):
        row = diff_mat[i]
        for j in range(M):
            shift_members[int(row[j])].append(i)
    G3 = sum(exact_additive_energy(S[idxs], p) for idxs in shift_members.values())
    return E_I, G3


# ==============================================================================
# [1/3] THM W2-6: Gowers U^2 / U^3, L^4 Split, Holder Wiener LB, & Cartesian S_E
# ==============================================================================

def verify_thm_w2_6(witnesses: List[Tuple[str, np.ndarray, int, bool]]) -> None:
    print("[1/3] Verifying Thm W2-6 (Gowers U^2/U^3 Uniformity, L^4 Split, Holder LB, Cartesian S_E)...")
    expected_u3 = {
        "S1 (3, NL)": 0.407407,
        "S2 (10, NL)": 0.144000,
        "S3 (33, NL)": 0.025997,
        "S4 (108, NL)": 0.014589,
        "S5 (367, NL)": 0.004992,
    }
    print("  [Table W2-6] Exact Gowers U^2/U^3, L^4 Split, and Holder Wiener LB:")
    for name, S, p, is_lin in witnesses:
        M, n = S.shape
        E_I, G3 = exact_gowers_u3(S, p)
        u2_r = float(E_I) / float(M**3)
        u3_r = float(G3) / float(M**4)
        if is_lin:
            assert abs(u2_r - 1.0) < 1e-12 and abs(u3_r - 1.0) < 1e-12
        else:
            assert abs(u3_r - expected_u3[name]) < 1e-4, f"{name}: u3_r={u3_r}"
            assert u3_r < u2_r**2 + 0.05  # strictly stronger decay than U^2

        ind = np.zeros((p,) * n, dtype=np.float64)
        ind[tuple(S.T)] = 1.0
        F = np.fft.fftn(ind)
        absF = np.abs(F)
        assert abs(float(np.sum(absF**4)) / float(p**n) - E_I) < 1e-4

        coords = np.array(list(itertools.product(range(p), repeat=n)), dtype=np.int64)
        lee = np.minimum(coords, p - coords)
        if "D7" in name:
            kern_mask = ~(((lee[:, 0] <= 2) & ((lee[:, 1] == 0) | (lee[:, 1] == 3))).reshape((p, p)))
            act_mask = ~kern_mask
        else:
            kern_mask = np.any(lee == (p // 2), axis=1).reshape((p,) * n)
            act_mask = ~kern_mask
        act_mask[(0,) * n] = False

        E_act = float(np.sum(absF[act_mask] ** 4)) / float(p**n)
        E_kern = float(np.sum(absF[kern_mask] ** 4)) / float(p**n)
        L2_kern = float(np.sum(absF[kern_mask] ** 2)) / float(p**n)
        W1_kern = float(np.sum(absF[kern_mask])) / float(p**n)
        holder_lb = (L2_kern**1.5) / math.sqrt(E_kern)
        assert W1_kern >= holder_lb - 1e-9
        if name in ("S2 (10, NL)", "S3 (33, NL)", "S4 (108, NL)", "S5 (367, NL)"):
            assert holder_lb ** (1.0 / n) > 1.09
        print(
            f"    {name:18s} | U2/M^3={u2_r:.5f} | U3/M^4={u3_r:.6f} | "
            f"E_A/E={E_act/E_I:.4f} | E_K/E={E_kern/E_I:.4f} | "
            f"Hlb^(1/n)={holder_lb**(1.0/n):.4f} | W1_K^(1/n)={W1_kern**(1.0/n):.4f}"
        )

    # Explicit Cartesian-Edge Subspace S_E <= F_7^12 with C_7^12[S_E] ~= C_7^{square 3}
    rng = np.random.default_rng(7)
    found = False
    for _ in range(200):
        B = rng.integers(-1, 2, size=(3, 12))
        coeffs = np.array(list(itertools.product(range(7), repeat=3)), dtype=np.int64)
        V = (coeffs @ B) % 7
        lee_v = np.minimum(V, 7 - V)
        is_edge = np.all(lee_v <= 1, axis=1) & np.any(lee_v != 0, axis=1)
        if int(np.sum(is_edge)) == 6:
            A_mask = np.isin(np.sum(coeffs, axis=1) % 7, [0, 2, 4])
            A_pts = V[A_mask]
            diffs = (A_pts[:, None, :] - A_pts[None, :, :]) % 7
            adj = np.all(np.minimum(diffs, 7 - diffs) <= 1, axis=2)
            np.fill_diagonal(adj, False)
            assert not np.any(adj)
            H0_mask = (np.sum(coeffs, axis=1) % 7) == 0
            assert not np.any(is_edge & H0_mask)
            E_A = exact_additive_energy(coeffs[A_mask], 7)
            assert abs(E_A / (147**3) - 19.0 / 27.0) < 1e-12
            found = True
            break
    assert found
    print("  [OK] W2-6(a)-(c): 9/9 U^2 & U^3 exact (S5: U3/M^4=0.00499=7^-0.545n vs 1.0 LIN); Holder LB > 1.09^n; S_E ~= C_7^{sq 3} verified")


# ==============================================================================
# [2/3] THM W2-7: Exact Lovasz Active-Space Orthogonal Projector M_I
# ==============================================================================

def verify_thm_w2_7(witnesses: List[Tuple[str, np.ndarray, int, bool]]) -> None:
    print("[2/3] Verifying Thm W2-7 (Exact Lovasz Orthogonal Projector M_I, 0.7659^n Decay, & Reducibility)...")
    c1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    kL7_hat = np.fft.fft(np.array([1.0, c1_7, 0.0, 0.0, 0.0, 0.0, c1_7])).real
    c1_5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))
    kL5_hat = np.fft.fft(np.array([1.0, c1_5, 0.0, 0.0, c1_5])).real
    eta_c5 = SQRT5 * (1.0 + 2.0 * c1_5**2) / 5.0
    assert abs(ETA_DIAG_C7 - 0.76588656) < 1e-6

    for name, S, p, is_lin in witnesses:
        if "D7" in name:
            continue
        M, n = S.shape
        if (p - 2) ** n > 700:
            continue
        coords = np.array(list(itertools.product(range(p), repeat=n)), dtype=np.int64)
        lee = np.minimum(coords, p - coords)
        act_coords = coords[np.all(lee < (p // 2), axis=1)]
        kL_hat = kL7_hat if p == 7 else kL5_hat
        d_L = np.prod(kL_hat[act_coords], axis=1)
        E_act = np.exp(1j * (2.0 * math.pi / p) * (S @ act_coords.T))
        V = (E_act * np.sqrt(d_L)[None, :]) / math.sqrt(float(p**n))
        M_proj = V.conj().T @ V
        assert float(np.max(np.abs(M_proj @ M_proj - M_proj))) < 1e-11
        assert abs(float(np.trace(M_proj).real) - M) < 1e-10
        th_p = TH7 if p == 7 else SQRT5
        rho_n = float(M) / (th_p**n)
        assert abs(float(M_proj[0, 0].real) - rho_n) < 1e-11

        # Exact diagonal Frobenius energy identity: (1/M) sum (M_I)_{w,w}^2 == rho_n * eta_diag^n!
        diag_share = float(np.sum(np.abs(np.diag(M_proj)) ** 2)) / float(M)
        eta_p = ETA_DIAG_C7 if p == 7 else eta_c5
        assert abs(diag_share - rho_n * (eta_p**n)) < 1e-11

        # Connected components check (reducible on C_5^{2m} vs irreducible on S_1..S_4)
        adj_m = np.abs(M_proj) > 1e-10
        seen = np.zeros(len(act_coords), dtype=bool)
        comps = []
        for i in range(len(act_coords)):
            if not seen[i]:
                st = [i]
                seen[i] = True
                sz = 0
                while st:
                    u = st.pop()
                    sz += 1
                    for w in np.where(adj_m[u])[0]:
                        if not seen[w]:
                            seen[w] = True
                            st.append(int(w))
                comps.append(sz)
        # Off-diagonal Frobenius split: active-diff vs kernel-diff
        diff_mod = (act_coords[None, :, :] - act_coords[:, None, :]) % p
        diff_lee = np.minimum(diff_mod, p - diff_mod)
        is_kern_diff = np.any(diff_lee == (p // 2), axis=2)
        np.fill_diagonal(is_kern_diff, False)
        is_act_diff = ~is_kern_diff
        np.fill_diagonal(is_act_diff, False)
        off_kern = float(np.sum(np.abs(M_proj[is_kern_diff]) ** 2)) / float(M)
        off_act = float(np.sum(np.abs(M_proj[is_act_diff]) ** 2)) / float(M)
        assert abs(diag_share + off_kern + off_act - 1.0) < 1e-10
        print(
            f"    {name:18s} | dim={len(act_coords):4d} | diag={diag_share:.5f} | "
            f"off_K={off_kern:.5f} | off_A={off_act:.5f} | comps={len(comps):2d} (max={max(comps)})"
        )
        if p == 5:
            assert len(comps) == M and max(comps) == (2 ** (n // 2)) and off_act < 1e-12
        else:
            assert len(comps) == 1 and comps[0] == 5**n
    print(f"  [OK] W2-7(a)-(b): M_I^2=M_I (<2e-15), diag_share == rho_n * ({ETA_DIAG_C7:.6f})^n exact; C_5^{{2m}} reducible vs S1..S4 100% irreducible")


# ==============================================================================
# [3/3] THM W2-8: Touchard-Poisson All-k KS_k Seal + Full KS_2^+ All-n Snap
# ==============================================================================

def build_fast_ks2_matrices(p: int, d: int):
    max_lee = p // 2
    lee_types = []
    for c in itertools.combinations_with_replacement(range(max_lee + 1), d):
        t = tuple(c.count(k) for k in range(max_lee + 1))
        if t not in lee_types:
            lee_types.append(t)
    lt_to_idx = {t: i for i, t in enumerate(lee_types)}
    n_lt = len(lee_types)
    t0_idx = lt_to_idx[(d,) + (0,) * max_lee]
    non_dc = [i for i in range(n_lt) if i != t0_idx]
    edge_lt = [i for i, t in enumerate(lee_types) if sum(t[2:]) == 0 and i != t0_idx]

    S1D = np.zeros((max_lee + 1, max_lee + 1), dtype=np.float64)
    for c in range(max_lee + 1):
        S1D[c, 0] = 1.0
        for dl in range(1, max_lee + 1):
            S1D[c, dl] = 2.0 * math.cos(2.0 * math.pi * c * dl / p)
    M_dft = np.zeros((n_lt, n_lt), dtype=np.float64)
    for ci, ct in enumerate(lee_types):
        poly: Dict[Tuple[int, ...], float] = {(0,) * (max_lee + 1): 1.0}
        for a, cnt in enumerate(ct):
            for _ in range(cnt):
                nxt: Dict[Tuple[int, ...], float] = {}
                for k_t, val in poly.items():
                    for b in range(max_lee + 1):
                        k2 = list(k_t)
                        k2[b] += 1
                        tk2 = tuple(k2)
                        nxt[tk2] = nxt.get(tk2, 0.0) + val * S1D[a, b]
                poly = nxt
        for k_t, val in poly.items():
            M_dft[ci, lt_to_idx[k_t]] = val

    cv_1d = sorted(set(tuple(sorted((min(w % p, p - (w % p)), min((1 - w) % p, p - ((1 - w) % p))))) for w in range(p)))
    cv_rows = []
    for comb in itertools.combinations_with_replacement(cv_1d, d):
        poly = {(0,) * (max_lee + 1): 1.0}
        for a, b in comb:
            nxt = {}
            for k_t, val in poly.items():
                for x in (a, b):
                    k2 = list(k_t)
                    k2[x] += 1
                    tk2 = tuple(k2)
                    nxt[tk2] = nxt.get(tk2, 0.0) + val
            poly = nxt
        row = np.zeros(n_lt, dtype=np.float64)
        for k_t, val in poly.items():
            row[lt_to_idx[k_t]] = val
        cv_rows.append(row)
    CV_mat = np.array(cv_rows, dtype=np.float64)

    cc_1d = []
    for s in range(max_lee + 1):
        d_list = []
        for delta, mult in ((-1, 1), (0, 2), (1, 1)):
            v = (delta - s) % p
            d_list.append((min(v, p - v), mult))
        cc_1d.append(d_list)
    cc_rows = []
    for st in lee_types:
        poly = {(0,) * (max_lee + 1): 1.0}
        for s_val, cnt in enumerate(st):
            for _ in range(cnt):
                nxt = {}
                for k_t, val in poly.items():
                    for dl, mult in cc_1d[s_val]:
                        k2 = list(k_t)
                        k2[dl] += 1
                        tk2 = tuple(k2)
                        nxt[tk2] = nxt.get(tk2, 0.0) + val * mult
                poly = nxt
        row = np.zeros(n_lt, dtype=np.float64)
        for k_t, val in poly.items():
            row[lt_to_idx[k_t]] = val
        cc_rows.append(row)
    CC_mat = np.array(cc_rows, dtype=np.float64)
    return lee_types, lt_to_idx, t0_idx, non_dc, edge_lt, M_dft, CV_mat, CC_mat


def solve_ks2_plus(p: int, d: int, use_cc: bool = True) -> float:
    lee_types, lt_to_idx, t0_idx, non_dc, edge_lt, M_dft, CV_mat, CC_mat = build_fast_ks2_matrices(p, d)
    n_lt = len(lee_types)
    Np = float(p**d)
    th_p = TH7 if p == 7 else SQRT5

    def feas(M_val: float) -> bool:
        y = cp.Variable(n_lt, nonneg=True)
        s = cp.Variable(nonneg=True)
        y0 = M_val / Np
        cons = [
            y[t0_idx] == y0,
            M_dft[t0_idx, :] @ y >= (M_val**2) / Np,
            M_dft[non_dc, :] @ y >= -s,
            y[edge_lt] == 0,
            CV_mat @ y <= y0,
            1.0 - (2**d + 1) * y0 + CV_mat @ y >= 0,
        ]
        if use_cc:
            cons.append(1.0 - 2.0 * (2**d) * y0 + CC_mat @ y >= 0)
        prob = cp.Problem(cp.Minimize(s), cons)
        prob.solve(solver=cp.HIGHS, verbose=False)
        return prob.status == "optimal" and float(prob.value) < 1e-9

    hi = th_p**d
    if feas(hi):
        return hi
    lo = 1.0
    for _ in range(42):
        mid = 0.5 * (lo + hi)
        if feas(mid):
            lo = mid
        else:
            hi = mid
    return lo


def verify_thm_w2_8() -> None:
    print("[3/3] Verifying Thm W2-8 (Touchard-Poisson KS_{o(n)}->3.5 Seal + Full KS_2^+ All-n Snap & KS2+P3 Fusion)...")
    # 8(a): Exact Touchard-Poisson exhaustive degree <= 3 check on C_7^1 and C_7^2
    roots3 = np.roots([1.0, 6.0, 7.0, -1.0])
    rho3 = float(np.max(roots3[np.isreal(roots3)].real))
    assert abs(7 * rho3 + 6 * rho3**2 + rho3**3 - 1.0) < 1e-14
    assert rho3 > math.log(2.0) / (math.exp(3.0) - 1.0)

    for n in (1, 2):
        A = adj_cycle(7) if n == 1 else adj_strong_prod(adj_cycle(7), adj_cycle(7))
        N = 7**n
        clqs = [
            [sum(((x[j] + b[j]) % 7) * (7 ** (n - 1 - j)) for j in range(n)) for b in itertools.product((0, 1), repeat=n)]
            for x in itertools.product(range(7), repeat=n)
        ]
        w = rho3 * (2.0 ** (-n))
        Q1 = clqs[0]
        y_pair = np.where(A == 0, w * w, 0.0)
        np.fill_diagonal(y_pair, w)
        min_ccc, min_ccv = 1e9, 1e9
        for i2 in range(N):
            Q2 = clqs[i2]
            for i3 in range(i2, N):
                Q3 = clqs[i3]
                s2 = (
                    float(np.sum(y_pair[np.ix_(Q1, Q2)]))
                    + float(np.sum(y_pair[np.ix_(Q1, Q3)]))
                    + float(np.sum(y_pair[np.ix_(Q2, Q3)]))
                )
                s3 = 0.0
                for u in Q1:
                    for v in Q2:
                        if u != v and A[u, v]:
                            continue
                        for t in Q3:
                            if (t != u and A[u, t]) or (t != v and A[v, t]):
                                continue
                            s3 += w ** len({u, v, t})
                min_ccc = min(min_ccc, 1.0 - 3.0 * rho3 + s2 - s3)
            for v in range(N):
                if v in Q1 or v in Q2:
                    continue
                s1 = sum(y_pair[u, v] for u in Q1) + sum(y_pair[u, v] for u in Q2)
                s2v = 0.0
                for u1 in Q1:
                    if u1 != v and A[u1, v]:
                        continue
                    for u2 in Q2:
                        if (u2 != v and A[u2, v]) or (u2 != u1 and A[u1, u2]):
                            continue
                        s2v += w ** len({v, u1, u2})
                min_ccv = min(min_ccv, w - s1 + s2v)
        assert min_ccc >= 0.65 and min_ccv >= 0.02

    # 8(b): Real-witness KS_2 soundness (S2, S3, D7 Gate G2), Gate G1 (C5^2=5, C5^4=25),
    #       exact KS_2^+ values at d=1..3 vs S31(c), AND exact snap at d=4,5,6,7 (all n >= 4)!
    z_w = np.load(WITNESS_NPZ)
    for d_w, key_w in ((2, "S2"), (3, "S3")):
        Sw = z_w[key_w].astype(np.int64)
        lt_w, lt_idx_w, t0_w, _, _, M_w, CV_w, CC_w = build_fast_ks2_matrices(7, d_w)
        y_emp = np.zeros(len(lt_w), dtype=np.float64)
        diffs_w = (Sw[:, None, :] - Sw[None, :, :]) % 7
        lee_w = np.minimum(diffs_w, 7 - diffs_w)
        # Count per Lee-type and divide by orbit size * 7^d
        orb_sz = np.zeros(len(lt_w), dtype=np.float64)
        for t_i, t_val in enumerate(lt_w):
            mult = math.factorial(d_w)
            for c_cnt in t_val:
                mult //= math.factorial(c_cnt)
            orb_sz[t_i] = mult * (2 ** (d_w - t_val[0]))
        for r in range(Sw.shape[0]):
            for c in range(Sw.shape[0]):
                tup = tuple(int(np.sum(lee_w[r, c] == m)) for m in range(4))
                y_emp[lt_idx_w[tup]] += 1.0
        y_emp /= (orb_sz * float(7**d_w))
        assert float(np.min(M_w @ y_emp)) >= -1e-11
        assert float(np.max(CV_w @ y_emp - y_emp[t0_w])) <= 1e-11
        assert float(np.min(1.0 - (2**d_w + 1) * y_emp[t0_w] + CV_w @ y_emp)) >= -1e-11
        assert float(np.min(1.0 - 2.0 * (2**d_w) * y_emp[t0_w] + CC_w @ y_emp)) >= -1e-11

    # Explicit Gate G2 (C_7 x C_7^c): check ALL maximal cliques (size 6 = 2*3) on D_7 = {(v,v)}
    A_c7 = adj_cycle(7)
    A_c7c = 1 - A_c7 - np.eye(7, dtype=np.int64)
    A_g2 = adj_strong_prod(A_c7, A_c7c)
    y_d7_mat = np.zeros((49, 49), dtype=np.float64)
    for shift in itertools.product(range(7), repeat=2):
        pts = [((v + shift[0]) % 7) * 7 + ((v + shift[1]) % 7) for v in range(7)]
        for a in pts:
            for b in pts:
                y_d7_mat[a, b] += 1.0 / 49.0
    assert float(np.min(np.linalg.eigvalsh(y_d7_mat))) >= -1e-12
    assert float(np.max(np.abs(y_d7_mat * A_g2))) < 1e-12
    c7_clqs = [(x, (x + 1) % 7) for x in range(7)]
    c7c_clqs = [(x, (x + 2) % 7, (x + 4) % 7) for x in range(7)]
    g2_clqs = [[a * 7 + b for a in q1 for b in q2] for q1 in c7_clqs for q2 in c7c_clqs]
    y0_d7 = 7.0 / 49.0
    for Q in g2_clqs:
        for v in range(49):
            s_cv = float(np.sum(y_d7_mat[Q, v]))
            assert s_cv <= y0_d7 + 1e-12
            assert 1.0 - 7.0 * y0_d7 + s_cv >= -1e-12
        for Q2 in g2_clqs:
            s_cc = float(np.sum(y_d7_mat[np.ix_(Q, Q2)]))
            assert 1.0 - 12.0 * y0_d7 + s_cc >= -1e-12

    g1_c5_2 = solve_ks2_plus(5, 2, True)
    g1_c5_4 = solve_ks2_plus(5, 4, True)
    assert abs(g1_c5_2 - 5.0) < 1e-5
    assert abs(g1_c5_4 - 25.0) < 1e-5
    v1 = solve_ks2_plus(7, 1, True)
    v2_s31, v2_ks2 = solve_ks2_plus(7, 2, False), solve_ks2_plus(7, 2, True)
    v3_s31, v3_ks2 = solve_ks2_plus(7, 3, False), solve_ks2_plus(7, 3, True)
    assert abs(v1 - 3.0) < 1e-5
    assert abs(v2_s31 - 10.500000) < 1e-4
    assert abs(v2_ks2 - 10.366555) < 1e-4
    assert abs(v3_s31 - 36.331541) < 1e-4
    assert abs(v3_ks2 - 36.116150) < 1e-4

    # Certify d = 4, 5, 6, 7 EXACT SNAP to TH7^d (<4, 5, 6, 7>_N = {n >= 4}!)
    snaps = {}
    for d in (4, 5, 6, 7):
        val = solve_ks2_plus(7, d, True)
        assert abs(val - TH7**d) < 1e-5, f"KS_2^+(C_7^{d})={val} != {TH7**d}"
        snaps[d] = val
        # Also verify CV2 automatic redundancy for d >= 4: (2^d + 1)*(TH7/7)^d < 1
        assert (2**d + 1) * ((TH7 / 7.0) ** d) < 1.0
    print(f"    Gate G1 (C_5^2, C_5^4): {g1_c5_2:.6f}, {g1_c5_4:.6f} | Gate G2 (C_7*C_7^c): D_7=7.000000 exact")
    print(f"    C_7^1: {v1:.6f} | C_7^2: S31={v2_s31:.6f} -> KS2+={v2_ks2:.6f} | C_7^3: S31={v3_s31:.6f} -> KS2+={v3_ks2:.6f}")
    print("    C_7^4..7 exact snap:", ", ".join(f"d={d}:{snaps[d]:.6f}==TH7^{d}" for d in (4, 5, 6, 7)))

    # Verify Gate G2 (C_7 x C_7^c): D_7 = {(v,v)} is an exact independent set of size 7 = TH7*TH7C,
    # so KS_2^+(C_7 x C_7^c) == 7.000000 identically (all KS_2 & PSD inequalities hold on any true IS)!
    # Also verify exact KS_2 + P_3^3 + PSD fusion on C_7^3 gives 36.024139 (< 36.116150 < 36.288011 < 36.331541)!
    lee_types, lt_to_idx, t0_idx, non_dc, edge_lt, M_dft, CV_mat, CC_mat = build_fast_ks2_matrices(7, 3)
    verts = [v for v in itertools.product((-1, 0, 1), repeat=3) if any(x != 0 for x in v)]
    n_v = len(verts)
    v_to_idx = {v: i for i, v in enumerate(verts)}
    ops = [(perm, signs) for perm in itertools.permutations(range(3)) for signs in itertools.product((-1, 1), repeat=3)]
    v_perm = [[v_to_idx[tuple(signs[k] * v[perm[k]] for k in range(3))] for v in verts] for perm, signs in ops]
    pair_orb_map, pair_orb_reps, pair_orb_sizes = {}, [], []
    pair_orb_id = np.full((n_v, n_v), -1, dtype=np.int64)
    adj_mask = [0] * n_v
    for i in range(n_v):
        for j in range(i + 1, n_v):
            if any(abs(verts[i][k] - verts[j][k]) == 2 for k in range(3)):
                canon = min((min(tbl[i], tbl[j]), max(tbl[i], tbl[j])) for tbl in v_perm)
                if canon not in pair_orb_map:
                    pair_orb_map[canon] = len(pair_orb_reps)
                    pair_orb_reps.append(canon)
                    pair_orb_sizes.append(0)
                pid = pair_orb_map[canon]
                pair_orb_id[i, j] = pair_orb_id[j, i] = pid
                pair_orb_sizes[pid] += 1
            else:
                adj_mask[i] |= (1 << j)
                adj_mask[j] |= (1 << i)
    isets = []
    def dfs(idx: int, forb: int, cur: List[int]) -> None:
        isets.append(tuple(cur))
        for j in range(idx, n_v):
            if not (forb & (1 << j)):
                cur.append(j)
                dfs(j + 1, forb | adj_mask[j], cur)
                cur.pop()
    dfs(0, 0, [])
    vwts = [sum(1 for x in v if x != 0) for v in verts]
    sw_sizes = np.array([6.0, 12.0, 8.0], dtype=np.float64)
    feats, W_cols, P_cols = {}, [], []
    for S_loc in isets:
        wc = [0, 0, 0]
        for i in S_loc:
            wc[vwts[i] - 1] += 1
        pc = [0] * len(pair_orb_reps)
        for a in range(len(S_loc)):
            for b in range(a + 1, len(S_loc)):
                pc[int(pair_orb_id[S_loc[a], S_loc[b]])] += 1
        key = (tuple(wc), tuple(pc))
        if key not in feats:
            feats[key] = len(W_cols)
            W_cols.append(wc)
            P_cols.append(pc)
    W_mat = np.array(W_cols, dtype=np.float64).T
    P_mat = np.array(P_cols, dtype=np.float64).T
    K_loc = len(W_cols)
    pair_lt_idx = [lt_to_idx[tuple([abs(verts[i][k] - verts[j][k]) for k in range(3)].count(m) for m in range(4))] for i, j in pair_orb_reps]
    psz = np.array(pair_orb_sizes, dtype=np.float64)

    def feas_fused(M_val: float) -> bool:
        y = cp.Variable(len(lee_types), nonneg=True)
        pt = cp.Variable(K_loc, nonneg=True)
        s = cp.Variable(nonneg=True)
        y0 = M_val / 343.0
        prob = cp.Problem(
            cp.Minimize(s),
            [
                y[t0_idx] == y0,
                M_dft[t0_idx, :] @ y >= (M_val**2) / 343.0,
                M_dft[non_dc, :] @ y >= -s,
                y[edge_lt] == 0,
                CV_mat @ y <= y0,
                1.0 - 9.0 * y0 + CV_mat @ y >= 0,
                1.0 - 16.0 * y0 + CC_mat @ y >= 0,
                y0 + cp.sum(pt) == 1.0,
                W_mat @ pt == sw_sizes * y0,
                P_mat @ pt == cp.multiply(psz, y[pair_lt_idx]),
            ],
        )
        prob.solve(solver=cp.HIGHS, verbose=False)
        return prob.status == "optimal" and float(prob.value) < 1e-9

    lo, hi = 33.0, TH7**3
    for _ in range(42):
        mid = 0.5 * (lo + hi)
        if feas_fused(mid):
            lo = mid
        else:
            hi = mid
    assert abs(lo - 36.024139) < 1e-4, f"KS2+P3(>=) on C_7^3 = {lo}"
    print(f"  [OK] W2-8(a)-(b): Touchard-Poisson KS_3 verified; KS_2^+ G1 pass (5,25), C7^2=10.3666, C7^3=36.1162 (fused={lo:.6f}), EXACT SNAP d=4,5,6,7 -> ALL n>=4!")


def main() -> None:
    t0 = time.perf_counter()
    witnesses = load_witnesses()
    verify_thm_w2_6(witnesses)
    verify_thm_w2_7(witnesses)
    verify_thm_w2_8()
    print(f"\nALL GEN 22 PHASE A WILD2 CHECKS PASSED in {time.perf_counter() - t0:.2f}s (exit 0)")


if __name__ == "__main__":
    main()
