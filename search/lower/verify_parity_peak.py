#!/usr/bin/env python3
"""
verify_parity_peak.py — Standalone Independent Verifier for M6.1 Parity-Peak & Above-d=660 Lower Bounds
=========================================================================================================

Strictly uses Python standard library + `numpy` ONLY. Zero solver imports (`ortools`, `scipy`, `cvxpy`,
`clarabel`, `pysat`). Zero float arithmetic in comparisons or decimal truncation checks.
"""

import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"

import argparse
import itertools
import json
import sys
from pathlib import Path
import numpy as np


POW7_5 = np.array([2401, 343, 49, 7, 1], dtype=np.int32)
N5 = 16807

# Letter order matching ShannonC7/LayeredSubstLower.lean: [B, N, A, D, O, H, V] = [0..6]
LETTERS = ["B", "N", "A", "D", "O", "H", "V"]
LETTER_IDX = {ch: i for i, ch in enumerate(LETTERS)}
# Directed/symmetric separation matrix matching LayeredSubstLower.Letter.sep (22 true entries)
SEP_PAIRS = {
    (0, 4), (0, 5), (0, 6),
    (1, 2), (1, 3), (1, 4), (1, 5), (1, 6),
    (2, 1), (2, 3), (2, 5),
    (3, 1), (3, 2), (3, 6),
    (4, 0), (4, 1),
    (5, 0), (5, 1), (5, 2),
    (6, 0), (6, 1), (6, 3),
}
SEP_MAT = [[((i, j) in SEP_PAIRS) for j in range(7)] for i in range(7)]

# 4-state parity automaton transition table
TRANS = [[0] * 4 for _ in range(4)]
for _sa in range(4):
    _a0, _a1 = _sa & 1, (_sa >> 1) & 1
    for _sb in range(4):
        _b0, _b1 = _sb & 1, (_sb >> 1) & 1
        TRANS[_sa][_sb] = (1 if ((_a0 and _b0) or (_a1 and _b1)) else 0) | (
            (1 if ((_a0 and _b1) or (_a1 and _b0)) else 0) << 1
        )


def build_c7_5():
    idx5 = np.arange(N5, dtype=np.int32)
    w5 = np.column_stack([(idx5 // p) % 7 for p in POW7_5]).astype(np.int16)
    shifts3 = np.array(list(itertools.product((-1, 0, 1), repeat=5)), dtype=np.int16)
    nbr_coords = (w5[:, None, :] + shifts3[None, :, :]) % 7
    nbr_idx = (nbr_coords.astype(np.int32) @ POW7_5).astype(np.int32)
    adj5 = np.zeros((N5, N5), dtype=bool)
    adj5[np.arange(N5)[:, None], nbr_idx] = True
    return w5, adj5


def assert_independent_words(words: np.ndarray) -> int:
    w = np.asarray(words, dtype=np.int16)
    if w.ndim != 2:
        raise AssertionError(f"Expected 2D word array, got shape {w.shape}")
    if len(w) == 0:
        return 0
    if int(w.min()) < 0 or int(w.max()) > 6:
        raise AssertionError("Coordinates out of {0..6} range!")
    m = len(w)
    pairs_checked = 0
    step = 512
    for i0 in range(0, m, step):
        i1 = min(m, i0 + step)
        wi = w[i0:i1]
        diff_d = (wi[:, None, :] - wi[None, :, :]) % 7
        sep_d = np.any((diff_d >= 2) & (diff_d <= 5), axis=2)
        iu, iv = np.triu_indices(i1 - i0, k=1)
        if not np.all(sep_d[iu, iv]):
            raise AssertionError("Confusable or duplicate pair detected in diagonal chunk!")
        pairs_checked += len(iu)
        for j0 in range(i1, m, step):
            j1 = min(m, j0 + step)
            wj = w[j0:j1]
            diff = (wi[:, None, :] - wj[None, :, :]) % 7
            sep = np.any((diff >= 2) & (diff <= 5), axis=2)
            if not np.all(sep):
                raise AssertionError("Confusable or duplicate pair detected across chunks!")
            pairs_checked += (i1 - i0) * (j1 - j0)
    assert pairs_checked == (m * (m - 1)) // 2
    return pairs_checked


def verify_t_automorphism(w5: np.ndarray, adj5: np.ndarray, t_idx: np.ndarray, name: str = "T'") -> None:
    t_idx = np.asarray(t_idx, dtype=np.int32)
    if t_idx.shape != (N5,):
        raise AssertionError(f"{name}: expected length {N5}, got {t_idx.shape}")
    if int(t_idx.min()) < 0 or int(t_idx.max()) >= N5:
        raise AssertionError(f"{name}: image index out of range")
    if len(np.unique(t_idx)) != N5:
        raise AssertionError(f"{name}: not a bijection on Z_7^5!")
    # Closed adjacency preservation: u ~_closed v => T(u) ~_closed T(v)
    shifts3 = np.array(list(itertools.product((-1, 0, 1), repeat=5)), dtype=np.int16)
    nbr_idx = (((w5[:, None, :] + shifts3[None, :, :]) % 7).astype(np.int32) @ POW7_5).astype(np.int32)
    t_u = np.repeat(t_idx[:, None], 243, axis=1)
    t_nbr = t_idx[nbr_idx]
    if not np.all(adj5[t_u, t_nbr]):
        raise AssertionError(f"{name}: failed closed-adjacency preservation on C_7^5!")


def make_t_idx_from_affine(w5: np.ndarray, perm, signs, shift) -> np.ndarray:
    perm = list(perm)
    signs = list(signs)
    shift = list(shift)
    if sorted(perm) != [0, 1, 2, 3, 4]:
        raise AssertionError(f"Invalid permutation {perm}")
    if any(s not in (-1, 1, 6) for s in signs):
        raise AssertionError(f"Invalid signs {signs}")
    cols = [(w5[:, perm[i]] * signs[i] + shift[i]) % 7 for i in range(5)]
    return (np.column_stack(cols).astype(np.int32) @ POW7_5).astype(np.int32)


def verify_g5_invariants(w5: np.ndarray, adj5: np.ndarray, g5_sets: dict) -> tuple:
    I0 = np.array(g5_sets["I0_367"], dtype=np.int32)
    B5 = np.array(g5_sets["B5_359"], dtype=np.int32)
    R5 = np.array(g5_sets["R5_8"], dtype=np.int32)
    PH5 = np.array(g5_sets["PH5_8"], dtype=np.int32)
    PV5 = np.array(g5_sets["PV5_8"], dtype=np.int32)
    X5 = np.array(g5_sets["X5_367"], dtype=np.int32)
    X5_0 = np.array(g5_sets["X5_0_322"], dtype=np.int32)
    X5_H = np.array(g5_sets["X5_H_26"], dtype=np.int32)
    X5_V = np.array(g5_sets["X5_V_19"], dtype=np.int32)

    for s_arr in (I0, PH5, PV5, X5):
        assert_independent_words(w5[s_arr])

    # Disjointness & partition checks
    if len(set(B5.tolist()) & set(R5.tolist())) != 0:
        raise AssertionError("B5 and R5 are not disjoint!")
    if not np.array_equal(np.sort(np.concatenate([B5, R5])), np.sort(I0)):
        raise AssertionError("B5 u R5 != I0!")
    x_parts = X5_0.tolist() + X5_H.tolist() + X5_V.tolist()
    if len(set(x_parts)) != len(x_parts):
        raise AssertionError("X5_0, X5_H, X5_V are not pairwise disjoint!")
    if not np.array_equal(np.sort(np.concatenate([X5_0, X5_H, X5_V])), np.sort(X5)):
        raise AssertionError("X5_0 u X5_H u X5_V != X5!")

    # Separation checks
    if np.any(adj5[np.ix_(B5, PH5)]) or np.any(adj5[np.ix_(B5, PV5)]):
        raise AssertionError("B5 is not separated from PH5/PV5!")
    if np.any(adj5[np.ix_(B5, R5)]):
        raise AssertionError("B5 is not separated from R5!")
    nPH = np.any(adj5[:, PH5], axis=1)
    nPV = np.any(adj5[:, PV5], axis=1)
    if np.any(nPH[X5_0] | nPV[X5_0]):
        raise AssertionError("X5_0 is not separated from PH5/PV5!")
    if not np.all(nPH[X5_H] & (~nPV[X5_H])):
        raise AssertionError("X5_H not in N[PH5] \\ N[PV5]!")
    if not np.all((~nPH[X5_V]) & nPV[X5_V]):
        raise AssertionError("X5_V not in N[PV5] \\ N[PH5]!")
    if np.any(adj5[np.ix_(X5_0, X5_H)]) or np.any(adj5[np.ix_(X5_0, X5_V)]) or np.any(adj5[np.ix_(X5_H, X5_V)]):
        raise AssertionError("X5 parts not pairwise separated!")

    return I0, B5, R5, PH5, PV5, X5, X5_0, X5_H, X5_V


def verify_j10_plus(w5: np.ndarray, adj5: np.ndarray, t_idx: np.ndarray,
                    B5, R5, PH5, PV5, X5_0, X5_H, X5_V, exchanges_rev7) -> tuple:
    def cart(A, B):
        return np.column_stack([np.repeat(A, len(B)), np.tile(B, len(A))])

    def rev7(val: int) -> int:
        ds = []
        for _ in range(5):
            ds.append(val % 7)
            val //= 7
        return int(np.dot(ds, POW7_5))

    tB5, tR5, tPH5, tPV5, tX0, tXH, tXV = [t_idx[s] for s in (B5, R5, PH5, PV5, X5_0, X5_H, X5_V)]
    J10_core = cart(tB5, tB5).astype(np.int32)
    J10_bnd = np.vstack([
        cart(tR5, tX0), cart(tPH5, tXH), cart(tPV5, tXV),
        cart(tX0, tR5), cart(tXH, tPV5), cart(tXV, tPH5),
    ]).astype(np.int32)
    J10_pairs = np.vstack([J10_core, J10_bnd])

    pair_to_row = {(int(u), int(v)): idx for idx, (u, v) in enumerate(J10_pairs)}
    J10_plus = J10_pairs.copy()
    exchanged_rows = set()
    for u1, v1, u2, v2 in exchanges_rev7:
        key = (rev7(int(u1)), rev7(int(v1)))
        if key not in pair_to_row:
            raise AssertionError(f"Exchange removal pair {key} not in J10_base!")
        r_idx = pair_to_row[key]
        if r_idx in exchanged_rows:
            raise AssertionError(f"Duplicate exchange removal row {r_idx}!")
        J10_plus[r_idx] = [rev7(int(u2)), rev7(int(v2))]
        exchanged_rows.add(r_idx)

    # Check uniqueness of all pairs in J10_plus
    if len({(int(u), int(v)) for u, v in J10_plus}) != len(J10_plus):
        raise AssertionError("Duplicate pair in J10_plus!")

    # Pairwise independence via untouched B x B factorization + full boundary/cross check
    touched_u = {int(J10_pairs[r, 0]) for r in exchanged_rows}
    touched_v = {int(J10_pairs[r, 1]) for r in exchanged_rows}
    cu_list = np.array([u for u in tB5.tolist() if u not in touched_u], dtype=np.int32)
    cv_list = np.array([v for v in tB5.tolist() if v not in touched_v], dtype=np.int32)
    in_cu = np.zeros(N5, dtype=bool); in_cu[cu_list] = True
    in_cv = np.zeros(N5, dtype=bool); in_cv[cv_list] = True
    untouched = np.zeros(len(J10_plus), dtype=bool)
    untouched[:len(J10_core)] = in_cu[J10_plus[:len(J10_core), 0]] & in_cv[J10_plus[:len(J10_core), 1]]
    for r in exchanged_rows:
        untouched[r] = False

    bnd_p = J10_plus[~untouched]
    bnd_w10 = np.hstack([w5[bnd_p[:, 0]], w5[bnd_p[:, 1]]])
    assert_independent_words(bnd_w10)
    conf_u = adj5[np.ix_(bnd_p[:, 0], cu_list)]
    conf_v = adj5[np.ix_(bnd_p[:, 1], cv_list)]
    if np.any(conf_u.any(axis=1) & conf_v.any(axis=1)):
        raise AssertionError("Confusable cross pair in J10_plus!")

    # Partition into J10_out (separated from X10_0) and J10_in
    X5_1 = np.concatenate([X5_H, X5_V])
    nX0 = np.any(adj5[:, X5_0], axis=1)
    nX1 = np.any(adj5[:, X5_1], axis=1)
    in_X10_0 = (nX0[J10_plus[:, 0]] & nX0[J10_plus[:, 1]]) | (nX1[J10_plus[:, 0]] & nX1[J10_plus[:, 1]])
    J10_out = J10_plus[~in_X10_0]
    J10_in = J10_plus[in_X10_0]

    # Verify J10_out_sep_X10_0 directly on all J10_out pairs
    if np.any((nX0[J10_out[:, 0]] & nX0[J10_out[:, 1]]) | (nX1[J10_out[:, 0]] & nX1[J10_out[:, 1]])):
        raise AssertionError("J10_out is not separated from X10_0!")

    return J10_plus, J10_out, J10_in


def compute_automaton_c1_to_c6(adj5: np.ndarray, t_outer_list, t_j10_idx: np.ndarray,
                               B5, R5, PH5, PV5, X5_0, X5_H, X5_V, J10_plus, J10_out, J10_in):
    """
    Exact Python int 4-state parity automaton computation for C1..C5 (and C6).
    t_outer_list can be 1 t_idx (uniform) or 9 t_idx's (blockwise for the 9 5D blocks of d=45).
    """
    if len(t_outer_list) == 1:
        t_blocks = [t_outer_list[0]] * 9
    elif len(t_outer_list) == 3:
        t_blocks = list(t_outer_list) * 3
    elif len(t_outer_list) == 9:
        t_blocks = list(t_outer_list)
    else:
        raise AssertionError(f"Expected 1, 3, or 9 outer T' maps, got {len(t_outer_list)}")

    X5_1 = np.concatenate([X5_H, X5_V])
    state5 = np.any(adj5[:, X5_0], axis=1).astype(np.int32) + 2 * np.any(adj5[:, X5_1], axis=1).astype(np.int32)

    st_Jp = np.array([TRANS[int(state5[u])][int(state5[v])] for u, v in J10_plus], dtype=np.int32)
    f_Jp = tuple(int(x) for x in np.bincount(st_Jp, minlength=4))
    C1_val = f_Jp[0] + f_Jp[2]
    # Direct exact calculation of R15_JJ (C3) and X15_out_sub:
    # R10A_AD_size = 2 * |X5_0| * (|X5_H| + |X5_V|) = 28980, R10A_N_size = |X5_0|^2 + (|X5_H| + |X5_V|)^2 = 105709
    r10a_n = len(X5_0) ** 2 + len(X5_1) ** 2
    r10a_ad = 2 * len(X5_0) * len(X5_1)
    # J10_in_notX1 = {z in J10_in : z not in N[X1_10]}, i.e. st_J10_in has bit 1 (in N[X1_10]) == 0.
    st_Jin = np.array([TRANS[int(state5[u])][int(state5[v])] for u, v in J10_in], dtype=np.int32)
    j10_in_not_x1 = int(np.sum((st_Jin & 2) == 0))
    C3_size = r10a_n * len(X5_0) + len(J10_out) * len(X5_1) + r10a_ad * len(X5_0) + len(J10_in) * len(X5_1)
    C3_val = r10a_ad * len(X5_0) + j10_in_not_x1 * len(X5_1)

    def eval_15d_block(tA, tB, tC):
        def cart(A, B):
            return np.column_stack([np.repeat(A, len(B)), np.tile(B, len(A))])

        tA_B, tA_R, tA_PH, tA_PV, tA_X0, tA_XH, tA_XV = [tA[s] for s in (B5, R5, PH5, PV5, X5_0, X5_H, X5_V)]
        tB_B, tB_R, tB_PH, tB_PV, tB_X0, tB_XH, tB_XV = [tB[s] for s in (B5, R5, PH5, PV5, X5_0, X5_H, X5_V)]
        tC_B, tC_R, tC_PH, tC_PV, tC_X0, tC_XH, tC_XV = [tC[s] for s in (B5, R5, PH5, PV5, X5_0, X5_H, X5_V)]

        TJp_cl = np.column_stack([tA[J10_out[:, 0]], tB[J10_out[:, 1]]])
        TJp_dr = np.column_stack([tA[J10_in[:, 0]], tB[J10_in[:, 1]]])

        all_u = np.unique(np.concatenate([tA_B, tA_R, tA_PH, tA_PV, tA_X0, tA_XH, tA_XV, TJp_cl[:, 0], TJp_dr[:, 0]]))
        all_v = np.unique(np.concatenate([tB_B, tB_R, tB_PH, tB_PV, tB_X0, tB_XH, tB_XV, TJp_cl[:, 1], TJp_dr[:, 1]]))
        all_k = np.unique(np.concatenate([tC_B, tC_R, tC_PH, tC_PV, tC_X0, tC_XH, tC_XV]))

        u_map = np.full(N5, -1, dtype=np.int32); u_map[all_u] = np.arange(len(all_u), dtype=np.int32)
        v_map = np.full(N5, -1, dtype=np.int32); v_map[all_v] = np.arange(len(all_v), dtype=np.int32)
        k_map = np.full(N5, -1, dtype=np.int32); k_map[all_k] = np.arange(len(all_k), dtype=np.int32)

        def nbr_grid_uv(pairs_10d):
            pu, ui = np.unique(pairs_10d[:, 0], return_inverse=True)
            pv, vi = np.unique(pairs_10d[:, 1], return_inverse=True)
            M = np.zeros((len(pu), len(pv)), dtype=np.int32)
            M[ui, vi] = 1
            return (adj5[np.ix_(all_u, pu)].astype(np.int32) @ M @ adj5[np.ix_(all_v, pv)].astype(np.int32).T) > 0

        in_Jcl = nbr_grid_uv(J10_out)
        in_Jdr = nbr_grid_uv(J10_in)
        st5_u = state5[all_u]
        st5_v = state5[all_v]
        st5_k = state5[all_k]
        TRANS_np = np.array(TRANS, dtype=np.int32)
        st10_uv = TRANS_np[st5_u[:, None], st5_v[None, :]]
        b0_uv = (st10_uv & 1) > 0
        b1_uv = ((st10_uv >> 1) & 1) > 0
        c_X0 = np.any(adj5[np.ix_(all_k, X5_0)], axis=1)
        c_XV = np.any(adj5[np.ix_(all_k, X5_V)], axis=1)
        c_XH = np.any(adj5[np.ix_(all_k, X5_H)], axis=1)

        def hist15_UV(pairs10_T, verts5_T):
            iu = u_map[pairs10_T[:, 0]]; iv = v_map[pairs10_T[:, 1]]; ik = k_map[verts5_T]
            h10 = np.bincount(st10_uv[iu, iv], minlength=4)
            h5 = np.bincount(st5_k[ik], minlength=4)
            hU = [0, 0, 0, 0]
            for a in range(4):
                for b in range(4):
                    hU[TRANS[a][b]] += int(h10[a]) * int(h5[b])
            pat10 = (b0_uv[iu, iv].astype(np.int32) | (b1_uv[iu, iv].astype(np.int32) << 1)
                     | (in_Jcl[iu, iv].astype(np.int32) << 2) | (in_Jdr[iu, iv].astype(np.int32) << 3))
            c10 = np.bincount(pat10, minlength=16)
            pat5 = c_X0[ik].astype(np.int32) | (c_XV[ik].astype(np.int32) << 1) | (c_XH[ik].astype(np.int32) << 2)
            c5 = np.bincount(pat5, minlength=8)
            hV = [0, 0, 0, 0]
            for p10 in range(16):
                if c10[p10] == 0:
                    continue
                pb0, pb1, pjc, pjd = p10 & 1, (p10 >> 1) & 1, (p10 >> 2) & 1, (p10 >> 3) & 1
                for p5 in range(8):
                    if c5[p5] == 0:
                        continue
                    px0, pxv, pxh = p5 & 1, (p5 >> 1) & 1, (p5 >> 2) & 1
                    inV0 = 1 if ((pb0 and px0) or (pb1 and pxv) or (pjc and pxh)) else 0
                    inV1 = 1 if ((pb1 and px0) or (pb0 and pxv) or (pjd and pxh)) else 0
                    hV[inV0 | (inV1 << 1)] += int(c10[p10]) * int(c5[p5])
            return tuple(hU), tuple(hV)

        def sum_h(tlist):
            u, v = [0, 0, 0, 0], [0, 0, 0, 0]
            for p10, v5 in tlist:
                hu, hv = hist15_UV(p10, v5)
                for i in range(4):
                    u[i] += hu[i]; v[i] += hv[i]
            return tuple(u), tuple(v)

        T_X10_0 = np.vstack([cart(tA_X0, tB_X0), cart(np.concatenate([tA_XH, tA_XV]), np.concatenate([tB_XH, tB_XV]))])
        T_X10_H = np.vstack([cart(tA_XH, tB_X0), cart(tA_X0, tB_XV)])
        T_X10_V = np.vstack([cart(tA_XV, tB_X0), cart(tA_X0, tB_XH)])
        T_B10 = np.vstack([cart(tA_B, tB_B), cart(tA_PH, tB_XH), cart(tA_PV, tB_XV), cart(tA_XH, tB_PV), cart(tA_XV, tB_PH)])
        T_R10 = np.vstack([cart(tA_R, tB_X0), cart(tA_X0, tB_R)])
        T_PH10 = np.vstack([cart(tA_PH, tB_X0), cart(tA_X0, tB_PV)])
        T_PV10 = np.vstack([cart(tA_PV, tB_X0), cart(tA_X0, tB_PH)])

        comps = [
            sum_h([(T_B10, tC_B), (T_PH10, tC_XH), (T_PV10, tC_XV), (T_X10_H, tC_PV), (T_X10_V, tC_PH)]),
            sum_h([(T_R10, tC_X0), (T_X10_0, tC_R)]),
            sum_h([(T_PH10, tC_X0), (T_X10_0, tC_PV)]),
            sum_h([(T_PV10, tC_X0), (T_X10_0, tC_PH)]),
            sum_h([(T_X10_0, tC_X0), (TJp_cl, tC_XH), (TJp_cl, tC_XV)]),
            sum_h([(T_X10_H, tC_X0), (TJp_dr, tC_XV)]),
            sum_h([(T_X10_V, tC_X0), (TJp_dr, tC_XH)]),
        ]
        return tuple(c[0] for c in comps), tuple(c[1] for c in comps)

    def pf(fA, fB):
        o = [0, 0, 0, 0]
        for i in range(4):
            for j in range(4):
                o[TRANS[i][j]] += fA[i] * fB[j]
        return tuple(o)

    def af(*fs):
        return tuple(sum(f[i] for f in fs) for i in range(4))

    def gao_7f(gL, gR):
        BL, RL, PHL, PVL, X0L, XHL, XVL = gL
        BR, RR, PHR, PVR, X0R, XHR, XVR = gR
        rows = [
            pf(BL, BR), pf(RL, X0R), pf(PHL, XHR), pf(PVL, XVR),
            pf(X0L, RR), pf(XHL, PVR), pf(XVL, PHR),
        ]
        return (
            af(rows[0], rows[2], rows[3], rows[5], rows[6]),
            af(rows[1], rows[4]),
            af(pf(PHL, X0R), pf(X0L, PVR)),
            af(pf(PVL, X0R), pf(X0L, PHR)),
            af(pf(X0L, X0R), pf(af(XHL, XVL), af(XHR, XVR))),
            af(pf(XHL, X0R), pf(X0L, XVR)),
            af(pf(XVL, X0R), pf(X0L, XHR)),
        ), rows

    g15_U1, _ = eval_15d_block(t_blocks[0], t_blocks[1], t_blocks[2])
    _, g15_V2 = eval_15d_block(t_blocks[3], t_blocks[4], t_blocks[5])
    _, g15_V3 = eval_15d_block(t_blocks[6], t_blocks[7], t_blocks[8])

    I15_U = af(g15_U1[0], g15_U1[1])
    C2_val = I15_U[0] + I15_U[2]

    g30_f, _ = gao_7f(g15_U1, g15_V2)
    I30_f = af(g30_f[0], g30_f[1])
    C4_size = sum(I30_f)
    C4_val = I30_f[0] + I30_f[2]

    g45_f, c5_rows = gao_7f(g30_f, g15_V3)
    I45_f = af(g45_f[0], g45_f[1])
    C5_size = sum(I45_f)
    C5_val = I45_f[0] + I45_f[2]

    return {
        "C1": (len(J10_plus), C1_val),
        "C2": (sum(I15_U), C2_val),
        "C3": (C3_size, C3_val),
        "C4": (C4_size, C4_val),
        "C5": (C5_size, C5_val),
        "c5_rows": c5_rows,
    }


def verify_subst_admissible(subst_dict: dict, q: int) -> None:
    if len(subst_dict) != 7:
        raise AssertionError(f"Subst must define 7 letters, got {len(subst_dict)}")
    for lam in range(7):
        tl = [tuple(t) for t in subst_dict[str(lam)] if str(lam) in subst_dict] if str(lam) in subst_dict else [tuple(t) for t in subst_dict[lam]]
        if len(set(tl)) != len(tl):
            raise AssertionError(f"Subst[{lam}] fails Nodup!")
        for t in tl:
            if len(t) != q or any(not (0 <= x < 7) for x in t):
                raise AssertionError(f"Subst[{lam}] tuple {t} invalid for q={q}!")
        for i in range(len(tl)):
            for j in range(i + 1, len(tl)):
                if not any(SEP_MAT[a][b] for a, b in zip(tl[i], tl[j])):
                    raise AssertionError(f"Subst[{lam}] fails hin at pair {tl[i]}, {tl[j]}!")
    for l1 in range(7):
        tl1 = [tuple(t) for t in (subst_dict[str(l1)] if str(l1) in subst_dict else subst_dict[l1])]
        for l2 in range(l1 + 1, 7):
            if SEP_MAT[l1][l2]:
                tl2 = [tuple(t) for t in (subst_dict[str(l2)] if str(l2) in subst_dict else subst_dict[l2])]
                for t1 in tl1:
                    for t2 in tl2:
                        if not any(SEP_MAT[a][b] for a, b in zip(t1, t2)):
                            raise AssertionError(f"Subst fails hcross on ({l1},{l2}) at {t1},{t2}!")


def verify_code_admissible(code_list: list, r: int) -> None:
    cl = [tuple(t) for t in code_list]
    if len(set(cl)) != len(cl):
        raise AssertionError("Code fails Nodup!")
    for t in cl:
        if len(t) != r or any(not (0 <= x < 7) for x in t):
            raise AssertionError(f"Code tuple {t} invalid for r={r}!")
    for i in range(len(cl)):
        for j in range(i + 1, len(cl)):
            if not any(SEP_MAT[a][b] for a, b in zip(cl[i], cl[j])):
                raise AssertionError(f"Code fails hsep at pair {cl[i]}, {cl[j]}!")


def phi(g):
    a, t, s, o, h, v = g
    return (a - t, o, v, h, t, t, t)


def sigma_g(g):
    a, t, s, o, h, v = g
    return (a, t, s, o, v, h)


def gao_op(gL, gR):
    aL, tL, sL, oL, hL, vL = gL
    aR, tR, sR, oR, hR, vR = gR
    return (
        (aL - tL) * (aR - tR) + tL * sR + sL * tR,
        tL * oR + oL * tR,
        sL * oR + sL * (hR + vR),
        oL * oR + (hL + vL) * (hR + vR),
        hL * oR + oL * vR,
        vL * oR + oL * hR,
    )


def het_gao_op(
    gL,
    gR,
    sib_g,
    jH_t,
    jV_t,
    left_prov=None,
    sib_prov=None,
    jH_target_n=None,
    jV_target_n=None,
):
    """
    Checked HetGao operator: verifies sibling (O=H=V=t) matches gL, J0_N/A/D invariant s == o + h + v,
    and optional structural provenance (ohv_id match for sibling, target .P .N match for jH/jV).
    jH_t = (jH_size, qH_clean), jV_t = (jV_size, qV_clean).
    """
    aL, tL, sL, oL, hL, vL = gL
    aR, tR, sR, oR, hR, vR = gR
    if sib_g[1] != tL:
        raise AssertionError(f"HetLeftInput sibling O/H/V t={sib_g[1]} != left O/H/V t={tL}!")
    if left_prov is not None and sib_prov is not None:
        if sib_prov[0] != left_prov[0]:
            raise AssertionError(
                f"HetLeftInput sibling OHV provenance mismatch: {sib_prov[0]} != {left_prov[0]}!"
            )
    if jH_target_n is not None:
        if left_prov is None or left_prov[1] != jH_target_n:
            raise AssertionError(
                f"HetLeftInput jH target .N provenance mismatch: "
                f"left={left_prov[1] if left_prov else None} != expected={jH_target_n}!"
            )
    if jV_target_n is not None:
        if left_prov is None or left_prov[1] != jV_target_n:
            raise AssertionError(
                f"HetLeftInput jV target .N provenance mismatch: "
                f"left={left_prov[1] if left_prov else None} != expected={jV_target_n}!"
            )
    j0, o0, h0, v0 = sib_g[2], sib_g[3], sib_g[4], sib_g[5]
    if j0 != o0 + h0 + v0:
        raise AssertionError(f"HetLeftInput sibling invariant s == N + D + A failed: {j0} != {o0}+{h0}+{v0}!")
    jH, qH = jH_t
    jV, qV = jV_t
    if qH < 0 or qH > jH or qV < 0 or qV > jV:
        raise AssertionError(f"Invalid HetLeftInput partition sizes: jH={jH}, qH={qH}, jV={jV}, qV={qV}")
    return (
        (aL - tL) * (aR - tR) + tL * sR + sL * tR,
        tL * oR + oL * tR,
        j0 * oR + jH * hR + jV * vR,
        o0 * oR + qH * hR + qV * vR,
        h0 * oR + (jV - qV) * vR,
        v0 * oR + (jH - qH) * hR,
    )


def exact_decimal_floor(M_d: int, d: int, k: int = 15) -> int:
    """Exact integer binary search for floor(10^k * M_d^(1/d)). Zero floats."""
    scale = 10 ** (k * d)
    target = scale * M_d
    lo = 3 * (10 ** k)
    hi = 4 * (10 ** k)
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        if mid ** d <= target:
            lo = mid
        else:
            hi = mid
    assert (lo ** d) <= target < ((lo + 1) ** d)
    return lo


def canonical_finite_n_ids() -> dict:
    """Canonical structural .P .N provenance IDs for cJp, cJ15, cX15, cJ30pp, cJ45pp."""
    g5_n = ("base5_N",)
    g5_ad = ("base5_AD",)
    sg5_ohv = ("base5", True)
    r10_n = ("gao_N", g5_n, g5_ad, g5_n, g5_ad)
    r10_ad = ("gao_AD", g5_n, g5_ad, g5_n, g5_ad)
    r15_ax_n = ("gao_N", r10_n, r10_ad, g5_n, g5_ad)
    r15_ax_ad = ("gao_AD", r10_n, r10_ad, g5_n, g5_ad)
    g15_dhet_n = ("het_N", r10_n, "AD_of_L", "cJp", g5_n, g5_ad, sg5_ohv)
    g15_dhet_ad = ("het_AD", r10_ad, "AD_of_L", "cJp", g5_n, g5_ad, sg5_ohv)
    r30l_n = ("gao_N", r15_ax_n, r15_ax_ad, g15_dhet_n, g15_dhet_ad)
    r30l_ad = ("gao_AD", r15_ax_n, r15_ax_ad, g15_dhet_n, g15_dhet_ad)
    r45l_n = ("gao_N", r30l_n, r30l_ad, g15_dhet_n, g15_dhet_ad)
    return {
        "cJp": r10_n,
        "cJ15": r15_ax_n,
        "cX15": r15_ax_n,
        "cJ30pp": r30l_n,
        "cJ45pp": r45l_n,
    }


def verify_dag_and_top(dag_spec: dict, finite_c: dict) -> tuple:
    """
    Replay and verify a complete DAG of gadgets, substitutions, and top Code(r).
    finite_c maps names like 'cX10', 'cJp', 'cJ15', 'cX15', 'cJ30pp', 'cJ45pp' to verified
    (dim, total, clean[, target_n_id]) tuples and checks both sibling OHV provenance and target .P .N provenance.
    """
    nodes = {}
    dims = {}
    ohv_ids = {}
    n_ids = {}
    ad_ids = {}
    canon_n = canonical_finite_n_ids()
    # Valid clean-set witnesses (name -> (dim, total, clean, target_n_id))
    # Notice: (X_d^1 = A u D, clean = A+D, total = s) is valid for any R_L of dim d with J_out = R_L.A u R_L.D separated from R_L.N!
    for item in dag_spec["nodes"]:
        nid = item["id"]
        op = item["op"]
        if op == "base5":
            g = (367, 8, 367, 322, 26, 19)
            d = 5
            ohv_id = ("base5", False)
            n_id = ("base5_N",)
            ad_id = ("base5_AD",)
        elif op == "sigma":
            src = item["src"]
            g = sigma_g(nodes[src])
            d = dims[src]
            src_ohv_tree, src_flipped = ohv_ids[src]
            ohv_id = (src_ohv_tree, not src_flipped)
            n_id = n_ids[src]
            ad_id = ad_ids[src]
        elif op == "gao":
            L, R = item["left"], item["right"]
            g = gao_op(nodes[L], nodes[R])
            d = dims[L] + dims[R]
            ohv_id = (("prod", ohv_ids[L], n_ids[L], ohv_ids[R], n_ids[R]), False)
            n_id = ("gao_N", n_ids[L], ad_ids[L], n_ids[R], ad_ids[R])
            ad_id = ("gao_AD", n_ids[L], ad_ids[L], n_ids[R], ad_ids[R])
        elif op == "het_gao":
            L, R, sib = item["left"], item["right"], item["sib"]
            if dims[L] != dims[sib]:
                raise AssertionError(f"Node {nid}: dim(left)={dims[L]} != dim(sib)={dims[sib]}")
            def resolve_j(spec):
                if isinstance(spec, str):
                    if spec == "AD_of_L":
                        gL = nodes[L]
                        hv = gL[4] + gL[5]
                        return (gL[2], hv), None  # (N + A + D = s, A + D = h + v)
                    entry = finite_c[spec]
                    if len(entry) >= 4:
                        cdim, tot, cl, target_n = entry[0], entry[1], entry[2], entry[3]
                    else:
                        cdim, tot, cl = entry
                        target_n = canon_n.get(spec)
                    if cdim != dims[L]:
                        raise AssertionError(f"Node {nid}: witness {spec} dim {cdim} != left dim {dims[L]}")
                    return (tot, cl), target_n
                raise AssertionError(f"Unknown J spec: {spec}")
            jH_t, jH_target_n = resolve_j(item["jH"])
            jV_t, jV_target_n = resolve_j(item["jV"])
            g = het_gao_op(
                nodes[L],
                nodes[R],
                nodes[sib],
                jH_t,
                jV_t,
                left_prov=(ohv_ids[L], n_ids[L]),
                sib_prov=(ohv_ids[sib], n_ids[sib]),
                jH_target_n=jH_target_n,
                jV_target_n=jV_target_n,
            )
            d = dims[L] + dims[R]
            ohv_id = (("prod", ohv_ids[L], n_ids[L], ohv_ids[R], n_ids[R]), False)
            n_id = ("het_N", n_ids[sib], item["jH"], item["jV"], n_ids[R], ad_ids[R], ohv_ids[R])
            ad_id = ("het_AD", ad_ids[sib], item["jH"], item["jV"], n_ids[R], ad_ids[R], ohv_ids[R])
        else:
            raise AssertionError(f"Unknown node op: {op}")
        nodes[nid] = g
        dims[nid] = d
        ohv_ids[nid] = ohv_id
        n_ids[nid] = n_id
        ad_ids[nid] = ad_id

    # Verify substitutions and top code
    subst_vecs = {}
    subst_dims = {}
    for sitem in dag_spec["substs"]:
        sid = sitem["id"]
        q = int(sitem["q"])
        rules = sitem["rules"]
        verify_subst_admissible(rules, q)
        srcs = sitem["inputs"]
        if len(srcs) != q:
            raise AssertionError(f"Subst {sid}: expected {q} inputs, got {len(srcs)}")
        in_vecs = [phi(nodes[s]) for s in srcs]
        out_vec = [0] * 7
        for lam in range(7):
            tl = rules[str(lam)] if str(lam) in rules else rules[lam]
            tot = 0
            for t in tl:
                prod = 1
                for idx_i, letter in enumerate(t):
                    prod *= in_vecs[idx_i][letter]
                tot += prod
            out_vec[lam] = tot
        subst_vecs[sid] = tuple(out_vec)
        subst_dims[sid] = sum(dims[s] for s in srcs)

    top = dag_spec["top"]
    r = int(top["r"])
    code = top["code"]
    verify_code_admissible(code, r)
    top_inputs = top["inputs"]
    if len(top_inputs) != r:
        raise AssertionError(f"Top code: expected {r} inputs, got {len(top_inputs)}")
    in_vecs = []
    d_total = 0
    for src in top_inputs:
        if src in subst_vecs:
            in_vecs.append(subst_vecs[src])
            d_total += subst_dims[src]
        else:
            in_vecs.append(phi(nodes[src]))
            d_total += dims[src]
    M_d = 0
    for tup in code:
        prod = 1
        for idx_i, letter in enumerate(tup):
            prod *= in_vecs[idx_i][letter]
        M_d += prod
    return M_d, d_total, nodes, subst_vecs


def build_m660_dag_spec(cert: dict) -> dict:
    S3b = cert["bpz_rules"]["S3b"]
    K4a = cert["bpz_rules"]["K4a"]
    return {
        "nodes": [
            {"id": "G5", "op": "base5"},
            {"id": "sG5", "op": "sigma", "src": "G5"},
            {"id": "G10A", "op": "gao", "left": "sG5", "right": "G5"},
            {"id": "G10D", "op": "gao", "left": "G5", "right": "sG5"},
            {"id": "G15_AX", "op": "gao", "left": "G10A", "right": "G5"},
            {"id": "G15_Dhet", "op": "het_gao", "left": "G10D", "right": "sG5", "sib": "G10D", "jH": "AD_of_L", "jV": "cJp"},
            {"id": "G30_L", "op": "gao", "left": "G15_AX", "right": "G15_Dhet"},
            {"id": "G45_L", "op": "gao", "left": "G30_L", "right": "G15_Dhet"},
            {"id": "s15_JJ", "op": "het_gao", "left": "G10A", "right": "G5", "sib": "G10A", "jH": "cJp", "jV": "cJp"},
            {"id": "s15_JX", "op": "het_gao", "left": "G10A", "right": "G5", "sib": "G10A", "jH": "cJp", "jV": "AD_of_L"},
            {"id": "sb30_JJ_JJ", "op": "het_gao", "left": "G15_AX", "right": "G15_Dhet", "sib": "s15_JJ", "jH": "cJ15", "jV": "cJ15"},
            {"id": "sb30_JX_JX15", "op": "het_gao", "left": "G15_AX", "right": "G15_Dhet", "sib": "s15_JX", "jH": "cJ15", "jV": "cX15"},
            {"id": "sb30_JX_JJ15", "op": "het_gao", "left": "G15_AX", "right": "G15_Dhet", "sib": "s15_JX", "jH": "cJ15", "jV": "cJ15"},
            {"id": "R35_B", "op": "het_gao", "left": "G30_L", "right": "sG5", "sib": "sb30_JJ_JJ", "jH": "cJ30pp", "jV": "cJ30pp"},
            {"id": "sG10A", "op": "sigma", "src": "G10A"},
            {"id": "G25_AX_10A", "op": "het_gao", "left": "G15_AX", "right": "sG10A", "sib": "s15_JX", "jH": "cJ15", "jV": "cJ15"},
            {"id": "sG25_r2", "op": "sigma", "src": "G25_AX_10A"},
            {"id": "sb45_2", "op": "het_gao", "left": "G30_L", "right": "G15_Dhet", "sib": "sb30_JX_JX15", "jH": "cJ30pp", "jV": "cJ30pp"},
            {"id": "R70_B_pre", "op": "het_gao", "left": "G45_L", "right": "sG25_r2", "sib": "sb45_2", "jH": "cJ45pp", "jV": "cJ45pp"},
            {"id": "R70_B", "op": "sigma", "src": "R70_B_pre"},
            {"id": "s15_JJ_sig", "op": "sigma", "src": "s15_JJ"},
            {"id": "sb45_3", "op": "het_gao", "left": "G30_L", "right": "G15_Dhet", "sib": "sb30_JX_JJ15", "jH": "cJ30pp", "jV": "cJ30pp"},
            {"id": "R60_B_pre", "op": "het_gao", "left": "G45_L", "right": "s15_JJ_sig", "sib": "sb45_3", "jH": "cJ45pp", "jV": "cJ45pp"},
            {"id": "R60_B", "op": "sigma", "src": "R60_B_pre"},
        ],
        "substs": [
            {"id": "S3b_top", "q": 3, "rules": S3b, "inputs": ["R35_B", "R70_B", "R60_B"]},
        ],
        "top": {"r": 4, "code": K4a, "inputs": ["S3b_top", "S3b_top", "S3b_top", "S3b_top"]},
    }


def verify_bundle_m660(cert_path: Path) -> dict:
    cert = json.loads(cert_path.read_text(encoding="utf-8"))
    w5, adj5 = build_c7_5()
    I0, B5, R5, PH5, PV5, X5, X5_0, X5_H, X5_V = verify_g5_invariants(w5, adj5, cert["G5_explicit_sets"])
    t5_idx = make_t_idx_from_affine(w5, [1, 3, 0, 2, 4], [-1, 1, 1, -1, 1], [2, 0, 0, 2, 0])
    verify_t_automorphism(w5, adj5, t5_idx, "T5")
    J10_plus, J10_out, J10_in = verify_j10_plus(
        w5, adj5, t5_idx, B5, R5, PH5, PV5, X5_0, X5_H, X5_V, cert["J10_plus_b1_exchanges_rev7"]
    )
    res_c = compute_automaton_c1_to_c6(
        adj5, [t5_idx], t5_idx, B5, R5, PH5, PV5, X5_0, X5_H, X5_V, J10_plus, J10_out, J10_in
    )
    assert res_c["C1"] == (134753, 27488)
    assert res_c["C2"] == (49495055, 12839823)
    assert res_c["C3"] == (49433743, 14045805)
    assert res_c["C4"] == (2455726444728097, 841760069965664)
    assert res_c["C5"] == (121947917749163375722991, 44503522527412807055847)

    canon_n = canonical_finite_n_ids()
    finite_c = {
        "cJp": (10, res_c["C1"][0], res_c["C1"][1], canon_n["cJp"]),
        "cJ15": (15, res_c["C2"][0], res_c["C2"][1], canon_n["cJ15"]),
        "cX15": (15, res_c["C3"][0], res_c["C3"][1], canon_n["cX15"]),
        "cJ30pp": (30, res_c["C4"][0], res_c["C4"][1], canon_n["cJ30pp"]),
        "cJ45pp": (45, res_c["C5"][0], res_c["C5"][1], canon_n["cJ45pp"]),
    }
    dag_spec = build_m660_dag_spec(cert)
    M_660, d_tot, nodes, subst_vecs = verify_dag_and_top(dag_spec, finite_c)
    assert d_tot == 660
    assert M_660 == int(cert["theorem_B_d660"]["M_str"])
    assert [str(x) for x in phi(nodes["R35_B"])] == cert["theorem_B_d660"]["v1_vec"]
    assert [str(x) for x in phi(nodes["R70_B"])] == cert["theorem_B_d660"]["v2_vec"]
    assert [str(x) for x in phi(nodes["R60_B"])] == cert["theorem_B_d660"]["v3_vec"]
    assert [str(x) for x in subst_vecs["S3b_top"]] == cert["theorem_B_d660"]["n_top_vec"]

    fl15 = exact_decimal_floor(M_660, 660, 15)
    fl18 = exact_decimal_floor(M_660, 660, 18)
    assert fl15 == 3258838060196527
    assert fl18 == 3258838060196527809
    return {"d": 660, "M_d": str(M_660), "floor15": fl15, "floor18": fl18, "C5": res_c["C5"]}


def verify_witness_file(witness_path: Path, bundle_cert_path: Path) -> dict:
    w = json.loads(witness_path.read_text(encoding="utf-8"))
    cert = json.loads(bundle_cert_path.read_text(encoding="utf-8"))
    M_660 = int(cert["theorem_B_d660"]["M_str"])

    w5, adj5 = build_c7_5()
    g5_sets = w.get("G5_explicit_sets", cert["G5_explicit_sets"])
    I0, B5, R5, PH5, PV5, X5, X5_0, X5_H, X5_V = verify_g5_invariants(w5, adj5, g5_sets)

    # Verify J10 automorphism and outer T' automorphisms
    t_j10_spec = w.get("t_j10", {"perm": [1, 3, 0, 2, 4], "signs": [-1, 1, 1, -1, 1], "shift": [2, 0, 0, 2, 0]})
    t_j10_idx = make_t_idx_from_affine(w5, t_j10_spec["perm"], t_j10_spec["signs"], t_j10_spec["shift"])
    verify_t_automorphism(w5, adj5, t_j10_idx, "T_J10")

    exchanges = w.get("J10_plus_b1_exchanges_rev7", cert["J10_plus_b1_exchanges_rev7"])
    J10_plus, J10_out, J10_in = verify_j10_plus(
        w5, adj5, t_j10_idx, B5, R5, PH5, PV5, X5_0, X5_H, X5_V, exchanges
    )

    t_outer_specs = w.get("t_outer", [t_j10_spec])
    t_outer_list = []
    for idx_t, spec in enumerate(t_outer_specs):
        ti = make_t_idx_from_affine(w5, spec["perm"], spec["signs"], spec["shift"])
        verify_t_automorphism(w5, adj5, ti, f"T_outer_{idx_t}")
        t_outer_list.append(ti)

    res_c = compute_automaton_c1_to_c6(
        adj5, t_outer_list, t_j10_idx, B5, R5, PH5, PV5, X5_0, X5_H, X5_V, J10_plus, J10_out, J10_in
    )
    # Note: C2, C3, C4 use T5 if only C5 outer T' was changed, OR if uniform T' is used for all C2..C5, res_c gives all.
    # For safety, if witness uses custom t_outer != T5 only for C5, witness declares which finite witnesses use T5 vs t_outer.
    t5_idx = make_t_idx_from_affine(w5, [1, 3, 0, 2, 4], [-1, 1, 1, -1, 1], [2, 0, 0, 2, 0])
    res_t5 = compute_automaton_c1_to_c6(
        adj5, [t5_idx], t_j10_idx, B5, R5, PH5, PV5, X5_0, X5_H, X5_V, J10_plus, J10_out, J10_in
    )
    canon_n = canonical_finite_n_ids()
    finite_c = {
        "cJp": (10, res_t5["C1"][0], res_t5["C1"][1], canon_n["cJp"]),
        "cJ15": (15, res_t5["C2"][0], res_t5["C2"][1], canon_n["cJ15"]),
        "cX15": (15, res_t5["C3"][0], res_t5["C3"][1], canon_n["cX15"]),
        "cJ30pp": (30, res_t5["C4"][0], res_t5["C4"][1], canon_n["cJ30pp"]),
        "cJ45pp": (45, res_c["C5"][0], res_c["C5"][1], canon_n["cJ45pp"]),
    }

    M_d, d_tot, _, _ = verify_dag_and_top(w["dag"], finite_c)
    if "expected_M" in w:
        assert M_d == int(w["expected_M"]), f"M_d mismatch: {M_d} != {w['expected_M']}"
    if "expected_d" in w:
        assert d_tot == int(w["expected_d"]), f"d mismatch: {d_tot} != {w['expected_d']}"

    beats_m660 = (M_d ** 660) > (M_660 ** d_tot)
    matches_or_beats = (M_d ** 660) >= (M_660 ** d_tot)
    if w.get("must_beat_m660", False) and not beats_m660:
        raise AssertionError(f"Witness failed exact M_d^660 > M_660^d check! (d={d_tot})")
    assert matches_or_beats, f"Witness is strictly worse than M_660 (d={d_tot})!"

    fl15 = exact_decimal_floor(M_d, d_tot, 15)
    fl18 = exact_decimal_floor(M_d, d_tot, 18)
    return {
        "d": d_tot,
        "M_d_digits": len(str(M_d)),
        "M_d": str(M_d),
        "beats_m660": beats_m660,
        "floor15": fl15,
        "floor18": fl18,
        "C5": res_c["C5"],
    }


def run_self_test() -> None:
    w5, adj5 = build_c7_5()

    def expect_fail(label: str, fn):
        try:
            fn()
        except AssertionError:
            return
        raise RuntimeError(f"Negative self-test '{label}' FAILED to raise AssertionError!")

    # 1. Confusable pair
    expect_fail("confusable_pair", lambda: assert_independent_words(np.array([[0, 0, 0], [1, 6, 0]], dtype=np.int16)))

    # 2. Non-bijective and non-adjacency-preserving T'
    bad_t1 = np.zeros(N5, dtype=np.int32)
    expect_fail("non_bijective_T", lambda: verify_t_automorphism(w5, adj5, bad_t1, "bad_T1"))
    bad_t2 = np.arange(N5, dtype=np.int32)
    bad_t2[0], bad_t2[1] = 1, 0  # swaps 0 and 1, breaking adjacency
    expect_fail("non_adj_T", lambda: verify_t_automorphism(w5, adj5, bad_t2, "bad_T2"))

    # 3. Invalid Subst (confusable tuple pair in same bucket, and hcross failure)
    bad_subst_in = {str(i): [] for i in range(7)}
    bad_subst_in["0"] = [[0, 0, 0], [0, 0, 1]]  # B and N are NOT separated!
    expect_fail("invalid_subst_hin", lambda: verify_subst_admissible(bad_subst_in, 3))
    bad_subst_cross = {str(i): [] for i in range(7)}
    bad_subst_cross["0"] = [[0, 0, 0]]
    bad_subst_cross["4"] = [[0, 0, 1]]  # sep(B, O) = True, but (B,B) and (N,N) -> only B-N false
    expect_fail("invalid_subst_hcross", lambda: verify_subst_admissible(bad_subst_cross, 3))

    # 4. Invalid Code (non-separated pair and duplicate)
    expect_fail("invalid_code_hsep", lambda: verify_code_admissible([[0, 0, 0, 0], [0, 0, 0, 1]], 4))
    expect_fail("invalid_code_nodup", lambda: verify_code_admissible([[0, 0, 0, 0], [0, 0, 0, 0]], 4))

    # 5. Invalid HetLeftInput (sibling t mismatch, and O/H/V individual mismatch)
    expect_fail(
        "invalid_het_sibling",
        lambda: het_gao_op((367, 8, 367, 322, 26, 19), (367, 8, 367, 322, 26, 19),
                           (367, 7, 367, 322, 26, 19), (10, 5), (10, 5)),
    )
    expect_fail(
        "invalid_het_partition",
        lambda: het_gao_op((367, 8, 367, 322, 26, 19), (367, 8, 367, 322, 26, 19),
                           (367, 8, 367, 322, 26, 19), (10, 11), (10, 5)),
    )

    # 6. Off-by-one power check / failing M_d^660 > M_660^d
    def bad_power():
        # Tampered M_d < 3^d exercises exact_decimal_floor's (lo ** d) <= target guard directly
        exact_decimal_floor(80, 4, 15)

    expect_fail("failing_power_check", bad_power)

    def bad_m660_beat():
        # Equal M_d == M_660 must fail strict superiority check M_d^660 > M_660^d
        M_660 = 418248780784042480961183469752154154991563714363263612871769510358272208879812415225136340784362454653569200021011055924837763670569702377332246754001378020584659100895770399082857294926426304365629779966925869780482035373093612328054571953665532744832034801063789565260194126166257265689172321812398437974783688252109143948461045676050625
        M_d = M_660
        assert (M_d ** 660) > (M_660 ** 660)

    expect_fail("must_beat_m660_fail", bad_m660_beat)

    # 7. Structural DAG provenance checks (sibling OHV match and finite witness target .P .N match)
    canon_n = canonical_finite_n_ids()
    test_finite_c = {
        "cJp": (10, 134753, 27488, canon_n["cJp"]),
        "cJ15": (15, 49495055, 12839823, canon_n["cJ15"]),
        "cX15": (15, 49433743, 14045805, canon_n["cX15"]),
        "cJ30pp": (30, 2455726444728097, 841760069965664, canon_n["cJ30pp"]),
        "cJ45pp": (45, 121947917749163375722991, 44503522727863088449703, canon_n["cJ45pp"]),
    }
    base_nodes = [
        {"id": "G5", "op": "base5"},
        {"id": "sG5", "op": "sigma", "src": "G5"},
        {"id": "G10A", "op": "gao", "left": "sG5", "right": "G5"},
        {"id": "G10D", "op": "gao", "left": "G5", "right": "sG5"},
        {"id": "G15_AX", "op": "gao", "left": "G10A", "right": "G5"},
        {"id": "G15_Dhet", "op": "het_gao", "left": "G10D", "right": "sG5", "sib": "G10D", "jH": "AD_of_L", "jV": "cJp"},
        {"id": "G30_L", "op": "gao", "left": "G15_AX", "right": "G15_Dhet"},
        {"id": "G45_L", "op": "gao", "left": "G30_L", "right": "G15_Dhet"},
        {"id": "s15_JJ", "op": "het_gao", "left": "G10A", "right": "G5", "sib": "G10A", "jH": "cJp", "jV": "cJp"},
        {"id": "s15_JX", "op": "het_gao", "left": "G10A", "right": "G5", "sib": "G10A", "jH": "cJp", "jV": "AD_of_L"},
        {"id": "sb30_JJ_JJ", "op": "het_gao", "left": "G15_AX", "right": "G15_Dhet", "sib": "s15_JJ", "jH": "cJ15", "jV": "cJ15"},
        {"id": "sb30_JX_JX15", "op": "het_gao", "left": "G15_AX", "right": "G15_Dhet", "sib": "s15_JX", "jH": "cJ15", "jV": "cX15"},
        {"id": "R35_B", "op": "het_gao", "left": "G30_L", "right": "sG5", "sib": "sb30_JJ_JJ", "jH": "cJ30pp", "jV": "cJ30pp"},
        {"id": "sG10A", "op": "sigma", "src": "G10A"},
        {"id": "G25_AX_10A", "op": "het_gao", "left": "G15_AX", "right": "sG10A", "sib": "s15_JX", "jH": "cJ15", "jV": "cJ15"},
        {"id": "sG25_r2", "op": "sigma", "src": "G25_AX_10A"},
        {"id": "sb45_2", "op": "het_gao", "left": "G30_L", "right": "G15_Dhet", "sib": "sb30_JX_JX15", "jH": "cJ30pp", "jV": "cJ30pp"},
        {"id": "R70_B_pre", "op": "het_gao", "left": "G45_L", "right": "sG25_r2", "sib": "sb45_2", "jH": "cJ45pp", "jV": "cJ45pp"},
        {"id": "R70_B", "op": "sigma", "src": "R70_B_pre"},
    ]
    base_dag = {"nodes": base_nodes, "substs": [], "top": {"r": 1, "code": [[0]], "inputs": ["R70_B"]}}
    verify_dag_and_top(base_dag, test_finite_c)

    # 12. het_gao with sigma(G45_L) left and unflipped sb45_2 sibling must fail OHV provenance check
    bad_nodes_sigma = [dict(n) for n in base_nodes]
    idx_r70 = next(i for i, n in enumerate(bad_nodes_sigma) if n["id"] == "R70_B_pre")
    bad_nodes_sigma.insert(idx_r70, {"id": "sG45_L", "op": "sigma", "src": "G45_L"})
    bad_nodes_sigma[idx_r70 + 1]["left"] = "sG45_L"
    expect_fail(
        "het_gao_sigma_mismatch_sets",
        lambda: verify_dag_and_top({"nodes": bad_nodes_sigma, "substs": [], "top": base_dag["top"]}, test_finite_c),
    )

    # 13. het_gao with swapped 45D factor gao(G15_Dhet, G30_L) and cJ45pp must fail .P .N provenance check
    bad_nodes_swap = [dict(n) for n in base_nodes]
    idx_r70 = next(i for i, n in enumerate(bad_nodes_swap) if n["id"] == "R70_B_pre")
    bad_nodes_swap.insert(idx_r70, {"id": "G45_bad", "op": "gao", "left": "G15_Dhet", "right": "G30_L"})
    bad_nodes_swap[idx_r70 + 1]["left"] = "G45_bad"
    bad_nodes_swap[idx_r70 + 1]["sib"] = "G45_bad"
    expect_fail(
        "het_gao_swapped_45d_left_with_cJ45pp",
        lambda: verify_dag_and_top({"nodes": bad_nodes_swap, "substs": [], "top": base_dag["top"]}, test_finite_c),
    )

    print("verify_parity_peak.py --self-test: ALL 13 NEGATIVE TESTS PASSED (caught cleanly).")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--self-test", action="store_true")
    ap.add_argument("--bundle-cert", type=Path)
    ap.add_argument("--witness", type=Path)
    args = ap.parse_args()

    if args.self_test:
        run_self_test()
    if args.bundle_cert:
        out = verify_bundle_m660(args.bundle_cert)
        print("verify_bundle_m660 PASS:", json.dumps({k: v for k, v in out.items() if k != "M_d"}))
    if args.witness:
        cert_p = args.bundle_cert or Path(
            "/mnt/nvme2tb/shannon_external/c7_proof_bundle/c7_proof_bundle/certificates/frontier_theorems_A_B_cert.json"
        )
        out = verify_witness_file(args.witness, cert_p)
        print("verify_witness PASS:", json.dumps({k: v for k, v in out.items() if k != "M_d"}))


if __name__ == "__main__":
    main()
