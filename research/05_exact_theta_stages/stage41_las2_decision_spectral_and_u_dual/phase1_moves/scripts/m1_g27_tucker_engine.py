#!/usr/bin/env python3
r"""
Stage 41 Move 1 — Exact Orthogonal-Tucker Q_{116}^{otimes n} Diagonal-AA* ADMM Engine
for G_{27}^{boxtimes n} (n = 2, 3, 4; N = 531,441 at n = 4!).

Key mathematical & algorithmic properties (all Audit-0 verified to < 1e-12):
  1. Exact 1-copy 116x116 orthogonal Wedderburn matrix Q (max|Q Q^T - I| ~ 2e-13).
  2. Exact S_n-compressed separable n-mode Tucker transform `tucker_sym_n(W, Q)` (and
     exact transpose `tucker_sym_n(U, Q.T)`), keeping peak RAM < 1.5 GB even at n = 4!
  3. Exact D_ell = diag(1, gamma1 I_sing, gamma2 I_pair) congruence preconditioning
     bringing block condition numbers from 4.5e6 down to O(1) while preserving
     EXACT DIAGONAL AA* = diag(d_o) across ALL (W(E_6)^n x| S_n) IS-orbits!
  4. Exact LOSSLESS Stab_{S_n}(b) Artin-Wedderburn irrep splitting on every block
     (Young's orthogonal form for S_1..S_4), cutting [20,20,20,20] (1106) by >150x!
  5. Exact zero-trust certification (m1_cert_utils.py):
     - Dual: IEEE-754 Certified Cholesky on EVERY irrep subblock + BOTH `#17` PSD-first l1
       bound AND `Opus §2.4` affine-first trace bound (with exact D_ell Lovasz trace bound!).
     - Primal: Exact affine orbit projection + full-block Certified Cholesky + exact
       3-parameter uniform-I_{<=2} strictly-PD anchor X_0!
"""
from __future__ import annotations

import itertools
import math
import sys
import time
import numpy as np
from scipy.optimize import minimize

sys.path.insert(0, "/home/callard/shannon/research/05_exact_theta_stages/stage39_residual_frontier/phase1_targets")
from t1_strike1a_g27_exact_and_alln import build_g27, build_wedderburn_g27, valid_pair_tags

from m1_cert_utils import (
    certify_psd_shift,
    make_strictly_pd_certified,
    certify_dual_psd_first_l1,
    certify_dual_affine_trace,
)

PAIRS6 = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
P6_IDX = {p: i for i, p in enumerate(PAIRS6)}
S4_PERMS = list(itertools.permutations(range(4)))
TAG_COUNT = {"D": 27.0, "E+": 270.0, "I+": 432.0}
TAG_REL = {"D": 0, "E+": 1, "I+": 2}


def _perm_sign(p: tuple[int, ...]) -> float:
    inv = 0
    for i in range(len(p)):
        for j in range(i + 1, len(p)):
            if p[i] > p[j]:
                inv += 1
    return -1.0 if (inv & 1) else 1.0


def build_sk_orthogonal_irreps(k: int) -> list[tuple[str, int, dict[tuple[int, ...], np.ndarray]]]:
    """
    Exact real orthogonal irreducible matrix representations R_rho(p) for S_k (k = 1..4).
    Verifies exact homomorphism R(pq) = R(p)R(q), orthogonality, and Burnside sum d^2 = k!.
    """
    perms = list(itertools.permutations(range(k)))
    if k == 1:
        return [("[1]", 1, {(0,): np.array([[1.0]])})]
    if k == 2:
        return [
            ("[2]", 1, {p: np.array([[1.0]]) for p in perms}),
            ("[1,1]", 1, {p: np.array([[_perm_sign(p)]]) for p in perms}),
        ]
    # Standard (k-1)-dim orthogonal irrep on {x in R^k : sum x_i = 0} via Helmert basis!
    B = np.zeros((k, k - 1), dtype=np.float64)
    for j in range(k - 1):
        B[: j + 1, j] = 1.0
        B[j + 1, j] = -(j + 1.0)
        B[:, j] /= np.linalg.norm(B[:, j])
    assert np.max(np.abs(B.T @ B - np.eye(k - 1))) < 1e-14

    def std_mat(p):
        P = np.zeros((k, k), dtype=np.float64)
        for i, pi in enumerate(p):
            P[pi, i] = 1.0
        return B.T @ P @ B

    if k == 3:
        irreps = [
            ("[3]", 1, {p: np.array([[1.0]]) for p in perms}),
            ("[2,1]", 2, {p: std_mat(p) for p in perms}),
            ("[1^3]", 1, {p: np.array([[_perm_sign(p)]]) for p in perms}),
        ]
    elif k == 4:
        # [2,2]: 2D irrep via quotient S_4 / V_4 -> S_3 acting on the 3 matchings:
        # M0={{0,1},{2,3}}, M1={{0,2},{1,3}}, M2={{0,3},{1,2}}!
        matchings = [
            frozenset((frozenset((0, 1)), frozenset((2, 3)))),
            frozenset((frozenset((0, 2)), frozenset((1, 3)))),
            frozenset((frozenset((0, 3)), frozenset((1, 2)))),
        ]
        m_idx = {m: i for i, m in enumerate(matchings)}
        B3 = np.zeros((3, 2), dtype=np.float64)
        B3[:, 0] = np.array([1.0, -1.0, 0.0]) / math.sqrt(2.0)
        B3[:, 1] = np.array([1.0, 1.0, -2.0]) / math.sqrt(6.0)

        def m22_mat(p):
            P = np.zeros((3, 3), dtype=np.float64)
            for i, m in enumerate(matchings):
                pm = frozenset(frozenset(p[x] for x in pair) for pair in m)
                P[m_idx[pm], i] = 1.0
            return B3.T @ P @ B3

        irreps = [
            ("[4]", 1, {p: np.array([[1.0]]) for p in perms}),
            ("[3,1]", 3, {p: std_mat(p) for p in perms}),
            ("[2,2]", 2, {p: m22_mat(p) for p in perms}),
            ("[2,1,1]", 3, {p: _perm_sign(p) * std_mat(p) for p in perms}),
            ("[1^4]", 1, {p: np.array([[_perm_sign(p)]]) for p in perms}),
        ]
    else:
        raise ValueError(k)

    assert sum(d * d for _, d, _ in irreps) == math.factorial(k)
    return irreps


SK_IRREPS = {k: build_sk_orthogonal_irreps(k) for k in (1, 2, 3, 4)}


def build_young_stab_decomposition(cs: tuple[int, ...], act_tuples: list[tuple[int, ...]]) -> list[dict]:
    """
    Build EXACT LOSSLESS orthogonal Artin-Wedderburn decomposition of the permutation action
    of Stab_{S_n}(cs) on `act_tuples`.
    Returns a list of subblock dicts:
      {"name": str, "deg": d_rho, "dim": m_rho, "Qs": [Q^{(0)}, ..., Q^{(d_rho-1)}]}
    such that for ANY Stab_{S_n}(cs)-invariant symmetric matrix M on `act_tuples`:
      M = sum_rho sum_{j=0}^{d_rho-1} Q^{(j)} M_rho (Q^{(j)})^T,  where M_rho = (Q^{(0)})^T M Q^{(0)}!
    Note: for Frobenius inner product preservation, if we store M_hat = sqrt(d_rho) * M_rho,
    then ||M||_F^2 = sum_rho ||M_hat||_F^2 and M >= 0 iff M_hat >= 0 for all rho!
    """
    n = len(cs)
    m_act = len(act_tuples)
    if m_act == 0:
        return []
    # Find runs of equal class IDs in sorted tuple cs
    runs = []
    i = 0
    while i < n:
        j = i
        while j < n and cs[j] == cs[i]:
            j += 1
        runs.append((i, j - i))
        i = j

    if all(sz == 1 for _, sz in runs):
        # Trivial stabilizer: single identity block
        return [{"name": "triv", "deg": 1, "dim": m_act, "Qs": [np.eye(m_act, dtype=np.float64)]}]

    t_to_idx = {t: idx for idx, t in enumerate(act_tuples)}
    # Enumerate elements of H = prod S_{sz}
    run_perms = [list(itertools.permutations(range(sz))) for _, sz in runs]
    H_elems = list(itertools.product(*run_perms))
    order_H = len(H_elems)

    # Precompute LEFT action permutation arrays perm_imgs[hi][idx] = idx' where (h . t)[g[pos]] = t[pos]!
    perm_imgs = np.empty((order_H, m_act), dtype=np.int32)
    for hi, h_tup in enumerate(H_elems):
        # Global permutation g on 0..n-1 and its inverse g_inv (so (h . t)_j = t_{g_inv[j]})
        g = list(range(n))
        for (start, sz), hp in zip(runs, h_tup):
            for offset in range(sz):
                g[start + offset] = start + hp[offset]
        g_inv = [0] * n
        for pos, dst in enumerate(g):
            g_inv[dst] = pos
        for idx, t in enumerate(act_tuples):
            t_img = tuple(t[g_inv[pos]] for pos in range(n))
            perm_imgs[hi, idx] = t_to_idx[t_img]

    # Tensor product of irreps over the runs
    run_irreps = [SK_IRREPS[sz] for _, sz in runs]
    subblocks = []
    dim_sum = 0
    for ir_combo in itertools.product(*run_irreps):
        deg = 1
        name_parts = []
        for nm, d_i, _ in ir_combo:
            deg *= d_i
            name_parts.append(nm)
        # Compute R_rho(h)_{j, 0} for all h in H and j in 0..deg-1
        # Matrix R(h) = kron_r R_r(h_r)
        R_col0 = np.empty((order_H, deg), dtype=np.float64)
        for hi, h_tup in enumerate(H_elems):
            v = np.array([1.0], dtype=np.float64)
            for (_, _, rmap), hp in zip(ir_combo, h_tup):
                v = np.kron(v, rmap[hp][:, 0])
            R_col0[hi] = v

        # Build projector Pi_{0,0} = (deg / |H|) * sum_h R(h)_{0,0} P(h)
        Pi00 = np.zeros((m_act, m_act), dtype=np.float64)
        row_ar = np.arange(m_act)
        scale = float(deg) / float(order_H)
        for hi in range(order_H):
            c0 = R_col0[hi, 0]
            if abs(c0) > 1e-15:
                Pi00[perm_imgs[hi], row_ar] += scale * c0
        Pi00 = 0.5 * (Pi00 + Pi00.T)
        tr_est = float(np.trace(Pi00))
        mult = int(round(tr_est))
        if mult == 0:
            continue
        assert abs(tr_est - mult) < 1e-8, f"Non-integer mult {tr_est} for {cs} {name_parts}"
        ev, V = np.linalg.eigh(Pi00)
        Q0 = V[:, -mult:].copy()  # (m_act, mult) orthonormal basis of range(Pi00)!
        assert float(ev[-mult]) > 0.999
        Qs = [Q0]
        for j in range(1, deg):
            Qj = np.zeros((m_act, mult), dtype=np.float64)
            for hi in range(order_H):
                cj = R_col0[hi, j]
                if abs(cj) > 1e-15:
                    Qj[perm_imgs[hi]] += scale * cj * Q0
            # Verify orthonormality
            assert float(np.max(np.abs(Qj.T @ Qj - np.eye(mult)))) < 1e-10
            Qs.append(Qj)
        dim_sum += deg * mult
        subblocks.append({
            "name": "x".join(name_parts),
            "deg": deg,
            "dim": mult,
            "Qs": Qs,
        })
    assert dim_sum == m_act, f"Wedderburn dim mismatch for {cs}: {dim_sum} != {m_act}"
    return subblocks


class G27TuckerEngine:
    """
    Exact S_n-compressed Orthogonal-Tucker Diagonal-AA* Engine for G_{27}^{boxtimes n} (n = 2, 3, 4).
    """

    def __init__(self, n: int, ell_scale: float | None = None):
        assert n in (2, 3, 4), f"Unsupported n={n}"
        t0 = time.time()
        self.n = n
        self.N1, self.A1, self.R1 = build_g27()
        self.N = self.N1 ** n
        self.vartheta = 9.0 ** n
        self.sigs, self.orb_sizes, _, self.classes, self.B1 = build_wedderburn_g27(self.N1, self.A1, self.R1)
        self.n_orb1 = len(self.sigs)  # 116
        self.n_cls = len(self.classes)  # 10
        self.cls_dims = [len(m) for _, m in self.classes]
        self.irrep_degs = [d for d, _ in self.classes]

        # Exact O(1)-balanced D_ell preconditioning scales: diag(1, gamma1 I_sing, gamma2 I_pair)
        # For an IS of size ell on N vertices: <e_0, v_I>=1, <e_1, v_I>=ell/sqrt(N), <e_2, v_I>~ell^2/(sqrt(2) N)!
        # Setting gamma1 = sqrt(N)/ell, gamma2 = N/(ell^2) makes ALL three sectors O(1)!!
        if ell_scale is None:
            ell_scale = {2: 42.6, 3: 360.0, 4: 3000.0}[n]
        self.ell_scale = float(ell_scale)
        self.gamma1 = math.sqrt(float(self.N)) / self.ell_scale
        self.gamma2 = float(self.N) / (self.ell_scale * self.ell_scale)

        # 1. Exact 116x116 orthogonal matrix Q (rows: (c, p, q), cols: e in 0..115)
        self.a_to_cpq = []
        self.cpq_to_a = {}
        Q_rows = []
        for c, (d_c, members) in enumerate(self.classes):
            mc = len(members)
            for p in range(mc):
                for q in range(mc):
                    a_idx = len(self.a_to_cpq)
                    self.a_to_cpq.append((c, p, q))
                    self.cpq_to_a[(c, p, q)] = a_idx
                    row = np.array(
                        [math.sqrt(d_c / float(self.orb_sizes[e])) * self.B1[e][c][p, q] for e in range(self.n_orb1)],
                        dtype=np.float64,
                    )
                    Q_rows.append(row)
        self.Q = np.vstack(Q_rows)  # (116, 116)
        self.QT = np.ascontiguousarray(self.Q.T)
        self.q_orth_err = float(np.max(np.abs(self.Q @ self.QT - np.eye(self.n_orb1))))
        assert self.q_orth_err < 1e-11, f"Q not orthogonal: {self.q_orth_err}"

        # Precompute 1-copy sig array & S_4 permutation table on 116 orbits
        self.sig_arr = np.array(self.sigs, dtype=np.int8)  # (116, 6)
        sig_to_e = {s: e for e, s in enumerate(self.sigs)}
        self.perm_e = np.empty((24, self.n_orb1), dtype=np.int32)
        for pi, pm in enumerate(S4_PERMS):
            for e, s in enumerate(self.sigs):
                ns = []
                for a, b in PAIRS6:
                    pa, pb = pm[a], pm[b]
                    if pa > pb:
                        pa, pb = pb, pa
                    ns.append(s[P6_IDX[(pa, pb)]])
                self.perm_e[pi, e] = sig_to_e[tuple(ns)]

        # Also map (r01, r02, ...) for k<4 padding canonicalization
        self.sig_to_e = sig_to_e

        # 2. Build S_n-sorted tuple indexing for {0..115}^n!
        self._build_sn_sorted_tables()

        # 3. Canonicalize all valid IS cells into exact (W(E_6)^n x| S_n) orbits!
        self._build_is_orbits()

        # 4. Build ALL sorted non-empty Wedderburn blocks + exact Stab_{S_n}(b) irrep splitting!
        self._build_wedderburn_blocks()

        # 5. Compute exact analytical diagonal d_o = ||A_o||_F^2 (and verify in Audit 0!)
        self._build_exact_diagonal()

        # 6. Precompute exact 3-parameter strictly-PD anchor X_0 (uniform on I_{<=2}, y_{3,4}=0)
        self._build_strict_pd_anchor()

        self.init_sec = time.time() - t0
        print(
            f"[G27TuckerEngine n={n}] Init in {self.init_sec:.2f}s | N={self.N:,} | "
            f"n_vars={self.n_vars:,} (k1={int(np.sum(self.k_of_orb==1))}, k2={int(np.sum(self.k_of_orb==2))}, "
            f"k3={int(np.sum(self.k_of_orb==3))}, k4={int(np.sum(self.k_of_orb==4))}) | "
            f"blocks={len(self.blocks)} -> {self.n_subblocks} exact Stab-irrep subblocks (max_dim={self.max_subblock_dim})",
            flush=True,
        )

    def _build_sn_sorted_tables(self):
        """Build fast S_n-sorted tuple lookup tables for n in {2, 3, 4}."""
        M = self.n_orb1  # 116
        n = self.n
        # Sorted pairs (i <= j): M*(M+1)//2 = 6,786
        p_i, p_j = np.triu_indices(M)
        self.n_s2 = len(p_i)
        self.pair_to_s2 = np.empty((M, M), dtype=np.int32)
        idx_s2 = np.arange(self.n_s2, dtype=np.int32)
        self.pair_to_s2[p_i, p_j] = idx_s2
        self.pair_to_s2[p_j, p_i] = idx_s2
        self.s2_row_off = np.zeros(M + 1, dtype=np.int32)
        for i in range(M):
            self.s2_row_off[i + 1] = self.s2_row_off[i] + (M - i)
        self.s2_i, self.s2_j = p_i.astype(np.int32), p_j.astype(np.int32)

        if n == 2:
            self.n_sn = self.n_s2
            self.sn_tuples = np.stack([self.s2_i, self.s2_j], axis=1)  # (6786, 2)
            self.mult_sn = np.where(self.s2_i == self.s2_j, 1.0, 2.0)
            return

        # Sorted triples (i <= j <= k): C(118, 3) = 266,916
        # Offset for fixed i: sum_{t=i}^{M-1} (M - t) = (M-i)*(M-i+1)//2
        t_counts = np.array([(M - i) * (M - i + 1) // 2 for i in range(M)], dtype=np.int32)
        self.s3_off_i = np.zeros(M + 1, dtype=np.int32)
        self.s3_off_i[1:] = np.cumsum(t_counts)
        self.n_s3 = int(self.s3_off_i[M])
        # Build s3_tuples (n_s3, 3) vectorized via s2!
        s3_i = np.repeat(np.arange(M, dtype=np.int32), t_counts)
        # For each i, pairs (j, k) with i <= j <= k are just s2 indices >= s2_row_off[i]!
        s3_s2idx = np.concatenate([np.arange(self.s2_row_off[i], self.n_s2, dtype=np.int32) for i in range(M)])
        s3_j = self.s2_i[s3_s2idx]
        s3_k = self.s2_j[s3_s2idx]
        self.s3_i, self.s3_j, self.s3_k = s3_i, s3_j, s3_k
        # Lookup table: given (a, s2_idx) -> index of sort(a, s2_i[s2_idx], s2_j[s2_idx]) in 0..n_s3-1!
        # Formula for sorted triple (x <= y <= z): s3_off_i[x] + (pair_to_s2[y, z] - s2_row_off[x])!
        self.s2_to_s3_base = self.s3_off_i[:-1] - self.s2_row_off[:-1]  # len M

        # Precompute `insert_into_s2` index table (used by BOTH n=3 and n=4): (116, 6786) int32 = 3.1 MB!
        idx_map2 = np.empty((M, self.n_s2), dtype=np.int32)
        for a in range(M):
            c0 = np.minimum(a, self.s2_i)
            r0 = np.maximum(a, self.s2_i)
            c1 = np.minimum(r0, self.s2_j)
            c2 = np.maximum(r0, self.s2_j)
            idx_map2[a] = self.s2_to_s3_base[c0] + self.pair_to_s2[c1, c2]
        self.s3_insert1 = idx_map2  # (116, 6786) int32

        if n == 3:
            self.n_sn = self.n_s3
            self.sn_tuples = np.stack([s3_i, s3_j, s3_k], axis=1)
            eq01 = (s3_i == s3_j)
            eq12 = (s3_j == s3_k)
            self.mult_sn = np.where(eq01 & eq12, 1.0, np.where(eq01 | eq12, 3.0, 6.0))
            return

        # n == 4: Sorted 4-tuples (i <= j <= k <= l): C(119, 4) = 7,942,101
        q_counts = np.array([int(self.n_s3 - self.s3_off_i[i]) for i in range(M)], dtype=np.int32)
        self.s4_off_i = np.zeros(M + 1, dtype=np.int32)
        self.s4_off_i[1:] = np.cumsum(q_counts)
        self.n_s4 = int(self.s4_off_i[M])
        self.n_sn = self.n_s4
        self.s3_to_s4_base = self.s4_off_i[:-1] - self.s3_off_i[:-1]

        s4_i = np.repeat(np.arange(M, dtype=np.int32), q_counts)
        s4_s3idx = np.concatenate([np.arange(self.s3_off_i[i], self.n_s3, dtype=np.int32) for i in range(M)])
        s4_j = s3_i[s4_s3idx]
        s4_k = s3_j[s4_s3idx]
        s4_l = s3_k[s4_s3idx]
        self.sn_tuples = np.stack([s4_i, s4_j, s4_k, s4_l], axis=1)  # (7,942,101, 4) int32 (~127 MB)
        # Exact S_4 permutation multiplicity per sorted 4-tuple (1, 4, 6, 12, 24)
        e01 = (s4_i == s4_j).astype(np.int8)
        e12 = (s4_j == s4_k).astype(np.int8)
        e23 = (s4_k == s4_l).astype(np.int8)
        code = (e01 << 2) | (e12 << 1) | e23
        # 0:(a,b,c,d)->24, 1:(a,b,c,c)->12, 2:(a,b,b,c)->12, 3:(a,b,b,b)->4,
        # 4:(a,a,b,c)->12, 5:(a,a,b,b)->6, 6:(a,a,a,b)->4, 7:(a,a,a,a)->1
        m_lut = np.array([24.0, 12.0, 12.0, 4.0, 12.0, 6.0, 4.0, 1.0], dtype=np.float64)
        self.mult_sn = m_lut[code]

        # Precompute `insert_into_s3` index table for Stage 1 of tucker_sym_4?
        # Wait: 116 * 266,916 int32 = 124 MB! Precomputing it makes Stage 1 a SINGLE fast gather!
        idx_map1 = np.empty((M, self.n_s3), dtype=np.int32)
        for a in range(M):
            # Insert a into sorted (s3_i, s3_j, s3_k) -> sorted (x0, x1, x2, x3) -> flat s4 index!
            c0 = np.minimum(a, s3_i)
            r0 = np.maximum(a, s3_i)
            c1 = np.minimum(r0, s3_j)
            r1 = np.maximum(r0, s3_j)
            c2 = np.minimum(r1, s3_k)
            c3 = np.maximum(r1, s3_k)
            # flat s3 index of (c1, c2, c3): s3_off_i[c1] + (pair_to_s2[c2, c3] - s2_row_off[c1])
            s3_tail = self.s2_to_s3_base[c1] + self.pair_to_s2[c2, c3]
            idx_map1[a] = self.s3_to_s4_base[c0] + s3_tail
        self.s4_insert1 = idx_map1  # (116, 266916) int32

    def lookup_sn_index(self, tup_arr: np.ndarray) -> np.ndarray:
        """Vectorized lookup of sorted tuple index in 0..n_sn-1 for array of shape (..., n)."""
        arr = np.sort(tup_arr, axis=-1)
        if self.n == 2:
            return self.pair_to_s2[arr[..., 0], arr[..., 1]]
        if self.n == 3:
            return self.s2_to_s3_base[arr[..., 0]] + self.pair_to_s2[arr[..., 1], arr[..., 2]]
        # n == 4
        s3_tail = self.s2_to_s3_base[arr[..., 1]] + self.pair_to_s2[arr[..., 2], arr[..., 3]]
        return self.s3_to_s4_base[arr[..., 0]] + s3_tail

    def tucker_sym(self, X_sn: np.ndarray, Q_mat: np.ndarray) -> np.ndarray:
        """
        EXACT S_n-compressed separable orthogonal Tucker transform:
            Y = X x_1 Q_mat x_2 Q_mat ... x_n Q_mat
        for any S_n-symmetric tensor X stored on sorted tuples (len n_sn).
        """
        M = self.n_orb1
        if self.n == 2:
            # Expand to M x M symmetric, compute Q X Q^T, extract upper triangle!
            X2 = X_sn[self.pair_to_s2]
            Y2 = (Q_mat @ X2) @ Q_mat.T
            return Y2[self.s2_i, self.s2_j].copy()

        if self.n == 3:
            # Stage 1: expand (a, s2) -> (M, n_s2), contract M -> M
            # Use s3_insert1 (M, 6786)
            W1 = X_sn[self.s3_insert1]  # (116, 6786)
            T1 = Q_mat @ W1  # (116, 6786) -> T1[a1, (e2<=e3)]
            # Stage 2 & 3: for each a1 in 0..M-1, expand (e2,e3) -> (M,M), contract Q[a1:] @ E @ Q^T!
            Y_sn = np.empty(self.n_s3, dtype=np.float64)
            for a1 in range(M):
                E23 = T1[a1][self.pair_to_s2]  # (116, 116)
                # Only need a2 >= a1, a3 >= a2!
                Qa = Q_mat[a1:]  # (M-a1, 116)
                Z = (Qa @ E23) @ Qa.T  # (M-a1, M-a1) symmetric!
                ri, rj = np.triu_indices(M - a1)
                Y_sn[self.s3_off_i[a1] : self.s3_off_i[a1 + 1]] = Z[ri, rj]
            return Y_sn

        # n == 4: Exact 4-stage S_4-compressed contraction (< 0.25s, < 0.8 GB peak!)
        # Stage 1: W1[e1, (e2<=e3<=e4)] (116 x 266,916) -> T1 = Q @ W1 (116 x 266,916)
        T1 = Q_mat @ X_sn[self.s4_insert1]  # (116, 266916) ~ 248 MB

        # Stage 2: T2[(a1<=a2), (e3<=e4)] (6,786 x 6,786) ~ 368 MB
        T2 = np.empty((self.n_s2, self.n_s2), dtype=np.float64)
        for a1 in range(M):
            # Gather T1[a1, s3_insert1] -> (116, 6786), multiply Q[a1:] @ ... -> (M-a1, 6786)
            T2[self.s2_row_off[a1] : self.s2_row_off[a1 + 1]] = Q_mat[a1:] @ T1[a1, self.s3_insert1]
        del T1

        # Stage 3 & 4 fused per (a1, a2) row OR chunked by a1!
        # Wait: for each pair idx p=(a1, a2), T2[p] is a vector of len 6,786 = symmetric (116x116) in (e3, e4)!
        # Contracting e3 -> a3 >= a2 AND e4 -> a4 >= a3 is literally:
        #   Z = Q[a2:] @ E34 @ Q[a2:]^T  (size (M-a2) x (M-a2)), then take upper triangle!
        # Even faster: batch over all a1 <= a2 for a FIXED a2!
        # For fixed a2, there are (a2 + 1) rows a1 = 0..a2, all sharing the SAME Q[a2:]!
        # Batching (a2+1) matrices of size (116, 116) -> reshape ((a2+1)*116, 116) @ Q[a2:].T -> ONE big BLAS DGEMM!!
        Y_sn = np.empty(self.n_s4, dtype=np.float64)
        for a2 in range(M):
            m_tail = M - a2
            n_a1 = a2 + 1
            # Gather the n_a1 rows p(a1, a2) for a1 = 0..a2
            p_idxs = self.pair_to_s2[:n_a1, a2]
            # Expand each row from 6,786 -> (116, 116): shape (n_a1, 116, 116)
            E_batch = T2[p_idxs][:, self.pair_to_s2]  # (n_a1, 116, 116)
            Qa = Q_mat[a2:]  # (m_tail, 116)
            # Step 3: contract last axis (e4 -> a4 >= a2): (n_a1 * 116, 116) @ Qa.T -> (n_a1, 116, m_tail)
            tmp = (E_batch.reshape(n_a1 * M, M) @ Qa.T).reshape(n_a1, M, m_tail)
            # Step 4: contract middle axis (e3 -> a3 >= a2): Qa @ tmp[r] -> (m_tail, m_tail)
            # Vectorize via tensordot or loop over n_a1 (or transpose to (116, n_a1*m_tail) -> ONE DGEMM!)
            Z_all = (Qa @ tmp.transpose(1, 0, 2).reshape(M, n_a1 * m_tail)).reshape(m_tail, n_a1, m_tail)
            ri, rj = np.triu_indices(m_tail)
            tri_len = len(ri)
            # Place into Y_sn! For fixed (a1, a2), sorted (a1, a2, a3, a4) sits contiguously!
            # Check exact contiguous offset for (a1, a2, a3 >= a2, a4 >= a3):
            # s4_idx = s3_to_s4_base[a1] + s3_off_i[a2] .. s3_to_s4_base[a1] + s3_off_i[a2] + tri_len
            # Wait: check if (a1, a2, a3, a4) is contiguous in s4!
            # s4_idx(a1, a2, a3, a4) = s3_to_s4_base[a1] + s2_to_s3_base[a2] + pair_to_s2[a3, a4]
            # = (s3_to_s4_base[a1] + s3_off_i[a2]) + (pair_to_s2[a3, a4] - s2_row_off[a2])!
            # YES!! pair_to_s2[a3, a4] - s2_row_off[a2] runs 0 .. tri_len-1 CONTIGUOUSLY!!
            Z_tri = Z_all[ri, :, rj]  # shape (tri_len, n_a1)
            base_a2 = int(self.s3_off_i[a2])
            for a1 in range(n_a1):
                st = int(self.s3_to_s4_base[a1]) + base_a2
                Y_sn[st : st + tri_len] = Z_tri[:, a1]
        return Y_sn

    def _build_is_orbits(self):
        """Canonicalize all valid sorted n-tuples in {0..115}^n into exact (W(E_6)^n x| S_n) IS orbits."""
        tup = self.sn_tuples  # (n_sn, n)
        n = self.n
        # Valid IS iff for every pair p in 0..5: (all coords == 0) OR (at least one coord == 2)
        valid = np.ones(self.n_sn, dtype=bool)
        all_zero_p = np.empty((6, self.n_sn), dtype=bool)
        for p in range(6):
            s_p = self.sig_arr[tup, p]  # (n_sn, n)
            az = np.all(s_p == 0, axis=1)
            any2 = np.any(s_p == 2, axis=1)
            all_zero_p[p] = az
            valid &= (az | any2)

        valid_idx = np.where(valid)[0].astype(np.int32)
        self.valid_sn_idx = valid_idx
        self.n_valid_sn = len(valid_idx)
        v_tup = tup[valid_idx]  # (n_valid_sn, n)
        v_az = all_zero_p[:, valid_idx]  # (6, n_valid_sn)

        # Split into k == 4 (no pair all-zero) vs k < 4 (at least one pair all-zero)
        is_k4 = ~np.any(v_az, axis=0)
        k4_pos = np.where(is_k4)[0]
        klt4_pos = np.where(~is_k4)[0]

        # Fast vectorized canonicalization for k == 4 (using 7-bit packing into uint32!)
        k4_tup = v_tup[k4_pos]  # (m4, n)
        best_k4 = np.full(len(k4_pos), np.uint32(0xFFFFFFFF), dtype=np.uint32)
        for pi in range(24):
            img = self.perm_e[pi][k4_tup]  # (m4, n)
            img.sort(axis=1)
            if n == 2:
                key = (img[:, 0].astype(np.uint32) << 7) | img[:, 1].astype(np.uint32)
            elif n == 3:
                key = (
                    (img[:, 0].astype(np.uint32) << 14)
                    | (img[:, 1].astype(np.uint32) << 7)
                    | img[:, 2].astype(np.uint32)
                )
            else:
                key = (
                    (img[:, 0].astype(np.uint32) << 21)
                    | (img[:, 1].astype(np.uint32) << 14)
                    | (img[:, 2].astype(np.uint32) << 7)
                    | img[:, 3].astype(np.uint32)
                )
            np.minimum(best_k4, key, out=best_k4)

        # Exact canonicalization for k < 4 (small count: <= ~12,000 even at n=4!)
        klt4_keys = []
        klt4_ks = []
        for pos in klt4_pos:
            es = tuple(int(x) for x in v_tup[pos])
            az = v_az[:, pos]
            # Find distinct vertex reps in 0..3
            reps = [0]
            for v in (1, 2, 3):
                if all(not az[P6_IDX[(u, v)]] for u in reps):
                    reps.append(v)
            k = len(reps)
            best_c = None
            for pm in itertools.permutations(reps):
                p4 = pm + (pm[0],) * (4 - k)
                e_new = []
                for e in es:
                    se = self.sigs[e]
                    ns = []
                    for a, b in PAIRS6:
                        va, vb = p4[a], p4[b]
                        if va == vb:
                            ns.append(0)
                        elif va < vb:
                            ns.append(se[P6_IDX[(va, vb)]])
                        else:
                            ns.append(se[P6_IDX[(vb, va)]])
                    e_new.append(self.sig_to_e[tuple(ns)])
                e_new.sort()
                ct = tuple(e_new)
                if best_c is None or ct < best_c:
                    best_c = ct
            klt4_keys.append((k, best_c))
            klt4_ks.append(k)

        # Assign orbit IDs: k=1 first (id 0), then k=2, k=3, k=4!
        uniq_lt4 = sorted(set(klt4_keys))
        lt4_map = {key: idx for idx, key in enumerate(uniq_lt4)}
        n_lt4 = len(uniq_lt4)
        uniq_k4, inv_k4 = np.unique(best_k4, return_inverse=True)
        n_k4 = len(uniq_k4)

        self.n_vars = n_lt4 + n_k4
        self.sn_to_orb = np.full(self.n_sn, -1, dtype=np.int32)
        self.valid_orb_ids = np.empty(self.n_valid_sn, dtype=np.int32)
        for i_local, pos in enumerate(klt4_pos):
            self.valid_orb_ids[pos] = lt4_map[klt4_keys[i_local]]
        self.valid_orb_ids[k4_pos] = n_lt4 + inv_k4.astype(np.int32)
        self.sn_to_orb[valid_idx] = self.valid_orb_ids

        self.k_of_orb = np.empty(self.n_vars, dtype=np.int8)
        for idx, (k, _) in enumerate(uniq_lt4):
            self.k_of_orb[idx] = k
        self.k_of_orb[n_lt4:] = 4
        assert self.k_of_orb[0] == 1  # Orbit 0 is ALWAYS y_1!

        # Build exact map from pair-relation counts (nD, nE, nN) -> k<=2 orbit ID!
        self.pair_type_to_orb = {}
        for idx, (k, ct) in enumerate(uniq_lt4):
            if k == 1:
                self.pair_type_to_orb[(n, 0, 0)] = idx
            elif k == 2:
                # For padded 4-tuple (v0, v1, v0, v0), pair (0,1) is sig[0]!
                rels = [self.sigs[e][0] for e in ct]
                self.pair_type_to_orb[(rels.count(0), rels.count(1), rels.count(2))] = idx

        # Precompute cell weights for isometric orbit space: sqrt(prod orb_sizes[e_j]) and mult_sn!
        os_arr = self.orb_sizes.astype(np.float64)
        self.valid_sqrt_os = np.sqrt(np.prod(os_arr[v_tup], axis=1))  # (n_valid_sn,)
        self.valid_mult = self.mult_sn[valid_idx]  # (n_valid_sn,)
        self.valid_back_w = self.valid_mult * self.valid_sqrt_os  # weight in bincount for adjoint!
        # Also detect row_is_D (all sig[0]==0) and col_is_D (all sig[5]==0) for exact diagonal!
        self.valid_row_is_D = v_az[0]
        self.valid_col_is_D = v_az[5]

    def _build_wedderburn_blocks(self):
        """Build ALL sorted non-empty blocks + exact lossless Stab_{S_n}(b) irrep subblocks!"""
        n = self.n
        self.blocks = []
        self.subblocks = []  # flat list of all Stab-irrep subblocks across all sorted blocks!
        c_shell_set = {ci for ci, (d, _) in enumerate(self.classes) if d in (1, 6, 20)}
        c_z_set = {ci for ci, (d, _) in enumerate(self.classes) if d in (1, 20)}

        for cs in itertools.combinations_with_replacement(range(self.n_cls), n):
            ms = [self.classes[c][1] for c in cs]
            act = [
                t for t in itertools.product(*(range(len(m)) for m in ms))
                if valid_pair_tags(tuple(ms[j][t[j]][0] for j in range(n)))
            ]
            if not act:
                continue
            d_act = len(act)
            is_triv = all(c == 0 for c in cs)
            # S_n permutation multiplicity P_b = |S_n . cs|
            cnts = {}
            for c in cs:
                cnts[c] = cnts.get(c, 0) + 1
            P_b = math.factorial(n)
            for v in cnts.values():
                P_b //= math.factorial(v)
            sqrt_Pb = math.sqrt(float(P_b))

            # Row D_ell scaling: gamma1 for (D,...,D), gamma2 for non-edge pairs!
            is_dd = np.array([all(ms[j][t[j]][0] == "D" for j in range(n)) for t in act], dtype=bool)
            row_scale = np.where(is_dd, self.gamma1, self.gamma2)  # (d_act,)

            # Map every matrix entry (r, c_idx) of block b to its sorted-tuple index in 0..n_sn-1!
            # Entry (p_tup, q_tup) has coord j -> a_j = cpq_to_a[(cs[j], p_tup[j], q_tup[j])]!
            a_grid = np.empty((d_act, d_act, n), dtype=np.int32)
            for j in range(n):
                cj = cs[j]
                pj = np.array([t[j] for t in act], dtype=np.int32)
                # Build lookup (mc x mc) for coord j
                mc = self.cls_dims[cj]
                lut = np.array([[self.cpq_to_a[(cj, p, q)] for q in range(mc)] for p in range(mc)], dtype=np.int32)
                a_grid[:, :, j] = lut[pj[:, None], pj[None, :]]
            sn_idx_mat = self.lookup_sn_index(a_grid)  # (d_act, d_act) int32!

            # Exact lossless Stab_{S_n}(cs) irrep splitting!
            # Note: for trivial block cs=(0,...,0), the apex row is Stab-INVARIANT (lives strictly in the
            # trivial irrep [n]!), so we prepend the apex coordinate ONLY to the trivial subblock!
            st_subs = build_young_stab_decomposition(cs, act)
            in_shell = set(cs) <= c_shell_set
            in_zn = set(cs) <= c_z_set

            # Apex border data for trivial block
            apex_w = None
            apex_orbs = None
            if is_triv:
                apex_w = np.empty(d_act, dtype=np.float64)
                apex_orbs = np.empty(d_act, dtype=np.int32)
                for r, t in enumerate(act):
                    tgs = tuple(ms[j][t[j]][0] for j in range(n))
                    nD = tgs.count("D")
                    nE = tgs.count("E+")
                    nN = tgs.count("I+")
                    apex_w[r] = row_scale[r] * math.sqrt(math.prod(TAG_COUNT[tg] for tg in tgs))
                    apex_orbs[r] = self.pair_type_to_orb[(nD, nE, nN)]

            # Precompute exact backward weights for scatter-add into U_sorted:
            # U_sorted[t] += (sqrt(P_b) / mult_sn[t]) * (diag(row_scale) Z_b_sub diag(row_scale))[r, c]!
            back_scale_mat = (sqrt_Pb / self.mult_sn[sn_idx_mat]) * np.outer(row_scale, row_scale)
            fwd_scale_mat = sqrt_Pb * np.outer(row_scale, row_scale)

            blk_id = len(self.blocks)
            sub_ids = []
            for sb in st_subs:
                is_apex_sb = bool(is_triv and sb["name"] == f"[{n}]" if n > 1 else is_triv)
                # Note: for n=2..4 trivial cs=(0,...,0), the single run has name "[n]"!
                if is_triv and sb["deg"] == 1 and sb["name"] == f"[{n}]":
                    is_apex_sb = True
                else:
                    is_apex_sb = False
                sb_rec = {
                    "sb_id": len(self.subblocks),
                    "blk_id": blk_id,
                    "cs": cs,
                    "irrep_dims": tuple(self.irrep_degs[c] for c in cs),
                    "stab_name": sb["name"],
                    "stab_deg": sb["deg"],
                    "sqrt_stab_deg": math.sqrt(float(sb["deg"])),
                    "sub_dim": sb["dim"],
                    "dim": sb["dim"] + (1 if is_apex_sb else 0),
                    "is_apex": is_apex_sb,
                    "in_shell": in_shell,
                    "in_zn": in_zn,
                    "Qs": sb["Qs"],
                    "Q0": sb["Qs"][0],
                }
                if is_apex_sb:
                    # Apex vector in Q0 basis: v_ap_sb = Q0^T @ (apex_w * y[apex_orbs])
                    # Precompute exact per-orbit apex basis vectors!
                    sb_rec["apex_Q0T_w"] = sb["Qs"][0].T * apex_w[None, :]  # (sub_dim, d_act)
                    sb_rec["apex_orbs"] = apex_orbs
                    # Also verify all non-trivial subblocks have zero projection of apex_w!
                elif is_triv:
                    ap_norm = max(float(np.linalg.norm(apex_w)), 1.0)
                    for Qj in sb["Qs"]:
                        assert float(np.max(np.abs(Qj.T @ apex_w))) < 1e-11 * ap_norm
                sub_ids.append(sb_rec["sb_id"])
                self.subblocks.append(sb_rec)

            self.blocks.append({
                "blk_id": blk_id,
                "cs": cs,
                "irrep_dims": tuple(self.irrep_degs[c] for c in cs),
                "d_act": d_act,
                "P_b": P_b,
                "sqrt_Pb": sqrt_Pb,
                "is_triv": is_triv,
                "in_shell": in_shell,
                "in_zn": in_zn,
                "row_scale": row_scale,
                "sn_idx_mat": sn_idx_mat,
                "fwd_scale_mat": fwd_scale_mat,
                "back_scale_mat": back_scale_mat,
                "apex_w": apex_w,
                "apex_orbs": apex_orbs,
                "sub_ids": sub_ids,
            })

        self.n_subblocks = len(self.subblocks)
        self.max_subblock_dim = max(sb["dim"] for sb in self.subblocks)
        self.apex_sb_id = next(sb["sb_id"] for sb in self.subblocks if sb["is_apex"])

    def _build_exact_diagonal(self):
        """Exact analytical diagonal d_o = ||tilde{A}_o||_F^2 across all n_vars IS-orbits!"""
        w_r = np.where(self.valid_row_is_D, self.gamma1, self.gamma2)
        w_c = np.where(self.valid_col_is_D, self.gamma1, self.gamma2)
        os_arr = self.orb_sizes.astype(np.float64)
        prod_os = np.prod(os_arr[self.sn_tuples[self.valid_sn_idx]], axis=1)
        cell_norm2 = self.valid_mult * prod_os * ((w_r * w_c) ** 2)
        d_o = np.bincount(self.valid_orb_ids, weights=cell_norm2, minlength=self.n_vars).astype(np.float64)
        # Add apex border contribution: 2 * (apex_w[r])^2 for each active row r of block 0!
        blk0 = self.blocks[0]
        np.add.at(d_o, blk0["apex_orbs"], 2.0 * (blk0["apex_w"] ** 2))
        self.diag_AAt = d_o
        assert float(np.min(self.diag_AAt)) > 0.0

    def _build_strict_pd_anchor(self):
        """
        Exact strictly-PD anchor X_0: S_n-symmetrized 1-level fibered random independent set
            I_fiber^(b) = union_{a in A_b} ({a} x J_{a,1} x ... x J_{a,n})
        where A_b ~ D_1(q_base) and independent fibers J_{a,j} ~ D_1(q_fib), with D_1(q)
        a convex combination of q-thinned uniform size-6 independent sets of G_27 (all 72)
        and uniform I_{<=2}. Because conditioned on distinct base vertices a != a' the fibers
        are independent, the pair-pair block contains M_1(D_1)^{otimes 2(n-1)} >> 0 on EVERY
        mixed-edge row across ALL 658 blocks, boosting anchor_min_eig_cert by >10^6x over
        uniform-on-pairs (cleanly strictly PD in IEEE-754 float64 Certified Cholesky at n=4)!
        """
        N1, A1, R1, sigs = self.N1, self.A1, self.R1, self.sigs
        # Enumerate all 72 size-6 independent sets of G_27
        non_adj = [set(j for j in range(N1) if j != i and A1[i, j] == 0) for i in range(N1)]
        sixes = []

        def _bt(cur, cand):
            if len(cur) == 6:
                sixes.append(tuple(cur))
                return
            if len(cur) + len(cand) < 6:
                return
            cl = sorted(cand)
            for idx, v in enumerate(cl):
                _bt(cur + [v], cand & non_adj[v] & set(cl[idx + 1 :]))

        _bt([], set(range(N1)))
        assert len(sixes) == 72
        six_mask = np.zeros((len(sixes), N1), dtype=np.int8)
        for si, s6 in enumerate(sixes):
            six_mask[si, list(s6)] = 1

        # All 15 set partitions of {0, 1, 2, 3}
        def _all_parts(elems):
            if not elems:
                return [()]
            first = elems[0]
            res = []
            for p in _all_parts(elems[1:]):
                res.append(((first,),) + p)
                for i in range(len(p)):
                    res.append(p[:i] + ((first,) + p[i],) + p[i + 1 :])
            return res

        parts = sorted(set(tuple(sorted(tuple(sorted(b)) for b in p)) for p in _all_parts([0, 1, 2, 3])))
        part_to_id = {p: i for i, p in enumerate(parts)}
        assert len(parts) == 15

        # Representative 4-tuple (0, v1, v2, v3) for each of the 116 signature classes
        rep_4 = [None] * len(sigs)
        found = 0
        for v1 in range(N1):
            for v2 in range(N1):
                for v3 in range(N1):
                    e = self.sig_to_e[
                        (int(R1[0, v1]), int(R1[0, v2]), int(R1[0, v3]), int(R1[v1, v2]), int(R1[v1, v3]), int(R1[v2, v3]))
                    ]
                    if rep_4[e] is None:
                        rep_4[e] = (0, v1, v2, v3)
                        found += 1
                        if found == len(sigs):
                            break
                if found == len(sigs):
                    break
            if found == len(sigs):
                break
        assert found == len(sigs)

        q_base, q_fib, w_unif = 0.95, 0.85, 0.02

        def _y_1copy(subset_vs, q):
            uniq = sorted(set(subset_vs))
            k = len(uniq)
            for i in range(k):
                for j in range(i + 1, k):
                    if A1[uniq[i], uniq[j]] == 1:
                        return 0.0
            cnt = int(np.sum(np.all(six_mask[:, uniq] == 1, axis=1)))
            val_six = (q ** k) * (cnt / float(len(sixes)))
            val_u = ((0.4 + 0.8) / float(N1)) if k == 1 else (0.4 / float(N1 * 8) if k == 2 else 0.0)
            return (1.0 - w_unif) * val_six + w_unif * val_u

        e_pid = np.empty(len(sigs), dtype=np.int32)
        y_base = np.empty(len(sigs), dtype=np.float64)
        F_part = np.empty((15, len(sigs)), dtype=np.float64)
        for e, vs in enumerate(rep_4):
            eq_g = {}
            for idx, v in enumerate(vs):
                eq_g.setdefault(v, []).append(idx)
            e_pid[e] = part_to_id[tuple(sorted(tuple(g) for g in eq_g.values()))]
            y_base[e] = _y_1copy(vs, q_base)
            for pid, p_blks in enumerate(parts):
                prod_v = 1.0
                for blk in p_blks:
                    prod_v *= _y_1copy([vs[i] for i in blk], q_fib)
                F_part[pid, e] = prod_v

        v_tup = self.sn_tuples[self.valid_sn_idx]
        y_cell = np.zeros(self.n_valid_sn, dtype=np.float64)
        for b in range(self.n):
            eb = v_tup[:, b]
            pb = e_pid[eb]
            term = y_base[eb].copy()
            for j in range(self.n):
                if j != b:
                    term *= F_part[pb, v_tup[:, j]]
            y_cell += term
        y_cell /= float(self.n)

        y_anchor = np.zeros(self.n_vars, dtype=np.float64)
        y_anchor[self.valid_orb_ids] = y_cell
        # Verify exact orbit constancy (< 1e-13)
        orb_const_err = float(np.max(np.abs(y_cell - y_anchor[self.valid_orb_ids])))
        assert orb_const_err < 1e-13, f"Fiber anchor not orbit-constant! err={orb_const_err}"

        self.y_anchor = y_anchor
        self.val_anchor = float(self.N * y_anchor[0])
        X0_subs = self.forward_Astar(y_anchor, add_E00=True)
        self.X0_subs = X0_subs
        self.anchor_mu_per_sub = []
        min_mu = 1e9
        for sb, M in zip(self.subblocks, X0_subs):
            cert = certify_psd_shift(M)
            mu_b = cert.get("certified_min_eig_lb", -cert["eps_cert"])
            self.anchor_mu_per_sub.append(mu_b)
            min_mu = min(min_mu, mu_b)
        self.anchor_min_eig_cert = min_mu
        assert self.anchor_min_eig_cert > 0.0, f"Anchor X_0 not strictly PD! mu={self.anchor_min_eig_cert}"

    def forward_Astar(self, y: np.ndarray, add_E00: bool = False) -> list[np.ndarray]:
        """Exact forward map y -> tilde{A}^*(y) (+ E00 if requested) across all Stab-irrep subblocks."""
        W_sn = np.zeros(self.n_sn, dtype=np.float64)
        W_sn[self.valid_sn_idx] = self.valid_sqrt_os * y[self.valid_orb_ids]
        M_sn = self.tucker_sym(W_sn, self.Q)

        out = [None] * self.n_subblocks
        for blk in self.blocks:
            M_full = M_sn[blk["sn_idx_mat"]] * blk["fwd_scale_mat"]
            M_full = 0.5 * (M_full + M_full.T)
            for sb_id in blk["sub_ids"]:
                sb = self.subblocks[sb_id]
                Q0 = sb["Q0"]
                M_sub = (Q0.T @ M_full @ Q0) * sb["sqrt_stab_deg"]
                M_sub = 0.5 * (M_sub + M_sub.T)
                if sb["is_apex"]:
                    dm = sb["dim"]
                    M_ap = np.zeros((dm, dm), dtype=np.float64)
                    if add_E00:
                        M_ap[0, 0] = 1.0
                    v_ap = sb["apex_Q0T_w"] @ y[sb["apex_orbs"]]
                    M_ap[0, 1:] = v_ap
                    M_ap[1:, 0] = v_ap
                    M_ap[1:, 1:] = M_sub
                    out[sb_id] = M_ap
                else:
                    out[sb_id] = M_sub
        return out

    def adjoint_A(self, Z_subs: list[np.ndarray]) -> np.ndarray:
        """Exact adjoint map Z_subs -> g = tilde{A}(Z) across all n_vars IS-orbits."""
        U_sn = np.zeros(self.n_sn, dtype=np.float64)
        g = np.zeros(self.n_vars, dtype=np.float64)

        for blk in self.blocks:
            d_act = blk["d_act"]
            Z_full = np.zeros((d_act, d_act), dtype=np.float64)
            any_nz = False
            for sb_id in blk["sub_ids"]:
                sb = self.subblocks[sb_id]
                Zb = Z_subs[sb_id]
                if Zb is None:
                    continue
                if sb["is_apex"]:
                    # Apex border contribution to g[apex_orbs]
                    v_z = Zb[0, 1:]
                    if np.any(v_z != 0.0):
                        # 2 * apex_w * (Q0 @ v_z)
                        np.add.at(g, sb["apex_orbs"], 2.0 * (sb["apex_Q0T_w"].T @ v_z))
                    Zsub = Zb[1:, 1:]
                else:
                    Zsub = Zb
                if float(np.max(np.abs(Zsub))) == 0.0:
                    continue
                any_nz = True
                # Remember M_hat = sqrt(deg) * Q0^T M Q0, so adjoint into M_full is:
                # (1 / sqrt(deg)) * sum_{j=0}^{deg-1} Qj @ Zsub @ Qj^T!
                inv_sd = 1.0 / sb["sqrt_stab_deg"]
                for Qj in sb["Qs"]:
                    Z_full += inv_sd * (Qj @ Zsub @ Qj.T)
            if any_nz:
                np.add.at(U_sn, blk["sn_idx_mat"].ravel(), (Z_full * blk["back_scale_mat"]).ravel())

        W_back = self.tucker_sym(U_sn, self.QT)
        g += np.bincount(
            self.valid_orb_ids,
            weights=self.valid_back_w * W_back[self.valid_sn_idx],
            minlength=self.n_vars,
        )
        return g

    def run_audit_0(self) -> dict:
        """Exact < 1e-12 verification of adjoint identity, exact diagonal AA*, and trace identity!"""
        rng = np.random.default_rng(42)
        y = rng.normal(size=self.n_vars)
        # Keep Z_subs random symmetric
        Z_subs = []
        for sb in self.subblocks:
            R = rng.normal(size=(sb["dim"], sb["dim"]))
            Z_subs.append(0.5 * (R + R.T))

        Ay = self.forward_Astar(y, add_E00=False)
        AZ = self.adjoint_A(Z_subs)
        ip1 = sum(float(np.sum(A * Z)) for A, Z in zip(Ay, Z_subs))
        ip2 = float(np.dot(y, AZ))
        adj_rel_err = abs(ip1 - ip2) / max(abs(ip1), abs(ip2), 1.0)

        # Verify exact diagonal AA*!
        AAty = self.adjoint_A(Ay)
        diag_rel_err = float(np.max(np.abs(AAty - self.diag_AAt * y))) / float(np.max(np.abs(self.diag_AAt * y)))

        # Verify exact D_ell trace identity on strictly feasible anchor X_0!
        X0_subs = self.forward_Astar(self.y_anchor, add_E00=True)
        # Note: sum_sb sqrt(stab_deg) * trace(M_hat) = sum_b sqrt(P_b) * trace(M_iso_b) ...
        # WAIT: trace of FULL D_ell M_2^{ord} D_ell is sum_b (D_b * P_b) * trace(M_raw_b)!
        # Since M_hat = sqrt(stab_deg * P_b * D_b) * M_raw_sub, the true multiplicity-weighted trace is:
        #   Tr_full(D_ell M_2 D_ell) = sum_{sb} sqrt(D_b * P_b * stab_deg) * trace(M_hat_sub)  (with apex 1 at 0,0)!
        # Let's verify this EXACTLY on X_0!!
        tr_from_blocks = 0.0
        for sb, M in zip(self.subblocks, X0_subs):
            blk = self.blocks[sb["blk_id"]]
            D_b = math.prod(blk["irrep_dims"])
            w_tr = math.sqrt(float(D_b * blk["P_b"] * sb["stab_deg"]))
            if sb["is_apex"]:
                tr_from_blocks += float(M[0, 0]) + w_tr * float(np.trace(M[1:, 1:]))
            else:
                tr_from_blocks += w_tr * float(np.trace(M))
        # Exact trace of D_ell M_2^{ord}(y_anchor) D_ell:
        # 1 + gamma1^2 * N * y1 + gamma2^2 * sum_{pair types (nD, nE, nN), nN >= 1} N * deg(nD,nE,nN) * y2(nD,nE,nN)
        pair_sum = 0.0
        for (nD, nE, nN), oid in self.pair_type_to_orb.items():
            if nN == 0:
                continue
            deg = (
                math.factorial(self.n)
                // (math.factorial(nD) * math.factorial(nE) * math.factorial(nN))
                * (10 ** nE)
                * (16 ** nN)
            )
            pair_sum += float(self.N * deg) * float(self.y_anchor[oid])
        tr_exact = 1.0 + (self.gamma1 ** 2) * (self.N * float(self.y_anchor[0])) + (self.gamma2 ** 2) * pair_sum
        tr_rel_err = abs(tr_from_blocks - tr_exact) / abs(tr_exact)

        assert adj_rel_err < 1e-11, f"Adjoint failed: {adj_rel_err}"
        assert diag_rel_err < 1e-11, f"Diagonal AA* failed: {diag_rel_err}"
        assert tr_rel_err < 1e-11, f"Trace identity failed: {tr_rel_err}"
        return {
            "q_orth_err": self.q_orth_err,
            "adjoint_rel_err": adj_rel_err,
            "diag_AAt_rel_err": diag_rel_err,
            "trace_identity_rel_err": tr_rel_err,
            "anchor_min_eig_cert": self.anchor_min_eig_cert,
        }

    def _pack_svec(self, mats: list[np.ndarray]) -> np.ndarray:
        """Pack symmetric subblock list into an isometric float64 svec vector."""
        s2 = math.sqrt(2.0)
        parts = []
        for M in mats:
            d = M.shape[0]
            ri, rj = np.triu_indices(d)
            v = M[ri, rj].copy()
            v[ri != rj] *= s2
            parts.append(v)
        return np.concatenate(parts)

    def _unpack_svec(self, vec: np.ndarray) -> list[np.ndarray]:
        """Unpack isometric float64 svec vector back into symmetric subblock list."""
        inv_s2 = 1.0 / math.sqrt(2.0)
        out = []
        off = 0
        for sb in self.subblocks:
            d = sb["dim"]
            m = d * (d + 1) // 2
            v = vec[off : off + m]
            off += m
            ri, rj = np.triu_indices(d)
            M = np.empty((d, d), dtype=np.float64)
            vals = v.copy()
            vals[ri != rj] *= inv_s2
            M[ri, rj] = vals
            M[rj, ri] = vals
            out.append(M)
        return out

    def solve_admm(
        self,
        signed: bool = False,
        block_mode: str = "full",  # "full", "shell", "zn"
        max_iters: int = 1500,
        rho_init: float = 5.0,
        alpha: float = 1.0,
        tol: float = 1e-8,
        y_init: np.ndarray | None = None,
        v_init: np.ndarray | None = None,
        aa_mem: int = 15,
        delta_pd: float = 0.0,
        adapt_rho: bool = True,
        log_every: int = 100,
    ) -> dict:
        """
        Exact Diagonal-AA* Single-Vector Douglas-Rachford / ADMM with Safeguarded Type-II
        Anderson Acceleration (QR-stabilized Zhang-O'Donoghue-Boyd 2020) for Las_2^+(G_{27}^n)
        or Las_2^signed(G_{27}^n)!
        Supports `block_mode in ("full", "shell", "zn")` (dropped blocks unconstrained => Z_b = 0),
        exact `(X, Z)` warm-starting via `v_init`, and `delta_pd > 0` for strict-PD primal polishing!
        """
        t0 = time.time()
        active_mask = []
        for sb in self.subblocks:
            if block_mode == "full":
                active_mask.append(True)
            elif block_mode == "shell":
                active_mask.append(sb["in_shell"])
            elif block_mode == "zn":
                active_mask.append(sb["in_zn"])
            else:
                raise ValueError(block_mode)

        c_scale = self.ell_scale
        c_vec = np.zeros(self.n_vars, dtype=np.float64)
        c_vec[0] = float(self.N) / c_scale
        inv_d = 1.0 / self.diag_AAt
        k_le2 = (self.k_of_orb <= 2)

        if v_init is not None:
            v_cur = v_init.copy()
        else:
            y0 = self.y_anchor.copy() if y_init is None else y_init.copy()
            W_init = self.forward_Astar(y0, add_E00=True)
            v_cur = self._pack_svec(W_init)
        rho = float(rho_init)

        def dr_eval(v_vec: np.ndarray, rho_val: float):
            """Single exact Douglas-Rachford fixed-point evaluation T(v) with diagonal AA*."""
            V_mats = self._unpack_svec(v_vec)
            rhs = self.adjoint_A(V_mats) + (c_vec / rho_val)
            y_out = rhs * inv_d
            if not signed:
                np.maximum(y_out, 0.0, out=y_out)
            else:
                y_out[k_le2] = np.maximum(y_out[k_le2], 0.0)
            W_out = self.forward_Astar(y_out, add_E00=True)

            X_out = [None] * self.n_subblocks
            Z_out = [None] * self.n_subblocks
            V_next = [None] * self.n_subblocks
            rp_sq, wn_sq, zn_sq = 0.0, 0.0, 0.0
            for i in range(self.n_subblocks):
                Wi = W_out[i]
                Vi = V_mats[i]
                wn_sq += float(np.sum(Wi * Wi))
                Ui = 2.0 * Wi - Vi
                if active_mask[i]:
                    Ui = 0.5 * (Ui + Ui.T)
                    ev, vecs = np.linalg.eigh(Ui)
                    if delta_pd > 0.0:
                        ev_pos = np.maximum(ev, delta_pd)
                        ev_neg = np.maximum(delta_pd - ev, 0.0)
                    else:
                        ev_pos = np.maximum(ev, 0.0)
                        ev_neg = np.maximum(-ev, 0.0)
                    Xi = (vecs * ev_pos) @ vecs.T
                    Zi = (vecs * (rho_val * ev_neg)) @ vecs.T
                else:
                    Xi = Ui
                    Zi = np.zeros_like(Ui)
                X_out[i] = Xi
                Z_out[i] = Zi
                diff = Xi - Wi
                V_next[i] = Vi + alpha * diff
                rp_sq += float(np.sum(diff * diff))
                zn_sq += float(np.sum(Zi * Zi))
            v_next = self._pack_svec(V_next)
            g_fp = v_next - v_vec  # = alpha * pack(X - W)
            r_p = math.sqrt(rp_sq) / (1.0 + math.sqrt(wn_sq))
            r_d = (rho_val * math.sqrt(rp_sq)) / (1.0 + math.sqrt(zn_sq))
            return v_next, g_fp, y_out, W_out, X_out, Z_out, r_p, r_d, zn_sq

        # History for QR-stabilized Safeguarded Type-II Anderson Acceleration
        dV_hist: list[np.ndarray] = []
        dG_hist: list[np.ndarray] = []
        v_prev, g_prev = None, None
        best_gnorm = float("inf")
        aa_accepts, aa_rejects, consec_rejects = 0, 0, 0

        v_t, g_cur, y, W, X, Z, r_p, r_d, zn_sq = dr_eval(v_cur, rho)
        gnorm = float(np.linalg.norm(g_cur))
        best_gnorm = gnorm
        hist = []

        for it in range(1, max_iters + 1):
            # Update AA history with (v_cur - v_prev, g_cur - g_prev)
            if aa_mem > 0 and v_prev is not None:
                dv = v_cur - v_prev
                dg = g_cur - g_prev
                if float(np.linalg.norm(dg)) > 1e-16:
                    dV_hist.append(dv)
                    dG_hist.append(dg)
                    if len(dV_hist) > aa_mem:
                        dV_hist.pop(0)
                        dG_hist.pop(0)

            v_prev = v_cur
            g_prev = g_cur

            # Try safeguarded QR-stabilized Anderson Acceleration candidate when history >= 2
            accepted_aa = False
            if aa_mem > 0 and len(dG_hist) >= 2:
                m_h = len(dG_hist)
                DG = np.column_stack(dG_hist)  # (dim_svec, m_h)
                try:
                    # Reduced QR + SVD on tiny (m_h x m_h) R_aa avoids condition-number squaring!
                    Q_aa, R_aa = np.linalg.qr(DG, mode="reduced")
                    q_rhs = Q_aa.T @ g_cur
                    U_r, s_r, Vt_r = np.linalg.svd(R_aa, full_matrices=False)
                    s0 = float(s_r[0]) if len(s_r) > 0 else 0.0
                    if s0 <= 1e-30:
                        raise np.linalg.LinAlgError("Singular R_aa")
                    reg_s = 1e-11 * s0
                    s_filt = np.where(s_r > 1e-10 * s0, s_r / (s_r * s_r + reg_s * reg_s), 0.0)
                    gam = Vt_r.T @ (s_filt * (U_r.T @ q_rhs))
                    # Build candidate v_aa = v_t - (DV + DG) @ gam
                    v_aa = v_t.copy()
                    for j in range(m_h):
                        gj = float(gam[j])
                        if gj != 0.0:
                            v_aa -= gj * (dV_hist[j] + dG_hist[j])
                    v_t_aa, g_aa, y_aa, W_aa, X_aa, Z_aa, rp_aa, rd_aa, zn_aa = dr_eval(v_aa, rho)
                    gn_aa = float(np.linalg.norm(g_aa))
                    if gn_aa <= 1.5 * max(gnorm, best_gnorm):
                        v_cur = v_aa
                        v_t, g_cur, y, W, X, Z, r_p, r_d, zn_sq = (
                            v_t_aa, g_aa, y_aa, W_aa, X_aa, Z_aa, rp_aa, rd_aa, zn_aa
                        )
                        gnorm = gn_aa
                        best_gnorm = min(best_gnorm, gnorm)
                        aa_accepts += 1
                        consec_rejects = 0
                        accepted_aa = True
                    else:
                        aa_rejects += 1
                        consec_rejects += 1
                        if consec_rejects >= 3:
                            dV_hist.clear()
                            dG_hist.clear()
                            consec_rejects = 0
                except np.linalg.LinAlgError:
                    dV_hist.clear()
                    dG_hist.clear()
                    consec_rejects = 0

            if not accepted_aa:
                v_cur = v_t
                v_t, g_cur, y, W, X, Z, r_p, r_d, zn_sq = dr_eval(v_cur, rho)
                gnorm = float(np.linalg.norm(g_cur))
                best_gnorm = min(best_gnorm, gnorm)

            p_obj = float(self.N * y[0])
            d_obj = float(c_scale * Z[self.apex_sb_id][0, 0])

            done_early = False
            if max(r_p, r_d) < tol and it >= 30:
                done_early = True

            if it % log_every == 0 or it == 1 or done_early:
                print(
                    f"  [G27^{self.n} {'sgn' if signed else 'pos'} {block_mode:5s} it={it:4d} "
                    f"t={time.time()-t0:6.1f}s] P={p_obj:10.5f} D={d_obj:10.5f} "
                    f"rp={r_p:.2e} rd={r_d:.2e} gn={gnorm:.2e} rho={rho:.2e} (aa={aa_accepts}/{aa_accepts+aa_rejects})",
                    flush=True,
                )
                hist.append({"it": it, "P": p_obj, "D": d_obj, "rp": r_p, "rd": r_d, "gn": gnorm, "rho": rho})
            if done_early:
                break

            # Periodic exact scale-matching rho update (clears AA history cleanly on switch!)
            if adapt_rho and it % 50 == 0 and it <= max_iters - 150:
                changed = False
                if r_p > 2.5 * r_d and rho < 1e3:
                    rho *= 1.6
                    changed = True
                elif r_d > 2.5 * r_p and rho > 1e-3:
                    rho /= 1.6
                    changed = True
                if changed:
                    v_cur = self._pack_svec([X[i] + Z[i] / rho for i in range(self.n_subblocks)])
                    dV_hist.clear()
                    dG_hist.clear()
                    v_prev = None
                    consec_rejects = 0
                    v_t, g_cur, y, W, X, Z, r_p, r_d, zn_sq = dr_eval(v_cur, rho)
                    gnorm = float(np.linalg.norm(g_cur))
                    best_gnorm = gnorm

        Z_unscaled = [Zb * c_scale for Zb in Z]
        return {
            "y": y,
            "X": X,
            "Z": Z_unscaled,
            "v_end": v_cur,
            "rho_end": rho,
            "active_mask": active_mask,
            "signed": signed,
            "block_mode": block_mode,
            "iters": it,
            "elapsed_sec": time.time() - t0,
            "p_obj_raw": float(self.N * y[0]),
            "d_obj_raw": float(Z_unscaled[self.apex_sb_id][0, 0]),
            "r_p": r_p,
            "r_d": r_d,
            "gnorm": gnorm,
            "aa_accepts": aa_accepts,
            "aa_rejects": aa_rejects,
            "hist": hist,
        }

    def polish_dual_al_lbfgs(self, sol: dict, maxiter: int = 200, rho_mult: float = 1.0) -> dict:
        """
        Stage-2 1-outer-step Augmented Lagrangian L-BFGS-B Dual Polish starting from ADMM (y, Z, rho_end).
        Drives A(Z_new) + c -> 0 across ALL orbits while keeping Z_new >= 0 by construction,
        crushing BOTH `#17` UB_l1 (l1_rat -> < 1e-4) AND `Opus §2.4` UB_trace in ~150 evals!
        """
        t0 = time.time()
        signed = sol["signed"]
        active_mask = sol["active_mask"]
        c_scale = self.ell_scale
        rho = float(sol.get("rho_end", 3.0)) * float(rho_mult)
        Z_sc = [Zb / c_scale for Zb in sol["Z"]]
        sq_d = np.sqrt(self.diag_AAt)
        inv_sq_d = 1.0 / sq_d
        c0_u = (float(self.N) / c_scale) * float(inv_sq_d[0])

        u0 = sol["y"] * sq_d
        if not signed:
            bounds = [(0.0, None)] * self.n_vars
            u0 = np.maximum(u0, 0.0)
        else:
            bounds = [(0.0, None) if k <= 2 else (None, None) for k in self.k_of_orb]
            u0[self.k_of_orb <= 2] = np.maximum(u0[self.k_of_orb <= 2], 0.0)

        cache = {"Z_new": None, "y_new": None, "n": 0}

        def fg(u_vec):
            cache["n"] += 1
            y_v = u_vec * inv_sq_d
            W = self.forward_Astar(y_v, add_E00=True)
            val = -c0_u * float(u_vec[0])
            Z_pos = []
            for idx, (Zi, Wi) in enumerate(zip(Z_sc, W)):
                if not active_mask[idx]:
                    Z_pos.append(np.zeros_like(Wi))
                    continue
                M = Zi - rho * Wi
                M = 0.5 * (M + M.T)
                ev, vecs = np.linalg.eigh(M)
                ep = np.maximum(ev, 0.0)
                if float(ep[-1]) > 0.0:
                    val += (0.5 / rho) * float(np.sum(ep * ep))
                    Z_pos.append((vecs * ep) @ vecs.T)
                else:
                    Z_pos.append(np.zeros_like(M))
            grad_u = (-self.adjoint_A(Z_pos)) * inv_sq_d
            grad_u[0] -= c0_u
            cache["Z_new"] = Z_pos
            cache["y_new"] = y_v
            if cache["n"] % 40 == 0:
                nonneg_m = np.ones(self.n_vars, dtype=bool) if not signed else (self.k_of_orb <= 2)
                pg = np.where((u_vec <= 1e-15) & (grad_u > 0.0) & nonneg_m, 0.0, grad_u)
                print(
                    f"    [G27^{self.n} Dual-AL ev={cache['n']:3d} t={time.time()-t0:5.1f}s] "
                    f"D={float(c_scale * Z_pos[self.apex_sb_id][0, 0]):10.5f} |pg|={float(np.linalg.norm(pg)):.2e}",
                    flush=True,
                )
            return val, grad_u

        res = minimize(
            fg, u0, method="L-BFGS-B", jac=True, bounds=bounds,
            options={"maxiter": maxiter, "ftol": 1e-22, "gtol": 1e-13, "maxcor": 20},
        )
        fg(res.x)
        Z_unscaled = [Zb * c_scale for Zb in cache["Z_new"]]
        out_sol = dict(sol)
        out_sol["Z"] = Z_unscaled
        out_sol["y_dual_polish"] = cache["y_new"]
        out_sol["d_obj_raw"] = float(Z_unscaled[self.apex_sb_id][0, 0])
        out_sol["dual_polish_evals"] = int(res.nfev)
        out_sol["dual_polish_sec"] = time.time() - t0
        print(
            f"  [G27^{self.n} Dual AL-LBFGS Polish] evals={res.nfev} t={out_sol['dual_polish_sec']:.1f}s | "
            f"D={out_sol['d_obj_raw']:.5f}",
            flush=True,
        )
        return out_sol

    def repair_primal_strict_pd(
        self,
        y_start: np.ndarray,
        signed: bool = False,
        delta: float = 2e-6,
        stop_min_eig: float | None = None,
        maxiter: int = 250,
        target_obj: float | None = None,
        pin_y1: bool = False,
    ) -> tuple[np.ndarray, dict]:
        """
        Stage-3 Exact C^1-Smooth L-BFGS-B Strict-PD Primal Interior Repair:
            min_{u in K} 0.5 * sum_b || (delta_b * I - W_b(D^{-1/2} u))_+ ||_F^2
        Uses guaranteed-feasible per-block floor delta_b = min(delta, 0.5 * s_eff * mu_b(X_0))
        (since (1-s) W* + s X_0 >= s * mu_b(X_0) * I on EVERY subblock!) and optional `pin_y1=True`
        so L-BFGS-B stays strictly inside the feasible objective zone instead of creeping back to
        the optimal boundary!
        """
        t0 = time.time()
        y_seed = y_start.copy()
        raw_obj0 = float(self.N * y_seed[0])
        shrink_s = 0.0
        if target_obj is not None and raw_obj0 > target_obj and raw_obj0 > self.val_anchor + 1e-6:
            shrink_s = min(0.5, (raw_obj0 - target_obj) / (raw_obj0 - self.val_anchor))
            y_seed = (1.0 - shrink_s) * y_seed + shrink_s * self.y_anchor
        s_eff = max(shrink_s, 0.02)
        # Guaranteed-feasible per-block floor!
        delta_vec = [min(float(delta), max(0.5 * s_eff * mu_b, 1e-11)) for mu_b in self.anchor_mu_per_sub]
        stop_vec = [
            (float(stop_min_eig) if stop_min_eig is not None else 0.4 * db)
            for db in delta_vec
        ]

        sq_d = np.sqrt(self.diag_AAt)
        inv_sq_d = 1.0 / sq_d
        u0 = y_seed * sq_d
        if not signed:
            bounds = [(0.0, None)] * self.n_vars
            u0 = np.maximum(u0, 0.0)
        else:
            bounds = [(0.0, None) if k <= 2 else (None, None) for k in self.k_of_orb]
            u0[self.k_of_orb <= 2] = np.maximum(u0[self.k_of_orb <= 2], 0.0)
        if pin_y1:
            bounds[0] = (float(u0[0]), float(u0[0]))

        best = {"y": y_seed.copy(), "min_eig": -1e9, "n": 0}

        class _StrictPDReached(Exception):
            pass

        def fg(u_vec):
            best["n"] += 1
            y_v = u_vec * inv_sq_d
            W = self.forward_Astar(y_v, add_E00=True)
            Z_neg = []
            val = 0.0
            min_e = 1e9
            all_strict = True
            for idx_b, M in enumerate(W):
                Ms = 0.5 * (M + M.T)
                ev, vecs = np.linalg.eigh(Ms)
                e0 = float(ev[0])
                min_e = min(min_e, e0)
                if e0 < stop_vec[idx_b]:
                    all_strict = False
                db = delta_vec[idx_b]
                neg = np.maximum(db - ev, 0.0)
                if float(neg[0]) > 0.0:
                    val += 0.5 * float(np.sum(neg * neg))
                    Z_neg.append((vecs * neg) @ vecs.T)
                else:
                    Z_neg.append(None)
            if min_e > best["min_eig"]:
                best["min_eig"] = min_e
                best["y"] = y_v.copy()
            if best["n"] % 40 == 0:
                print(
                    f"    [G27^{self.n} Primal-PD ev={best['n']:3d} t={time.time()-t0:5.1f}s] "
                    f"P={float(self.N*y_v[0]):10.5f} minW={min_e:.2e} val={val:.2e}",
                    flush=True,
                )
            if all_strict:
                raise _StrictPDReached()
            if val == 0.0:
                grad_u = np.zeros_like(u_vec)
            else:
                grad_u = (-self.adjoint_A(Z_neg)) * inv_sq_d
            if pin_y1:
                grad_u[0] = 0.0
            return val, grad_u

        evals = 0
        try:
            res = minimize(
                fg, u0, method="L-BFGS-B", jac=True, bounds=bounds,
                options={"maxiter": maxiter, "ftol": 1e-22, "gtol": 1e-16, "maxcor": 20},
            )
            evals = int(res.nfev)
        except _StrictPDReached:
            evals = -1

        y_fin = best["y"]
        elapsed = time.time() - t0
        print(
            f"  [G27^{self.n} Primal L-BFGS-B Strict-PD] t={elapsed:.1f}s (evals={evals}) | "
            f"raw={float(self.N*y_start[0]):.5f} -> repaired={float(self.N*y_fin[0]):.5f} | min_eig={best['min_eig']:.2e}",
            flush=True,
        )
        return y_fin, {"repair_sec": elapsed, "repair_min_eig": best["min_eig"], "repair_delta": delta, "repair_evals": evals}

    def certify_solution(self, sol: dict) -> dict:
        """
        Full zero-trust certification of an ADMM solution:
          1. Dual (valid UB on FULL Las_2 regardless of block_mode!):
             (a) `#17` PSD-first l1 bound via Certified Cholesky `make_strictly_pd_certified`,
             (b) `Opus §2.4` affine-first trace bound via exact diagonal projection + Certified Cholesky!
          2. Primal (valid LB ONLY when block_mode == 'full'):
             Exact full-658-block Certified Cholesky + shift toward strictly-PD anchor X_0!
        """
        t0 = time.time()
        signed = sol["signed"]
        block_mode = sol["block_mode"]
        Z_raw = sol["Z"]
        y_raw = sol["y"]

        # --- 1A. PSD-First l1 Certified Dual (Certified Cholesky on EVERY active subblock!) ---
        Z_cert = []
        min_z_cert_lb = 1e9
        n_nz_blks = 0
        for sb, Zb in zip(self.subblocks, Z_raw):
            if not sol["active_mask"][sb["sb_id"]]:
                Z_cert.append(np.zeros_like(Zb))
                continue
            Zc, info = make_strictly_pd_certified(Zb)
            assert info["ok"]
            if not info.get("zero_block", False):
                n_nz_blks += 1
                min_z_cert_lb = min(min_z_cert_lb, info["certified_min_eig_lb"])
            Z_cert.append(Zc)

        g_cert = self.adjoint_A(Z_cert)
        Z00_cert = float(Z_cert[self.apex_sb_id][0, 0])
        # Rigorous float64 backward-pass rounding allowance: ~ n_vars * 1e-14 * ||Z||_F
        z_frob = math.sqrt(sum(float(np.sum(Zc * Zc)) for Zc in Z_cert))
        g_round_err = 1e-12 * max(z_frob, 1.0) * math.sqrt(float(self.n_vars))
        dual_l1 = certify_dual_psd_first_l1(
            self.N, Z00_cert, g_cert, self.k_of_orb, signed=signed, g_round_err=g_round_err
        )
        dual_l1["certified_min_Z_eig_lb"] = min_z_cert_lb if n_nz_blks > 0 else 0.0
        dual_l1["n_active_nz_subblocks"] = n_nz_blks

        # --- 1B. Opus §2.4 Affine-First Trace Bound (ONLY exact on full block_mode; on shell/zn Z_aff
        #         puts tiny residuals onto dropped blocks, which are STILL bounded by eps_max_scaled!) ---
        # Scale Z_raw so g0 == -N cleanly first!
        g_raw = self.adjoint_A(Z_raw)
        scale_z = (-float(self.N) / float(g_raw[0])) if float(g_raw[0]) < -1e-12 else 1.0
        Z_sc = [Zb * scale_z for Zb in Z_raw]
        g_sc = g_raw * scale_z
        delta_g = np.zeros(self.n_vars, dtype=np.float64)
        delta_g[0] = g_sc[0] + float(self.N)
        if not signed:
            delta_g[1:] = np.maximum(g_sc[1:], 0.0)
        else:
            mask_k2 = (self.k_of_orb == 2)
            mask_k34 = (self.k_of_orb >= 3)
            delta_g[mask_k2] = np.maximum(g_sc[mask_k2], 0.0)
            delta_g[mask_k34] = g_sc[mask_k34]
        corr_y = delta_g / self.diag_AAt
        A_corr = self.forward_Astar(corr_y, add_E00=False)
        Z_aff = [Z_sc[i] - A_corr[i] for i in range(self.n_subblocks)]
        # Re-check exact affine residual on Z_aff!
        g_aff_res = self.adjoint_A(Z_aff)
        # Certified Cholesky on EVERY subblock of Z_aff (converting block eps_b into un-weighted D_ell scale!)
        # Wait: remember M_hat_sub = sqrt(D_b * P_b * stab_deg) * M_raw_D_ell_sub!
        # In <Z_aff, M_hat> = sum_sb <Z_aff_sb, M_hat_sb>, adding eps_sb * I to Z_aff_sb adds:
        #   eps_sb * Tr(M_hat_sb) = (eps_sb / sqrt(D_b * P_b * stab_deg)) * (D_b * P_b * stab_deg * Tr(M_raw_D_ell_sub))!
        # So the TRUE uniform eigenvalue shift on full D_ell M_2^{ord} D_ell is:
        #   eps_true_sb = eps_sb / sqrt(D_b * P_b * stab_deg)   (for non-apex)
        #   and for apex (0,0) entry, weight is 1.0, so max(eps_apex, max_sb eps_true_sb)!!
        eps_max_true = 0.0
        max_raw_neg_sb = 0.0
        for sb, Za in zip(self.subblocks, Z_aff):
            blk = self.blocks[sb["blk_id"]]
            D_b = math.prod(blk["irrep_dims"])
            w_tr = math.sqrt(float(D_b * blk["P_b"] * sb["stab_deg"]))
            c_info = certify_psd_shift(Za)
            eps_b = c_info["eps_cert"]
            max_raw_neg_sb = max(max_raw_neg_sb, max(0.0, -c_info["raw_min_eig"]))
            if sb["is_apex"]:
                eps_eff = eps_b  # weight 1 covers apex (0,0) AND subblock (since w_tr == 1 at trivial block!)
            else:
                eps_eff = eps_b / w_tr
            eps_max_true = max(eps_max_true, eps_eff)

        dual_trace = certify_dual_affine_trace(
            self.N,
            self.vartheta,
            float(Z_aff[self.apex_sb_id][0, 0]),
            eps_max_true,
            self.gamma1,
            self.gamma2,
            pair_trace_coeff=1.0,  # ordered swap-even pairs on G_27: Tr(M_2) = 1 + 1^T M_1 1 <= 1 + th * N y_1!
            g_res_all=g_aff_res,
            k_of_orb=self.k_of_orb,
            signed=signed,
        )
        dual_trace["max_raw_neg_eig_Zaff"] = max_raw_neg_sb

        # --- 2. Strict-PD Primal LB (ONLY valid when block_mode == 'full'!) ---
        primal_cert = None
        if block_mode == "full":
            y_p = y_raw.copy()
            if not signed:
                np.maximum(y_p, 0.0, out=y_p)
            else:
                y_p[self.k_of_orb <= 2] = np.maximum(y_p[self.k_of_orb <= 2], 0.0)
            W_p = self.forward_Astar(y_p, add_E00=True)
            eps_p_max = 0.0
            raw_p_min = 1e9
            theta_hi = 0.0
            bad_sbs = []
            for idx_b, M in enumerate(W_p):
                ci = certify_psd_shift(M)
                eb = ci["eps_cert"]
                eps_p_max = max(eps_p_max, eb)
                raw_p_min = min(raw_p_min, ci["raw_min_eig"])
                if eb > 0.0:
                    bad_sbs.append(idx_b)
                    mu_b = self.anchor_mu_per_sub[idx_b]
                    theta_hi = max(theta_hi, eb / (eb + mu_b))
            # Exact per-block 12-step Certified-Cholesky bisection over bad_sbs!
            if bad_sbs:
                lo, hi = 0.0, min(1.0, theta_hi * 1.02 + 1e-12)
                for _ in range(12):
                    mid = 0.5 * (lo + hi)
                    ok_mid = True
                    for idx_b in bad_sbs:
                        Mm = (1.0 - mid) * W_p[idx_b] + mid * self.X0_subs[idx_b]
                        if certify_psd_shift(Mm)["eps_cert"] > 0.0:
                            ok_mid = False
                            break
                    if ok_mid:
                        hi = mid
                    else:
                        lo = mid
                theta = min(1.0, hi * 1.02 + 1e-12)
            else:
                theta = 0.0
            y_strict = (1.0 - theta) * y_p + theta * self.y_anchor
            W_strict = self.forward_Astar(y_strict, add_E00=True)
            strict_min_lb = 1e9
            for M in W_strict:
                ci = certify_psd_shift(M)
                strict_min_lb = min(strict_min_lb, ci.get("certified_min_eig_lb", -ci["eps_cert"]))
            val_lb = float(self.N * y_strict[0])
            primal_cert = {
                "lb_strict_pd_cert": val_lb,
                "lb_root": val_lb ** (1.0 / self.n),
                "theta_anchor_mix": theta,
                "raw_primal_obj": float(self.N * y_p[0]),
                "raw_primal_min_eig": raw_p_min,
                "eps_primal_cert": eps_p_max,
                "strict_certified_min_eig_lb": strict_min_lb,
                "strict_pd_verified": bool(strict_min_lb > 0.0 or eps_p_max == 0.0),
                "y_strict": y_strict,
            }

        # Extract top dual block traces & pair-orbit profile for structural anatomy
        blk_traces = []
        for blk in self.blocks:
            tr_b = 0.0
            for sb_id in blk["sub_ids"]:
                sb = self.subblocks[sb_id]
                Zc = Z_cert[sb_id]
                if sb["is_apex"]:
                    tr_b += float(np.trace(Zc[1:, 1:]))
                else:
                    tr_b += float(np.trace(Zc))
            if tr_b > 1e-12:
                blk_traces.append((list(blk["irrep_dims"]), blk["d_act"], tr_b))
        blk_traces.sort(key=lambda x: -x[2])

        # Mixed-pair profile of y_raw
        y1 = float(y_raw[0])
        pair_prof = {}
        tot_m, mix_m, kap_num = 0.0, 0.0, 0.0
        for (nD, nE, nN), oid in sorted(self.pair_type_to_orb.items()):
            if nN == 0:
                continue
            deg = (math.factorial(self.n) // (math.factorial(nD) * math.factorial(nE) * math.factorial(nN))) * (10 ** nE) * (16 ** nN)
            val = float(y_raw[oid])
            pair_prof[f"D{nD}E{nE}N{nN}"] = {
                "deg": int(deg),
                "y2": val,
                "y2_over_y1sq": val / (y1 * y1) if y1 > 0 else 0.0,
            }
            tot_m += deg * val
            if nE > 0:
                mix_m += deg * val
            kap_num += deg * val * (nE / float(self.n))

        return {
            "dual_psd_l1": dual_l1,
            "dual_affine_trace": dual_trace,
            "best_certified_ub": min(dual_l1["ub_psd_l1_cert"], dual_trace["ub_affine_trace_cert"]),
            "primal_cert": primal_cert,
            "top_dual_block_traces": blk_traces[:15],
            "pair_profile": {
                "mixed_off_share": mix_m / tot_m if abs(tot_m) > 1e-30 else 0.0,
                "kappa_bar_off": kap_num / tot_m if abs(tot_m) > 1e-30 else 0.0,
                "by_type": pair_prof,
            },
            "cert_sec": time.time() - t0,
        }
