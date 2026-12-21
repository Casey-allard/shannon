#!/opt/homebrew/opt/python@3.15/bin/python3
"""H_0-reduced 3-point Terwilliger / Lasserre-2 SDP on P_d(vartheta) for C_q^d.

Exact symmetry reduction under Aut(C_q^d) = Z_q^d semidirect B_d (order q^d * 2^d * d!)
and S_3 triple symmetry, projected onto the optimal-face frequency subspace
Z = {0} U (Z_q^d \\ B_0) where B_0 = {-(q-3)/2 .. (q-3)/2}^d.
"""
from __future__ import annotations

import itertools
import math
import time
from collections import defaultdict
from dataclasses import dataclass

import cvxpy as cp
import numpy as np
import scipy.sparse as sp


# ---------------------------------------------------------------------------
# Basic combinatorics: partitions, Young tableaux, Young symmetrizers
# ---------------------------------------------------------------------------
def partitions(n: int):
    def rec(rem: int, max_p: int, cur: list[int]):
        if rem == 0:
            yield tuple(cur)
            return
        for p in range(min(rem, max_p), 0, -1):
            yield from rec(rem - p, p, cur + [p])
    yield from rec(n, n, [])


def _perm_sign(p: tuple[int, ...]) -> int:
    inv = 0
    for i in range(len(p)):
        for j in range(i + 1, len(p)):
            if p[i] > p[j]:
                inv += 1
    return -1 if (inv & 1) else 1


def _compose_perm(p: tuple[int, ...], q: tuple[int, ...]) -> tuple[int, ...]:
    # (p o q)(i) = p[q[i]]
    return tuple(p[q[i]] for i in range(len(p)))


def young_symmetrizer(lam: tuple[int, ...]) -> dict[tuple[int, ...], float]:
    """Return c_lam = b_lam * a_lam as a dict {perm: coeff} in Q[S_n].

    Standard tableau filled row-by-row with 0..n-1.
    """
    n = sum(lam)
    if n == 0:
        return {(): 1.0}
    rows: list[list[int]] = []
    cur = 0
    for r in lam:
        rows.append(list(range(cur, cur + r)))
        cur += r
    max_len = lam[0]
    cols: list[list[int]] = []
    for c in range(max_len):
        cols.append([row[c] for row in rows if c < len(row)])

    def group_perms(blocks: list[list[int]]) -> list[tuple[int, ...]]:
        lists = [list(itertools.permutations(b)) for b in blocks]
        out = []
        for combo in itertools.product(*lists):
            p = list(range(n))
            for b, pb in zip(blocks, combo):
                for src, dst in zip(b, pb):
                    p[src] = dst
            out.append(tuple(p))
        return out

    row_perms = group_perms(rows)
    col_perms = group_perms(cols)
    res: dict[tuple[int, ...], float] = defaultdict(float)
    for b in col_perms:
        sb = _perm_sign(b)
        for a in row_perms:
            res[_compose_perm(b, a)] += sb
    return {p: c for p, c in res.items() if abs(c) > 0}


def build_isotypic_basis(lam: tuple[int, ...], allowed_modes: tuple[int, ...], must_have_mode: int | None = None, allow_all_zero: bool = False):
    """Orthonormal basis for im(c_lam) inside span(allowed_modes^n) in the real cos/sin basis.

    If must_have_mode is given, restricts to tuples containing must_have_mode at least once
    (plus the all-zero tuple if allow_all_zero is True).
    Returns: (basis_tuples, U) where U has shape (len(basis_tuples), mult).
    """
    n = sum(lam)
    if n == 0:
        if must_have_mode is not None and not allow_all_zero:
            return [], np.zeros((0, 0))
        return [()], np.ones((1, 1))

    all_t = list(itertools.product(allowed_modes, repeat=n))
    if must_have_mode is not None:
        tuples = [t for t in all_t if (must_have_mode in t) or (allow_all_zero and all(x == 0 for x in t))]
    else:
        tuples = all_t
    if not tuples:
        return [], np.zeros((0, 0))

    idx = {t: i for i, t in enumerate(tuples)}
    m = len(tuples)
    cs = young_symmetrizer(lam)
    # Apply c_lam: p sends basis vector e_{t_0,...,t_{n-1}} to e_{t_{p^{-1}(0)},...}
    # Since c_lam is applied to each basis vector, build matrix C of shape (m, m).
    # Note: the action is left action: (p * t)[p[i]] = t[i], i.e. new_t[dst] = t[src].
    C = np.zeros((m, m), dtype=float)
    for p, coef in cs.items():
        # precompute perm inverse for clarity: new_t[p[i]] = t[i]
        for j, t in enumerate(tuples):
            nt = [0] * n
            for i in range(n):
                nt[p[i]] = t[i]
            nt_t = tuple(nt)
            if nt_t in idx:
                C[idx[nt_t], j] += coef
    # Orthonormal basis for column space of C via SVD
    u, s, _ = np.linalg.svd(C, full_matrices=False)
    rank = int(np.sum(s > 1e-10 * (s[0] if len(s) else 1.0)))
    return tuples, u[:, :rank]


# ---------------------------------------------------------------------------
# Orbit canonicalization
# ---------------------------------------------------------------------------
def signed_res(x: int, q: int) -> int:
    x %= q
    if x > q // 2:
        x -= q
    return x


def in_Z(v: tuple[int, ...], q: int) -> bool:
    if all(x == 0 for x in v):
        return True
    h = q // 2
    return any(x == h or x == q - h for x in v)


def canon_vec(v: tuple[int, ...], q: int) -> tuple[int, ...]:
    return tuple(sorted(min(x % q, (-x) % q) for x in v))


def canon_triple(a: tuple[int, ...], b: tuple[int, ...], c: tuple[int, ...], q: int) -> tuple[tuple[int, int, int], ...]:
    d = len(a)
    half = q // 2
    best = None
    for p, r, s in ((a, b, c), (a, c, b), (b, a, c), (b, c, a), (c, a, b), (c, b, a)):
        cols = []
        for j in range(d):
            t = (p[j] % q, r[j] % q, s[j] % q)
            for x in t:
                if x != 0:
                    if x > half:
                        t = ((-t[0]) % q, (-t[1]) % q, (-t[2]) % q)
                    break
            cols.append(t)
        cols.sort()
        key = tuple(cols)
        if best is None or key < best:
            best = key
    return best


def canon_pair_bd(a: tuple[int, ...], b: tuple[int, ...], q: int) -> tuple[tuple[int, int], ...]:
    d = len(a)
    half = q // 2
    cols = []
    for j in range(d):
        x, y = a[j] % q, b[j] % q
        if x != 0:
            if x > half:
                x, y = (-x) % q, (-y) % q
        elif y > half:
            y = (-y) % q
        cols.append((x, y))
    cols.sort()
    return tuple(cols)


# ---------------------------------------------------------------------------
# Terwilliger / Lasserre-2 SDP Builder on P_d(rho) for C_q^d
# ---------------------------------------------------------------------------
@dataclass
class BlockSpec:
    name: str
    lam: tuple[int, ...]
    mu: tuple[int, ...]
    k: int
    size: int
    # For each variable var_idx (0..n_vars-1), store sparse (rows, cols, vals) for M0, M1, MQ
    # var_idx 0..n_a-1 are the lambda_chi variables (in Z), var_idx n_a..n_a+n_t-1 are T_hat variables
    A0_rows: np.ndarray
    A0_cols: np.ndarray
    A0_vals: np.ndarray
    A0_vars: np.ndarray
    A1_rows: np.ndarray
    A1_cols: np.ndarray
    A1_vals: np.ndarray
    A1_vars: np.ndarray
    AQ_rows: np.ndarray
    AQ_cols: np.ndarray
    AQ_vals: np.ndarray
    AQ_vars: np.ndarray
    # Constant (lambda_0) contributions (from fixing lambda_0 = q^d * c^2)
    C0: np.ndarray
    C1: np.ndarray
    CQ: np.ndarray


class TerwilligerPdModel:
    def __init__(self, q: int, d: int, rho: float | None = None, verbose: bool = True):
        assert q in (5, 7), "only odd prime cycles 5,7 supported"
        self.q = q
        self.d = d
        self.n = q**d
        self.half = q // 2
        if rho is None:
            rho = q * math.cos(math.pi / q) / (1.0 + math.cos(math.pi / q))
        self.rho = float(rho)
        self.target = self.rho**d
        self.c = self.target / self.n
        self.lambda0 = self.target * self.c  # q^d * c^2

        t0 = time.perf_counter()
        self.V = list(itertools.product(range(q), repeat=d))
        self.v_idx = {v: i for i, v in enumerate(self.V)}

        # Physical orbits of a(delta) = E[x_0 x_delta]
        self.a_orbits = sorted({canon_vec(v, q) for v in self.V})
        self.n_a = len(self.a_orbits)
        self.a_idx = {o: i for i, o in enumerate(self.a_orbits)}

        # Frequency orbits in Z = {0} U (Z_q^d \ B_0)
        self.Z_list = [k for k in self.V if in_Z(k, q)]
        self.Z_orbits = sorted({canon_vec(k, q) for k in self.Z_list})
        self.Z_orb_idx = {o: i for i, o in enumerate(self.Z_orbits)}
        self.n_z = len(self.Z_orbits)  # includes (0,)*d at index 0

        self.B0_orbits = sorted({canon_vec(k, q) for k in self.V if not in_Z(k, q)})
        self.all_k_orbits = sorted({canon_vec(k, q) for k in self.V})

        # Fourier transform matrix P[k_orb, a_orb] = sum_{delta in a_orb} cos(2 pi k.delta / q)
        orb_members = defaultdict(list)
        for v in self.V:
            orb_members[canon_vec(v, q)].append(v)
        self.a_orb_sizes = np.array([len(orb_members[o]) for o in self.a_orbits], dtype=float)

        k_reps = {}
        for k in self.V:
            ko = canon_vec(k, q)
            if ko not in k_reps:
                k_reps[ko] = k

        def build_P(ko_list):
            P = np.zeros((len(ko_list), self.n_a), dtype=float)
            for ik, ko in enumerate(ko_list):
                k = k_reps[ko]
                for ia, ao in enumerate(self.a_orbits):
                    s = 0.0
                    for delta in orb_members[ao]:
                        dot = sum(k[j] * delta[j] for j in range(d)) % q
                        s += math.cos(2.0 * math.pi * dot / q)
                    P[ik, ia] = s
            return P

        self.P_Z = build_P(self.Z_orbits)      # row 0 is DC (lambda_0)
        self.P_B0 = build_P(self.B0_orbits)    # all must equal 0

        # Enumerate non-DC S_3 x B_d orbits of zero-sum triples (chi1, chi2, chi3) in Z^3
        t_orbits_set = set()
        for ko in self.Z_orbits[1:]:  # skip (0,)*d
            a = k_reps[ko]
            for b in self.Z_list:
                if b == (0,) * d:
                    continue
                c_vec = tuple((-a[j] - b[j]) % q for j in range(d))
                if c_vec == (0,) * d or not in_Z(c_vec, q):
                    continue
                t_orbits_set.add(canon_triple(a, b, c_vec, q))
        self.t_orbits = sorted(t_orbits_set)
        self.n_t = len(self.t_orbits)
        self.t_idx = {o: i for i, o in enumerate(self.t_orbits)}

        # Precompute q_tilde(d) = 2 cos(pi * d / q) for integer d in [-2*half, 2*half]
        self.q1d = {m: 2.0 * math.cos(math.pi * m / q) for m in range(-2 * self.half, 2 * self.half + 1)}

        # Build the exact B_d-isotypic blocks in the real cos/sin basis on Z
        self.blocks = self._build_blocks()
        self.build_time = time.perf_counter() - t0
        if verbose:
            sizes = sorted([b.size for b in self.blocks], reverse=True)
            print(
                f"[model q={q} d={d} rho={self.rho:.6f}] "
                f"n_a={self.n_a} n_z={self.n_z} n_t={self.n_t} "
                f"blocks={len(self.blocks)} max={sizes[0]} sum={sum(sizes)} "
                f"built in {self.build_time:.2f}s"
            )

    def _triple_var_and_coeff(self, chi: tuple[int, ...], chip: tuple[int, ...]) -> tuple[int, float, float, float]:
        """Return (var_type, var_idx, m0_coef, mq_coef) for (F M F^dagger)_{chi, chip}.

        var_type:
          0 -> zero
          1 -> lambda_0 (constant = self.lambda0)
          2 -> lambda_z (var_idx in 1..n_z-1)
          3 -> T_hat    (var_idx in 0..n_t-1)
        """
        diff = tuple((chi[j] - chip[j]) % self.q for j in range(self.d))
        if not in_Z(diff, self.q):
            return 0, 0, 0.0, 0.0
        zero = (0,) * self.d
        # q_tilde factor using signed differences bar(chi) - bar(chip)
        qt = 1.0
        for j in range(self.d):
            qt *= self.q1d[signed_res(chi[j], self.q) - signed_res(chip[j], self.q)]
        if chi == zero or chip == zero or diff == zero:
            # T_hat(diff, -chi, chip) = c * lambda_z for the unique nonzero orbit z
            nz = chip if chi == zero else chi
            if nz == zero:
                return 1, 0, self.c, qt
            zi = self.Z_orb_idx[canon_vec(nz, self.q)]
            return 2, zi, self.c, qt
        # All three nonzero in Z
        mchi = tuple((-chi[j]) % self.q for j in range(self.d))
        ti = self.t_idx[canon_triple(diff, mchi, chip, self.q)]
        return 3, ti, 1.0, qt

    def _build_blocks(self) -> list[BlockSpec]:
        q, d, half = self.q, self.d, self.half
        odd_modes = tuple(range(1, half + 1))         # 1..half
        even_modes = tuple(range(0, half + 1))        # 0..half

        # Precompute 1D real-basis-to-complex-exp expansions:
        # e_0 -> [(0, 1.0)]
        # cos_m -> [(+m, 1/sqrt(2)), (-m, 1/sqrt(2))]
        # sin_m -> [(+m, -i/sqrt(2)), (-m, +i/sqrt(2))]
        s2 = 1.0 / math.sqrt(2.0)

        def expand_mode_tuple(odd_t: tuple[int, ...], even_t: tuple[int, ...]):
            """Return list of (chi_tuple, real_coeff_times_i_pow_k) where sign already accounts for (-i)^k * i^k."""
            # Each factor in odd_t gives (+m, +s2), (-m, -s2); factor (-i)^k cancels with conj in bra!
            choices = []
            for m in odd_t:
                choices.append(((m, s2), (q - m, -s2)))
            for m in even_t:
                if m == 0:
                    choices.append(((0, 1.0),))
                else:
                    choices.append(((m, s2), (q - m, s2)))
            out = []
            for combo in itertools.product(*choices):
                chi = tuple(x[0] for x in combo)
                coef = 1.0
                for x in combo:
                    coef *= x[1]
                out.append((chi, coef))
            return out

        # Optimization: group basis vectors by their exact unordered-within-odd/even frequency-orbit?
        # Even simpler: compute (odd_basis_tuple, even_basis_tuple) -> U_col entries,
        # and build M in the (odd_t, even_t) basis FIRST using B_d-invariant pairings, then project U^T M U!
        blocks: list[BlockSpec] = []
        for k in range(d + 1):
            for lam in partitions(k):
                if len(lam) > half:
                    continue
                for mu in partitions(d - k):
                    if len(mu) > half + 1:
                        continue
                    # Build im(c_lam) in odd_modes^k and im(c_mu) in even_modes^(d-k)
                    # Note: must have at least one `half` in either odd_t or even_t, OR all zero.
                    o_all, U_o_all = build_isotypic_basis(lam, odd_modes)
                    o_b0, U_o_b0 = build_isotypic_basis(lam, tuple(range(1, half)))
                    e_all, U_e_all = build_isotypic_basis(mu, even_modes)
                    e_b0, U_e_b0 = build_isotypic_basis(mu, tuple(range(0, half)))

                    # Keep only vectors orthogonal to pure B_0 (except DC in k=0, mu=(d,))
                    # Build joint basis in Z: tuples (ot, et) with half in ot or half in et (or all 0).
                    # Project full tensor product U_o_all x U_e_all onto the Z-mask!
                    # Actually, since c_lam x c_mu commutes with the Z-mask projection,
                    # simply masking rows of U_o_all x U_e_all to Z-tuples and taking SVD gives
                    # the exact orthonormal basis of (W_lam x W_mu) cap Z!
                    if U_o_all.shape[1] == 0 or U_e_all.shape[1] == 0:
                        continue
                    z_pairs = []
                    o_idx = {t: i for i, t in enumerate(o_all)}
                    e_idx = {t: i for i, t in enumerate(e_all)}
                    for ot in o_all:
                        o_has_h = (half in ot)
                        for et in e_all:
                            if o_has_h or (half in et) or (k == 0 and all(x == 0 for x in et)):
                                z_pairs.append((ot, et))
                    if not z_pairs:
                        continue
                    # Form masked Kronecker matrix
                    mo, ro = U_o_all.shape
                    me, re = U_e_all.shape
                    # Rows indexed by z_pairs, cols by ro * re
                    Z_mat = np.zeros((len(z_pairs), ro * re), dtype=float)
                    for r_i, (ot, et) in enumerate(z_pairs):
                        oi = o_idx[ot]
                        ei = e_idx[et]
                        Z_mat[r_i, :] = np.outer(U_o_all[oi, :], U_e_all[ei, :]).ravel()
                    # Check column norms and extract orthonormal basis via SVD
                    u_z, s_z, _ = np.linalg.svd(Z_mat, full_matrices=False)
                    rk = int(np.sum(s_z > 1e-10 * (s_z[0] if len(s_z) else 1.0)))
                    if rk == 0:
                        continue
                    U = u_z[:, :rk]  # shape (len(z_pairs), rk)

                    # Now compute the sparse matrices in the (z_pairs) basis, then transform by U^T * U!
                    # Actually, since z_pairs can be up to ~100-400 for d=4, wait: how big is z_pairs for d=4?
                    # At d=4, max len(z_pairs) = 3^2 * 4^2 = 144 or 3 * 4^3 = 192!
                    # Better: exploit B_d invariance of (M)_{chi, chip} — wait, for each pair (ot, et), (ot', et'),
                    # we only need to expand one representative chi of (ot, et) and sum over all chi' of (ot', et')!
                    # Check: if M is B_d-invariant, <phi_1 | M | phi_2> = sum_{chi in exp(1)} c_1(chi) sum_{chi' in exp(2)} c_2(chi') M_{chi, chi'}.
                    # Since exp(1) is a single (Z_2)^d orbit of size 2^s, every chi in exp(1) gives the EXACT SAME sum!
                    # Wait: check sign! If we flip coord j on both chi and chi', M is unchanged AND c_1(chi)*c_2(chi') is unchanged!
                    # Let's verify: for sin_m(x), flipping sign multiplies c_1 by -1 AND multiplies c_2 by -1, product = +1!
                    # So picking ONE chi0 = (ot, et) (all positive coords!) multiplies by the number of signs 2^s (s = # nonzero coords in (ot,et))!
                    # Wait: we need the sign of the matching coord in chi' to carry its coefficient correctly, which exp(2) already has!
                    # And wait: if coord j has mode 0 in et, flipping coord j is trivial. If mode > 0 in ot (odd) vs et' (even), they can't both be nonzero in the same block since ot and ot' occupy the SAME positions 0..k-1!
                    # So for every pair (ot, et) and (ot', et') in the same block, the factor 2^{s(ot,et)} is exact!
                    # Let's double check! For m=0 vs m>0 in et and et':
                    # If et[j] == 0 and et'[j] > 0: chi0 has 0 at j; flipping chi'[j] gives (+m, s2) and (-m, s2), which sum properly!
                    # If et[j] > 0 and et'[j] == 0: chi0 has +m at j (with coeff s2), -m also gives the exact same value with coeff s2, so multiplying by 2*s2^2 = 1 gives exact!
                    # If both > 0: chi0 has +m (coeff s2), -m gives the exact same sum (since flipping j negates both chi and chi'), times 2*s2^2 = 1!
                    # Wait — what about factors of s2 from et[j]=0 (1.0) vs et'[j]>0 (s2)? Just multiply by (2**s_pos) * c_chi0 * c_chip!
                    m_z = len(z_pairs)
                    # Build a dict of (var_code -> dense m_z x m_z matrix) using sparse lists
                    # var_code: -1 = const(lambda_0), 0..n_z-2 = lambda_z, n_z-1.. = T_hat
                    # Wait: remember diagonal term of M1 and MQ is delta_{chi, chip} * lambda_{chi}!
                    # For orthonormal real basis (ot, et), <ot, et | X | ot', et'> = delta_{(ot,et),(ot',et')} * lambda_{(ot,et)}!
                    exp_pos = []
                    exp_all = []
                    for ot, et in z_pairs:
                        chi0 = ot + et
                        s_nz = sum(1 for x in chi0 if x != 0)
                        c0 = (s2 ** s_nz) * (2.0 ** s_nz)  # wait: 2^s_nz * s2^s_nz = sqrt(2)^s_nz
                        exp_pos.append((chi0, c0))
                        exp_all.append(expand_mode_tuple(ot, et))

                    # Accumulate sparse contributions in the z_pairs basis for each variable
                    var_M0 = defaultdict(lambda: ([], [], []))
                    var_MQ = defaultdict(lambda: ([], [], []))
                    # Only compute upper triangle (p <= r) and symmetrize!
                    for p in range(m_z):
                        chi0, c0 = exp_pos[p]
                        # Note: if p == r, X contributes lambda_{canon(chi0)}
                        for r in range(p, m_z):
                            # Check parity compatibility quickly? Already same k, so always compatible.
                            acc0: dict[int, float] = {}
                            accQ: dict[int, float] = {}
                            for chip, cp_val in exp_all[r]:
                                vt, vi, m0c, qtc = self._triple_var_and_coeff(chi0, chip)
                                if vt == 0:
                                    continue
                                w = c0 * cp_val
                                if vt == 1:
                                    key = -1
                                    v0 = w * m0c
                                    vQ = w * qtc * m0c
                                elif vt == 2:
                                    key = vi - 1  # 0..n_z-2
                                    v0 = w * m0c
                                    vQ = w * qtc * m0c
                                else:
                                    key = (self.n_z - 1) + vi
                                    v0 = w
                                    vQ = w * qtc
                                acc0[key] = acc0.get(key, 0.0) + v0
                                accQ[key] = accQ.get(key, 0.0) + vQ
                            for key, val in acc0.items():
                                if abs(val) > 1e-14:
                                    rs, cs, vs = var_M0[key]
                                    rs.append(p); cs.append(r); vs.append(val)
                                    if p != r:
                                        rs.append(r); cs.append(p); vs.append(val)
                            for key, val in accQ.items():
                                if abs(val) > 1e-14:
                                    rs, cs, vs = var_MQ[key]
                                    rs.append(p); cs.append(r); vs.append(val)
                                    if p != r:
                                        rs.append(r); cs.append(p); vs.append(val)

                    # Transform each variable's matrix by U^T * A_v * U, and assemble sparse COO for cvxpy
                    # Note: X is diagonal in z_pairs: X[p, p] = lambda_{canon(chi0)}
                    var_X_diag = defaultdict(list)
                    for p, (chi0, _) in enumerate(exp_pos):
                        zi = self.Z_orb_idx[canon_vec(chi0, q)]
                        key = -1 if zi == 0 else (zi - 1)
                        var_X_diag[key].append(p)

                    all_keys = sorted(set(var_M0.keys()) | set(var_MQ.keys()) | set(var_X_diag.keys()))
                    C0 = np.zeros((rk, rk), dtype=float)
                    C1 = np.zeros((rk, rk), dtype=float)
                    CQ = np.zeros((rk, rk), dtype=float)
                    a0_r, a0_c, a0_v, a0_k = [], [], [], []
                    a1_r, a1_c, a1_v, a1_k = [], [], [], []
                    aq_r, aq_c, aq_v, aq_k = [], [], [], []

                    for key in all_keys:
                        # Build B0, BX, BQ in the U-basis (rk x rk)
                        if key in var_M0:
                            rs, cs, vs = var_M0[key]
                            A0_sp = sp.csr_matrix((vs, (rs, cs)), shape=(m_z, m_z))
                            B0 = U.T @ (A0_sp @ U)
                        else:
                            B0 = np.zeros((rk, rk), dtype=float)
                        if key in var_MQ:
                            rs, cs, vs = var_MQ[key]
                            AQ_sp = sp.csr_matrix((vs, (rs, cs)), shape=(m_z, m_z))
                            BQ_t = U.T @ (AQ_sp @ U)
                        else:
                            BQ_t = np.zeros((rk, rk), dtype=float)
                        if key in var_X_diag:
                            idx_list = var_X_diag[key]
                            BX = U[idx_list, :].T @ U[idx_list, :]
                        else:
                            BX = np.zeros((rk, rk), dtype=float)

                        B0 = 0.5 * (B0 + B0.T)
                        B1 = 0.5 * ((BX - B0) + (BX - B0).T)
                        BQ = 0.5 * ((BX - BQ_t) + (BX - BQ_t).T)

                        if key == -1:
                            C0 += self.lambda0 * B0
                            C1 += self.lambda0 * B1
                            CQ += self.lambda0 * BQ
                        else:
                            for mat, ar, ac, av, ak in (
                                (B0, a0_r, a0_c, a0_v, a0_k),
                                (B1, a1_r, a1_c, a1_v, a1_k),
                                (BQ, aq_r, aq_c, aq_v, aq_k),
                            ):
                                rr, cc = np.nonzero(np.abs(mat) > 1e-13)
                                if len(rr):
                                    ar.append(rr); ac.append(cc); av.append(mat[rr, cc])
                                    ak.append(np.full(len(rr), key, dtype=np.int32))

                    def cat_i(lst):
                        return np.concatenate(lst).astype(np.int32) if lst else np.zeros(0, dtype=np.int32)
                    def cat_f(lst):
                        return np.concatenate(lst).astype(np.float64) if lst else np.zeros(0, dtype=np.float64)

                    blocks.append(BlockSpec(
                        name=f"k{k}_{lam}_{mu}",
                        lam=lam,
                        mu=mu,
                        k=k,
                        size=rk,
                        A0_rows=cat_i(a0_r), A0_cols=cat_i(a0_c), A0_vals=cat_f(a0_v), A0_vars=cat_i(a0_k),
                        A1_rows=cat_i(a1_r), A1_cols=cat_i(a1_c), A1_vals=cat_f(a1_v), A1_vars=cat_i(a1_k),
                        AQ_rows=cat_i(aq_r), AQ_cols=cat_i(aq_c), AQ_vals=cat_f(aq_v), AQ_vars=cat_i(aq_k),
                        C0=C0, C1=C1, CQ=CQ,
                    ))
        return blocks

    def verify_against_bruteforce(self, seed: int = 0) -> dict:
        """Verify block matrices M0, M1, MQ identically against full q^d x q^d matrices
        built from a random feasible x in P_d (wait: random real x with B_0=0, sum=rho^d,
        averaged over Z_q^d semidirect B_d)."""
        rng = np.random.default_rng(seed)
        q, d, n = self.q, self.d, self.n
        # Build a random real x with x >= 0 (actually any real x works for verifying linear identities;
        # use a small perturbation around c*1 so x in (0,1) and all clique sums < 1!)
        raw = rng.normal(size=(q,) * d)
        fh = np.fft.fftn(raw)
        # Zero out B_0 \ {0}
        for idx in itertools.product(range(q), repeat=d):
            if idx != (0,) * d and not in_Z(idx, q):
                fh[idx] = 0.0
        fh[(0,) * d] = 0.0
        pert = np.real(np.fft.ifftn(fh))
        pert = pert / np.max(np.abs(pert)) * (0.2 * self.c)
        x = np.full((q,) * d, self.c) + pert
        assert abs(np.sum(x) - self.target) < 1e-12
        assert np.all(x > 0) and np.all(x < 1)

        # Compute full averaged a_phys(delta), t_phys(v, w), and mQ_phys(v, w) via FFTs
        fx = np.fft.fftn(x)  # unnormalized
        lam_full = np.abs(fx) ** 2 / n  # = E[|xhat(chi)|^2] = sum_delta a(delta) e^{-2pi i chi.delta/q}
        # Average lam_full over B_d
        lam_z = np.zeros(self.n_z)
        lam_cnt = np.zeros(self.n_z)
        for k in self.V:
            if in_Z(k, q):
                zi = self.Z_orb_idx[canon_vec(k, q)]
                lam_z[zi] += lam_full[k]
                lam_cnt[zi] += 1.0
        lam_z /= lam_cnt
        assert abs(lam_z[0] - self.lambda0) < 1e-12

        # Compute T_hat(a, b, c) = (1 / n^2) * E[xhat(a) xhat(b) xhat(c)] = (1 / n^2) * Re(fx[a]*fx[b]*fx[c])
        t_val = np.zeros(self.n_t)
        t_cnt = np.zeros(self.n_t)
        for a in self.Z_list:
            if a == (0,) * d:
                continue
            for b in self.Z_list:
                if b == (0,) * d:
                    continue
                c_vec = tuple((-a[j] - b[j]) % q for j in range(d))
                if c_vec == (0,) * d or not in_Z(c_vec, q):
                    continue
                ti = self.t_idx[canon_triple(a, b, c_vec, q)]
                t_val[ti] += float(np.real(fx[a] * fx[b] * fx[c_vec])) / (n * n)
                t_cnt[ti] += 1.0
        t_val /= t_cnt

        # Check physical M0, M1, MQ directly for small n (<= 64)
        z_vec = np.concatenate([lam_z[1:], t_val])
        # Compute full physical M0, M1, MQ on V x V averaged over Aut(C_q^d)
        x_flat = x.reshape(n)
        M0_full = np.zeros((n, n))
        M1_full = np.zeros((n, n))
        MQ_full = np.zeros((n, n))
        Q_offs = list(itertools.product([0, 1], repeat=d))
        # Generate Aut(C_q^d) = translations x signed perms (only feasible for n <= 49)
        if n <= 49:
            perms_bd = []
            for p in itertools.permutations(range(d)):
                for sgn in itertools.product([-1, 1], repeat=d):
                    perms_bd.append((p, sgn))
            # Build shift-averaged M0, X, MQ first, then average over B_d
            def shift_avg(y_arr, weight_fn):
                M = np.zeros((n, n))
                for u in self.V:
                    w = weight_fn(u)
                    for iv, v in enumerate(self.V):
                        uv = tuple((u[j] + v[j]) % q for j in range(d))
                        for iw, wv in enumerate(self.V):
                            uw = tuple((u[j] + wv[j]) % q for j in range(d))
                            M[iv, iw] += w * y_arr[uv] * y_arr[uw]
                return M / n

            # For MQ centered at Q = {0,1}^d, shift by u: sum_{z in u+Q} x_z
            M0_s = shift_avg(x, lambda u: x[u])
            X_s = shift_avg(x, lambda u: 1.0)
            MQ_s = shift_avg(x, lambda u: 1.0 - sum(x[tuple((u[j] + zo[j]) % q for j in range(d))] for zo in Q_offs))
            # Note: MQ_s is centered at {0,1}^d, so shift M0_s and X_s and average over B_d
            def bd_avg(M):
                out = np.zeros((n, n))
                for p, sgn in perms_bd:
                    idx_map = [self.v_idx[tuple((sgn[j] * v[p[j]]) % q for j in range(d))] for v in self.V]
                    out += M[np.ix_(idx_map, idx_map)]
                return out / len(perms_bd)

            M0_full = bd_avg(M0_s)
            X_full = bd_avg(X_s)
            M1_full = X_full - M0_full
            # For MQ, apply D F MQ_s F^dagger D^dagger FIRST, then B_d average in Fourier space!
            F = np.zeros((n, n), dtype=complex)
            for ik, k in enumerate(self.V):
                for iv, v in enumerate(self.V):
                    dot = sum(k[j] * v[j] for j in range(d)) % q
                    F[ik, iv] = np.exp(-2j * math.pi * dot / q) / math.sqrt(n)
            D = np.diag([np.exp(1j * math.pi * sum(signed_res(k[j], q) for j in range(d)) / q) for k in self.V])
            MQ_hat = D @ F @ MQ_s @ F.conj().T @ D.conj().T
            MQ_hat_bd = np.zeros_like(MQ_hat)
            for p, sgn in perms_bd:
                idx_map = [self.v_idx[tuple((sgn[j] * v[p[j]]) % q for j in range(d))] for v in self.V]
                MQ_hat_bd += MQ_hat[np.ix_(idx_map, idx_map)]
            MQ_hat_bd /= len(perms_bd)
            # Restrict M0, M1, MQ_hat_bd to Z subspace in Fourier basis
            z_idx = [i for i, k in enumerate(self.V) if in_Z(k, q)]
            e0 = np.sort(np.linalg.eigvalsh((F @ M0_full @ F.conj().T)[np.ix_(z_idx, z_idx)]))
            e1 = np.sort(np.linalg.eigvalsh((F @ M1_full @ F.conj().T)[np.ix_(z_idx, z_idx)]))
            eQ = np.sort(np.linalg.eigvalsh(MQ_hat_bd[np.ix_(z_idx, z_idx)]))

            # Collect eigenvalues from our blocks (with irrep degree mults!)
            def block_eigs(kind: str):
                vals = []
                for b in self.blocks:
                    mat = self._eval_block(b, z_vec, kind)
                    ev = np.linalg.eigvalsh(mat)
                    deg = math.comb(d, b.k) * _specht_dim(b.lam) * _specht_dim(b.mu)
                    for e in ev:
                        vals.extend([float(e)] * deg)
                return np.sort(np.array(vals))

            be0 = block_eigs("M0")
            be1 = block_eigs("M1")
            beQ = block_eigs("MQ")
            return {
                "max_diff_M0": float(np.max(np.abs(e0 - be0))),
                "max_diff_M1": float(np.max(np.abs(e1 - be1))),
                "max_diff_MQ": float(np.max(np.abs(eQ - beQ))),
                "M0_min_eig": float(be0[0]),
                "M1_min_eig": float(be1[0]),
                "MQ_min_eig": float(beQ[0]),
                "MQ_hat_imag_max": float(np.max(np.abs(MQ_hat_bd.imag))),
            }
        return {"skipped": True}

    def _eval_block(self, b: BlockSpec, z_vec: np.ndarray, kind: str) -> np.ndarray:
        if kind == "M0":
            r, c, v, k, C = b.A0_rows, b.A0_cols, b.A0_vals, b.A0_vars, b.C0
        elif kind == "M1":
            r, c, v, k, C = b.A1_rows, b.A1_cols, b.A1_vals, b.A1_vars, b.C1
        else:
            r, c, v, k, C = b.AQ_rows, b.AQ_cols, b.AQ_vals, b.AQ_vars, b.CQ
        M = C.copy()
        if len(r):
            np.add.at(M, (r, c), v * z_vec[k])
        return 0.5 * (M + M.T)

    def build_and_solve(self, use_MQ: bool = True, objective: str = "phi", extra_rlt3_cuts=None, verbose: bool = True) -> dict:
        """Build and solve the H_0-reduced 3-point Terwilliger SDP using CLARABEL."""
        t0 = time.perf_counter()
        n_vars = (self.n_z - 1) + self.n_t
        a_var = cp.Variable(self.n_a, name="a")
        z_var = cp.Variable(n_vars, name="z")  # [lambda_1..lambda_{n_z-1}, t_0..t_{n_t-1}]

        cons = []
        # 1. Exact normalization & B_0 = 0 equalities on a
        eq_mats = []
        eq_rhs = []
        # lambda_0 = q^d * c^2
        cons.append(self.P_Z[0, :] @ a_var == self.lambda0)
        # lambda_chi = 0 for chi in B_0 \ {0}
        if len(self.P_B0) > 0:
            cons.append(self.P_B0 @ a_var == 0.0)
        # Link z_var[0..n_z-2] == P_Z[1:, :] @ a_var
        cons.append(z_var[: self.n_z - 1] == self.P_Z[1:, :] @ a_var)

        # 2. Box RLT-2: 0 <= a_o <= c (and a_o >= 2c - 1)
        cons.append(a_var >= 0.0)
        cons.append(a_var <= self.c)
        if 2.0 * self.c - 1.0 > 0:
            cons.append(a_var >= 2.0 * self.c - 1.0)

        # 3. Clique RLT-2 (and C x C RLT-2):
        Q_offs = list(itertools.product([0, 1], repeat=self.d))
        seen_q = set()
        q_rows = []
        for u in self.V:
            row = np.zeros(self.n_a)
            for zo in Q_offs:
                delta = tuple((zo[j] - u[j]) % self.q for j in range(self.d))
                row[self.a_idx[canon_vec(delta, self.q)]] += 1.0
            key = tuple(int(round(x)) for x in row)
            if key not in seen_q:
                seen_q.add(key)
                q_rows.append(row)
        Q_mat = np.array(q_rows)
        cons.append(Q_mat @ a_var <= self.c)
        L = 2**self.d
        if (L + 1) * self.c - 1.0 > 0:
            cons.append(Q_mat @ a_var >= (L + 1) * self.c - 1.0)

        # C x C RLT-2: (1 - sum_{Q1} x)(1 - sum_{Q2} x) >= 0
        # For shift s = u2 - u1, sum_{z1, z2 in Q} a(s + z2 - z1) >= 2^{d+1} c - 1
        if 2 * L * self.c - 1.0 > 0:
            # Build Q-autocorrelation counts once
            q_diff = defaultdict(int)
            for z1 in Q_offs:
                for z2 in Q_offs:
                    dd = tuple((z2[j] - z1[j]) % self.q for j in range(self.d))
                    q_diff[dd] += 1
            cc_rows = []
            for s in self.a_orbits:
                row = np.zeros(self.n_a)
                for dd, cnt in q_diff.items():
                    vec = tuple((s[j] + dd[j]) % self.q for j in range(self.d))
                    row[self.a_idx[canon_vec(vec, self.q)]] += cnt
                cc_rows.append(row)
            cons.append(np.array(cc_rows) @ a_var >= 2 * L * self.c - 1.0)

        # 4. Also lambda_z >= 0 explicitly
        cons.append(z_var[: self.n_z - 1] >= 0.0)

        # 5. SDP blocks M0 >= 0, M1 >= 0, (and optionally MQ >= 0)
        psd_cons = []
        # Fast sparse linear map: vec(M) = A_sp @ z_var + vec(C)
        for b in self.blocks:
            rk = b.size
            kinds = [("M0", b.A0_rows, b.A0_cols, b.A0_vals, b.A0_vars, b.C0),
                     ("M1", b.A1_rows, b.A1_cols, b.A1_vals, b.A1_vars, b.C1)]
            if use_MQ:
                kinds.append(("MQ", b.AQ_rows, b.AQ_cols, b.AQ_vals, b.AQ_vars, b.CQ))
            for kname, rr, cc, vv, kk, Cmat in kinds:
                if rk == 1:
                    # scalar inequality!
                    row = np.zeros(n_vars)
                    if len(rr):
                        np.add.at(row, kk, vv)
                    cons.append(row @ z_var + float(Cmat[0, 0]) >= 0.0)
                else:
                    # column-major flat index = rr + rk * cc (for cvxpy reshape((rk, rk), order='F'))
                    flat_idx = rr + rk * cc
                    A_sp = sp.csc_matrix((vv, (flat_idx, kk)), shape=(rk * rk, n_vars))
                    expr = cp.reshape(A_sp @ z_var + Cmat.ravel(order="F"), (rk, rk), order="F")
                    c_psd = (expr >> 0)
                    cons.append(c_psd)
                    psd_cons.append((b.name, kname, expr, c_psd))

        # 6. Optional extra linear RLT-3 cuts: list of (row_a, row_z, rhs, label) meaning row_a @ a + row_z @ z <= rhs
        if extra_rlt3_cuts:
            Ra = np.array([cut[0] for cut in extra_rlt3_cuts], dtype=float)
            Rz = np.array([cut[1] for cut in extra_rlt3_cuts], dtype=float)
            rb = np.array([cut[2] for cut in extra_rlt3_cuts], dtype=float)
            cons.append(Ra @ a_var + Rz @ z_var <= rb)

        # Objective
        edge_weights = np.zeros(self.n_a)
        for dvec in itertools.product([-1, 0, 1], repeat=self.d):
            if all(x == 0 for x in dvec):
                continue
            supp = sum(1 for x in dvec if x != 0)
            dv = tuple(x % self.q for x in dvec)
            edge_weights[self.a_idx[canon_vec(dv, self.q)]] += 2.0 ** (-supp)
        if objective == "phi":
            obj = cp.Maximize(a_var[0] / self.c)
        elif objective == "edge":
            obj = cp.Minimize((edge_weights @ a_var) / self.c)
        elif objective == "psi":
            obj = cp.Maximize((a_var[0] + edge_weights @ a_var) / self.c)
        else:
            raise ValueError(objective)

        prob = cp.Problem(obj, cons)
        t_solve = time.perf_counter()
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9, verbose=False)
        solve_s = time.perf_counter() - t_solve

        if prob.status not in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE):
            return {"status": str(prob.status), "solve_s": solve_s, "build_s": time.perf_counter() - t0}

        a_val = np.asarray(a_var.value, dtype=float)
        z_val = np.asarray(z_var.value, dtype=float)

        # Audit primal/dual residuals & min dual eigenvalue
        min_primal_eig = float("inf")
        min_dual_eig = float("inf")
        for bname, kname, expr, c_psd in psd_cons:
            Mv = np.asarray(expr.value, dtype=float)
            Mv = 0.5 * (Mv + Mv.T)
            me = float(np.min(np.linalg.eigvalsh(Mv)))
            if me < min_primal_eig:
                min_primal_eig = me
            if c_psd.dual_value is not None:
                Dv = np.asarray(c_psd.dual_value, dtype=float)
                Dv = 0.5 * (Dv + Dv.T)
                de = float(np.min(np.linalg.eigvalsh(Dv)))
                if de < min_dual_eig:
                    min_dual_eig = de

        eq_res = max(
            float(abs(self.P_Z[0, :] @ a_val - self.lambda0)),
            float(np.max(np.abs(self.P_B0 @ a_val))) if len(self.P_B0) else 0.0,
            float(np.max(np.abs(z_val[: self.n_z - 1] - self.P_Z[1:, :] @ a_val))),
        )
        # Retrieve duality gap directly from CLARABEL stats if available
        stats = prob.solver_stats
        # Compute Phi, E_edge, Psi
        phi_val = float(a_val[0] / self.c)
        edge_val = float((edge_weights @ a_val) / self.c)
        psi_val = phi_val + edge_val
        res = {
            "status": str(prob.status),
            "objective": objective,
            "opt_value": float(prob.value),
            "phi": phi_val,
            "E_edge": edge_val,
            "psi": psi_val,
            "min_primal_eig": min_primal_eig,
            "min_dual_eig": min_dual_eig,
            "max_eq_residual": eq_res,
            "solve_s": solve_s,
            "total_s": time.perf_counter() - t0,
            "a": a_val,
            "z": z_val,
            "n_psd_blocks": len(psd_cons),
            "n_vars": self.n_a + n_vars,
            "n_cuts": len(extra_rlt3_cuts) if extra_rlt3_cuts else 0,
            "iter": stats.num_iters if stats is not None else None,
        }
        if verbose:
            print(
                f"  -> status={res['status']} obj({objective})={res['opt_value']:.8f} "
                f"phi={phi_val:.6f} edge={edge_val:.6f} psi={psi_val:.6f} "
                f"min_peig={min_primal_eig:.2e} min_deig={min_dual_eig:.2e} eq_res={eq_res:.2e} "
                f"({solve_s:.2f}s, {res['iter']} iters)"
            )
        return res


def _specht_dim(lam: tuple[int, ...]) -> int:
    if not lam:
        return 1
    n = sum(lam)
    conj = [sum(1 for r in lam if r >= c) for c in range(1, lam[0] + 1)]
    den = 1
    for i, row in enumerate(lam):
        for j in range(row):
            den *= (row - j) + (conj[j] - i) - 1
    return math.factorial(n) // den


def main():
    print("=== Self-test vs brute-force q^d x q^d matrices ===")
    for q, d in ((5, 1), (7, 1), (5, 2), (7, 2)):
        m = TerwilligerPdModel(q, d)
        chk = m.verify_against_bruteforce()
        print(f"  verify q={q} d={d}: {chk}")
        assert chk["max_diff_M0"] < 1e-11
        assert chk["max_diff_M1"] < 1e-11
        assert chk["max_diff_MQ"] < 1e-11

    print("\n=== Solve Terwilliger SDP for q=5,7 d=1,2,3 ===")
    for q, d in ((5, 2), (7, 1), (7, 2), (7, 3)):
        m = TerwilligerPdModel(q, d)
        print(f"  [q={q} d={d}] M0+M1 only:")
        m.build_and_solve(use_MQ=False, objective="phi")
        print(f"  [q={q} d={d}] M0+M1+MQ:")
        m.build_and_solve(use_MQ=True, objective="phi")
        if q == 7:
            print(f"  [q={q} d={d}] min E_edge (M0+M1+MQ):")
            m.build_and_solve(use_MQ=True, objective="edge")


if __name__ == "__main__":
    main()
