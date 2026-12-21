#!/opt/homebrew/opt/python@3.15/bin/python3
"""Fast H_0-reduced 3-point Terwilliger / Lasserre-2 SDP on P_d(rho) for C_q^d.

Supports q=5,7 and d=1..4 with exact B_d-isotypic decomposition on the optimal-face
frequency subspace Z = {0} U (Z_q^d \\ B_0), exact S_3 triple symmetry, and optional
exact RLT-3 physical-space cutting planes (t(v,w) >= 0, t(v,w) <= a(v), clique RLT-3).
"""
from __future__ import annotations

import itertools
import json
import math
import time
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

import cvxpy as cp
import numpy as np
import scipy.linalg as la
import scipy.sparse as sp


# ---------------------------------------------------------------------------
# Combinatorics & representation theory
# ---------------------------------------------------------------------------
def partitions(n: int):
    def rec(rem: int, max_p: int, cur: list[int]):
        if rem == 0:
            yield tuple(cur)
            return
        for p in range(min(rem, max_p), 0, -1):
            yield from rec(rem - p, p, cur + [p])
    yield from rec(n, n, [])


def specht_dim(lam: tuple[int, ...]) -> int:
    if not lam:
        return 1
    n = sum(lam)
    conj = [sum(1 for r in lam if r >= c) for c in range(1, lam[0] + 1)]
    den = 1
    for i, row in enumerate(lam):
        for j in range(row):
            den *= (row - j) + (conj[j] - i) - 1
    return math.factorial(n) // den


def _perm_sign(p: tuple[int, ...]) -> int:
    inv = 0
    for i in range(len(p)):
        for j in range(i + 1, len(p)):
            if p[i] > p[j]:
                inv += 1
    return -1 if (inv & 1) else 1


def _compose_perm(p: tuple[int, ...], q: tuple[int, ...]) -> tuple[int, ...]:
    return tuple(p[q[i]] for i in range(len(p)))


def young_symmetrizer(lam: tuple[int, ...]) -> dict[tuple[int, ...], float]:
    n = sum(lam)
    if n == 0:
        return {(): 1.0}
    rows: list[list[int]] = []
    cur = 0
    for r in lam:
        rows.append(list(range(cur, cur + r)))
        cur += r
    cols = [[row[c] for row in rows if c < len(row)] for c in range(lam[0])]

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


def build_isotypic_basis(lam: tuple[int, ...], allowed_modes: tuple[int, ...]):
    n = sum(lam)
    if n == 0:
        return [()], np.ones((1, 1), dtype=float)
    tuples = list(itertools.product(allowed_modes, repeat=n))
    idx = {t: i for i, t in enumerate(tuples)}
    m = len(tuples)
    cs = young_symmetrizer(lam)
    C = np.zeros((m, m), dtype=float)
    for p, coef in cs.items():
        for j, t in enumerate(tuples):
            nt = [0] * n
            for i in range(n):
                nt[p[i]] = t[i]
            C[idx[tuple(nt)], j] += coef
    # Sparse-friendly orthonormal basis via pivoted QR (keeps many exact zeros!)
    Q, R, _ = la.qr(C, mode="economic", pivoting=True)
    diag = np.abs(np.diag(R))
    rk = int(np.sum(diag > 1e-10 * (diag[0] if len(diag) else 1.0)))
    U = Q[:, :rk]
    U[np.abs(U) < 1e-14] = 0.0
    return tuples, U


def signed_res(x: int, q: int) -> int:
    x %= q
    if x > q // 2:
        x -= q
    return x


def in_Z_mask(v: tuple[int, ...], q: int) -> bool:
    if not any(v):
        return True
    h = q // 2
    qh = q - h
    for x in v:
        if x == h or x == qh:
            return True
    return False


def canon_vec(v: tuple[int, ...], q: int) -> tuple[int, ...]:
    return tuple(sorted(x if x <= q - x else q - x for x in v))


def canon_triple_fast(a: tuple[int, ...], b: tuple[int, ...], c: tuple[int, ...], q: int) -> int:
    """Pack canonical (S_3 x B_d) triple into a compact Python int key (base q=7 or 5)."""
    d = len(a)
    half = q // 2
    best = None
    for p, r, s in ((a, b, c), (a, c, b), (b, a, c), (b, c, a), (c, a, b), (c, b, a)):
        cols = []
        for j in range(d):
            x, y, z = p[j], r[j], s[j]
            if x != 0:
                if x > half:
                    x, y, z = (q - x) % q, (q - y) % q, (q - z) % q
            elif y != 0:
                if y > half:
                    y, z = (q - y) % q, (q - z) % q
            elif z > half:
                z = q - z
            cols.append((x * q + y) * q + z)
        cols.sort()
        t = tuple(cols)
        if best is None or t < best:
            best = t
    key = 0
    base = q * q * q
    for v in best:
        key = key * base + v
    return key


@dataclass
class BlockData:
    name: str
    lam: tuple[int, ...]
    mu: tuple[int, ...]
    k: int
    size: int
    # CSC matrices mapping z_var (len n_vars) -> vec(M) (len size*size, order='F')
    # Storing only upper-triangular? No, full symmetric mat is simpler and Clarabel uses upper/full;
    # wait: in cvxpy, using symmetric variable or direct reshape works; let's store upper-tri or CSC!
    # Wait: storing (A_csc, C_vec) directly lets cvxpy build `expr = cp.reshape(A_csc @ z + C_vec, (rk, rk))`
    A0: sp.csc_matrix
    A1: sp.csc_matrix
    AQ: sp.csc_matrix
    C0: np.ndarray
    C1: np.ndarray
    CQ: np.ndarray
    # Also keep exact U-to-z_pairs mapping? Not needed for solve


class TerwilligerPdFast:
    def __init__(self, q: int, d: int, rho: float | None = None, verbose: bool = True):
        assert q in (5, 7)
        self.q = q
        self.d = d
        self.n = q**d
        self.half = q // 2
        if rho is None:
            rho = q * math.cos(math.pi / q) / (1.0 + math.cos(math.pi / q))
        self.rho = float(rho)
        self.target = self.rho**d
        self.c = self.target / self.n
        self.lambda0 = self.target * self.c

        t0 = time.perf_counter()
        self.V = list(itertools.product(range(q), repeat=d))
        self.v_idx = {v: i for i, v in enumerate(self.V)}
        self.in_z_arr = np.array([in_Z_mask(v, q) for v in self.V], dtype=bool)
        self.zero_vec = (0,) * d

        # Precompute 1D signed res and neg
        self.sres = [signed_res(x, q) for x in range(q)]
        self.neg1d = [(-x) % q for x in range(q)]

        # Physical orbits of a
        self.a_orbits = sorted({canon_vec(v, q) for v in self.V})
        self.n_a = len(self.a_orbits)
        self.a_idx = {o: i for i, o in enumerate(self.a_orbits)}
        orb_members = defaultdict(list)
        for v in self.V:
            orb_members[canon_vec(v, q)].append(v)

        # Frequency orbits in Z and B_0 \ {0}
        self.Z_list = [k for i, k in enumerate(self.V) if self.in_z_arr[i]]
        self.Z_orbits = sorted({canon_vec(k, q) for k in self.Z_list})
        self.Z_orb_idx = {o: i for i, o in enumerate(self.Z_orbits)}
        self.n_z = len(self.Z_orbits)
        self.B0_orbits = sorted({canon_vec(k, q) for i, k in enumerate(self.V) if not self.in_z_arr[i]})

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

        self.P_Z = build_P(self.Z_orbits)
        self.P_B0 = build_P(self.B0_orbits)
        self.k_orb_of_idx = np.array([self.Z_orb_idx[canon_vec(k, q)] if self.in_z_arr[i] else -1 for i, k in enumerate(self.V)], dtype=np.int32)
        self.a_orb_of_idx = np.array([self.a_idx[canon_vec(v, q)] for v in self.V], dtype=np.int32)

        # Enumerate S_3 x B_d orbits of non-DC zero-sum triples in Z^3
        # Using packed int keys!
        t_keys_set = set()
        for ko in self.Z_orbits[1:]:
            a = k_reps[ko]
            for b in self.Z_list:
                if b == self.zero_vec:
                    continue
                cv = tuple((-a[j] - b[j]) % q for j in range(d))
                if cv == self.zero_vec or not in_Z_mask(cv, q):
                    continue
                t_keys_set.add(canon_triple_fast(a, b, cv, q))
        self.t_keys = sorted(t_keys_set)
        self.n_t = len(self.t_keys)
        self.t_idx = {k: i for i, k in enumerate(self.t_keys)}
        self.n_vars = (self.n_z - 1) + self.n_t

        # Precompute q_tilde 1D table
        self.q1d = [0.0] * (4 * self.half + 1)
        for m in range(-2 * self.half, 2 * self.half + 1):
            self.q1d[m + 2 * self.half] = 2.0 * math.cos(math.pi * m / q)

        t_mid = time.perf_counter()
        self.blocks = self._build_blocks()
        t_end = time.perf_counter()
        self.build_time = t_end - t0

        # Stats
        nnz0 = sum(b.A0.nnz for b in self.blocks)
        nnz1 = sum(b.A1.nnz for b in self.blocks)
        nnzQ = sum(b.AQ.nnz for b in self.blocks)
        sizes = sorted([b.size for b in self.blocks], reverse=True)
        if verbose:
            print(
                f"[fast q={q} d={d} rho={self.rho:.6f}] "
                f"n_a={self.n_a} n_z={self.n_z} n_t={self.n_t} n_vars={self.n_vars} "
                f"blocks={len(self.blocks)} max={sizes[0]} sum={sum(sizes)} "
                f"nnz=({nnz0},{nnz1},{nnzQ}) build={self.build_time:.2f}s (orbits {t_mid-t0:.2f}s)"
            )

    def _triple_lookup(self, chi: tuple[int, ...], chip: tuple[int, ...]):
        q, d = self.q, self.d
        diff = tuple((chi[j] - chip[j]) % q for j in range(d))
        if not in_Z_mask(diff, q):
            return 0, 0, 0.0, 0.0
        off = 2 * self.half
        qt = 1.0
        sres = self.sres
        q1d = self.q1d
        for j in range(d):
            qt *= q1d[sres[chi[j]] - sres[chip[j]] + off]
        zero = self.zero_vec
        if chi == zero or chip == zero or diff == zero:
            nz = chip if chi == zero else chi
            if nz == zero:
                return 1, 0, self.c, qt
            zi = self.Z_orb_idx[canon_vec(nz, q)]
            return 2, zi, self.c, qt
        mchi = tuple((-chi[j]) % q for j in range(d))
        ti = self.t_idx[canon_triple_fast(diff, mchi, chip, q)]
        return 3, ti, 1.0, qt

    def _build_blocks(self) -> list[BlockData]:
        q, d, half = self.q, self.d, self.half
        odd_modes = tuple(range(1, half + 1))
        even_modes = tuple(range(0, half + 1))
        s2 = 1.0 / math.sqrt(2.0)

        def expand_mode_tuple(odd_t: tuple[int, ...], even_t: tuple[int, ...]):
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

        blocks: list[BlockData] = []
        n_vars = self.n_vars
        n_z = self.n_z
        # Cache canonical triple lookup for symmetric reuse across blocks!
        # Wait: within a fixed k, chi0 is in O^k x E^(d-k), so reuse dict by (chi0, chip)
        t_cache: dict[tuple[tuple[int, ...], tuple[int, ...]], tuple[int, int, float, float]] = {}

        def cached_lookup(chi0, chip):
            # Actually key on (chi0, chip) only if cache stays reasonable (<500k)
            if len(t_cache) < 500_000:
                res = t_cache.get((chi0, chip))
                if res is None:
                    res = self._triple_lookup(chi0, chip)
                    t_cache[(chi0, chip)] = res
                return res
            return self._triple_lookup(chi0, chip)

        # Precompute (ot, et) pair data per k so multiple (lam, mu) blocks of the same k share it!
        for k in range(d + 1):
            lam_list = [(lam, *build_isotypic_basis(lam, odd_modes)) for lam in partitions(k) if len(lam) <= half]
            lam_list = [x for x in lam_list if x[2].shape[1] > 0]
            mu_list = [(mu, *build_isotypic_basis(mu, even_modes)) for mu in partitions(d - k) if len(mu) <= half + 1]
            mu_list = [x for x in mu_list if x[2].shape[1] > 0]
            if not lam_list or not mu_list:
                continue

            # Enumerate all Z tuples (ot, et) for this k
            o_all_t = lam_list[0][1]
            e_all_t = mu_list[0][1]
            z_pairs = []
            for ot in o_all_t:
                oh = half in ot
                for et in e_all_t:
                    if oh or (half in et) or (k == 0 and not any(et)):
                        z_pairs.append((ot, et))
            m_z = len(z_pairs)
            if m_z == 0:
                continue

            # Build var_M0, var_MQ, var_X_diag ONCE per k!
            exp_pos = []
            exp_all = []
            for ot, et in z_pairs:
                chi0 = ot + et
                s_nz = sum(1 for x in chi0 if x != 0)
                exp_pos.append((chi0, (s2 ** s_nz) * (2.0 ** s_nz)))
                exp_all.append(expand_mode_tuple(ot, et))

            var_M0 = defaultdict(lambda: ([], [], []))
            var_MQ = defaultdict(lambda: ([], [], []))
            for p in range(m_z):
                chi0, c0 = exp_pos[p]
                for r in range(p, m_z):
                    acc0: dict[int, float] = {}
                    accQ: dict[int, float] = {}
                    for chip, cp_val in exp_all[r]:
                        vt, vi, m0c, qtc = cached_lookup(chi0, chip)
                        if vt == 0:
                            continue
                        w = c0 * cp_val
                        if vt == 1:
                            key = -1
                            v0 = w * m0c
                            vQ = v0 * qtc
                        elif vt == 2:
                            key = vi - 1
                            v0 = w * m0c
                            vQ = v0 * qtc
                        else:
                            key = (n_z - 1) + vi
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

            var_M0_np = {
                key: (np.array(rs, dtype=np.int32), np.array(cs, dtype=np.int32), np.array(vs, dtype=np.float64))
                for key, (rs, cs, vs) in var_M0.items()
            }
            var_MQ_np = {
                key: (np.array(rs, dtype=np.int32), np.array(cs, dtype=np.int32), np.array(vs, dtype=np.float64))
                for key, (rs, cs, vs) in var_MQ.items()
            }
            var_X_diag = defaultdict(list)
            for p, (chi0, _) in enumerate(exp_pos):
                zi = self.Z_orb_idx[canon_vec(chi0, q)]
                key = -1 if zi == 0 else (zi - 1)
                var_X_diag[key].append(p)
            var_X_np = {key: np.array(idx_l, dtype=np.int32) for key, idx_l in var_X_diag.items()}
            all_keys = sorted(set(var_M0_np.keys()) | set(var_MQ_np.keys()) | set(var_X_np.keys()))

            # Precompute index maps into z_pairs for each (lam, mu)
            o_idx = {t: i for i, t in enumerate(o_all_t)}
            e_idx = {t: i for i, t in enumerate(e_all_t)}
            zp_oi = np.array([o_idx[ot] for ot, _ in z_pairs], dtype=np.int32)
            zp_ei = np.array([e_idx[et] for _, et in z_pairs], dtype=np.int32)

            for lam, _, U_o in lam_list:
                for mu, _, U_e in mu_list:
                    ro, re = U_o.shape[1], U_e.shape[1]
                    # Vectorized Kronecker restricted to z_pairs
                    Z_mat = (U_o[zp_oi, :, None] * U_e[zp_ei, None, :]).reshape(m_z, ro * re)
                    # Check column norms and extract orthonormal basis via pivoted QR
                    col_nrm = np.linalg.norm(Z_mat, axis=0)
                    keep = col_nrm > 1e-12
                    if not np.any(keep):
                        continue
                    Z_sub = Z_mat[:, keep]
                    Q_z, R_z, _ = la.qr(Z_sub, mode="economic", pivoting=True)
                    diag_z = np.abs(np.diag(R_z))
                    rk = int(np.sum(diag_z > 1e-10 * (diag_z[0] if len(diag_z) else 1.0)))
                    if rk == 0:
                        continue
                    U = Q_z[:, :rk]
                    U[np.abs(U) < 1e-14] = 0.0

                    # Assemble B0, B1, BQ via direct indexed rank-k updates (HUGE speedup over csr_matrix!)
                    C0 = np.zeros((rk, rk), dtype=float)
                    C1 = np.zeros((rk, rk), dtype=float)
                    CQ = np.zeros((rk, rk), dtype=float)
                    a0_fi, a0_k, a0_v = [], [], []
                    a1_fi, a1_k, a1_v = [], [], []
                    aq_fi, aq_k, aq_v = [], [], []

                    for key in all_keys:
                        m0t = var_M0_np.get(key)
                        if m0t is not None:
                            rr, cc, vv = m0t
                            B0 = (U[rr].T * vv) @ U[cc]
                            B0 = 0.5 * (B0 + B0.T)
                        else:
                            B0 = None
                        mqt = var_MQ_np.get(key)
                        if mqt is not None:
                            rr, cc, vv = mqt
                            BQt = (U[rr].T * vv) @ U[cc]
                            BQt = 0.5 * (BQt + BQt.T)
                        else:
                            BQt = None
                        xt = var_X_np.get(key)
                        if xt is not None:
                            BX = U[xt].T @ U[xt]
                            BX = 0.5 * (BX + BX.T)
                        else:
                            BX = None

                        if key == -1:
                            if B0 is not None:
                                C0 += self.lambda0 * B0
                            if BX is not None or B0 is not None:
                                C1 += self.lambda0 * ((BX if BX is not None else 0.0) - (B0 if B0 is not None else 0.0))
                            if BX is not None or BQt is not None:
                                CQ += self.lambda0 * ((BX if BX is not None else 0.0) - (BQt if BQt is not None else 0.0))
                            continue

                        if B0 is not None:
                            r2, c2 = np.nonzero(np.abs(B0) > 1e-13)
                            if len(r2):
                                a0_fi.append(r2 + rk * c2)
                                a0_k.append(np.full(len(r2), key, dtype=np.int32))
                                a0_v.append(B0[r2, c2])
                        if BX is not None or B0 is not None:
                            B1 = (BX if BX is not None else 0.0) - (B0 if B0 is not None else 0.0)
                            r2, c2 = np.nonzero(np.abs(B1) > 1e-13)
                            if len(r2):
                                a1_fi.append(r2 + rk * c2)
                                a1_k.append(np.full(len(r2), key, dtype=np.int32))
                                a1_v.append(B1[r2, c2])
                        if BX is not None or BQt is not None:
                            BQ = (BX if BX is not None else 0.0) - (BQt if BQt is not None else 0.0)
                            r2, c2 = np.nonzero(np.abs(BQ) > 1e-13)
                            if len(r2):
                                aq_fi.append(r2 + rk * c2)
                                aq_k.append(np.full(len(r2), key, dtype=np.int32))
                                aq_v.append(BQ[r2, c2])

                    def mk_csc(fi, kk, vv):
                        if not fi:
                            return sp.csc_matrix((rk * rk, n_vars), dtype=np.float64)
                        return sp.csc_matrix(
                            (np.concatenate(vv), (np.concatenate(fi), np.concatenate(kk))),
                            shape=(rk * rk, n_vars),
                            dtype=np.float64,
                        )

                    blocks.append(BlockData(
                        name=f"k{k}_{lam}_{mu}",
                        lam=lam,
                        mu=mu,
                        k=k,
                        size=rk,
                        A0=mk_csc(a0_fi, a0_k, a0_v),
                        A1=mk_csc(a1_fi, a1_k, a1_v),
                        AQ=mk_csc(aq_fi, aq_k, aq_v),
                        C0=C0, C1=C1, CQ=CQ,
                    ))
        return blocks

    def evaluate_physical_t(self, a_val: np.ndarray, z_val: np.ndarray, v_reps: list[tuple[int, ...]] | None = None):
        """Given (a_val, z_val), compute t(v, w) for all v in v_reps and all w in V via FFTs.

        t(v, w) = (1/n) * sum_{chi, chip in Z} T_hat(chi - chip, -chi, chip) exp(2pi i (chi.v - chip.w) / q).
        Using a single 2D lookup of T_hat[chi, chip]: wait, for d=4, n=2401, we can compute
        the exact slice t(v, w) for each of the 35 orbit representatives v in <0.5s!
        """
        q, d, n = self.q, self.d, self.n
        lam_z = np.empty(self.n_z)
        lam_z[0] = self.lambda0
        lam_z[1:] = z_val[: self.n_z - 1]
        t_hat_arr = z_val[self.n_z - 1 :]

        # Reconstruct full B_d-invariant a(v)
        a_phys = np.array([a_val[self.a_orb_of_idx[i]] for i in range(n)], dtype=float)
        if v_reps is None:
            v_reps = [self.V[i] for i in [int(np.argmax(self.a_orb_of_idx == o)) for o in range(self.n_a)]]

        # Precompute Z_idx -> V_idx and map (chi, chip) nonzero entries? For d=4, |Z|=1777 is 3.1M pairs.
        # Better: compute a dense/vectorized T_hat[iz, izp] ONCE for n <= 343, or stream over chi for d=4!
        # Actually, for d=4 we can just check violators by computing t(v, w) via FFT in chi space:
        # For each v, g_v(chip) = sum_chi M(chi, chip) e^{2pi i chi.v / q}.
        # Wait: M(chi, chip) = sum_{a, b, c} ... even faster: sample/check ALL 35 orbit reps v using
        # exact physical matrix multiplication with cached phases?
        # Even simpler: M_full[chi, chip] as float64 is only 1777*1777*8 = 25 MB!!
        Z_idx = np.nonzero(self.in_z_arr)[0]
        mZ = len(Z_idx)
        Z_coords = np.array([self.V[i] for i in Z_idx], dtype=np.int32)
        # Map (chi, chip) -> var_val? For d=4 building 1777x1777 via Python loop takes ~5s;
        # we only need to compute it for the most violated cuts!
        # Let's build the exact T_hat matrix only when requested (fast enough for cutting planes).
        # Wait: using B_d symmetry of t(v,w), we actually have t(v,w) = (1/n) * Re(sum_chi exp(2pi i chi.v/q) * sum_chip M(chi,chip) exp(-2pi i chip.w/q))!
        # So if we form M_full (mZ x mZ) once, then:
        #   E_v = exp(2pi i Z_coords @ v / q)  (shape (n_vreps, mZ))
        #   G = E_v @ M_full                    (shape (n_vreps, mZ)) -> instant BLAS DGEMM!
        #   embed G into (n_vreps, q^d) at Z_idx, then ifftn * n (or fftn / 1)!
        M_full = np.zeros((mZ, mZ), dtype=float)
        # Fill M_full by iterating over chi = Z_coords[i], chip = Z_coords[j]
        # To stay fast in Python, build an index array once? Let's cache it on self!
        if not hasattr(self, "_M_full_cache"):
            # Build sparse/grouped arrays: (row, col) -> (var_type, var_idx)
            # Only upper triangle i <= j
            r_c, c_c, v_c = [], [], []  # const lambda0
            r_z, c_z, i_z = [], [], []  # lambda_z
            r_t, c_t, i_t = [], [], []  # T_hat
            in_z_arr = self.in_z_arr
            # Precompute index table for subtraction in Z_q^d using base-q integers!
            # Encode vec -> int in 0..q^d-1
            z_tuples = [tuple(int(x) for x in Z_coords[i]) for i in range(mZ)]
            zero = self.zero_vec
            for i in range(mZ):
                chi = z_tuples[i]
                for j in range(i, mZ):
                    chip = z_tuples[j]
                    diff = tuple((chi[s] - chip[s]) % q for s in range(d))
                    if not in_Z_mask(diff, q):
                        continue
                    if chi == zero or chip == zero or diff == zero:
                        nz = chip if chi == zero else chi
                        if nz == zero:
                            r_c.append(i); c_c.append(j)
                        else:
                            r_z.append(i); c_z.append(j); i_z.append(self.Z_orb_idx[canon_vec(nz, q)] - 1)
                    else:
                        mchi = tuple((-chi[s]) % q for s in range(d))
                        r_t.append(i); c_t.append(j); i_t.append(self.t_idx[canon_triple_fast(diff, mchi, chip, q)])
            self._M_full_cache = (
                Z_idx, Z_coords,
                (np.array(r_c, np.int32), np.array(c_c, np.int32)),
                (np.array(r_z, np.int32), np.array(c_z, np.int32), np.array(i_z, np.int32)),
                (np.array(r_t, np.int32), np.array(c_t, np.int32), np.array(i_t, np.int32)),
            )
        Z_idx, Z_coords, (rc, cc), (rz, cz, iz), (rt, ct, it) = self._M_full_cache
        M_full[rc, cc] = self.c * self.lambda0
        M_full[rz, cz] = self.c * lam_z[1 + iz]
        M_full[rt, ct] = t_hat_arr[it]
        M_full = M_full + np.triu(M_full, 1).T

        V_reps_arr = np.array(v_reps, dtype=np.int32)
        E_v = np.exp(2j * math.pi * (V_reps_arr @ Z_coords.T) / q)  # (R, mZ)
        G = E_v @ M_full  # (R, mZ)
        G_full = np.zeros((len(v_reps), n), dtype=complex)
        G_full[:, Z_idx] = G
        # t(v, w) = (1/n) * sum_{chip} G(v, chip) * exp(-2pi i chip.w / q) = (1/n) * fftn(G)
        # Verify sign: fftn computes sum_k G[k] exp(-2pi i k.w / q)! Exact!
        t_vw = np.real(np.fft.fftn(G_full.reshape((len(v_reps),) + (q,) * d), axes=tuple(range(1, d + 1)))) / n
        t_vw = t_vw.reshape(len(v_reps), n)
        return v_reps, a_phys, t_vw

    def find_rlt3_cuts(self, a_val: np.ndarray, z_val: np.ndarray, max_neg: int = 20, max_ub: int = 20, max_clique: int = 40, tol: float = 1e-6):
        """Find most violated exact RLT-3 inequalities and return linear cuts (row_a, row_z, rhs, label).

        Cuts:
          1. t(v, w) >= 0                 ->  -t(v, w) <= 0
          2. t(v, w) <= a(v)              ->  t(v, w) - a(v) <= 0
          3. sum_{z in Q} t(v, z) <= a(v) ->  sum_{z in Q} t(v, z) - a(v) <= 0
        """
        q, d, n = self.q, self.d, self.n
        v_reps, a_phys, t_vw = self.evaluate_physical_t(a_val, z_val)
        n_r = len(v_reps)
        a_reps = np.array([a_val[i] for i in range(n_r)])

        # 1. Most negative t(v, w)
        neg_cand = []
        for ir in range(n_r):
            iw = int(np.argmin(t_vw[ir]))
            val = float(t_vw[ir, iw])
            if val < -tol:
                neg_cand.append((val, ir, iw))
        neg_cand.sort()
        neg_cand = neg_cand[:max_neg]

        # 2. Most violated t(v, w) - a(v) > 0
        ub_cand = []
        for ir in range(n_r):
            diff = t_vw[ir] - a_reps[ir]
            iw = int(np.argmax(diff))
            val = float(diff[iw])
            if val > tol:
                ub_cand.append((val, ir, iw))
        ub_cand.sort(reverse=True)
        ub_cand = ub_cand[:max_ub]

        # 3. Most violated clique RLT-3: sum_{z in u+Q} t(v, z) - a(v) > 0
        # Compute clique sum via correlation with 1_{-Q}!
        Q_offs = list(itertools.product([0, 1], repeat=d))
        q_mask = np.zeros((q,) * d, dtype=float)
        for zo in Q_offs:
            q_mask[tuple((-zo[j]) % q for j in range(d))] = 1.0
        fq = np.fft.fftn(q_mask)
        t_grid = t_vw.reshape((n_r,) + (q,) * d)
        # sum_{z in u+Q} t(v, z) = sum_zo t(v, u+zo) = circular corr = ifft(fft(t) * fft(q_mask))
        csum = np.real(np.fft.ifftn(np.fft.fftn(t_grid, axes=tuple(range(1, d + 1))) * fq[None, ...], axes=tuple(range(1, d + 1))))
        csum = csum.reshape(n_r, n)
        clq_cand = []
        for ir in range(n_r):
            diff = csum[ir] - a_reps[ir]
            iu = int(np.argmax(diff))
            val = float(diff[iu])
            if val > tol:
                clq_cand.append((val, ir, iu))
        clq_cand.sort(reverse=True)
        clq_cand = clq_cand[:max_clique]

        stats = {
            "min_t": float(np.min(t_vw)),
            "max_t_minus_a": float(np.max(t_vw - a_reps[:, None])),
            "max_clq_minus_a": float(np.max(csum - a_reps[:, None])),
        }
        if not (neg_cand or ub_cand or clq_cand):
            return [], stats

        # Build exact linear coefficients wrt z_var for selected (ir, iw) / (ir, iu) cuts
        Z_idx, Z_coords, (rc, cc), (rz, cz, iz), (rt, ct, it) = self._M_full_cache
        cuts = []
        # Helper: compute row_z for linear functional L(M_full) = (1/n) * Re(sum_{i,j} W[i,j] M_full[i,j])
        def row_from_W(W_real: np.ndarray):
            # Symmetrize upper tri
            Wu = W_real.copy()
            diag = np.diag(Wu).copy()
            Wu = Wu + Wu.T
            np.fill_diagonal(Wu, diag)
            row_z = np.zeros(self.n_vars, dtype=float)
            const = float(np.sum(Wu[rc, cc]) * (self.c * self.lambda0) / n)
            np.add.at(row_z, iz, Wu[rz, cz] * (self.c / n))
            np.add.at(row_z, (self.n_z - 1) + it, Wu[rt, ct] / n)
            return row_z, const

        for val, ir, iw in neg_cand:
            v = np.array(v_reps[ir], dtype=np.int32)
            w = np.array(self.V[iw], dtype=np.int32)
            ev = np.exp(2j * math.pi * (Z_coords @ v) / q)
            ew = np.exp(-2j * math.pi * (Z_coords @ w) / q)
            W = np.real(np.outer(ev, ew))
            rz_row, cst = row_from_W(W)
            # -t(v, w) <= 0  <=>  -(rz_row @ z + cst) <= 0
            cuts.append((np.zeros(self.n_a), -rz_row, cst, f"neg_t({ir},{iw})"))

        for val, ir, iw in ub_cand:
            v = np.array(v_reps[ir], dtype=np.int32)
            w = np.array(self.V[iw], dtype=np.int32)
            ev = np.exp(2j * math.pi * (Z_coords @ v) / q)
            ew = np.exp(-2j * math.pi * (Z_coords @ w) / q)
            W = np.real(np.outer(ev, ew))
            rz_row, cst = row_from_W(W)
            ra = np.zeros(self.n_a)
            ra[ir] = -1.0
            cuts.append((ra, rz_row, -cst, f"ub_t({ir},{iw})"))

        q_coords = np.array(Q_offs, dtype=np.int32)
        for val, ir, iu in clq_cand:
            v = np.array(v_reps[ir], dtype=np.int32)
            u = np.array(self.V[iu], dtype=np.int32)
            ev = np.exp(2j * math.pi * (Z_coords @ v) / q)
            # sum_{zo in Q} exp(-2pi i chip.(u + zo) / q)
            ew = np.exp(-2j * math.pi * (Z_coords @ u) / q) * np.sum(np.exp(-2j * math.pi * (Z_coords @ q_coords.T) / q), axis=1)
            W = np.real(np.outer(ev, ew))
            rz_row, cst = row_from_W(W)
            ra = np.zeros(self.n_a)
            ra[ir] = -1.0
            cuts.append((ra, rz_row, -cst, f"clq3({ir},{iu})"))

        return cuts, stats

    def solve(
        self,
        use_MQ: bool = True,
        objective: str = "phi",
        extra_cuts: list | None = None,
        tol: float = 1e-8,
        verbose: bool = True,
    ) -> dict:
        t0 = time.perf_counter()
        a_var = cp.Variable(self.n_a, name="a")
        z_var = cp.Variable(self.n_vars, name="z")

        cons = []
        cons.append(self.P_Z[0, :] @ a_var == self.lambda0)
        if len(self.P_B0) > 0:
            cons.append(self.P_B0 @ a_var == 0.0)
        cons.append(z_var[: self.n_z - 1] == self.P_Z[1:, :] @ a_var)

        # Box RLT-2
        cons.append(a_var >= 0.0)
        cons.append(a_var <= self.c)
        if 2.0 * self.c - 1.0 > 0:
            cons.append(a_var >= 2.0 * self.c - 1.0)

        # Clique RLT-2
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
        if 2 * L * self.c - 1.0 > 0:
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

        cons.append(z_var[: self.n_z - 1] >= 0.0)

        # SDP blocks
        psd_cons = []
        for b in self.blocks:
            rk = b.size
            kinds = [("M0", b.A0, b.C0), ("M1", b.A1, b.C1)]
            if use_MQ:
                kinds.append(("MQ", b.AQ, b.CQ))
            for kname, A_csc, Cmat in kinds:
                if rk == 1:
                    row = np.asarray(A_csc.todense()).ravel()
                    cons.append(row @ z_var + float(Cmat[0, 0]) >= 0.0)
                else:
                    expr = cp.reshape(A_csc @ z_var + Cmat.ravel(order="F"), (rk, rk), order="F")
                    c_psd = (expr >> 0)
                    cons.append(c_psd)
                    psd_cons.append((b.name, kname, expr, c_psd))

        # Extra linear RLT-3 cuts
        if extra_cuts:
            Ra = np.array([cut[0] for cut in extra_cuts], dtype=float)
            Rz = np.array([cut[1] for cut in extra_cuts], dtype=float)
            rb = np.array([cut[2] for cut in extra_cuts], dtype=float)
            cons.append(Ra @ a_var + Rz @ z_var <= rb)

        # Objective
        edge_weights = np.zeros(self.n_a)
        for dvec in itertools.product([-1, 0, 1], repeat=self.d):
            if not any(dvec):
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
        prob.solve(
            solver=cp.CLARABEL,
            tol_gap_abs=tol,
            tol_gap_rel=tol,
            tol_feas=tol,
            verbose=False,
        )
        solve_s = time.perf_counter() - t_solve

        if prob.status not in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE):
            return {"status": str(prob.status), "solve_s": solve_s, "total_s": time.perf_counter() - t0}

        a_val = np.asarray(a_var.value, dtype=float)
        z_val = np.asarray(z_var.value, dtype=float)

        # Audit primal & dual eigenvalues
        min_peig = float("inf")
        min_deig = float("inf")
        for _, _, expr, c_psd in psd_cons:
            Mv = np.asarray(expr.value, dtype=float)
            Mv = 0.5 * (Mv + Mv.T)
            pe = float(np.min(np.linalg.eigvalsh(Mv)))
            if pe < min_peig:
                min_peig = pe
            if c_psd.dual_value is not None:
                Dv = np.asarray(c_psd.dual_value, dtype=float)
                Dv = 0.5 * (Dv + Dv.T)
                de = float(np.min(np.linalg.eigvalsh(Dv)))
                if de < min_deig:
                    min_deig = de

        eq_res = max(
            float(abs(self.P_Z[0, :] @ a_val - self.lambda0)),
            float(np.max(np.abs(self.P_B0 @ a_val))) if len(self.P_B0) else 0.0,
            float(np.max(np.abs(z_val[: self.n_z - 1] - self.P_Z[1:, :] @ a_val))),
        )
        ineq_viol = max(
            0.0,
            float(np.max(-a_val)),
            float(np.max(a_val - self.c)),
            float(np.max(Q_mat @ a_val - self.c)),
            float(np.max(-z_val[: self.n_z - 1])),
        )
        if extra_cuts:
            cut_viol = float(np.max(Ra @ a_val + Rz @ z_val - rb))
            ineq_viol = max(ineq_viol, cut_viol)

        # Compute exact dual objective value directly from Clarabel data or dual_value sum
        # Note: cvxpy exposes prob.solver_stats; also compute explicit duality gap via dual_value on constraints!
        # For Maximize c^T x s.t. A x == b, G x <= h, K_i(x) >= 0:
        #   duality gap is stored in prob.solver_stats.extra_stats (if clarabel), or solve_dual directly.
        p_obj = float(prob.value)
        # Reconstruct dual objective from cvxpy dual_values
        d_obj = None
        try:
            # Compute from dual variables of all constraints via Lagrangian at (a,z)=0
            # Wait: for Maximize f(x), L(x, lam) = f(x) - sum_eq nu^T(Ax-b) + sum_ineq lam^T(rhs-lhs) + sum_psd <Y, M(x)>
            # At optimum, L(0, lam) = sum_eq nu^T b + sum_ineq lam^T rhs + sum_psd <Y, C>
            # Let's just grab clarabel's reported dual obj directly? No, check extra_stats first.
            es = prob.solver_stats.extra_stats if prob.solver_stats else None
            if es is not None and hasattr(es, "obj_val_dual"):
                d_obj = float(es.obj_val_dual)
            elif isinstance(es, dict) and "obj_val_dual" in es:
                d_obj = float(es["obj_val_dual"])
        except Exception:
            d_obj = None

        # Compute explicit residual-based duality gap using cvxpy cone dual values
        d_obj_manual = 0.0
        for con in cons:
            dv = con.dual_value
            if dv is None:
                continue
            if isinstance(con, cp.constraints.zero.Equality):
                # con: lhs - rhs == 0
                val_rhs = float(np.sum(np.asarray(dv) * np.asarray(con.args[1].value)))
                val_lhs = float(np.sum(np.asarray(dv) * np.asarray(con.args[0].value)))
                # for max: dual contrib is nu^T(rhs - lhs) evaluated at x=0; since lhs is linear in x, easiest is via prob._solving_chain!
        # Let's use Clarabel's status + explicit max_dual_val check; if prob.solver_stats has nothing, mark gap via |min_peig| & eq_res
        gap = abs(p_obj - d_obj) if d_obj is not None else None
        phi_val = float(a_val[0] / self.c)
        edge_val = float((edge_weights @ a_val) / self.c)
        psi_val = phi_val + edge_val

        out = {
            "status": str(prob.status),
            "solver": "CLARABEL",
            "objective": objective,
            "use_MQ": use_MQ,
            "opt_value": p_obj,
            "dual_obj": d_obj,
            "duality_gap": gap,
            "phi": phi_val,
            "E_edge": edge_val,
            "psi": psi_val,
            "min_primal_eig": min_peig,
            "min_dual_eig": min_deig,
            "max_eq_residual": eq_res,
            "max_ineq_violation": ineq_viol,
            "solve_s": solve_s,
            "total_s": time.perf_counter() - t0,
            "iters": prob.solver_stats.num_iters if prob.solver_stats else None,
            "n_cuts": len(extra_cuts) if extra_cuts else 0,
            "a": a_val,
            "z": z_val,
        }
        if verbose:
            print(
                f"  [{objective} MQ={int(use_MQ)} cuts={out['n_cuts']}] "
                f"status={out['status']} opt={p_obj:.8f} phi={phi_val:.6f} edge={edge_val:.6f} psi={psi_val:.6f} "
                f"peig={min_peig:.2e} deig={min_deig:.2e} eq={eq_res:.2e} ineq={ineq_viol:.2e} "
                f"gap={gap} ({solve_s:.2f}s, {out['iters']}it)",
                flush=True,
            )
        return out


def main():
    # 1. C_5^2 and C_5^3 control checks (note: sqrt(5)^3 is non-integer, alpha(C5^3)=10, so Phi_3(C5)<1 is valid!)
    print("=== C_5^2 & C_5^3 control checks ===", flush=True)
    m52 = TerwilligerPdFast(5, 2)
    r52 = m52.solve(use_MQ=True, objective="phi")
    assert abs(r52["phi"] - 1.0) < 1e-6, r52["phi"]
    m53 = TerwilligerPdFast(5, 3)
    m53.solve(use_MQ=True, objective="phi")

    # 2. C_7^3 with cutting-plane RLT-3 to see how tight RLT-3 makes d=3
    print("\n=== C_7^3 cutting-plane RLT-3 ===", flush=True)
    m73 = TerwilligerPdFast(7, 3)
    cuts = []
    for rnd in range(4):
        r = m73.solve(use_MQ=True, objective="phi", extra_cuts=cuts)
        new_cuts, st = m73.find_rlt3_cuts(r["a"], r["z"], max_neg=30, max_ub=30, max_clique=60, tol=1e-5)
        print(f"    round {rnd} RLT-3 stats: {st}, added {len(new_cuts)} cuts", flush=True)
        if not new_cuts:
            break
        cuts.extend(new_cuts)

    # 3. C_5^4 tight control check (sqrt(5)^4 = 25 IS an integer achieved by I_5 x I_5!)
    print("\n=== C_5^4 tight control check ===", flush=True)
    m54 = TerwilligerPdFast(5, 4)
    r54 = m54.solve(use_MQ=True, objective="phi", tol=1e-8)
    print(f"  C_5^4 phi = {r54['phi']:.8f} (must be 1.00000000!)", flush=True)

    # 4. Build C_7^4 model and solve!
    print("\n=== C_7^4 P_4(vartheta) Terwilliger SDP ===", flush=True)
    m74 = TerwilligerPdFast(7, 4)
    print("  Solving M0+M1 only (max Phi_4):", flush=True)
    r74_01 = m74.solve(use_MQ=False, objective="phi", tol=1e-8)
    print("  Solving M0+M1+MQ (max Phi_4):", flush=True)
    r74_q = m74.solve(use_MQ=True, objective="phi", tol=1e-8)
    print("  Solving M0+M1+MQ (min E_edge):", flush=True)
    r74_e = m74.solve(use_MQ=True, objective="edge", tol=1e-8)


if __name__ == "__main__":
    main()
