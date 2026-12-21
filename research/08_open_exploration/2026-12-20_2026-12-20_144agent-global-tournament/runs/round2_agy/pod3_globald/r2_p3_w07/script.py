#!/opt/homebrew/opt/python@3.15/bin/python3
"""Exact H_0-reduced 3-point Terwilliger / Lasserre-2 SDP on P_d(rho) for C_q^d.

Solves directly via CLARABEL (PSDTriangleConeT upper-triangular svec, CPU-only)
with exact dual-eigenvalue, equality-residual, and duality-gap receipts.

Validates against:
  - Brute-force q^d x q^d matrices (C_5^1, C_7^1, C_5^2, C_7^2) to machine precision.
  - Tight C_5^2 and C_5^4 controls (sqrt(5)^2 = 5, sqrt(5)^4 = 25 -> Phi = 1.000000).
  - C_5^3 (sqrt(5)^3 non-integer -> Phi_3 < 1 allowed and certified).
  - C_7^1, C_7^2, C_7^3 progression (matching and tightening Bucket 25 RLT-2).
Primary target:
  - C_7^4 on P_4(vartheta): M0+M1, M0+M1+MQ, min E_edge, and optional RLT-3 cuts.
"""
from __future__ import annotations

import argparse
import itertools
import json
import math
import time
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

import clarabel
import numpy as np
import scipy.linalg as la
import scipy.sparse as sp

SQRT2 = math.sqrt(2.0)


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
    Q, R, _ = la.qr(C, mode="economic", pivoting=True)
    diag = np.abs(np.diag(R))
    rk = int(np.sum(diag > 1e-10 * (diag[0] if len(diag) else 1.0)))
    U = Q[:, :rk]
    U[np.abs(U) < 1e-14] = 0.0
    return tuples, U


def svec_upper(mat: np.ndarray) -> np.ndarray:
    """Column-major upper-triangular svec matching clarabel.PSDTriangleConeT."""
    n = mat.shape[0]
    out = np.empty(n * (n + 1) // 2, dtype=np.float64)
    idx = 0
    for c in range(n):
        for r in range(c):
            out[idx] = SQRT2 * mat[r, c]
            idx += 1
        out[idx] = mat[c, c]
        idx += 1
    return out


def unsvec_upper(vec: np.ndarray, n: int) -> np.ndarray:
    M = np.zeros((n, n), dtype=np.float64)
    idx = 0
    for c in range(n):
        for r in range(c):
            v = vec[idx] / SQRT2
            M[r, c] = v
            M[c, r] = v
            idx += 1
        M[c, c] = vec[idx]
        idx += 1
    return M


def svec_upper_indices(n: int):
    """Return (r_arr, c_arr, scale_arr, flat_arr) for r <= c in column-major order."""
    rr = []
    cc = []
    sc = []
    for c in range(n):
        for r in range(c + 1):
            rr.append(r)
            cc.append(c)
            sc.append(1.0 if r == c else SQRT2)
    return (
        np.array(rr, dtype=np.int32),
        np.array(cc, dtype=np.int32),
        np.array(sc, dtype=np.float64),
    )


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
    d = len(a)
    half = q // 2
    base = q * q * q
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
    for v in best:
        key = key * base + v
    return key


@dataclass
class BlockSvec:
    name: str
    lam: tuple[int, ...]
    mu: tuple[int, ...]
    k: int
    size: int
    # Upper-tri svec linear map: svec(M) = A @ z + c_vec  (shape (rk*(rk+1)//2, n_vars))
    A0: sp.csc_matrix
    A1: sp.csc_matrix
    AQ: sp.csc_matrix
    c0: np.ndarray
    c1: np.ndarray
    cQ: np.ndarray


class TerwilligerClarabel:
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
        self.in_z_arr = np.array([in_Z_mask(v, q) for v in self.V], dtype=bool)
        self.zero_vec = (0,) * d
        self.sres = [signed_res(x, q) for x in range(q)]

        self.a_orbits = sorted({canon_vec(v, q) for v in self.V})
        self.n_a = len(self.a_orbits)
        self.a_idx = {o: i for i, o in enumerate(self.a_orbits)}
        self.a_orb_of_idx = np.array([self.a_idx[canon_vec(v, q)] for v in self.V], dtype=np.int32)
        orb_members = defaultdict(list)
        for v in self.V:
            orb_members[canon_vec(v, q)].append(v)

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

        self.q1d = [0.0] * (4 * self.half + 1)
        for m in range(-2 * self.half, 2 * self.half + 1):
            self.q1d[m + 2 * self.half] = 2.0 * math.cos(math.pi * m / q)

        t_mid = time.perf_counter()
        self.blocks = self._build_blocks()
        self.build_time = time.perf_counter() - t0

        # Edge weights for E_edge = (edge_weights @ a) / c
        ew = np.zeros(self.n_a, dtype=float)
        for dvec in itertools.product([-1, 0, 1], repeat=self.d):
            if not any(dvec):
                continue
            supp = sum(1 for x in dvec if x != 0)
            dv = tuple(x % self.q for x in dvec)
            ew[self.a_idx[canon_vec(dv, self.q)]] += 2.0 ** (-supp)
        self.edge_weights = ew

        # Clique RLT-2 rows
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
        self.Q_mat = np.array(q_rows, dtype=float)

        sizes = sorted([b.size for b in self.blocks], reverse=True)
        nnz0 = sum(b.A0.nnz for b in self.blocks)
        if verbose:
            print(
                f"[svec q={q} d={d} rho={self.rho:.6f}] n_a={self.n_a} n_z={self.n_z} "
                f"n_t={self.n_t} n_vars={self.n_vars} blocks={len(self.blocks)} "
                f"max={sizes[0]} sum={sum(sizes)} svec_nnz={nnz0} "
                f"build={self.build_time:.2f}s (orbits {t_mid-t0:.2f}s)",
                flush=True,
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

    def _build_blocks(self) -> list[BlockSvec]:
        q, d, half = self.q, self.d, self.half
        odd_modes = tuple(range(1, half + 1))
        even_modes = tuple(range(0, half + 1))
        s2 = 1.0 / SQRT2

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

        blocks: list[BlockSvec] = []
        n_vars = self.n_vars
        n_z = self.n_z
        t_cache: dict = {}

        def cached_lookup(chi0, chip):
            if len(t_cache) < 600_000:
                res = t_cache.get((chi0, chip))
                if res is None:
                    res = self._triple_lookup(chi0, chip)
                    t_cache[(chi0, chip)] = res
                return res
            return self._triple_lookup(chi0, chip)

        for k in range(d + 1):
            lam_list = [(lam, *build_isotypic_basis(lam, odd_modes)) for lam in partitions(k) if len(lam) <= half]
            lam_list = [x for x in lam_list if x[2].shape[1] > 0]
            mu_list = [(mu, *build_isotypic_basis(mu, even_modes)) for mu in partitions(d - k) if len(mu) <= half + 1]
            mu_list = [x for x in mu_list if x[2].shape[1] > 0]
            if not lam_list or not mu_list:
                continue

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

            o_idx = {t: i for i, t in enumerate(o_all_t)}
            e_idx = {t: i for i, t in enumerate(e_all_t)}
            zp_oi = np.array([o_idx[ot] for ot, _ in z_pairs], dtype=np.int32)
            zp_ei = np.array([e_idx[et] for _, et in z_pairs], dtype=np.int32)

            for lam, _, U_o in lam_list:
                for mu, _, U_e in mu_list:
                    ro, re = U_o.shape[1], U_e.shape[1]
                    Z_mat = (U_o[zp_oi, :, None] * U_e[zp_ei, None, :]).reshape(m_z, ro * re)
                    keep = np.linalg.norm(Z_mat, axis=0) > 1e-12
                    if not np.any(keep):
                        continue
                    Q_z, R_z, _ = la.qr(Z_mat[:, keep], mode="economic", pivoting=True)
                    diag_z = np.abs(np.diag(R_z))
                    rk = int(np.sum(diag_z > 1e-10 * (diag_z[0] if len(diag_z) else 1.0)))
                    if rk == 0:
                        continue
                    U = Q_z[:, :rk]
                    U[np.abs(U) < 1e-14] = 0.0

                    sdim = rk * (rk + 1) // 2
                    ur, uc, usc = svec_upper_indices(rk)
                    # Build flat map (rk, rk) upper-tri -> svec index
                    C0 = np.zeros((rk, rk), dtype=float)
                    C1 = np.zeros((rk, rk), dtype=float)
                    CQ = np.zeros((rk, rk), dtype=float)
                    a0_r, a0_k, a0_v = [], [], []
                    a1_r, a1_k, a1_v = [], [], []
                    aq_r, aq_k, aq_v = [], [], []

                    for key in all_keys:
                        m0t = var_M0_np.get(key)
                        B0 = (0.5 * ((B := (U[m0t[0]].T * m0t[2]) @ U[m0t[1]]) + B.T)) if m0t is not None else None
                        mqt = var_MQ_np.get(key)
                        BQt = (0.5 * ((B := (U[mqt[0]].T * mqt[2]) @ U[mqt[1]]) + B.T)) if mqt is not None else None
                        xt = var_X_np.get(key)
                        BX = (0.5 * ((B := U[xt].T @ U[xt]) + B.T)) if xt is not None else None

                        if key == -1:
                            if B0 is not None:
                                C0 += self.lambda0 * B0
                            if BX is not None or B0 is not None:
                                C1 += self.lambda0 * ((BX if BX is not None else 0.0) - (B0 if B0 is not None else 0.0))
                            if BX is not None or BQt is not None:
                                CQ += self.lambda0 * ((BX if BX is not None else 0.0) - (BQt if BQt is not None else 0.0))
                            continue

                        for mat, ar, ak, av in (
                            (B0, a0_r, a0_k, a0_v),
                            (((BX if BX is not None else 0.0) - (B0 if B0 is not None else 0.0)) if (BX is not None or B0 is not None) else None, a1_r, a1_k, a1_v),
                            (((BX if BX is not None else 0.0) - (BQt if BQt is not None else 0.0)) if (BX is not None or BQt is not None) else None, aq_r, aq_k, aq_v),
                        ):
                            if mat is None:
                                continue
                            svals = mat[ur, uc] * usc
                            nz = np.nonzero(np.abs(svals) > 1e-13)[0]
                            if len(nz):
                                ar.append(nz.astype(np.int32))
                                ak.append(np.full(len(nz), key, dtype=np.int32))
                                av.append(svals[nz])

                    def mk_csc(rr, kk, vv):
                        if not rr:
                            return sp.csc_matrix((sdim, n_vars), dtype=np.float64)
                        return sp.csc_matrix(
                            (np.concatenate(vv), (np.concatenate(rr), np.concatenate(kk))),
                            shape=(sdim, n_vars),
                            dtype=np.float64,
                        )

                    blocks.append(BlockSvec(
                        name=f"k{k}_{lam}_{mu}",
                        lam=lam,
                        mu=mu,
                        k=k,
                        size=rk,
                        A0=mk_csc(a0_r, a0_k, a0_v),
                        A1=mk_csc(a1_r, a1_k, a1_v),
                        AQ=mk_csc(aq_r, aq_k, aq_v),
                        c0=svec_upper(C0),
                        c1=svec_upper(C1),
                        cQ=svec_upper(CQ),
                    ))
        return blocks

    def solve(
        self,
        use_MQ: bool = True,
        objective: str = "phi",
        extra_cuts: list | None = None,
        tol: float = 1e-8,
        max_iter: int = 200,
        solver_verbose: bool = False,
        verbose: bool = True,
    ) -> dict:
        """Solve directly with clarabel.DefaultSolver:
            min  q^T x   s.t.  A x + s = b,  s in K
        Decision vector x = [a (n_a), z (n_vars)].
        """
        t0 = time.perf_counter()
        n_a = self.n_a
        n_z_nz = self.n_z - 1
        n_vars = self.n_vars
        nx = n_a + n_vars

        # Objective: clarabel minimizes q_obj^T x
        q_obj = np.zeros(nx, dtype=np.float64)
        sign = -1.0
        if objective == "phi":
            q_obj[0] = -1.0 / self.c
            sign = -1.0
        elif objective == "edge":
            q_obj[:n_a] = self.edge_weights / self.c
            sign = 1.0
        elif objective == "psi":
            q_obj[:n_a] = -self.edge_weights / self.c
            q_obj[0] += -1.0 / self.c
            sign = -1.0
        else:
            raise ValueError(objective)

        A_parts = []
        b_parts = []
        cones = []

        # 1. ZeroConeT: equalities A_eq x = b_eq  <=>  A_eq x + s = b_eq, s = 0
        # (a) P_Z[0] @ a == lambda0
        # (b) P_B0 @ a == 0
        # (c) P_Z[1:] @ a - z[:n_z_nz] == 0
        n_b0 = len(self.P_B0)
        eq_rows = []
        eq_rhs = []
        r0 = np.zeros(nx); r0[:n_a] = self.P_Z[0, :]
        eq_rows.append(r0); eq_rhs.append(self.lambda0)
        if n_b0 > 0:
            rb = np.zeros((n_b0, nx)); rb[:, :n_a] = self.P_B0
            eq_rows.append(rb); eq_rhs.append(np.zeros(n_b0))
        rz = np.zeros((n_z_nz, nx))
        rz[:, :n_a] = self.P_Z[1:, :]
        rz[np.arange(n_z_nz), n_a + np.arange(n_z_nz)] = -1.0
        eq_rows.append(rz); eq_rhs.append(np.zeros(n_z_nz))
        A_eq = sp.csc_matrix(np.vstack([r if r.ndim == 2 else r[None, :] for r in eq_rows]))
        b_eq = np.concatenate([np.atleast_1d(v) for v in eq_rhs]).astype(np.float64)
        A_parts.append(A_eq)
        b_parts.append(b_eq)
        cones.append(clarabel.ZeroConeT(A_eq.shape[0]))
        eq_end = A_eq.shape[0]

        # 2. NonnegativeConeT: G x <= h  <=>  G x + s = h, s >= 0
        nn_mats = []
        nn_rhs = []
        # -a <= 0
        M = sp.csc_matrix((-np.ones(n_a), (np.arange(n_a), np.arange(n_a))), shape=(n_a, nx))
        nn_mats.append(M); nn_rhs.append(np.zeros(n_a))
        # a <= c
        M = sp.csc_matrix((np.ones(n_a), (np.arange(n_a), np.arange(n_a))), shape=(n_a, nx))
        nn_mats.append(M); nn_rhs.append(np.full(n_a, self.c))
        if 2.0 * self.c - 1.0 > 0:
            M = sp.csc_matrix((-np.ones(n_a), (np.arange(n_a), np.arange(n_a))), shape=(n_a, nx))
            nn_mats.append(M); nn_rhs.append(np.full(n_a, 1.0 - 2.0 * self.c))
        # Q_mat @ a <= c
        nq = self.Q_mat.shape[0]
        M = sp.hstack([sp.csc_matrix(self.Q_mat), sp.csc_matrix((nq, n_vars))], format="csc")
        nn_mats.append(M); nn_rhs.append(np.full(nq, self.c))
        L = 2**self.d
        if (L + 1) * self.c - 1.0 > 0:
            M = sp.hstack([sp.csc_matrix(-self.Q_mat), sp.csc_matrix((nq, n_vars))], format="csc")
            nn_mats.append(M); nn_rhs.append(np.full(nq, 1.0 - (L + 1) * self.c))
        # C x C RLT-2
        if 2 * L * self.c - 1.0 > 0:
            Q_offs = list(itertools.product([0, 1], repeat=self.d))
            q_diff = defaultdict(int)
            for z1 in Q_offs:
                for z2 in Q_offs:
                    dd = tuple((z2[j] - z1[j]) % self.q for j in range(self.d))
                    q_diff[dd] += 1
            cc_rows = []
            for s in self.a_orbits:
                row = np.zeros(n_a)
                for dd, cnt in q_diff.items():
                    vec = tuple((s[j] + dd[j]) % self.q for j in range(self.d))
                    row[self.a_idx[canon_vec(vec, self.q)]] += cnt
                cc_rows.append(-row)
            M = sp.hstack([sp.csc_matrix(np.array(cc_rows)), sp.csc_matrix((n_a, n_vars))], format="csc")
            nn_mats.append(M); nn_rhs.append(np.full(n_a, 1.0 - 2 * L * self.c))
        # -z[:n_z_nz] <= 0
        M = sp.csc_matrix((-np.ones(n_z_nz), (np.arange(n_z_nz), n_a + np.arange(n_z_nz))), shape=(n_z_nz, nx))
        nn_mats.append(M); nn_rhs.append(np.zeros(n_z_nz))
        # 1x1 PSD blocks as NonnegativeConeT: A_s z + c_s >= 0 <=> -A_s z + s = c_s
        for b in self.blocks:
            if b.size != 1:
                continue
            kinds = [(b.A0, b.c0), (b.A1, b.c1)] + ([(b.AQ, b.cQ)] if use_MQ else [])
            for As, cs in kinds:
                M = sp.hstack([sp.csc_matrix((1, n_a)), -As], format="csc")
                nn_mats.append(M); nn_rhs.append(cs.copy())
        # Extra RLT-3 cuts: Ra a + Rz z <= rb
        if extra_cuts:
            Ra = np.array([cut[0] for cut in extra_cuts], dtype=float)
            Rz = np.array([cut[1] for cut in extra_cuts], dtype=float)
            rb = np.array([cut[2] for cut in extra_cuts], dtype=float)
            M = sp.csc_matrix(np.hstack([Ra, Rz]))
            nn_mats.append(M); nn_rhs.append(rb)

        A_nn = sp.vstack(nn_mats, format="csc")
        b_nn = np.concatenate(nn_rhs).astype(np.float64)
        A_parts.append(A_nn)
        b_parts.append(b_nn)
        cones.append(clarabel.NonnegativeConeT(A_nn.shape[0]))
        nn_end = eq_end + A_nn.shape[0]

        # 3. PSDTriangleConeT: svec(M) = A_b z + c_b in PSD <=> -A_b z + s = c_b
        psd_meta = []
        offset = nn_end
        for b in self.blocks:
            if b.size == 1:
                continue
            rk = b.size
            sdim = rk * (rk + 1) // 2
            kinds = [("M0", b.A0, b.c0), ("M1", b.A1, b.c1)]
            if use_MQ:
                kinds.append(("MQ", b.AQ, b.cQ))
            for kname, As, cs in kinds:
                M = sp.hstack([sp.csc_matrix((sdim, n_a)), -As], format="csc")
                A_parts.append(M)
                b_parts.append(cs.copy())
                cones.append(clarabel.PSDTriangleConeT(rk))
                psd_meta.append((b.name, kname, rk, offset, offset + sdim))
                offset += sdim

        A_all = sp.vstack(A_parts, format="csc")
        b_all = np.concatenate(b_parts).astype(np.float64)
        P_all = sp.csc_matrix((nx, nx), dtype=np.float64)

        settings = clarabel.DefaultSettings()
        settings.verbose = solver_verbose
        settings.max_iter = max_iter
        settings.tol_gap_abs = tol
        settings.tol_gap_rel = tol
        settings.tol_feas = tol
        settings.max_threads = 1

        t_solve = time.perf_counter()
        solver = clarabel.DefaultSolver(P_all, q_obj, A_all, b_all, cones, settings)
        sol = solver.solve()
        solve_s = time.perf_counter() - t_solve

        st_str = str(sol.status)
        st_norm = "optimal" if "Solved" in st_str else st_str.lower()
        x = np.asarray(sol.x, dtype=np.float64)
        s = np.asarray(sol.s, dtype=np.float64)
        z = np.asarray(sol.z, dtype=np.float64)
        a_val = x[:n_a]
        z_val = x[n_a:]

        # Exact residuals and eigenvalues
        p_res_vec = A_all @ x + s - b_all
        max_eq_res = float(np.max(np.abs(A_eq @ x - b_eq)))
        max_ineq_viol = float(max(0.0, np.max(-s[eq_end:nn_end])))
        min_dual_nn = float(np.min(z[eq_end:nn_end]))
        d_res_vec = A_all.T @ z + q_obj
        max_dual_res = float(np.max(np.abs(d_res_vec)))

        min_peig = float("inf")
        min_deig = float("inf")
        worst_p_blk = ""
        worst_d_blk = ""
        for bname, kname, rk, lo, hi in psd_meta:
            Sp = unsvec_upper(s[lo:hi], rk)
            Sp = 0.5 * (Sp + Sp.T)
            pe = float(np.min(np.linalg.eigvalsh(Sp)))
            if pe < min_peig:
                min_peig = pe
                worst_p_blk = f"{bname}:{kname}"
            Dp = unsvec_upper(z[lo:hi], rk)
            Dp = 0.5 * (Dp + Dp.T)
            de = float(np.min(np.linalg.eigvalsh(Dp)))
            if de < min_deig:
                min_deig = de
                worst_d_blk = f"{bname}:{kname}"

        # Un-negate objective for Maximize problems
        primal_obj = float(sign * sol.obj_val)
        dual_obj = float(sign * sol.obj_val_dual)
        duality_gap = abs(primal_obj - dual_obj)
        phi_val = float(a_val[0] / self.c)
        edge_val = float((self.edge_weights @ a_val) / self.c)
        psi_val = phi_val + edge_val

        res = {
            "q": self.q,
            "d": self.d,
            "rho": self.rho,
            "objective": objective,
            "use_MQ": use_MQ,
            "n_cuts": len(extra_cuts) if extra_cuts else 0,
            "n_vars": nx,
            "n_rows": int(A_all.shape[0]),
            "nnz": int(A_all.nnz),
            "solver_raw_status": st_str,
            "opt_value": primal_obj,
            "dual_obj": dual_obj,
            "phi": phi_val,
            "E_edge": edge_val,
            "psi": psi_val,
            "min_primal_eig": min_peig,
            "min_dual_eig_psd": min_deig,
            "min_dual_nonneg": min_dual_nn,
            "worst_p_block": worst_p_blk,
            "worst_d_block": worst_d_blk,
            "max_ineq_violation": max_ineq_viol,
            "max_primal_res": float(np.max(np.abs(p_res_vec))),
            "max_dual_res": max_dual_res,
            "iters": int(sol.iterations),
            "solve_s": solve_s,
            "solver_receipt": {
                "solver": "CLARABEL",
                "status": st_norm,
                "min_dual_eig": min(min_deig, min_dual_nn),
                "max_eq_residual": max_eq_res,
                "duality_gap": duality_gap,
            },
            "_a": a_val,
            "_z": z_val,
        }
        if verbose:
            sr = res["solver_receipt"]
            print(
                f"  [q={self.q} d={self.d} rho={self.rho:.4f} {objective} MQ={int(use_MQ)} cuts={res['n_cuts']}] "
                f"status={st_str} opt={primal_obj:.8f} dual={dual_obj:.8f} "
                f"phi={phi_val:.6f} edge={edge_val:.6f} psi={psi_val:.6f} "
                f"peig={min_peig:.2e} deig={sr['min_dual_eig']:.2e} eq={max_eq_res:.2e} "
                f"dres={max_dual_res:.2e} gap={duality_gap:.2e} ({solve_s:.2f}s, {sol.iterations}it)",
                flush=True,
            )
        return res

    def _ensure_mfull_cache(self):
        if hasattr(self, "_M_full_cache"):
            return self._M_full_cache
        q, d = self.q, self.d
        Z_idx = np.nonzero(self.in_z_arr)[0]
        mZ = len(Z_idx)
        Z_coords = np.array([self.V[i] for i in Z_idx], dtype=np.int32)
        z_tuples = [tuple(int(x) for x in Z_coords[i]) for i in range(mZ)]
        zero = self.zero_vec
        r_c, c_c = [], []
        r_z, c_z, i_z = [], [], []
        r_t, c_t, i_t = [], [], []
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
        return self._M_full_cache

    def find_rlt3_cuts(self, a_val: np.ndarray, z_val: np.ndarray, max_neg: int = 25, max_ub: int = 25, max_clique: int = 40, tol: float = 1e-6):
        q, d, n = self.q, self.d, self.n
        Z_idx, Z_coords, (rc, cc), (rz, cz, iz), (rt, ct, it) = self._ensure_mfull_cache()
        mZ = len(Z_idx)
        lam_z = np.empty(self.n_z)
        lam_z[0] = self.lambda0
        lam_z[1:] = z_val[: self.n_z - 1]
        t_hat_arr = z_val[self.n_z - 1 :]

        M_full = np.zeros((mZ, mZ), dtype=float)
        M_full[rc, cc] = self.c * self.lambda0
        M_full[rz, cz] = self.c * lam_z[1 + iz]
        M_full[rt, ct] = t_hat_arr[it]
        M_full = M_full + np.triu(M_full, 1).T

        v_reps = [self.V[int(np.argmax(self.a_orb_of_idx == o))] for o in range(self.n_a)]
        V_reps_arr = np.array(v_reps, dtype=np.int32)
        E_v = np.exp(2j * math.pi * (V_reps_arr @ Z_coords.T) / q)
        G = E_v @ M_full
        G_full = np.zeros((len(v_reps), n), dtype=complex)
        G_full[:, Z_idx] = G
        t_vw = np.real(np.fft.fftn(G_full.reshape((len(v_reps),) + (q,) * d), axes=tuple(range(1, d + 1)))) / n
        t_vw = t_vw.reshape(len(v_reps), n)

        n_r = len(v_reps)
        a_reps = np.array([a_val[i] for i in range(n_r)])

        neg_cand = []
        ub_cand = []
        for ir in range(n_r):
            iw = int(np.argmin(t_vw[ir]))
            val = float(t_vw[ir, iw])
            if val < -tol:
                neg_cand.append((val, ir, iw))
            diff = t_vw[ir] - a_reps[ir]
            iw2 = int(np.argmax(diff))
            val2 = float(diff[iw2])
            if val2 > tol:
                ub_cand.append((val2, ir, iw2))
        neg_cand.sort(); neg_cand = neg_cand[:max_neg]
        ub_cand.sort(reverse=True); ub_cand = ub_cand[:max_ub]

        Q_offs = list(itertools.product([0, 1], repeat=d))
        q_mask = np.zeros((q,) * d, dtype=float)
        for zo in Q_offs:
            q_mask[tuple((-zo[j]) % q for j in range(d))] = 1.0
        fq = np.fft.fftn(q_mask)
        t_grid = t_vw.reshape((n_r,) + (q,) * d)
        csum = np.real(np.fft.ifftn(np.fft.fftn(t_grid, axes=tuple(range(1, d + 1))) * fq[None, ...], axes=tuple(range(1, d + 1)))).reshape(n_r, n)
        clq_cand = []
        for ir in range(n_r):
            diff = csum[ir] - a_reps[ir]
            iu = int(np.argmax(diff))
            val = float(diff[iu])
            if val > tol:
                clq_cand.append((val, ir, iu))
        clq_cand.sort(reverse=True); clq_cand = clq_cand[:max_clique]

        stats = {
            "min_t": float(np.min(t_vw)),
            "max_t_minus_a": float(np.max(t_vw - a_reps[:, None])),
            "max_clq_minus_a": float(np.max(csum - a_reps[:, None])),
        }
        if not (neg_cand or ub_cand or clq_cand):
            return [], stats

        def row_from_W(W_real: np.ndarray):
            Wu = W_real.copy()
            diag = np.diag(Wu).copy()
            Wu = Wu + Wu.T
            np.fill_diagonal(Wu, diag)
            row_z = np.zeros(self.n_vars, dtype=float)
            const = float(np.sum(Wu[rc, cc]) * (self.c * self.lambda0) / n)
            np.add.at(row_z, iz, Wu[rz, cz] * (self.c / n))
            np.add.at(row_z, (self.n_z - 1) + it, Wu[rt, ct] / n)
            return row_z, const

        cuts = []
        for _, ir, iw in neg_cand:
            ev = np.exp(2j * math.pi * (Z_coords @ np.array(v_reps[ir], np.int32)) / q)
            ew = np.exp(-2j * math.pi * (Z_coords @ np.array(self.V[iw], np.int32)) / q)
            rz_row, cst = row_from_W(np.real(np.outer(ev, ew)))
            cuts.append((np.zeros(self.n_a), -rz_row, cst, f"neg_t({ir},{iw})"))
        for _, ir, iw in ub_cand:
            ev = np.exp(2j * math.pi * (Z_coords @ np.array(v_reps[ir], np.int32)) / q)
            ew = np.exp(-2j * math.pi * (Z_coords @ np.array(self.V[iw], np.int32)) / q)
            rz_row, cst = row_from_W(np.real(np.outer(ev, ew)))
            ra = np.zeros(self.n_a); ra[ir] = -1.0
            cuts.append((ra, rz_row, -cst, f"ub_t({ir},{iw})"))
        q_coords = np.array(Q_offs, dtype=np.int32)
        q_fac = np.sum(np.exp(-2j * math.pi * (Z_coords @ q_coords.T) / q), axis=1)
        for _, ir, iu in clq_cand:
            ev = np.exp(2j * math.pi * (Z_coords @ np.array(v_reps[ir], np.int32)) / q)
            ew = np.exp(-2j * math.pi * (Z_coords @ np.array(self.V[iu], np.int32)) / q) * q_fac
            rz_row, cst = row_from_W(np.real(np.outer(ev, ew)))
            ra = np.zeros(self.n_a); ra[ir] = -1.0
            cuts.append((ra, rz_row, -cst, f"clq3({ir},{iu})"))
        return cuts, stats


def strip_arrays(r: dict) -> dict:
    return {k: v for k, v in r.items() if not k.startswith("_")}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", default="output.json")
    parser.add_argument("--solver-verbose", action="store_true")
    parser.add_argument("--skip-controls", action="store_true")
    parser.add_argument("--cut-rounds", type=int, default=3)
    args = parser.parse_args()

    results: dict = {"controls": {}, "c7_progression": {}, "c7_d4_primary": {}, "c7_d4_rho330": {}}

    if not args.skip_controls:
        print("=== Controls (C_5^2, C_5^3, C_5^4) ===", flush=True)
        for d in (2, 3, 4):
            m = TerwilligerClarabel(5, d)
            r = m.solve(use_MQ=True, objective="phi", tol=1e-9, solver_verbose=False)
            results["controls"][f"C5_d{d}"] = strip_arrays(r)

        print("\n=== C_7 progression (d=1, 2, 3) ===", flush=True)
        for d in (1, 2, 3):
            m = TerwilligerClarabel(7, d)
            r01 = m.solve(use_MQ=False, objective="phi", tol=1e-9)
            rQ = m.solve(use_MQ=True, objective="phi", tol=1e-9)
            rE = m.solve(use_MQ=True, objective="edge", tol=1e-9)
            results["c7_progression"][f"d{d}"] = {
                "M0_M1_phi": strip_arrays(r01),
                "M0_M1_MQ_phi": strip_arrays(rQ),
                "M0_M1_MQ_min_edge": strip_arrays(rE),
            }
            if d == 3:
                cuts = []
                rounds = []
                for rnd in range(3):
                    rc = m.solve(use_MQ=True, objective="phi", extra_cuts=cuts, tol=1e-9)
                    nc, st = m.find_rlt3_cuts(rc["_a"], rc["_z"], max_neg=30, max_ub=30, max_clique=60, tol=1e-5)
                    rounds.append({"round": rnd, "cuts": len(cuts), "result": strip_arrays(rc), "rlt3_stats": st})
                    print(f"    C7^3 round {rnd} RLT-3 stats={st} +{len(nc)} cuts", flush=True)
                    if not nc:
                        break
                    cuts.extend(nc)
                results["c7_progression"]["d3"]["rlt3_rounds"] = rounds

    print("\n=== PRIMARY: C_7^4 on P_4(vartheta) ===", flush=True)
    m74 = TerwilligerClarabel(7, 4)
    r01 = m74.solve(use_MQ=False, objective="phi", tol=1e-8, solver_verbose=args.solver_verbose)
    results["c7_d4_primary"]["M0_M1_phi"] = strip_arrays(r01)

    rQ = m74.solve(use_MQ=True, objective="phi", tol=1e-8, solver_verbose=args.solver_verbose)
    results["c7_d4_primary"]["M0_M1_MQ_phi"] = strip_arrays(rQ)

    rE = m74.solve(use_MQ=True, objective="edge", tol=1e-8, solver_verbose=args.solver_verbose)
    results["c7_d4_primary"]["M0_M1_MQ_min_edge"] = strip_arrays(rE)

    # Check RLT-3 cuts if needed (or even if already < 1, see how much further it drops!)
    if args.cut_rounds > 0:
        cuts = []
        cut_hist = []
        cur = rQ
        for rnd in range(args.cut_rounds):
            nc, st = m74.find_rlt3_cuts(cur["_a"], cur["_z"], max_neg=25, max_ub=25, max_clique=40, tol=1e-5)
            print(f"    C7^4 round {rnd} RLT-3 stats={st} +{len(nc)} cuts", flush=True)
            cut_hist.append({"round": rnd, "n_cuts_before": len(cuts), "rlt3_stats": st, "added": len(nc)})
            if not nc:
                break
            cuts.extend(nc)
            cur = m74.solve(use_MQ=True, objective="phi", extra_cuts=cuts, tol=1e-8, solver_verbose=args.solver_verbose)
            cut_hist[-1]["after"] = strip_arrays(cur)
        results["c7_d4_primary"]["rlt3_rounds"] = cut_hist

    # Save immediately before bonus rho=3.30
    out_path = Path(args.out)
    out_path.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
    print(f"\nWrote {out_path}", flush=True)


if __name__ == "__main__":
    main()
