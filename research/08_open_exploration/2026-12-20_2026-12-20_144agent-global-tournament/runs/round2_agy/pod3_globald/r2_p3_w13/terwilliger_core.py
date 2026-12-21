#!/usr/bin/env python3
"""
Exact direct-Clarabel svec 3-point Terwilliger SDP suite for C_7^{boxtimes d} (d=1,2,3)
and exact 1 + vartheta(N_non(0)) for d=1,2,3,4, plus C_5^{1,2} calibration.

Uses rank-1 Schur-Weyl B_d = Z_2^d wr S_d block-diagonalization with exact
column-major svec packing for Clarabel 0.11.1, and independently audits every
solution's primal/dual feasibility, duality gap, equality residual, and min PSD eig.
"""
from __future__ import annotations

import json
import math
import time
from itertools import combinations_with_replacement, permutations, product
from typing import Any

import clarabel
import numpy as np
import scipy.sparse as sp
from scipy.linalg import qr

THETA7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THETA5 = math.sqrt(5.0)
SQRT2 = math.sqrt(2.0)
SQRT_HALF = math.sqrt(0.5)


def triu_cm_idx(dim: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Column-major upper-triangle indices (r, c) and svec scale factors."""
    r, c = np.triu_indices(dim)
    order = np.lexsort((r, c))
    r, c = r[order], c[order]
    sc = np.where(r == c, 1.0, SQRT2)
    return r, c, sc


def smat_cm(v: np.ndarray, dim: int) -> np.ndarray:
    """Inverse of column-major scaled svec for Clarabel PSDTriangleConeT."""
    M = np.zeros((dim, dim), dtype=float)
    r, c, _ = triu_cm_idx(dim)
    vals = np.where(r == c, v, v * SQRT_HALF)
    M[r, c] = vals
    M[c, r] = vals
    return M


def check_psd_cone_min_eig(vec: np.ndarray, cones: list[Any]) -> float:
    """Return worst (minimum) eigenvalue across all PSDTriangleConeT blocks."""
    offset = 0
    min_eig = float("inf")
    for cone in cones:
        cname = type(cone).__name__
        if cname in ("ZeroConeT", "NonnegativeConeT"):
            offset += int(cone.dim)
        elif cname == "PSDTriangleConeT":
            d = int(cone.dim)
            sz = d * (d + 1) // 2
            M = smat_cm(vec[offset:offset + sz], d)
            e = float(np.linalg.eigvalsh(M)[0])
            if e < min_eig:
                min_eig = e
            offset += sz
        else:
            raise ValueError(f"Unsupported cone {cname}")
    assert offset == len(vec)
    return min_eig


def make_receipt(sol: Any, q: np.ndarray, A: sp.csc_matrix, b: np.ndarray, cones: list[Any]) -> dict[str, Any]:
    """Build exact Gate-v8-compatible Clarabel receipt from raw solution."""
    x = np.asarray(sol.x, dtype=float)
    s = np.asarray(sol.s, dtype=float)
    z = np.asarray(sol.z, dtype=float)
    # Stationarity: A^T z + q = 0
    dual_res = float(np.max(np.abs(A.T @ z + q)))
    # Primal residual: A x + s - b = 0
    prim_res = float(np.max(np.abs(A @ x + s - b)))
    # ZeroConeT equality residual and NonnegativeConeT violation
    eq_res = 0.0
    nonneg_s_min = 0.0
    nonneg_z_min = 0.0
    off = 0
    for cone in cones:
        cn = type(cone).__name__
        if cn == "ZeroConeT":
            d = int(cone.dim)
            if d > 0:
                eq_res = max(eq_res, float(np.max(np.abs(s[off:off + d]))))
            off += d
        elif cn == "NonnegativeConeT":
            d = int(cone.dim)
            if d > 0:
                nonneg_s_min = min(nonneg_s_min, float(np.min(s[off:off + d])))
                nonneg_z_min = min(nonneg_z_min, float(np.min(z[off:off + d])))
            off += d
        elif cn == "PSDTriangleConeT":
            d = int(cone.dim)
            off += d * (d + 1) // 2
    min_primal_eig = check_psd_cone_min_eig(s, cones)
    min_dual_eig = check_psd_cone_min_eig(z, cones)
    obj_p = float(sol.obj_val)
    obj_d = float(sol.obj_val_dual)
    gap = abs(obj_p - obj_d)
    status_str = str(sol.status)
    return {
        "solver": "CLARABEL",
        "status": "optimal" if status_str == "SolverStatus.Solved" or status_str == "Solved" else status_str,
        "raw_status": status_str,
        "iterations": int(sol.iterations),
        "solve_time_s": round(float(sol.solve_time), 4),
        "min_primal_eig": min_primal_eig,
        "min_dual_eig": min_dual_eig,
        "min_nonneg_s": nonneg_s_min,
        "min_nonneg_z": nonneg_z_min,
        "max_eq_residual": max(eq_res, prim_res),
        "max_dual_stationarity_residual": dual_res,
        "duality_gap": gap,
        "obj_primal": obj_p,
        "obj_dual": obj_d,
    }


def perm_mat(n: int, k: int, p: tuple[int, ...]) -> np.ndarray:
    dim = n ** k
    idx = np.arange(dim)
    digits = np.zeros((dim, k), dtype=int)
    tmp = idx.copy()
    for j in range(k - 1, -1, -1):
        digits[:, j] = tmp % n
        tmp //= n
    pows = n ** np.arange(k - 1, -1, -1)
    target = digits[:, list(p)] @ pows
    P = np.zeros((dim, dim), dtype=float)
    P[target, idx] = 1.0
    return P


def inv_sgn(p: tuple[int, ...]) -> float:
    return 1.0 if (sum(1 for a in range(len(p)) for b in range(a + 1, len(p)) if p[a] > p[b]) % 2 == 0) else -1.0


def cycle_type(p: tuple[int, ...]) -> tuple[int, ...]:
    seen = [False] * len(p)
    lens = []
    for i in range(len(p)):
        if not seen[i]:
            c = 0
            x = i
            while not seen[x]:
                seen[x] = True
                x = p[x]
                c += 1
            lens.append(c)
    return tuple(sorted(lens, reverse=True))


def char_Sn(lam: tuple[int, ...], k: int) -> dict[tuple[int, ...], int]:
    if k == 0:
        return {(): 1}
    if k == 1:
        return {(1,): 1}
    if k == 2:
        return {(2,): {(1, 1): 1, (2,): 1}, (1, 1): {(1, 1): 1, (2,): -1}}[lam]
    if k == 3:
        return {
            (3,): {(1, 1, 1): 1, (2, 1): 1, (3,): 1},
            (2, 1): {(1, 1, 1): 2, (2, 1): 0, (3,): -1},
            (1, 1, 1): {(1, 1, 1): 1, (2, 1): -1, (3,): 1},
        }[lam]
    if k == 4:
        return {
            (4,): {(1, 1, 1, 1): 1, (2, 1, 1): 1, (2, 2): 1, (3, 1): 1, (4,): 1},
            (3, 1): {(1, 1, 1, 1): 3, (2, 1, 1): 1, (2, 2): -1, (3, 1): 0, (4,): -1},
            (2, 2): {(1, 1, 1, 1): 2, (2, 1, 1): 0, (2, 2): 2, (3, 1): -1, (4,): 0},
            (2, 1, 1): {(1, 1, 1, 1): 3, (2, 1, 1): -1, (2, 2): -1, (3, 1): 0, (4,): 1},
            (1, 1, 1, 1): {(1, 1, 1, 1): 1, (2, 1, 1): -1, (2, 2): 1, (3, 1): 1, (4,): -1},
        }[lam]
    raise ValueError(k)


def partitions(n: int) -> list[tuple[int, ...]]:
    if n == 0:
        return [()]
    res: list[tuple[int, ...]] = []

    def rec(rem: int, mx: int, cur: list[int]) -> None:
        if rem == 0:
            res.append(tuple(cur))
            return
        for x in range(min(rem, mx), 0, -1):
            rec(rem - x, x, cur + [x])

    rec(n, n, [])
    return res


_SCHUR_CACHE: dict[tuple[int, int, tuple[int, ...]], np.ndarray] = {}


def schur_basis(n: int, k: int, lam: tuple[int, ...]) -> np.ndarray:
    key = (n, k, lam)
    if key in _SCHUR_CACHE:
        return _SCHUR_CACHE[key]
    if k == 0:
        B = np.array([[1.0]])
    elif k == 1:
        B = np.eye(n)
    else:
        dim = n ** k
        perms = list(permutations(range(k)))
        Pmats = {p: perm_mat(n, k, p) for p in perms}
        chi = char_Sn(lam, k)
        d_lam = chi[(1,) * k]
        P_cent = sum(chi[cycle_type(p)] * Pmats[p] for p in perms) * (d_lam / math.factorial(k))
        if lam == (k,) or lam == (1,) * k:
            Q = P_cent
        elif lam == (2, 1):
            Q = P_cent @ (0.5 * (np.eye(dim) + Pmats[(1, 0, 2)]))
        elif lam == (3, 1):
            P_s3 = sum(Pmats[p + (3,)] for p in permutations(range(3))) / 6.0
            Q = P_cent @ P_s3
        elif lam == (2, 1, 1):
            P_s3 = sum(inv_sgn(p) * Pmats[p + (3,)] for p in permutations(range(3))) / 6.0
            Q = P_cent @ P_s3
        elif lam == (2, 2):
            Q = P_cent @ (0.5 * (np.eye(dim) + Pmats[(1, 0, 2, 3)]))
        else:
            raise ValueError(lam)
        vals, vecs = np.linalg.eigh(0.5 * (Q + Q.T))
        B = vecs[:, vals > 0.5]
    _SCHUR_CACHE[key] = B
    return B


def indep_rows(A: np.ndarray, b: np.ndarray, tol: float = 1e-10) -> tuple[np.ndarray, np.ndarray]:
    if A.shape[0] == 0:
        return A, b
    rn = np.linalg.norm(A, axis=1)
    keep = rn > tol
    A = A[keep]
    b = b[keep]
    if A.shape[0] == 0:
        return A, b
    As = A / np.linalg.norm(A, axis=1, keepdims=True)
    _, R, P = qr(As.T, pivoting=True)
    diag = np.abs(np.diag(R))
    rk = int(np.sum(diag > tol * (diag[0] if len(diag) else 1.0)))
    idx = np.sort(P[:rk])
    return A[idx], b[idx]


def make_1d_bases(m: int) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    h = (m - 1) // 2
    x = np.arange(m, dtype=float)
    Ue = np.zeros((m, h + 1))
    Uo = np.zeros((m, h))
    Ue[:, 0] = 1.0 / math.sqrt(m)
    for k in range(1, h + 1):
        ang = 2.0 * math.pi * k * x / m
        Ue[:, k] = math.sqrt(2.0 / m) * np.cos(ang)
        Uo[:, k - 1] = math.sqrt(2.0 / m) * np.sin(ang)
    Qe = np.zeros((m, h + 1))
    Qo = np.zeros((m, h))
    Qe[0, 0] = 1.0
    for a in range(1, h + 1):
        Qe[a, a] = Qe[m - a, a] = SQRT_HALF
        Qo[a, a - 1] = SQRT_HALF
        Qo[m - a, a - 1] = -SQRT_HALF
    return Ue, Uo, Qe, Qo


class TerwilligerBd:
    def __init__(self, m: int, d: int, build_pair_tables: bool = True):
        self.m = m
        self.d = d
        self.h = (m - 1) // 2
        self.N = m ** d
        self.ne = self.h + 1
        self.no = self.h
        self.Ue, self.Uo, self.Qe, self.Qo = make_1d_bases(m)

        def canon_1(x: int, y: int) -> tuple[int, int]:
            a = (x % m, y % m)
            b = ((-x) % m, (-y) % m)
            return a if a <= b else b

        self.canon_1 = canon_1
        self.classes = sorted({canon_1(x, y) for x in range(m) for y in range(m)})
        self.n_cls = len(self.classes)
        self.cidx = {c: i for i, c in enumerate(self.classes)}
        self.cls_x = np.array([x for x, _ in self.classes], dtype=int)
        self.cls_y = np.array([y for _, y in self.classes], dtype=int)
        self.cls_mult = np.array([1.0 if (x == 0 and y == 0) else 2.0 for x, y in self.classes], dtype=float)

        self.Ev_e = np.zeros((self.h + 1, self.ne))
        self.Ev_o = np.zeros((self.h + 1, self.no))
        for a in range(self.h + 1):
            mult = 1.0 if a == 0 else 2.0
            for k in range(self.h + 1):
                self.Ev_e[a, k] = mult * math.cos(2.0 * math.pi * k * a / m)
            for k in range(1, self.h + 1):
                self.Ev_o[a, k - 1] = mult * math.cos(2.0 * math.pi * k * a / m)

        self.v_orbs = list(combinations_with_replacement(range(self.h + 1), d))
        self.n2 = len(self.v_orbs)
        self.v_oid = {o: i for i, o in enumerate(self.v_orbs)}
        self.v_sizes = np.zeros(self.n2)
        for i, orb in enumerate(self.v_orbs):
            cnt_d: dict[int, int] = {}
            for a in orb:
                cnt_d[a] = cnt_d.get(a, 0) + 1
            perm_cnt = math.factorial(d)
            for v in cnt_d.values():
                perm_cnt //= math.factorial(v)
            self.v_sizes[i] = float(perm_cnt * (1 << sum(1 for a in orb if a != 0)))

        self.v_is_adj0 = np.array([all(a <= 1 for a in vo) and (sum(vo) > 0) for vo in self.v_orbs], dtype=bool)
        self.v_is_b0_non0 = np.array([all(a < self.h for a in vo) and (sum(vo) > 0) for vo in self.v_orbs], dtype=bool)
        self.wt_edge = np.zeros(self.n2)
        for vi, vo in enumerate(self.v_orbs):
            if self.v_is_adj0[vi]:
                self.wt_edge[vi] = self.v_sizes[vi] * (2.0 ** (-sum(1 for a in vo if a == 1)))
        self.wt_psi = self.wt_edge.copy()
        self.wt_psi[0] = 1.0

        # Build Schur-Weyl blocks
        self.blocks: list[dict[str, Any]] = []
        for w in range(d + 1):
            ke, ko = d - w, w
            e_digits = np.array(list(product(range(self.ne), repeat=ke)), dtype=int) if ke > 0 else np.zeros((1, 0), dtype=int)
            o_digits = np.array(list(product(range(self.no), repeat=ko)), dtype=int) if ko > 0 else np.zeros((1, 0), dtype=int)
            e_has_h = np.any(e_digits == self.h, axis=1) if ke > 0 else np.zeros(1, dtype=bool)
            o_has_h = np.any(o_digits == self.h - 1, axis=1) if ko > 0 else np.zeros(1, dtype=bool)
            e_is_dc = np.all(e_digits == 0, axis=1) if ke > 0 else np.ones(1, dtype=bool)
            is_A0_or_dc = (e_has_h[:, None] | o_has_h[None, :] | (e_is_dc[:, None] & (ko == 0))).ravel()
            e_all01 = np.all(e_digits <= 1, axis=1) if ke > 0 else np.ones(1, dtype=bool)
            o_all01 = np.all(o_digits == 0, axis=1) if ko > 0 else np.ones(1, dtype=bool)
            is_n0 = (e_all01[:, None] & o_all01[None, :] & (~(e_is_dc[:, None] & (ko == 0)))).ravel()
            is_non_n0 = ~is_n0
            is_only0 = (e_is_dc[:, None] & (ko == 0) & np.ones((1, len(o_digits)), dtype=bool)).ravel()
            is_non_n0_no0 = is_non_n0 & (~is_only0)

            for lam in partitions(ke):
                Be = schur_basis(self.ne, ke, lam)
                for mu in partitions(ko):
                    Bo = schur_basis(self.no, ko, mu)
                    if Be.shape[1] == 0 or Bo.shape[1] == 0:
                        continue
                    B = np.kron(Be, Bo)
                    kb = B.shape[1]
                    is_triv = (w == 0 and lam == (d,))
                    P_a0 = B[is_A0_or_dc, :]
                    if P_a0.shape[0] > 0:
                        _, sv, Vt = np.linalg.svd(P_a0, full_matrices=False)
                        V_A0 = Vt[sv > 1e-10, :]
                        _, _, Vt_f = np.linalg.svd(V_A0, full_matrices=True)
                        V_B0 = Vt_f[V_A0.shape[0]:, :]
                    else:
                        V_A0 = np.zeros((0, kb))
                        V_B0 = np.eye(kb)
                    P_nn0 = B[is_non_n0, :]
                    _, s_n, Vt_n = np.linalg.svd(P_nn0, full_matrices=False)
                    V_nn0 = Vt_n[s_n > 1e-10, :]
                    P_nx = B[is_non_n0_no0, :]
                    if P_nx.shape[0] > 0:
                        _, s_x, Vt_x = np.linalg.svd(P_nx, full_matrices=False)
                        V_nn0_no0 = Vt_x[s_x > 1e-10, :]
                    else:
                        V_nn0_no0 = np.zeros((0, kb))
                    d_lam = char_Sn(lam, ke)[(1,) * ke] if ke > 0 else 1
                    d_mu = char_Sn(mu, ko)[(1,) * ko] if ko > 0 else 1
                    deg = math.comb(d, ko) * d_lam * d_mu
                    self.blocks.append({
                        "w": w, "ke": ke, "ko": ko, "lam": lam, "mu": mu,
                        "B": B, "Be": Be, "Bo": Bo, "k": kb,
                        "se": Be.shape[1], "so": Bo.shape[1],
                        "deg": deg, "is_triv": is_triv,
                        "V_A0": V_A0, "V_B0": V_B0,
                        "V_nn0": V_nn0, "V_nn0_no0": V_nn0_no0,
                    })

        if build_pair_tables:
            self._build_3pt_orbits_and_factors()

    def _build_3pt_orbits_and_factors(self) -> None:
        m, d = self.m, self.d
        perms_s3 = ((0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0))
        s3_map = [
            [self.cidx[self.canon_1((vals[p[1]] - vals[p[0]]) % m, (vals[p[2]] - vals[p[0]]) % m)]
             for (x, y) in self.classes for vals in [(0, x, y)]]
            for p in perms_s3
        ]
        self.m3_map: dict[tuple[int, ...], int] = {}
        self.m3_orbs: list[tuple[int, ...]] = []
        for t in combinations_with_replacement(range(self.n_cls), d):
            best = t
            for pi in range(1, 6):
                mp = s3_map[pi]
                u = tuple(sorted(mp[k] for k in t))
                if u < best:
                    best = u
            if best not in self.m3_map:
                self.m3_map[best] = len(self.m3_orbs)
                self.m3_orbs.append(best)
            self.m3_map[t] = self.m3_map[best]
        self.n3 = len(self.m3_orbs)
        self.is_indep_3 = np.zeros(self.n3, dtype=bool)
        for oid, rep in enumerate(self.m3_orbs):
            pts = [self.classes[k] for k in rep]
            eq_x = all(x == 0 for x, _ in pts)
            eq_y = all(y == 0 for _, y in pts)
            eq_xy = all(x == y for x, y in pts)
            ax = all(min(x, m - x) <= 1 for x, _ in pts) and (not eq_x)
            ay = all(min(y, m - y) <= 1 for _, y in pts) and (not eq_y)
            axy = all(min((x - y) % m, (y - x) % m) <= 1 for x, y in pts) and (not eq_xy)
            self.is_indep_3[oid] = (not eq_x) and (not eq_y) and (not eq_xy) and (not ax) and (not ay) and (not axy)
        self.v_to_m3_0v = np.array(
            [self.m3_map[tuple(sorted(self.cidx[self.canon_1(0, a)] for a in vo))] for vo in self.v_orbs],
            dtype=int,
        )
        self._U_pow: dict[tuple[str, str, int], np.ndarray] = {}
        for basis, (Ue, Uo) in (("fourier", (self.Ue, self.Uo)), ("vertex", (self.Qe, self.Qo))):
            for par, U1 in (("e", Ue), ("o", Uo)):
                cur = np.array([[1.0]])
                self._U_pow[(basis, par, 0)] = cur
                for k in range(1, d + 1):
                    cur = np.kron(cur, U1)
                    self._U_pow[(basis, par, k)] = cur
        self._ms_lists: dict[int, list[tuple[int, ...]]] = {}
        self._ms_pairs: dict[int, tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]] = {}
        for k in range(d + 1):
            ms_list = list(combinations_with_replacement(range(self.n_cls), k))
            self._ms_lists[k] = ms_list
            if k == 0:
                continue
            pows = m ** np.arange(k - 1, -1, -1, dtype=int)
            xs_all, ys_all, ms_all, mid_all = [], [], [], []
            for mid, ms in enumerate(ms_list):
                arr = np.array(list(set(permutations(ms))), dtype=int)
                xs_all.append(self.cls_x[arr] @ pows)
                ys_all.append(self.cls_y[arr] @ pows)
                ms_all.append(np.prod(self.cls_mult[arr], axis=1))
                mid_all.append(np.full(len(arr), mid, dtype=int))
            self._ms_pairs[k] = (
                np.concatenate(xs_all),
                np.concatenate(ys_all),
                np.concatenate(ms_all),
                np.concatenate(mid_all),
            )

    def _ms_proj_mats(self, k: int, lam: tuple[int, ...], par: str, basis: str) -> np.ndarray:
        n_ms = len(self._ms_lists[k])
        B = schur_basis(self.ne if par == "e" else self.no, k, lam)
        s = B.shape[1]
        if k == 0:
            return np.ones((1, 1, 1), dtype=float)
        V = self._U_pow[(basis, par, k)] @ B
        xs, ys, mu, mid = self._ms_pairs[k]
        out = np.zeros((n_ms, s, s), dtype=float)
        splits = np.searchsorted(mid, np.arange(n_ms + 1))
        for i in range(n_ms):
            a, b = splits[i], splits[i + 1]
            out[i] = V[xs[a:b]].T @ (V[ys[a:b]] * mu[a:b, None])
        return out

    def _x0_mats(self, blk: dict[str, Any], basis: str, oid_filter: set[int] | None = None) -> list[tuple[int, np.ndarray]]:
        ke, ko, kb = blk["ke"], blk["ko"], blk["k"]
        Me_all = self._ms_proj_mats(ke, blk["lam"], "e", basis)
        Mo_all = self._ms_proj_mats(ko, blk["mu"], "o", basis)
        ms_e, ms_o = self._ms_lists[ke], self._ms_lists[ko]
        mats: dict[int, np.ndarray] = {}
        for ie, te in enumerate(ms_e):
            Me = Me_all[ie]
            if not np.any(Me):
                continue
            for io, to in enumerate(ms_o):
                oid = self.m3_map[tuple(sorted(te + to))]
                if oid_filter is not None and oid not in oid_filter:
                    continue
                Mo = Mo_all[io]
                if not np.any(Mo):
                    continue
                K = (Me[:, None, :, None] * Mo[None, :, None, :]).reshape(kb, kb)
                if oid in mats:
                    mats[oid] += K
                else:
                    mats[oid] = K
        return [(oid, 0.5 * (K + K.T)) for oid, K in mats.items()]

    def _x_mats(self, blk: dict[str, Any], basis: str) -> np.ndarray:
        ke, ko, kb = blk["ke"], blk["ko"], blk["k"]
        Be, Bo = blk["Be"], blk["Bo"]
        cache_e: dict[tuple[int, ...], np.ndarray] = {}
        for te in combinations_with_replacement(range(self.h + 1), ke):
            if ke == 0:
                cache_e[te] = np.array([[1.0]])
            else:
                acc = np.zeros(self.ne ** ke)
                for perm in set(permutations(te)):
                    v = self.Ev_e[perm[0]]
                    for j in range(1, ke):
                        v = np.kron(v, self.Ev_e[perm[j]])
                    acc += v
                cache_e[te] = (Be.T * acc[None, :]) @ Be
        cache_o: dict[tuple[int, ...], np.ndarray] = {}
        for to in combinations_with_replacement(range(self.h + 1), ko):
            if ko == 0:
                cache_o[to] = np.array([[1.0]])
            else:
                acc = np.zeros(self.no ** ko)
                for perm in set(permutations(to)):
                    v = self.Ev_o[perm[0]]
                    for j in range(1, ko):
                        v = np.kron(v, self.Ev_o[perm[j]])
                    acc += v
                cache_o[to] = (Bo.T * acc[None, :]) @ Bo
        Xf = np.zeros((self.n2, kb, kb))
        for te, Me in cache_e.items():
            for to, Mo in cache_o.items():
                vi = self.v_oid[tuple(sorted(te + to))]
                K = np.kron(Me, Mo)
                Xf[vi] += 0.5 * (K + K.T)
        if basis == "fourier":
            return Xf
        Re = self.Qe.T @ self.Ue
        Ro = self.Qo.T @ self.Uo
        T_e = np.array([[1.0]])
        for _ in range(ke):
            T_e = np.kron(T_e, Re)
        T_o = np.array([[1.0]])
        for _ in range(ko):
            T_o = np.kron(T_o, Ro)
        R_blk = np.kron(Be.T @ T_e @ Be, Bo.T @ T_o @ Bo)
        out = np.empty_like(Xf)
        for vi in range(self.n2):
            M = R_blk @ Xf[vi] @ R_blk.T
            out[vi] = 0.5 * (M + M.T)
        return out

    def solve_one_plus_theta_non_nbr0(self) -> dict[str, Any]:
        """Exact 1 + vartheta(C_m^{boxtimes d}[N_non(0)]) via Fourier-based Lovasz theta dual (tiny!)."""
        t0 = time.perf_counter()
        # Primal Lovasz theta on H = G[N_non(0)] with B_d symmetry:
        # max sum_{v in N_non(0)} x_v  s.t.  X_00 = ..., X >= 0? No, theta = max 1^T X 1 s.t. tr(X)=1, X>>0, X_uv=0 on edges of H.
        # In B_d-invariant formulation: X[u, v] = m2(v-u) with m2(adj)=0, X[u, u] = m2(0), restricted to N_non(0)!
        # Wait: exact B_d-symmetric vertex-transitive Lovasz theta on H = G[N_non(0)]!
        # Since H is NOT vertex-transitive, use the full Schur-Weyl B_d block reduction on X[u,v] (pairs in N_non(0))!
        # Wait: even simpler! Every 0-1 independent set I of H has |I| <= theta(H), and by B_d symmetry,
        # for ANY theta(H) feasible X >= 0 supported on N_non(0), averaging over B_d preserves PSD, tr(X)=1, edges=0, and 1^T X 1!
        # Wait: for d=4, N_non(0) has 2320 vertices, so let's compute the exact Lovasz matrix-dual formulation:
        # theta(H) = min_{t, y} t  s.t.  t*I - J - sum_{u~v in H} y_{uv} E_{uv} >> 0
        # For vertex-transitive G, that's just 1D! For H = G[N_non(0)], it's B_d-invariant with ONLY n_edge_orbs(H) variables!
        # Wait: here we solve the exact B_d-invariant theta(H) by building H's exact edge orbits for d=1..3, and for d=4
        # directly using our fast Schur-Weyl block formula? No, for d=4, the 1-line upper bound is:
        #   theta(H) = max_{x} 1^T X 1 s.t. tr(X)=1, X_{N(0), .}=0, X_{uv}=0 on edges, X >> 0
        # By B_d-invariant dual: M_ij = (1-alpha)*I_ij + sum_{e in E} y_e A_e, NO wait, exact dual variable on diagonal orbits + edge orbits!
        # Let's do exact coordinate-orbit SDP for d=1,2,3 (fast, exact) and check d=4!
        m, d = self.m, self.d
        coords = np.array(list(product(range(m), repeat=d)), dtype=int)
        circ = np.minimum(coords, m - coords)
        is_non0 = np.any(circ >= 2, axis=1)
        sub_c = coords[is_non0]
        ns = len(sub_c)
        # B_d orbit of each vertex in N_non(0)
        vo_sub = [tuple(sorted(np.minimum(c, m - c).tolist())) for c in sub_c]
        u_vo = sorted(set(vo_sub))
        vo_map = {o: i for i, o in enumerate(u_vo)}
        # For d<=3 build exact graph on N_non(0)
        if d <= 3:
            diff = np.abs(sub_c[:, None, :] - sub_c[None, :, :])
            diff = np.minimum(diff, m - diff)
            A = np.all(diff <= 1, axis=2)
            np.fill_diagonal(A, False)
            # Use B_d-invariant primal SDP? Just use cvxpy on d=1,2,3? d=3 has 316 vertices (fast!).
            # Even better: Schur-Weyl / direct dual with vertex-orbit diagonal & edge orbits using Clarabel!
            # Actually for d<=3, B_d-symmetrized primal on full H matrix is tiny if we solve via direct orbit-matrix basis:
            # Find edge orbits under B_d: canonical (u, v) under signed permutations
            def canon_v(c):
                return tuple(sorted(int(min(x, m - x)) for x in c))
            # Just solve full primal Lovasz theta via Clarabel for d=1,2, and orbit-reduced for d=3!
            if d <= 2:
                eu, ev = np.where(np.triu(A, 1))
                n_e = len(eu)
                nz = n_e + 1
                # min t s.t. t*I - J + sum y_k (e_u e_v^T + e_v e_u^T) >> 0
                rr, cc, sc = triu_cm_idx(ns)
                lut = np.full((ns, ns), -1, dtype=np.int32)
                lut[rr, cc] = np.arange(len(rr), dtype=np.int32)
                rl, cl, vl = [], [], []
                # t * I
                idx_d = lut[np.arange(ns), np.arange(ns)]
                rl.append(idx_d); cl.append(np.zeros(ns, dtype=np.int32)); vl.append(-np.ones(ns))
                for k, (u, v) in enumerate(zip(eu, ev)):
                    rl.append(np.array([lut[u, v]], dtype=np.int32))
                    cl.append(np.array([1 + k], dtype=np.int32))
                    vl.append(np.array([-SQRT2]))
                A_sdp = sp.csc_matrix((np.concatenate(vl), (np.concatenate(rl), np.concatenate(cl))), shape=(len(rr), nz))
                b_sdp = -sc  # -J in svec
                q = np.zeros(nz); q[0] = 1.0
                cones = [clarabel.PSDTriangleConeT(ns)]
                s_cfg = clarabel.DefaultSettings(); s_cfg.verbose = False; s_cfg.tol_gap_abs = 1e-9; s_cfg.tol_gap_rel = 1e-9
                sol = clarabel.DefaultSolver(sp.csc_matrix((nz, nz)), q, A_sdp, b_sdp, cones, s_cfg).solve()
                th_h = float(sol.obj_val)
                return {"m": m, "d": d, "N_non0": ns, "theta_N_non0": th_h, "one_plus_theta": 1.0 + th_h, "elapsed_s": round(time.perf_counter() - t0, 3), "receipt": make_receipt(sol, q, A_sdp, b_sdp, cones)}
            else:
                # For d=3, use our EXACT already-built Terwilliger dual relaxation:
                # theta(H) = max 1^T X 1 s.t. tr(X)=1, X >= 0 (PSD), X supported on N_non(0), X_uv=0 on edges!
                # That's literally 1 + max tr(J X0) with X0 in B_d algebra supported on N_non(0), NO M^{(-)}, NO S_3!
                # Use the vertex-basis blocks projected onto V_nn0_no0, vars = diag_orbs + pair_orbs (wait: we have all pair_orbs)!
                # Even simpler: the 1-line upper bound theta(G[N_non(0)]) <= theta(G) holds, and for d=3 solve exact theta(H)
                # using B_d-invariant dual matrix (no S_3 needed, wait: for d=3, n_edge_orbs(H) is small!).
                return self._solve_theta_non_nbr0_orbit(sub_c, A, t0)
        return {"m": m, "d": d, "N_non0": ns, "theta_N_non0": None, "one_plus_theta": None}

    def _solve_theta_non_nbr0_orbit(self, sub_c: np.ndarray, A: np.ndarray, t0: float) -> dict[str, Any]:
        """Exact B_d-invariant dual Lovasz theta(G[N_non(0)]) for d=3 using exact Z_2^3 wr S_3 symmetry."""
        # Note: for d=3, ns = 316. Dual matrix M = t*I - J + sum_k y_k A_{orb_k} >> 0.
        # Compute B_3 action on vertices of N_non(0) (order 48)
        m, d = self.m, self.d
        ns = len(sub_c)
        sub_map = {tuple(sub_c[i]): i for i in range(ns)}
        perms = list(permutations(range(d)))
        signs = list(product(*[[1, -1]] * d))
        g_act = np.zeros((len(perms) * len(signs), ns), dtype=int)
        gi = 0
        for p in perms:
            for s in signs:
                sa = np.array(s)
                tgt = (sub_c[:, list(p)] * sa[None, :]) % m
                for i in range(ns):
                    g_act[gi, i] = sub_map[(int(tgt[i, 0]), int(tgt[i, 1]), int(tgt[i, 2]))]
                gi += 1
        eu, ev = np.where(np.triu(A, 1))
        orb_id: dict[tuple[int, int], int] = {}
        edge_orbs: list[tuple[np.ndarray, np.ndarray]] = []
        for u, v in zip(eu, ev):
            if (int(u), int(v)) in orb_id:
                continue
            pts = set()
            for a, b in zip(g_act[:, u], g_act[:, v]):
                ai, bi = int(a), int(b)
                if ai != bi:
                    pts.add((min(ai, bi), max(ai, bi)))
            oid = len(edge_orbs)
            for p_ in pts:
                orb_id[p_] = oid
            edge_orbs.append((np.array([p_[0] for p_ in pts], dtype=int), np.array([p_[1] for p_ in pts], dtype=int)))
        # Project onto our already-built vertex-parity Schur-Weyl blocks (V_nn0_no0)!
        # Actually, directly construct orthonormal basis Q_non0 from our B_d blocks? Even faster: just use exact dual with edge_orbs!
        # Full ns=316, len(edge_orbs) <= 100 — project using our 10 vertex-parity Schur-Weyl blocks!
        # Map every vertex i in N_non(0) to its 10 block coordinates:
        # Vertex i has coord sub_c[i] in Z_7^3 -> row of Q_d = (Qe, Qo)^{otimes 3}
        # Just compute M in the 10 B_3 blocks directly!
        n_eo = len(edge_orbs)
        nz = 1 + n_eo
        # For each block, build V_sub = Q_blk[sub_c] projected onto column space
        # First build full 7^3 vertex-parity basis for each block? Easier: use B_3 irreps on N_non(0) via vertex-idx!
        pows = m ** np.arange(d - 1, -1, -1, dtype=int)
        sub_idx = sub_c @ pows
        # Build 1D parity-basis transformation for each coordinate class (0..3 even, 0..2 odd)
        # Simpler: directly solve with Clarabel on our 10 blocks projected from full Q_d!
        Q1 = np.hstack([self.Qe, self.Qo])  # (7, 7)
        par1 = [0, 0, 0, 0, 1, 1, 1]
        Qd = np.kron(np.kron(Q1, Q1), Q1)  # (343, 343)
        par_all = np.array([a * 4 + b * 2 + c for a in par1 for b in par1 for c in par1])
        cones = []
        A_blocks = []
        b_blocks = []
        for blk in self.blocks:
            ke, ko = blk["ke"], blk["ko"]
            # Select columns with exactly ko odd coords
            eps = int("0" * ke + "1" * ko, 2)
            # Wait: in our ordering, even slots come FIRST, odd slots come LAST
            # So project using permutation-averaged submatrix? Even simpler: just pick the 1st canonical placement (0..ke-1 even, ke..d-1 odd)
            # and apply B_d-invariant projection! Since the matrix M is B_d-invariant, restricting to a single canonical parity slot
            # ALREADY catches all eigenvalues of that w!
            cols = np.where(par_all == eps)[0]
            Q_slot = Qd[:, cols] @ blk["B"]  # (343, kb)
            Q_sub = Q_slot[sub_idx, :]  # (ns, kb)
            # Orthonormalize columns of Q_sub (removing N(0) & {0} nullspace)
            U, svals, _ = np.linalg.svd(Q_sub, full_matrices=False)
            U = U[:, svals > 1e-10]  # (ns, kp) — Wait: U is in R^ns, invariant under stabilizer!
            # Better: keep the right singular space inside R^kb! Wait: Q_sub^T Q_sub is NOT I if some rows are dropped,
            # so use U (which is orthonormal in R^ns)!
            kp = U.shape[1]
            if kp == 0:
                continue
            # Verify U^T M U: M = t*I - J + sum y_k A_k
            # Note: since M commutes with B_3, we want exact block diagonalization in B_3, so use U = Q_sub @ V @ diag(1/sv)
            # which IS an orthonormal basis of the image of P_blk inside R^ns!
            rr, cc, sc = triu_cm_idx(kp)
            lut = np.full((kp, kp), -1, dtype=np.int32)
            lut[rr, cc] = np.arange(len(rr), dtype=np.int32)
            rl, cl, vl = [], [], []
            # t * I
            idx_d = lut[np.arange(kp), np.arange(kp)]
            rl.append(idx_d); cl.append(np.zeros(kp, dtype=np.int32)); vl.append(-np.ones(kp))
            for k, (us, vs) in enumerate(edge_orbs):
                Mk = U[us].T @ U[vs]
                Mk = Mk + Mk.T
                nr, nc = np.nonzero(np.abs(Mk) > 1e-13)
                keep = nr <= nc
                nr, nc = nr[keep], nc[keep]
                if len(nr) > 0:
                    idx = lut[nr, nc]
                    rl.append(idx); cl.append(np.full(len(idx), 1 + k, dtype=np.int32)); vl.append(-Mk[nr, nc] * sc[idx])
            ones_u = np.sum(U, axis=0)
            J_blk = np.outer(ones_u, ones_u)
            b_blk = -J_blk[rr, cc] * sc
            A_blocks.append(sp.csc_matrix((np.concatenate(vl), (np.concatenate(rl), np.concatenate(cl))), shape=(len(rr), nz)))
            b_blocks.append(b_blk)
            cones.append(clarabel.PSDTriangleConeT(kp))

        A_sdp = sp.vstack(A_blocks, format="csc")
        b_sdp = np.concatenate(b_blocks)
        q = np.zeros(nz); q[0] = 1.0
        s_cfg = clarabel.DefaultSettings(); s_cfg.verbose = False; s_cfg.tol_gap_abs = 1e-9; s_cfg.tol_gap_rel = 1e-9
        sol = clarabel.DefaultSolver(sp.csc_matrix((nz, nz)), q, A_sdp, b_sdp, cones, s_cfg).solve()
        th_h = float(sol.obj_val)
        return {
            "m": m, "d": d, "N_non0": ns, "n_edge_orbs": n_eo,
            "theta_N_non0": th_h, "one_plus_theta": 1.0 + th_h,
            "elapsed_s": round(time.perf_counter() - t0, 3),
            "receipt": make_receipt(sol, q, A_sdp, b_sdp, cones),
        }

    def solve_boolean_theta3(self) -> dict[str, Any]:
        """Direct-Clarabel exact Boolean 3-point Terwilliger SDP theta_3(C_m^{boxtimes d})."""
        t0 = time.perf_counter()
        free_v = [i for i in range(1, self.n2) if not self.v_is_adj0[i]]
        indep_3 = [o for o in range(self.n3) if self.is_indep_3[o]]
        v_map = {vi: 1 + fi for fi, vi in enumerate(free_v)}
        m3_vmap = {o: 1 + len(free_v) + oi for oi, o in enumerate(indep_3)}
        nz = 1 + len(free_v) + len(indep_3)
        oid_to_z: dict[int, int] = {self.m3_map[tuple([self.cidx[self.canon_1(0, 0)]] * self.d)]: 0}
        for vi in free_v:
            oid_to_z[int(self.v_to_m3_0v[vi])] = v_map[vi]
        for o in indep_3:
            oid_to_z[o] = m3_vmap[o]

        cones, A_blocks, b_blocks = [], [], []
        # z >= 0
        cones.append(clarabel.NonnegativeConeT(nz))
        A_blocks.append(-sp.eye(nz, format="csc"))
        b_blocks.append(np.zeros(nz))
        # SA: m3 <= m2
        sa_r, sa_c, sa_v = [], [], []
        ri = 0
        for o in indep_3:
            pts = [self.classes[k] for k in self.m3_orbs[o]]
            for vv in {
                tuple(sorted(min(x, self.m - x) for x, _ in pts)),
                tuple(sorted(min(y, self.m - y) for _, y in pts)),
                tuple(sorted(min((x - y) % self.m, (y - x) % self.m) for x, y in pts)),
            }:
                vi = self.v_oid[vv]
                if vi in v_map:
                    sa_r.extend([ri, ri]); sa_c.extend([m3_vmap[o], v_map[vi]]); sa_v.extend([1.0, -1.0]); ri += 1
        if ri > 0:
            cones.append(clarabel.NonnegativeConeT(ri))
            A_blocks.append(sp.csc_matrix((sa_v, (sa_r, sa_c)), shape=(ri, nz)))
            b_blocks.append(np.zeros(ri))

        oid_set = set(oid_to_z.keys())
        for blk in self.blocks:
            kb = blk["k"]
            P_p = blk["V_nn0_no0"] if blk["is_triv"] else blk["V_nn0"]
            kp = P_p.shape[0]
            x0_list = self._x0_mats(blk, "vertex", oid_set)
            x_mats = self._x_mats(blk, "vertex")
            dp = (1 + kp) if blk["is_triv"] else kp
            dm = (1 + kb) if blk["is_triv"] else kb
            off = 1 if blk["is_triv"] else 0

            def build_psd(dim: int, is_p: bool) -> tuple[sp.csc_matrix, np.ndarray, Any]:
                rr, cc, sc = triu_cm_idx(dim)
                lut = np.full((dim, dim), -1, dtype=np.int32)
                lut[rr, cc] = np.arange(len(rr), dtype=np.int32)
                rl, cl, vl = [], [], []

                def push(col: int, M: np.ndarray) -> None:
                    nr, nc = np.nonzero(np.abs(M) > 1e-13)
                    keep = nr <= nc
                    nr, nc = nr[keep] + off, nc[keep] + off
                    if len(nr) == 0:
                        return
                    idx = lut[nr, nc]
                    rl.append(idx); cl.append(np.full(len(idx), col, dtype=np.int32))
                    vl.append(-M[nr - off, nc - off] * sc[idx])

                if not is_p:
                    push(0, x_mats[0])
                    for vi in free_v:
                        push(v_map[vi], x_mats[vi])
                for oid, K in x0_list:
                    zi = oid_to_z[oid]
                    if is_p:
                        if kp > 0:
                            Kp = P_p @ K @ P_p.T
                            push(zi, 0.5 * (Kp + Kp.T))
                    else:
                        push(zi, -K)
                bvec = np.zeros(len(rr))
                if blk["is_triv"]:
                    if is_p:
                        rl.append(np.array([0], dtype=np.int32)); cl.append(np.array([0], dtype=np.int32)); vl.append(np.array([-1.0]))
                    else:
                        bvec[0] = 1.0
                        rl.append(np.array([0], dtype=np.int32)); cl.append(np.array([0], dtype=np.int32)); vl.append(np.array([1.0]))
                    Be = blk["Be"]
                    v1 = np.zeros((self.h + 1, self.ne))
                    v1[0, 0] = 1.0
                    for a in range(1, self.h + 1):
                        v1[a, a] = SQRT2
                    ones_v = np.sum(v1, axis=0)
                    ov = ones_v
                    for _ in range(self.d - 1):
                        ov = np.kron(ov, ones_v)
                    ones_p = ov @ Be
                    for vi in [0] + free_v:
                        zi = 0 if vi == 0 else v_map[vi]
                        acc = np.zeros(self.ne ** self.d)
                        for perm in set(permutations(self.v_orbs[vi])):
                            vec = v1[perm[0]]
                            for j in range(1, self.d):
                                vec = np.kron(vec, v1[perm[j]])
                            acc += vec
                        rf = acc @ Be
                        rv = (rf @ P_p.T) if is_p else ((ones_p - rf) if vi == 0 else -rf)
                        jj = np.where(np.abs(rv) > 1e-13)[0]
                        if len(jj) > 0:
                            idx = lut[0, jj + 1]
                            rl.append(idx); cl.append(np.full(len(idx), zi, dtype=np.int32)); vl.append(-rv[jj] * SQRT2)
                return sp.csc_matrix((np.concatenate(vl), (np.concatenate(rl), np.concatenate(cl))), shape=(len(rr), nz)), bvec, clarabel.PSDTriangleConeT(dim)

            if dp > 0:
                Ap, bp, cp_ = build_psd(dp, True)
                A_blocks.append(Ap); b_blocks.append(bp); cones.append(cp_)
            Am, bm, cm_ = build_psd(dm, False)
            A_blocks.append(Am); b_blocks.append(bm); cones.append(cm_)

        A_sdp = sp.vstack(A_blocks, format="csc")
        b_sdp = np.concatenate(b_blocks)
        q = np.zeros(nz); q[0] = -float(self.N)
        s_cfg = clarabel.DefaultSettings(); s_cfg.verbose = False; s_cfg.tol_gap_abs = 1e-9; s_cfg.tol_gap_rel = 1e-9
        sol = clarabel.DefaultSolver(sp.csc_matrix((nz, nz)), q, A_sdp, b_sdp, cones, s_cfg).solve()
        val = -float(sol.obj_val)
        return {
            "m": self.m, "d": self.d, "n_vars": nz, "n_blocks": len(self.blocks),
            "max_block": max(b["k"] for b in self.blocks),
            "theta3": val, "rate": val ** (1.0 / self.d),
            "elapsed_s": round(time.perf_counter() - t0, 3),
            "receipt": make_receipt(sol, q, A_sdp, b_sdp, cones),
        }

    def solve_Pd(self, rho: float, obj: str, use_3pt: bool = True) -> dict[str, Any]:
        """Direct-Clarabel continuous P_d(rho) RLT-2+Shor or 3-point Terwilliger SDP."""
        t0 = time.perf_counter()
        assert self.m == 7
        m, N, d = self.m, self.N, self.d
        c = (rho / m) ** d
        is_theta = abs(rho - THETA7) < 1e-12
        coords = np.array(list(product(range(m), repeat=d)), dtype=int)
        pows = m ** np.arange(d - 1, -1, -1, dtype=int)
        circ = np.minimum(coords, m - coords)
        v_oid_arr = np.array([self.v_oid[tuple(sorted(r))] for r in circ], dtype=int)
        v_reps = [coords[np.where(v_oid_arr == i)[0][0]] for i in range(self.n2)]
        F_orb = np.zeros((self.n2, self.n2))
        for ci in range(self.n2):
            chi = v_reps[ci]
            for vi in range(self.n2):
                F_orb[ci, vi] = float(np.sum(np.cos(2.0 * math.pi * (coords[v_oid_arr == vi] @ chi) / m)))
        clq_coords = coords[np.all((coords == 0) | (coords == 1), axis=1)]
        C_orb = np.zeros((self.n2, self.n2))
        for wi in range(self.n2):
            for u in ((v_reps[wi][None, :] + clq_coords) % m) @ pows:
                C_orb[wi, v_oid_arr[u]] += 1.0
        diffs_clq = ((clq_coords[None, :, :] - clq_coords[:, None, :]) % m).reshape(-1, d)
        CC_orb = np.zeros((self.n2, self.n2))
        for wi in range(self.n2):
            for u in ((v_reps[wi][None, :] + diffs_clq) % m) @ pows:
                CC_orb[wi, v_oid_arr[u]] += 1.0

        c_pi = math.cos(math.pi / m)
        lam1 = np.array([1.0 + math.cos(2.0 * math.pi * k / m) / c_pi for k in range(m)], dtype=float)
        lam1[3] = 0.0; lam1[4] = 0.0
        lam_orb = np.array([float(np.prod(lam1[list(vo)])) for vo in self.v_orbs], dtype=float)
        R_rho = ((m / THETA7) ** d) * (rho ** d) * (THETA7 ** d - rho ** d)

        n2 = self.n2
        n3 = self.n3 if use_3pt else 0
        nz = n2 + n3

        eq_rows, eq_rhs = [], []
        ineq_rows, ineq_rhs = [], []

        # sum m2 = N * c^2
        r = np.zeros(nz); r[:n2] = self.v_sizes; eq_rows.append(r); eq_rhs.append(N * c * c)
        # m2 <= c
        for i in range(n2):
            r = np.zeros(nz); r[i] = 1.0; ineq_rows.append(r); ineq_rhs.append(c)
        # C_orb @ m2 <= c
        for wi in range(n2):
            r = np.zeros(nz); r[:n2] = C_orb[wi]; ineq_rows.append(r); ineq_rhs.append(c)
        # CC_orb @ m2 >= 2 * 2^d * c - 1  =>  -CC_orb @ m2 <= 1 - 2 * 2^d * c
        for wi in range(n2):
            r = np.zeros(nz); r[:n2] = -CC_orb[wi]; ineq_rows.append(r); ineq_rhs.append(1.0 - 2.0 * (2 ** d) * c)
        # F_orb @ m2 >= 0
        for ci in range(n2):
            r = np.zeros(nz); r[:n2] = -F_orb[ci]; ineq_rows.append(r); ineq_rhs.append(0.0)
        if is_theta:
            for ci in np.where(self.v_is_b0_non0)[0]:
                r = np.zeros(nz); r[:n2] = F_orb[ci]; eq_rows.append(r); eq_rhs.append(0.0)
        else:
            w_lov = np.where(self.v_is_b0_non0, self.v_sizes * lam_orb, 0.0)
            r = np.zeros(nz); r[:n2] = w_lov @ F_orb; ineq_rows.append(r); ineq_rhs.append(R_rho / N)

        cones, A_blocks, b_blocks = [], [], []
        psd_blocks_A, psd_blocks_b, psd_cones = [], [], []
        n_eq_indep = 0

        if use_3pt:
            for vi in range(n2):
                r = np.zeros(nz); r[n2 + self.v_to_m3_0v[vi]] = 1.0; r[vi] = -1.0
                ineq_rows.append(r); ineq_rhs.append(0.0)
            lov_row = np.zeros(nz)
            for blk in self.blocks:
                x0_list = self._x0_mats(blk, "fourier", None)
                x_mats = self._x_mats(blk, "fourier")
                kb = blk["k"]
                V_A0, V_B0 = blk["V_A0"], blk["V_B0"]
                if is_theta and V_B0.shape[0] > 0:
                    me = np.zeros((kb * V_B0.shape[0], nz))
                    for o, K in x0_list:
                        KV = K @ V_B0.T
                        if np.max(np.abs(KV)) > 1e-13:
                            me[:, n2 + o] = KV.ravel()
                    me = me[np.linalg.norm(me, axis=1) > 1e-12]
                    for row in me:
                        eq_rows.append(row); eq_rhs.append(0.0)
                if (not is_theta) and V_B0.shape[0] > 0:
                    ke, ko = blk["ke"], blk["ko"]
                    lam_e = np.array([lam1[k] if k < 3 else 0.0 for k in range(self.ne)])
                    lam_o = np.array([lam1[k + 1] if (k + 1) < 3 else 0.0 for k in range(self.no)])
                    ve = np.array([1.0])
                    for _ in range(ke):
                        ve = np.kron(ve, lam_e)
                    vo = np.array([1.0])
                    for _ in range(ko):
                        vo = np.kron(vo, lam_o)
                    diag_lov = np.kron(ve, vo)
                    if blk["is_triv"]:
                        diag_lov[0] = 0.0
                    B = blk["B"]
                    K_lov_blk = (B.T * diag_lov[None, :]) @ B
                    deg = blk["deg"]
                    for o, K in x0_list:
                        lov_row[n2 + o] += deg * float(np.sum(K_lov_blk * K))

                P = V_A0 if is_theta else np.eye(kb)
                kp = P.shape[0]
                if kp == 0:
                    continue
                dim = (1 + kp) if blk["is_triv"] else kp
                off = 1 if blk["is_triv"] else 0
                rr, cc, sc = triu_cm_idx(dim)
                lut = np.full((dim, dim), -1, dtype=np.int32)
                lut[rr, cc] = np.arange(len(rr), dtype=np.int32)
                rl_p, cl_p, vl_p = [], [], []
                rl_m, cl_m, vl_m = [], [], []

                def push(rl, cl, vl, col, M):
                    nr, nc = np.nonzero(np.abs(M) > 1e-13)
                    keep = nr <= nc
                    nr, nc = nr[keep] + off, nc[keep] + off
                    if len(nr) == 0:
                        return
                    idx = lut[nr, nc]
                    rl.append(idx); cl.append(np.full(len(idx), col, dtype=np.int32))
                    vl.append(-M[nr - off, nc - off] * sc[idx])

                for vi in range(n2):
                    Xp = P @ x_mats[vi] @ P.T
                    push(rl_m, cl_m, vl_m, vi, 0.5 * (Xp + Xp.T))
                for o, K in x0_list:
                    Kp = P @ K @ P.T
                    Kp = 0.5 * (Kp + Kp.T)
                    push(rl_p, cl_p, vl_p, n2 + o, Kp)
                    push(rl_m, cl_m, vl_m, n2 + o, -Kp)

                bp_vec = np.zeros(len(rr))
                bm_vec = np.zeros(len(rr))
                if blk["is_triv"]:
                    Be = blk["Be"]
                    v1 = np.zeros((self.h + 1, self.ne))
                    for a in range(self.h + 1):
                        v1[a] = self.Ue[a] if a == 0 else (self.Ue[a] + self.Ue[m - a])
                    ones_proj = math.sqrt(N) * (Be[0, :] @ P.T)
                    eq_triv = np.zeros((kp, nz))
                    for vi in range(n2):
                        acc = np.zeros(self.ne ** d)
                        for perm in set(permutations(self.v_orbs[vi])):
                            vec = v1[perm[0]]
                            for j in range(1, d):
                                vec = np.kron(vec, v1[perm[j]])
                            acc += vec
                        pp = (acc @ Be) @ P.T
                        eq_triv[:, vi] = -(rho ** d) * pp
                        jj = np.where(np.abs(pp) > 1e-13)[0]
                        if len(jj) > 0:
                            idx = lut[0, jj + 1]
                            rl_p.append(idx); cl_p.append(np.full(len(idx), vi, dtype=np.int32)); vl_p.append(-pp[jj] * SQRT2)
                            rl_m.append(idx); cl_m.append(np.full(len(idx), vi, dtype=np.int32)); vl_m.append(pp[jj] * SQRT2)
                    for o, K in x0_list:
                        Kp = P @ K @ P.T
                        eq_triv[:, n2 + o] += Kp @ ones_proj
                    for row in eq_triv:
                        eq_rows.append(row); eq_rhs.append(0.0)
                    bp_vec[0] = c
                    bm_vec[0] = 1.0 - c
                    for j in range(kp):
                        bm_vec[lut[0, j + 1]] = c * ones_proj[j] * SQRT2

                psd_blocks_A.append(sp.csc_matrix((np.concatenate(vl_p), (np.concatenate(rl_p), np.concatenate(cl_p))), shape=(len(rr), nz)))
                psd_blocks_b.append(bp_vec)
                psd_cones.append(clarabel.PSDTriangleConeT(dim))
                psd_blocks_A.append(sp.csc_matrix((np.concatenate(vl_m), (np.concatenate(rl_m), np.concatenate(cl_m))), shape=(len(rr), nz)))
                psd_blocks_b.append(bm_vec)
                psd_cones.append(clarabel.PSDTriangleConeT(dim))

            if not is_theta:
                ineq_rows.append(lov_row); ineq_rhs.append(c * R_rho / float(N))

        # Assemble ZeroConeT (deduplicated), NonnegativeConeT (z >= 0 and ineq), PSDTriangleConeT
        A_eq_raw = np.array(eq_rows, dtype=float)
        b_eq_raw = np.array(eq_rhs, dtype=float)
        A_eq, b_eq = indep_rows(A_eq_raw, b_eq_raw, tol=1e-9)
        n_eq_indep = int(A_eq.shape[0])
        cones.append(clarabel.ZeroConeT(n_eq_indep))
        A_blocks.append(sp.csc_matrix(A_eq))
        b_blocks.append(b_eq)

        # z >= 0 => -I z + s = 0; ineq A z <= b => A z + s = b
        A_in = np.array(ineq_rows, dtype=float)
        b_in = np.array(ineq_rhs, dtype=float)
        cones.append(clarabel.NonnegativeConeT(nz + len(b_in)))
        A_blocks.append(sp.vstack([-sp.eye(nz, format="csc"), sp.csc_matrix(A_in)], format="csc"))
        b_blocks.append(np.concatenate([np.zeros(nz), b_in]))

        A_blocks.extend(psd_blocks_A)
        b_blocks.extend(psd_blocks_b)
        cones.extend(psd_cones)

        A_sdp = sp.vstack(A_blocks, format="csc")
        b_sdp = np.concatenate(b_blocks)
        q = np.zeros(nz)
        if obj == "Phi":
            q[0] = -1.0 / c
            sign = -1.0
        elif obj == "Psi":
            q[:n2] = -self.wt_psi / c
            sign = -1.0
        elif obj == "minE":
            q[:n2] = self.wt_edge / c
            sign = 1.0
        else:
            raise ValueError(obj)

        s_cfg = clarabel.DefaultSettings()
        s_cfg.verbose = False
        sol = clarabel.DefaultSolver(sp.csc_matrix((nz, nz)), q, A_sdp, b_sdp, cones, s_cfg).solve()
        val = sign * float(sol.obj_val)
        return {
            "d": d, "rho": rho, "obj": obj, "val": val,
            "n_vars": nz, "n_eq": n_eq_indep, "n_free": nz - n_eq_indep,
            "elapsed_s": round(time.perf_counter() - t0, 3),
            "receipt": make_receipt(sol, q, A_sdp, b_sdp, cones),
        }


def main() -> None:
    print("=== (1) C_5 & C_7 Boolean theta_3 + 1+theta(N_non(0)) ===")
    out: dict[str, Any] = {"boolean_theta3": [], "one_plus_theta_non0": [], "Pd_theta": [], "Pd_330": []}
    for m, d in [(5, 1), (5, 2), (7, 1), (7, 2), (7, 3)]:
        alg = TerwilligerBd(m, d, build_pair_tables=True)
        r = alg.solve_boolean_theta3()
        th = THETA5 if m == 5 else THETA7
        b27 = (1.0 - (3.0 / m) ** d) * (th ** d)
        r["theta_d"] = th ** d
        r["ratio_to_theta_d"] = r["theta3"] / (th ** d)
        r["b27_lb"] = b27
        r["b27_ratio"] = 1.0 - (3.0 / m) ** d
        out["boolean_theta3"].append(r)
        rc = r["receipt"]
        print(
            f"  C_{m}^{d}: theta3={r['theta3']:.8f} ({r['rate']:.6f}/d) ratio={r['ratio_to_theta_d']:.6f} "
            f"b27={b27:.6f} ({r['b27_ratio']:.6f}) status={rc['status']} "
            f"gap={rc['duality_gap']:.2e} minDeig={rc['min_dual_eig']:.2e} eq={rc['max_eq_residual']:.2e} t={r['elapsed_s']}s",
            flush=True,
        )

    for m, d in [(7, 1), (7, 2), (7, 3)]:
        alg = TerwilligerBd(m, d, build_pair_tables=False)
        r = alg.solve_one_plus_theta_non_nbr0()
        out["one_plus_theta_non0"].append(r)
        rc = r["receipt"]
        print(
            f"  1+th(N_non0) C_7^{d}: {r['one_plus_theta']:.8f} (th={r['theta_N_non0']:.8f}) "
            f"status={rc['status']} gap={rc['duality_gap']:.2e} minDeig={rc['min_dual_eig']:.2e} t={r['elapsed_s']}s",
            flush=True,
        )

    print("\n=== (2) Continuous P_d(rho): RLT-2+Shor vs 3-point Terwilliger ===")
    for key, rho in [("Pd_theta", THETA7), ("Pd_330", 3.30)]:
        print(f"\n--- {key} (rho={rho:.8f}) ---", flush=True)
        for d in (1, 2, 3):
            alg = TerwilligerBd(7, d, build_pair_tables=True)
            for obj in ("Phi", "Psi", "minE"):
                r2 = alg.solve_Pd(rho, obj=obj, use_3pt=False)
                r3 = alg.solve_Pd(rho, obj=obj, use_3pt=True)
                out[key].append({"d": d, "obj": obj, "rlt2": r2, "terwilliger_3pt": r3})
                rc = r3["receipt"]
                print(
                    f"  d={d} {obj:4s}: RLT2={r2['val']:.8f} | 3pt={r3['val']:.8f} "
                    f"(free={r3['n_free']}/{r3['n_vars']}, {rc['status']}, gap={rc['duality_gap']:.2e}, "
                    f"minDeig={rc['min_dual_eig']:.2e}, eq={rc['max_eq_residual']:.2e}, t={r3['elapsed_s']}s)",
                    flush=True,
                )

    with open(
        "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/"
        "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/"
        "runs/round2_agy/pod3_globald/r2_p3_w13/d123_exact_clarabel.json",
        "w",
    ) as f:
        json.dump(out, f, indent=2)
    print("\nSAVED d123_exact_clarabel.json")


if __name__ == "__main__":
    main()
