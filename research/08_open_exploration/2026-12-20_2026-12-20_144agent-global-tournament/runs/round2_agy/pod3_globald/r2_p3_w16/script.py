#!/usr/bin/env python3
"""r2_p3_w16 — d=4 exact non-edge/edge-zero sensitivity & CLARABEL numerical-stability audit.

Self-contained audit of the H_0 = B_d = ({+-1}^d rtimes S_d)-reduced Schur-Weyl
3-point Terwilliger/Lasserre-2 SDP (L1 = E[x_0 x x^T] >= 0,
L0 = E[(1-x_0) [1,x][1,x]^T] >= 0) on C_5^{boxtimes d} and C_7^{boxtimes d}:

  Tier 1 — Exact algebraic self-checks & calibration (d=1..4)
    * Schur-Weyl Young-basis orthogonality, Frobenius & eigenvalue preservation
    * Directed independent-pair orbit count verification
    * Real d=4 M=108 independent-set witness check across all 19 L1 + 19 L0 blocks
    * Bucket-27 reproduction: C_5^1=2, C_5^2=5, C_7^1=3, C_7^2=10.259283, C_7^3=35.127306

  Tier 2 — d=2 & d=3 full Terwilliger SDP: CLARABEL vs SCS scaling, equilibration,
           disparity, infeasible fixed-c, non-edge IE ablation, and edge-zero sensitivity
    * Equilibration ON vs OFF (default Ruiz min_scale=1e-4, max_scale=1e4 clamp)
    * Variable rescaling (unscaled, orbit_var_scale, col_equil, col+row_equil_lin)
    * Block scale disparity s in {1e-6, 1e-4, 1e-3, 1, 1e3} on L1 (p6_w03 stress test)
    * Provably infeasible fixed-c stress tests (c = (opt + delta)/N) comparing
      CLARABEL (equil ON/OFF) vs SCS (eps=1e-8, 1e-10)
    * Non-edge IE constraint ablation (full, no_ie3, no_ie2, no_ie1, no_ie, no_L0)
    * Edge-zero sensitivity (X_adj <= eps) on free theta_3(C_7^3), P_3(vartheta), P_3(3.30)

  Tier 3 — d=4 exact Terwilliger conditioning, M=108 38-block margins,
           d=4 RLT-2+Shor/PSD edge-zero & CLARABEL scale-disparity audit,
           and full 19-block d=4 SCS(CPU_INDIRECT) col-equilibrated vs unscaled cross-check.

Note: Fixed-level Terwilliger SDP is Bucket 27 (asymptotically locked to vartheta(C_7)
as d -> inf). This script is a solver-soundness & numerical-stability audit, NOT a
Theta(C_7) upper-bound candidate.
"""
from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path
from typing import Any

import clarabel
import numpy as np
import scipy.sparse as sp
import scs

SCRIPT_PATH = Path(__file__).resolve()
REPO_ROOT = SCRIPT_PATH.parents[7]
OUT_PATH = SCRIPT_PATH.parent / "output.json"
WITNESS_D4_108_PATH = (
    REPO_ROOT
    / "research"
    / "02_discovery_stages"
    / "stage22"
    / "cycle1"
    / "witness_REPAIRED_d4_108_from107_108v.json"
)
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
SQRT2 = math.sqrt(2.0)


# ---------------------------------------------------------------------------
# 1. Exact Schur-Weyl Young basis for B_d = ({+-1}^d rtimes S_d) on Z_n^d
# ---------------------------------------------------------------------------

def _partitions(n: int) -> list[tuple[int, ...]]:
    def rec(rem: int, maxp: int):
        if rem == 0:
            yield ()
            return
        for p in range(min(rem, maxp), 0, -1):
            for rest in rec(rem - p, p):
                yield (p,) + rest
    return list(rec(n, n))


def _hook_dim_sn(lam: tuple[int, ...]) -> int:
    n = sum(lam)
    if n == 0:
        return 1
    prod = 1
    for i, rl in enumerate(lam):
        for j in range(rl):
            prod *= (rl - j - 1) + sum(1 for r in lam[i + 1:] if r > j) + 1
    return math.factorial(n) // prod


def _perm_cols(r: int, m: int, p: tuple[int, ...]) -> np.ndarray:
    dim = r ** m
    inv = [0] * m
    for i, pi in enumerate(p):
        inv[pi] = i
    rows = np.arange(dim, dtype=np.int64)
    digits = np.zeros((dim, m), dtype=np.int64)
    tmp = rows.copy()
    for pos in range(m - 1, -1, -1):
        digits[:, pos] = tmp % r
        tmp //= r
    nd = digits[:, inv]
    cols = np.zeros(dim, dtype=np.int64)
    for pos in range(m):
        cols = cols * r + nd[:, pos]
    return cols


def young_basis(r: int, m: int) -> dict[tuple[int, ...], np.ndarray]:
    if m == 0:
        return {(): np.ones((1, 1), dtype=np.float64)}
    dim = r ** m
    pcols = {p: _perm_cols(r, m, p) for p in itertools.permutations(range(m))}
    res: dict[tuple[int, ...], np.ndarray] = {}
    for lam in _partitions(m):
        if len(lam) > r:
            continue
        rows_t: list[list[int]] = []
        cur = 0
        for rl in lam:
            rows_t.append(list(range(cur, cur + rl)))
            cur += rl
        cols_t = [[rows_t[i][j] for i in range(len(lam)) if j < lam[i]] for j in range(lam[0])]

        def sgn(dm: dict[int, int]) -> float:
            arr = [dm[x] for x in sorted(dm)]
            inv = sum(
                1
                for i in range(len(arr))
                for j in range(i + 1, len(arr))
                if arr[i] > arr[j]
            )
            return -1.0 if (inv % 2) else 1.0

        A = np.zeros((dim, dim), dtype=np.float64)
        for rp in itertools.product(*(itertools.permutations(rw) for rw in rows_t)):
            p = list(range(m))
            for rw, rpw in zip(rows_t, rp):
                for a, b in zip(rw, rpw):
                    p[a] = b
            A[np.arange(dim), pcols[tuple(p)]] += 1.0

        B = np.zeros((dim, dim), dtype=np.float64)
        for cp_ in itertools.product(*(itertools.permutations(cw) for cw in cols_t)):
            p = list(range(m))
            sg = 1.0
            for cw, cpw in zip(cols_t, cp_):
                sg *= sgn(dict(zip(cw, cpw)))
                for a, b in zip(cw, cpw):
                    p[a] = b
            B[np.arange(dim), pcols[tuple(p)]] += sg

        U, sv, _ = np.linalg.svd(A @ B, full_matrices=False)
        res[lam] = U[:, sv > 1e-9 * sv[0]]
    return res


def build_eo_matrices(mod_n: int) -> tuple[np.ndarray, np.ndarray]:
    rE = (mod_n + 1) // 2
    rO = (mod_n - 1) // 2
    QE = np.zeros((mod_n, rE), dtype=np.float64)
    QO = np.zeros((mod_n, rO), dtype=np.float64)
    QE[0, 0] = 1.0
    s2 = 1.0 / SQRT2
    for a in range(1, rE):
        QE[a, a] = s2
        QE[mod_n - a, a] = s2
        QO[a, a - 1] = s2
        QO[mod_n - a, a - 1] = -s2
    return QE, QO


def pack_tri_clarabel(B: np.ndarray) -> np.ndarray:
    """Clarabel PSDTriangleConeT uses column-major upper triangle = tril row-major."""
    n = B.shape[0]
    r, c = np.tril_indices(n)
    v = B[r, c].copy()
    v[r != c] *= SQRT2
    return v


def unpack_tri_clarabel(v: np.ndarray, n: int) -> np.ndarray:
    B = np.zeros((n, n), dtype=np.float64)
    r, c = np.tril_indices(n)
    vals = v.copy()
    vals[r != c] /= SQRT2
    B[r, c] = vals
    B[c, r] = vals
    return B


def eig_audit_matrix(M: np.ndarray) -> dict[str, float]:
    n = M.shape[0]
    sym_err = float(np.max(np.abs(M - M.T)))
    Ms = 0.5 * (M + M.T)
    eigs = np.linalg.eigvalsh(Ms)
    mn = float(eigs[0])
    mx = float(eigs[-1])
    op = max(abs(mn), abs(mx))
    rel_viol = float(max(0.0, -mn) / max(op, 1e-30))
    eps_floor = float(n * np.finfo(np.float64).eps * max(op, 1.0))
    return {
        "dim": int(n),
        "min_eig": mn,
        "max_eig": mx,
        "op_norm": op,
        "rel_viol": rel_viol,
        "sym_err": sym_err,
        "eig_floor": eps_floor,
    }


def matrix_norm_profile(A: sp.csc_matrix) -> dict[str, float]:
    col_norms = np.sqrt(np.asarray(A.multiply(A).sum(axis=0)).ravel())
    row_norms = np.sqrt(np.asarray(A.multiply(A).sum(axis=1)).ravel())
    cn_pos = col_norms[col_norms > 0]
    rn_pos = row_norms[row_norms > 0]
    return {
        "rows": int(A.shape[0]),
        "cols": int(A.shape[1]),
        "nnz": int(A.nnz),
        "col_min": float(cn_pos.min()) if cn_pos.size else 0.0,
        "col_max": float(cn_pos.max()) if cn_pos.size else 0.0,
        "col_ratio": float(cn_pos.max() / max(cn_pos.min(), 1e-30)) if cn_pos.size else 0.0,
        "row_min": float(rn_pos.min()) if rn_pos.size else 0.0,
        "row_max": float(rn_pos.max()) if rn_pos.size else 0.0,
        "row_ratio": float(rn_pos.max() / max(rn_pos.min(), 1e-30)) if rn_pos.size else 0.0,
    }


def verify_schur_weyl_algebra() -> dict[str, Any]:
    rng = np.random.default_rng(20261221)
    checks = []
    for r, m in ((4, 2), (3, 2), (4, 3), (3, 3), (4, 4), (3, 4)):
        yb = young_basis(r, m)
        total = sum(_hook_dim_sn(lam) * U.shape[1] for lam, U in yb.items())
        assert total == r ** m
        orth_err = max(float(np.max(np.abs(U.T @ U - np.eye(U.shape[1])))) for U in yb.values())
        G = rng.standard_normal((r ** m, r ** m))
        G = 0.5 * (G + G.T)
        Gsym = np.zeros_like(G)
        all_p = list(itertools.permutations(range(m)))
        for p in all_p:
            c = _perm_cols(r, m, p)
            Gsym += G[np.ix_(c, c)]
        Gsym /= len(all_p)
        frob_orig = float(np.sum(Gsym * Gsym))
        frob_blk = float(sum(_hook_dim_sn(lam) * np.sum((U.T @ Gsym @ U) ** 2) for lam, U in yb.items()))
        e_orig = np.sort(np.linalg.eigvalsh(Gsym))
        e_blk = np.sort(
            np.concatenate([np.repeat(np.linalg.eigvalsh(U.T @ Gsym @ U), _hook_dim_sn(lam)) for lam, U in yb.items()])
        )
        checks.append({
            "r": r,
            "m": m,
            "blocks": {str(k): int(v.shape[1]) for k, v in yb.items()},
            "dim_sum_ok": bool(total == r ** m),
            "orth_err": orth_err,
            "frob_rel_err": abs(frob_orig - frob_blk) / max(frob_orig, 1.0),
            "eig_max_err": float(np.max(np.abs(e_orig - e_blk))),
        })
    return {"checks": checks, "all_pass": all(c["orth_err"] < 1e-12 and c["eig_max_err"] < 1e-12 for c in checks)}


# ---------------------------------------------------------------------------
# 2. Cached Orbit & Block-Matrix Builder for C_{mod_n}^{boxtimes d}
# ---------------------------------------------------------------------------

class TerwilligerModel:
    """H_0-reduced Schur-Weyl 3-point Terwilliger SDP structure for C_{mod_n}^d."""

    def __init__(self, mod_n: int, d: int, allow_edge_vars: bool = False) -> None:
        t0 = time.monotonic()
        self.mod_n = mod_n
        self.d = d
        self.allow_edge_vars = allow_edge_vars
        self.QE, self.QO = build_eo_matrices(mod_n)
        self.rE, self.rO = self.QE.shape[1], self.QO.shape[1]

        ybE = {m: young_basis(self.rE, m) for m in range(d + 1)}
        ybO = {m: young_basis(self.rO, m) for m in range(d + 1)}
        self.blocks: list[tuple[int, tuple[int, ...], tuple[int, ...], np.ndarray, int]] = []
        for k in range(d + 1):
            binom = math.comb(d, k)
            for lam, UE in ybE[d - k].items():
                for mu, UO in ybO[k].items():
                    U = np.kron(UE, UO)
                    mult = binom * _hook_dim_sn(lam) * _hook_dim_sn(mu)
                    self.blocks.append((k, lam, mu, U, mult))

        self.N = mod_n ** d
        assert sum(U.shape[1] * mult for _, _, _, U, mult in self.blocks) == self.N

        self.verts = np.array(list(itertools.product(range(mod_n), repeat=d)), dtype=np.int16)
        abs_v = np.minimum(self.verts, mod_n - self.verts)
        canons = np.sort(abs_v, axis=1)
        self.v2i = {tuple(int(x) for x in self.verts[i]): i for i in range(self.N)}
        self.vorb_map = [tuple(int(x) for x in canons[i]) for i in range(self.N)]
        self.vorb_sizes: dict[tuple[int, ...], int] = {}
        for cv in self.vorb_map:
            self.vorb_sizes[cv] = self.vorb_sizes.get(cv, 0) + 1
        self.zero_v = (0,) * d
        self.adj_reps = sorted(k for k in self.vorb_sizes if k != self.zero_v and max(k) <= 1)
        self.nonadj_reps = sorted(k for k in self.vorb_sizes if max(k) >= 2)
        self.nonadj_idx = np.flatnonzero(np.max(abs_v, axis=1) >= 2)
        self.x_map = {o: i for i, o in enumerate(self.nonadj_reps)}
        self.e_map = {o: i for i, o in enumerate(self.adj_reps)}

        perms = list(itertools.permutations(range(d)))
        signs = list(itertools.product((1, -1), repeat=d))
        self.n_perm = len(perms)
        pow_n = np.array([mod_n ** (d - 1 - j) for j in range(d)], dtype=np.int64)
        self.pow_n = pow_n
        self.perm_idx = np.array([self.verts[:, p] @ pow_n for p in perms], dtype=np.int32)
        bd_g = np.array(
            [(self.verts[:, p] * np.array(s, dtype=np.int16)) % mod_n @ pow_n for p in perms for s in signs],
            dtype=np.int32,
        )
        map_to_canon = {
            rep: (self.v2i[rep], np.flatnonzero(bd_g[:, self.v2i[rep]] == self.v2i[rep]))
            for rep in self.nonadj_reps
        }
        canon_g0 = np.empty(self.N, dtype=np.int32)
        canon_rep_i = np.empty(self.N, dtype=np.int32)
        for idx in self.nonadj_idx:
            ri = self.v2i[self.vorb_map[idx]]
            canon_rep_i[idx] = ri
            canon_g0[idx] = int(np.flatnonzero(bd_g[:, idx] == ri)[0])
        self.neg_map = np.array(
            [self.v2i[tuple((-int(x)) % mod_n for x in self.verts[i])] for i in range(self.N)],
            dtype=np.int32,
        )

        def diff_idx(ui: int, vi: int) -> int:
            return int(((self.verts[vi] - self.verts[ui]) % mod_n) @ pow_n)

        self.diff_idx = diff_idx

        def canon_pair_fast(ui: int, vi: int) -> tuple[int, int]:
            best_a = self.N
            best_b = self.N
            for a, b in ((ui, vi), (vi, ui)):
                ra = int(canon_rep_i[a])
                if ra <= best_a:
                    stab = map_to_canon[self.vorb_map[a]][1]
                    mv = int(bd_g[stab, bd_g[canon_g0[a], b]].min())
                    if ra < best_a or mv < best_b:
                        best_a, best_b = ra, mv
            return (best_a, best_b)

        def canon_triple_fast(ui: int, vi: int) -> tuple[int, int]:
            wi = diff_idx(ui, vi)
            return min(
                canon_pair_fast(ui, vi),
                canon_pair_fast(int(self.neg_map[ui]), wi),
                canon_pair_fast(int(self.neg_map[vi]), int(self.neg_map[wi])),
            )

        self.canon_triple_fast = canon_triple_fast

        bd_orbs: dict[tuple[int, int], list[int]] = {}
        exact_dir_pairs = 0
        for rep in self.nonadj_reps:
            ri, stab = map_to_canon[rep]
            u_sz = self.vorb_sizes[rep]
            diffs = (self.verts[self.nonadj_idx] - self.verts[ri]) % mod_n
            adiffs = np.minimum(diffs, mod_n - diffs)
            valid = self.nonadj_idx[(self.nonadj_idx != ri) & (np.max(adiffs, axis=1) >= 2)]
            exact_dir_pairs += u_sz * len(valid)
            uniq, counts = np.unique(bd_g[np.ix_(stab, valid)].min(axis=0), return_counts=True)
            for vmin, osz in zip(uniq.tolist(), counts.tolist()):
                key = canon_pair_fast(ri, vmin)
                if key not in bd_orbs:
                    bd_orbs[key] = [ri, vmin, int(u_sz * osz)]
                else:
                    bd_orbs[key][2] += int(u_sz * osz)

        self.exact_dir_pairs = int(exact_dir_pairs)
        self.total_dir_pairs = int(sum(v[2] for v in bd_orbs.values()))
        assert self.total_dir_pairs == self.exact_dir_pairs

        self.t_orb_map: dict[tuple[int, int], int] = {}
        self.t_orb_pairs: list[list[tuple[int, int, int]]] = []
        for key in sorted(bd_orbs):
            ui, vi, dc = bd_orbs[key]
            tk = canon_triple_fast(ui, vi)
            ti = self.t_orb_map.get(tk)
            if ti is None:
                ti = len(self.t_orb_pairs)
                self.t_orb_map[tk] = ti
                self.t_orb_pairs.append([])
            self.t_orb_pairs[ti].append((ui, vi, dc))

        self.n_x = len(self.nonadj_reps)
        self.n_e = len(self.adj_reps) if allow_edge_vars else 0
        self.n_t = len(self.t_orb_pairs)
        self.n_var = 1 + self.n_x + self.n_e + self.n_t
        self.t_col_off = 1 + self.n_x + self.n_e

        self.Y_blocks: list[np.ndarray] = []
        for k, lam, mu, U, mult in self.blocks:
            W = np.ones((self.N, 1), dtype=np.float64)
            for j in range(d):
                Q_j = self.QE if j < d - k else self.QO
                W = (W[:, :, None] * Q_j[self.verts[:, j]][:, None, :]).reshape(self.N, -1)
            self.Y_blocks.append(W @ U)
        self.ones_triv = self.Y_blocks[0].sum(axis=0)

        self.SE_1d = {
            z: self.QE.T @ np.eye(mod_n)[(np.arange(mod_n) + z) % mod_n] @ self.QE
            for z in range(mod_n)
        }
        self.SO_1d = {
            z: self.QO.T @ np.eye(mod_n)[(np.arange(mod_n) + z) % mod_n] @ self.QO
            for z in range(mod_n)
        }

        self.block_dims1 = [b[3].shape[1] for b in self.blocks]
        self.block_dims0 = [b[3].shape[1] + (1 if i == 0 else 0) for i, b in enumerate(self.blocks)]
        self.sum_tri1 = sum(n * (n + 1) // 2 for n in self.block_dims1)
        self.sum_tri0 = sum(n * (n + 1) // 2 for n in self.block_dims0)

        self._build_psd_maps()
        self._build_lin_maps()
        self._build_fourier_rows()
        self.build_time_s = round(time.monotonic() - t0, 4)

    def _cayley_wk(self, orb_key: tuple[int, ...], k: int) -> np.ndarray:
        dp = sorted(set(itertools.permutations(orb_key)))
        dim_k = (self.rE ** (self.d - k)) * (self.rO ** k)
        M = np.zeros((dim_k, dim_k), dtype=np.float64)
        for zp in dp:
            mat = np.array([[1.0]], dtype=np.float64)
            for j, z in enumerate(zp):
                if j < self.d - k:
                    st = self.SE_1d[z] if z == 0 else self.SE_1d[z] + self.SE_1d[(self.mod_n - z) % self.mod_n]
                else:
                    st = self.SO_1d[z] if z == 0 else self.SO_1d[z] + self.SO_1d[(self.mod_n - z) % self.mod_n]
                mat = np.kron(mat, st)
            M += mat
        return M

    def _build_psd_maps(self) -> None:
        r1_list: list[np.ndarray] = []
        c1_list: list[np.ndarray] = []
        v1_list: list[np.ndarray] = []
        r0_list: list[np.ndarray] = []
        c0_list: list[np.ndarray] = []
        v0_list: list[np.ndarray] = []
        b1_parts: list[np.ndarray] = []
        b0_parts: list[np.ndarray] = []
        off1 = off0 = 0
        self.block_offsets1: list[tuple[int, int]] = []
        self.block_offsets0: list[tuple[int, int]] = []

        for b_idx, (k, lam, mu, U, mult) in enumerate(self.blocks):
            Y = self.Y_blocks[b_idx]
            nb = Y.shape[1]
            is_triv = b_idx == 0
            nb0 = nb + 1 if is_triv else nb
            ntri1 = nb * (nb + 1) // 2
            ntri0 = nb0 * (nb0 + 1) // 2
            self.block_offsets1.append((off1, nb))
            self.block_offsets0.append((off0, nb0))

            b1_parts.append(np.zeros(ntri1, dtype=np.float64))
            if is_triv:
                B0c = np.zeros((nb0, nb0), dtype=np.float64)
                B0c[0, 0] = 1.0
                b0_parts.append(pack_tri_clarabel(B0c))
            else:
                b0_parts.append(np.zeros(ntri0, dtype=np.float64))

            def embed0(B: np.ndarray) -> np.ndarray:
                if not is_triv:
                    return B
                out = np.zeros((nb0, nb0), dtype=np.float64)
                out[1:, 1:] = B
                return out

            def add_col(col: int, p1: np.ndarray | None, p0: np.ndarray | None) -> None:
                if p1 is not None:
                    nz = np.flatnonzero(np.abs(p1) > 1e-13)
                    if nz.size:
                        r1_list.append(off1 + nz)
                        c1_list.append(np.full(nz.size, col, dtype=np.int32))
                        v1_list.append(p1[nz])
                if p0 is not None:
                    nz = np.flatnonzero(np.abs(p0) > 1e-13)
                    if nz.size:
                        r0_list.append(off0 + nz)
                        c0_list.append(np.full(nz.size, col, dtype=np.int32))
                        v0_list.append(p0[nz])

            y0 = Y[0]
            M1c = np.outer(y0, y0)
            Xc = U.T @ self._cayley_wk(self.zero_v, k) @ U
            p1 = pack_tri_clarabel(-M1c)
            if is_triv:
                B0 = np.zeros((nb0, nb0), dtype=np.float64)
                B0[0, 0] = -1.0
                r0 = self.ones_triv - y0
                B0[0, 1:] = r0
                B0[1:, 0] = r0
                B0[1:, 1:] = Xc - M1c
                p0 = pack_tri_clarabel(-B0)
            else:
                p0 = pack_tri_clarabel(-(Xc - M1c))
            add_col(0, p1, p0)

            for o_i, o in enumerate(self.nonadj_reps):
                col = 1 + o_i
                oi_idx = self.v2i[o]
                sz = self.vorb_sizes[o]
                Yo = Y[self.perm_idx[:, oi_idx]]
                mean_yo = Yo.mean(axis=0)
                M1o = sz * (np.outer(y0, mean_yo) + np.outer(mean_yo, y0) + (Yo.T @ Yo) / self.n_perm)
                Xo = U.T @ self._cayley_wk(o, k) @ U
                p1 = pack_tri_clarabel(-M1o)
                if is_triv:
                    B0 = np.zeros((nb0, nb0), dtype=np.float64)
                    r0 = -sz * mean_yo
                    B0[0, 1:] = r0
                    B0[1:, 0] = r0
                    B0[1:, 1:] = Xo - M1o
                    p0 = pack_tri_clarabel(-B0)
                else:
                    p0 = pack_tri_clarabel(-(Xo - M1o))
                add_col(col, p1, p0)

            if self.allow_edge_vars:
                for e_i, eorb in enumerate(self.adj_reps):
                    col = 1 + self.n_x + e_i
                    Xe = U.T @ self._cayley_wk(eorb, k) @ U
                    p0 = pack_tri_clarabel(-embed0(Xe))
                    add_col(col, None, p0)

            for t_i, plist in enumerate(self.t_orb_pairs):
                col = self.t_col_off + t_i
                Mt = np.zeros((nb, nb), dtype=np.float64)
                for ui, vi, dc in plist:
                    G = Y[self.perm_idx[:, ui]].T @ Y[self.perm_idx[:, vi]]
                    Mt += (dc / (2.0 * self.n_perm)) * (G + G.T)
                p1 = pack_tri_clarabel(-Mt)
                p0 = pack_tri_clarabel(embed0(Mt))
                add_col(col, p1, p0)

            off1 += ntri1
            off0 += ntri0

        self.A_M1 = sp.csc_matrix(
            (np.concatenate(v1_list), (np.concatenate(r1_list), np.concatenate(c1_list))),
            shape=(self.sum_tri1, self.n_var),
        )
        self.b_M1 = np.concatenate(b1_parts)
        self.A_M0 = sp.csc_matrix(
            (np.concatenate(v0_list), (np.concatenate(r0_list), np.concatenate(c0_list))),
            shape=(self.sum_tri0, self.n_var),
        )
        self.b_M0 = np.concatenate(b0_parts)

    def _build_lin_maps(self) -> None:
        def mk_mat(rows, cols, vals, b_list):
            if not b_list:
                return sp.csc_matrix((0, self.n_var)), np.zeros(0)
            return sp.csc_matrix((vals, (rows, cols)), shape=(len(b_list), self.n_var)), np.array(b_list, dtype=np.float64)

        r_nn = list(range(self.n_var))
        c_nn = list(range(self.n_var))
        v_nn = [-1.0] * self.n_var
        b_nn = [0.0] * self.n_var
        self.lin_nonneg = mk_mat(r_nn, c_nn, v_nn, b_nn)

        r1, c1, v1, b1 = [], [], [], []
        r2, c2, v2, b2 = [], [], [], []
        r3, c3, v3, b3 = [], [], [], []
        n1 = n2 = n3 = 0
        for t_i, plist in enumerate(self.t_orb_pairs):
            tc = self.t_col_off + t_i
            s1, s2, s3 = set(), set(), set()
            for ui, vi, _ in plist:
                wi = self.diff_idx(ui, vi)
                ou = self.x_map[self.vorb_map[ui]]
                ov = self.x_map[self.vorb_map[vi]]
                ow = self.x_map[self.vorb_map[wi]]
                for ok in (ou, ov, ow):
                    if ok not in s1:
                        s1.add(ok)
                        r1.extend([n1, n1]); c1.extend([tc, 1 + ok]); v1.extend([1.0, -1.0]); b1.append(0.0); n1 += 1
                k2 = (min(ou, ov), max(ou, ov))
                if k2 not in s2:
                    s2.add(k2)
                    if ou == ov:
                        r2.extend([n2, n2, n2]); c2.extend([0, 1 + ou, tc]); v2.extend([-1.0, 2.0, -1.0]); b2.append(0.0); n2 += 1
                    else:
                        r2.extend([n2, n2, n2, n2]); c2.extend([0, 1 + ou, 1 + ov, tc]); v2.extend([-1.0, 1.0, 1.0, -1.0]); b2.append(0.0); n2 += 1
                k3 = tuple(sorted((ou, ov, ow)))
                if k3 not in s3:
                    s3.add(k3)
                    cnt: dict[int, int] = {}
                    for ok in k3:
                        cnt[ok] = cnt.get(ok, 0) + 1
                    r3.append(n3); c3.append(0); v3.append(3.0)
                    for ok, cc in cnt.items():
                        r3.append(n3); c3.append(1 + ok); v3.append(-float(cc))
                    r3.append(n3); c3.append(tc); v3.append(1.0)
                    b3.append(1.0); n3 += 1

        self.lin_ie1 = mk_mat(r1, c1, v1, b1)
        self.lin_ie2 = mk_mat(r2, c2, v2, b2)
        self.lin_ie3 = mk_mat(r3, c3, v3, b3)

    def _build_fourier_rows(self) -> None:
        ang = 2.0 * math.pi / self.mod_n
        freq_orbs = sorted(k for k in self.vorb_sizes if k != self.zero_v)
        b0_freq_orbs = [k for k in freq_orbs if max(k) <= (self.mod_n - 1) // 2 - 1]
        self.freq_orbs = freq_orbs
        self.b0_freq_orbs = b0_freq_orbs
        orb_verts: dict[tuple[int, ...], np.ndarray] = {}
        for o in self.nonadj_reps + self.adj_reps:
            idx = [i for i, cv in enumerate(self.vorb_map) if cv == o]
            orb_verts[o] = self.verts[idx]

        rows_b0 = []
        rows_all = []
        for fo in freq_orbs:
            fvec = np.array(fo, dtype=np.float64)
            row = np.zeros(self.n_var, dtype=np.float64)
            row[0] = 1.0
            for oi, o in enumerate(self.nonadj_reps):
                row[1 + oi] = float(np.sum(np.cos(ang * (orb_verts[o] @ fvec))))
            if self.allow_edge_vars:
                for ei, eo in enumerate(self.adj_reps):
                    row[1 + self.n_x + ei] = float(np.sum(np.cos(ang * (orb_verts[eo] @ fvec))))
            rows_all.append(row)
            if fo in b0_freq_orbs:
                rows_b0.append(row)
        self.F_b0 = np.array(rows_b0, dtype=np.float64)
        self.F_all = np.array(rows_all, dtype=np.float64)
        c_pi = math.cos(math.pi / self.mod_n)
        k_hat_1d = [1.0 + math.cos(ang * f) / c_pi for f in range(self.mod_n)]
        self.b0_lov_weights = np.array(
            [self.vorb_sizes[fo] * math.prod(k_hat_1d[fj] for fj in fo) for fo in b0_freq_orbs],
            dtype=np.float64,
        )

    def witness_vector(self, pts: np.ndarray) -> np.ndarray:
        M = len(pts)
        ind = np.zeros(self.N, dtype=np.float64)
        idx = (pts.astype(np.int64) @ self.pow_n).astype(np.int32)
        ind[idx] = 1.0
        v = np.zeros(self.n_var, dtype=np.float64)
        v[0] = M / self.N
        f_ind = np.fft.fftn(ind.reshape((self.mod_n,) * self.d))
        acorr = np.fft.ifftn(np.abs(f_ind) ** 2).real.ravel() / self.N
        for oi, o in enumerate(self.nonadj_reps):
            o_idx = [i for i, cv in enumerate(self.vorb_map) if cv == o]
            v[1 + oi] = float(np.mean(acorr[o_idx]))
        if self.allow_edge_vars:
            for ei, eo in enumerate(self.adj_reps):
                e_idx = [i for i, cv in enumerate(self.vorb_map) if cv == eo]
                v[1 + self.n_x + ei] = float(np.mean(acorr[e_idx]))
        counts = np.zeros(self.n_t, dtype=np.float64)
        for a in idx:
            av = self.verts[a]
            rel = ((pts - av) % self.mod_n) @ self.pow_n
            rel = rel[rel != 0]
            for ui in rel:
                for vi in rel:
                    if ui == vi:
                        continue
                    ti = self.t_orb_map[self.canon_triple_fast(int(ui), int(vi))]
                    counts[ti] += 1.0
        for ti, plist in enumerate(self.t_orb_pairs):
            v[self.t_col_off + ti] = counts[ti] / (self.N * sum(dc for _, _, dc in plist))
        return v

    def audit_witness_blocks(self, pts: np.ndarray) -> dict[str, Any]:
        vw = self.witness_vector(pts)
        p1 = self.b_M1 - self.A_M1 @ vw
        p0 = self.b_M0 - self.A_M0 @ vw
        l1_blks = []
        for b_idx, (off, nb) in enumerate(self.block_offsets1):
            k, lam, mu, _, mult = self.blocks[b_idx]
            a = eig_audit_matrix(unpack_tri_clarabel(p1[off:off + nb * (nb + 1) // 2], nb))
            a.update({"block": b_idx, "k": k, "lam": str(lam), "mu": str(mu), "mult": mult})
            l1_blks.append(a)
        l0_blks = []
        for b_idx, (off, nb) in enumerate(self.block_offsets0):
            k, lam, mu, _, mult = self.blocks[b_idx]
            a = eig_audit_matrix(unpack_tri_clarabel(p0[off:off + nb * (nb + 1) // 2], nb))
            a.update({"block": b_idx, "k": k, "lam": str(lam), "mu": str(mu), "mult": mult})
            l0_blks.append(a)
        viols = {
            "nonneg": float(max(0.0, -np.min(self.lin_nonneg[1] - self.lin_nonneg[0] @ vw))),
            "ie1_t_le_x": float(max(0.0, -np.min(self.lin_ie1[1] - self.lin_ie1[0] @ vw))),
            "ie2_c_x_t": float(max(0.0, -np.min(self.lin_ie2[1] - self.lin_ie2[0] @ vw))),
            "ie3_1_3c_x_t": float(max(0.0, -np.min(self.lin_ie3[1] - self.lin_ie3[0] @ vw))),
        }
        return {
            "M": int(len(pts)),
            "c_times_N": float(vw[0] * self.N),
            "min_eig_L1": min(b["min_eig"] for b in l1_blks),
            "max_eig_L1": max(b["max_eig"] for b in l1_blks),
            "max_sym_err_L1": max(b["sym_err"] for b in l1_blks),
            "min_eig_L0": min(b["min_eig"] for b in l0_blks),
            "max_eig_L0": max(b["max_eig"] for b in l0_blks),
            "max_sym_err_L0": max(b["sym_err"] for b in l0_blks),
            "lin_viols": viols,
            "L1_blocks": l1_blks,
            "L0_blocks": l0_blks,
        }

    def orbit_var_scale(self) -> np.ndarray:
        sc = np.ones(self.n_var, dtype=np.float64)
        for oi, o in enumerate(self.nonadj_reps):
            sc[1 + oi] = 1.0 / math.sqrt(float(self.vorb_sizes[o]))
        if self.allow_edge_vars:
            for ei, eo in enumerate(self.adj_reps):
                sc[1 + self.n_x + ei] = 1.0 / math.sqrt(float(self.vorb_sizes[eo]))
        for ti, plist in enumerate(self.t_orb_pairs):
            sc[self.t_col_off + ti] = 1.0 / math.sqrt(float(sum(dc for _, _, dc in plist)))
        return sc

    def assemble_problem(
        self,
        *,
        include_L0: bool = True,
        include_ie1: bool = True,
        include_ie2: bool = True,
        include_ie3: bool = True,
        fix_c: float | None = None,
        edge_eps: float | None = None,
        include_b0_zero: bool = False,
        b0_lov_slack: float | None = None,
        scale_L1: float = 1.0,
        scale_L0: float = 1.0,
        var_scale: np.ndarray | None = None,
        col_equil: bool = False,
        row_equil_lin: bool = False,
    ) -> dict[str, Any]:
        z_rows, z_cols, z_vals, z_b = [], [], [], []
        n_z = 0
        if fix_c is not None:
            z_rows.append(n_z); z_cols.append(0); z_vals.append(1.0); z_b.append(float(fix_c)); n_z += 1
        if include_b0_zero:
            for r in self.F_b0:
                nz = np.flatnonzero(np.abs(r) > 1e-13)
                z_rows.extend([n_z] * len(nz))
                z_cols.extend(nz.tolist())
                z_vals.extend(r[nz].tolist())
                z_b.append(0.0)
                n_z += 1
        A_z = sp.csc_matrix((z_vals, (z_rows, z_cols)), shape=(n_z, self.n_var)) if n_z else sp.csc_matrix((0, self.n_var))
        b_z = np.array(z_b, dtype=np.float64)

        l_mats = [self.lin_nonneg[0]]
        l_bs = [self.lin_nonneg[1]]
        if include_ie1:
            l_mats.append(self.lin_ie1[0]); l_bs.append(self.lin_ie1[1])
        if include_ie2:
            l_mats.append(self.lin_ie2[0]); l_bs.append(self.lin_ie2[1])
        if include_ie3:
            l_mats.append(self.lin_ie3[0]); l_bs.append(self.lin_ie3[1])
        if edge_eps is not None and self.allow_edge_vars:
            re = list(range(self.n_e))
            ce = [1 + self.n_x + i for i in range(self.n_e)]
            ve = [1.0] * self.n_e
            be = [float(edge_eps)] * self.n_e
            l_mats.append(sp.csc_matrix((ve, (re, ce)), shape=(self.n_e, self.n_var)))
            l_bs.append(np.array(be, dtype=np.float64))
        if b0_lov_slack is not None:
            wrow = self.b0_lov_weights @ self.F_b0
            nz = np.flatnonzero(np.abs(wrow) > 1e-13)
            l_mats.append(sp.csc_matrix((wrow[nz], (np.zeros(len(nz), dtype=np.int32), nz)), shape=(1, self.n_var)))
            l_bs.append(np.array([float(b0_lov_slack)], dtype=np.float64))

        A_l = sp.vstack(l_mats, format="csc")
        b_l = np.concatenate(l_bs)
        if row_equil_lin and A_l.shape[0] > 0:
            rn = np.sqrt(np.asarray(A_l.multiply(A_l).sum(axis=1)).ravel())
            rn[rn < 1e-15] = 1.0
            A_l = sp.diags(1.0 / rn) @ A_l
            b_l = b_l / rn

        A_s1 = self.A_M1 * scale_L1
        b_s1 = self.b_M1 * scale_L1
        if include_L0:
            A_s0 = self.A_M0 * scale_L0
            b_s0 = self.b_M0 * scale_L0
            A = sp.vstack([A_z, A_l, A_s1, A_s0], format="csc")
            b = np.concatenate([b_z, b_l, b_s1, b_s0])
            cones1 = [clarabel.PSDTriangleConeT(n) for n in self.block_dims1]
            cones0 = [clarabel.PSDTriangleConeT(n) for n in self.block_dims0]
            cones = ([clarabel.ZeroConeT(n_z)] if n_z else []) + [clarabel.NonnegativeConeT(A_l.shape[0])] + cones1 + cones0
            s_info = {"n_z": n_z, "n_l": A_l.shape[0], "n_s1": self.sum_tri1, "n_s0": self.sum_tri0, "include_L0": True}
        else:
            A = sp.vstack([A_z, A_l, A_s1], format="csc")
            b = np.concatenate([b_z, b_l, b_s1])
            cones1 = [clarabel.PSDTriangleConeT(n) for n in self.block_dims1]
            cones = ([clarabel.ZeroConeT(n_z)] if n_z else []) + [clarabel.NonnegativeConeT(A_l.shape[0])] + cones1
            s_info = {"n_z": n_z, "n_l": A_l.shape[0], "n_s1": self.sum_tri1, "n_s0": 0, "include_L0": False}

        c_obj = np.zeros(self.n_var, dtype=np.float64)
        c_obj[0] = -float(self.N)

        d_scale = np.ones(self.n_var, dtype=np.float64)
        if var_scale is not None:
            d_scale = d_scale * var_scale
        if col_equil:
            AD_tmp = A @ sp.diags(d_scale)
            cn = np.sqrt(np.asarray(AD_tmp.multiply(AD_tmp).sum(axis=0)).ravel())
            cn[cn < 1e-15] = 1.0
            d_scale = d_scale / cn
        if not np.all(d_scale == 1.0):
            A = A @ sp.diags(d_scale)
            c_obj = c_obj * d_scale

        return {
            "A": A,
            "b": b,
            "c": c_obj,
            "cones": cones,
            "s_info": s_info,
            "d_scale": d_scale,
            "scale_L1": scale_L1,
            "scale_L0": scale_L0,
        }

    def audit_solution(
        self,
        prob: dict[str, Any],
        x_scaled: np.ndarray,
        z_dual: np.ndarray,
        s_primal: np.ndarray,
        status: str,
        raw_obj: float,
        iters: int | None,
        solve_time_s: float,
        solver_name: str,
    ) -> dict[str, Any]:
        d_scale = prob["d_scale"]
        si = prob["s_info"]
        sL1, sL0 = prob["scale_L1"], prob["scale_L0"]
        v = x_scaled * d_scale

        A, b, c = prob["A"], prob["b"], prob["c"]
        rp = A @ x_scaled + s_primal - b
        rd = A.T @ z_dual + c
        p_res = float(np.linalg.norm(rp, ord=np.inf) / (1.0 + np.linalg.norm(b, ord=np.inf)))
        d_res = float(np.linalg.norm(rd, ord=np.inf) / (1.0 + np.linalg.norm(c, ord=np.inf)))
        p_obj = float(c @ x_scaled)
        d_obj = float(-(b @ z_dual))
        gap = abs(p_obj - d_obj)

        p1_vec = self.b_M1 - self.A_M1 @ v
        m1_audits = [eig_audit_matrix(unpack_tri_clarabel(p1_vec[o:o + nb * (nb + 1) // 2], nb)) for o, nb in self.block_offsets1]
        min_p1 = min(a["min_eig"] for a in m1_audits)
        max_p1_rel = max(a["rel_viol"] for a in m1_audits)

        min_p0 = max_p0_rel = None
        if si["include_L0"]:
            p0_vec = self.b_M0 - self.A_M0 @ v
            m0_audits = [eig_audit_matrix(unpack_tri_clarabel(p0_vec[o:o + nb * (nb + 1) // 2], nb)) for o, nb in self.block_offsets0]
            min_p0 = min(a["min_eig"] for a in m0_audits)
            max_p0_rel = max(a["rel_viol"] for a in m0_audits)

        z_off1 = si["n_z"] + si["n_l"]
        z1_vec = z_dual[z_off1:z_off1 + si["n_s1"]] * sL1
        z1_audits = [eig_audit_matrix(unpack_tri_clarabel(z1_vec[o:o + nb * (nb + 1) // 2], nb)) for o, nb in self.block_offsets1]
        min_z1 = min(a["min_eig"] for a in z1_audits)
        max_z1_rel = max(a["rel_viol"] for a in z1_audits)

        min_z0 = max_z0_rel = None
        if si["include_L0"]:
            z_off0 = z_off1 + si["n_s1"]
            z0_vec = z_dual[z_off0:z_off0 + si["n_s0"]] * sL0
            z0_audits = [eig_audit_matrix(unpack_tri_clarabel(z0_vec[o:o + nb * (nb + 1) // 2], nb)) for o, nb in self.block_offsets0]
            min_z0 = min(a["min_eig"] for a in z0_audits)
            max_z0_rel = max(a["rel_viol"] for a in z0_audits)

        min_s1_seen = min(
            eig_audit_matrix(unpack_tri_clarabel(s_primal[z_off1 + o:z_off1 + o + nb * (nb + 1) // 2], nb))["min_eig"]
            for o, nb in self.block_offsets1
        )
        min_z1_seen = min(
            eig_audit_matrix(unpack_tri_clarabel(z_dual[z_off1 + o:z_off1 + o + nb * (nb + 1) // 2], nb))["min_eig"]
            for o, nb in self.block_offsets1
        )

        def max_viol(pair):
            Am, bv = pair
            return float(max(0.0, -np.min(bv - Am @ v))) if bv.size else 0.0

        val = -raw_obj
        np_prof = matrix_norm_profile(A)
        return {
            "solver": solver_name,
            "status": str(status),
            "val": val,
            "rate": (val ** (1.0 / self.d)) if val > 0 else None,
            "c_times_N": float(v[0] * self.N),
            "iters": iters,
            "solve_time_s": round(solve_time_s, 4),
            "p_res_inf": p_res,
            "d_res_inf": d_res,
            "duality_gap": gap,
            "A_col_ratio": np_prof["col_ratio"],
            "A_row_ratio": np_prof["row_ratio"],
            "primal_L1_min_eig_unscaled": min_p1,
            "primal_L1_max_rel_viol": max_p1_rel,
            "primal_L1_min_eig_scaled_seen": min_s1_seen,
            "primal_L0_min_eig_unscaled": min_p0,
            "primal_L0_max_rel_viol": max_p0_rel,
            "dual_Z1_min_eig_unscaled": min_z1,
            "dual_Z1_max_rel_viol": max_z1_rel,
            "dual_Z1_min_eig_scaled_seen": min_z1_seen,
            "dual_Z0_min_eig_unscaled": min_z0,
            "dual_Z0_max_rel_viol": max_z0_rel,
            "lin_viols_unscaled": {
                "nonneg": max_viol(self.lin_nonneg),
                "ie1": max_viol(self.lin_ie1),
                "ie2": max_viol(self.lin_ie2),
                "ie3": max_viol(self.lin_ie3),
            },
            "edge_vals": [float(v[1 + self.n_x + i]) for i in range(self.n_e)] if self.allow_edge_vars else [],
        }

    def solve_clarabel(
        self,
        prob: dict[str, Any],
        *,
        equilibrate: bool = True,
        tol: float = 1e-9,
        max_iter: int = 150,
        chordal: bool = True,
        method: str = "faer",
        min_scale: float | None = None,
        max_scale: float | None = None,
    ) -> dict[str, Any]:
        P = sp.csc_matrix((self.n_var, self.n_var))
        st = clarabel.DefaultSettings()
        st.verbose = False
        st.equilibrate_enable = equilibrate
        st.chordal_decomposition_enable = chordal
        st.direct_solve_method = method
        st.tol_gap_abs = tol
        st.tol_gap_rel = tol
        st.tol_feas = tol
        st.tol_infeas_abs = tol
        st.tol_infeas_rel = tol
        st.max_iter = max_iter
        if min_scale is not None:
            st.equilibrate_min_scaling = min_scale
        if max_scale is not None:
            st.equilibrate_max_scaling = max_scale
        t0 = time.monotonic()
        sol = clarabel.DefaultSolver(P, prob["c"], prob["A"], prob["b"], prob["cones"], st).solve()
        elapsed = time.monotonic() - t0
        x = np.asarray(sol.x, dtype=np.float64)
        z = np.asarray(sol.z, dtype=np.float64)
        s = np.asarray(sol.s, dtype=np.float64)
        tag = f"CLARABEL(eq={int(equilibrate)},tol={tol:g})"
        if not (np.all(np.isfinite(x)) and np.all(np.isfinite(z))):
            return {"solver": tag, "status": str(sol.status), "iters": getattr(sol, "iterations", None), "solve_time_s": round(elapsed, 4), "nonfinite": True}
        return self.audit_solution(prob, x, z, s, str(sol.status), float(sol.obj_val), getattr(sol, "iterations", None), elapsed, tag)

    def solve_scs(
        self,
        prob: dict[str, Any],
        *,
        eps: float = 1e-8,
        max_iters: int = 10000,
        indirect: bool = False,
    ) -> dict[str, Any]:
        si = prob["s_info"]
        n_z, n_l = si["n_z"], si["n_l"]
        order = list(range(n_z + n_l))
        inv_orders = list(range(n_z + n_l))
        start = n_z + n_l
        dims_all = self.block_dims1 + (self.block_dims0 if si["include_L0"] else [])
        for nb in dims_all:
            tl_r, tl_c = np.tril_indices(nb)
            tu_r, tu_c = np.triu_indices(nb)
            tl_map = {(int(min(a, b)), int(max(a, b))): i for i, (a, b) in enumerate(zip(tl_r, tl_c))}
            tu_map = {(int(min(a, b)), int(max(a, b))): i for i, (a, b) in enumerate(zip(tu_r, tu_c))}
            order.extend([start + tl_map[(int(min(a, b)), int(max(a, b)))] for a, b in zip(tu_r, tu_c)])
            inv_orders.extend([start + tu_map[(int(min(a, b)), int(max(a, b)))] for a, b in zip(tl_r, tl_c)])
            start += nb * (nb + 1) // 2
        order_arr = np.asarray(order, dtype=np.int64)
        inv_arr = np.asarray(inv_orders, dtype=np.int64)
        A_scs = prob["A"][order_arr, :].tocsc()
        b_scs = prob["b"][order_arr]
        cone = {"z": n_z, "l": n_l, "s": [int(d_) for d_ in dims_all]}
        kw: dict[str, Any] = {"verbose": False, "eps_abs": eps, "eps_rel": eps, "max_iters": max_iters}
        if indirect:
            kw["linear_solver"] = scs.LinearSolver.CPU_INDIRECT
        t0 = time.monotonic()
        sol = scs.solve({"A": A_scs, "b": b_scs, "c": prob["c"]}, cone, **kw)
        elapsed = time.monotonic() - t0
        info = sol["info"]
        x = np.asarray(sol["x"], dtype=np.float64)
        y_scs = np.asarray(sol["y"], dtype=np.float64)
        s_scs = np.asarray(sol["s"], dtype=np.float64)
        tag = f"SCS({'ind' if indirect else 'dir'},eps={eps:g})"
        res = self.audit_solution(prob, x, y_scs[inv_arr], s_scs[inv_arr], str(info["status"]), float(prob["c"] @ x), int(info["iter"]), elapsed, tag)
        res["scs_pobj"] = float(info.get("pobj", float("nan")))
        res["scs_dobj"] = float(info.get("dobj", float("nan")))
        return res


# ---------------------------------------------------------------------------
# 3. Exact d=4 degree-2 RLT-2+Shor/PSD edge_zero & CLARABEL scale-disparity audit
# ---------------------------------------------------------------------------

def d4_rlt2_shor_edge_audit() -> dict[str, Any]:
    """Exact D_14^4 rtimes S_4-averaged 35-var degree-2 moment SDP on P_4(rho).

    Variables: X_{orb} for the 30 non-adj orbits + 4 adj orbits (c = rho^4/2401 fixed).
    PSD: lambda_chi(X) >= 0 for all chi in Z_7^4 (34 non-DC orbit eigenvalues + DC >= c^2*N),
         i.e. diagonal PSD in Fourier basis! Plus 0 <= X <= c, 16-clique RLT,
         B_0=0 (at rho=vartheta) or Lovasz slackness (at rho=3.30), and X_adj <= edge_eps.
    """
    mod_n, d = 7, 4
    N = mod_n ** d
    verts = np.array(list(itertools.product(range(mod_n), repeat=d)), dtype=np.int16)
    abs_v = np.minimum(verts, mod_n - verts)
    canons = np.sort(abs_v, axis=1)
    vorb_map = [tuple(int(x) for x in canons[i]) for i in range(N)]
    vorb_sizes: dict[tuple[int, ...], int] = {}
    for cv in vorb_map:
        vorb_sizes[cv] = vorb_sizes.get(cv, 0) + 1
    zero_v = (0,) * d
    orbs = sorted(k for k in vorb_sizes if k != zero_v)
    adj_idx = [i for i, o in enumerate(orbs) if max(o) <= 1]
    n_var = len(orbs)  # 34 orbit vars (X_0 = c fixed)
    o_map = {o: i for i, o in enumerate(orbs)}
    ang = 2.0 * math.pi / mod_n
    orb_verts = {o: verts[[i for i, cv in enumerate(vorb_map) if cv == o]] for o in orbs}
    F_mat = np.zeros((n_var, n_var), dtype=np.float64)
    for fi, fo in enumerate(orbs):
        fv = np.array(fo, dtype=np.float64)
        for oi, o in enumerate(orbs):
            F_mat[fi, oi] = float(np.sum(np.cos(ang * (orb_verts[o] @ fv))))
    b0_idx = [i for i, fo in enumerate(orbs) if max(fo) <= 2]
    b0_mask = np.zeros(n_var, dtype=bool); b0_mask[b0_idx] = True
    c_pi = math.cos(math.pi / mod_n)
    k_hat_1d = [1.0 + math.cos(ang * f) / c_pi for f in range(mod_n)]
    lov_w = np.array([vorb_sizes[orbs[i]] * math.prod(k_hat_1d[fj] for fj in orbs[i]) for i in b0_idx])

    # Clique RLT: for each w in Z_7^4, sum_{u in w+{0,1}^4} X_{0,u} <= c and >= 16c - 1
    cube = np.array(list(itertools.product((0, 1), repeat=d)), dtype=np.int16)
    seen_clq = set()
    clq_rows = []
    for w in verts:
        cnt = np.zeros(n_var, dtype=np.float64)
        c0 = 0.0
        for u in (w + cube) % mod_n:
            cu = tuple(int(x) for x in sorted(np.minimum(u, mod_n - u)))
            if cu == zero_v:
                c0 += 1.0
            else:
                cnt[o_map[cu]] += 1.0
        key = (c0, tuple(cnt.tolist()))
        if key not in seen_clq:
            seen_clq.add(key)
            clq_rows.append((c0, cnt))

    def solve_case(rho: float, edge_eps: float | None, scale_psd: float = 1.0, equil: bool = True, phi_target: float | None = None, solver_kind: str = "CLARABEL", eps: float = 1e-8) -> dict[str, Any]:
        c_val = (rho ** d) / N
        is_theta = abs(rho - VARTHETA_C7) < 1e-9
        # Variables: [X_0 (diagonal!), X_{orb_1..orb_34}] -> 35 vars so Phi_4 = X_0 / c is maximized!
        nv = 1 + n_var
        z_r, z_c, z_v, z_b = [], [], [], []
        nz = 0
        # DC: X_0 + sum |o| X_o = N * c^2
        z_r.append(nz); z_c.append(0); z_v.append(1.0)
        for oi, o in enumerate(orbs):
            z_r.append(nz); z_c.append(1 + oi); z_v.append(float(vorb_sizes[o]))
        z_b.append(N * c_val * c_val); nz += 1
        if is_theta:
            for fi in b0_idx:
                z_r.append(nz); z_c.append(0); z_v.append(1.0)
                for oi in range(n_var):
                    z_r.append(nz); z_c.append(1 + oi); z_v.append(F_mat[fi, oi])
                z_b.append(0.0); nz += 1
        if phi_target is not None:
            z_r.append(nz); z_c.append(0); z_v.append(1.0); z_b.append(phi_target * c_val); nz += 1
        A_z = sp.csc_matrix((z_v, (z_r, z_c)), shape=(nz, nv))
        b_z = np.array(z_b, dtype=np.float64)

        l_r, l_c, l_v, l_b = [], [], [], []
        nl = 0
        # Box: 0 <= X_j <= c
        for j in range(nv):
            l_r.append(nl); l_c.append(j); l_v.append(-1.0); l_b.append(0.0); nl += 1
            l_r.append(nl); l_c.append(j); l_v.append(1.0); l_b.append(c_val); nl += 1
        # Clique RLT: sum <= c and sum >= 16c - 1
        for c0, cnt in clq_rows:
            l_r.append(nl); l_c.append(0); l_v.append(c0)
            for oi in range(n_var):
                if cnt[oi]:
                    l_r.append(nl); l_c.append(1 + oi); l_v.append(cnt[oi])
            l_b.append(c_val); nl += 1
            l_r.append(nl); l_c.append(0); l_v.append(-c0)
            for oi in range(n_var):
                if cnt[oi]:
                    l_r.append(nl); l_c.append(1 + oi); l_v.append(-cnt[oi])
            l_b.append(1.0 - 16.0 * c_val); nl += 1
        # Edge bound
        if edge_eps is not None:
            for ai in adj_idx:
                l_r.append(nl); l_c.append(1 + ai); l_v.append(1.0); l_b.append(float(edge_eps)); nl += 1
        # Lovasz slackness for rho < theta
        if not is_theta:
            wrow_0 = float(np.sum(lov_w))
            wrow_o = lov_w @ F_mat[b0_idx, :]
            l_r.append(nl); l_c.append(0); l_v.append(wrow_0)
            for oi in range(n_var):
                l_r.append(nl); l_c.append(1 + oi); l_v.append(float(wrow_o[oi]))
            rhs = ((7.0 / VARTHETA_C7) ** d) * c_val * ((VARTHETA_C7 ** d) - (rho ** d))
            l_b.append(rhs); nl += 1
        # Fourier PSD (scaled by scale_psd!)
        for fi in range(n_var):
            l_r.append(nl); l_c.append(0); l_v.append(-scale_psd)
            for oi in range(n_var):
                l_r.append(nl); l_c.append(1 + oi); l_v.append(-scale_psd * F_mat[fi, oi])
            l_b.append(0.0); nl += 1
        A_l = sp.csc_matrix((l_v, (l_r, l_c)), shape=(nl, nv))
        b_l = np.array(l_b, dtype=np.float64)
        A = sp.vstack([A_z, A_l], format="csc")
        b = np.concatenate([b_z, b_l])
        c_obj = np.zeros(nv, dtype=np.float64); c_obj[0] = -1.0 / c_val
        if solver_kind == "CLARABEL":
            st = clarabel.DefaultSettings()
            st.verbose = False
            st.equilibrate_enable = equil
            st.tol_gap_abs = eps; st.tol_gap_rel = eps; st.tol_feas = eps
            st.tol_infeas_abs = eps; st.tol_infeas_rel = eps
            sol = clarabel.DefaultSolver(sp.csc_matrix((nv, nv)), c_obj, A, b, [clarabel.ZeroConeT(nz), clarabel.NonnegativeConeT(nl)], st).solve()
            x = np.asarray(sol.x, dtype=np.float64)
            z = np.asarray(sol.z, dtype=np.float64)
            status = str(sol.status)
            phi = float(x[0] / c_val) if np.all(np.isfinite(x)) else None
        else:
            sol = scs.solve({"A": A, "b": b, "c": c_obj}, {"z": nz, "l": nl}, verbose=False, eps_abs=eps, eps_rel=eps, max_iters=20000)
            x = np.asarray(sol["x"], dtype=np.float64)
            z = np.asarray(sol["y"], dtype=np.float64)
            status = str(sol["info"]["status"])
            phi = float(x[0] / c_val) if np.all(np.isfinite(x)) else None
        # Exact unscaled Fourier min eigenvalue
        min_feig = float(np.min(x[0] + F_mat @ x[1:])) if np.all(np.isfinite(x)) else None
        max_eq = float(np.max(np.abs(A_z @ x - b_z))) if np.all(np.isfinite(x)) else None
        max_edge = float(max(x[1 + i] for i in adj_idx)) if np.all(np.isfinite(x)) else None
        return {
            "rho": rho,
            "edge_eps": edge_eps,
            "scale_psd": scale_psd,
            "equil": equil,
            "phi_target": phi_target,
            "solver": f"{solver_kind}(eps={eps:g})",
            "status": status,
            "Phi_4": phi,
            "min_fourier_eig_unscaled": min_feig,
            "max_eq_res": max_eq,
            "max_edge_X": max_edge,
        }

    edge_sweep_theta = [solve_case(VARTHETA_C7, e) for e in (0.0, 1e-12, 1e-9, 1e-6, 1e-4, 1e-3, None)]
    edge_sweep_330 = [solve_case(3.30, e) for e in (0.0, 1e-12, 1e-9, 1e-6, 1e-4, 1e-3, None)]
    # Infeasible stress test: Phi_4 = 1.0 + delta (violates box X_0 <= c!) under scale_psd disparity
    infeas_stress = []
    for delta in (1e-4, 1e-6):
        for sc in (1.0, 1e-3, 1e-4, 1e-6):
            infeas_stress.append(solve_case(VARTHETA_C7, 0.0, scale_psd=sc, equil=True, phi_target=1.0 + delta, solver_kind="CLARABEL", eps=1e-9))
            infeas_stress.append(solve_case(VARTHETA_C7, 0.0, scale_psd=sc, equil=False, phi_target=1.0 + delta, solver_kind="CLARABEL", eps=1e-9))
            infeas_stress.append(solve_case(VARTHETA_C7, 0.0, scale_psd=sc, equil=True, phi_target=1.0 + delta, solver_kind="SCS", eps=1e-8))
    return {
        "n_clq_orbits": len(clq_rows),
        "n_b0_freq_orbs": len(b0_idx),
        "edge_sweep_P4_vartheta": edge_sweep_theta,
        "edge_sweep_P4_330": edge_sweep_330,
        "infeasible_box_stress": infeas_stress,
    }


def main() -> None:
    t_start = time.monotonic()
    out: dict[str, Any] = {
        "role": "r2_p3_w16",
        "title": "d=4 exact non-edge/edge-zero sensitivity & CLARABEL numerical-stability audit",
        "env": {
            "clarabel": getattr(clarabel, "__version__", "0.11.1"),
            "scs": getattr(scs, "__version__", "3.4.0"),
            "numpy": np.__version__,
        },
        "vartheta_c7": VARTHETA_C7,
        "vartheta_c7_pow4": VARTHETA_C7 ** 4,
    }

    # --- Tier 1: Exact algebraic verification & Bucket 27 calibration ---
    print("[Tier 1] Schur-Weyl algebra & d=1..3 calibration...", flush=True)
    out["tier1_schur_weyl"] = verify_schur_weyl_algebra()
    cal = {}
    for mn, dd, ref in ((5, 1, 2.0), (5, 2, 5.0), (7, 1, 3.0), (7, 2, 10.259283)):
        m = TerwilligerModel(mn, dd)
        pr = m.assemble_problem()
        r = m.solve_clarabel(pr, tol=1e-10)
        cal[f"C_{mn}^{dd}"] = {"ref": ref, "n_var": m.n_var, "n_blocks": len(m.blocks), "result": r}
        print(f"  C_{mn}^{dd}: status={r['status']} val={r['val']:.9f} (ref={ref}) minZ1={r['dual_Z1_min_eig_unscaled']:.2e}", flush=True)
    out["tier1_calibration"] = cal

    # --- Tier 2: Full 10-block d=3 Terwilliger SDP audits ---
    print("[Tier 2] Building d=3 model (no edge vars)...", flush=True)
    m3 = TerwilligerModel(7, 3, allow_edge_vars=False)
    out["tier2_model_stats"] = {
        "n_var": m3.n_var, "n_x": m3.n_x, "n_t": m3.n_t,
        "n_blocks": len(m3.blocks), "block_dims1": m3.block_dims1,
        "block_dims0": m3.block_dims0, "build_time_s": m3.build_time_s,
        "exact_dir_pairs": m3.exact_dir_pairs,
    }

    # 2a. Equilibration & rescaling matrix (on no_ie for fast, exact comparison; plus unscaled full)
    print("  [2a] Equilibration & rescaling sweep...", flush=True)
    t2a = []
    for label, pkw, equil in [
        ("unscaled_full_eqON", dict(include_ie1=True, include_ie2=True, include_ie3=True), True),
        ("unscaled_noie_eqON", dict(include_ie1=False, include_ie2=False, include_ie3=False), True),
        ("unscaled_noie_eqOFF", dict(include_ie1=False, include_ie2=False, include_ie3=False), False),
        ("orbit_scaled_noie_eqON", dict(include_ie1=False, include_ie2=False, include_ie3=False, var_scale=m3.orbit_var_scale()), True),
        ("orbit_scaled_noie_eqOFF", dict(include_ie1=False, include_ie2=False, include_ie3=False, var_scale=m3.orbit_var_scale()), False),
        ("col_equil_noie_eqON", dict(include_ie1=False, include_ie2=False, include_ie3=False, col_equil=True), True),
        ("col_equil_noie_eqOFF", dict(include_ie1=False, include_ie2=False, include_ie3=False, col_equil=True), False),
        ("col_row_equil_noie_eqON", dict(include_ie1=False, include_ie2=False, include_ie3=False, col_equil=True, row_equil_lin=True), True),
    ]:
        pr = m3.assemble_problem(**pkw)
        r = m3.solve_clarabel(pr, equilibrate=equil, tol=1e-9, max_iter=150)
        r["label"] = label
        t2a.append(r)
        print(f"    {label:26s}: {r['status']:14s} val={r.get('val', float('nan')):.8f} it={r.get('iters')} t={r['solve_time_s']}s minL1={r.get('primal_L1_min_eig_unscaled', float('nan')):.2e} minZ1={r.get('dual_Z1_min_eig_unscaled', float('nan')):.2e}", flush=True)
    out["tier2a_equil_rescaling"] = t2a

    # Reference d=3 optimal value
    opt_d3 = t2a[0]["val"]
    out["tier2_opt_d3_ref"] = opt_d3

    # 2b. Scale-disparity stress test on L1 (p6_w03 warning: 1e-3..1e-6!)
    print("  [2b] Block scale-disparity sweep (s in 1e-6..1e3)...", flush=True)
    t2b = []
    for s_val in (1e-6, 1e-4, 1e-3, 1.0, 1e3):
        pr = m3.assemble_problem(include_ie1=False, include_ie2=False, include_ie3=False, scale_L1=s_val)
        for equil in (True, False):
            r = m3.solve_clarabel(pr, equilibrate=equil, tol=1e-9, max_iter=150)
            r["scale_L1"] = s_val; r["equil"] = equil
            t2b.append(r)
            print(f"    s={s_val:7.0e} eq={int(equil)}: {r['status']:14s} val={r.get('val', float('nan')):.8f} it={r.get('iters')} "
                  f"L1_unsc={r.get('primal_L1_min_eig_unscaled', float('nan')):.2e} L1_seen={r.get('primal_L1_min_eig_scaled_seen', float('nan')):.2e} "
                  f"Z1_unsc={r.get('dual_Z1_min_eig_unscaled', float('nan')):.2e} Z1_seen={r.get('dual_Z1_min_eig_scaled_seen', float('nan')):.2e}", flush=True)
    out["tier2b_scale_disparity_d3"] = t2b

    # 2c. Provably infeasible fixed-c stress test (C_7^2 fast full grid + C_7^3 key points)
    print("  [2c] Provably infeasible fixed-c stress test (C_7^2 full grid + C_7^3 key points)...", flush=True)
    m2 = TerwilligerModel(7, 2)
    opt_d2 = cal["C_7^2"]["result"]["val"]
    infeas_d2 = []
    for delta in (1e-3, 1e-4, 1e-5, 1e-6):
        c_fix = (opt_d2 + delta) / m2.N
        for s_val in (1.0, 1e-3, 1e-4, 1e-6):
            pr = m2.assemble_problem(fix_c=c_fix, scale_L1=s_val, include_ie1=True, include_ie2=False, include_ie3=False)
            for eq in (True, False):
                rc = m2.solve_clarabel(pr, equilibrate=eq, tol=1e-9, max_iter=100)
                rc.update({"d": 2, "delta": delta, "scale_L1": s_val, "equil": eq})
                infeas_d2.append(rc)
            rs = m2.solve_scs(pr, eps=1e-8, max_iters=10000)
            rs.update({"d": 2, "delta": delta, "scale_L1": s_val, "equil": None})
            infeas_d2.append(rs)
    false_opt_d2 = [r for r in infeas_d2 if r["status"].lower() in ("solved", "optimal")]
    print(f"    d=2 infeasible stress: {len(infeas_d2)} runs, FALSE 'solved/optimal' = {len(false_opt_d2)}", flush=True)
    for r in false_opt_d2[:10]:
        print(f"      FALSE {r['solver']:18s} delta={r['delta']:.0e} s={r['scale_L1']:.0e} eq={r['equil']}: "
              f"L1_unsc={r.get('primal_L1_min_eig_unscaled', float('nan')):.2e} L1_seen={r.get('primal_L1_min_eig_scaled_seen', float('nan')):.2e}", flush=True)

    infeas_d3 = []
    for delta in (1e-4, 1e-6):
        c_fix = (opt_d3 + delta) / m3.N
        for s_val in (1.0, 1e-4, 1e-6):
            pr = m3.assemble_problem(fix_c=c_fix, scale_L1=s_val, include_ie1=False, include_ie2=False, include_ie3=False)
            rc = m3.solve_clarabel(pr, equilibrate=True, tol=1e-9, max_iter=120)
            rc.update({"d": 3, "delta": delta, "scale_L1": s_val, "equil": True})
            infeas_d3.append(rc)
            print(f"    d=3 infeas CLARABEL delta={delta:.0e} s={s_val:.0e}: {rc['status']:22s} L1_unsc={rc.get('primal_L1_min_eig_unscaled', float('nan')):.2e}", flush=True)
    out["tier2c_infeasible_fixed_c"] = {"d2_grid": infeas_d2, "d2_false_optimal_count": len(false_opt_d2), "d3_key": infeas_d3}

    # 2d. Non-edge IE constraint ablation on d=3
    print("  [2d] d=3 non-edge IE ablation...", flush=True)
    t2d = []
    for label, kw in [
        ("full", dict(include_L0=True, include_ie1=True, include_ie2=True, include_ie3=True)),
        ("no_ie3", dict(include_L0=True, include_ie1=True, include_ie2=True, include_ie3=False)),
        ("no_ie2", dict(include_L0=True, include_ie1=True, include_ie2=False, include_ie3=True)),
        ("no_ie1", dict(include_L0=True, include_ie1=False, include_ie2=True, include_ie3=True)),
        ("no_ie_all", dict(include_L0=True, include_ie1=False, include_ie2=False, include_ie3=False)),
        ("no_L0_M1_only", dict(include_L0=False, include_ie1=True, include_ie2=True, include_ie3=True)),
    ]:
        pr = m3.assemble_problem(**kw)
        r = m3.solve_clarabel(pr, tol=1e-9, max_iter=150)
        r["label"] = label
        t2d.append(r)
        print(f"    {label:16s}: {r['status']:14s} val={r['val']:.9f} ie_viols={r['lin_viols_unscaled']} t={r['solve_time_s']}s", flush=True)
    out["tier2d_non_edge_ie_ablation"] = t2d

    # 2e. Edge-zero sensitivity on d=3 (allow_edge_vars=True)
    print("  [2e] d=3 edge-zero sensitivity (X_adj <= eps)...", flush=True)
    m3e = TerwilligerModel(7, 3, allow_edge_vars=True)
    t2e = []
    for eps_e in (0.0, 1e-12, 1e-9, 1e-6, 1e-4, 1e-3, 1e-2):
        pr = m3e.assemble_problem(include_L0=True, include_ie1=False, include_ie2=False, include_ie3=False, edge_eps=eps_e)
        r = m3e.solve_clarabel(pr, tol=1e-9, max_iter=150)
        r["edge_eps"] = eps_e
        t2e.append(r)
        print(f"    edge_eps={eps_e:7.0e}: {r['status']:14s} val={r['val']:.9f} max_e={max(r['edge_vals']):.2e} t={r['solve_time_s']}s", flush=True)
    # Also check P_3(3.30) and P_3(vartheta) feasibility with edge_eps=0 vs 1e-4
    t2e_p3 = []
    for rho in (VARTHETA_C7, 3.30):
        c_fix = (rho ** 3) / m3e.N
        is_th = abs(rho - VARTHETA_C7) < 1e-9
        rhs = None if is_th else ((7.0 / VARTHETA_C7) ** 3) * c_fix * ((VARTHETA_C7 ** 3) - (rho ** 3))
        for eps_e in (0.0, 1e-6, 1e-4, 1e-3, 1e-2):
            pr = m3e.assemble_problem(
                include_L0=True, include_ie1=False, include_ie2=False, include_ie3=False,
                fix_c=c_fix, edge_eps=eps_e, include_b0_zero=is_th, b0_lov_slack=rhs,
            )
            r = m3e.solve_clarabel(pr, tol=1e-9, max_iter=120)
            r["rho"] = rho; r["edge_eps"] = eps_e
            t2e_p3.append(r)
            print(f"    P_3({rho:.4f}) edge_eps={eps_e:7.0e}: {r['status']:22s} max_e={max(r['edge_vals']) if r.get('edge_vals') else None}", flush=True)
    out["tier2e_edge_zero_sensitivity_d3"] = {"free_theta3": t2e, "P3_fixed_rho": t2e_p3}

    # --- Tier 3: Exact d=4 Audits ---
    print("[Tier 3] Building full 19-block d=4 Terwilliger model...", flush=True)
    m4 = TerwilligerModel(7, 4, allow_edge_vars=False)
    # 3a. Conditioning profiles
    t3a = {}
    for label, kw in [
        ("unscaled_full", dict(include_L0=True, include_ie1=True, include_ie2=True, include_ie3=True)),
        ("unscaled_no_ie", dict(include_L0=True, include_ie1=False, include_ie2=False, include_ie3=False)),
        ("orbit_scaled_full", dict(include_L0=True, include_ie1=True, include_ie2=True, include_ie3=True, var_scale=m4.orbit_var_scale())),
        ("col_equil_full", dict(include_L0=True, include_ie1=True, include_ie2=True, include_ie3=True, col_equil=True)),
        ("col_equil_no_ie", dict(include_L0=True, include_ie1=False, include_ie2=False, include_ie3=False, col_equil=True)),
        ("col_row_equil_full", dict(include_L0=True, include_ie1=True, include_ie2=True, include_ie3=True, col_equil=True, row_equil_lin=True)),
        ("disparity_L1_1e-3", dict(include_L0=True, include_ie1=True, include_ie2=True, include_ie3=True, scale_L1=1e-3)),
        ("disparity_L1_1e-4", dict(include_L0=True, include_ie1=True, include_ie2=True, include_ie3=True, scale_L1=1e-4)),
        ("disparity_L1_1e-6", dict(include_L0=True, include_ie1=True, include_ie2=True, include_ie3=True, scale_L1=1e-6)),
    ]:
        t3a[label] = matrix_norm_profile(m4.assemble_problem(**kw)["A"])
    out["tier3a_d4_conditioning"] = {
        "n_var": m4.n_var, "n_x": m4.n_x, "n_t": m4.n_t,
        "n_blocks": len(m4.blocks), "block_dims1": m4.block_dims1, "block_dims0": m4.block_dims0,
        "sum_tri1": m4.sum_tri1, "sum_tri0": m4.sum_tri0,
        "exact_dir_pairs": m4.exact_dir_pairs, "build_time_s": m4.build_time_s,
        "lin_counts": {
            "nonneg": int(m4.lin_nonneg[0].shape[0]),
            "ie1": int(m4.lin_ie1[0].shape[0]),
            "ie2": int(m4.lin_ie2[0].shape[0]),
            "ie3": int(m4.lin_ie3[0].shape[0]),
        },
        "profiles": t3a,
    }
    print(f"  [3a] d=4 built in {m4.build_time_s}s: col_ratios="
          f"{{unsc={t3a['unscaled_full']['col_ratio']:.1f}, orb={t3a['orbit_scaled_full']['col_ratio']:.1f}, "
          f"col_eq={t3a['col_equil_full']['col_ratio']:.1f}, L1_1e-6={t3a['disparity_L1_1e-6']['row_ratio']:.2e}}}", flush=True)

    # 3b. Exact d=4 M=108 witness margins across all 38 PSD blocks
    with open(WITNESS_D4_108_PATH, encoding="utf-8") as fh:
        wpts = np.array(json.load(fh)["vertices"], dtype=np.int16)
    t3b = m4.audit_witness_blocks(wpts)
    out["tier3b_d4_witness_M108_margins"] = t3b
    print(f"  [3b] d=4 M=108: min_L1={t3b['min_eig_L1']:.2e}, min_L0={t3b['min_eig_L0']:.2e}, ie_viols={t3b['lin_viols']}", flush=True)

    # 3c. Exact d=4 degree-2 RLT-2+Shor/PSD edge_zero & CLARABEL/SCS scale-disparity audit
    print("  [3c] d=4 RLT-2+Shor/PSD edge-zero & scale-disparity audit...", flush=True)
    t3c = d4_rlt2_shor_edge_audit()
    out["tier3c_d4_rlt2_shor_audit"] = t3c
    fo3c = [r for r in t3c["infeasible_box_stress"] if r["status"].lower() in ("solved", "optimal")]
    print(f"    d=4 RLT-2+Shor infeasible box stress: {len(t3c['infeasible_box_stress'])} runs, FALSE 'solved/optimal' = {len(fo3c)}", flush=True)

    # 3d. Full 19-block d=4 SCS(CPU_INDIRECT) col_equil vs unscaled (no_ie for fast convergence)
    print("  [3d] d=4 full 19-block SCS(CPU_INDIRECT) col_equil check...", flush=True)
    pr4_eq = m4.assemble_problem(include_L0=True, include_ie1=False, include_ie2=False, include_ie3=False, col_equil=True)
    r4_scs = m4.solve_scs(pr4_eq, eps=1e-6, max_iters=2500, indirect=True)
    out["tier3d_d4_full_scs_indirect_col_equil"] = r4_scs
    print(f"    d=4 SCS(ind, col_equil): {r4_scs['status']} val={r4_scs['val']:.6f} rate={r4_scs['rate']:.6f} "
          f"p_res={r4_scs['p_res_inf']:.2e} d_res={r4_scs['d_res_inf']:.2e} gap={r4_scs['duality_gap']:.2e} "
          f"minL1={r4_scs['primal_L1_min_eig_unscaled']:.2e} minZ1={r4_scs['dual_Z1_min_eig_unscaled']:.2e} t={r4_scs['solve_time_s']}s", flush=True)

    out["total_runtime_s"] = round(time.monotonic() - t_start, 3)
    with open(OUT_PATH, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2)
    print(f"Done in {out['total_runtime_s']}s. Wrote {OUT_PATH}", flush=True)


if __name__ == "__main__":
    main()
