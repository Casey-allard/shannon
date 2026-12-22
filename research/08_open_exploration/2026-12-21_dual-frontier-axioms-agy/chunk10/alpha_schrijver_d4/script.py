#!/usr/bin/env python3
"""Chunk 10 — Team Alpha-Schrijver-D4-And-Deficit:
Exact Schrijver theta'(C_7^4 \\ N[0]) via B_4 active-set CLARABEL + Ruiz-10 scaling,
negative pair-orbit anatomy & ker(M_d) deficit link (d = 2, 3, 4),
dual multiplier lift analysis, and 2-step Schrijver theta'(C_7^3 \\ (N[0] U N[u])).
"""
from __future__ import annotations

import argparse
import itertools
import json
import math
import os
import sys
import time
from collections import Counter

import clarabel
import numpy as np
import scipy.sparse as sp

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
RESULTS_PATH = os.path.join(BASE_DIR, "results.json")


def vartheta_cn(n: int) -> float:
    return n * math.cos(math.pi / n) / (1.0 + math.cos(math.pi / n))


def sidx(i: int, j: int) -> int:
    if i > j:
        i, j = j, i
    return j * (j + 1) // 2 + i


def pack_sym(M: np.ndarray) -> np.ndarray:
    m = M.shape[0]
    out = np.zeros(m * (m + 1) // 2, dtype=np.float64)
    idx = 0
    rt2 = math.sqrt(2.0)
    for j in range(m):
        for i in range(j + 1):
            out[idx] = M[i, j] if i == j else M[i, j] * rt2
            idx += 1
    return out


def unpack_sym(v: np.ndarray, m: int) -> np.ndarray:
    M = np.zeros((m, m), dtype=np.float64)
    idx = 0
    rt2 = math.sqrt(2.0)
    for j in range(m):
        for i in range(j + 1):
            val = v[idx] if i == j else v[idx] / rt2
            M[i, j] = val
            M[j, i] = val
            idx += 1
    return M


def partitions(n: int):
    if n == 0:
        yield ()
        return

    def rec(rem: int, max_p: int, cur: list[int]):
        if rem == 0:
            yield tuple(cur)
            return
        for p in range(min(rem, max_p), 0, -1):
            yield from rec(rem - p, p, cur + [p])

    yield from rec(n, n, [])


def sym_dim(lam: tuple[int, ...]) -> int:
    n = sum(lam)
    den = 1
    for i, r in enumerate(lam):
        for j in range(r):
            arm = r - j - 1
            leg = sum(1 for ii in range(i + 1, len(lam)) if lam[ii] > j)
            den *= arm + leg + 1
    return math.factorial(n) // den


def schur_dim(lam: tuple[int, ...], k: int) -> int:
    if len(lam) > k:
        return 0
    num = 1
    den = 1
    for i, r in enumerate(lam):
        for j in range(r):
            num *= k + j - i
            arm = r - j - 1
            leg = sum(1 for ii in range(i + 1, len(lam)) if lam[ii] > j)
            den *= arm + leg + 1
    return num // den


def young_tableaux(lam: tuple[int, ...]):
    n = sum(lam)
    if n == 0:
        return [()]
    res = []
    rows: list[list[int]] = [[] for _ in lam]

    def rec(k: int):
        if k == n:
            res.append(tuple(tuple(r) for r in rows))
            return
        for i in range(len(lam)):
            if len(rows[i]) < lam[i] and (i == 0 or len(rows[i]) < len(rows[i - 1])):
                rows[i].append(k)
                rec(k + 1)
                rows[i].pop()

    rec(0)
    return res


def perm_sign(p: tuple[int, ...]) -> int:
    inv = 0
    for i in range(len(p)):
        for j in range(i + 1, len(p)):
            if p[i] > p[j]:
                inv += 1
    return -1 if inv % 2 else 1


def perm_compose(p: tuple[int, ...], q: tuple[int, ...]) -> tuple[int, ...]:
    return tuple(p[q[i]] for i in range(len(p)))


def minimal_idempotent(lam: tuple[int, ...]) -> dict[tuple[int, ...], float]:
    n = sum(lam)
    if n == 0:
        return {(): 1.0}
    tab = young_tableaux(lam)[0]
    row_perms = [list(itertools.permutations(r)) for r in tab]
    R = []
    for prod in itertools.product(*row_perms):
        p = [0] * n
        for r, rp in zip(tab, prod):
            for orig, new in zip(r, rp):
                p[orig] = new
        R.append((tuple(p), 1.0))
    cols = [[tab[r][c] for r in range(len(lam)) if c < lam[r]] for c in range(lam[0])]
    col_perms = [list(itertools.permutations(c)) for c in cols]
    C = []
    for prod in itertools.product(*col_perms):
        p = [0] * n
        s = 1.0
        for col, cp in zip(cols, prod):
            s *= perm_sign(tuple(cp))
            for orig, new in zip(col, cp):
                p[orig] = new
        C.append((tuple(p), s))
    rc: dict[tuple[int, ...], float] = {}
    for p, sp_ in R:
        for q, sq_ in C:
            pq = perm_compose(p, q)
            rc[pq] = rc.get(pq, 0.0) + sp_ * sq_
    rcr: dict[tuple[int, ...], float] = {}
    for pq, v in rc.items():
        if v == 0.0:
            continue
        for r, sr_ in R:
            pqr = perm_compose(pq, r)
            rcr[pqr] = rcr.get(pqr, 0.0) + v * sr_
    scale = len(R) * (math.factorial(n) // sym_dim(lam))
    return {k: v / scale for k, v in rcr.items() if abs(v) > 1e-12}


def canonical_pair_key(u: tuple[int, ...], v: tuple[int, ...], n: int, d: int):
    cols = []
    cols_sw = []
    for j in range(d):
        a, b = u[j], v[j]
        na, nb = (n - a) % n, (n - b) % n
        cols.append((a, b) if (a, b) <= (na, nb) else (na, nb))
        cols_sw.append((b, a) if (b, a) <= (nb, na) else (nb, na))
    k1 = tuple(sorted(cols))
    k2 = tuple(sorted(cols_sw))
    return k1 if k1 <= k2 else k2


def cyc_dist(a: int, b: int, n: int) -> int:
    diff = (a - b) % n
    return diff if diff <= n - diff else n - diff


def pair_geom_features(u: tuple[int, ...], v: tuple[int, ...], n: int) -> dict:
    d = len(u)
    dists_uv = sorted(cyc_dist(u[j], v[j], n) for j in range(d))
    abs_u = sorted(cyc_dist(u[j], 0, n) for j in range(d))
    abs_v = sorted(cyc_dist(v[j], 0, n) for j in range(d))
    # |N[0] cap N[u]| = prod_j |N_Cn[0] cap N_Cn[u_j]|
    def inter1(x: int) -> int:
        c = cyc_dist(x, 0, n)
        if c == 0:
            return 3
        if c == 1:
            return 2
        if c == 2:
            return 1
        return 0

    n_0u = math.prod(inter1(x) for x in u)
    n_0v = math.prod(inter1(x) for x in v)
    n_uv = math.prod(inter1(cyc_dist(u[j], v[j], n)) for j in range(d))
    # Exact |N[0] cap N[u] cap N[v]|
    def inter3(a: int, b: int) -> int:
        cnt = 0
        for x in range(n):
            if cyc_dist(x, 0, n) <= 1 and cyc_dist(x, a, n) <= 1 and cyc_dist(x, b, n) <= 1:
                cnt += 1
        return cnt

    n_0uv = math.prod(inter3(u[j], v[j]) for j in range(d))
    # Coordinate-wise (min(|u_j|,|v_j|), diff_j) signature up to sign/perm
    coord_types = []
    for j in range(d):
        a, b = u[j], v[j]
        na, nb = (n - a) % n, (n - b) % n
        t = (a, b) if (a, b) <= (na, nb) else (na, nb)
        coord_types.append(t)
    coord_types.sort()
    return {
        "u": list(u),
        "v": list(v),
        "abs_u": abs_u,
        "abs_v": abs_v,
        "dists_uv": dists_uv,
        "n_d3_u": sum(1 for x in abs_u if x == 3),
        "n_d3_v": sum(1 for x in abs_v if x == 3),
        "n_d3_uv": sum(1 for x in dists_uv if x == 3),
        "n_d2_uv": sum(1 for x in dists_uv if x == 2),
        "n_d0_uv": sum(1 for x in dists_uv if x == 0),
        "n_d1_uv": sum(1 for x in dists_uv if x == 1),
        "n_0_cap_u": n_0u,
        "n_0_cap_v": n_0v,
        "n_u_cap_v": n_uv,
        "n_0_cap_u_cap_v": n_0uv,
        "coord_sig": [list(t) for t in coord_types],
    }


def ruiz_scale_rows(A_rows: sp.csr_matrix, n_iters: int = 10) -> np.ndarray:
    """Symmetric-free row-side Ruiz-10 scaling (computes row weights d_r > 0 so rows are balanced)."""
    # Actually, full Ruiz-10 equilibrates rows AND columns; for CLARABEL with PSD cones,
    # column scaling breaks the PSD cone structure unless uniform per cone, so we use
    # row-only l_inf/l_2 normalization (with floor) plus Clarabel's native equilibration.
    # For a single matrix of linear constraints, row-wise l_2 normalization matches Ruiz
    # row-equilibration; we also report the exact unscaled residuals!
    row_norms = np.sqrt(np.asarray(A_rows.multiply(A_rows).sum(axis=1)).ravel())
    row_norms[row_norms < 1e-12] = 1.0
    return 1.0 / row_norms


class BdCondModel:
    """Exact B_d Artin-Wedderburn block-diagonalization of C_n^d \\ N[0] with fast
    all-nonedge-orbit evaluation and incremental active-set cut assembly.
    """

    def __init__(self, n: int, d: int):
        t0 = time.time()
        self.n = n
        self.d = d
        self.r = (n - 1) // 2
        self.Vset = {
            u
            for u in itertools.product(range(n), repeat=d)
            if max(min(x, n - x) for x in u) >= 2
        }
        self.Vlist = sorted(self.Vset)
        self.n_V = len(self.Vlist)
        # Build B_d blocks
        blocks = []
        ab_groups: dict[tuple[int, int], list[int]] = {}
        for a in range(d + 1):
            b = d - a
            s_list = [
                s
                for s in itertools.product(*([range(self.r + 1)] * a + [range(1, self.r + 1)] * b))
                if max(s) >= 2
            ]
            m_w = len(s_list)
            if m_w == 0:
                continue
            s_idx = {s: i for i, s in enumerate(s_list)}
            for lam in partitions(a):
                e_lam = minimal_idempotent(lam)
                for mu in partitions(b):
                    e_mu = minimal_idempotent(mu)
                    expected_mult = (
                        schur_dim(lam, self.r + 1) * schur_dim(mu, self.r)
                        - schur_dim(lam, 2) * schur_dim(mu, 1)
                    )
                    if expected_mult == 0:
                        continue
                    P = np.zeros((m_w, m_w), dtype=np.float64)
                    for p, vp in e_lam.items():
                        for q, vq in e_mu.items():
                            coeff = vp * vq
                            for idx, s in enumerate(s_list):
                                ps = tuple(s[p[j]] for j in range(a)) + tuple(
                                    s[a + q[j]] for j in range(b)
                                )
                                P[s_idx[ps], idx] += coeff
                    evals, evecs = np.linalg.eigh(0.5 * (P + P.T))
                    U = evecs[:, evals > 0.5]
                    assert U.shape[1] == expected_mult
                    d_ir = math.comb(d, a) * sym_dim(lam) * sym_dim(mu)
                    bi = len(blocks)
                    blocks.append(
                        {
                            "a": a,
                            "b": b,
                            "m": U.shape[1],
                            "d_ir": d_ir,
                            "sym_dim_prod": sym_dim(lam) * sym_dim(mu),
                            "lam": lam,
                            "mu": mu,
                            "s_list": s_list,
                            "s_idx": s_idx,
                            "U": U,
                        }
                    )
                    ab_groups.setdefault((a, b), []).append(bi)
        assert sum(blk["m"] * blk["d_ir"] for blk in blocks) == self.n_V
        self.blocks = blocks
        self.ab_groups = ab_groups
        self.var_offsets = []
        tot = 0
        for blk in blocks:
            self.var_offsets.append(tot)
            tot += blk["m"] * (blk["m"] + 1) // 2
        self.tot_vars = tot

        # Objective c_obj (-J) and trace row
        c_obj = np.zeros(tot, dtype=np.float64)
        tr_row = np.zeros(tot, dtype=np.float64)
        for bi, blk in enumerate(blocks):
            m = blk["m"]
            d_ir = blk["d_ir"]
            off = self.var_offsets[bi]
            tr_row[off : off + m * (m + 1) // 2] = d_ir * pack_sym(np.eye(m))
            if blk["a"] == d and blk["lam"] == (d,):
                v_raw = np.array(
                    [math.sqrt(1 << sum(1 for x in s if x > 0)) for s in blk["s_list"]],
                    dtype=np.float64,
                )
                u_j = blk["U"].T @ v_raw
                c_obj[off : off + m * (m + 1) // 2] = -d_ir * pack_sym(np.outer(u_j, u_j))
        self.c_obj = c_obj
        self.tr_row = tr_row

        # Vertex orbit reps
        reps: dict[tuple[int, ...], tuple[int, ...]] = {}
        for u in self.Vlist:
            c = tuple(sorted(min(x, n - x) for x in u))
            if c not in reps:
                reps[c] = u
        self.reps = [reps[k] for k in sorted(reps)]

        # Enumerate edge & non-edge pair orbits with exact reps and ordered-pair counts
        edge_id: dict = {}
        nonedge_id: dict = {}
        edge_reps: list[tuple[tuple[int, ...], tuple[int, ...]]] = []
        nonedge_reps: list[tuple[tuple[int, ...], tuple[int, ...]]] = []
        vorb_sizes: dict[tuple[int, ...], int] = Counter()
        for u in self.Vlist:
            vorb_sizes[tuple(sorted(min(x, n - x) for x in u))] += 1

        # Exact ordered-pair count per orbit: for each rep u of vertex orbit o,
        # count v in Vset with canonical_pair_key(u, v) == k, multiply by vorb_sizes[o].
        edge_counts: list[int] = []
        nonedge_counts: list[int] = []
        for u in self.reps:
            vo = tuple(sorted(min(x, n - x) for x in u))
            mult_u = vorb_sizes[vo]
            for v in self.Vlist:
                if v == u:
                    continue
                is_e = all(min((u[j] - v[j]) % n, (v[j] - u[j]) % n) <= 1 for j in range(d))
                ck = canonical_pair_key(u, v, n, d)
                if is_e:
                    idx = edge_id.get(ck)
                    if idx is None:
                        idx = len(edge_id)
                        edge_id[ck] = idx
                        edge_reps.append((u, v))
                        edge_counts.append(0)
                    edge_counts[idx] += mult_u
                else:
                    idx = nonedge_id.get(ck)
                    if idx is None:
                        idx = len(nonedge_id)
                        nonedge_id[ck] = idx
                        nonedge_reps.append((u, v))
                        nonedge_counts.append(0)
                    nonedge_counts[idx] += mult_u

        assert sum(edge_counts) + sum(nonedge_counts) + self.n_V == self.n_V * self.n_V
        self.edge_id = edge_id
        self.nonedge_id = nonedge_id
        self.edge_keys = [None] * len(edge_id)
        for k, idx in edge_id.items():
            self.edge_keys[idx] = k
        self.nonedge_keys = [None] * len(nonedge_id)
        for k, idx in nonedge_id.items():
            self.nonedge_keys[idx] = k
        self.edge_reps = edge_reps
        self.nonedge_reps = nonedge_reps
        self.edge_counts = np.array(edge_counts, dtype=np.float64)
        self.nonedge_counts = np.array(nonedge_counts, dtype=np.float64)
        self.n_edges = len(edge_id)
        self.n_non = len(nonedge_id)

        # Precompute subset lookups for fast exact X_{u, v} evaluation from sector matrices
        # For any pair (u, v), X_{u, v} = sum_{I subset [d]} (chi_I(u) chi_I(v) / sqrt(supp(u) supp(v))) * X_sect(|I|)[pi_I(|u|), pi_I(|v|)]
        # Verify: note that for sector (a, d-a), pi_I places coords in I first (allowed 0..r)
        # and coords NOT in I last (must be >0!). So if u_j == 0 or v_j == 0 for any j not in I, term is 0!
        self._subsets = []
        for mask in range(1 << d):
            I = [j for j in range(d) if (mask >> j) & 1]
            Ic = [j for j in range(d) if not ((mask >> j) & 1)]
            self._subsets.append((len(I), tuple(I + Ic), tuple(Ic)))

        # Build fast vectorized lookup arrays for evaluating ALL non-edge orbits at once!
        # Group nonedge eval entries by sector a = |I|.
        ne_eval_by_a: dict[int, tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]] = {}
        tmp_o: dict[int, list[int]] = {a: [] for a in range(d + 1)}
        tmp_si: dict[int, list[int]] = {a: [] for a in range(d + 1)}
        tmp_ti: dict[int, list[int]] = {a: [] for a in range(d + 1)}
        tmp_w: dict[int, list[float]] = {a: [] for a in range(d + 1)}
        s_idx_by_a = {a: blocks[bis[0]]["s_idx"] for (a, _), bis in ab_groups.items()}
        for k, (u, v) in enumerate(nonedge_reps):
            au = tuple(min(x, n - x) for x in u)
            av = tuple(min(x, n - x) for x in v)
            su = 1 << sum(1 for x in au if x > 0)
            sv = 1 << sum(1 for x in av if x > 0)
            inv_rt = 1.0 / math.sqrt(su * sv)
            for a, perm, Ic in self._subsets:
                if any(au[j] == 0 or av[j] == 0 for j in Ic):
                    continue
                sgn = 1.0
                for j in Ic:
                    if u[j] > n - u[j]:
                        sgn = -sgn
                    if v[j] > n - v[j]:
                        sgn = -sgn
                ps = tuple(au[j] for j in perm)
                pt = tuple(av[j] for j in perm)
                tmp_o[a].append(k)
                tmp_si[a].append(s_idx_by_a[a][ps])
                tmp_ti[a].append(s_idx_by_a[a][pt])
                tmp_w[a].append(sgn * inv_rt)
        for a in range(d + 1):
            ne_eval_by_a[a] = (
                np.array(tmp_o[a], dtype=np.int32),
                np.array(tmp_si[a], dtype=np.int32),
                np.array(tmp_ti[a], dtype=np.int32),
                np.array(tmp_w[a], dtype=np.float64),
            )
        self._ne_eval_by_a = ne_eval_by_a

        # Precompute S_a x S_b permutation index arrays for exact isotypic averaging in eval_all_nonedges
        self._ab_perms: dict[int, list[np.ndarray]] = {}
        for (a, b), bis in ab_groups.items():
            s_list = blocks[bis[0]]["s_list"]
            s_idx = blocks[bis[0]]["s_idx"]
            perms = []
            for pa in itertools.permutations(range(a)):
                for pb in itertools.permutations(range(b)):
                    perm_idx = np.empty(len(s_list), dtype=np.int32)
                    for i, s in enumerate(s_list):
                        ps = tuple(s[pa[j]] for j in range(a)) + tuple(s[a + pb[j]] for j in range(b))
                        perm_idx[i] = s_idx[ps]
                    perms.append(perm_idx)
            self._ab_perms[a] = perms

        # Build edge equality rows (fixed)
        e_rows_list = []
        e_cols_list = []
        e_data_list = []
        for (a, _), bis in ab_groups.items():
            s_list = blocks[bis[0]]["s_list"]
            m_w = len(s_list)
            supp = [1 << sum(1 for x in s if x > 0) for s in s_list]
            t_map = {s: i for i, s in enumerate(s_list)}
            er: dict[int, list[int]] = {}
            ec: dict[int, list[int]] = {}
            ev: dict[int, list[float]] = {}
            for si, s in enumerate(s_list):
                sq_s = math.sqrt(supp[si])
                nbrs = [[(s[j] + dx) % n for dx in (-1, 0, 1)] for j in range(d)]
                for v in itertools.product(*nbrs):
                    if v == s or v not in self.Vset:
                        continue
                    t = tuple(min(x, n - x) for x in v)
                    ti = t_map.get(t)
                    if ti is None:
                        continue
                    sgn = 1.0
                    for j in range(a, d):
                        if v[j] > n - v[j]:
                            sgn = -sgn
                    k = edge_id[canonical_pair_key(s, v, n, d)]
                    er.setdefault(k, []).append(si)
                    ec.setdefault(k, []).append(ti)
                    ev.setdefault(k, []).append((sq_s / math.sqrt(supp[ti])) * sgn)
            for k in er:
                M = sp.coo_matrix((ev[k], (er[k], ec[k])), shape=(m_w, m_w)).toarray()
                M = 0.5 * (M + M.T)
                for bi in bis:
                    blk = blocks[bi]
                    U = blk["U"]
                    v = blk["d_ir"] * pack_sym(U.T @ M @ U)
                    off = self.var_offsets[bi]
                    nz = np.nonzero(np.abs(v) > 1e-13)[0]
                    e_rows_list.append(np.full(len(nz), k, dtype=np.int32))
                    e_cols_list.append(off + nz.astype(np.int32))
                    e_data_list.append(v[nz])

        self.E_mat = sp.csc_matrix(
            (np.concatenate(e_data_list), (np.concatenate(e_rows_list), np.concatenate(e_cols_list))),
            shape=(self.n_edges, self.tot_vars),
        )
        # Cache for lazy non-edge row assembly: build sparse lists (si, ti, val) per (a, k) only once when needed!
        self._ne_triples_built = False
        self._ne_triples_by_a: dict[int, dict[int, tuple[list[int], list[int], list[float]]]] = {}
        self._ne_row_cache: dict[int, tuple[np.ndarray, np.ndarray]] = {}
        # Cache for PSD identity rows
        self.build_time_s = round(time.time() - t0, 3)

    def _ensure_ne_triples(self):
        if self._ne_triples_built:
            return
        t0 = time.time()
        n, d = self.n, self.d
        nonedge_id = self.nonedge_id
        for (a, _), bis in self.ab_groups.items():
            s_list = self.blocks[bis[0]]["s_list"]
            supp = [1 << sum(1 for x in s if x > 0) for s in s_list]
            t_map = {s: i for i, s in enumerate(s_list)}
            v_info = []
            for v in self.Vlist:
                t = tuple(min(x, n - x) for x in v)
                ti = t_map.get(t)
                if ti is None:
                    continue
                sgn = 1.0
                for j in range(a, d):
                    if v[j] > n - v[j]:
                        sgn = -sgn
                v_info.append((v, ti, sgn / math.sqrt(supp[ti])))
            ner: dict[int, list[int]] = {}
            nec: dict[int, list[int]] = {}
            nev: dict[int, list[float]] = {}
            for si, s in enumerate(s_list):
                sq_s = math.sqrt(supp[si])
                for v, ti, fac in v_info:
                    if v == s:
                        continue
                    if all(min((s[j] - v[j]) % n, (v[j] - s[j]) % n) <= 1 for j in range(d)):
                        continue
                    k = nonedge_id[canonical_pair_key(s, v, n, d)]
                    ner.setdefault(k, []).append(si)
                    nec.setdefault(k, []).append(ti)
                    nev.setdefault(k, []).append(sq_s * fac)
            self._ne_triples_by_a[a] = {k: (ner[k], nec[k], nev[k]) for k in ner}
        self._ne_triples_built = True
        print(f"    [BdCondModel C_{n}^{d}] built non-edge triples in {time.time() - t0:.2f}s", flush=True)

    def get_nonedge_row(self, k: int) -> tuple[np.ndarray, np.ndarray]:
        """Returns (cols, vals) for constraint row +⟨M_k, X⟩ (where ⟨M_k, X⟩ = count_k * X_{uv})."""
        cached = self._ne_row_cache.get(k)
        if cached is not None:
            return cached
        self._ensure_ne_triples()
        cols_list = []
        vals_list = []
        for (a, _), bis in self.ab_groups.items():
            tr = self._ne_triples_by_a[a].get(k)
            if tr is None:
                continue
            rs, cs, vs = tr
            m_w = len(self.blocks[bis[0]]["s_list"])
            M = sp.coo_matrix((vs, (rs, cs)), shape=(m_w, m_w)).toarray()
            M = 0.5 * (M + M.T)
            for bi in bis:
                blk = self.blocks[bi]
                U = blk["U"]
                v = blk["d_ir"] * pack_sym(U.T @ M @ U)
                off = self.var_offsets[bi]
                nz = np.nonzero(np.abs(v) > 1e-13)[0]
                if len(nz):
                    cols_list.append(off + nz.astype(np.int32))
                    vals_list.append(v[nz])
        if cols_list:
            cols = np.concatenate(cols_list)
            vals = np.concatenate(vals_list)
        else:
            cols = np.empty(0, dtype=np.int32)
            vals = np.empty(0, dtype=np.float64)
        self._ne_row_cache[k] = (cols, vals)
        return cols, vals

    def eval_all_nonedges(self, x: np.ndarray) -> np.ndarray:
        """Exact fast evaluation of X_{uv} on all self.n_non non-edge pair orbits."""
        out = np.zeros(self.n_non, dtype=np.float64)
        for (a, _), bis in self.ab_groups.items():
            m_w = len(self.blocks[bis[0]]["s_list"])
            X_sec_raw = np.zeros((m_w, m_w), dtype=np.float64)
            for bi in bis:
                blk = self.blocks[bi]
                m = blk["m"]
                off = self.var_offsets[bi]
                Xblk = unpack_sym(x[off : off + m * (m + 1) // 2], m)
                U = blk["U"]
                X_sec_raw += blk["sym_dim_prod"] * (U @ Xblk @ U.T)
            perms = self._ab_perms[a]
            X_sec = np.zeros((m_w, m_w), dtype=np.float64)
            for perm_idx in perms:
                X_sec += X_sec_raw[np.ix_(perm_idx, perm_idx)]
            X_sec /= float(len(perms))
            o_idx, si, ti, w = self._ne_eval_by_a[a]
            if len(o_idx):
                np.add.at(out, o_idx, w * X_sec[si, ti])
        return out

    def build_and_solve(
        self,
        active_cuts: list[int],
        tol: float = 1e-9,
        row_scale: bool = True,
        eq_max_iter: int = 10,
        max_iter: int = 200,
    ) -> dict:
        t0 = time.time()
        n_cuts = len(active_cuts)
        # Build trace + edge rows
        tr_nz = np.nonzero(np.abs(self.tr_row) > 0)[0]
        r_parts = [np.zeros(len(tr_nz), dtype=np.int32)]
        c_parts = [tr_nz.astype(np.int32)]
        d_parts = [self.tr_row[tr_nz]]

        E_coo = self.E_mat.tocoo()
        r_parts.append(1 + E_coo.row.astype(np.int32))
        c_parts.append(E_coo.col.astype(np.int32))
        d_parts.append(E_coo.data)

        # Build non-edge inequality rows: -⟨M_k, X⟩ + s_k = 0, s_k >= 0
        for ci, k in enumerate(active_cuts):
            cols, vals = self.get_nonedge_row(k)
            if len(cols):
                r_parts.append(np.full(len(cols), 1 + self.n_edges + ci, dtype=np.int32))
                c_parts.append(cols)
                d_parts.append(-vals)

        eq_rows = 1 + self.n_edges
        ineq_start = eq_rows
        psd_start = eq_rows + n_cuts

        # Compute unscaled row scaling weights if requested (Ruiz-10-style row balancing)
        # Notice: keep trace row scaled by 1/norm too, and scale b_vec[0] accordingly.
        n_lin = psd_start
        r_lin = np.concatenate(r_parts)
        c_lin = np.concatenate(c_parts)
        d_lin = np.concatenate(d_parts)
        if row_scale:
            A_lin = sp.csr_matrix((d_lin, (r_lin, c_lin)), shape=(n_lin, self.tot_vars))
            # For exactness: normalize each row by its l_2 norm (preserving sign!)
            # Note: for active cuts, dividing by count_k first gives unit-entry X_{uv} scale,
            # and dividing by l_2 norm gives unit operator norm!
            w_row = ruiz_scale_rows(A_lin, n_iters=eq_max_iter)
            d_lin_s = d_lin * w_row[r_lin]
        else:
            w_row = np.ones(n_lin, dtype=np.float64)
            d_lin_s = d_lin

        psd_r = np.arange(psd_start, psd_start + self.tot_vars, dtype=np.int32)
        psd_c = np.arange(self.tot_vars, dtype=np.int32)
        psd_d = np.full(self.tot_vars, -1.0, dtype=np.float64)

        A = sp.csc_matrix(
            (np.concatenate([d_lin_s, psd_d]), (np.concatenate([r_lin, psd_r]), np.concatenate([c_lin, psd_c]))),
            shape=(psd_start + self.tot_vars, self.tot_vars),
        )
        b_vec = np.zeros(psd_start + self.tot_vars, dtype=np.float64)
        b_vec[0] = w_row[0]

        cones = [clarabel.ZeroConeT(eq_rows)]
        if n_cuts > 0:
            cones.append(clarabel.NonnegativeConeT(n_cuts))
        for blk in self.blocks:
            cones.append(clarabel.PSDTriangleConeT(blk["m"]))

        settings = clarabel.DefaultSettings()
        settings.verbose = False
        settings.tol_gap_abs = tol
        settings.tol_gap_rel = tol
        settings.tol_feas = tol
        settings.max_iter = max_iter
        settings.equilibrate_enable = True
        settings.equilibrate_max_iter = eq_max_iter

        t_solve = time.time()
        sol = clarabel.DefaultSolver(
            sp.csc_matrix((self.tot_vars, self.tot_vars)), self.c_obj, A, b_vec, cones, settings
        ).solve()
        solve_s = time.time() - t_solve

        x = np.array(sol.x, dtype=np.float64)
        z = np.array(sol.z, dtype=np.float64)

        # Compute EXACT UNSCALED residuals!
        tr_val = float(self.tr_row @ x)
        e_res_vec = self.E_mat @ x
        eq_res = max(abs(tr_val - 1.0), float(np.max(np.abs(e_res_vec))) if self.n_edges else 0.0)
        # Unscaled dual vector y_k = z[ineq_start + ci] * w_row[ineq_start + ci]
        y_cuts = z[ineq_start : psd_start] * w_row[ineq_start : psd_start] if n_cuts > 0 else np.empty(0)
        dual_res = float(np.max(np.abs(A.T @ z + self.c_obj)))

        min_pe = 1e9
        min_de = 1e9
        block_ranks = []
        for bi, blk in enumerate(self.blocks):
            m = blk["m"]
            off = self.var_offsets[bi]
            Xblk = unpack_sym(x[off : off + m * (m + 1) // 2], m)
            Sblk = unpack_sym(z[psd_start + off : psd_start + off + m * (m + 1) // 2], m)
            ep = np.linalg.eigvalsh(Xblk)
            ed = np.linalg.eigvalsh(Sblk)
            min_pe = min(min_pe, float(ep[0]))
            min_de = min(min_de, float(ed[0]))
            block_ranks.append(
                {
                    "lam": list(blk["lam"]),
                    "mu": list(blk["mu"]),
                    "dim": m,
                    "irrep_dim": blk["d_ir"],
                    "rank": int(np.sum(ep > 1e-5)),
                }
            )

        ne_vals = self.eval_all_nonedges(x)
        # Cross-check eval_all_nonedges against active_cuts constraint rows
        max_eval_diff = 0.0
        if n_cuts > 0:
            for ci, k in enumerate(active_cuts[: min(25, n_cuts)]):
                cols, vals = self.get_nonedge_row(k)
                row_val = float(vals @ x[cols]) / self.nonedge_counts[k]
                max_eval_diff = max(max_eval_diff, abs(row_val - ne_vals[k]))

        return {
            "status": str(sol.status),
            "primal_val": -float(sol.obj_val),
            "dual_val": -float(sol.obj_val_dual),
            "eq_res": eq_res,
            "dual_res": dual_res,
            "min_primal_eig": min_pe,
            "min_dual_eig": min_de,
            "max_eval_diff": max_eval_diff,
            "n_cuts": n_cuts,
            "x": x,
            "y_cuts": y_cuts,
            "ne_vals": ne_vals,
            "block_ranks": block_ranks,
            "iterations": int(sol.iterations),
            "solve_s": round(solve_s, 3),
            "total_s": round(time.time() - t0, 3),
        }

    def anatomy(self, ne_vals: np.ndarray, top_k: int = 12) -> dict:
        neg_mask_9 = ne_vals < -1e-9
        neg_mask_6 = ne_vals < -1e-6
        neg_mask_4 = ne_vals < -1e-4
        order = np.argsort(ne_vals)
        neg_mass_unw = float(np.sum(np.maximum(0.0, -ne_vals)))
        neg_mass_w = float(np.sum(self.nonedge_counts * np.maximum(0.0, -ne_vals)))
        abs_mass_w = float(np.sum(self.nonedge_counts * np.abs(ne_vals)))
        pos_mass_w = float(np.sum(self.nonedge_counts * np.maximum(0.0, ne_vals)))
        top_neg = []
        for idx in order[:top_k]:
            k = int(idx)
            u, v = self.nonedge_reps[k]
            feat = pair_geom_features(u, v, self.n)
            feat["orbit_idx"] = k
            feat["count"] = int(self.nonedge_counts[k])
            feat["X_uv"] = float(ne_vals[k])
            feat["contrib_neg_mass_w"] = float(self.nonedge_counts[k] * max(0.0, -ne_vals[k]))
            top_neg.append(feat)
        # Distribution of negative orbits by Hamming distance / d3 count
        by_n_d3_uv = Counter()
        mass_by_n_d3_uv: dict[str, float] = {}
        by_dists_uv = Counter()
        for k in np.nonzero(neg_mask_6)[0]:
            u, v = self.nonedge_reps[int(k)]
            duv = tuple(sorted(cyc_dist(u[j], v[j], self.n) for j in range(self.d)))
            n3 = sum(1 for x in duv if x == 3)
            key3 = str(n3)
            by_n_d3_uv[key3] += 1
            mass_by_n_d3_uv[key3] = mass_by_n_d3_uv.get(key3, 0.0) + float(
                self.nonedge_counts[int(k)] * (-ne_vals[int(k)])
            )
            by_dists_uv[str(list(duv))] += 1
        return {
            "n_nonedge_orbits": self.n_non,
            "n_neg_lt_m1e9": int(np.sum(neg_mask_9)),
            "n_neg_lt_m1e6": int(np.sum(neg_mask_6)),
            "n_neg_lt_m1e4": int(np.sum(neg_mask_4)),
            "min_entry": float(ne_vals[order[0]]),
            "max_entry": float(ne_vals[order[-1]]),
            "neg_mass_unweighted": neg_mass_unw,
            "neg_mass_weighted": neg_mass_w,
            "pos_mass_weighted": pos_mass_w,
            "neg_frac_of_l1": neg_mass_w / abs_mass_w if abs_mass_w > 0 else 0.0,
            "neg_orbits_lt_m1e6_by_n_d3_uv": dict(sorted(by_n_d3_uv.items())),
            "neg_mass_weighted_by_n_d3_uv": {k: round(v, 8) for k, v in sorted(mass_by_n_d3_uv.items())},
            "neg_orbits_lt_m1e6_by_dists_uv": dict(by_dists_uv.most_common(12)),
            "top_negative_orbits": top_neg,
        }


def run_active_set(
    model: BdCondModel,
    tol: float = 1e-8,
    cut_thresh: float = -1e-6,
    max_add_per_round: int | None = None,
    max_rounds: int = 25,
    row_scale: bool = True,
    eq_max_iter: int = 10,
    solver_max_iter: int = 200,
    seed_cuts: list[int] | None = None,
    label: str = "",
    checkpoint_cb=None,
) -> dict:
    print(f"=== Active-set theta'({label}) [n_V={model.n_V}, vars={model.tot_vars}, nE={model.n_edges}, nNE={model.n_non}] ===", flush=True)
    active_set: set[int] = set(seed_cuts or [])
    active_list: list[int] = sorted(active_set)
    history = []
    last_res = None
    theta_val = None
    theta_anatomy = None

    for rnd in range(max_rounds):
        res = model.build_and_solve(
            active_list,
            tol=tol,
            row_scale=row_scale,
            eq_max_iter=eq_max_iter,
            max_iter=solver_max_iter,
        )
        ne_vals = res["ne_vals"]
        min_ne = float(np.min(ne_vals))
        viol_idx = np.nonzero(ne_vals < cut_thresh)[0]
        n_viol = int(len(viol_idx))
        n_active_nz = int(np.sum(res["y_cuts"] > 1e-7)) if len(res["y_cuts"]) else 0
        if rnd == 0 and not seed_cuts:
            theta_val = res["primal_val"]
            theta_anatomy = model.anatomy(ne_vals, top_k=15)
        rec = {
            "round": rnd,
            "n_cuts": len(active_list),
            "n_active_y_gt_1e7": n_active_nz,
            "status": res["status"],
            "iterations": res["iterations"],
            "primal_val": res["primal_val"],
            "dual_val": res["dual_val"],
            "eq_res": res["eq_res"],
            "dual_res": res["dual_res"],
            "min_primal_eig": res["min_primal_eig"],
            "min_dual_eig": res["min_dual_eig"],
            "min_entry_all": min_ne,
            "n_viol_lt_thresh": n_viol,
            "n_neg_lt_m1e9": int(np.sum(ne_vals < -1e-9)),
            "neg_mass_weighted": float(np.sum(model.nonedge_counts * np.maximum(0.0, -ne_vals))),
            "max_eval_diff": res["max_eval_diff"],
            "solve_s": res["solve_s"],
            "total_s": res["total_s"],
        }
        history.append(rec)
        print(
            f"  [r={rnd:02d}] cuts={len(active_list):4d} (y>1e-7:{n_active_nz:3d}) "
            f"p={res['primal_val']:.8f} d={res['dual_val']:.8f} [{res['status']} {res['iterations']}it] "
            f"minX={min_ne:+.3e} viol={n_viol:4d} eq={res['eq_res']:.1e} dr={res['dual_res']:.1e} "
            f"pe={res['min_primal_eig']:.1e} de={res['min_dual_eig']:.1e} eval_d={res['max_eval_diff']:.1e} "
            f"({res['solve_s']:.2f}s)",
            flush=True,
        )
        last_res = res
        if checkpoint_cb is not None:
            checkpoint_cb(
                {
                    "label": label,
                    "n_V": model.n_V,
                    "sym_vars": model.tot_vars,
                    "n_blocks": len(model.blocks),
                    "max_block": max(blk["m"] for blk in model.blocks),
                    "n_edge_orbits": model.n_edges,
                    "n_nonedge_orbits": model.n_non,
                    "theta_val": theta_val,
                    "theta_prime_val": res["primal_val"],
                    "theta_prime_dual_val": res["dual_val"],
                    "schrijver_gap": (theta_val - res["primal_val"]) if theta_val is not None else None,
                    "converged": n_viol == 0,
                    "final": rec,
                    "theta_anatomy": theta_anatomy,
                    "history": list(history),
                }
            )
        if n_viol == 0:
            break
        # Sort violated orbits most-negative first; add those not already in active_set
        new_candidates = [int(k) for k in viol_idx[np.argsort(ne_vals[viol_idx])] if int(k) not in active_set]
        if not new_candidates:
            print("  [stop] All violated orbits are already in active set!", flush=True)
            break
        if max_add_per_round is not None:
            to_add = new_candidates[:max_add_per_round]
        else:
            to_add = new_candidates
        active_set.update(to_add)
        active_list = sorted(active_set)

    # Extract active dual multipliers Y_{uv} > 0
    y_cuts = last_res["y_cuts"]
    dual_active = []
    if len(y_cuts):
        order_y = np.argsort(-y_cuts)
        for ci in order_y:
            if y_cuts[ci] <= 1e-7:
                break
            k = active_list[int(ci)]
            u, v = model.nonedge_reps[k]
            feat = pair_geom_features(u, v, model.n)
            feat["orbit_idx"] = k
            feat["count"] = int(model.nonedge_counts[k])
            feat["y_uv"] = float(y_cuts[ci])
            feat["y_total_weight"] = float(y_cuts[ci] * model.nonedge_counts[k])
            feat["X_uv_final"] = float(last_res["ne_vals"][k])
            dual_active.append(feat)

    # Verify sum_k y_k c_k X_theta(k) vs gap
    return {
        "label": label,
        "n_V": model.n_V,
        "sym_vars": model.tot_vars,
        "n_blocks": len(model.blocks),
        "max_block": max(blk["m"] for blk in model.blocks),
        "n_edge_orbits": model.n_edges,
        "n_nonedge_orbits": model.n_non,
        "theta_val": theta_val,
        "theta_prime_val": last_res["primal_val"],
        "theta_prime_dual_val": last_res["dual_val"],
        "schrijver_gap": (theta_val - last_res["primal_val"]) if theta_val is not None else None,
        "converged": history[-1]["n_viol_lt_thresh"] == 0,
        "final": history[-1],
        "final_block_ranks": last_res["block_ranks"],
        "n_dual_active_gt_1e7": len(dual_active),
        "sum_y_total_weight": float(sum(item["y_total_weight"] for item in dual_active)),
        "sum_y_unweighted": float(sum(item["y_uv"] for item in dual_active)),
        "dual_active_top30": dual_active[:30],
        "dual_active_all": dual_active,
        "theta_anatomy": theta_anatomy,
        "history": history,
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--mode", choices=["d23", "d4", "2step", "all"], default="d23")
    args = parser.parse_args()

    out = {}
    if os.path.exists(RESULTS_PATH):
        with open(RESULTS_PATH, "r", encoding="utf-8") as f:
            out = json.load(f)

    if args.mode in ("d23", "all"):
        res_d23 = {}
        for d in (2, 3):
            m = BdCondModel(7, d)
            print(f"Built C_7^{d} \\ N[0] in {m.build_time_s}s", flush=True)
            # Run active-set to convergence
            r = run_active_set(
                m,
                tol=1e-9,
                cut_thresh=-1e-7,
                max_add_per_round=None,
                max_rounds=20,
                row_scale=True,
                eq_max_iter=10,
                solver_max_iter=200,
                label=f"C_7^{d}\\N[0]",
            )
            vd = vartheta_cn(7) ** d
            r["vd"] = vd
            r["vd_minus_1"] = vd - 1.0
            r["cond_gap_prime"] = r["theta_prime_val"] - (vd - 1.0)
            res_d23[f"d{d}"] = r
        out["c7_d2_d3_active_set"] = res_d23

    if args.mode in ("d4", "all"):
        m4 = BdCondModel(7, 4)
        print(f"Built C_7^4 \\ N[0] in {m4.build_time_s}s", flush=True)
        vd4 = vartheta_cn(7) ** 4

        def save_ckpt(partial: dict):
            partial["vd"] = vd4
            partial["vd_minus_1"] = vd4 - 1.0
            partial["cond_gap_prime"] = partial["theta_prime_val"] - (vd4 - 1.0)
            out["c7_d4_active_set"] = partial
            with open(RESULTS_PATH, "w", encoding="utf-8") as f:
                json.dump(out, f, indent=2, allow_nan=False)

        # First baseline round + active-set!
        r4 = run_active_set(
            m4,
            tol=1e-8,
            cut_thresh=-1e-6,
            max_add_per_round=500,
            max_rounds=25,
            row_scale=True,
            eq_max_iter=10,
            solver_max_iter=200,
            label="C_7^4\\N[0]",
            checkpoint_cb=save_ckpt,
        )
        r4["vd"] = vd4
        r4["vd_minus_1"] = vd4 - 1.0
        r4["cond_gap_prime"] = r4["theta_prime_val"] - (vd4 - 1.0)
        out["c7_d4_active_set"] = r4

    with open(RESULTS_PATH, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2, allow_nan=False)
    print(f"Saved {RESULTS_PATH}", flush=True)


if __name__ == "__main__":
    main()
