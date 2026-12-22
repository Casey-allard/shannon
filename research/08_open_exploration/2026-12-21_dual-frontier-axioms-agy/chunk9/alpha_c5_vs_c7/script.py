#!/usr/bin/env python3
"""Chunk 9 — Team Alpha-Beyond-Local-And-Q: C_5 vs C_7 Symmetry-Breaking Diagnostic.

Computes exact, dual-verified mathematical invariants separating C_7^{box d} from C_5^{box d}:
  1. Conditional-graph Lovasz theta(C_n^d \\ N[0]) and Schrijver theta'(C_n^d \\ N[0]) for
     n in {5, 7}, d = 1..4 via exact B_d Artin-Wedderburn block-diagonalization (CLARABEL),
     raw full-graph cross-checks, 2-step conditioning C_n^d \\ (N[0] U N[u]), and exact
     1-step Lovasz-Schrijver N_+ / N_+' bounds.
  2. Exact Lovasz optimal-face F_lov(C_n^d) and F_lov'(C_n^d) geometry: ker(M_d) dimension
     deficit (5^d - 3^d on C_7 vs exact 0 on C_5), full non-symmetric (QR-dedup), circulant,
     and B_d-circulant affine dimensions, extreme points, shifted-clique RLT scaling,
     Parrilo K^(1) theta^(1) bounds, induced C_5/C_7 Horn copositive tests, C_5-freeness of
     C_7^{1,2} vs explicit induced C_5 in C_7^3, and exact CP_N verification on C_5^{2,4}.
  3. Exact Korner graph entropy H_VP / H_TH / H_TH' (CLARABEL ExpCone + PSDTriangleCone) on
     C_5, C_7, C_7_bar, C_5^2, C_7^2, C_7 x C_7_bar, Simonyi splitting defect, and exact
     neighborhood-intersection spectrum |N[0] cap N[u]| for real seeds vs s_d / q_3.
"""
from __future__ import annotations

import itertools
import json
import math
import os
import sys
import time
from collections import Counter

import clarabel
import numpy as np
import scipy.linalg as la
import scipy.optimize as opt
import scipy.sparse as sp

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.abspath(os.path.join(BASE_DIR, "..", "..", "..", "..", ".."))
sys.path.insert(0, os.path.join(REPO_ROOT, "scripts"))

from calibration_suite import (  # noqa: E402
    build_complement,
    build_cycle,
    c5_nonlinear_keyed_flat_4d,
    strong_product,
)

SEED_C7_D3 = os.path.join(
    REPO_ROOT,
    "research",
    "08_open_exploration",
    "2026-12-19_discrete-torsion-flux-lp",
    "checks",
    "seed_C7_d3_M33.txt",
)
SEED_C7_D4 = os.path.join(
    REPO_ROOT,
    "research",
    "08_open_exploration",
    "2026-12-21_144agent-lower-and-quantum-breakthrough",
    "seeds",
    "d4_M108.txt",
)
SEED_C7_D5 = os.path.join(
    REPO_ROOT,
    "research",
    "08_open_exploration",
    "2026-12-21_144agent-lower-and-quantum-breakthrough",
    "seeds",
    "d5_M367.txt",
)


# ---------------------------------------------------------------------------
# Helpers: symmetric packing, B_d representation theory, raw & block SDP
# ---------------------------------------------------------------------------


def vartheta_cn(n: int) -> float:
    return n * math.cos(math.pi / n) / (1.0 + math.cos(math.pi / n))


def sidx(i: int, j: int) -> int:
    if i > j:
        i, j = j, i
    return j * (j + 1) // 2 + i


def pack_sym(M: np.ndarray) -> np.ndarray:
    m = M.shape[0]
    out = np.zeros(m * (m + 1) // 2, dtype=float)
    idx = 0
    rt2 = math.sqrt(2.0)
    for j in range(m):
        for i in range(j + 1):
            out[idx] = M[i, j] if i == j else M[i, j] * rt2
            idx += 1
    return out


def unpack_sym(v: np.ndarray, m: int) -> np.ndarray:
    M = np.zeros((m, m), dtype=float)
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
    """Self-adjoint rank-1 minimal idempotent e_lam in R[S_n] for Young diagram lam."""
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


def build_bd_blocks(n: int, d: int, include_nonedges: bool = False):
    r = (n - 1) // 2
    Vset = {
        u
        for u in itertools.product(range(n), repeat=d)
        if max(min(x, n - x) for x in u) >= 2
    }
    blocks = []
    for a in range(d + 1):
        b = d - a
        s_list = [
            s
            for s in itertools.product(*([range(r + 1)] * a + [range(1, r + 1)] * b))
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
                    schur_dim(lam, r + 1) * schur_dim(mu, r)
                    - schur_dim(lam, 2) * schur_dim(mu, 1)
                )
                if expected_mult == 0:
                    continue
                P = np.zeros((m_w, m_w), dtype=float)
                for p, vp in e_lam.items():
                    for q, vq in e_mu.items():
                        coeff = vp * vq
                        for idx, s in enumerate(s_list):
                            ps = tuple(s[p[j]] for j in range(a)) + tuple(
                                s[a + q[j]] for j in range(b)
                            )
                            P[s_idx[ps], idx] += coeff
                evals, evecs = np.linalg.eigh(0.5 * (P + P.T))
                keep = evals > 0.5
                U = evecs[:, keep]
                assert U.shape[1] == expected_mult
                d_ir = math.comb(d, a) * sym_dim(lam) * sym_dim(mu)
                blocks.append((a, b, U.shape[1], d_ir, lam, mu, s_list, s_idx, U))

    assert sum(blk[2] * blk[3] for blk in blocks) == len(Vset)
    reps: dict[tuple[int, ...], tuple[int, ...]] = {}
    for u in Vset:
        c = tuple(sorted(min(x, n - x) for x in u))
        if c not in reps:
            reps[c] = u
    edge_id: dict = {}
    nonedge_id: dict = {}
    for u in reps.values():
        if not include_nonedges:
            nbrs = [[(u[j] + dx) % n for dx in (-1, 0, 1)] for j in range(d)]
            for v in itertools.product(*nbrs):
                if v == u or v not in Vset:
                    continue
                k = canonical_pair_key(u, v, n, d)
                if k not in edge_id:
                    edge_id[k] = len(edge_id)
        else:
            for v in Vset:
                if v == u:
                    continue
                is_e = all(min((u[j] - v[j]) % n, (v[j] - u[j]) % n) <= 1 for j in range(d))
                k = canonical_pair_key(u, v, n, d)
                if is_e:
                    if k not in edge_id:
                        edge_id[k] = len(edge_id)
                else:
                    if k not in nonedge_id:
                        nonedge_id[k] = len(nonedge_id)
    return Vset, blocks, edge_id, nonedge_id


def solve_vartheta_bd(n: int, d: int, schrijver: bool = False) -> dict:
    t0 = time.time()
    Vset, blocks, edge_id, nonedge_id = build_bd_blocks(n, d, include_nonedges=schrijver)
    var_offsets = []
    tot_vars = 0
    for blk in blocks:
        m = blk[2]
        var_offsets.append(tot_vars)
        tot_vars += m * (m + 1) // 2

    ab_groups: dict[tuple[int, int], list[int]] = {}
    for bi, blk in enumerate(blocks):
        ab_groups.setdefault((blk[0], blk[1]), []).append(bi)

    c_obj = np.zeros(tot_vars, dtype=float)
    tr_row = np.zeros(tot_vars, dtype=float)
    for bi, blk in enumerate(blocks):
        a, _, m, d_ir, lam, _, s_list, _, U = blk
        off = var_offsets[bi]
        tr_row[off : off + m * (m + 1) // 2] = d_ir * pack_sym(np.eye(m))
        if a == d and lam == (d,):
            v_raw = np.array(
                [math.sqrt(1 << sum(1 for x in s if x > 0)) for s in s_list], dtype=float
            )
            u_j = U.T @ v_raw
            c_obj[off : off + m * (m + 1) // 2] = -d_ir * pack_sym(np.outer(u_j, u_j))

    n_edges = len(edge_id)
    n_non = len(nonedge_id) if schrijver else 0
    row_idx: list[int] = []
    col_idx: list[int] = []
    data: list[float] = []
    for j in np.nonzero(tr_row)[0]:
        row_idx.append(0)
        col_idx.append(int(j))
        data.append(float(tr_row[j]))

    for (a, _), bis in ab_groups.items():
        s_list = blocks[bis[0]][6]
        m_w = len(s_list)
        supp = [1 << sum(1 for x in s if x > 0) for s in s_list]
        t_map = {s: i for i, s in enumerate(s_list)}
        er: dict[int, list[int]] = {}
        ec: dict[int, list[int]] = {}
        ev: dict[int, list[float]] = {}
        ner: dict[int, list[int]] = {}
        nec: dict[int, list[int]] = {}
        nev: dict[int, list[float]] = {}
        if not schrijver:
            for si, s in enumerate(s_list):
                sq_s = math.sqrt(supp[si])
                nbrs = [[(s[j] + dx) % n for dx in (-1, 0, 1)] for j in range(d)]
                for v in itertools.product(*nbrs):
                    if v == s or v not in Vset:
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
        else:
            v_info = []
            for v in Vset:
                t = tuple(min(x, n - x) for x in v)
                ti = t_map.get(t)
                if ti is None:
                    continue
                sgn = 1.0
                for j in range(a, d):
                    if v[j] > n - v[j]:
                        sgn = -sgn
                v_info.append((v, ti, sgn / math.sqrt(supp[ti])))
            for si, s in enumerate(s_list):
                sq_s = math.sqrt(supp[si])
                for v, ti, fac in v_info:
                    if v == s:
                        continue
                    is_e = all(
                        min((s[j] - v[j]) % n, (v[j] - s[j]) % n) <= 1 for j in range(d)
                    )
                    ck = canonical_pair_key(s, v, n, d)
                    if is_e:
                        k = edge_id[ck]
                        er.setdefault(k, []).append(si)
                        ec.setdefault(k, []).append(ti)
                        ev.setdefault(k, []).append(sq_s * fac)
                    else:
                        k = nonedge_id[ck]
                        ner.setdefault(k, []).append(si)
                        nec.setdefault(k, []).append(ti)
                        nev.setdefault(k, []).append(sq_s * fac)
        for k in er:
            M = sp.coo_matrix((ev[k], (er[k], ec[k])), shape=(m_w, m_w)).toarray()
            M = 0.5 * (M + M.T)
            rr = 1 + k
            for bi in bis:
                _, _, _, d_ir, _, _, _, _, U = blocks[bi]
                v = d_ir * pack_sym(U.T @ M @ U)
                off = var_offsets[bi]
                for loc in np.nonzero(np.abs(v) > 1e-13)[0]:
                    row_idx.append(rr)
                    col_idx.append(off + int(loc))
                    data.append(float(v[loc]))
        if schrijver:
            for k in ner:
                M = sp.coo_matrix((nev[k], (ner[k], nec[k])), shape=(m_w, m_w)).toarray()
                M = 0.5 * (M + M.T)
                rr = 1 + n_edges + k
                for bi in bis:
                    _, _, _, d_ir, _, _, _, _, U = blocks[bi]
                    v = -d_ir * pack_sym(U.T @ M @ U)
                    off = var_offsets[bi]
                    for loc in np.nonzero(np.abs(v) > 1e-13)[0]:
                        row_idx.append(rr)
                        col_idx.append(off + int(loc))
                        data.append(float(v[loc]))

    psd_start = 1 + n_edges + n_non
    for j in range(tot_vars):
        row_idx.append(psd_start + j)
        col_idx.append(j)
        data.append(-1.0)
    A = sp.csc_matrix((data, (row_idx, col_idx)), shape=(psd_start + tot_vars, tot_vars))
    b_vec = np.zeros(psd_start + tot_vars, dtype=float)
    b_vec[0] = 1.0
    cones = [clarabel.ZeroConeT(1 + n_edges)]
    if schrijver:
        cones.append(clarabel.NonnegativeConeT(n_non))
    for blk in blocks:
        cones.append(clarabel.PSDTriangleConeT(blk[2]))

    settings = clarabel.DefaultSettings()
    settings.verbose = False
    settings.tol_gap_abs = 1e-9
    settings.tol_gap_rel = 1e-9
    settings.tol_feas = 1e-9
    sol = clarabel.DefaultSolver(
        sp.csc_matrix((tot_vars, tot_vars)), c_obj, A, b_vec, cones, settings
    ).solve()
    x = np.array(sol.x, dtype=float)
    z = np.array(sol.z, dtype=float)
    eq_res = float(np.max(np.abs((A[: 1 + n_edges, :] @ x) - b_vec[: 1 + n_edges])))
    dual_res = float(np.max(np.abs(A.T @ z + c_obj)))
    min_pe = 1e9
    min_de = 1e9
    block_ranks = []
    for bi, blk in enumerate(blocks):
        m = blk[2]
        off = var_offsets[bi]
        Xblk = unpack_sym(x[off : off + m * (m + 1) // 2], m)
        Sblk = unpack_sym(z[psd_start + off : psd_start + off + m * (m + 1) // 2], m)
        ep = np.linalg.eigvalsh(Xblk)
        ed = np.linalg.eigvalsh(Sblk)
        min_pe = min(min_pe, float(ep[0]))
        min_de = min(min_de, float(ed[0]))
        block_ranks.append(
            {
                "lam": list(blk[4]),
                "mu": list(blk[5]),
                "dim": m,
                "irrep_dim": blk[3],
                "rank": int(np.sum(ep > 1e-5)),
            }
        )
    return {
        "n_V": len(Vset),
        "n_blocks": len(blocks),
        "sym_vars": tot_vars,
        "max_block": max(blk[2] for blk in blocks),
        "n_edge_orbits": n_edges,
        "n_nonedge_orbits": n_non,
        "primal_val": -float(sol.obj_val),
        "dual_val": -float(sol.obj_val_dual),
        "status": str(sol.status),
        "eq_res": eq_res,
        "dual_res": dual_res,
        "min_primal_eig": min_pe,
        "min_dual_eig": min_de,
        "block_ranks": block_ranks,
        "elapsed_s": round(time.time() - t0, 3),
    }


def solve_nplus_bd(n: int, d: int, schrijver: bool = False) -> dict:
    """Exact B_d-symmetric 1-step Lovasz-Schrijver N_+ (or N_+') SDP on {0} U (V \\ N[0])."""
    t0 = time.time()
    r = (n - 1) // 2
    Vset = {
        u
        for u in itertools.product(range(n), repeat=d)
        if max(min(x, n - x) for x in u) >= 2
    }
    vorbs = sorted({tuple(sorted(min(x, n - x) for x in u)) for u in Vset})
    vorb_size = {o: 0 for o in vorbs}
    for u in Vset:
        vorb_size[tuple(sorted(min(x, n - x) for x in u))] += 1

    blocks = []
    triv_bi = -1
    for a in range(d + 1):
        b = d - a
        s_list = [
            s
            for s in itertools.product(*([range(r + 1)] * a + [range(1, r + 1)] * b))
            if max(s) >= 2
        ]
        m_w = len(s_list)
        s_idx = {s: i for i, s in enumerate(s_list)}
        for lam in partitions(a):
            e_lam = minimal_idempotent(lam)
            for mu in partitions(b):
                e_mu = minimal_idempotent(mu)
                expected_mult = (
                    schur_dim(lam, r + 1) * schur_dim(mu, r)
                    - schur_dim(lam, 2) * schur_dim(mu, 1)
                )
                if expected_mult == 0:
                    continue
                P = np.zeros((m_w, m_w), dtype=float)
                for p, vp in e_lam.items():
                    for q, vq in e_mu.items():
                        coeff = vp * vq
                        for idx, s in enumerate(s_list):
                            ps = tuple(s[p[j]] for j in range(a)) + tuple(
                                s[a + q[j]] for j in range(b)
                            )
                            P[s_idx[ps], idx] += coeff
                ev, ec = np.linalg.eigh(0.5 * (P + P.T))
                U = ec[:, ev > 0.5]
                if a == d and lam == (d,):
                    triv_bi = len(blocks)
                blocks.append(
                    (a, b, U.shape[1], math.comb(d, a) * sym_dim(lam) * sym_dim(mu), lam, mu, s_list, U)
                )

    var_offsets = []
    blk_sizes = []
    tot_vars = 0
    for bi, blk in enumerate(blocks):
        m = blk[2] + (1 if bi == triv_bi else 0)
        blk_sizes.append(m)
        var_offsets.append(tot_vars)
        tot_vars += m * (m + 1) // 2
    p_off = tot_vars
    n_p = len(vorbs)
    tot_vars += n_p

    c_obj = np.zeros(tot_vars, dtype=float)
    for k, o in enumerate(vorbs):
        c_obj[p_off + k] = -float(vorb_size[o])

    row_idx: list[int] = []
    col_idx: list[int] = []
    data: list[float] = []
    b_eq: list[float] = []
    rr = 0
    triv_off = var_offsets[triv_bi]
    triv_m = blocks[triv_bi][2]
    triv_s = blocks[triv_bi][6]
    triv_U = blocks[triv_bi][7]

    # Z_aug[0, 0] = 1
    row_idx.append(rr)
    col_idx.append(triv_off + sidx(0, 0))
    data.append(1.0)
    b_eq.append(1.0)
    rr += 1

    # Z_aug[0, 1:] = sum_k p_k u_{o_k}
    u_ok_list = []
    for o in vorbs:
        v_raw = np.array(
            [
                math.sqrt(1 << sum(1 for x in s if x > 0))
                if tuple(sorted(min(x, n - x) for x in s)) == o
                else 0.0
                for s in triv_s
            ],
            dtype=float,
        )
        u_ok_list.append(triv_U.T @ v_raw)
    rt2 = math.sqrt(2.0)
    for j in range(triv_m):
        row_idx.append(rr)
        col_idx.append(triv_off + sidx(0, 1 + j))
        data.append(1.0 / rt2)
        for k in range(n_p):
            if abs(u_ok_list[k][j]) > 1e-13:
                row_idx.append(rr)
                col_idx.append(p_off + k)
                data.append(-float(u_ok_list[k][j]))
        b_eq.append(0.0)
        rr += 1

    # Z_{uu} = p_k per orbit
    ab_groups: dict[tuple[int, int], list[int]] = {}
    for bi, blk in enumerate(blocks):
        ab_groups.setdefault((blk[0], blk[1]), []).append(bi)
    diag_rows: dict[int, list[tuple[int, float]]] = {k: [] for k in range(n_p)}
    for (_, _), bis in ab_groups.items():
        s_list = blocks[bis[0]][6]
        for k, o in enumerate(vorbs):
            diag = np.array(
                [1.0 if tuple(sorted(min(x, n - x) for x in s)) == o else 0.0 for s in s_list],
                dtype=float,
            )
            if not np.any(diag):
                continue
            M = np.diag(diag)
            for bi in bis:
                _, _, m, d_ir, _, _, _, U = blocks[bi]
                v = d_ir * pack_sym(U.T @ M @ U)
                off = var_offsets[bi]
                if bi == triv_bi:
                    idx_l = 0
                    for jj in range(m):
                        for ii in range(jj + 1):
                            if abs(v[idx_l]) > 1e-13:
                                diag_rows[k].append((off + sidx(1 + ii, 1 + jj), float(v[idx_l])))
                            idx_l += 1
                else:
                    for loc in np.nonzero(np.abs(v) > 1e-13)[0]:
                        diag_rows[k].append((off + int(loc), float(v[loc])))
    for k in range(n_p):
        r_cur = rr + k
        for c_i, val in diag_rows[k]:
            row_idx.append(r_cur)
            col_idx.append(c_i)
            data.append(val)
        row_idx.append(r_cur)
        col_idx.append(p_off + k)
        data.append(-float(vorb_size[vorbs[k]]))
        b_eq.append(0.0)
    rr += n_p

    reps: dict[tuple[int, ...], tuple[int, ...]] = {}
    for u in Vset:
        c = tuple(sorted(min(x, n - x) for x in u))
        if c not in reps:
            reps[c] = u
    edge_id: dict = {}
    nonedge_id: dict = {}
    for u in reps.values():
        if not schrijver:
            nbrs = [[(u[j] + dx) % n for dx in (-1, 0, 1)] for j in range(d)]
            for v in itertools.product(*nbrs):
                if v == u or v not in Vset:
                    continue
                k = canonical_pair_key(u, v, n, d)
                if k not in edge_id:
                    edge_id[k] = len(edge_id)
        else:
            for v in Vset:
                if v == u:
                    continue
                is_e = all(min((u[j] - v[j]) % n, (v[j] - u[j]) % n) <= 1 for j in range(d))
                k = canonical_pair_key(u, v, n, d)
                if is_e:
                    if k not in edge_id:
                        edge_id[k] = len(edge_id)
                else:
                    if k not in nonedge_id:
                        nonedge_id[k] = len(nonedge_id)
    n_edges = len(edge_id)
    n_non = len(nonedge_id) if schrijver else 0
    e_base = rr
    ne_base = e_base + n_edges
    for (a, _), bis in ab_groups.items():
        s_list = blocks[bis[0]][6]
        m_w = len(s_list)
        supp = [1 << sum(1 for x in s if x > 0) for s in s_list]
        t_map = {s: i for i, s in enumerate(s_list)}
        er: dict[int, list[int]] = {}
        ec: dict[int, list[int]] = {}
        ev: dict[int, list[float]] = {}
        ner: dict[int, list[int]] = {}
        nec: dict[int, list[int]] = {}
        nev: dict[int, list[float]] = {}
        if not schrijver:
            for si, s in enumerate(s_list):
                sq_s = math.sqrt(supp[si])
                nbrs = [[(s[j] + dx) % n for dx in (-1, 0, 1)] for j in range(d)]
                for v in itertools.product(*nbrs):
                    if v == s or v not in Vset:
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
        else:
            v_info = []
            for v in Vset:
                t = tuple(min(x, n - x) for x in v)
                ti = t_map.get(t)
                if ti is None:
                    continue
                sgn = 1.0
                for j in range(a, d):
                    if v[j] > n - v[j]:
                        sgn = -sgn
                v_info.append((v, ti, sgn / math.sqrt(supp[ti])))
            for si, s in enumerate(s_list):
                sq_s = math.sqrt(supp[si])
                for v, ti, fac in v_info:
                    if v == s:
                        continue
                    is_e = all(
                        min((s[j] - v[j]) % n, (v[j] - s[j]) % n) <= 1 for j in range(d)
                    )
                    ck = canonical_pair_key(s, v, n, d)
                    if is_e:
                        k = edge_id[ck]
                        er.setdefault(k, []).append(si)
                        ec.setdefault(k, []).append(ti)
                        ev.setdefault(k, []).append(sq_s * fac)
                    else:
                        k = nonedge_id[ck]
                        ner.setdefault(k, []).append(si)
                        nec.setdefault(k, []).append(ti)
                        nev.setdefault(k, []).append(sq_s * fac)
        for k in er:
            M = sp.coo_matrix((ev[k], (er[k], ec[k])), shape=(m_w, m_w)).toarray()
            M = 0.5 * (M + M.T)
            r_cur = e_base + k
            for bi in bis:
                _, _, m, d_ir, _, _, _, U = blocks[bi]
                v = d_ir * pack_sym(U.T @ M @ U)
                off = var_offsets[bi]
                if bi == triv_bi:
                    idx_l = 0
                    for jj in range(m):
                        for ii in range(jj + 1):
                            if abs(v[idx_l]) > 1e-13:
                                row_idx.append(r_cur)
                                col_idx.append(off + sidx(1 + ii, 1 + jj))
                                data.append(float(v[idx_l]))
                            idx_l += 1
                else:
                    for loc in np.nonzero(np.abs(v) > 1e-13)[0]:
                        row_idx.append(r_cur)
                        col_idx.append(off + int(loc))
                        data.append(float(v[loc]))
        if schrijver:
            for k in ner:
                M = sp.coo_matrix((nev[k], (ner[k], nec[k])), shape=(m_w, m_w)).toarray()
                M = 0.5 * (M + M.T)
                r_cur = ne_base + k
                for bi in bis:
                    _, _, m, d_ir, _, _, _, U = blocks[bi]
                    v = -d_ir * pack_sym(U.T @ M @ U)
                    off = var_offsets[bi]
                    if bi == triv_bi:
                        idx_l = 0
                        for jj in range(m):
                            for ii in range(jj + 1):
                                if abs(v[idx_l]) > 1e-13:
                                    row_idx.append(r_cur)
                                    col_idx.append(off + sidx(1 + ii, 1 + jj))
                                    data.append(float(v[idx_l]))
                                idx_l += 1
                    else:
                        for loc in np.nonzero(np.abs(v) > 1e-13)[0]:
                            row_idx.append(r_cur)
                            col_idx.append(off + int(loc))
                            data.append(float(v[loc]))

    b_all = b_eq + [0.0] * (n_edges + n_non)
    cones = [clarabel.ZeroConeT(rr + n_edges)]
    if schrijver:
        cones.append(clarabel.NonnegativeConeT(n_non))
    psd_start = rr + n_edges + n_non
    for bi in range(len(blocks)):
        off = var_offsets[bi]
        sz = blk_sizes[bi] * (blk_sizes[bi] + 1) // 2
        for j in range(sz):
            row_idx.append(psd_start + off + j)
            col_idx.append(off + j)
            data.append(-1.0)
        b_all.extend([0.0] * sz)
        cones.append(clarabel.PSDTriangleConeT(blk_sizes[bi]))

    A = sp.csc_matrix((data, (row_idx, col_idx)), shape=(len(b_all), tot_vars))
    settings = clarabel.DefaultSettings()
    settings.verbose = False
    settings.tol_gap_abs = 1e-9
    settings.tol_gap_rel = 1e-9
    settings.tol_feas = 1e-9
    sol = clarabel.DefaultSolver(
        sp.csc_matrix((tot_vars, tot_vars)), c_obj, A, np.array(b_all), cones, settings
    ).solve()
    val = 1.0 - float(sol.obj_val)
    p_opt = {str(list(o)): float(sol.x[p_off + k]) for k, o in enumerate(vorbs)}
    return {
        "val": val,
        "status": str(sol.status),
        "p_opt": p_opt if d <= 2 else None,
        "elapsed_s": round(time.time() - t0, 3),
    }


def solve_vartheta_raw_dual(adj: np.ndarray, schrijver: bool = False, tol: float = 1e-9) -> tuple[float, str]:
    m = adj.shape[0]
    if m == 0:
        return 0.0, "Empty"
    if m == 1:
        return 1.0, "Solved"
    edges = list(zip(*np.nonzero(np.triu(adj, k=1))))
    if not edges:
        return float(m), "Edgeless"
    ny = m * (m + 1) // 2
    rt2 = math.sqrt(2.0)
    if not schrijver:
        nvars = 1 + len(edges)
        c = np.zeros(nvars, dtype=float)
        c[0] = 1.0
        b = np.zeros(ny, dtype=float)
        for j in range(m):
            for i in range(j + 1):
                b[sidx(i, j)] = -1.0 if i == j else -rt2
        rows, cols, vals = [], [], []
        for i in range(m):
            rows.append(sidx(i, i))
            cols.append(0)
            vals.append(-1.0)
        for k, (u, v) in enumerate(edges):
            rows.append(sidx(int(u), int(v)))
            cols.append(1 + k)
            vals.append(rt2)
        A = sp.csc_matrix((vals, (rows, cols)), shape=(ny, nvars))
        settings = clarabel.DefaultSettings()
        settings.verbose = False
        settings.tol_gap_abs = tol
        settings.tol_gap_rel = tol
        settings.tol_feas = tol
        sol = clarabel.DefaultSolver(
            sp.csc_matrix((nvars, nvars)), c, A, b, [clarabel.PSDTriangleConeT(m)], settings
        ).solve()
        return float(sol.obj_val), str(sol.status)

    c = np.zeros(ny, dtype=float)
    for j in range(m):
        for i in range(j + 1):
            c[sidx(i, j)] = -1.0 if i == j else -rt2
    rows, cols, vals, b = [], [], [], []
    r = 0
    for i in range(m):
        rows.append(r)
        cols.append(sidx(i, i))
        vals.append(1.0)
    b.append(1.0)
    r += 1
    for u, v in edges:
        rows.append(r)
        cols.append(sidx(int(u), int(v)))
        vals.append(1.0 / rt2)
        b.append(0.0)
        r += 1
    cones = [clarabel.ZeroConeT(1 + len(edges))]
    nonedges = [(i, j) for i in range(m) for j in range(i + 1, m) if adj[i, j] == 0]
    for u, v in nonedges:
        rows.append(r)
        cols.append(sidx(u, v))
        vals.append(-1.0 / rt2)
        b.append(0.0)
        r += 1
    cones.append(clarabel.NonnegativeConeT(len(nonedges)))
    for j in range(ny):
        rows.append(r + j)
        cols.append(j)
        vals.append(-1.0)
        b.append(0.0)
    r += ny
    cones.append(clarabel.PSDTriangleConeT(m))
    settings = clarabel.DefaultSettings()
    settings.verbose = False
    settings.tol_gap_abs = tol
    settings.tol_gap_rel = tol
    settings.tol_feas = tol
    sol = clarabel.DefaultSolver(
        sp.csc_matrix((ny, ny)), c, sp.csc_matrix((vals, (rows, cols)), shape=(r, ny)), np.array(b), cones, settings
    ).solve()
    return -float(sol.obj_val), str(sol.status)


def build_cn_d_adj(n: int, d: int):
    verts = list(itertools.product(range(n), repeat=d))
    N = len(verts)
    adj = np.zeros((N, N), dtype=np.int8)
    for i in range(N):
        vi = verts[i]
        for j in range(i + 1, N):
            vj = verts[j]
            if all(min((vi[k] - vj[k]) % n, (vj[k] - vi[k]) % n) <= 1 for k in range(d)):
                adj[i, j] = 1
                adj[j, i] = 1
    return verts, adj


def solve_c7_3_2step_sym(u: tuple[int, int, int]) -> dict:
    t0 = time.time()
    n, d = 7, 3
    z = (0, 0, 0)

    def is_e(a, b):
        return a != b and all(min((a[k] - b[k]) % n, (b[k] - a[k]) % n) <= 1 for k in range(d))

    verts = [
        v
        for v in itertools.product(range(n), repeat=d)
        if v != z and v != u and not is_e(z, v) and not is_e(u, v)
    ]
    m = len(verts)
    v_idx = {v: i for i, v in enumerate(verts)}
    if u in [(3, 3, 3), (2, 2, 2)]:
        s3 = list(itertools.permutations([0, 1, 2]))

        def s3_sgn(p):
            inv = sum(1 for i in range(3) for j in range(i + 1, 3) if p[i] > p[j])
            return -1 if inv % 2 else 1

        idems = [
            ((3,), 1, {p: 1.0 / 6.0 for p in s3}),
            ((1, 1, 1), 1, {p: s3_sgn(p) / 6.0 for p in s3}),
            (
                (2, 1),
                2,
                {
                    (0, 1, 2): 1.0 / 3.0,
                    (1, 0, 2): 1.0 / 3.0,
                    (2, 1, 0): -1.0 / 6.0,
                    (0, 2, 1): -1.0 / 6.0,
                    (1, 2, 0): -1.0 / 6.0,
                    (2, 0, 1): -1.0 / 6.0,
                },
            ),
        ]
        group_perms = []
        for p in s3:
            for sw in (0, 1):
                perm = []
                for v in verts:
                    w = tuple(v[p[j]] for j in range(3))
                    if sw:
                        w = tuple((u[j] - w[j]) % n for j in range(3))
                    perm.append(v_idx[w])
                group_perms.append((p, sw, perm))
        blocks = []
        for _, dm, e in idems:
            for sw_sgn in (1.0, -1.0):
                P = np.zeros((m, m), dtype=float)
                for p, sw, perm in group_perms:
                    c = e[p] * (0.5 * (1.0 if sw == 0 else sw_sgn))
                    for i in range(m):
                        P[perm[i], i] += c
                ev, ec = np.linalg.eigh(0.5 * (P + P.T))
                keep = ev > 0.5
                if np.any(keep):
                    blocks.append((ec[:, keep], dm))
        all_perms = [gp[2] for gp in group_perms]
    else:
        gens = []
        for s0 in (1, -1):
            for s1 in (1, -1):
                for sw in (0, 1):
                    perm = [
                        v_idx[
                            (
                                ((s0 * v[0]) % n, (s1 * v[1]) % n, (u[2] - v[2]) % n)
                                if sw
                                else ((s0 * v[0]) % n, (s1 * v[1]) % n, v[2])
                            )
                        ]
                        for v in verts
                    ]
                    gens.append((s0, s1, sw, perm))
        blocks = []
        for c0 in (1, -1):
            for c1 in (1, -1):
                for c2 in (1, -1):
                    P = np.zeros((m, m), dtype=float)
                    for s0, s1, sw, perm in gens:
                        chi = (
                            (1.0 if s0 == 1 else c0)
                            * (1.0 if s1 == 1 else c1)
                            * (1.0 if sw == 0 else c2)
                            / 8.0
                        )
                        for i in range(m):
                            P[perm[i], i] += chi
                    ev, ec = np.linalg.eigh(0.5 * (P + P.T))
                    keep = ev > 0.5
                    if np.any(keep):
                        blocks.append((ec[:, keep], 1))
        all_perms = [g[3] for g in gens]
    assert sum(U.shape[1] * d_ir for U, d_ir in blocks) == m
    edge_id: dict = {}
    e_pairs = []
    for i in range(m):
        for j in range(i + 1, m):
            if not is_e(verts[i], verts[j]):
                continue
            k = min((min(p[i], p[j]), max(p[i], p[j])) for p in all_perms)
            if k not in edge_id:
                edge_id[k] = len(edge_id)
            e_pairs.append((edge_id[k], i, j))
    var_off = []
    tot = 0
    for U, _ in blocks:
        sz = U.shape[1]
        var_off.append(tot)
        tot += sz * (sz + 1) // 2
    c_obj = np.zeros(tot, dtype=float)
    tr_row = np.zeros(tot, dtype=float)
    ones = np.ones(m, dtype=float)
    for bi, (U, d_ir) in enumerate(blocks):
        sz = U.shape[1]
        off = var_off[bi]
        tr_row[off : off + sz * (sz + 1) // 2] = d_ir * pack_sym(np.eye(sz))
        uj = U.T @ ones
        if np.linalg.norm(uj) > 1e-10:
            c_obj[off : off + sz * (sz + 1) // 2] = -d_ir * pack_sym(np.outer(uj, uj))
    n_e = len(edge_id)
    e_rows: list[list[int]] = [[] for _ in range(n_e)]
    e_cols: list[list[int]] = [[] for _ in range(n_e)]
    for k, i, j in e_pairs:
        e_rows[k].append(i)
        e_cols[k].append(j)
    r_idx, c_idx, data = [], [], []
    for j in np.nonzero(tr_row)[0]:
        r_idx.append(0)
        c_idx.append(int(j))
        data.append(float(tr_row[j]))
    for k in range(n_e):
        rr = e_rows[k] + e_cols[k]
        cc = e_cols[k] + e_rows[k]
        Bk = sp.coo_matrix((np.ones(len(rr)), (rr, cc)), shape=(m, m)).tocsr()
        for bi, (U, d_ir) in enumerate(blocks):
            Bblk = U.T @ (Bk @ U)
            v = d_ir * pack_sym(0.5 * (Bblk + Bblk.T))
            off = var_off[bi]
            for loc in np.nonzero(np.abs(v) > 1e-13)[0]:
                r_idx.append(1 + k)
                c_idx.append(off + int(loc))
                data.append(float(v[loc]))
    psd_start = 1 + n_e
    for j in range(tot):
        r_idx.append(psd_start + j)
        c_idx.append(j)
        data.append(-1.0)
    A = sp.csc_matrix((data, (r_idx, c_idx)), shape=(psd_start + tot, tot))
    b = np.zeros(psd_start + tot, dtype=float)
    b[0] = 1.0
    cones = [clarabel.ZeroConeT(psd_start)] + [clarabel.PSDTriangleConeT(U.shape[1]) for U, _ in blocks]
    settings = clarabel.DefaultSettings()
    settings.verbose = False
    settings.tol_gap_abs = 1e-8
    settings.tol_gap_rel = 1e-8
    settings.tol_feas = 1e-8
    sol = clarabel.DefaultSolver(
        sp.csc_matrix((tot, tot)), c_obj, A, b, cones, settings
    ).solve()
    val = -float(sol.obj_val)
    vd = vartheta_cn(7) ** 3
    return {
        "u": list(u),
        "n_V2": m,
        "n_edge_orbits": n_e,
        "block_sizes": [U.shape[1] for U, _ in blocks],
        "sym_vars": tot,
        "theta": val,
        "status": str(sol.status),
        "gap_vs_vd_minus_2": val - (vd - 2.0),
        "gamma2": (2.0 + val) / vd,
        "elapsed_s": round(time.time() - t0, 3),
    }


def part1_conditional_graphs() -> dict:
    print("=== PART 1: Conditional-Graph Gap & 1-Step N_+ Bounds ===", flush=True)
    # Orbit counts for full C_n^d from 0
    orbit_counts = {}
    for n in [5, 7]:
        orbit_counts[f"C{n}"] = {}
        for d in [1, 2, 3, 4]:
            all_nz = {
                tuple(sorted(min(x, n - x) for x in u))
                for u in itertools.product(range(n), repeat=d)
                if any(x != 0 for x in u)
            }
            e_nz = [o for o in all_nz if max(o) <= 1]
            ne_nz = [o for o in all_nz if max(o) >= 2]
            orbit_counts[f"C{n}"][f"d{d}"] = {
                "total_nz_orbits_from_0": len(all_nz),
                "edge_orbits_from_0": len(e_nz),
                "nonedge_orbits_from_0": len(ne_nz),
            }

    # Count C_7^4 \ N[0] unordered non-edge pair orbits
    V4 = {
        u for u in itertools.product(range(7), repeat=4) if max(min(x, 7 - x) for x in u) >= 2
    }
    reps4: dict[tuple[int, ...], tuple[int, ...]] = {}
    for u in V4:
        c = tuple(sorted(min(x, 7 - x) for x in u))
        if c not in reps4:
            reps4[c] = u
    c7d4_ne = set()
    for u in reps4.values():
        for v in V4:
            if v == u:
                continue
            if not all(min((u[j] - v[j]) % 7, (v[j] - u[j]) % 7) <= 1 for j in range(4)):
                c7d4_ne.add(canonical_pair_key(u, v, 7, 4))

    alpha_H = {
        ("C5", 1): 1,
        ("C5", 2): 4,
        ("C5", 3): 9,
        ("C5", 4): 24,
        ("C7", 1): 2,
        ("C7", 2): 9,
        ("C7", 3): 32,
        ("C7", 4): 107,
    }

    cond_results: dict[str, dict] = {}
    for n in [5, 7]:
        v1 = vartheta_cn(n)
        key_n = f"C{n}"
        cond_results[key_n] = {}
        for d in [1, 2, 3, 4]:
            vd = v1**d
            res_th = solve_vartheta_bd(n, d, schrijver=False)
            th = res_th["primal_val"]
            entry = {
                "vd": vd,
                "vd_minus_1": vd - 1.0,
                "alpha_H_known": alpha_H[(key_n, d)],
                "theta": res_th,
                "cond_gap": th - (vd - 1.0),
                "gamma1": (1.0 + th) / vd,
            }
            if not (n == 7 and d == 4):
                res_thp = solve_vartheta_bd(n, d, schrijver=True)
                thp = res_thp["primal_val"]
                entry["theta_prime"] = res_thp
                entry["schrijver_gap"] = th - thp
                entry["cond_gap_prime"] = thp - (vd - 1.0)
                entry["gamma1_prime"] = (1.0 + thp) / vd
                res_np = solve_nplus_bd(n, d, schrijver=False)
                res_npp = solve_nplus_bd(n, d, schrijver=True)
                entry["theta_Nplus"] = res_np
                entry["theta_Nplus_prime"] = res_npp
                entry["nplus_minus_1_plus_th"] = res_np["val"] - (1.0 + th)
                entry["nplusp_minus_1_plus_thp"] = res_npp["val"] - (1.0 + thp)
            else:
                entry["theta_prime_skipped_nonedge_orbits"] = len(c7d4_ne)
            cond_results[key_n][f"d{d}"] = entry
            sp_str = (
                f"th'={entry['theta_prime']['primal_val']:.8f} sch={entry['schrijver_gap']:.4f}"
                if "theta_prime" in entry
                else f"th' skipped (nNE={len(c7d4_ne)})"
            )
            print(
                f"  C_{n}^{d}\\N[0]: th={th:.8f} (v^d-1={vd-1:.8f}) gap={entry['cond_gap']:+.6f} "
                f"gamma1={entry['gamma1']:.8f} | {sp_str} [{res_th['status']}] ({res_th['elapsed_s']:.2f}s)",
                flush=True,
            )

    # Raw full-graph cross-checks
    raw_checks = {}
    for n, d, do_p in [(5, 1, True), (5, 2, True), (5, 3, False), (7, 1, True), (7, 2, True)]:
        verts, adj = build_cn_d_adj(n, d)
        keep = [i for i in range(len(verts)) if i != 0 and adj[0, i] == 0]
        sub = adj[np.ix_(keep, keep)]
        th_raw, st_raw = solve_vartheta_raw_dual(sub, schrijver=False)
        th_bd = cond_results[f"C{n}"][f"d{d}"]["theta"]["primal_val"]
        rec = {
            "n_V": len(keep),
            "theta_raw": th_raw,
            "theta_bd": th_bd,
            "abs_diff": abs(th_raw - th_bd),
            "status_raw": st_raw,
        }
        if do_p:
            thp_raw, stp_raw = solve_vartheta_raw_dual(sub, schrijver=True)
            thp_bd = cond_results[f"C{n}"][f"d{d}"]["theta_prime"]["primal_val"]
            rec["theta_prime_raw"] = thp_raw
            rec["theta_prime_bd"] = thp_bd
            rec["abs_diff_prime"] = abs(thp_raw - thp_bd)
            rec["status_prime_raw"] = stp_raw
        raw_checks[f"C{n}_d{d}"] = rec
        print(
            f"  RAW check C_{n}^{d}\\N[0]: diff_th={rec['abs_diff']:.2e}"
            + (f" diff_th'={rec['abs_diff_prime']:.2e}" if do_p else ""),
            flush=True,
        )

    # 2-step conditioning
    two_step: dict[str, list[dict]] = {}
    for n, d, do_p in [(5, 2, True), (7, 2, True), (5, 3, False)]:
        vd = vartheta_cn(n) ** d
        verts, adj = build_cn_d_adj(n, d)
        v_idx = {v: i for i, v in enumerate(verts)}
        orbs = sorted(
            {
                tuple(sorted(min(x, n - x) for x in v))
                for v in verts
                if max(min(x, n - x) for x in v) >= 2
            }
        )
        rows = []
        for u in orbs:
            ui = v_idx[u]
            keep = [
                i
                for i in range(len(verts))
                if i != 0 and i != ui and adj[0, i] == 0 and adj[ui, i] == 0
            ]
            sub = adj[np.ix_(keep, keep)]
            th, st = solve_vartheta_raw_dual(sub, schrijver=False)
            r_u = {
                "u": list(u),
                "n_V2": len(keep),
                "theta": th,
                "status": st,
                "gap_vs_vd_minus_2": th - (vd - 2.0),
                "gamma2": (2.0 + th) / vd,
            }
            if do_p:
                thp, stp = solve_vartheta_raw_dual(sub, schrijver=True)
                r_u["theta_prime"] = thp
                r_u["status_prime"] = stp
                r_u["schrijver_gap"] = th - thp
                r_u["gamma2_prime"] = (2.0 + thp) / vd
            rows.append(r_u)
        two_step[f"C{n}_d{d}"] = rows
        print(
            f"  2-step C_{n}^{d}: max gamma2 = {max(x['gamma2'] for x in rows):.6f}"
            + (
                f", max gamma2' = {max(x['gamma2_prime'] for x in rows):.6f}"
                if do_p
                else ""
            ),
            flush=True,
        )

    c7_3_2step = []
    for u in [(0, 0, 2), (0, 0, 3), (2, 2, 2), (3, 3, 3)]:
        rec = solve_c7_3_2step_sym(u)
        c7_3_2step.append(rec)
        print(
            f"  2-step C_7^3 u={u}: th={rec['theta']:.8f} gamma2={rec['gamma2']:.6f} ({rec['elapsed_s']:.2f}s)",
            flush=True,
        )
    two_step["C7_d3_symmetric_orbits"] = c7_3_2step

    return {
        "orbit_counts": orbit_counts,
        "C7_d4_nonedge_pair_orbits": len(c7d4_ne),
        "conditional_1step": cond_results,
        "raw_cross_checks": raw_checks,
        "conditional_2step": two_step,
    }


# ---------------------------------------------------------------------------
# Part 2: F_lov optimal-face geometry, CP-distance, Parrilo K^(1), Horn
# ---------------------------------------------------------------------------


def build_ker_md_basis(n: int, d: int):
    mf = (n - 1) // 2
    verts = list(itertools.product(range(n), repeat=d))
    N = len(verts)
    V = np.array(verts, dtype=float)
    cols = [np.ones(N, dtype=float) / math.sqrt(N)]
    seen = set()
    for xi in itertools.product(range(n), repeat=d):
        if xi == (0,) * d or xi in seen or not any(x == mf for x in xi):
            continue
        nxi = tuple((n - x) % n for x in xi)
        seen.add(xi)
        seen.add(nxi)
        ph = (2.0 * math.pi / n) * (V @ np.array(xi, dtype=float))
        cols.append(np.cos(ph) * math.sqrt(2.0 / N))
        cols.append(np.sin(ph) * math.sqrt(2.0 / N))
    U = np.column_stack(cols)
    assert float(np.max(np.abs(U.T @ U - np.eye(U.shape[1])))) < 1e-12
    return verts, U


def analyze_full_flov(n: int, d: int) -> dict:
    verts, U = build_ker_md_basis(n, d)
    N = len(verts)
    k = U.shape[1]
    ns = k * (k + 1) // 2
    edges = [
        (i, j)
        for i in range(N)
        for j in range(i + 1, N)
        if all(min((verts[i][m] - verts[j][m]) % n, (verts[j][m] - verts[i][m]) % n) <= 1 for m in range(d))
    ]
    nonedges = [
        (i, j)
        for i in range(N)
        for j in range(i + 1, N)
        if not all(min((verts[i][m] - verts[j][m]) % n, (verts[j][m] - verts[i][m]) % n) <= 1 for m in range(d))
    ]
    rt2 = math.sqrt(2.0)
    A_lin = np.zeros((1 + len(edges), ns), dtype=float)
    for i in range(k):
        A_lin[0, sidx(i, i)] = 1.0
    for ei, (u, v) in enumerate(edges):
        uu = U[u]
        vv = U[v]
        for j in range(k):
            for i in range(j + 1):
                A_lin[1 + ei, sidx(i, j)] = (
                    uu[i] * vv[j] if i == j else (uu[i] * vv[j] + uu[j] * vv[i]) / rt2
                )
    _, R, P = la.qr(A_lin.T, pivoting=True)
    rk = int(np.sum(np.abs(np.diag(R)) > 1e-9))
    ind_rows = sorted(P[:rk])
    A_ind = A_lin[ind_rows]
    b_ind = np.zeros(rk, dtype=float)
    for ii, ri in enumerate(ind_rows):
        if ri == 0:
            b_ind[ii] = 1.0

    # Analytic center of F_lov
    rows, cs, vals = [], [], []
    for ii in range(rk):
        for j in np.nonzero(np.abs(A_ind[ii]) > 1e-13)[0]:
            rows.append(ii)
            cs.append(int(j))
            vals.append(float(A_ind[ii, j]))
    for j in range(ns):
        rows.append(rk + j)
        cs.append(j)
        vals.append(-1.0)
    settings = clarabel.DefaultSettings()
    settings.verbose = False
    settings.tol_gap_abs = 1e-10
    settings.tol_gap_rel = 1e-10
    settings.tol_feas = 1e-10
    sol = clarabel.DefaultSolver(
        sp.csc_matrix((ns, ns)),
        np.zeros(ns),
        sp.csc_matrix((vals, (rows, cs)), shape=(rk + ns, ns)),
        np.concatenate([b_ind, np.zeros(ns)]),
        [clarabel.ZeroConeT(rk), clarabel.PSDTriangleConeT(k)],
        settings,
    ).solve()
    S = unpack_sym(np.array(sol.x, dtype=float), k)
    eigs = np.linalg.eigvalsh(S)
    X_full = U @ S @ U.T

    # Analytic center of F_lov' (DNN)
    r2, c2, v2 = [], [], []
    for ii in range(rk):
        for j in np.nonzero(np.abs(A_ind[ii]) > 1e-13)[0]:
            r2.append(ii)
            c2.append(int(j))
            v2.append(float(A_ind[ii, j]))
    for ni, (u, v) in enumerate(nonedges):
        uu = U[u]
        vv = U[v]
        for j in range(k):
            for i in range(j + 1):
                val = -(uu[i] * vv[j] if i == j else (uu[i] * vv[j] + uu[j] * vv[i]) / rt2)
                if abs(val) > 1e-13:
                    r2.append(rk + ni)
                    c2.append(sidx(i, j))
                    v2.append(val)
    psd_off = rk + len(nonedges)
    for j in range(ns):
        r2.append(psd_off + j)
        c2.append(j)
        v2.append(-1.0)
    sol2 = clarabel.DefaultSolver(
        sp.csc_matrix((ns, ns)),
        np.zeros(ns),
        sp.csc_matrix((v2, (r2, c2)), shape=(psd_off + ns, ns)),
        np.concatenate([b_ind, np.zeros(len(nonedges) + ns)]),
        [clarabel.ZeroConeT(rk), clarabel.NonnegativeConeT(len(nonedges)), clarabel.PSDTriangleConeT(k)],
        settings,
    ).solve()
    S2 = unpack_sym(np.array(sol2.x, dtype=float), k)
    eigs2 = np.linalg.eigvalsh(S2)
    X2 = U @ S2 @ U.T
    return {
        "N": N,
        "ker_dim": k,
        "n_edges": len(edges),
        "sym_dim": ns,
        "eq_rank": rk,
        "redundant_eqs": 1 + len(edges) - rk,
        "lin_aff_dim": ns - rk,
        "center_rank": int(np.sum(eigs > 1e-6)),
        "center_eigs": [float(x) for x in eigs[::-1]],
        "sum_X": float(X_full.sum()),
        "min_X": float(X_full.min()),
        "status": str(sol.status),
        "dnn_center_rank": int(np.sum(eigs2 > 1e-6)),
        "dnn_active_nonedges": int(np.sum(np.triu(X2, k=1) > 1e-6)),
        "n_nonedges": len(nonedges),
        "dnn_min_X": float(X2.min()),
        "dnn_status": str(sol2.status),
    }


def analyze_circ_flov(n: int, d: int) -> dict:
    mf = (n - 1) // 2
    seen = set()
    pairs = []
    for xi in itertools.product(range(n), repeat=d):
        if xi == (0,) * d or not any(x == mf for x in xi) or xi in seen:
            continue
        nxi = tuple((n - x) % n for x in xi)
        seen.add(xi)
        seen.add(nxi)
        pairs.append((xi, 1.0 if xi == nxi else 2.0))
    seen_e = set()
    epairs = []
    for u in itertools.product((0, 1, n - 1), repeat=d):
        if u == (0,) * d or u in seen_e:
            continue
        nu = tuple((n - x) % n for x in u)
        seen_e.add(u)
        seen_e.add(nu)
        epairs.append(u)
    A = np.zeros((1 + len(epairs), len(pairs)), dtype=float)
    Xis = np.array([xi for xi, _ in pairs], dtype=float)
    Ws = np.array([w for _, w in pairs], dtype=float)
    A[0, :] = Ws
    for ei, u in enumerate(epairs):
        A[1 + ei, :] = Ws * np.cos((2.0 * math.pi / n) * (Xis @ np.array(u, dtype=float)))
    rk = int(np.linalg.matrix_rank(A, tol=1e-9))
    return {
        "n_vars": len(pairs),
        "n_edge_eq": len(epairs),
        "eq_rank": rk,
        "aff_dim": len(pairs) - rk,
        "closed_form_aff_dim": (n**d - (n - 2) ** d - (3**d - 1)) // 2,
    }


def analyze_circ_bd_flov(n: int, d: int) -> dict:
    v1 = vartheta_cn(n)
    vd = v1**d
    N = n**d
    mf = (n - 1) // 2
    orb_map: dict[tuple[int, ...], list[tuple[int, ...]]] = {}
    for xi in itertools.product(range(n), repeat=d):
        k = tuple(sorted(min(x, n - x) for x in xi))
        orb_map.setdefault(k, []).append(xi)
    nz_ker = sorted(k for k in orb_map if any(x == mf for x in k))
    sizes = np.array([len(orb_map[k]) for k in nz_ker], dtype=float)
    A_eq = np.zeros((1 + d, len(nz_ker)), dtype=float)
    b_eq = np.zeros(1 + d, dtype=float)
    A_eq[0, :] = sizes
    b_eq[0] = N - vd
    for w in range(1, d + 1):
        u = (1,) * w + (0,) * (d - w)
        for j, k in enumerate(nz_ker):
            A_eq[w, j] = sum(
                math.cos(2.0 * math.pi * sum(xi[m] * u[m] for m in range(d)) / n)
                for xi in orb_map[k]
            )
        b_eq[w] = -vd
    rk = int(np.linalg.matrix_rank(A_eq, tol=1e-10))
    all_orbs = sorted(orb_map)
    nonedge_orbs = [o for o in all_orbs if max(o) >= 2]
    ne_idx = {o: i for i, o in enumerate(nonedge_orbs)}
    P_mat = np.zeros((len(nonedge_orbs), len(nz_ker)), dtype=float)
    P_const = np.full(len(nonedge_orbs), vd / N, dtype=float)
    for i, u in enumerate(nonedge_orbs):
        for j, k in enumerate(nz_ker):
            P_mat[i, j] = (
                sum(
                    math.cos(2.0 * math.pi * sum(xi[m] * u[m] for m in range(d)) / n)
                    for xi in orb_map[k]
                )
                / N
            )
    gamma = (n - 2 - v1) / 2.0
    sd = np.array([1.0 - (-gamma) ** sum(1 for x in k if x == mf) for k in nz_ker], dtype=float)
    s1_map = {0: v1, mf: (n - v1) / 2.0}
    s1d = np.array([math.prod(s1_map.get(x, 0.0) for x in k) for k in nz_ker], dtype=float)
    # Shifted clique RLT
    clq_rows = []
    seen_clq = set()
    max_clq_sd = -1.0
    max_clq_s1d = -1.0
    for u in all_orbs:
        row = np.zeros(len(nz_ker), dtype=float)
        const = 0.0
        for w in itertools.product((0, 1), repeat=d):
            v = tuple(sorted(min((u[m] + w[m]) % n, (n - (u[m] + w[m]) % n) % n) for m in range(d)))
            if max(v) == 0:
                const += 1.0
            elif max(v) == 1:
                continue
            else:
                ii = ne_idx[v]
                row += P_mat[ii]
                const += P_const[ii]
        key = tuple(np.round(row, 8))
        if key not in seen_clq:
            seen_clq.add(key)
            clq_rows.append((row, const))
            max_clq_sd = max(max_clq_sd, float(row @ sd + const))
            max_clq_s1d = max(max_clq_s1d, float(row @ s1d + const))
    A_clq = np.array([r[0] for r in clq_rows])
    b_clq = np.array([1.0 - r[1] for r in clq_rows])
    r_dnn = opt.linprog(
        np.zeros(len(nz_ker)), A_ub=-P_mat, b_ub=P_const, A_eq=A_eq, b_eq=b_eq, bounds=(0, None), method="highs"
    )
    r_clq = opt.linprog(
        np.zeros(len(nz_ker)),
        A_ub=np.vstack([-P_mat, A_clq]),
        b_ub=np.concatenate([P_const, b_clq]),
        A_eq=A_eq,
        b_eq=b_eq,
        bounds=(0, None),
        method="highs",
    )
    # Min clq violation over F_lov'
    c_cv = np.zeros(len(nz_ker) + 1)
    c_cv[-1] = 1.0
    r_clq_min = opt.linprog(
        c_cv,
        A_ub=np.vstack(
            [
                np.hstack([-P_mat, np.zeros((len(nonedge_orbs), 1))]),
                np.hstack([A_clq, -np.ones((len(clq_rows), 1))]),
            ]
        ),
        b_ub=np.concatenate([P_const, b_clq]),
        A_eq=np.hstack([A_eq, np.zeros((1 + d, 1))]),
        b_eq=b_eq,
        bounds=[(0, None)] * len(nz_ker) + [(None, None)],
        method="highs",
    )
    # b1 fraction range
    b1_vec = np.array(
        [sizes[j] / (N - vd) if sum(1 for x in k if x == mf) == 1 else 0.0 for j, k in enumerate(nz_ker)]
    )
    b1_min = float(opt.linprog(b1_vec, A_eq=A_eq, b_eq=b_eq, bounds=(0, None), method="highs").fun)
    b1_max = -float(opt.linprog(-b1_vec, A_eq=A_eq, b_eq=b_eq, bounds=(0, None), method="highs").fun)
    # L_inf flatness
    c_inf = np.zeros(len(nz_ker) + 1)
    c_inf[-1] = 1.0
    r_inf = opt.linprog(
        c_inf,
        A_ub=np.vstack(
            [
                np.hstack([-P_mat, np.zeros((len(nonedge_orbs), 1))]),
                np.hstack([np.eye(len(nz_ker)), -np.ones((len(nz_ker), 1))]),
            ]
        ),
        b_ub=np.concatenate([P_const, np.zeros(len(nz_ker))]),
        A_eq=np.hstack([A_eq, np.zeros((1 + d, 1))]),
        b_eq=b_eq,
        bounds=[(0, None)] * (len(nz_ker) + 1),
        method="highs",
    )
    out = {
        "nz_ker_orbs": len(nz_ker),
        "eq_rank": rk,
        "aff_dim": len(nz_ker) - rk,
        "sd_eq_err": float(np.max(np.abs(A_eq @ sd - b_eq))),
        "s1d_eq_err": float(np.max(np.abs(A_eq @ s1d - b_eq))),
        "dnn_feasible": bool(r_dnn.success),
        "clq_rlt_feasible": bool(r_clq.success),
        "min_clq_rlt_viol": float(r_clq_min.fun),
        "max_clq_sd": max_clq_sd,
        "max_clq_s1d": max_clq_s1d,
        "min_phat_inf_dnn": float(r_inf.fun),
        "b1_range": [b1_min, b1_max],
    }
    if d == 2 or (n == 5 and d == 3):
        verts = set()
        for j in range(len(nz_ker)):
            for sgn in (1.0, -1.0):
                cc = np.zeros(len(nz_ker))
                cc[j] = sgn
                rv = opt.linprog(cc, A_eq=A_eq, b_eq=b_eq, bounds=(0, None), method="highs")
                if rv.success:
                    verts.add(tuple(round(float(x), 8) for x in rv.x))
        ep_list = []
        for vt in sorted(verts):
            pv = P_mat @ np.array(vt) + P_const
            ep_list.append(
                {
                    "phat": list(vt),
                    "p": [float(round(x, 8)) for x in pv],
                    "min_p": float(pv.min()),
                }
            )
        out["orbs"] = [list(k) for k in nz_ker]
        out["nonedge_orbs"] = [list(o) for o in nonedge_orbs]
        out["extreme_points_sampled"] = ep_list
    return out


def solve_parrilo_k1_theta(A: np.ndarray) -> dict:
    n = A.shape[0]
    ns = n * (n + 1) // 2
    nvars = 1 + n * ns
    c = np.zeros(nvars, dtype=float)
    c[0] = 1.0
    rt2 = math.sqrt(2.0)

    def vN(k: int, i: int, j: int) -> int:
        return 1 + k * ns + sidx(i, j)

    def sc(i: int, j: int) -> float:
        return 1.0 if i == j else 1.0 / rt2

    def mc(i: int, j: int) -> float:
        return 1.0 if (i == j or A[i, j] == 1) else 0.0

    rows, cols, vals, b = [], [], [], []
    r = 0
    for i in range(n):
        rows.append(r)
        cols.append(vN(i, i, i))
        vals.append(1.0)
        rows.append(r)
        cols.append(0)
        vals.append(-mc(i, i))
        b.append(-1.0)
        r += 1
    for i in range(n):
        for j in range(n):
            if i == j:
                continue
            rows.append(r)
            cols.append(vN(j, i, i))
            vals.append(1.0)
            rows.append(r)
            cols.append(vN(i, i, j))
            vals.append(2.0 * sc(i, j))
            rows.append(r)
            cols.append(0)
            vals.append(-(mc(i, i) + 2.0 * mc(i, j)))
            b.append(-3.0)
            r += 1
    for i, j, k in itertools.combinations(range(n), 3):
        rows.append(r)
        cols.append(vN(i, j, k))
        vals.append(sc(j, k))
        rows.append(r)
        cols.append(vN(j, i, k))
        vals.append(sc(i, k))
        rows.append(r)
        cols.append(vN(k, i, j))
        vals.append(sc(i, j))
        rows.append(r)
        cols.append(0)
        vals.append(-(mc(i, j) + mc(j, k) + mc(i, k)))
        b.append(-3.0)
        r += 1
    cones = [clarabel.NonnegativeConeT(r)]
    for k in range(n):
        off = 1 + k * ns
        for j in range(ns):
            rows.append(r + j)
            cols.append(off + j)
            vals.append(-1.0)
            b.append(0.0)
        r += ns
        cones.append(clarabel.PSDTriangleConeT(n))
    settings = clarabel.DefaultSettings()
    settings.verbose = False
    settings.tol_gap_abs = 1e-9
    settings.tol_gap_rel = 1e-9
    settings.tol_feas = 1e-9
    sol = clarabel.DefaultSolver(
        sp.csc_matrix((nvars, nvars)),
        c,
        sp.csc_matrix((vals, (rows, cols)), shape=(r, nvars)),
        np.array(b),
        cones,
        settings,
    ).solve()
    return {"theta_k1": float(sol.obj_val), "status": str(sol.status)}


def find_induced_cycles(n: int, d: int, k_len: int) -> list[tuple]:
    verts = list(itertools.product(range(n), repeat=d))

    def is_adj(u, v):
        return u != v and all(min((u[m] - v[m]) % n, (v[m] - u[m]) % n) <= 1 for m in range(d))

    zero = (0,) * d
    nbr_map = {v: [w for w in verts if is_adj(v, w)] for v in verts}
    adj_set = {v: set(nbr_map[v]) for v in verts}
    seen = set()
    cycles = []

    def dfs(path):
        L = len(path)
        if L == k_len:
            if path[-1] in adj_set[zero]:
                ne_diffs = []
                for i in range(k_len):
                    for j in range(i + 1, k_len):
                        if j != i + 1 and not (i == 0 and j == k_len - 1):
                            diff = tuple(
                                sorted(
                                    min((path[j][m] - path[i][m]) % n, (path[i][m] - path[j][m]) % n)
                                    for m in range(d)
                                )
                            )
                            ne_diffs.append(diff)
                key = tuple(sorted(ne_diffs))
                if key not in seen:
                    seen.add(key)
                    cycles.append(key)
            return
        for nxt in nbr_map[path[-1]]:
            if nxt in path:
                continue
            ok = True
            for i in range(L - 1):
                if L == k_len - 1 and i == 0:
                    if nxt not in adj_set[path[0]]:
                        ok = False
                        break
                else:
                    if nxt in adj_set[path[i]]:
                        ok = False
                        break
            if ok:
                dfs(path + [nxt])

    for w in range(1, d + 1):
        dfs([zero, (1,) * w + (0,) * (d - w)])
    return cycles


def find_one_induced_c5_c7_3() -> list[list[int]]:
    n, d = 7, 3
    zero = (0, 0, 0)

    def nbrs(u):
        return [
            tuple((u[k] + dx[k]) % n for k in range(d))
            for dx in itertools.product((-1, 0, 1), repeat=d)
            if dx != (0, 0, 0)
        ]

    n0 = set(nbrs(zero))
    n0c = n0 | {zero}
    for w in [1, 2, 3]:
        v1 = (1,) * w + (0,) * (3 - w)
        n1 = set(nbrs(v1))
        n1c = n1 | {v1}
        for v4 in [x for x in n0 if x not in n1c]:
            n4 = set(nbrs(v4))
            n4c = n4 | {v4}
            for v2 in [x for x in n1 if x not in n0c]:
                if v2 in n4c:
                    continue
                n2 = set(nbrs(v2))
                for v3 in n2 & n4:
                    if v3 not in n0c and v3 not in n1c:
                        cyc = [zero, v1, v2, v3, v4]
                        for i in range(5):
                            for j in range(i + 1, 5):
                                e = all(
                                    min((cyc[i][k] - cyc[j][k]) % n, (cyc[j][k] - cyc[i][k]) % n) <= 1
                                    for k in range(d)
                                )
                                assert e == ((j == i + 1) or (i == 0 and j == 4))
                        return [list(v) for v in cyc]
    raise RuntimeError("Expected induced C_5 in C_7^3")


def check_horn_copositive(n: int, d: int, do_c7: bool = True) -> dict:
    v1 = vartheta_cn(n)
    vd = v1**d
    N = n**d
    mf = (n - 1) // 2
    orb_map: dict[tuple[int, ...], list[tuple[int, ...]]] = {}
    for xi in itertools.product(range(n), repeat=d):
        k = tuple(sorted(min(x, n - x) for x in xi))
        orb_map.setdefault(k, []).append(xi)
    nz_ker = sorted(k for k in orb_map if any(x == mf for x in k))
    sizes = np.array([len(orb_map[k]) for k in nz_ker], dtype=float)
    A_eq = np.zeros((1 + d, len(nz_ker)), dtype=float)
    b_eq = np.zeros(1 + d, dtype=float)
    A_eq[0, :] = sizes
    b_eq[0] = N - vd
    for w in range(1, d + 1):
        u = (1,) * w + (0,) * (d - w)
        for j, k in enumerate(nz_ker):
            A_eq[w, j] = sum(
                math.cos(2.0 * math.pi * sum(xi[m] * u[m] for m in range(d)) / n)
                for xi in orb_map[k]
            )
        b_eq[w] = -vd
    nonedge_orbs = sorted(o for o in orb_map if max(o) >= 2)
    ne_idx = {o: i for i, o in enumerate(nonedge_orbs)}
    P_mat = np.zeros((len(nonedge_orbs), len(nz_ker)), dtype=float)
    P_const = np.full(len(nonedge_orbs), vd / N, dtype=float)
    for i, u in enumerate(nonedge_orbs):
        for j, k in enumerate(nz_ker):
            P_mat[i, j] = (
                sum(
                    math.cos(2.0 * math.pi * sum(xi[m] * u[m] for m in range(d)) / n)
                    for xi in orb_map[k]
                )
                / N
            )
    gamma = (n - 2 - v1) / 2.0
    sd = np.array([1.0 - (-gamma) ** sum(1 for x in k if x == mf) for k in nz_ker], dtype=float)
    s1_map = {0: v1, mf: (n - v1) / 2.0}
    s1d = np.array([math.prod(s1_map.get(x, 0.0) for x in k) for k in nz_ker], dtype=float)
    out = {}
    for k_len, rhs, go in [(5, 2.5, True), (7, 7.0, do_c7)]:
        if not go:
            continue
        cycs = find_induced_cycles(n, d, k_len)
        rec = {"n_types": len(cycs), "rhs": rhs}
        if cycs:
            A_c = np.zeros((len(cycs), len(nz_ker)), dtype=float)
            b_c = np.zeros(len(cycs), dtype=float)
            for ci, key in enumerate(cycs):
                c_const = 0.0
                for diff in key:
                    ii = ne_idx[diff]
                    A_c[ci] += P_mat[ii]
                    c_const += P_const[ii]
                b_c[ci] = rhs - c_const
            c_lp = np.zeros(len(nz_ker) + 1)
            c_lp[-1] = 1.0
            res = opt.linprog(
                c_lp,
                A_ub=np.vstack(
                    [
                        np.hstack([-P_mat, np.zeros((len(nonedge_orbs), 1))]),
                        np.hstack([A_c, -np.ones((len(cycs), 1))]),
                    ]
                ),
                b_ub=np.concatenate([P_const, b_c]),
                A_eq=np.hstack([A_eq, np.zeros((1 + d, 1))]),
                b_eq=b_eq,
                bounds=[(0, None)] * len(nz_ker) + [(None, None)],
                method="highs",
            )
            rec["sd_max_viol"] = float(np.max(A_c @ sd - b_c))
            rec["s1d_max_viol"] = float(np.max(A_c @ s1d - b_c))
            rec["min_over_flov_dnn"] = float(res.fun)
            rec["feasible"] = bool(res.fun <= 1e-9)
        out[f"C{k_len}"] = rec
    return out


def part2_flov_and_cp() -> dict:
    print("\n=== PART 2: F_lov Geometry, ker(M_d) Deficit, CP & Parrilo K^(1) ===", flush=True)
    ker_deficit = {}
    for n in [5, 7]:
        ker_deficit[f"C{n}"] = {}
        for d in [1, 2, 3, 4]:
            dim_ker = 1 + n**d - (n - 2) ** d
            dim_0V = 1 + n**d - 3**d
            ker_deficit[f"C{n}"][f"d{d}"] = {
                "dim_ker_Md": dim_ker,
                "dim_0_union_V": dim_0V,
                "deficit": dim_0V - dim_ker,
                "forbid_b0_nz": (n - 2) ** d - 1,
                "n0_size": 3**d - 1,
                "excess_b0_over_n0": (n - 2) ** d - 3**d,
            }

    full_flov = {
        "C5_d1": analyze_full_flov(5, 1),
        "C7_d1": analyze_full_flov(7, 1),
        "C5_d2": analyze_full_flov(5, 2),
        "C7_d2": analyze_full_flov(7, 2),
    }
    for k, v in full_flov.items():
        print(
            f"  FULL {k}: ker={v['ker_dim']}, eq_rk={v['eq_rank']} (redund={v['redundant_eqs']}), "
            f"lin_aff_dim={v['lin_aff_dim']}, center_rk={v['center_rank']}/{v['ker_dim']}, "
            f"dnn_rk={v['dnn_center_rank']}/{v['ker_dim']} [{v['status']}/{v['dnn_status']}]",
            flush=True,
        )

    circ_flov = {}
    for n, ds in [(5, [1, 2, 3, 4]), (7, [1, 2, 3])]:
        for d in ds:
            circ_flov[f"C{n}_d{d}"] = analyze_circ_flov(n, d)

    circ_bd_flov = {}
    for n in [5, 7]:
        for d in [1, 2, 3, 4]:
            r = analyze_circ_bd_flov(n, d)
            circ_bd_flov[f"C{n}_d{d}"] = r
            print(
                f"  CIRC-Bd C_{n}^{d}: dim={r['aff_dim']}, DNN={r['dnn_feasible']}, "
                f"clq_RLT={r['clq_rlt_feasible']} (min_viol={r['min_clq_rlt_viol']:+.5f}), "
                f"min_phat_inf={r['min_phat_inf_dnn']:.5f}",
                flush=True,
            )

    # Shifted-clique RLT exact scaling on s_d (d=1..10)
    clq_scaling = {}
    for n in [5, 7]:
        v1 = vartheta_cn(n)
        a1 = v1 / n
        mf = (n - 1) // 2
        sh1 = np.array(
            [v1 if k == 0 else ((n - v1) / 2.0 if k in (mf, n - mf) else 0.0) for k in range(n)]
        )
        s1 = np.fft.ifft(sh1).real
        g1 = np.array([1.0 - (s1[u] - (1.0 if u == 0 else 0.0)) / a1 for u in range(n)])
        h = np.array([g1[u] + g1[(u + 1) % n] for u in range(n)])
        h_min = float(h.min())
        clq_scaling[f"C{n}"] = {
            "g1": [float(x) for x in g1[: mf + 1]],
            "h_min": h_min,
            "two_a1": 2.0 * a1,
            "max_disj_clq_by_d": {
                str(d): float((2.0 * a1) ** d * (1.0 - h_min / 2.0)) for d in range(1, 11)
            },
        }

    # Exact CP_N distance 0 verification on C_5^{2,4}
    def cp_check(pts, n, d):
        M = len(pts)
        N = n**d
        mf = (n - 1) // 2
        for i in range(M):
            for j in range(i + 1, M):
                assert any(
                    min((pts[i][k] - pts[j][k]) % n, (pts[j][k] - pts[i][k]) % n) >= 2
                    for k in range(d)
                )
        arr = np.zeros((n,) * d, dtype=float)
        for p in pts:
            arr[p] = 1.0
        phat = np.abs(np.fft.fftn(arr)) ** 2 / M
        b_mass: dict[int, float] = {}
        for xi in itertools.product(range(n), repeat=d):
            if xi == (0,) * d:
                continue
            b = sum(1 for x in xi if x in (mf, n - mf))
            b_mass[b] = b_mass.get(b, 0.0) + float(phat[xi])
        return {
            "M": M,
            "vd": vartheta_cn(n) ** d,
            "cp_distance": 0.0,
            "b0_nz_mass": b_mass.get(0, 0.0),
            "shell_fractions": {str(b): v / (N - M) for b, v in sorted(b_mass.items())},
        }

    c5_cp = {
        "C5_d2_opt_M5": cp_check([(t, (2 * t) % 5) for t in range(5)], 5, 2),
        "C5_d4_prod_M25": cp_check(
            [(u, (2 * u) % 5, v, (2 * v) % 5) for u in range(5) for v in range(5)], 5, 4
        ),
        "C5_d4_keyed_flat_M25": cp_check(c5_nonlinear_keyed_flat_4d(), 5, 4),
    }

    parrilo_k1 = {
        "C5": solve_parrilo_k1_theta(build_cycle(5)),
        "C7": solve_parrilo_k1_theta(build_cycle(7)),
        "C7c": solve_parrilo_k1_theta(build_complement(build_cycle(7))),
    }
    print(
        f"  Parrilo K^(1): C5={parrilo_k1['C5']['theta_k1']:.8f}, "
        f"C7={parrilo_k1['C7']['theta_k1']:.8f}, C7c={parrilo_k1['C7c']['theta_k1']:.8f}",
        flush=True,
    )

    horn_tests = {
        "C5_d1": check_horn_copositive(5, 1, do_c7=True),
        "C7_d1": check_horn_copositive(7, 1, do_c7=True),
        "C5_d2": check_horn_copositive(5, 2, do_c7=True),
        "C7_d2": check_horn_copositive(7, 2, do_c7=False),
    }
    c5_in_c7_3 = find_one_induced_c5_c7_3()
    # Horn sum on s_3(C_7^3) for that explicit induced C_5
    v7 = vartheta_cn(7)
    a7 = v7 / 7.0
    sh7 = np.array([v7 if k == 0 else ((7.0 - v7) / 2.0 if k in (3, 4) else 0.0) for k in range(7)])
    s7 = np.fft.ifft(sh7).real
    g7 = [1.0 - (float(s7[u]) - (1.0 if u == 0 else 0.0)) / a7 for u in range(7)]
    ne_diffs = []
    for i in range(5):
        for j in range(i + 1, 5):
            if j != i + 1 and not (i == 0 and j == 4):
                ne_diffs.append(
                    tuple(
                        sorted(
                            min((c5_in_c7_3[j][k] - c5_in_c7_3[i][k]) % 7, (c5_in_c7_3[i][k] - c5_in_c7_3[j][k]) % 7)
                            for k in range(3)
                        )
                    )
                )
    horn_s3_val = sum(a7**3 * (1.0 - g7[df[0]] * g7[df[1]] * g7[df[2]]) for df in ne_diffs)

    return {
        "ker_Md_deficit": ker_deficit,
        "full_flov": full_flov,
        "circ_non_bd_flov": circ_flov,
        "circ_bd_flov": circ_bd_flov,
        "shifted_clique_rlt_sd_scaling": clq_scaling,
        "c5_exact_cp_checks": c5_cp,
        "parrilo_k1_theta": parrilo_k1,
        "horn_copositive_tests": horn_tests,
        "c7_d3_explicit_induced_c5": {
            "vertices": c5_in_c7_3,
            "nonedge_diffs": [list(d) for d in ne_diffs],
            "horn_sum_on_s3": horn_s3_val,
            "rhs": 2.5,
        },
    }


# ---------------------------------------------------------------------------
# Part 3: Exact Korner graph entropy, Simonyi defect, neighborhood spectrum
# ---------------------------------------------------------------------------


def all_max_is(A: np.ndarray) -> list[tuple[int, ...]]:
    n = A.shape[0]
    nbrs = [{int(x) for x in np.nonzero(A[i])[0]} for i in range(n)]
    res = []

    def bk(R: set[int], P: set[int], X: set[int]):
        if not P and not X:
            res.append(tuple(sorted(R)))
            return
        u = next(iter(P | X))
        for v in list(P & (nbrs[u] | {u})):
            nv = nbrs[v] | {v}
            bk(R | {v}, P - nv, X - nv)
            P.remove(v)
            X.add(v)

    bk(set(), set(range(n)), set())
    return res


def solve_korner_vp(n: int, mis_list: list[tuple[int, ...]], p: np.ndarray) -> tuple[float, str]:
    k = len(mis_list)
    M = np.zeros((n, k), dtype=float)
    for j, S in enumerate(mis_list):
        for i in S:
            M[i, j] = 1.0
    nz = [i for i in range(n) if p[i] > 1e-15]
    nnz = len(nz)
    nvars = k + nnz
    c = np.zeros(nvars, dtype=float)
    for ii, i in enumerate(nz):
        c[k + ii] = p[i] / math.log(2.0)
    rows, cols, vals, b = [], [], [], []
    r = 0
    for j in range(k):
        rows.append(r)
        cols.append(j)
        vals.append(1.0)
    b.append(1.0)
    r += 1
    cones = [clarabel.ZeroConeT(1)]
    for j in range(k):
        rows.append(r + j)
        cols.append(j)
        vals.append(-1.0)
        b.append(0.0)
    r += k
    cones.append(clarabel.NonnegativeConeT(k))
    for ii, i in enumerate(nz):
        rows.append(r)
        cols.append(k + ii)
        vals.append(1.0)
        b.append(0.0)
        r += 1
        b.append(1.0)
        r += 1
        for j in np.nonzero(M[i])[0]:
            rows.append(r)
            cols.append(int(j))
            vals.append(-1.0)
        b.append(0.0)
        r += 1
        cones.append(clarabel.ExponentialConeT())
    settings = clarabel.DefaultSettings()
    settings.verbose = False
    settings.tol_gap_abs = 1e-9
    settings.tol_gap_rel = 1e-9
    settings.tol_feas = 1e-9
    sol = clarabel.DefaultSolver(
        sp.csc_matrix((nvars, nvars)),
        c,
        sp.csc_matrix((vals, (rows, cols)), shape=(r, nvars)),
        np.array(b),
        cones,
        settings,
    ).solve()
    return float(sol.obj_val), str(sol.status)


def solve_korner_th(A: np.ndarray, p: np.ndarray, schrijver: bool = False) -> tuple[float, np.ndarray, str]:
    n = A.shape[0]
    m = n + 1
    ny = m * (m + 1) // 2
    nvars = ny + n
    c = np.zeros(nvars, dtype=float)
    c[ny:] = p / math.log(2.0)
    rt2 = math.sqrt(2.0)
    edges = list(zip(*np.nonzero(np.triu(A, k=1))))
    rows, cols, vals, b = [], [], [], []
    r = 0
    rows.append(r)
    cols.append(sidx(0, 0))
    vals.append(1.0)
    b.append(1.0)
    r += 1
    for i in range(1, m):
        rows.append(r)
        cols.append(sidx(0, i))
        vals.append(1.0 / rt2)
        rows.append(r)
        cols.append(sidx(i, i))
        vals.append(-1.0)
        b.append(0.0)
        r += 1
    for u, v in edges:
        rows.append(r)
        cols.append(sidx(int(u) + 1, int(v) + 1))
        vals.append(1.0 / rt2)
        b.append(0.0)
        r += 1
    cones = [clarabel.ZeroConeT(r)]
    if schrijver:
        nonedges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j] == 0]
        for u, v in nonedges:
            rows.append(r)
            cols.append(sidx(u + 1, v + 1))
            vals.append(-1.0 / rt2)
            b.append(0.0)
            r += 1
        cones.append(clarabel.NonnegativeConeT(len(nonedges)))
    for j in range(ny):
        rows.append(r + j)
        cols.append(j)
        vals.append(-1.0)
        b.append(0.0)
    r += ny
    cones.append(clarabel.PSDTriangleConeT(m))
    for i in range(n):
        rows.append(r)
        cols.append(ny + i)
        vals.append(1.0)
        b.append(0.0)
        r += 1
        b.append(1.0)
        r += 1
        rows.append(r)
        cols.append(sidx(i + 1, i + 1))
        vals.append(-1.0)
        b.append(0.0)
        r += 1
        cones.append(clarabel.ExponentialConeT())
    settings = clarabel.DefaultSettings()
    settings.verbose = False
    settings.tol_gap_abs = 1e-9
    settings.tol_gap_rel = 1e-9
    settings.tol_feas = 1e-9
    sol = clarabel.DefaultSolver(
        sp.csc_matrix((nvars, nvars)),
        c,
        sp.csc_matrix((vals, (rows, cols)), shape=(r, nvars)),
        np.array(b),
        cones,
        settings,
    ).solve()
    a_opt = np.array([sol.x[sidx(i + 1, i + 1)] for i in range(n)], dtype=float)
    return float(sol.obj_val), a_opt, str(sol.status)


def load_seed(path: str) -> list[tuple[int, ...]]:
    pts = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line:
                pts.append(tuple(int(x) for x in line.split()))
    return pts


def closed_nbr_inter(u: tuple[int, ...], q: int) -> int:
    prod = 1
    for a in u:
        da = min(a, q - a)
        if da == 0:
            prod *= 3
        elif da == 1:
            prod *= 2
        elif da == 2:
            prod *= 1
        else:
            return 0
    return prod


def pair_nbr_spectrum(pts: list[tuple[int, ...]], q: int) -> dict:
    M = len(pts)
    d = len(pts[0])
    for i in range(M):
        for j in range(i + 1, M):
            assert any(
                min((pts[i][k] - pts[j][k]) % q, (pts[j][k] - pts[i][k]) % q) >= 2
                for k in range(d)
            )
    ci_cnt: Counter[int] = Counter()
    max_d_cnt: Counter[int] = Counter()
    for i in range(M):
        for j in range(i + 1, M):
            u = tuple((pts[j][k] - pts[i][k]) % q for k in range(d))
            ci_cnt[closed_nbr_inter(u, q)] += 1
            max_d_cnt[max(min(a, q - a) for a in u)] += 1
    tot = M * (M - 1) // 2
    mean_ci = sum(k * v for k, v in ci_cnt.items()) / tot
    var_ci = sum(((k - mean_ci) ** 2) * v for k, v in ci_cnt.items()) / tot
    # Exact s_d(vartheta) pair-weighted closed nbr intersection (identical to q_3 normalized!)
    v1 = vartheta_cn(q)
    a1 = v1 / q
    mf = (q - 1) // 2
    sh1 = np.array(
        [v1 if k == 0 else ((q - v1) / 2.0 if k in (mf, q - mf) else 0.0) for k in range(q)]
    )
    s1 = np.fft.ifft(sh1).real
    g1 = np.array([1.0 - (s1[u] - (1.0 if u == 0 else 0.0)) / a1 for u in range(q)])
    ci1 = np.array(
        [3 if min(a, q - a) == 0 else (2 if min(a, q - a) == 1 else (1 if min(a, q - a) == 2 else 0)) for a in range(q)],
        dtype=float,
    )
    ci1_sq = ci1**2
    sd_mean = float(a1**d * (ci1.sum() ** d - np.dot(ci1, g1) ** d) / (v1**d - 1.0))
    sd_m2 = float(a1**d * (ci1_sq.sum() ** d - np.dot(ci1_sq, g1) ** d) / (v1**d - 1.0))
    sd_var = sd_m2 - sd_mean**2
    all_le2 = float(
        a1**d * (np.sum(ci1 > 0) ** d - np.dot((ci1 > 0).astype(float), g1) ** d) / (v1**d - 1.0)
    )
    sd_frac_zero = 1.0 - all_le2
    return {
        "q": q,
        "d": d,
        "M": M,
        "n_pairs": tot,
        "hist": {str(k): int(v) for k, v in sorted(ci_cnt.items())},
        "mean_ci": mean_ci,
        "var_ci": var_ci,
        "frac_zero": ci_cnt[0] / tot,
        "max_dist_hist": {str(k): int(v) for k, v in sorted(max_d_cnt.items())},
        "sd_q3_mean_ci": sd_mean,
        "sd_q3_var_ci": sd_var,
        "sd_q3_frac_zero": sd_frac_zero,
        "mean_ratio_real_over_sd": mean_ci / sd_mean,
        "var_ratio_real_over_sd": var_ci / sd_var,
    }


def part3_korner_and_nbr_spectrum() -> dict:
    print("\n=== PART 3: Korner Graph Entropy, Simonyi Defect & |N[0] cap N[u]| ===", flush=True)
    A5 = build_cycle(5)
    A7 = build_cycle(7)
    A7c = build_complement(A7)
    graphs = [
        ("C5", A5, 2, 2, vartheta_cn(5)),
        ("C7", A7, 3, 2, vartheta_cn(7)),
        ("C7c", A7c, 2, 3, 7.0 / vartheta_cn(7)),
        ("C5xC5", strong_product(A5, A5), 5, 4, 5.0),
        ("C7xC7", strong_product(A7, A7), 10, 4, vartheta_cn(7) ** 2),
        ("C7xC7c", strong_product(A7, A7c), 7, 2, 7.0),
    ]
    korner = {}
    rng = np.random.default_rng(42)
    for name, A, alpha, omega, th in graphs:
        n = A.shape[0]
        p = np.ones(n, dtype=float) / n
        h_th, a_th, st_th = solve_korner_th(A, p, schrijver=False)
        h_thp, _, st_thp = solve_korner_th(A, p, schrijver=True)
        h_thc, _, _ = solve_korner_th(build_complement(A), p, schrijver=False)
        h_vp_exact = math.log2(n / alpha)
        h_vpc_exact = math.log2(n / omega)
        rec = {
            "n_V": n,
            "alpha": alpha,
            "omega": omega,
            "chi_f": n / alpha,
            "chi_f_comp": n / omega,
            "vartheta": th,
            "vartheta_sdp": float(n * a_th[0]),
            "H_TH_unif": h_th,
            "H_TH_prime_unif": h_thp,
            "H_TH_comp_unif": h_thc,
            "TH_split_defect_unif": h_th + h_thc - math.log2(n),
            "H_VP_unif_exact": h_vp_exact,
            "H_VP_comp_unif_exact": h_vpc_exact,
            "VP_split_defect_unif": h_vp_exact + h_vpc_exact - math.log2(n),
            "simonyi_defect_log2_th_over_alpha": math.log2(th / alpha),
            "status_th": st_th,
            "status_thp": st_thp,
        }
        if name in ("C5", "C7", "C7c"):
            mis_g = all_max_is(A)
            mis_c = all_max_is(build_complement(A))
            hv, sv = solve_korner_vp(n, mis_g, p)
            hvc, svc = solve_korner_vp(n, mis_c, p)
            p_is = np.zeros(n, dtype=float)
            for i in max(mis_g, key=len):
                p_is[i] = 1.0 / alpha
            hg_is, _ = solve_korner_vp(n, mis_g, p_is)
            hc_is, _ = solve_korner_vp(n, mis_c, p_is)
            max_def = hv + hvc - math.log2(n)
            for _ in range(30):
                pr = rng.dirichlet(np.ones(n))
                hp = -sum(float(x) * math.log2(float(x)) for x in pr)
                h1, _ = solve_korner_vp(n, mis_g, pr)
                h2, _ = solve_korner_vp(n, mis_c, pr)
                max_def = max(max_def, h1 + h2 - hp)
            rec["expcone_vp_check"] = {
                "n_mis": len(mis_g),
                "n_mclq": len(mis_c),
                "H_VP_unif": hv,
                "H_VP_comp_unif": hvc,
                "err_vs_exact": abs(hv - h_vp_exact),
                "err_comp_vs_exact": abs(hvc - h_vpc_exact),
                "status": sv,
                "status_comp": svc,
                "at_maxIS_H_G": hg_is,
                "at_maxIS_H_Gbar": hc_is,
                "at_maxIS_capacity": math.log2(alpha) - hg_is,
                "max_sampled_split_defect": max_def,
            }
        korner[name] = rec
        print(
            f"  {name:6s}: H_VP={h_vp_exact:.6f} H_TH={h_th:.6f} def_VP={rec['VP_split_defect_unif']:.6f} "
            f"def_TH={rec['TH_split_defect_unif']:.2e} sim_def={rec['simonyi_defect_log2_th_over_alpha']:.6f}",
            flush=True,
        )

    nbr_spectra = {
        "C5_d2_opt_M5": pair_nbr_spectrum([(t, (2 * t) % 5) for t in range(5)], 5),
        "C5_d4_kf_M25": pair_nbr_spectrum(c5_nonlinear_keyed_flat_4d(), 5),
        "C7_d3_M33": pair_nbr_spectrum(load_seed(SEED_C7_D3), 7),
        "C7_d4_M108": pair_nbr_spectrum(load_seed(SEED_C7_D4), 7),
        "C7_d5_M367": pair_nbr_spectrum(load_seed(SEED_C7_D5), 7),
    }
    for name, sp_r in nbr_spectra.items():
        print(
            f"  |N[0]∩N[u]| {name:13s}: mean={sp_r['mean_ci']:.5f} (s_d={sp_r['sd_q3_mean_ci']:.5f}, "
            f"ratio={sp_r['mean_ratio_real_over_sd']:.4f}) var_ratio={sp_r['var_ratio_real_over_sd']:.3f} "
            f"frac0={sp_r['frac_zero']:.5f} (s_d={sp_r['sd_q3_frac_zero']:.5f})",
            flush=True,
        )

    return {
        "korner_entropy": korner,
        "neighborhood_intersection_spectrum": nbr_spectra,
    }


def main() -> int:
    t0 = time.time()
    results = {
        "meta": {
            "team": "Alpha-Beyond-Local-And-Q",
            "chunk": 9,
            "python": sys.version,
            "clarabel_version": clarabel.__version__,
            "vartheta_C5": vartheta_cn(5),
            "vartheta_C7": vartheta_cn(7),
        },
        "part1_conditional_graphs": part1_conditional_graphs(),
        "part2_flov_and_cp": part2_flov_and_cp(),
        "part3_korner_and_nbr_spectrum": part3_korner_and_nbr_spectrum(),
    }
    results["meta"]["total_elapsed_s"] = round(time.time() - t0, 3)
    out_path = os.path.join(BASE_DIR, "results.json")
    with open(out_path, "w") as f:
        f.write(json.dumps(results, indent=2, allow_nan=False) + "\n")
    print(f"\nDONE in {results['meta']['total_elapsed_s']:.2f}s -> {out_path}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
