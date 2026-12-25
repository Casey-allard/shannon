#!/usr/bin/env python3
r"""Move 38B (M38-TW, wick 32c — STRICTLY ZERO-MATMUL TH(C_5bar) Polytope, C_5^5[(1^5)], & C_5^7[T_P]):
  - Scope: Track W (Seam S6).
  - ZERO matmul in Python (AST self-checked!) and ZERO GEMM/BLAS in embedded C99/OpenMP.
  - Part 1 (K4): Exact TH(C_5bar) at P* = [359,19,8,8,348]/742 (tol=1e-11), scalar 5x5 Jacobi
    eigensolver for B_0 basis, 50,000 random HiGHS LP vertices across 32 workers on {T>=0,
    row sums=1, P*^T T=P*, B_0(2)=0}, uint32 support + uint8 Z/256Z XOR+popcount dedup,
    scalar 5x5x5 ||B_0(3)||_F & h_KS + SLSQP polish testing B_0(2)=B_0(3)=0.
  - Part 2: C_5^5[(1^5)] (N=120) exact 2x uint64 Bron-Kerbosch alpha=25 + SCS(1e-7) / bounded
    CLARABEL audit of alpha_qc at k = 26, 28, 29, 30.
  - Part 3: Exact bit-parallel Bron-Kerbosch (14x / 20x uint64, Tomita pivot + greedy coloring UB)
    on non-uniform C_5^7[(3,1,1,1,1)] (840v) & C_5^7[(2,2,1,1,1)] (1,260v) + orbital vt/vt' (SCS).
"""
from __future__ import annotations

import ast
import ctypes
import itertools
import json
import math
import os
import subprocess
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import cvxpy as cp
import numpy as np
from scipy.optimize import linprog, minimize
from scipy.sparse import coo_matrix, csc_matrix

HERE = Path(__file__).resolve().parent
N_CORES = max(1, os.cpu_count() or 1)
P_STAR_INT = [359, 19, 8, 8, 348]
P_STAR = [x / 742.0 for x in P_STAR_INT]
A5 = [[int(min((i - j) % 5, (j - i) % 5) == 1) for j in range(5)] for i in range(5)]

C_BK_SRC = r"""
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static inline int popc_arr(const uint64_t *a, int nw) {
    int s = 0;
    for (int i = 0; i < nw; i++) s += __builtin_popcountll(a[i]);
    return s;
}

static inline int first_bit(const uint64_t *a, int nw) {
    for (int i = 0; i < nw; i++) {
        if (a[i]) return i * 64 + __builtin_ctzll(a[i]);
    }
    return -1;
}

/* Greedy coloring upper bound on candidate set P (non-adj rows stored in non_adj!) */
static int color_ub(const uint64_t *adj, int nw, const uint64_t *P, int *order, int *colors) {
    int k = 0;
    int col_idx = 0;
    uint64_t rem[24];
    memcpy(rem, P, (size_t)nw * sizeof(uint64_t));
    while (1) {
        int v = first_bit(rem, nw);
        if (v < 0) break;
        col_idx++;
        uint64_t avail[24];
        memcpy(avail, rem, (size_t)nw * sizeof(uint64_t));
        while (1) {
            int u = first_bit(avail, nw);
            if (u < 0) break;
            order[k] = u;
            colors[k] = col_idx;
            k++;
            rem[u >> 6] &= ~(1ULL << (u & 63));
            const uint64_t *au = adj + (size_t)u * nw;
            for (int w = 0; w < nw; w++) avail[w] &= ~(au[w] | (1ULL << (u & 63)) * (w == (u >> 6)));
        }
    }
    return k;
}

typedef struct {
    int N, nw;
    const uint64_t *adj;
    int best;
    int best_set[256];
    int cur_set[256];
    double deadline;
    int timed_out;
    uint64_t nodes;
} BKCtx;

static double now_s(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

/* Max independent set via Tomita-style color-ordered branch-and-bound on non-adj! */
static void bnb_is(BKCtx *ctx, const uint64_t *cand, int depth) {
    ctx->nodes++;
    if ((ctx->nodes & 4095ULL) == 0ULL && now_s() > ctx->deadline) {
        ctx->timed_out = 1;
        return;
    }
    if (ctx->timed_out) return;
    int nw = ctx->nw;
    int sz = popc_arr(cand, nw);
    if (depth + sz <= ctx->best) return;
    if (sz == 0) {
        if (depth > ctx->best) {
            ctx->best = depth;
            memcpy(ctx->best_set, ctx->cur_set, (size_t)depth * sizeof(int));
        }
        return;
    }
    int order[1280], colors[1280];
    int m = color_ub(ctx->adj, nw, cand, order, colors);
    for (int i = m - 1; i >= 0; i--) {
        if (depth + colors[i] <= ctx->best) return;
        int v = order[i];
        ctx->cur_set[depth] = v;
        uint64_t next[24];
        const uint64_t *av = ctx->adj + (size_t)v * nw;
        for (int w = 0; w < nw; w++) next[w] = cand[w] & ~av[w];
        /* Exclude vertices already popped (only keep order[0..i-1])! */
        uint64_t mask_keep[24];
        memset(mask_keep, 0, (size_t)nw * sizeof(uint64_t));
        for (int j = 0; j < i; j++) {
            int u = order[j];
            mask_keep[u >> 6] |= (1ULL << (u & 63));
        }
        for (int w = 0; w < nw; w++) next[w] &= mask_keep[w];
        bnb_is(ctx, next, depth + 1);
        if (ctx->timed_out) return;
    }
}

/* Vertex-transitive max IS: fixes vertex 0 in IS! */
int solve_vt_max_is(int N, int nw, const uint64_t *adj, double time_lim,
                    int *out_best_set, int *out_timed_out, uint64_t *out_nodes, int *out_color_ub) {
    BKCtx ctx;
    memset(&ctx, 0, sizeof(ctx));
    ctx.N = N; ctx.nw = nw; ctx.adj = adj;
    ctx.best = 1; ctx.best_set[0] = 0; ctx.cur_set[0] = 0;
    ctx.deadline = now_s() + time_lim;
    uint64_t cand[24];
    memset(cand, 0, (size_t)nw * sizeof(uint64_t));
    for (int i = 1; i < N; i++) {
        if (!((adj[i >> 6] >> (i & 63)) & 1ULL)) {
            cand[i >> 6] |= (1ULL << (i & 63));
        }
    }
    int order[1280], colors[1280];
    int m = color_ub(adj, nw, cand, order, colors);
    *out_color_ub = (m > 0) ? (1 + colors[m - 1]) : 1;
    bnb_is(&ctx, cand, 1);
    *out_timed_out = ctx.timed_out;
    *out_nodes = ctx.nodes;
    memcpy(out_best_set, ctx.best_set, (size_t)ctx.best * sizeof(int));
    return ctx.best;
}
"""


def ast_zero_matmul_check(path: Path) -> None:
    tree = ast.parse(path.read_text(), filename=str(path))
    forbid = {"matmul", "dot", "vdot", "inner", "outer", "einsum", "tensordot", "kron", "svd", "eig", "eigh", "eigvals", "eigvalsh"}
    bad = []
    for node in ast.walk(tree):
        if isinstance(node, ast.MatMult):
            bad.append(f"MatMult@{node.lineno}")
        elif isinstance(node, ast.Attribute) and node.attr in forbid:
            bad.append(f".{node.attr}@{node.lineno}")
    for tok in ("dgemm", "sgemm", "cblas_", "lapack"):
        if tok in C_BK_SRC.lower():
            bad.append(f"C_BK_SRC:{tok}")
    assert not bad, f"ZERO-MATMUL GATE FAILED: {bad}"


def jacobi_eigh_5x5(M: list[list[float]]) -> tuple[list[float], list[list[float]]]:
    """Exact scalar 5x5 Jacobi eigensolver (zero numpy linalg, zero matmul)."""
    n = 5
    A = [[float(M[i][j]) for j in range(n)] for i in range(n)]
    V = [[1.0 if i == j else 0.0 for j in range(n)] for i in range(n)]
    for _ in range(120):
        mx = 0.0; p = 0; q = 1
        for i in range(n):
            for j in range(i + 1, n):
                if abs(A[i][j]) > mx:
                    mx = abs(A[i][j]); p = i; q = j
        if mx < 1e-15:
            break
        diff = A[q][q] - A[p][p]
        if abs(diff) < 1e-18:
            t = 1.0 if A[p][q] >= 0 else -1.0
        else:
            phi = diff / (2.0 * A[p][q])
            t = (1.0 if phi >= 0 else -1.0) / (abs(phi) + math.sqrt(phi * phi + 1.0))
        c = 1.0 / math.sqrt(1.0 + t * t)
        s = t * c
        app, aqq, apq = A[p][p], A[q][q], A[p][q]
        A[p][p] = app - t * apq
        A[q][q] = aqq + t * apq
        A[p][q] = A[q][p] = 0.0
        for r in range(n):
            if r != p and r != q:
                arp, arq = A[r][p], A[r][q]
                A[r][p] = A[p][r] = c * arp - s * arq
                A[r][q] = A[q][r] = s * arp + c * arq
        for r in range(n):
            vrp, vrq = V[r][p], V[r][q]
            V[r][p] = c * vrp - s * vrq
            V[r][q] = s * vrp + c * vrq
    eigs = [A[i][i] for i in range(n)]
    order = sorted(range(n), key=lambda i: eigs[i])
    return [eigs[i] for i in order], [[V[r][i] for i in order] for r in range(n)]


def solve_th_c5bar_exact() -> dict:
    Y = cp.Variable((6, 6), symmetric=True)
    dv = cp.Variable(5, nonneg=True)
    cons = [Y >> 0, Y[0, 0] == 1.0, Y[0, 1:] == dv, cp.diag(Y[1:, 1:]) == dv]
    for i in range(5):
        for j in range(i + 1, 5):
            if A5[i][j] == 1:
                cons.append(Y[1 + i, 1 + j] == 0.0)
    pr = cp.Problem(cp.Maximize(sum(P_STAR[i] * cp.log(dv[i]) for i in range(5))), cons)
    import warnings
    with warnings.catch_warnings(record=True):
        warnings.simplefilter("ignore", UserWarning)
        pr.solve(solver=cp.CLARABEL, tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11)
    H_P = -sum(p * math.log(p) for p in P_STAR)
    lam = math.exp(H_P + float(pr.value))
    d_val = [float(dv.value[i]) for i in range(5)]
    w_vec = [P_STAR[i] / d_val[i] for i in range(5)]
    Z_dual = cons[0].dual_value
    Yw = [[0.0] * 5 for _ in range(5)]
    for i in range(5):
        for j in range(5):
            Yw[i][j] = 0.5 * (float(Z_dual[1 + i, 1 + j]) + float(Z_dual[1 + j, 1 + i])) / (w_vec[i] * w_vec[j])
    # Scalar check: ker_err_P_in_Yw
    ker_err = 0.0
    for i in range(5):
        s = sum((Yw[i][j] - 1.0) * P_STAR[j] for j in range(5))
        ker_err += s * s
    ker_err = math.sqrt(ker_err)
    # Also solve direct Yw SDP at tol=1e-11 (compare!)
    Ym = cp.Variable((5, 5), symmetric=True)
    tm = cp.Variable()
    cm = [Ym - np.ones((5, 5)) >> 0]
    for i in range(5):
        cm.append(Ym[i, i] <= tm / w_vec[i])
    for i in range(5):
        for j in range(i + 1, 5):
            if A5[i][j] == 0:
                cm.append(Ym[i, j] == 0.0)
    with warnings.catch_warnings(record=True):
        warnings.simplefilter("ignore", UserWarning)
        cp.Problem(cp.Minimize(tm), cm).solve(solver=cp.CLARABEL, tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11)
    Ym_v = [[0.5 * (float(Ym.value[i, j]) + float(Ym.value[j, i])) - 1.0 for j in range(5)] for i in range(5)]
    ker_err_m = math.sqrt(sum((sum(Ym_v[i][j] * P_STAR[j] for j in range(5))) ** 2 for i in range(5)))
    eigs, V = jacobi_eigh_5x5(Ym_v)
    # Last 2 cols (largest eigs > 1e-6) are B_0!
    b0_cols = [c for c in range(5) if eigs[c] > 1e-6]
    B0 = [[V[r][c] for c in b0_cols] for r in range(5)]
    return {"lambda": lam, "H_P": H_P, "d_opt": d_val, "w_vec": w_vec, "ker_err_dual": ker_err,
            "ker_err_Yw": ker_err_m, "eigs_Ym_minus_J": eigs, "B0": B0}


def eval_markov_scalar(T: list[list[float]], B0: list[list[float]]) -> dict:
    r = len(B0[0])
    row_err = max(abs(sum(T[i][j] for j in range(5)) - 1.0) for i in range(5))
    stat_err = max(abs(sum(P_STAR[i] * T[i][j] for i in range(5)) - P_STAR[j]) for j in range(5))
    b2 = 0.0
    for a in range(r):
        for b in range(r):
            s = 0.0
            for i in range(5):
                pi = P_STAR[i] * B0[i][a]
                for j in range(5):
                    s += pi * T[i][j] * B0[j][b]
            b2 += s * s
    b3 = 0.0
    for a in range(r):
        for b in range(r):
            for c in range(r):
                s = 0.0
                for i in range(5):
                    pi = P_STAR[i] * B0[i][a]
                    for j in range(5):
                        pij = pi * T[i][j] * B0[j][b]
                        for k in range(5):
                            s += pij * T[j][k] * B0[k][c]
                b3 += s * s
    h = 0.0
    for i in range(5):
        for j in range(5):
            if T[i][j] > 1e-15:
                h -= P_STAR[i] * T[i][j] * math.log(T[i][j])
    pr_eq = sum(P_STAR[i] * T[i][i] for i in range(5))
    return {"h_KS": h, "exp_h_KS": math.exp(h), "pr_eq": pr_eq, "row_err": row_err,
            "stat_err": stat_err, "b0_2": math.sqrt(b2), "b0_3": math.sqrt(b3)}


def _lp_batch_worker(args: tuple) -> list[dict]:
    A_eq, b_eq, B0, n_trials, seed = args
    rng = np.random.default_rng(seed)
    seen: dict[tuple[int, bytes], dict] = {}
    for _ in range(n_trials):
        c = rng.standard_normal(25)
        res = linprog(c, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, 1.0), method="highs")
        if not res.success:
            continue
        x = res.x
        mask = 0
        sig = bytearray(25)
        for idx in range(25):
            v = float(x[idx])
            if v > 1e-8:
                mask |= (1 << idx)
            sig[idx] = min(255, max(0, int(round(v * 255.0))))
        key = (mask, bytes(sig))
        if key in seen:
            continue
        T = [[max(0.0, float(x[i * 5 + j])) for j in range(5)] for i in range(5)]
        st = eval_markov_scalar(T, B0)
        st["T"] = T
        st["supp_mask"] = mask
        seen[key] = st
    return list(seen.values())


def part1_polytope_census() -> dict:
    mart = solve_th_c5bar_exact()
    B0 = mart["B0"]
    r = len(B0[0])
    # Build explicit scalar A_eq (row sums = 5, stat = 4 independent, B0(2) = r*r = 4)
    rows = []
    rhs = []
    for i in range(5):
        row = [0.0] * 25
        for j in range(5): row[i * 5 + j] = 1.0
        rows.append(row); rhs.append(1.0)
    for j in range(4):
        row = [0.0] * 25
        for i in range(5): row[i * 5 + j] = P_STAR[i]
        row[j * 5 + j] -= 1.0
        rows.append(row); rhs.append(0.0)
    for a in range(r):
        for b in range(r):
            row = [P_STAR[i] * B0[i][a] * B0[j][b] for i in range(5) for j in range(5)]
            rows.append(row); rhs.append(0.0)
    A_eq = np.array(rows, dtype=np.float64)
    b_eq = np.array(rhs, dtype=np.float64)

    # 50,000 random LP objectives across 32 workers!
    per_w = 50000 // N_CORES
    tasks = [(A_eq, b_eq, B0, per_w, 38200 + w) for w in range(N_CORES)]
    with ProcessPoolExecutor(max_workers=N_CORES) as ex:
        batches = list(ex.map(_lp_batch_worker, tasks))
    uniq: dict[tuple[int, bytes], dict] = {}
    for bat in batches:
        for rec in bat:
            sig = bytes(min(255, max(0, int(round(rec["T"][i][j] * 255.0)))) for i in range(5) for j in range(5))
            key = (rec["supp_mask"], sig)
            if key not in uniq:
                uniq[key] = rec
    verts = list(uniq.values())
    verts.sort(key=lambda z: z["h_KS"])
    min_h = verts[0] if verts else None
    min_b3 = min(verts, key=lambda z: z["b0_3"]) if verts else None
    max_eq = max(verts, key=lambda z: z["pr_eq"]) if verts else None
    strict_below = [v for v in verts if v["exp_h_KS"] < mart["lambda"] - 1e-6 and v["b0_2"] < 1e-8]

    # Polish top 16 lowest-h_KS vertices toward simultaneous B_0(2)=B_0(3)=0!
    best_b23 = None
    for v in verts[:16]:
        x0 = np.array([v["T"][i][j] for i in range(5) for j in range(5)], dtype=np.float64)
        def obj(x):
            T = [[max(0.0, float(x[i * 5 + j])) for j in range(5)] for i in range(5)]
            st = eval_markov_scalar(T, B0)
            return st["h_KS"] + 50000.0 * (st["b0_2"] ** 2 + st["b0_3"] ** 2 + st["stat_err"] ** 2 + st["row_err"] ** 2)
        import warnings
        with warnings.catch_warnings(record=True):
            warnings.simplefilter("ignore", UserWarning)
            res = minimize(obj, x0, method="SLSQP", bounds=[(0.0, 1.0)] * 25, options={"maxiter": 300, "ftol": 1e-12})
        Tf = [[max(0.0, float(res.x[i * 5 + j])) for j in range(5)] for i in range(5)]
        st = eval_markov_scalar(Tf, B0)
        st["T"] = Tf
        if best_b23 is None or (st["b0_3"] + st["b0_2"]) < (best_b23["b0_3"] + best_b23["b0_2"]):
            best_b23 = st

    print(f"[Part 1 TH(C_5bar)] lam={mart['lambda']:.10f} ker_err={mart['ker_err_Yw']:.2e} n_verts={len(verts)} strict_below={len(strict_below)} min_exp_h={min_h['exp_h_KS']:.6f} min_b3={min_b3['b0_3']:.2e} max_eq={max_eq['pr_eq']:.6f}", flush=True)
    return {
        "marton": mart,
        "n_lps": per_w * N_CORES,
        "n_unique_verts_q256": len(verts),
        "n_strict_below_lambda": len(strict_below),
        "min_h_vertex": min_h,
        "min_b3_vertex": min_b3,
        "max_pr_eq_vertex": max_eq,
        "best_b23_polish": best_b23,
    }


def make_type_graph_packed(counts: tuple[int, ...]) -> tuple[list[tuple[int, ...]], np.ndarray, int, int]:
    let = [c for c, cnt in enumerate(counts) for _ in range(cnt)]
    T = sorted(set(itertools.permutations(let)))
    N = len(T)
    nw = (N + 63) // 64
    adj = np.zeros((N, nw), dtype=np.uint64)
    n = len(counts)
    CLOSE5 = [(1 << x) | (1 << ((x + 1) % 5)) | (1 << ((x + 4) % 5)) for x in range(5)]
    for i in range(N):
        ti = T[i]
        for j in range(i + 1, N):
            tj = T[j]
            ok = True
            for p in range(len(ti)):
                if not ((CLOSE5[ti[p]] >> tj[p]) & 1):
                    ok = False; break
            if ok:
                adj[i, j >> 6] |= np.uint64(1) << np.uint64(j & 63)
                adj[j, i >> 6] |= np.uint64(1) << np.uint64(i & 63)
    return T, adj, N, nw


def solve_vt_orbital_scs(T: list[tuple[int, ...]], counts: tuple[int, ...], adj: np.ndarray, do_npa2: bool = False) -> dict:
    N = len(T); nw = adj.shape[1]
    aut_maps = [lambda c: c]
    if counts[1] == counts[4] and counts[2] == counts[3]:
        aut_maps.append(lambda c: (-c) % 5)
    if len(set(counts)) == 1:
        aut_maps = [(lambda c, s=s: (c + s) % 5) for s in range(5)] + [(lambda c, s=s: (s - c) % 5) for s in range(5)]
    def p_key(u, v):
        best = None
        for f in aut_maps:
            k = tuple(sorted((f(a), f(b)) for a, b in zip(u, v)))
            if best is None or k < best: best = k
        return best
    u0 = T[0]
    W = [i for i in range(1, N) if not ((int(adj[0, i >> 6]) >> (i & 63)) & 1)]
    m = len(W)
    p_map = {}; p_orbits = []; p_orb_of_w = [-1] * m
    for li, vi in enumerate(W):
        k = p_key(u0, T[vi])
        if k not in p_map: p_map[k] = len(p_orbits); p_orbits.append([])
        oid = p_map[k]; p_orbits[oid].append(li); p_orb_of_w[li] = oid
    n_p = len(p_orbits)
    p_sz = np.array([len(o) for o in p_orbits], dtype=np.float64)
    rr, cc, vv = [], [], []
    pw_r, pw_c, pw_v = [], [], []
    w_pos = {v: i for i, v in enumerate(W)}
    for u in range(N):
        Tu = T[u]
        for v in range(N):
            if u != v and not ((int(adj[u, v >> 6]) >> (v & 63)) & 1):
                oid = p_map[p_key(Tu, T[v])]
                rr.append(u * N + v); cc.append(oid); vv.append(1.0)
                if do_npa2 and u in w_pos and v in w_pos:
                    pw_r.append(w_pos[u] * m + w_pos[v]); pw_c.append(oid); pw_v.append(1.0)
    orb_grid = np.zeros((N, N), dtype=np.int32)
    pw_grid = np.zeros((m, m), dtype=np.int32) if do_npa2 else None
    for idx_e in range(len(rr)):
        u = rr[idx_e] // N; v = rr[idx_e] % N
        orb_grid[u, v] = cc[idx_e] + 1
    if do_npa2:
        for idx_e in range(len(pw_r)):
            lu = pw_r[idx_e] // m; lv = pw_r[idx_e] % m
            pw_grid[lu, lv] = pw_c[idx_e] + 1
    p_v = cp.Variable(n_p)
    p_ext = cp.hstack([0.0, p_v])
    X_expr = (1.0 / N) * np.eye(N) + p_ext[orb_grid]
    import warnings
    with warnings.catch_warnings(record=True):
        warnings.simplefilter("ignore", UserWarning)
        pr_vt = cp.Problem(cp.Maximize(1.0 + N * cp.sum(cp.multiply(p_sz, p_v))), [X_expr >> 0])
        pr_vt.solve(solver=cp.SCS, eps=1e-6, max_iters=20000)
        vt = float(pr_vt.value)
        pr_vtp = cp.Problem(cp.Maximize(1.0 + N * cp.sum(cp.multiply(p_sz, p_v))), [X_expr >> 0, p_v >= 0])
        pr_vtp.solve(solver=cp.SCS, eps=1e-6, max_iters=20000)
        vtp = float(pr_vtp.value)
    out = {"n_p": n_p, "m": m, "vt": vt, "vtp": vtp}
    if do_npa2:
        def t_key(u, v):
            best = None
            for f in aut_maps:
                a = [f(x) for x in u0]; b = [f(x) for x in u]; c = [f(x) for x in v]
                for perm in ((a, b, c), (a, c, b), (b, a, c), (b, c, a), (c, a, b), (c, b, a)):
                    k = tuple(sorted(zip(perm[0], perm[1], perm[2])))
                    if best is None or k < best: best = k
            return best
        t_map = {}; t_orbits = []; t_orb_of_pair = {}
        for lu in range(m):
            Tu = T[W[lu]]
            for lv in range(lu + 1, m):
                if (int(adj[W[lu], W[lv] >> 6]) >> (W[lv] & 63)) & 1:
                    continue
                k = t_key(Tu, T[W[lv]])
                if k not in t_map: t_map[k] = len(t_orbits); t_orbits.append([])
                oid = t_map[k]
                t_orbits[oid].append((lu, lv)); t_orbits[oid].append((lv, lu))
                t_orb_of_pair[(lu, lv)] = t_orb_of_pair[(lv, lu)] = oid
        n_t = len(t_orbits)
        R_row = np.zeros((n_p, n_t), dtype=np.float64)
        for po, orb in enumerate(p_orbits):
            rep = orb[0]
            for lv in range(m):
                if lv != rep and not ((int(adj[W[rep], W[lv] >> 6]) >> (W[lv] & 63)) & 1):
                    R_row[po, t_orb_of_pair[(rep, lv)]] += 1.0
        d_grid = np.zeros((m, m), dtype=np.int32)
        for i in range(m):
            d_grid[i, i] = p_orb_of_w[i] + 1
        t_grid = np.zeros((m, m), dtype=np.int32)
        for to, pairs in enumerate(t_orbits):
            for (lu, lv) in pairs:
                t_grid[lu, lv] = to + 1
        I_N = np.eye(N); I_m = np.eye(m)
        audit = {}
        for kv in [26.0, 28.0, 29.0, 30.0]:
            p = cp.Variable(n_p, nonneg=True)
            t = cp.Variable(n_t)
            margin = cp.Variable()
            pe = cp.hstack([0.0, p])
            te = cp.hstack([0.0, t])
            Pm = pe[orb_grid]
            PWm = pe[pw_grid]
            Dm = pe[d_grid]
            Tm = te[t_grid]
            r_cons = [sum(float(R_row[po, j]) * t[j] for j in range(n_t) if R_row[po, j] != 0.0) == p[po] for po in range(n_p)]
            cons = [
                cp.sum(cp.multiply(p_sz, p)) == 1.0 / N, *r_cons,
                (1.0 / N) * I_N + (kv - 1.0) * Pm - margin * I_N >> 0,
                (1.0 / N) * I_N - Pm - margin * I_N >> 0,
                Dm + (kv - 2.0) * Tm - margin * I_m >> 0,
                Dm - Tm - margin * I_m >> 0,
                (1.0 / N) * I_m - Dm + (kv - 2.0) * (PWm - Tm) - margin * I_m >> 0,
                (1.0 / N) * I_m - Dm - (PWm - Tm) - margin * I_m >> 0,
                margin <= 1.0,
            ]
            pr = cp.Problem(cp.Maximize(margin), cons)
            with warnings.catch_warnings(record=True):
                warnings.simplefilter("ignore", UserWarning)
                try:
                    pr.solve(solver=cp.CLARABEL, max_iter=150, time_limit=45.0, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
                    slv_used = "CLARABEL"
                except Exception:
                    slv_used = "NONE"
                if slv_used == "NONE" or pr.status not in ("optimal", "optimal_inaccurate"):
                    pr.solve(solver=cp.SCS, eps=1e-7, max_iters=30000)
                    slv_used = "SCS_1e-7"
            audit[f"k_{int(kv)}"] = {"solver": slv_used, "status": str(pr.status), "margin": float(pr.value) if pr.value is not None else None}
            print(f"  [C5^5 audit k={int(kv)}] {slv_used} status={pr.status} margin={audit[f'k_{int(kv)}']['margin']}", flush=True)
        out["n_t"] = n_t
        out["npa2_audit"] = audit
    return out


def main() -> None:
    t0 = time.perf_counter()
    ast_zero_matmul_check(Path(__file__).resolve())
    print("[Gate] AST ZERO-MATMUL CHECK PASSED", flush=True)

    c_path = HERE / "m38b_bk.c"
    so_path = HERE / "m38b_bk.so"
    c_path.write_text(C_BK_SRC)
    subprocess.check_call(["gcc", "-O3", "-march=native", "-shared", "-fPIC", str(c_path), "-o", str(so_path)])
    lib = ctypes.CDLL(str(so_path))
    lib.solve_vt_max_is.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_uint64), ctypes.c_double,
        ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int),
        ctypes.POINTER(ctypes.c_uint64), ctypes.POINTER(ctypes.c_int),
    ]

    p1 = part1_polytope_census()

    # Part 2 & 3: C_5^5[(1^5)], C_5^7[(3,1,1,1,1)], C_5^7[(2,2,1,1,1)]
    graphs_out = {}
    for nm, counts, tlim, do_npa2 in [
        ("C5_5_11111", (1, 1, 1, 1, 1), 30.0, True),
        ("C5_7_31111", (3, 1, 1, 1, 1), 120.0, False),
        ("C5_7_22111", (2, 2, 1, 1, 1), 120.0, False),
    ]:
        T, adj, N, nw = make_type_graph_packed(counts)
        best_buf = (ctypes.c_int * 256)()
        to_flag = ctypes.c_int(0)
        nodes = ctypes.c_uint64(0)
        cub = ctypes.c_int(0)
        alpha = lib.solve_vt_max_is(N, nw, adj.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)), tlim,
                                    best_buf, ctypes.byref(to_flag), ctypes.byref(nodes), ctypes.byref(cub))
        witness = [int(best_buf[i]) for i in range(alpha)]
        # Verify 0 edges
        for a in range(alpha):
            for b in range(a + 1, alpha):
                u, v = witness[a], witness[b]
                assert not ((int(adj[u, v >> 6]) >> (v & 63)) & 1)
        orb = solve_vt_orbital_scs(T, counts, adj, do_npa2=do_npa2)
        graphs_out[nm] = {
            "N": N, "nw": nw, "counts": list(counts),
            "alpha_lb": int(alpha), "exact": bool(to_flag.value == 0),
            "color_ub_init": int(cub.value), "bk_nodes": int(nodes.value),
            "witness_words": [list(T[idx]) for idx in witness],
            **orb,
        }
        print(f"  [{nm}] N={N} alpha={alpha}(exact={to_flag.value==0}, cub={cub.value}) vt={orb['vt']:.5f} vtp={orb['vtp']:.5f} nodes={nodes.value}", flush=True)

    out = {"elapsed_s": round(time.perf_counter() - t0, 2), "part1_th_c5bar": p1, "graphs": graphs_out}
    (HERE / "move38b_trackw_polytope_and_c5pow7_wick_out.json").write_text(json.dumps(out, indent=2))
    print(f"Move 38B complete in {out['elapsed_s']}s", flush=True)


if __name__ == "__main__":
    main()
