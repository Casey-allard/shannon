#!/usr/bin/env python3
r"""Move 38B Exact-Alpha Patch (STRICTLY ZERO-MATMUL, C99 bit-parallel clique coloring):
  Fixes the greedy-coloring bug in move38b's `C_BK_SRC` (`avail[w] &= au[w]` instead of
  `~au[w]`, so each color class is a CLIQUE of G and upper-bounds alpha(G)!).
  Computes exact / certified-bounded alpha(G) with 0-edge witnesses on:
    - C_5^5[(1,1,1,1,1)] (N=120)   [known exact alpha = 25]
    - C_5^7[(3,1,1,1,1)] (N=840)
    - C_5^7[(2,2,1,1,1)] (N=1260)
  Also runs a fast `alpha_qc` sanity check via SCS is NOT needed here (handled by move38b).
"""
from __future__ import annotations

import ast
import ctypes
import itertools
import json
import os
import subprocess
import time
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import numpy as np

HERE = Path(__file__).resolve().parent

C_BK_FIX_SRC = r"""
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

/* Greedy CLIQUE coloring upper bound on candidate set P for max independent set of G.
 * Each color class is pairwise ADJACENT in G (a clique), so any IS picks <= 1 vertex per color.
 * Note: adj[u] has bit u = 0, so `avail[w] &= au[w]` automatically clears u as well.
 * Vertices are consumed in pre-sorted descending-degree order when avail is iterated. */
static int clique_color_ub(const uint64_t *adj, int nw, const uint64_t *P,
                           const int *deg_rank, int n_rank, int *order, int *colors) {
    int k = 0;
    int col_idx = 0;
    uint64_t rem[24];
    memcpy(rem, P, (size_t)nw * sizeof(uint64_t));
    int rem_cnt = popc_arr(rem, nw);
    int rpos = 0;
    while (rem_cnt > 0) {
        int v = -1;
        while (rpos < n_rank) {
            int cand_v = deg_rank[rpos++];
            if ((rem[cand_v >> 6] >> (cand_v & 63)) & 1ULL) {
                v = cand_v;
                break;
            }
        }
        if (v < 0) break;
        col_idx++;
        uint64_t avail[24];
        memcpy(avail, rem, (size_t)nw * sizeof(uint64_t));
        int u = v;
        while (u >= 0) {
            order[k] = u;
            colors[k] = col_idx;
            k++;
            rem[u >> 6] &= ~(1ULL << (u & 63));
            rem_cnt--;
            const uint64_t *au = adj + (size_t)u * nw;
            for (int w = 0; w < nw; w++) avail[w] &= au[w];
            u = first_bit(avail, nw);
        }
    }
    return k;
}

typedef struct {
    int N, nw;
    const uint64_t *adj;
    const int *deg_rank;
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
    int m = clique_color_ub(ctx->adj, nw, cand, ctx->deg_rank, ctx->N, order, colors);
    /* Build mask_keep incrementally from full set down to order[0..i-1] */
    uint64_t mask_keep[24];
    memset(mask_keep, 0, (size_t)nw * sizeof(uint64_t));
    for (int j = 0; j < m; j++) {
        int u = order[j];
        mask_keep[u >> 6] |= (1ULL << (u & 63));
    }
    for (int i = m - 1; i >= 0; i--) {
        if (depth + colors[i] <= ctx->best) return;
        int v = order[i];
        mask_keep[v >> 6] &= ~(1ULL << (v & 63));
        ctx->cur_set[depth] = v;
        uint64_t next[24];
        const uint64_t *av = ctx->adj + (size_t)v * nw;
        for (int w = 0; w < nw; w++) next[w] = (cand[w] & ~av[w]) & mask_keep[w];
        bnb_is(ctx, next, depth + 1);
        if (ctx->timed_out) return;
    }
}

/* Also verify greedy clique coloring on a simple known upper bound: max over depth-1 subproblems */
int solve_vt_max_is(int N, int nw, const uint64_t *adj, const int *deg_rank,
                    double time_lim, int init_lb, const int *init_set,
                    int *out_best_set, int *out_timed_out, uint64_t *out_nodes, int *out_color_ub) {
    BKCtx ctx;
    memset(&ctx, 0, sizeof(ctx));
    ctx.N = N; ctx.nw = nw; ctx.adj = adj; ctx.deg_rank = deg_rank;
    ctx.best = 1; ctx.best_set[0] = 0; ctx.cur_set[0] = 0;
    if (init_lb > 1) {
        ctx.best = init_lb;
        memcpy(ctx.best_set, init_set, (size_t)init_lb * sizeof(int));
    }
    ctx.deadline = now_s() + time_lim;
    uint64_t cand[24];
    memset(cand, 0, (size_t)nw * sizeof(uint64_t));
    for (int i = 1; i < N; i++) {
        if (!((adj[i >> 6] >> (i & 63)) & 1ULL)) {
            cand[i >> 6] |= (1ULL << (i & 63));
        }
    }
    int order[1280], colors[1280];
    int m = clique_color_ub(adj, nw, cand, deg_rank, N, order, colors);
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
        if isinstance(node, ast.BinOp) and isinstance(node.op, ast.MatMult):
            bad.append(f"MatMult@{node.lineno}")
        elif isinstance(node, ast.Attribute) and node.attr in forbid:
            bad.append(f".{node.attr}@{node.lineno}")
    for tok in ("dgemm", "sgemm", "cblas_", "lapack"):
        if tok in C_BK_FIX_SRC.lower():
            bad.append(f"C_BK_FIX_SRC:{tok}")
    assert not bad, f"ZERO-MATMUL GATE FAILED: {bad}"


def make_type_graph_packed(counts: tuple[int, ...]) -> tuple[list[tuple[int, ...]], np.ndarray, int, int]:
    let = [c for c, cnt in enumerate(counts) for _ in range(cnt)]
    T = sorted(set(itertools.permutations(let)))
    N = len(T)
    nw = (N + 63) // 64
    adj = np.zeros((N, nw), dtype=np.uint64)
    CLOSE5 = [(1 << x) | (1 << ((x + 1) % 5)) | (1 << ((x + 4) % 5)) for x in range(5)]
    for i in range(N):
        ti = T[i]
        for j in range(i + 1, N):
            tj = T[j]
            ok = True
            for p in range(len(ti)):
                if not ((CLOSE5[ti[p]] >> tj[p]) & 1):
                    ok = False
                    break
            if ok:
                adj[i, j >> 6] |= np.uint64(1) << np.uint64(j & 63)
                adj[j, i >> 6] |= np.uint64(1) << np.uint64(i & 63)
    return T, adj, N, nw


def make_deg_rank(adj: np.ndarray, N: int, nw: int) -> np.ndarray:
    degs = []
    for i in range(N):
        d = 0
        for w in range(nw):
            d += int(adj[i, w]).bit_count()
        degs.append((-d, i))
    degs.sort()
    return np.array([i for _, i in degs], dtype=np.int32)


def main() -> None:
    t0 = time.perf_counter()
    ast_zero_matmul_check(Path(__file__).resolve())
    print("[Gate] AST ZERO-MATMUL CHECK PASSED", flush=True)

    c_path = HERE / "m38b_bk_fix.c"
    so_path = HERE / "m38b_bk_fix.so"
    c_path.write_text(C_BK_FIX_SRC)
    subprocess.check_call(["gcc", "-O3", "-march=native", "-shared", "-fPIC", str(c_path), "-o", str(so_path)])
    lib = ctypes.CDLL(str(so_path))
    lib.solve_vt_max_is.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_uint64), ctypes.POINTER(ctypes.c_int),
        ctypes.c_double, ctypes.c_int, ctypes.POINTER(ctypes.c_int),
        ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int),
        ctypes.POINTER(ctypes.c_uint64), ctypes.POINTER(ctypes.c_int),
    ]

    results = {}
    for nm, counts, tlim in [
        ("C5_5_11111", (1, 1, 1, 1, 1), 60.0),
        ("C5_7_31111", (3, 1, 1, 1, 1), 120.0),
        ("C5_7_22111", (2, 2, 1, 1, 1), 120.0),
    ]:
        ts = time.perf_counter()
        T, adj, N, nw = make_type_graph_packed(counts)
        deg_rank = make_deg_rank(adj, N, nw)
        best_buf = (ctypes.c_int * 256)()
        init_buf = (ctypes.c_int * 256)()
        to_flag = ctypes.c_int(0)
        nodes = ctypes.c_uint64(0)
        cub = ctypes.c_int(0)
        alpha = lib.solve_vt_max_is(
            N, nw,
            adj.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
            deg_rank.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
            tlim, 0, init_buf,
            best_buf, ctypes.byref(to_flag), ctypes.byref(nodes), ctypes.byref(cub),
        )
        witness = [int(best_buf[i]) for i in range(alpha)]
        # Verify 0 edges
        CLOSE5 = [(1 << x) | (1 << ((x + 1) % 5)) | (1 << ((x + 4) % 5)) for x in range(5)]
        for a in range(alpha):
            for b in range(a + 1, alpha):
                ta, tb = T[witness[a]], T[witness[b]]
                ok = True
                for p in range(len(ta)):
                    if not ((CLOSE5[ta[p]] >> tb[p]) & 1):
                        ok = False
                        break
                assert not ok, f"EDGE FOUND in {nm}: {ta} -- {tb}"
        dt = time.perf_counter() - ts
        results[nm] = {
            "N": N, "nw": nw, "counts": list(counts),
            "alpha_lb": int(alpha), "exact": bool(to_flag.value == 0),
            "clique_color_ub_init": int(cub.value),
            "bk_nodes": int(nodes.value),
            "elapsed_s": round(dt, 3),
            "witness_words": [list(T[idx]) for idx in witness],
        }
        print(f"  [{nm}] N={N} alpha={alpha}(exact={to_flag.value==0}, clique_cub={cub.value}) nodes={nodes.value} ({dt:.2f}s)", flush=True)

    # Sanity check: C5_5_11111 must be EXACT 25!
    assert results["C5_5_11111"]["alpha_lb"] == 25 and results["C5_5_11111"]["exact"], results["C5_5_11111"]

    out = {"elapsed_s": round(time.perf_counter() - t0, 3), "graphs": results}
    (HERE / "move38b_exact_alpha_patch_out.json").write_text(json.dumps(out, indent=2))
    print(f"Move 38B exact-alpha patch complete in {out['elapsed_s']}s", flush=True)


if __name__ == "__main__":
    main()
