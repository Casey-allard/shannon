#!/opt/homebrew/opt/python@3.15/bin/python3
"""Exact 3-layer forward slab polytope `t3_a0` on {0, 1, 2} x Z_7^2 (45D):
    (q_0[1..7], q_1[1..7], q_2[0..9], e_11[1..7], e_01[1..7], e_12[1..7])

For every independent set I in C_7^3 and anchor w in I (I_w = I - w ni 0):
  L = J_0 = {(y,z) : (0,y,z) in I_w}  (always contains (0,0)!)
  M = J_1 = {(y,z) : (1,y,z) in I_w}  (always disjoint from N[(0,0)]!)
  R = J_2 = {(y,z) : (2,y,z) in I_w}  (unrestricted!)
satisfy:
  M in IS(C_7^2 \\ N[(0,0)]),
  L \\ {(0,0)} in IS(Z_7^2 \\ (N[(0,0)] cup N[M])),
  R in IS(Z_7^2 \\ N[M]).

CRITICAL EXACTNESS PROPERTY:
For EVERY fixed middle layer M (only 75,904 D_4-broken sets!),
L' = L \\ {(0,0)} and R are COMPLETELY INDEPENDENT linear-weight MWIS problems
on U_L(M) and U_R(M) (where 88.7% of all M have |U(M)| <= 15!).
And for M = empty (1 case), L' and R are priced against the exact 5-case cover
of IS(C_7^2) directly.

All e_* coordinates are scaled by 49 (= count / mult8[o]), matching chunk10/chunk11.
"""
from __future__ import annotations

import ctypes
import itertools
import json
import subprocess
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parent
C9 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk9/alpha_d6_anew_p3")
C10 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk10/alpha_d6_anew_joint16d")
for _p in (str(HERE), str(C9), str(C10)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import p3_phys_tools as pt  # noqa: E402
import p3_solver as ps  # noqa: E402
import joint_p2 as jp  # noqa: E402
import twocolor_slab as tc  # noqa: E402

Q = 7
N2 = 49
ORB8 = jp.ORB8
MULT8 = jp.MULT8
ORB10 = jp.ORB10
MULT10 = jp.MULT10

C_SOURCE_T3 = r"""
#include <stdint.h>
#include <stddef.h>
#include <math.h>
#include <pthread.h>

typedef struct {
    int n_u;
    uint64_t adj_u[49];
    double w_u[49];
    double best;
    uint64_t best_mask;
    uint64_t cur_mask;
    int max_sz;
    int64_t nodes;
} MwisCtx;

static void mwis_dfs(MwisCtx *ctx, uint64_t rem, double cur_val, int cur_sz, double rem_sum) {
    ctx->nodes += 1;
    if (cur_val > ctx->best) {
        ctx->best = cur_val;
        ctx->best_mask = ctx->cur_mask;
    }
    if (!rem || cur_sz >= ctx->max_sz) return;
    if (cur_val + rem_sum + 1e-12 <= ctx->best) return;

    /* Pick lowest-index remaining vertex (sorted by w descending!) */
    int v = __builtin_ctzll(rem);
    uint64_t bit = 1ULL << v;
    uint64_t rem_without = rem ^ bit;
    double wv = ctx->w_u[v];
    double new_rem_sum = rem_sum - wv;

    /* Branch 1: include v */
    uint64_t rem_in = rem_without & ~ctx->adj_u[v];
    double in_sum = 0.0;
    uint64_t t = rem_in;
    while (t) {
        int u = __builtin_ctzll(t);
        t ^= (1ULL << u);
        in_sum += ctx->w_u[u];
    }
    if (cur_val + wv + in_sum + 1e-12 > ctx->best) {
        ctx->cur_mask |= bit;
        mwis_dfs(ctx, rem_in, cur_val + wv, cur_sz + 1, in_sum);
        ctx->cur_mask ^= bit;
    }

    /* Branch 2: exclude v */
    if (cur_val + new_rem_sum + 1e-12 > ctx->best) {
        mwis_dfs(ctx, rem_without, cur_val, cur_sz, new_rem_sum);
    }
}

static uint64_t solve_mwis_subset(
    uint64_t cand_mask,
    const uint64_t *adj49,
    const double *eff_w,
    int max_sz,
    double *out_val,
    int64_t *out_nodes
) {
    /* Extract only strictly positive weight vertices */
    int vs[49];
    double ws[49];
    int n = 0;
    uint64_t m = cand_mask;
    while (m) {
        int v = __builtin_ctzll(m);
        m ^= (1ULL << v);
        if (eff_w[v] > 0.0) {
            vs[n] = v;
            ws[n] = eff_w[v];
            n++;
        }
    }
    if (n == 0 || max_sz <= 0) {
        *out_val = 0.0;
        return 0ULL;
    }
    /* Sort by weight descending (insertion sort) */
    for (int i = 1; i < n; ++i) {
        int kv = vs[i];
        double kw = ws[i];
        int j = i - 1;
        while (j >= 0 && ws[j] < kw) {
            vs[j + 1] = vs[j];
            ws[j + 1] = ws[j];
            --j;
        }
        vs[j + 1] = kv;
        ws[j + 1] = kw;
    }

    MwisCtx ctx;
    ctx.n_u = n;
    ctx.best = 0.0;
    ctx.best_mask = 0ULL;
    ctx.cur_mask = 0ULL;
    ctx.max_sz = max_sz;
    ctx.nodes = 0;
    double tot = 0.0;
    for (int i = 0; i < n; ++i) {
        ctx.w_u[i] = ws[i];
        tot += ws[i];
        uint64_t am = 0ULL;
        uint64_t av = adj49[vs[i]];
        for (int j = 0; j < n; ++j) {
            if ((av >> vs[j]) & 1ULL) am |= (1ULL << j);
        }
        ctx.adj_u[i] = am;
    }
    uint64_t all_m = (n == 64) ? ~0ULL : ((1ULL << n) - 1ULL);
    mwis_dfs(&ctx, all_m, 0.0, 0, tot);
    *out_val = ctx.best;
    *out_nodes += ctx.nodes;

    uint64_t orig_mask = 0ULL;
    for (int i = 0; i < n; ++i) {
        if ((ctx.best_mask >> i) & 1ULL) orig_mask |= (1ULL << vs[i]);
    }
    return orig_mask;
}

/* Exact fast linear max over packed IS(C_7^2) cover (for M = empty case only) */
static uint64_t max_linear_over_cover(
    int32_t n_cov,
    const uint8_t *cov_lens,
    const uint8_t *cov_verts,
    const double *w,
    double *out_val
) {
    double best = 0.0;
    int32_t bi = -1;
    for (int32_t i = 0; i < n_cov; ++i) {
        int m = cov_lens[i];
        const uint8_t *vs = cov_verts + (size_t)i * 10;
        double s = 0.0;
        for (int j = 0; j < m; ++j) s += w[vs[j]];
        if (s > best) {
            best = s;
            bi = i;
        }
    }
    *out_val = best;
    uint64_t mask = 0ULL;
    if (bi >= 0) {
        int m = cov_lens[bi];
        const uint8_t *vs = cov_verts + (size_t)bi * 10;
        for (int j = 0; j < m; ++j) mask |= (1ULL << vs[j]);
    }
    return mask;
}

typedef struct {
    int tid;
    int n_threads;
    int32_t n_m;
    const uint8_t *m_lens;
    const uint8_t *m_verts;
    const uint64_t *adj49;
    uint64_t n0_mask;
    const double *w0;
    const double *w1;
    const double *w2;
    const double *M11;
    const double *M01;
    const double *M12;
    double init_best;
    /* outputs */
    double best_val;
    int32_t best_m_idx;
    uint64_t best_L_mask;
    uint64_t best_R_mask;
    int64_t n_pruned;
    int64_t n_nodes;
} T3WorkerArgs;

static void *t3_worker_fn(void *p) {
    T3WorkerArgs *a = (T3WorkerArgs *)p;
    int32_t start = (int32_t)(((int64_t)a->n_m * a->tid) / a->n_threads);
    int32_t end   = (int32_t)(((int64_t)a->n_m * (a->tid + 1)) / a->n_threads);

    double best_val = a->init_best;
    int32_t best_m = -1;
    uint64_t best_L = 0ULL, best_R = 0ULL;
    int64_t n_pruned = 0, n_nodes = 0;

    const uint64_t full49 = (1ULL << 49) - 1ULL;
    const uint64_t non0_base = full49 ^ a->n0_mask;

    for (int32_t mi = start; mi < end; ++mi) {
        int mm = (int)a->m_lens[mi];
        if (mm == 0) continue; /* M = empty handled in main thread via exact cover! */
        const uint8_t *mv = a->m_verts + (size_t)mi * 10;

        double val_m = 0.0;
        uint64_t u_r = full49;
        for (int i = 0; i < mm; ++i) {
            int v = mv[i];
            val_m += a->w1[v];
            val_m += a->M01[0 * 49 + v]; /* forced (0,0) in L with v in M! */
            u_r &= ~a->adj49[v];
            int v49 = v * 49;
            for (int j = i + 1; j < mm; ++j) val_m += a->M11[v49 + mv[j]];
        }
        uint64_t u_l = u_r & non0_base;

        double eff_l[49], eff_r[49];
        double ub_l = 0.0, ub_r = 0.0;
        uint64_t tm = u_r;
        while (tm) {
            int u = __builtin_ctzll(tm);
            tm ^= (1ULL << u);
            double sl = a->w0[u];
            double sr = a->w2[u];
            int u49 = u * 49;
            for (int i = 0; i < mm; ++i) {
                int v = mv[i];
                sl += a->M01[u49 + v];
                sr += a->M12[u49 + v];
            }
            eff_r[u] = sr;
            if (sr > 0.0) ub_r += sr;
            if ((u_l >> u) & 1ULL) {
                eff_l[u] = sl;
                if (sl > 0.0) ub_l += sl;
            }
        }

        if (val_m + ub_l + ub_r + 1e-11 <= best_val) {
            n_pruned++;
            continue;
        }

        int max_l = 9 - mm; /* since |L'| + 1 + |M| <= 10 */
        int max_r = 10 - mm;
        double v_l = 0.0, v_r = 0.0;
        uint64_t m_r = solve_mwis_subset(u_r, a->adj49, eff_r, max_r, &v_r, &n_nodes);
        if (val_m + ub_l + v_r + 1e-11 <= best_val) {
            n_pruned++;
            continue;
        }
        uint64_t m_l = solve_mwis_subset(u_l, a->adj49, eff_l, max_l, &v_l, &n_nodes);

        double tot = val_m + v_l + v_r;
        if (tot > best_val) {
            best_val = tot;
            best_m = mi;
            best_L = m_l | 1ULL; /* include (0,0) */
            best_R = m_r;
        }
    }

    a->best_val = best_val;
    a->best_m_idx = best_m;
    a->best_L_mask = best_L;
    a->best_R_mask = best_R;
    a->n_pruned = n_pruned;
    a->n_nodes = n_nodes;
    return NULL;
}

double price_t3_a0_exact(
    int32_t n_m,
    const uint8_t *m_lens,
    const uint8_t *m_verts,
    int32_t n_cov_l0,
    const uint8_t *cov_l0_lens,
    const uint8_t *cov_l0_verts,
    int32_t n_cov_r0,
    const uint8_t *cov_r0_lens,
    const uint8_t *cov_r0_verts,
    const uint64_t *adj49,
    uint64_t n0_mask,
    const uint8_t *pair_orb,
    const double *w0,
    const double *w1,
    const double *w2,
    const double *a11,
    const double *a01,
    const double *a12,
    int32_t n_threads,
    double init_best,
    uint64_t *out_L_mask,
    uint64_t *out_M_mask,
    uint64_t *out_R_mask,
    int64_t *out_n_pruned,
    int64_t *out_n_nodes
) {
    double M11[49 * 49], M01[49 * 49], M12[49 * 49];
    for (int i = 0; i < 49 * 49; ++i) {
        int o = pair_orb[i];
        M11[i] = a11[o];
        M01[i] = a01[o];
        M12[i] = a12[o];
    }

    /* Exact M = empty case first! */
    double v_l0 = 0.0, v_r0 = 0.0;
    uint64_t ml0 = max_linear_over_cover(n_cov_l0, cov_l0_lens, cov_l0_verts, w0, &v_l0) | 1ULL;
    uint64_t mr0 = max_linear_over_cover(n_cov_r0, cov_r0_lens, cov_r0_verts, w2, &v_r0);
    double best_val = init_best;
    uint64_t best_L = 0ULL, best_M = 0ULL, best_R = 0ULL;
    int found_any = 0;
    if (v_l0 + v_r0 > best_val) {
        best_val = v_l0 + v_r0;
        best_L = ml0;
        best_M = 0ULL;
        best_R = mr0;
        found_any = 1;
    }

    if (n_threads < 1) n_threads = 1;
    if (n_threads > 16) n_threads = 16;

    T3WorkerArgs args[16];
    pthread_t ths[16];
    for (int t = 0; t < n_threads; ++t) {
        args[t].tid = t;
        args[t].n_threads = n_threads;
        args[t].n_m = n_m;
        args[t].m_lens = m_lens;
        args[t].m_verts = m_verts;
        args[t].adj49 = adj49;
        args[t].n0_mask = n0_mask;
        args[t].w0 = w0; args[t].w1 = w1; args[t].w2 = w2;
        args[t].M11 = M11; args[t].M01 = M01; args[t].M12 = M12;
        args[t].init_best = best_val;
    }
    if (n_threads == 1) {
        t3_worker_fn(&args[0]);
    } else {
        for (int t = 1; t < n_threads; ++t) pthread_create(&ths[t], NULL, t3_worker_fn, &args[t]);
        t3_worker_fn(&args[0]);
        for (int t = 1; t < n_threads; ++t) pthread_join(ths[t], NULL);
    }

    int64_t tp = 0, tn = 0;
    for (int t = 0; t < n_threads; ++t) {
        tp += args[t].n_pruned;
        tn += args[t].n_nodes;
        if (args[t].best_m_idx >= 0 && args[t].best_val > best_val) {
            best_val = args[t].best_val;
            int mi = args[t].best_m_idx;
            uint64_t mmask = 0ULL;
            int mm = m_lens[mi];
            const uint8_t *mv = m_verts + (size_t)mi * 10;
            for (int i = 0; i < mm; ++i) mmask |= (1ULL << mv[i]);
            best_L = args[t].best_L_mask;
            best_M = mmask;
            best_R = args[t].best_R_mask;
            found_any = 1;
        }
    }
    *out_n_pruned = tp;
    *out_n_nodes = tn;
    if (found_any) {
        *out_L_mask = best_L;
        *out_M_mask = best_M;
        *out_R_mask = best_R;
    } else {
        *out_L_mask = 0ULL;
        *out_M_mask = 0ULL;
        *out_R_mask = 0ULL;
    }
    return best_val;
}
"""

_LIB_PATH = HERE / "_pricing_t3.dylib"
_LIB_CACHE: ctypes.CDLL | None = None


def compile_t3_lib(force: bool = False) -> ctypes.CDLL:
    global _LIB_CACHE
    if _LIB_CACHE is not None and not force:
        return _LIB_CACHE
    if force or not _LIB_PATH.exists():
        c_file = HERE / "_pricing_t3.c"
        c_file.write_text(C_SOURCE_T3)
        try:
            subprocess.run(
                ["clang", "-O3", "-march=native", "-Wall", "-Wextra", "-Werror",
                 "-lpthread", "-shared", "-fPIC", str(c_file), "-o", str(_LIB_PATH)],
                check=True,
            )
        finally:
            if c_file.exists():
                c_file.unlink()
    lib = ctypes.CDLL(str(_LIB_PATH))
    lib.price_t3_a0_exact.restype = ctypes.c_double
    lib.price_t3_a0_exact.argtypes = [
        ctypes.c_int32, ctypes.POINTER(ctypes.c_uint8), ctypes.POINTER(ctypes.c_uint8),
        ctypes.c_int32, ctypes.POINTER(ctypes.c_uint8), ctypes.POINTER(ctypes.c_uint8),
        ctypes.c_int32, ctypes.POINTER(ctypes.c_uint8), ctypes.POINTER(ctypes.c_uint8),
        ctypes.POINTER(ctypes.c_uint64), ctypes.c_uint64, ctypes.POINTER(ctypes.c_uint8),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.c_int32, ctypes.c_double,
        ctypes.POINTER(ctypes.c_uint64), ctypes.POINTER(ctypes.c_uint64), ctypes.POINTER(ctypes.c_uint64),
        ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int64),
    ]
    _LIB_CACHE = lib
    return lib


def cleanup_t3_lib() -> None:
    global _LIB_CACHE
    _LIB_CACHE = None
    if _LIB_PATH.exists():
        _LIB_PATH.unlink()


def eval_t3_a0(jl: list[int], jm: list[int], jr: list[int], meta: dict[str, Any]) -> np.ndarray:
    vo10 = meta["v_orb10"]
    po = meta["pair_orb8"]
    q0 = np.zeros(10); q1 = np.zeros(10); q2 = np.zeros(10)
    e11 = np.zeros(8); e01 = np.zeros(8); e12 = np.zeros(8)
    for v in jl: q0[vo10[v]] += 1.0
    for v in jm: q1[vo10[v]] += 1.0
    for v in jr: q2[vo10[v]] += 1.0
    for u in jm:
        u49 = u * 49
        for v in jm:
            if u != v:
                e11[po[u49 + v]] += 1.0
    for u in jl:
        u49 = u * 49
        for v in jm:
            e01[po[u49 + v]] += 1.0
    for u in jm:
        u49 = u * 49
        for v in jr:
            e12[po[u49 + v]] += 1.0
    q0 /= MULT10; q1 /= MULT10; q2 /= MULT10
    e11[1:] /= MULT8[1:]; e01[1:] /= MULT8[1:]; e12[1:] /= MULT8[1:]
    return np.concatenate([q0[3:], q1[3:], q2, e11[1:], e01[1:], e12[1:]])  # 45D


class ThreeLayerA0Separator:
    def __init__(self, meta: dict[str, Any], n_seed: int = 80, n_threads: int = 8):
        self.meta = meta
        self.dim = 45
        self.n_threads = n_threads
        self.lib = compile_t3_lib()

        # M = D_4-broken sets in Z_7^2 \ N[(0,0)] (75,904 sets)
        cov_a0 = tc.build_packed_cover(meta, "tc_a0", use_z2_sym=True)
        n_m = cov_a0["n_sets"]
        self.m_lens = np.maximum(0, cov_a0["lens"].astype(np.int32) - 1).astype(np.uint8)
        self.m_verts = np.zeros((n_m, 10), dtype=np.uint8)
        self.m_verts[:, :9] = cov_a0["verts"][:, 1:10]
        self.n_m = n_m

        # Exact covers for M = empty case
        self.cov_l0_lens = self.m_lens
        self.cov_l0_verts = self.m_verts
        cov_r0 = tc.build_packed_cover(meta, "tc_a2", use_z2_sym=True)
        self.cov_r0_n = cov_r0["n_sets"]
        self.cov_r0_lens = cov_r0["lens"]
        self.cov_r0_verts = cov_r0["verts"]

        self.adj49 = np.array(meta["adj"], dtype=np.uint64)
        n0_mask = 0
        for v in range(N2):
            if meta["in_N0"][v]:
                n0_mask |= (1 << v)
        self.n0_mask = ctypes.c_uint64(n0_mask)

        self._p_ml = self.m_lens.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8))
        self._p_mv = self.m_verts.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8))
        self._p_cll = self.cov_l0_lens.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8))
        self._p_clv = self.cov_l0_verts.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8))
        self._p_crl = self.cov_r0_lens.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8))
        self._p_crv = self.cov_r0_verts.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8))
        self._p_adj = self.adj49.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64))
        self._p_po = meta["pair_orb8"].ctypes.data_as(ctypes.POINTER(ctypes.c_uint8))

        self.total_price_calls = 0
        self.total_price_s = 0.0
        self.pool: list[np.ndarray] = []
        self._pool_set: set[bytes] = set()
        if n_seed > 0:
            self._add_vertex(eval_t3_a0([0], [], [], meta))
            rng = np.random.default_rng(31415)
            for _ in range(n_seed):
                r = rng.normal(size=self.dim); r /= np.linalg.norm(r)
                _, v = self.exact_max(r)
                self._add_vertex(v)

    def _add_vertex(self, v: np.ndarray) -> bool:
        key = np.round(v, 13).tobytes()
        if key in self._pool_set:
            return False
        self._pool_set.add(key)
        self.pool.append(v.copy())
        return True

    def exact_max(self, f: np.ndarray, use_pool_warmstart: bool = False) -> tuple[float, np.ndarray]:
        t0 = time.perf_counter()
        vo10 = self.meta["v_orb10"]
        fq0 = np.zeros(10); fq1 = np.zeros(10); fq2 = np.zeros(10)
        fq0[3:] = f[0:7]; fq1[3:] = f[7:14]; fq2[:] = f[14:24]
        w0 = (fq0 / MULT10)[vo10].astype(np.float64, copy=True)
        w1 = (fq1 / MULT10)[vo10].astype(np.float64, copy=True)
        w2 = (fq2 / MULT10)[vo10].astype(np.float64, copy=True)
        a11 = np.zeros(8); a01 = np.zeros(8); a12 = np.zeros(8)
        a11[1:] = 2.0 * f[24:31] / MULT8[1:]
        a01[1:] = f[31:38] / MULT8[1:]
        a12[1:] = f[38:45] / MULT8[1:]

        init_best = -1e300
        if use_pool_warmstart and self.pool:
            init_best = float(np.max(np.asarray(self.pool) @ f)) - 1e-12

        out_L = ctypes.c_uint64(0)
        out_M = ctypes.c_uint64(0)
        out_R = ctypes.c_uint64(0)
        out_p = ctypes.c_int64(0)
        out_n = ctypes.c_int64(0)
        val_c = self.lib.price_t3_a0_exact(
            self.n_m, self._p_ml, self._p_mv,
            self.n_m, self._p_cll, self._p_clv,
            self.cov_r0_n, self._p_crl, self._p_crv,
            self._p_adj, self.n0_mask, self._p_po,
            w0.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            w1.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            w2.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            a11.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            a01.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            a12.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            self.n_threads, init_best,
            ctypes.byref(out_L), ctypes.byref(out_M), ctypes.byref(out_R),
            ctypes.byref(out_p), ctypes.byref(out_n),
        )
        mL, mM, mR = int(out_L.value), int(out_M.value), int(out_R.value)
        if mL == 0 and init_best > -1e200:
            V = np.asarray(self.pool)
            v = V[int(np.argmax(V @ f))].copy()
            val_ex = float(f @ v)
        else:
            jl = [i for i in range(N2) if (mL >> i) & 1]
            jm = [i for i in range(N2) if (mM >> i) & 1]
            jr = [i for i in range(N2) if (mR >> i) & 1]
            v = eval_t3_a0(jl, jm, jr, self.meta)
            val_ex = max(float(val_c), float(f @ v))
        self.total_price_calls += 1
        self.total_price_s += time.perf_counter() - t0
        return val_ex, v

    def separate(
        self, x: np.ndarray, eps: float = 1e-4, max_cg_iters: int = 80, exact_rhs_safety: float = 1e-12
    ) -> tuple[float, np.ndarray | None, float, dict[str, Any]]:
        best_viol = -1e9
        best_f = None
        best_g = 0.0
        cg_iters = 0
        added = 0
        last_gap = 0.0
        d = self.dim
        bounds = [(-1.0, 1.0)] * d + [(-200.0, 200.0)]
        c_obj = np.concatenate([-x, [1.0]])
        for it in range(max_cg_iters):
            cg_iters = it + 1
            V = np.asarray(self.pool, dtype=np.float64)
            A_ub = np.hstack([V, -np.ones((len(V), 1), dtype=np.float64)])
            res = linprog(c_obj, A_ub=A_ub, b_ub=np.zeros(len(V)), bounds=bounds, method="highs")
            if not res.success:
                break
            lp_viol = float(-res.fun)
            if lp_viol <= eps:
                best_viol = max(best_viol, lp_viol)
                last_gap = 0.0
                break
            f = res.x[:d].copy()
            g_lp = float(res.x[d])
            g_ex, v_star = self.exact_max(f, use_pool_warmstart=True)
            gap = g_ex - g_lp
            last_gap = gap
            true_viol = float(f @ x) - (g_ex + exact_rhs_safety)
            if true_viol > best_viol:
                best_viol = true_viol
                best_f = f.copy()
                best_g = g_ex + exact_rhs_safety
            if gap > 1e-9 and self._add_vertex(v_star):
                added += 1
            if gap <= max(1e-7, 1e-3 * max(lp_viol, 1e-6)):
                break
        info = {"cg_iters": cg_iters, "added_cols": added, "pool_size": len(self.pool), "last_gap": float(last_gap)}
        if best_viol > eps and best_f is not None:
            return float(best_viol), best_f, float(best_g), info
        return float(best_viol), None, 0.0, info


def build_t3_a0_map(data: dict[str, Any], lin: dict[str, Any], phys: dict[str, Any]) -> dict[str, Any]:
    q = data["q"]; n_vars = data["n_vars"]
    P_inv, p_inv_const = lin["P_inv"], lin["p_inv_const"]
    S_map, s_const = phys["S_map"], phys["s_const"]
    orb3_kind, get_o2, canon_triple, orb3_id = phys["orb3_kind"], phys["get_o2"], phys["canon_triple"], phys["orb3_id"]
    orb2d_idx = {c: i for i, c in enumerate(ORB8)}
    yz = [(y, z) for y in range(q) for z in range(q)]

    def make_q(t, ocoords):
        Qm = np.zeros((len(ocoords), n_vars)); qc = np.zeros(len(ocoords))
        for oi, (y, z) in enumerate(ocoords):
            if max(min(t % q, (-t) % q), min(y % q, (-y) % q), min(z % q, (-z) % q)) == 1:
                continue
            o3 = get_o2((t, y, z))
            Qm[oi] = P_inv[o3]; qc[oi] = p_inv_const[o3]
        return Qm, qc

    def make_e7(t1, t2):
        E = np.zeros((7, n_vars)); c = np.zeros(7)
        o3_cnt = np.zeros((7, phys["n_orb3"]))
        for y1, z1 in yz:
            u = (t1, y1, z1)
            for y2, z2 in yz:
                d1, d2 = (y2 - y1) % q, (z2 - z1) % q
                a, b = min(d1, q - d1), min(d2, q - d2)
                if a > b: a, b = b, a
                oi = orb2d_idx.get((a, b), -1)
                if oi < 1: continue
                oi3 = orb3_id[canon_triple(u, (t2, y2, z2))]
                if orb3_kind[oi3] != "edge":
                    o3_cnt[oi - 1, oi3] += 1.0
        for oi in range(1, 8):
            fac = 1.0 / MULT8[oi]
            nz = np.flatnonzero(o3_cnt[oi - 1] > 0)
            if len(nz) > 0:
                E[oi - 1] = fac * (o3_cnt[oi - 1, nz] @ S_map[nz])
                c[oi - 1] = fac * float(o3_cnt[oi - 1, nz] @ s_const[nz])
        return E, c

    parts = [make_q(0, ORB8[1:]), make_q(1, ORB8[1:]), make_q(2, ORB10), make_e7(1, 1), make_e7(0, 1), make_e7(1, 2)]
    return {"A": np.vstack([p[0] for p in parts]), "c": np.concatenate([p[1] for p in parts])}


def run_audit_t3() -> dict[str, Any]:
    t0 = time.perf_counter()
    compile_t3_lib(force=True)
    meta = tc.build_c7sq_meta()
    sep = ThreeLayerA0Separator(meta, n_seed=60, n_threads=8)
    print(f"t3_a0 seeded: pool={len(sep.pool)}, calls={sep.total_price_calls}, "
          f"avg={1000*sep.total_price_s/max(1,sep.total_price_calls):.1f} ms/call", flush=True)

    # 1. Cross-check against 500 random valid (L, M, R) triples!
    rng = np.random.default_rng(4242)
    adj = meta["adj"]; in_N0 = meta["in_N0"]
    f_t = rng.normal(size=45); f_t /= np.linalg.norm(f_t)
    gx, vx = sep.exact_max(f_t)
    assert abs(float(f_t @ vx) - gx) <= 1e-12
    mx_exc = -1e9
    for _ in range(500):
        # random M in Z7^2 \ N[0]
        avail = ((1 << N2) - 1) & ~int(sep.n0_mask.value)
        jm = []
        while avail and rng.random() < 0.85:
            cand = [i for i in range(N2) if (avail >> i) & 1]
            v = int(rng.choice(cand))
            jm.append(v); avail &= ~adj[v]
        # U(M)
        u_r = (1 << N2) - 1
        for v in jm: u_r &= ~adj[v]
        u_l = u_r & ~int(sep.n0_mask.value)
        jl = [0]
        while u_l and rng.random() < 0.85:
            cand = [i for i in range(N2) if (u_l >> i) & 1]
            v = int(rng.choice(cand))
            jl.append(v); u_l &= ~adj[v]
        jr = []
        while u_r and rng.random() < 0.85:
            cand = [i for i in range(N2) if (u_r >> i) & 1]
            v = int(rng.choice(cand))
            jr.append(v); u_r &= ~adj[v]
        vv = eval_t3_a0(jl, jm, jr, meta)
        mx_exc = max(mx_exc, float(f_t @ vv) - gx)
    assert mx_exc <= 1e-12, f"t3_a0 random excess FAIL: {mx_exc}"
    print(f"  random 500 valid (L,M,R) max excess: {mx_exc:+.2e}", flush=True)

    # 2. Audit ALL 32,198 nonzero pool_v5 vectors on (q_0, q_1, q_2) (24D)!
    p5 = np.load(ps.C7 / "c7_3_pool_v5.npz")["samp"].astype(np.float64)
    nz = p5[p5[:, 0] > 0.0]
    coords3 = ps.pc.s4.ORB7_3_COORDS
    c3_idx = {tuple(c): i for i, c in enumerate(coords3)}
    mult3 = np.array([
        len({((s0*p[0])%7, (s1*p[1])%7, (s2*p[2])%7)
             for p in itertools.permutations((a_,b_,c_))
             for s0 in (1,-1) for s1 in (1,-1) for s2 in (1,-1)})
        for a_, b_, c_ in coords3
    ], dtype=float)
    pm = nz / (mult3[None, :] * nz[:, 0:1])
    def ql(t, oc):
        o = np.zeros((len(nz), len(oc)))
        for oi, (y, z) in enumerate(oc):
            k_ = c3_idx.get(tuple(sorted((min(t%7,(-t)%7), min(y%7,(-y)%7), min(z%7,(-z)%7)))), -1)
            if k_ >= 0: o[:, oi] = pm[:, k_]
        return o
    Xq = np.hstack([ql(0, ORB8[1:]), ql(1, ORB8[1:]), ql(2, ORB10)])
    dirs = []
    for i in range(24):
        e = np.zeros(45); e[i] = 1.0; dirs.append(e); dirs.append(-e)
    # Also s_0 + s_1 + s_2, s_0 + s_2 - s_1!
    for s0, s1, s2 in [(1,1,1), (1,-1,1), (-1,1,-1), (1,1,-1), (-1,1,1)]:
        e = np.zeros(45)
        e[0:7] = s0 * MULT8[1:]; e[7:14] = s1 * MULT8[1:]; e[14:24] = s2 * MULT10
        dirs.append(e / np.linalg.norm(e))
    R = rng.normal(size=(16, 24)); R /= np.linalg.norm(R, axis=1, keepdims=True)
    for r in R:
        e = np.zeros(45); e[:24] = r; dirs.append(e)
    mx_p5 = max(float((Xq @ f[:24]).max() - sep.exact_max(f)[0]) for f in dirs)
    assert mx_p5 <= 1e-12, f"t3_a0 pool_v5 FAIL: {mx_p5}"
    print(f"  pool_v5 ({len(dirs)} exact oracle dirs x {len(nz)} vecs): max_viol={mx_p5:+.3e}", flush=True)

    # 3. Audit ALL 6 real C_7^3 witnesses!
    res7 = json.loads((ps.C7 / "results.json").read_text())
    res8 = json.loads((ps.C8 / "results.json").read_text())
    def l2v(lays):
        return sorted(x * 49 + i for x, m in enumerate(lays) for i in range(49) if (m >> i) & 1)
    witnesses = [
        ("k32", l2v(res7["exact_enumeration"]["k32"]["witness"]["layers_u64"])),
        ("k33", l2v(res7["exact_enumeration"]["k33"]["witness"]["layers_u64"])),
        ("k31", res8["verified_exact_witnesses"]["k31"]["verts"]),
        ("k28", res8["verified_exact_witnesses"]["k28"]["verts"]),
        ("k26", res8["verified_exact_witnesses"]["k26"]["verts"]),
        ("k13", res8["verified_exact_witnesses"]["k13"]["verts"]),
    ]
    wit_res = {}
    for wname, verts in witnesses:
        k = len(verts)
        d_ = ps.ts.build_terwilliger_sdp_data(7, 3, float(k)**(1.0/3.0), eff_only=False, use_clique_localizer=True)
        l_ = ps.ts._build_objectives_and_linear_constraints(d_)
        ph_ = pt.build_phys_3pt_info(d_)
        mp = build_t3_a0_map(d_, l_, ph_)
        zt, _, _ = pt.witness_moments(verts, d_, ph_)
        coords = [(v//49, (v%49)//7, v%7) for v in verts]
        direct = np.zeros(45)
        for w in coords:
            for ax in (0, 1, 2):
                o1, o2 = (1, 2) if ax == 0 else ((0, 2) if ax == 1 else (0, 1))
                for sgn in (1, -1):
                    bl = [[] for _ in range(7)]
                    for u in coords:
                        bl[(sgn*(u[ax]-w[ax]))%7].append(((u[o1]-w[o1])%7)*7 + (u[o2]-w[o2])%7)
                    direct += eval_t3_a0(bl[0], bl[1], bl[2], meta)
        direct /= float(len(verts) * 6)
        xs = mp["A"] @ zt + mp["c"]
        merr = float(np.max(np.abs(xs - direct)))
        assert merr <= 1e-12, f"t3_a0 map err {wname}: {merr}"
        v_lp, _, _, cg = sep.separate(xs, eps=1e-13, max_cg_iters=40, exact_rhs_safety=0.0)
        assert v_lp <= 1e-12, f"t3_a0 witness FAIL {wname}: {v_lp}"
        wit_res[wname] = {"k": k, "map_err": merr, "cg_max_viol": float(v_lp), "cg_info": cg}
        print(f"  WITNESS {wname} (k={k:2d}): map_err={merr:.2e}  cg_max_viol={v_lp:+.2e}", flush=True)

    return {
        "n_m": sep.n_m,
        "random_500_excess": float(mx_exc),
        "pool_v5_n_nonzero": int(len(nz)),
        "pool_v5_n_dirs": len(dirs),
        "pool_v5_max_viol": float(mx_p5),
        "witness_audit": wit_res,
        "audit_s": time.perf_counter() - t0,
    }


if __name__ == "__main__":
    aud = run_audit_t3()
    (HERE / "audit_t3_a0.json").write_text(json.dumps(aud, indent=2, allow_nan=False))
    print(f"\nALL t3_a0 (45D 3-LAYER SLAB) AUDITS PASSED! ({aud['audit_s']:.1f}s)")
