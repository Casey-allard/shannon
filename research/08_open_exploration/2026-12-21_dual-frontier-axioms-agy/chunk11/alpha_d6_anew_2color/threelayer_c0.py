#!/opt/homebrew/opt/python@3.15/bin/python3
"""Exact centered 3-layer slab polytope `t3_c0` on {-1, 0, +1} x Z_7^2 (31D)
WITH dx=2 cross-layer pairs e_{-1,1}[0..9] (ORB10, INCLUDING (0,0), (0,1), (1,1)!):
    (q_0[1..7], q_1[1..7], e_00[1..7], e_{-1,1}[0..9])

Wait: for every independent set I in C_7^3 and anchor w in I (I_w = I - w ni 0):
  M = J_0  = {(y,z) : (0, y, z) in I_w}   (always contains (0,0)!)
  L = J_{-1} = {(y,z) : (6, y, z) in I_w} (in IS(Z_7^2 \\ N[M]))
  R = J_{+1} = {(y,z) : (1, y, z) in I_w} (in IS(Z_7^2 \\ N[M]))

Why this matters:
  ALL previous cuts (slab-P_2, joint-16D/17D, 2-color tc_a0..a3, and t3_a0)
  NEVER constrained ANY dx=2 cross-layer pair s(0, (6,y1,z1), (1,y2,z2))!
  In `t3_c0`, e_{-1,1}[0..2] directly measure dx=2 pairs in the three highest-weight
  a_pure orbits: (0,0,2) [+0.332], (0,1,2) [+0.158], (1,1,2) [+0.090]!

Note on exactness of e_{-1,1}[0..9]:
  e_{-1,1}[o] = (1 / mult10[o]) * sum_{u in L, v in R : orb10(v - u) == o} 1
  (which equals 49 * pair_layer_map(6, 1)[o] on any B_3-symmetric z!).
  Wait: for M = J_0, 97.5% of all 75,904 D_4-broken M have |U(M)| <= 15 (57.2% <= 5)!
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
ORB10_IDX = jp.ORB10_IDX
MULT10 = jp.MULT10


def build_pair_orb10() -> np.ndarray:
    po = np.zeros((N2, N2), dtype=np.uint8)
    for i in range(N2):
        y1, z1 = divmod(i, Q)
        for j in range(N2):
            y2, z2 = divmod(j, Q)
            dy = min((y2 - y1) % Q, (y1 - y2) % Q)
            dz = min((z2 - z1) % Q, (z1 - z2) % Q)
            a, b = (dy, dz) if dy <= dz else (dz, dy)
            po[i, j] = ORB10_IDX[(a, b)]
    return po.ravel()


C_SOURCE_C0 = r"""
#include <stdint.h>
#include <stddef.h>
#include <math.h>
#include <pthread.h>

/* Exact quadratic max over (L, R) in IS(U) x IS(U):
 *   max_{L, R in IS(U)} sum_{u in L} w[u] + sum_{v in R} w[v] + sum_{u in L, v in R} A[u, v]
 *
 * Uses exact BnB over L (using symmetry: only need mask_L <= mask_R? Even better:
 * for each L, solve exact linear MWIS for R! Prune L-subtree using exact row-pos bound
 * AND exact MWIS on R with col-pos bound!).
 *
 * Note: to keep the |U|=40 single case (M={(0,0)}) lightning fast as well, we ALSO
 * prune using a strict sound vertex-level upper bound!
 */

typedef struct {
    int n_u;
    int vs[49];
    uint64_t adj_u[49];
    double w_u[49];
    double A_u[49][49];
    double row_pos[49]; /* sum_v max(0, A[u,v]) */
    double col_pos[49]; /* sum_u max(0, A[u,v]) */
    double best;
    uint64_t best_L;
    uint64_t best_R;
    int max_sz;
    int found;
    int64_t nodes;
} C0SubCtx;

static double mwis_fast(int n, const uint64_t *adj_u, const double *w, int max_sz, uint64_t *out_mask, int64_t *nodes) {
    /* Compact positive vertices */
    int pv[49];
    double pw[49];
    int m = 0;
    double tot = 0.0;
    for (int i = 0; i < n; ++i) {
        if (w[i] > 0.0) {
            pv[m] = i;
            pw[m] = w[i];
            tot += w[i];
            m++;
        }
    }
    if (m == 0 || max_sz <= 0) {
        *out_mask = 0ULL;
        return 0.0;
    }
    /* Sort descending by w */
    for (int i = 1; i < m; ++i) {
        int kv = pv[i]; double kw = pw[i]; int j = i - 1;
        while (j >= 0 && pw[j] < kw) { pv[j+1] = pv[j]; pw[j+1] = pw[j]; --j; }
        pv[j+1] = kv; pw[j+1] = kw;
    }
    uint64_t am[49];
    for (int i = 0; i < m; ++i) {
        uint64_t a = 0ULL;
        uint64_t orig = adj_u[pv[i]];
        for (int j = 0; j < m; ++j) if ((orig >> pv[j]) & 1ULL) a |= (1ULL << j);
        am[i] = a;
    }
    /* Iterative stack DFS (tiny m <= 40!) */
    double best = 0.0;
    uint64_t best_m = 0ULL;
    uint64_t st_rem[50];
    double st_val[50], st_sum[50];
    uint64_t st_cur[50];
    int st_sz[50];
    int sp = 0;
    st_rem[sp] = (m == 64) ? ~0ULL : ((1ULL << m) - 1ULL);
    st_val[sp] = 0.0;
    st_sum[sp] = tot;
    st_cur[sp] = 0ULL;
    st_sz[sp] = 0;
    sp++;
    while (sp > 0) {
        sp--;
        *nodes += 1;
        uint64_t rem = st_rem[sp];
        double cv = st_val[sp];
        double rsum = st_sum[sp];
        uint64_t cur = st_cur[sp];
        int csz = st_sz[sp];
        if (cv > best) { best = cv; best_m = cur; }
        if (!rem || csz >= max_sz) continue;
        if (cv + rsum + 1e-12 <= best) continue;
        int v = __builtin_ctzll(rem);
        uint64_t bit = 1ULL << v;
        uint64_t rem_out = rem ^ bit;
        double wv = pw[v];
        /* Exclude first on stack so include pops first! */
        if (cv + (rsum - wv) + 1e-12 > best) {
            st_rem[sp] = rem_out; st_val[sp] = cv; st_sum[sp] = rsum - wv;
            st_cur[sp] = cur; st_sz[sp] = csz; sp++;
        }
        uint64_t rem_in = rem_out & ~am[v];
        double isum = 0.0;
        uint64_t t = rem_in;
        while (t) { int u = __builtin_ctzll(t); t ^= (1ULL << u); isum += pw[u]; }
        if (cv + wv + isum + 1e-12 > best) {
            st_rem[sp] = rem_in; st_val[sp] = cv + wv; st_sum[sp] = isum;
            st_cur[sp] = cur | bit; st_sz[sp] = csz + 1; sp++;
        }
    }
    uint64_t om = 0ULL;
    for (int i = 0; i < m; ++i) if ((best_m >> i) & 1ULL) om |= (1ULL << pv[i]);
    *out_mask = om;
    return best;
}

/* Exact DFS over L in IS(U); evaluates exact MWIS on R at every node L!
 * Prunes any L-subtree when exact upper bound <= best! */
static void c0_dfs_L(C0SubCtx *ctx, uint64_t rem, uint64_t cur_L, double val_L, int sz_L, double r_eff[49], double rem_ub_L) {
    ctx->nodes += 1;
    int n = ctx->n_u;
    /* Evaluate exact MWIS for R given current L! */
    uint64_t rm_best = 0ULL;
    double val_R = mwis_fast(n, ctx->adj_u, r_eff, ctx->max_sz, &rm_best, &ctx->nodes);
    if (val_L + val_R > ctx->best) {
        ctx->best = val_L + val_R;
        ctx->best_L = cur_L;
        ctx->best_R = rm_best;
        ctx->found = 1;
    }
    if (!rem || sz_L >= ctx->max_sz) return;

    /* Tight exact upper bound for ANY extension L' of cur_L within rem:
     *   - L' gains at most sum_{u in rem} max(0, w[u])
     *   - R gains at most mwis(U, r_eff + sum_{u in rem} max(0, A[u, :]))!
     */
    double r_ub_w[49];
    for (int v = 0; v < n; ++v) r_ub_w[v] = r_eff[v];
    double l_pos_rem = 0.0;
    uint64_t t = rem;
    while (t) {
        int u = __builtin_ctzll(t);
        t ^= (1ULL << u);
        if (ctx->w_u[u] > 0.0) l_pos_rem += ctx->w_u[u];
        for (int v = 0; v < n; ++v) {
            if (ctx->A_u[u][v] > 0.0) r_ub_w[v] += ctx->A_u[u][v];
        }
    }
    (void)rem_ub_L;
    uint64_t dummy = 0ULL;
    double r_ub = mwis_fast(n, ctx->adj_u, r_ub_w, ctx->max_sz, &dummy, &ctx->nodes);
    if (val_L + l_pos_rem + r_ub + 1e-11 <= ctx->best) return;

    /* Pick vertex u in rem with largest (w[u] + row_pos[u]) */
    int pick = -1;
    double best_sc = -1e300;
    t = rem;
    while (t) {
        int u = __builtin_ctzll(t);
        t ^= (1ULL << u);
        double sc = ctx->w_u[u] + ctx->row_pos[u];
        if (sc > best_sc) { best_sc = sc; pick = u; }
    }
    uint64_t bit = 1ULL << pick;
    uint64_t rem_out = rem ^ bit;
    /* Branch 1: include pick in L */
    for (int v = 0; v < n; ++v) r_eff[v] += ctx->A_u[pick][v];
    c0_dfs_L(ctx, rem_out & ~ctx->adj_u[pick], cur_L | bit, val_L + ctx->w_u[pick], sz_L + 1, r_eff, 0.0);
    for (int v = 0; v < n; ++v) r_eff[v] -= ctx->A_u[pick][v];
    /* Branch 2: exclude pick from L */
    c0_dfs_L(ctx, rem_out, cur_L, val_L, sz_L, r_eff, 0.0);
}

typedef struct {
    int tid;
    int n_threads;
    int32_t n_m;
    const uint8_t *m_lens;
    const uint8_t *m_verts;
    const uint64_t *adj49;
    const double *w0;
    const double *w1;
    const double *M00;
    const double *MA; /* a_{-1,1} (49*49) */
    double init_best;
    int skip_sz1;
    /* outputs */
    double best_val;
    int32_t best_m_idx;
    uint64_t best_L;
    uint64_t best_R;
    int64_t n_pruned;
    int64_t n_nodes;
} C0WorkerArgs;

static void *c0_worker_fn(void *p) {
    C0WorkerArgs *a = (C0WorkerArgs *)p;
    int32_t start = (int32_t)(((int64_t)a->n_m * a->tid) / a->n_threads);
    int32_t end   = (int32_t)(((int64_t)a->n_m * (a->tid + 1)) / a->n_threads);
    double best_val = a->init_best;
    int32_t best_m = -1;
    uint64_t best_L = 0ULL, best_R = 0ULL;
    int64_t n_pruned = 0, n_nodes = 0;
    const uint64_t full49 = (1ULL << 49) - 1ULL;

    C0SubCtx ctx;

    for (int32_t mi = start; mi < end; ++mi) {
        int mm = (int)a->m_lens[mi];
        if (a->skip_sz1 && mm == 1) continue; /* M={(0,0)} handled separately if needed */
        const uint8_t *mv = a->m_verts + (size_t)mi * 10;

        double val_m = 0.0;
        uint64_t u_mask = full49;
        for (int i = 0; i < mm; ++i) {
            int v = mv[i];
            val_m += a->w0[v];
            u_mask &= ~a->adj49[v];
            int v49 = v * 49;
            for (int j = i + 1; j < mm; ++j) val_m += a->M00[v49 + mv[j]];
        }

        int n = 0;
        uint64_t tm = u_mask;
        while (tm) {
            int u = __builtin_ctzll(tm);
            tm ^= (1ULL << u);
            ctx.vs[n++] = u;
        }
        if (n == 0) {
            if (val_m > best_val) {
                best_val = val_m; best_m = mi; best_L = 0ULL; best_R = 0ULL;
            }
            continue;
        }
        ctx.n_u = n;
        ctx.max_sz = 10 - mm;
        double l_pos = 0.0;
        for (int i = 0; i < n; ++i) {
            int ui = ctx.vs[i];
            ctx.w_u[i] = a->w1[ui];
            if (ctx.w_u[i] > 0.0) l_pos += ctx.w_u[i];
            uint64_t am = 0ULL;
            uint64_t av = a->adj49[ui];
            double rp = 0.0;
            for (int j = 0; j < n; ++j) {
                if ((av >> ctx.vs[j]) & 1ULL) am |= (1ULL << j);
                double av_ij = a->MA[ui * 49 + ctx.vs[j]];
                ctx.A_u[i][j] = av_ij;
                if (av_ij > 0.0) rp += av_ij;
            }
            ctx.adj_u[i] = am;
            ctx.row_pos[i] = rp;
        }
        /* Fast sound upper bound before entering DFS */
        double r_ub_w[49];
        for (int j = 0; j < n; ++j) {
            double cp = 0.0;
            for (int i = 0; i < n; ++i) if (ctx.A_u[i][j] > 0.0) cp += ctx.A_u[i][j];
            r_ub_w[j] = ctx.w_u[j] + cp;
        }
        uint64_t dum = 0ULL;
        double r_ub = mwis_fast(n, ctx.adj_u, r_ub_w, ctx.max_sz, &dum, &n_nodes);
        if (val_m + l_pos + r_ub + 1e-11 <= best_val) {
            n_pruned++;
            continue;
        }

        double r_eff[49];
        for (int i = 0; i < n; ++i) r_eff[i] = ctx.w_u[i];
        ctx.best = best_val - val_m;
        ctx.best_L = 0ULL; ctx.best_R = 0ULL;
        ctx.found = 0; ctx.nodes = 0;
        uint64_t all_u = (n == 64) ? ~0ULL : ((1ULL << n) - 1ULL);
        c0_dfs_L(&ctx, all_u, 0ULL, 0.0, 0, r_eff, 0.0);
        n_nodes += ctx.nodes;
        if (ctx.found) {
            best_val = val_m + ctx.best;
            best_m = mi;
            uint64_t oL = 0ULL, oR = 0ULL;
            for (int i = 0; i < n; ++i) {
                if ((ctx.best_L >> i) & 1ULL) oL |= (1ULL << ctx.vs[i]);
                if ((ctx.best_R >> i) & 1ULL) oR |= (1ULL << ctx.vs[i]);
            }
            best_L = oL;
            best_R = oR;
        }
    }
    a->best_val = best_val;
    a->best_m_idx = best_m;
    a->best_L = best_L;
    a->best_R = best_R;
    a->n_pruned = n_pruned;
    a->n_nodes = n_nodes;
    return NULL;
}

double price_t3_c0_exact(
    int32_t n_m,
    const uint8_t *m_lens,
    const uint8_t *m_verts,
    const uint64_t *adj49,
    const uint8_t *pair_orb8,
    const uint8_t *pair_orb10,
    const double *w0,
    const double *w1,
    const double *a00,
    const double *a_m11, /* length 10 */
    int32_t n_threads,
    int32_t skip_sz1,
    double init_best,
    uint64_t *out_L,
    uint64_t *out_M,
    uint64_t *out_R,
    int64_t *out_n_pruned,
    int64_t *out_n_nodes
) {
    double M00[49 * 49], MA[49 * 49];
    for (int i = 0; i < 49 * 49; ++i) {
        M00[i] = a00[pair_orb8[i]];
        MA[i]  = a_m11[pair_orb10[i]];
    }
    if (n_threads < 1) n_threads = 1;
    if (n_threads > 16) n_threads = 16;
    C0WorkerArgs args[16];
    pthread_t ths[16];
    for (int t = 0; t < n_threads; ++t) {
        args[t].tid = t; args[t].n_threads = n_threads;
        args[t].n_m = n_m; args[t].m_lens = m_lens; args[t].m_verts = m_verts;
        args[t].adj49 = adj49; args[t].w0 = w0; args[t].w1 = w1;
        args[t].M00 = M00; args[t].MA = MA;
        args[t].init_best = init_best; args[t].skip_sz1 = skip_sz1;
    }
    if (n_threads == 1) {
        c0_worker_fn(&args[0]);
    } else {
        for (int t = 1; t < n_threads; ++t) pthread_create(&ths[t], NULL, c0_worker_fn, &args[t]);
        c0_worker_fn(&args[0]);
        for (int t = 1; t < n_threads; ++t) pthread_join(ths[t], NULL);
    }
    double best_val = init_best;
    uint64_t bL = 0ULL, bM = 0ULL, bR = 0ULL;
    int64_t tp = 0, tn = 0;
    for (int t = 0; t < n_threads; ++t) {
        tp += args[t].n_pruned; tn += args[t].n_nodes;
        if (args[t].best_m_idx >= 0 && args[t].best_val > best_val) {
            best_val = args[t].best_val;
            int mi = args[t].best_m_idx;
            uint64_t mm = 0ULL;
            for (int i = 0; i < m_lens[mi]; ++i) mm |= (1ULL << m_verts[(size_t)mi * 10 + i]);
            bM = mm; bL = args[t].best_L; bR = args[t].best_R;
        }
    }
    *out_L = bL; *out_M = bM; *out_R = bR;
    *out_n_pruned = tp; *out_n_nodes = tn;
    return best_val;
}
"""

_LIB_PATH = HERE / "_pricing_c0.dylib"
_LIB_CACHE: ctypes.CDLL | None = None


def compile_c0_lib(force: bool = False) -> ctypes.CDLL:
    global _LIB_CACHE
    if _LIB_CACHE is not None and not force:
        return _LIB_CACHE
    if force or not _LIB_PATH.exists():
        c_file = HERE / "_pricing_c0.c"
        c_file.write_text(C_SOURCE_C0)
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
    lib.price_t3_c0_exact.restype = ctypes.c_double
    lib.price_t3_c0_exact.argtypes = [
        ctypes.c_int32, ctypes.POINTER(ctypes.c_uint8), ctypes.POINTER(ctypes.c_uint8),
        ctypes.POINTER(ctypes.c_uint64), ctypes.POINTER(ctypes.c_uint8), ctypes.POINTER(ctypes.c_uint8),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.c_int32, ctypes.c_int32, ctypes.c_double,
        ctypes.POINTER(ctypes.c_uint64), ctypes.POINTER(ctypes.c_uint64), ctypes.POINTER(ctypes.c_uint64),
        ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int64),
    ]
    _LIB_CACHE = lib
    return lib


def cleanup_c0_lib() -> None:
    global _LIB_CACHE
    _LIB_CACHE = None
    if _LIB_PATH.exists():
        _LIB_PATH.unlink()


def eval_t3_c0(jm: list[int], jl: list[int], jr: list[int], meta: dict[str, Any], po10: np.ndarray) -> np.ndarray:
    vo10 = meta["v_orb10"]
    po8 = meta["pair_orb8"]
    q0 = np.zeros(10); q1 = np.zeros(10)
    e00 = np.zeros(8); em11 = np.zeros(10)
    for v in jm: q0[vo10[v]] += 1.0
    for v in jl: q1[vo10[v]] += 0.5
    for v in jr: q1[vo10[v]] += 0.5
    for u in jm:
        u49 = u * 49
        for v in jm:
            if u != v:
                e00[po8[u49 + v]] += 1.0
    for u in jl:
        u49 = u * 49
        for v in jr:
            em11[po10[u49 + v]] += 1.0
    q0 /= MULT10; q1 /= MULT10
    e00[1:] /= MULT8[1:]
    em11 /= MULT10
    return np.concatenate([q0[3:], q1[3:], e00[1:], em11])  # 31D


def build_t3_c0_map(data: dict[str, Any], lin: dict[str, Any], phys: dict[str, Any]) -> dict[str, Any]:
    q = data["q"]; n_vars = data["n_vars"]
    P_inv, p_inv_const = lin["P_inv"], lin["p_inv_const"]
    S_map, s_const = phys["S_map"], phys["s_const"]
    orb3_kind, get_o2, canon_triple, orb3_id = phys["orb3_kind"], phys["get_o2"], phys["canon_triple"], phys["orb3_id"]
    orb8_idx = {c: i for i, c in enumerate(ORB8)}
    yz = [(y, z) for y in range(q) for z in range(q)]

    def make_q(t, ocoords):
        Qm = np.zeros((len(ocoords), n_vars)); qc = np.zeros(len(ocoords))
        for oi, (y, z) in enumerate(ocoords):
            if max(min(t % q, (-t) % q), min(y % q, (-y) % q), min(z % q, (-z) % q)) == 1:
                continue
            o3 = get_o2((t, y, z))
            Qm[oi] = P_inv[o3]; qc[oi] = p_inv_const[o3]
        return Qm, qc

    def make_e(t1, t2, ocoords, mult_arr, skip_zero=True):
        oidx = {c: i for i, c in enumerate(ocoords)}
        st = 1 if skip_zero else 0
        nc = len(ocoords) - st
        E = np.zeros((nc, n_vars)); c = np.zeros(nc)
        o3_cnt = np.zeros((nc, phys["n_orb3"]))
        for y1, z1 in yz:
            u = (t1, y1, z1)
            for y2, z2 in yz:
                d1, d2 = (y2 - y1) % q, (z2 - z1) % q
                a, b = min(d1, q - d1), min(d2, q - d2)
                if a > b: a, b = b, a
                oi = oidx.get((a, b), -1)
                if oi < st: continue
                oi3 = orb3_id[canon_triple(u, (t2, y2, z2))]
                if orb3_kind[oi3] != "edge":
                    o3_cnt[oi - st, oi3] += 1.0
        for oi in range(st, len(ocoords)):
            fac = 1.0 / mult_arr[oi]
            nz = np.flatnonzero(o3_cnt[oi - st] > 0)
            if len(nz) > 0:
                E[oi - st] = fac * (o3_cnt[oi - st, nz] @ S_map[nz])
                c[oi - st] = fac * float(o3_cnt[oi - st, nz] @ s_const[nz])
        return E, c

    parts = [
        make_q(0, ORB8[1:]),
        make_q(1, ORB8[1:]),
        make_e(0, 0, ORB8, MULT8, skip_zero=True),
        make_e(6, 1, ORB10, MULT10, skip_zero=False),
    ]
    return {"A": np.vstack([p[0] for p in parts]), "c": np.concatenate([p[1] for p in parts])}


if __name__ == "__main__":
    print("Compiling C99 t3_c0 dx=2 engine...", flush=True)
    lib = compile_c0_lib(force=True)
    meta = tc.build_c7sq_meta()
    po10 = build_pair_orb10()
    cov = tc.build_packed_cover(meta, "tc_a0", use_z2_sym=True)
    # Audit map identity on k32 witness!
    res7 = json.loads((ps.C7 / "results.json").read_text())
    lays = res7["exact_enumeration"]["k32"]["witness"]["layers_u64"]
    verts = sorted(x * 49 + i for x, m in enumerate(lays) for i in range(49) if (m >> i) & 1)
    d_ = ps.ts.build_terwilliger_sdp_data(7, 3, 32.0**(1.0/3.0), eff_only=False, use_clique_localizer=True)
    l_ = ps.ts._build_objectives_and_linear_constraints(d_)
    ph_ = pt.build_phys_3pt_info(d_)
    mp = build_t3_c0_map(d_, l_, ph_)
    zt, _, _ = pt.witness_moments(verts, d_, ph_)
    coords = [(v//49, (v%49)//7, v%7) for v in verts]
    direct = np.zeros(31)
    for w in coords:
        for ax in (0, 1, 2):
            o1, o2 = (1, 2) if ax == 0 else ((0, 2) if ax == 1 else (0, 1))
            for sgn in (1, -1):
                bl = [[] for _ in range(7)]
                for u in coords:
                    bl[(sgn*(u[ax]-w[ax]))%7].append(((u[o1]-w[o1])%7)*7 + (u[o2]-w[o2])%7)
                direct += eval_t3_c0(bl[0], bl[6], bl[1], meta, po10)
    direct /= float(len(verts) * 6)
    xs = mp["A"] @ zt + mp["c"]
    print(f"k32 t3_c0 map_err = {float(np.max(np.abs(xs - direct))):.2e}", flush=True)
    # Quick benchmark of skip_sz1=1 (75,903 sets |M|>=2!) on 3 random directions!
    rng = np.random.default_rng(1)
    adj49 = np.array(meta["adj"], dtype=np.uint64)
    for trial in range(3):
        f = rng.normal(size=31); f /= np.linalg.norm(f)
        fq0 = np.zeros(10); fq1 = np.zeros(10)
        fq0[3:] = f[0:7]; fq1[3:] = f[7:14]
        w0 = (fq0 / MULT10)[meta["v_orb10"]].astype(np.float64, copy=True)
        w1 = (0.5 * fq1 / MULT10)[meta["v_orb10"]].astype(np.float64, copy=True)
        a00 = np.zeros(8); a00[1:] = 2.0 * f[14:21] / MULT8[1:]
        am11 = (f[21:31] / MULT10).astype(np.float64, copy=True)
        oL, oM, oR = ctypes.c_uint64(0), ctypes.c_uint64(0), ctypes.c_uint64(0)
        op, on = ctypes.c_int64(0), ctypes.c_int64(0)
        t0 = time.perf_counter()
        val = lib.price_t3_c0_exact(
            cov["n_sets"],
            cov["lens"].ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
            cov["verts"].ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
            adj49.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),
            meta["pair_orb8"].ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
            po10.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
            w0.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            w1.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            a00.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            am11.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            8, 1, -1e300,
            ctypes.byref(oL), ctypes.byref(oM), ctypes.byref(oR),
            ctypes.byref(op), ctypes.byref(on),
        )
        print(f"  trial {trial} (|M|>=2): val={val:+.6f} pruned={op.value} nodes={on.value} dt={time.perf_counter()-t0:.2f}s", flush=True)
