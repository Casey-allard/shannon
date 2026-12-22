#!/opt/homebrew/opt/python@3.15/bin/python3
"""Exact 2-colored 2-layer slab polytope (q_a, q_{a+1}, e_{aa}, e_{a+1,a+1}, e_{a,a+1})
on slab_a0..slab_a3 for B_3-symmetric P_3(C_7^3).

For every independent set I in C_7^3, anchor w in I (I_w = I - w ni 0), axis 0,
and slab S_a = {a, a+1} x Z_7^2 (a in {0,1,2,3}):
  J_0 = {(y,z) : (a, y, z) in I_w}
  J_1 = {(y,z) : (a+1, y, z) in I_w}
satisfy: J_0 cap J_1 = empty AND J = J_0 cup J_1 in IS(C_7^2).

Exact coordinate spaces:
  - tc_a0 (slab_a0, 35D): (q_0[1..7], q_1[1..7], e_00[1..7], e_11[1..7], e_01[1..7])
      with (0,0) in J_0 (exact D_4-broken cover: 75,904 J's)
  - tc_a1 (slab_a1, 38D): (q_1[1..7], q_2[0..9], e_11[1..7], e_22[1..7], e_12[1..7])
      with J_1 cap N[(0,0)] = empty (exact 5-case cover w/ Z_2 stabilizers)
  - tc_a2 (slab_a2, 41D): (q_2[0..9], q_3[0..9], e_22[1..7], e_33[1..7], e_23[1..7])
      unrestricted (exact 5-case cover w/ Z_2 stabilizers)
  - tc_a3 (slab_a3, 24D): (q_3[0..9], e_33[1..7], e_34[1..7])
      color-swap symmetrized (exact since 4 == -3 mod 7 in B_3 symmetry!)

All e_* coordinates are scaled by 49 (= count / mult8[o]), matching chunk10's convention.
Separation uses exact column-generation HiGHS LP backed by an 8-thread C99 Branch-and-Bound
exact global pricing oracle over ALL valid 2-colorings (100% sound, zero heuristics).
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
for _p in (str(C9), str(C10)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import p3_phys_tools as pt  # noqa: E402
import p3_solver as ps  # noqa: E402
import joint_p2 as jp  # noqa: E402

Q = 7
N2 = 49
ORB8 = jp.ORB8
ORB8_IDX = jp.ORB8_IDX
MULT8 = jp.MULT8
ORB10 = jp.ORB10
ORB10_IDX = jp.ORB10_IDX
MULT10 = jp.MULT10

C_SOURCE = r"""
#include <stdint.h>
#include <stddef.h>
#include <math.h>
#include <pthread.h>
#include <unistd.h>

typedef struct {
    int tid;
    int n_threads;
    int32_t n_sets;
    const uint8_t *lens;
    const uint8_t *verts;
    const uint16_t *f0_masks;
    const uint16_t *f1_masks;
    const double *w0;
    const double *w1;
    const double *M00;
    const double *M11;
    const double *M01;
    const double *MD0;
    const double *MD1;
    const double *MQ;
    int sym_swap; /* if 1 (tc_a3) and no forced vertices, fix spin 0 to color 0 */
    double init_best;
    /* outputs */
    double best_val;
    int32_t best_idx;
    uint16_t best_col_mask;
    int64_t n_pruned;
    int64_t n_nodes;
} WorkerArgs;

typedef struct {
    int F;
    double Qf[10][10];
    double pos_tail[10];
    double best_val;
    uint32_t best_sp;
    uint32_t cur_sp;
    int found;
    int64_t nodes;
} BnbCtx;

static void bnb_dfs(BnbCtx *ctx, int depth, double val, double rem_h[10]) {
    ctx->nodes += 1;
    int F = ctx->F;
    if (depth == F) {
        if (val > ctx->best_val) {
            ctx->best_val = val;
            ctx->best_sp = ctx->cur_sp;
            ctx->found = 1;
        }
        return;
    }
    /* Exact sound upper bound over remaining spins [depth..F-1] */
    double ub = val;
    for (int b = depth; b < F; ++b) {
        double r = rem_h[b] + ctx->pos_tail[b];
        if (r > 0.0) ub += r;
    }
    if (ub + 1e-11 <= ctx->best_val) return;

    /* Branch on favored direction first */
    const double *qr = ctx->Qf[depth];
    double hd = rem_h[depth];
    if (hd >= 0.0) {
        /* Try s[depth] = 1 first */
        ctx->cur_sp |= (1u << depth);
        for (int b = depth + 1; b < F; ++b) rem_h[b] += qr[b];
        bnb_dfs(ctx, depth + 1, val + hd, rem_h);
        for (int b = depth + 1; b < F; ++b) rem_h[b] -= qr[b];
        /* Try s[depth] = 0 */
        ctx->cur_sp &= ~(1u << depth);
        bnb_dfs(ctx, depth + 1, val, rem_h);
    } else {
        /* Try s[depth] = 0 first */
        ctx->cur_sp &= ~(1u << depth);
        bnb_dfs(ctx, depth + 1, val, rem_h);
        /* Try s[depth] = 1 */
        ctx->cur_sp |= (1u << depth);
        for (int b = depth + 1; b < F; ++b) rem_h[b] += qr[b];
        bnb_dfs(ctx, depth + 1, val + hd, rem_h);
        for (int b = depth + 1; b < F; ++b) rem_h[b] -= qr[b];
    }
}

static void *worker_fn(void *p) {
    WorkerArgs *a = (WorkerArgs *)p;
    int32_t n_sets = a->n_sets;
    int32_t start = (int32_t)(((int64_t)n_sets * a->tid) / a->n_threads);
    int32_t end   = (int32_t)(((int64_t)n_sets * (a->tid + 1)) / a->n_threads);

    double best_val = a->init_best;
    int32_t best_idx = -1;
    uint16_t best_col_mask = 0;
    int64_t n_pruned = 0;
    int64_t n_nodes = 0;

    const double *w0 = a->w0;
    const double *w1 = a->w1;
    const double *M00 = a->M00;
    const double *M11 = a->M11;
    const double *M01 = a->M01;
    const double *MD0 = a->MD0;
    const double *MD1 = a->MD1;
    const double *MQ  = a->MQ;

    BnbCtx ctx;

    for (int32_t s_idx = start; s_idx < end; ++s_idx) {
        int m = (int)a->lens[s_idx];
        const uint8_t *vs = a->verts + (size_t)s_idx * 10;
        uint16_t f0 = a->f0_masks[s_idx];
        uint16_t f1 = a->f1_masks[s_idx];
        if (a->sym_swap && m > 0 && f0 == 0 && f1 == 0) {
            f0 = 1u; /* exact color-swap symmetry for tc_a3 */
        }

        double C0 = 0.0;
        int fpos[10];
        int F = 0;
        int fixed0[10], n0 = 0;
        int fixed1[10], n1 = 0;

        for (int i = 0; i < m; ++i) {
            int v = vs[i];
            if ((f0 >> i) & 1u) {
                C0 += w0[v];
                fixed0[n0++] = i;
            } else if ((f1 >> i) & 1u) {
                C0 += w1[v];
                fixed1[n1++] = i;
            } else {
                C0 += w0[v];
                fpos[F++] = i;
            }
        }

        for (int i = 0; i < n0; ++i) {
            int va = vs[fixed0[i]] * 49;
            for (int j = i + 1; j < n0; ++j) C0 += M00[va + vs[fixed0[j]]];
            for (int j = 0; j < n1; ++j)     C0 += M01[va + vs[fixed1[j]]];
        }
        for (int i = 0; i < n1; ++i) {
            int va = vs[fixed1[i]] * 49;
            for (int j = i + 1; j < n1; ++j) C0 += M11[va + vs[fixed1[j]]];
        }

        if (F == 0) {
            n_nodes += 1;
            if (C0 > best_val) {
                best_val = C0;
                best_idx = s_idx;
                best_col_mask = f1;
            }
            continue;
        }

        double hf[10];
        for (int i = 0; i < F; ++i) {
            int va = vs[fpos[i]];
            int va49 = va * 49;
            double h = w1[va] - w0[va];
            for (int j = 0; j < n0; ++j) {
                int vb = vs[fixed0[j]];
                C0 += M00[va49 + vb];
                h  += MD0[va49 + vb];
            }
            for (int j = 0; j < n1; ++j) {
                int vb = vs[fixed1[j]];
                C0 += M01[va49 + vb];
                h  += MD1[va49 + vb];
            }
            for (int j = i + 1; j < F; ++j) {
                int vb = vs[fpos[j]];
                C0 += M00[va49 + vb];
                h  += MD0[va49 + vb];
            }
            for (int j = 0; j < i; ++j) {
                int vb = vs[fpos[j]];
                h += MD0[va49 + vb];
            }
            hf[i] = h;
        }

        /* Sort free spins by |hf| descending for tighter BnB pruning */
        int ord[10];
        for (int i = 0; i < F; ++i) ord[i] = i;
        for (int i = 1; i < F; ++i) {
            int key = ord[i];
            double kval = fabs(hf[key]);
            int j = i - 1;
            while (j >= 0 && fabs(hf[ord[j]]) < kval) {
                ord[j + 1] = ord[j];
                --j;
            }
            ord[j + 1] = key;
        }

        int sfpos[10];
        double rem_h[10];
        for (int i = 0; i < F; ++i) {
            sfpos[i] = fpos[ord[i]];
            rem_h[i] = hf[ord[i]];
        }

        for (int i = 0; i < F; ++i) {
            int va49 = vs[sfpos[i]] * 49;
            double pt = 0.0;
            ctx.Qf[i][i] = 0.0;
            for (int j = i + 1; j < F; ++j) {
                double qv = MQ[va49 + vs[sfpos[j]]];
                ctx.Qf[i][j] = qv;
                ctx.Qf[j][i] = qv;
                if (qv > 0.0) pt += qv;
            }
            ctx.pos_tail[i] = pt;
        }

        double ub = C0;
        for (int i = 0; i < F; ++i) {
            double r = rem_h[i] + ctx.pos_tail[i];
            if (r > 0.0) ub += r;
        }
        if (ub + 1e-11 <= best_val) {
            n_pruned += 1;
            continue;
        }

        ctx.F = F;
        ctx.best_val = best_val;
        ctx.best_sp = 0;
        ctx.cur_sp = 0;
        ctx.found = 0;
        ctx.nodes = 0;
        bnb_dfs(&ctx, 0, C0, rem_h);
        n_nodes += ctx.nodes;
        if (ctx.found) {
            best_val = ctx.best_val;
            best_idx = s_idx;
            uint16_t cm = f1;
            for (int i = 0; i < F; ++i) {
                if ((ctx.best_sp >> i) & 1u) cm |= (uint16_t)(1u << sfpos[i]);
            }
            best_col_mask = cm;
        }
    }

    a->best_val = best_val;
    a->best_idx = best_idx;
    a->best_col_mask = best_col_mask;
    a->n_pruned = n_pruned;
    a->n_nodes = n_nodes;
    return NULL;
}

double price_2color_exact(
    int32_t n_sets,
    const uint8_t *lens,
    const uint8_t *verts,
    const uint16_t *f0_masks,
    const uint16_t *f1_masks,
    const uint8_t *pair_orb,
    const double *w0,
    const double *w1,
    const double *a00,
    const double *a11,
    const double *a01,
    int32_t sym_swap,
    int32_t n_threads,
    double init_best,
    int32_t *out_len,
    uint8_t *out_verts,
    uint8_t *out_cols,
    int64_t *out_n_pruned,
    int64_t *out_n_nodes
) {
    double M00[49 * 49], M11[49 * 49], M01[49 * 49];
    double MD0[49 * 49], MD1[49 * 49], MQ[49 * 49];
    for (int i = 0; i < 49 * 49; ++i) {
        int o = pair_orb[i];
        double c00 = a00[o], c11 = a11[o], c01 = a01[o];
        M00[i] = c00; M11[i] = c11; M01[i] = c01;
        MD0[i] = c01 - c00;
        MD1[i] = c11 - c01;
        MQ[i]  = c00 + c11 - 2.0 * c01;
    }

    if (n_threads < 1) n_threads = 1;
    if (n_threads > 16) n_threads = 16;
    if (n_sets < 2000) n_threads = 1;

    WorkerArgs args[16];
    pthread_t ths[16];
    for (int t = 0; t < n_threads; ++t) {
        args[t].tid = t;
        args[t].n_threads = n_threads;
        args[t].n_sets = n_sets;
        args[t].lens = lens;
        args[t].verts = verts;
        args[t].f0_masks = f0_masks;
        args[t].f1_masks = f1_masks;
        args[t].w0 = w0; args[t].w1 = w1;
        args[t].M00 = M00; args[t].M11 = M11; args[t].M01 = M01;
        args[t].MD0 = MD0; args[t].MD1 = MD1; args[t].MQ = MQ;
        args[t].sym_swap = sym_swap;
        args[t].init_best = init_best;
    }
    if (n_threads == 1) {
        worker_fn(&args[0]);
    } else {
        for (int t = 1; t < n_threads; ++t) {
            pthread_create(&ths[t], NULL, worker_fn, &args[t]);
        }
        worker_fn(&args[0]);
        for (int t = 1; t < n_threads; ++t) {
            pthread_join(ths[t], NULL);
        }
    }

    double best_val = -1e300;
    int32_t best_idx = -1;
    uint16_t best_cm = 0;
    int64_t tp = 0, tn = 0;
    for (int t = 0; t < n_threads; ++t) {
        tp += args[t].n_pruned;
        tn += args[t].n_nodes;
        if (args[t].best_idx >= 0 && args[t].best_val > best_val) {
            best_val = args[t].best_val;
            best_idx = args[t].best_idx;
            best_cm = args[t].best_col_mask;
        }
    }
    *out_n_pruned = tp;
    *out_n_nodes = tn;
    if (best_idx >= 0) {
        int m = (int)lens[best_idx];
        *out_len = m;
        const uint8_t *vs = verts + (size_t)best_idx * 10;
        for (int i = 0; i < m; ++i) {
            out_verts[i] = vs[i];
            out_cols[i] = (uint8_t)((best_cm >> i) & 1u);
        }
        return best_val;
    }
    *out_len = 0;
    return init_best;
}
"""

_LIB_PATH = HERE / "_pricing_2c.dylib"
_LIB_CACHE: ctypes.CDLL | None = None


def compile_pricing_lib(force: bool = False) -> ctypes.CDLL:
    global _LIB_CACHE
    if _LIB_CACHE is not None and not force:
        return _LIB_CACHE
    if force or not _LIB_PATH.exists():
        c_file = HERE / "_pricing_2c.c"
        c_file.write_text(C_SOURCE)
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
    lib.price_2color_exact.restype = ctypes.c_double
    lib.price_2color_exact.argtypes = [
        ctypes.c_int32,
        ctypes.POINTER(ctypes.c_uint8),
        ctypes.POINTER(ctypes.c_uint8),
        ctypes.POINTER(ctypes.c_uint16),
        ctypes.POINTER(ctypes.c_uint16),
        ctypes.POINTER(ctypes.c_uint8),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.c_int32,
        ctypes.c_int32,
        ctypes.c_double,
        ctypes.POINTER(ctypes.c_int32),
        ctypes.POINTER(ctypes.c_uint8),
        ctypes.POINTER(ctypes.c_uint8),
        ctypes.POINTER(ctypes.c_int64),
        ctypes.POINTER(ctypes.c_int64),
    ]
    _LIB_CACHE = lib
    return lib


def cleanup_pricing_lib() -> None:
    global _LIB_CACHE
    _LIB_CACHE = None
    if _LIB_PATH.exists():
        _LIB_PATH.unlink()


def build_c7sq_meta() -> dict[str, Any]:
    adj, flist, f_nonadj, f_porb, f_vorb, v_orb8, v_orb10, pair_orb8 = jp._build_c7sq_tables()
    po_flat = np.array(pair_orb8, dtype=np.uint8).ravel()
    vo10 = np.array(v_orb10, dtype=np.int32)
    in_N0 = np.zeros(N2, dtype=bool)
    for v in range(N2):
        y, z = divmod(v, Q)
        if max(min(y, Q - y), min(z, Q - z)) <= 1:
            in_N0[v] = True
    return {
        "adj": adj,
        "flist": flist,
        "f_nonadj": f_nonadj,
        "v_orb10": vo10,
        "pair_orb8": po_flat,
        "in_N0": in_N0,
    }


def build_packed_cover(meta: dict[str, Any], mode: str, use_z2_sym: bool = True) -> dict[str, Any]:
    """Build exact packed independent-set cover for mode in {'tc_a0', 'tc_a1', 'tc_a2', 'tc_a3'}.

    With use_z2_sym=True (exact, zero loss of generality, cross-checked vs unreduced!):
      - Case 3: J = J' + (0,1), break Z_2 stabilizer g(y, z) = (-y mod 7, z) (fixes (0,1)).
      - Case 4: J = J' + (1,1), forbid {(0,6), (6,0)} (covered by Case 3!) AND break Z_2
                stabilizer h(y, z) = (z, y) (fixes (1,1)).
    """
    t0 = time.perf_counter()
    flist = meta["flist"]
    f_nonadj = meta["f_nonadj"]
    in_N0 = meta["in_N0"]
    v_orb8 = [0] * N2
    for v in range(N2):
        y, z = divmod(v, Q)
        a, b = min(y, Q - y), min(z, Q - z)
        if a > b:
            a, b = b, a
        v_orb8[v] = ORB8_IDX.get((a, b), -1)

    orb_reps: dict[int, list[int]] = {}
    for ai in range(40):
        orb_reps.setdefault(v_orb8[flist[ai]], []).append(ai)
    allowed_after_orb = [0] * 8
    cur = (1 << 40) - 1
    for o in range(1, 8):
        allowed_after_orb[o] = cur
        for ai in orb_reps[o]:
            cur ^= (1 << ai)

    sym_sets: list[list[int]] = [[0]]
    chosen: list[int] = []

    def dfs_sym(rem: int) -> None:
        sym_sets.append([0] + [flist[x] for x in chosen])
        m = rem
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            m ^= lsb
            chosen.append(v)
            dfs_sym(m & f_nonadj[v])
            chosen.pop()

    for o in range(1, 8):
        r = orb_reps[o][0]
        chosen.append(r)
        dfs_sym(allowed_after_orb[o] & f_nonadj[r] & ~(1 << r))
        chosen.pop()
    assert len(sym_sets) == 75904

    if mode == "tc_a0":
        n = len(sym_sets)
        lens = np.empty(n, dtype=np.uint8)
        verts = np.zeros((n, 10), dtype=np.uint8)
        f0 = np.ones(n, dtype=np.uint16)
        f1 = np.zeros(n, dtype=np.uint16)
        for i, s in enumerate(sym_sets):
            lens[i] = len(s)
            for j, v in enumerate(s):
                verts[i, j] = v
        return {
            "mode": mode, "n_sets": n, "lens": lens, "verts": verts, "f0": f0, "f1": f1,
            "build_s": time.perf_counter() - t0, "use_z2_sym": use_z2_sym,
        }

    # Enumerate all 242,972 unreduced J' ni (0,0) as (bitmask, list) for Cases 3 & 4
    c3_sets: list[list[int]] = []
    c4_sets: list[list[int]] = []
    v_idx_in_flist = {v: i for i, v in enumerate(flist)}
    # Reflection g(y, z) = (-y mod 7, z) and swap h(y, z) = (z, y) on Z_7^2
    g_map = [((-v // Q) % Q) * Q + (v % Q) for v in range(N2)]
    # Fix integer division for negative:
    g_map = [((-(v // Q)) % Q) * Q + (v % Q) for v in range(N2)]
    h_map = [((v % Q) * Q + (v // Q)) for v in range(N2)]
    # Forbidden in Case 4's J' so J = J' + (1,1) avoids {(0,6), (6,0)}:
    #   (6,5) + (1,1) = (0,6),  (5,6) + (1,1) = (6,0)
    forbid_c4_mask = (1 << v_idx_in_flist[6 * Q + 5]) | (1 << v_idx_in_flist[5 * Q + 6])

    ch_idx: list[int] = []

    def dfs_all(rem: int, mask_f: int) -> None:
        s_vs = [0] + [flist[x] for x in ch_idx]
        if not use_z2_sym:
            c3_sets.append(s_vs)
            c4_sets.append(s_vs)
        else:
            # Case 3: Z_2 reflection g(y, z) = (-y, z)
            mg = 0
            for x in ch_idx:
                mg |= (1 << v_idx_in_flist[g_map[flist[x]]])
            if mask_f <= mg:
                c3_sets.append(s_vs)
            # Case 4: forbid {(0,6), (6,0)} + Z_2 swap h(y, z) = (z, y)
            if not (mask_f & forbid_c4_mask):
                mh = 0
                for x in ch_idx:
                    mh |= (1 << v_idx_in_flist[h_map[flist[x]]])
                if mask_f <= mh:
                    c4_sets.append(s_vs)
        m = rem
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            m ^= lsb
            ch_idx.append(v)
            dfs_all(m & f_nonadj[v], mask_f | lsb)
            ch_idx.pop()

    dfs_all((1 << 40) - 1, 0)

    sh01 = [((v // Q) * Q + ((v % Q + 1) % Q)) for v in range(N2)]
    sh11 = [(((v // Q + 1) % Q) * Q + ((v % Q + 1) % Q)) for v in range(N2)]

    total_n = 1 + (len(sym_sets) - 1) + len(sym_sets) + len(c3_sets) + len(c4_sets)
    lens = np.empty(total_n, dtype=np.uint8)
    verts = np.zeros((total_n, 10), dtype=np.uint8)
    f0 = np.zeros(total_n, dtype=np.uint16)
    f1 = np.zeros(total_n, dtype=np.uint16)

    idx = 0
    lens[idx] = 0; idx += 1
    for s in sym_sets[1:]:
        m = len(s) - 1
        lens[idx] = m
        for j in range(m):
            verts[idx, j] = s[j + 1]
        idx += 1
    force_n0 = (mode == "tc_a1")
    for s in sym_sets:
        m = len(s)
        lens[idx] = m
        if force_n0:
            f1[idx] = 1
        for j, v in enumerate(s):
            verts[idx, j] = v
        idx += 1
    for s in c3_sets:
        m = len(s)
        lens[idx] = m
        fm = 0
        for j, v in enumerate(s):
            sv = sh01[v]
            verts[idx, j] = sv
            if force_n0 and in_N0[sv]:
                fm |= (1 << j)
        f1[idx] = fm
        idx += 1
    for s in c4_sets:
        m = len(s)
        lens[idx] = m
        fm = 0
        for j, v in enumerate(s):
            sv = sh11[v]
            verts[idx, j] = sv
            if force_n0 and in_N0[sv]:
                fm |= (1 << j)
        f1[idx] = fm
        idx += 1
    assert idx == total_n
    return {
        "mode": mode, "n_sets": total_n, "n_c3": len(c3_sets), "n_c4": len(c4_sets),
        "lens": lens, "verts": verts, "f0": f0, "f1": f1,
        "build_s": time.perf_counter() - t0, "use_z2_sym": use_z2_sym,
    }


def eval_feature_from_sets(j0: list[int], j1: list[int], mode: str, meta: dict[str, Any]) -> np.ndarray:
    vo10 = meta["v_orb10"]
    po = meta["pair_orb8"]
    q0 = np.zeros(10, dtype=np.float64)
    q1 = np.zeros(10, dtype=np.float64)
    e00 = np.zeros(8, dtype=np.float64)
    e11 = np.zeros(8, dtype=np.float64)
    e01 = np.zeros(8, dtype=np.float64)
    for v in j0:
        q0[vo10[v]] += 1.0
    for v in j1:
        q1[vo10[v]] += 1.0
    for u in j0:
        u49 = u * 49
        for v in j0:
            if u != v:
                e00[po[u49 + v]] += 1.0
    for u in j1:
        u49 = u * 49
        for v in j1:
            if u != v:
                e11[po[u49 + v]] += 1.0
    for u in j0:
        u49 = u * 49
        for v in j1:
            e01[po[u49 + v]] += 1.0
    q0 /= MULT10
    q1 /= MULT10
    e00[1:] /= MULT8[1:]
    e11[1:] /= MULT8[1:]
    e01[1:] /= MULT8[1:]
    if mode == "tc_a0":
        return np.concatenate([q0[3:], q1[3:], e00[1:], e11[1:], e01[1:]])
    if mode == "tc_a1":
        return np.concatenate([q0[3:], q1, e00[1:], e11[1:], e01[1:]])
    if mode == "tc_a2":
        return np.concatenate([q0, q1, e00[1:], e11[1:], e01[1:]])
    if mode == "tc_a3":
        return np.concatenate([0.5 * (q0 + q1), 0.5 * (e00[1:] + e11[1:]), e01[1:]])
    raise ValueError(mode)


def _unpack_f_to_weights(f: np.ndarray, mode: str, meta: dict[str, Any]) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    vo10 = meta["v_orb10"]
    fq0 = np.zeros(10, dtype=np.float64)
    fq1 = np.zeros(10, dtype=np.float64)
    if mode == "tc_a0":
        fq0[3:] = f[0:7]; fq1[3:] = f[7:14]
        fe00 = f[14:21]; fe11 = f[21:28]; fe01 = f[28:35]
    elif mode == "tc_a1":
        fq0[3:] = f[0:7]; fq1[:] = f[7:17]
        fe00 = f[17:24]; fe11 = f[24:31]; fe01 = f[31:38]
    elif mode == "tc_a2":
        fq0[:] = f[0:10]; fq1[:] = f[10:20]
        fe00 = f[20:27]; fe11 = f[27:34]; fe01 = f[34:41]
    elif mode == "tc_a3":
        fq0[:] = 0.5 * f[0:10]; fq1[:] = 0.5 * f[0:10]
        fe00 = 0.5 * f[10:17]; fe11 = 0.5 * f[10:17]; fe01 = f[17:24]
    else:
        raise ValueError(mode)
    w0 = (fq0 / MULT10)[vo10].astype(np.float64, copy=True)
    w1 = (fq1 / MULT10)[vo10].astype(np.float64, copy=True)
    a00 = np.zeros(8, dtype=np.float64)
    a11 = np.zeros(8, dtype=np.float64)
    a01 = np.zeros(8, dtype=np.float64)
    a00[1:] = 2.0 * fe00 / MULT8[1:]
    a11[1:] = 2.0 * fe11 / MULT8[1:]
    a01[1:] = fe01 / MULT8[1:]
    return w0, w1, a00, a11, a01


class TwoColorSeparator:
    """Exact column-generation HiGHS separating hyperplane oracle backed by
    an 8-thread C99 Branch-and-Bound exact global pricing oracle.
    """

    def __init__(self, cover: dict[str, Any], meta: dict[str, Any], n_seed: int = 80, n_threads: int = 8):
        self.cover = cover
        self.meta = meta
        self.mode = cover["mode"]
        self.sym_swap = 1 if self.mode == "tc_a3" else 0
        self.n_threads = n_threads
        self.lib = compile_pricing_lib()
        self.dim = {"tc_a0": 35, "tc_a1": 38, "tc_a2": 41, "tc_a3": 24}[self.mode]

        self._p_lens = cover["lens"].ctypes.data_as(ctypes.POINTER(ctypes.c_uint8))
        self._p_verts = cover["verts"].ctypes.data_as(ctypes.POINTER(ctypes.c_uint8))
        self._p_f0 = cover["f0"].ctypes.data_as(ctypes.POINTER(ctypes.c_uint16))
        self._p_f1 = cover["f1"].ctypes.data_as(ctypes.POINTER(ctypes.c_uint16))
        self._p_po = meta["pair_orb8"].ctypes.data_as(ctypes.POINTER(ctypes.c_uint8))
        self._out_len = ctypes.c_int32(0)
        self._out_verts = np.zeros(10, dtype=np.uint8)
        self._out_cols = np.zeros(10, dtype=np.uint8)
        self._out_pruned = ctypes.c_int64(0)
        self._out_nodes = ctypes.c_int64(0)

        self.total_price_calls = 0
        self.total_price_s = 0.0
        self.pool: list[np.ndarray] = []
        self._pool_set: set[bytes] = set()

        if n_seed > 0:
            # Always include trivial baseline vertex
            if self.mode == "tc_a0":
                self._add_vertex(eval_feature_from_sets([0], [], self.mode, self.meta))
            else:
                self._add_vertex(eval_feature_from_sets([], [], self.mode, self.meta))
            rng = np.random.default_rng(12345 + (hash(self.mode) % 1000))
            # Seed with random dense directions (much faster BnB pruning than sparse e_i!)
            for _ in range(n_seed):
                r = rng.normal(size=self.dim)
                r /= np.linalg.norm(r)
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
        w0, w1, a00, a11, a01 = _unpack_f_to_weights(f, self.mode, self.meta)
        init_best = -1e300
        if use_pool_warmstart and self.pool:
            init_best = float(np.max(np.asarray(self.pool) @ f)) - 1e-12
        val_c = self.lib.price_2color_exact(
            self.cover["n_sets"],
            self._p_lens,
            self._p_verts,
            self._p_f0,
            self._p_f1,
            self._p_po,
            w0.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            w1.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            a00.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            a11.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            a01.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            self.sym_swap,
            self.n_threads,
            init_best,
            ctypes.byref(self._out_len),
            self._out_verts.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
            self._out_cols.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
            ctypes.byref(self._out_pruned),
            ctypes.byref(self._out_nodes),
        )
        m = int(self._out_len.value)
        if m == 0 and init_best > -1e200:
            # Pool vertex achieved the exact global max!
            V = np.asarray(self.pool)
            bi = int(np.argmax(V @ f))
            v = V[bi].copy()
            val_exact = float(f @ v)
        else:
            j0 = [int(self._out_verts[i]) for i in range(m) if self._out_cols[i] == 0]
            j1 = [int(self._out_verts[i]) for i in range(m) if self._out_cols[i] == 1]
            v = eval_feature_from_sets(j0, j1, self.mode, self.meta)
            val_exact = max(float(val_c), float(f @ v))
        self.total_price_calls += 1
        self.total_price_s += time.perf_counter() - t0
        return val_exact, v

    def separate(
        self,
        x: np.ndarray,
        eps: float = 1e-4,
        max_cg_iters: int = 80,
        exact_rhs_safety: float = 1e-12,
    ) -> tuple[float, np.ndarray | None, float, dict[str, Any]]:
        """Column-generation separating hyperplane LP with exact C99 global pricing oracle.
        Every returned cut (f, g_cert) has g_cert = exact_max(f) + exact_rhs_safety.
        """
        best_viol = -1e9
        best_f: np.ndarray | None = None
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
            b_ub = np.zeros(len(V), dtype=np.float64)
            res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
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
            if gap > 1e-9:
                if self._add_vertex(v_star):
                    added += 1
            if gap <= max(1e-7, 1e-3 * max(lp_viol, 1e-6)):
                break

        info = {
            "cg_iters": cg_iters,
            "added_cols": added,
            "pool_size": len(self.pool),
            "last_gap": float(last_gap),
        }
        if best_viol > eps and best_f is not None:
            return float(best_viol), best_f, float(best_g), info
        return float(best_viol), None, 0.0, info


def build_2color_maps(
    data: dict[str, Any],
    lin: dict[str, Any],
    phys: dict[str, Any],
) -> dict[str, dict[str, Any]]:
    q = data["q"]
    n_vars = data["n_vars"]
    P_inv = lin["P_inv"]
    p_inv_const = lin["p_inv_const"]
    S_map = phys["S_map"]
    s_const = phys["s_const"]
    orb3_kind = phys["orb3_kind"]
    get_o2 = phys["get_o2"]
    canon_triple = phys["canon_triple"]
    orb3_id = phys["orb3_id"]

    orb2d_idx = {c: i for i, c in enumerate(ORB8)}
    mult2d = MULT8
    yz_list = [(y, z) for y in range(q) for z in range(q)]

    def make_q_map(t: int, ocoords: list[tuple[int, int]]) -> tuple[np.ndarray, np.ndarray]:
        Qm = np.zeros((len(ocoords), n_vars), dtype=np.float64)
        qc = np.zeros(len(ocoords), dtype=np.float64)
        for oi, (y, z) in enumerate(ocoords):
            if max(min(t % q, (-t) % q), min(y % q, (-y) % q), min(z % q, (-z) % q)) == 1:
                continue
            o3d = get_o2((t, y, z))
            Qm[oi] = P_inv[o3d]
            qc[oi] = p_inv_const[o3d]
        return Qm, qc

    def make_e7_map(t1: int, t2: int) -> tuple[np.ndarray, np.ndarray]:
        E = np.zeros((7, n_vars), dtype=np.float64)
        c = np.zeros(7, dtype=np.float64)
        o3_cnt = np.zeros((7, phys["n_orb3"]), dtype=np.float64)
        for y1, z1 in yz_list:
            u = (t1, y1, z1)
            for y2, z2 in yz_list:
                d1 = (y2 - y1) % q
                d2 = (z2 - z1) % q
                a, b = min(d1, q - d1), min(d2, q - d2)
                if a > b:
                    a, b = b, a
                oi = orb2d_idx.get((a, b), -1)
                if oi < 1:
                    continue
                v = (t2, y2, z2)
                oi3 = orb3_id[canon_triple(u, v)]
                if orb3_kind[oi3] != "edge":
                    o3_cnt[oi - 1, oi3] += 1.0
        for oi in range(1, 8):
            fac = 1.0 / mult2d[oi]
            nz = np.flatnonzero(o3_cnt[oi - 1] > 0)
            if len(nz) > 0:
                E[oi - 1] = fac * (o3_cnt[oi - 1, nz] @ S_map[nz])
                c[oi - 1] = fac * float(o3_cnt[oi - 1, nz] @ s_const[nz])
        return E, c

    Q_lay = {
        (0, 7): make_q_map(0, ORB8[1:]),
        (1, 7): make_q_map(1, ORB8[1:]),
        (2, 10): make_q_map(2, ORB10),
        (3, 10): make_q_map(3, ORB10),
    }
    E_same = {a: make_e7_map(a, a) for a in (0, 1, 2, 3)}
    E_cross = {a: make_e7_map(a, (a + 1) % q) for a in (0, 1, 2, 3)}

    def stack_parts(parts: list[tuple[np.ndarray, np.ndarray]]) -> dict[str, Any]:
        return {
            "A": np.vstack([p[0] for p in parts]),
            "c": np.concatenate([p[1] for p in parts]),
        }

    return {
        "tc_a0": stack_parts([Q_lay[(0, 7)], Q_lay[(1, 7)], E_same[0], E_same[1], E_cross[0]]),
        "tc_a1": stack_parts([Q_lay[(1, 7)], Q_lay[(2, 10)], E_same[1], E_same[2], E_cross[1]]),
        "tc_a2": stack_parts([Q_lay[(2, 10)], Q_lay[(3, 10)], E_same[2], E_same[3], E_cross[2]]),
        "tc_a3": stack_parts([Q_lay[(3, 10)], E_same[3], E_cross[3]]),
    }


def _cross_check_sym_vs_nosym(seps: dict[str, TwoColorSeparator], meta: dict[str, Any]) -> dict[str, Any]:
    """Cross-check ALL 4 symmetry-broken covers against FULL unreduced covers!"""
    out = {}
    rng = np.random.default_rng(2026)

    # tc_a0: vs 242,972 unreduced
    flist = meta["flist"]
    f_nonadj = meta["f_nonadj"]
    all_sets: list[list[int]] = []
    ch: list[int] = []
    def dfs(rem: int) -> None:
        all_sets.append([0] + [flist[x] for x in ch])
        m = rem
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            m ^= lsb
            ch.append(v)
            dfs(m & f_nonadj[v])
            ch.pop()
    dfs((1 << 40) - 1)
    n = len(all_sets)
    lens = np.empty(n, dtype=np.uint8)
    verts = np.zeros((n, 10), dtype=np.uint8)
    f0 = np.ones(n, dtype=np.uint16)
    f1 = np.zeros(n, dtype=np.uint16)
    for i, s in enumerate(all_sets):
        lens[i] = len(s)
        for j, v in enumerate(s):
            verts[i, j] = v
    sep_a0_full = TwoColorSeparator({"mode": "tc_a0", "n_sets": n, "lens": lens, "verts": verts, "f0": f0, "f1": f1}, meta, n_seed=0)
    md = 0.0
    for _ in range(4):
        f = rng.normal(size=35); f /= np.linalg.norm(f)
        va, _ = seps["tc_a0"].exact_max(f)
        vb, _ = sep_a0_full.exact_max(f)
        md = max(md, abs(va - vb))
    assert md <= 1e-12, f"tc_a0 nosym mismatch: {md}"
    out["tc_a0"] = {"n_sym": seps["tc_a0"].cover["n_sets"], "n_full": n, "max_diff": float(md)}

    # tc_a1, tc_a2, tc_a3: vs unreduced Z_2-off (637,752 sets) & sym_swap off for tc_a3!
    for nm in ("tc_a1", "tc_a2", "tc_a3"):
        cov_full = build_packed_cover(meta, nm, use_z2_sym=False)
        sep_full = TwoColorSeparator(cov_full, meta, n_seed=0)
        sep_full.sym_swap = 0  # disable color-swap sym too in full cross-check!
        md = 0.0
        for _ in range(3):
            f = rng.normal(size=seps[nm].dim); f /= np.linalg.norm(f)
            va, _ = seps[nm].exact_max(f)
            vb, _ = sep_full.exact_max(f)
            md = max(md, abs(va - vb))
        assert md <= 1e-12, f"{nm} nosym mismatch: {md}"
        out[nm] = {"n_sym": seps[nm].cover["n_sets"], "n_full": cov_full["n_sets"], "max_diff": float(md)}
    return out


def run_mandatory_audit(
    seps: dict[str, TwoColorSeparator],
    meta: dict[str, Any],
    res7: dict[str, Any],
    res8: dict[str, Any],
) -> dict[str, Any]:
    t0 = time.perf_counter()
    print("=== MANDATORY AUDIT 1: Exact No-Symmetry-Breaking Cross-Check (ALL 4 slabs) ===", flush=True)
    nosym_res = _cross_check_sym_vs_nosym(seps, meta)
    for nm, d in nosym_res.items():
        print(f"  {nm}: n_sym={d['n_sym']:6d} vs n_full={d['n_full']:6d}  max_diff={d['max_diff']:.2e}", flush=True)

    print("\n=== MANDATORY AUDIT 2: ALL 32,198 Nonzero pool_v5 Vectors ===", flush=True)
    p5 = np.load(ps.C7 / "c7_3_pool_v5.npz")["samp"].astype(np.float64)
    nz_mask = p5[:, 0] > 0.0
    p5_nz = p5[nz_mask]
    coords3 = ps.pc.s4.ORB7_3_COORDS
    c3_idx = {tuple(c): i for i, c in enumerate(coords3)}
    mult3 = np.empty(17, dtype=np.float64)
    for oi, (a_, b_, c_) in enumerate(coords3):
        pts = set()
        for p in itertools.permutations((a_, b_, c_)):
            for s0 in (1, -1):
                for s1 in (1, -1):
                    for s2 in (1, -1):
                        pts.add(((s0 * p[0]) % 7, (s1 * p[1]) % 7, (s2 * p[2]) % 7))
        mult3[oi] = float(len(pts))
    p_mat = p5_nz / (mult3[None, :] * p5_nz[:, 0:1])

    def get_o3d_idx(t: int, y: int, z: int) -> int:
        tt = min(t % 7, (-t) % 7)
        yy = min(y % 7, (-y) % 7)
        zz = min(z % 7, (-z) % 7)
        return c3_idx.get(tuple(sorted((tt, yy, zz))), -1)

    def eval_q_layer(t: int, ocoords: list[tuple[int, int]]) -> np.ndarray:
        out = np.zeros((len(p5_nz), len(ocoords)), dtype=np.float64)
        for oi, (y, z) in enumerate(ocoords):
            o3 = get_o3d_idx(t, y, z)
            if o3 >= 0:
                out[:, oi] = p_mat[:, o3]
        return out

    rng = np.random.default_rng(999)
    p5_specs = [
        ("tc_a0", np.hstack([eval_q_layer(0, ORB8[1:]), eval_q_layer(1, ORB8[1:])]), 14),
        ("tc_a1", np.hstack([eval_q_layer(1, ORB8[1:]), eval_q_layer(2, ORB10)]), 17),
        ("tc_a2", np.hstack([eval_q_layer(2, ORB10), eval_q_layer(3, ORB10)]), 20),
        ("tc_a3", eval_q_layer(3, ORB10), 10),
    ]
    p5_audit = {"n_nonzero": int(len(p5_nz)), "n_empty_skipped": int(np.sum(~nz_mask)), "slabs": {}}
    for nm, Xq, dq in p5_specs:
        sep = seps[nm]
        dirs = []
        for i in range(dq):
            e = np.zeros(sep.dim, dtype=np.float64); e[i] = 1.0; dirs.append(e); dirs.append(-e)
        if nm == "tc_a0":
            w = np.zeros(sep.dim); w[0:7] = MULT8[1:]; w[7:14] = MULT8[1:]; dirs.append(w / np.linalg.norm(w)); dirs.append(-w / np.linalg.norm(w))
            w2 = np.zeros(sep.dim); w2[0:7] = MULT8[1:]; w2[7:14] = -MULT8[1:]; dirs.append(w2 / np.linalg.norm(w2)); dirs.append(-w2 / np.linalg.norm(w2))
        elif nm == "tc_a1":
            w = np.zeros(sep.dim); w[0:7] = MULT8[1:]; w[7:17] = MULT10; dirs.append(w / np.linalg.norm(w)); dirs.append(-w / np.linalg.norm(w))
            w2 = np.zeros(sep.dim); w2[0:7] = MULT8[1:]; w2[7:17] = -MULT10; dirs.append(w2 / np.linalg.norm(w2)); dirs.append(-w2 / np.linalg.norm(w2))
        elif nm == "tc_a2":
            w = np.zeros(sep.dim); w[0:10] = MULT10; w[10:20] = MULT10; dirs.append(w / np.linalg.norm(w)); dirs.append(-w / np.linalg.norm(w))
            w2 = np.zeros(sep.dim); w2[0:10] = MULT10; w2[10:20] = -MULT10; dirs.append(w2 / np.linalg.norm(w2)); dirs.append(-w2 / np.linalg.norm(w2))
        else:
            w = np.zeros(sep.dim); w[0:10] = MULT10; dirs.append(w / np.linalg.norm(w)); dirs.append(-w / np.linalg.norm(w))
        R = rng.normal(size=(16, dq))
        R /= np.linalg.norm(R, axis=1, keepdims=True)
        for r in R:
            e = np.zeros(sep.dim, dtype=np.float64); e[:dq] = r; dirs.append(e)
        max_v = -1e9
        for f in dirs:
            g_ex, _ = sep.exact_max(f)
            mv = float((Xq @ f[:dq]).max() - g_ex)
            if mv > max_v:
                max_v = mv
        assert max_v <= 1e-12, f"pool_v5 2-color audit FAIL {nm}: max_viol={max_v:+.3e}"
        p5_audit["slabs"][nm] = {"n_exact_dirs": len(dirs), "max_viol": float(max_v)}
        print(f"  pool_v5 {nm} ({len(dirs)} exact oracle dirs x {len(p5_nz)} vecs): max_viol={max_v:+.3e}", flush=True)

    print("\n=== MANDATORY AUDIT 3: ALL 6 Real C_7^3 Witnesses (direct phi avg + exact CG) ===", flush=True)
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
    wit_audit = {}
    for wname, verts in witnesses:
        k = len(verts)
        data = ps.ts.build_terwilliger_sdp_data(7, 3, float(k) ** (1.0 / 3.0), eff_only=False, use_clique_localizer=True)
        lin = ps.ts._build_objectives_and_linear_constraints(data)
        phys = pt.build_phys_3pt_info(data)
        tcmaps = build_2color_maps(data, lin, phys)
        z_t, _, _ = pt.witness_moments(verts, data, phys)

        coords = [(v // 49, (v % 49) // 7, v % 7) for v in verts]
        direct = {nm: np.zeros(seps[nm].dim, dtype=np.float64) for nm in seps}
        denom = float(len(verts) * 6)
        for w in coords:
            for ax in (0, 1, 2):
                o1, o2 = (1, 2) if ax == 0 else ((0, 2) if ax == 1 else (0, 1))
                for sgn in (1, -1):
                    by_lay: list[list[int]] = [[] for _ in range(7)]
                    for u in coords:
                        dt = (sgn * (u[ax] - w[ax])) % 7
                        dy = (u[o1] - w[o1]) % 7
                        dz = (u[o2] - w[o2]) % 7
                        by_lay[dt].append(dy * 7 + dz)
                    for a, nm in ((0, "tc_a0"), (1, "tc_a1"), (2, "tc_a2"), (3, "tc_a3")):
                        direct[nm] += eval_feature_from_sets(by_lay[a], by_lay[(a + 1) % 7], nm, meta)
        for nm in direct:
            direct[nm] /= denom

        row = {"k": k, "slabs": {}}
        mx_all = -1e9
        mx_map_err = 0.0
        for nm in ("tc_a0", "tc_a1", "tc_a2", "tc_a3"):
            x_sdp = tcmaps[nm]["A"] @ z_t + tcmaps[nm]["c"]
            map_err = float(np.max(np.abs(x_sdp - direct[nm])))
            assert map_err <= 1e-12, f"Map mismatch {wname} {nm}: {map_err:.3e}"
            v_lp, _, _, cg_info = seps[nm].separate(x_sdp, eps=1e-13, max_cg_iters=40, exact_rhs_safety=0.0)
            assert v_lp <= 1e-12, f"Witness {wname} {nm} OUTSIDE polytope: {v_lp:+.3e}"
            rng_w = np.random.default_rng(100 + k)
            mx_dir = -1e9
            for _ in range(6):
                fw = rng_w.normal(size=seps[nm].dim); fw /= np.linalg.norm(fw)
                gx, _ = seps[nm].exact_max(fw)
                mx_dir = max(mx_dir, float(fw @ x_sdp) - gx)
            assert mx_dir <= 1e-12, f"Witness {wname} {nm} rand dir FAIL: {mx_dir:+.3e}"
            mv = max(float(v_lp), float(mx_dir))
            mx_all = max(mx_all, mv)
            mx_map_err = max(mx_map_err, map_err)
            row["slabs"][nm] = {"map_err": map_err, "cg_max_viol": float(v_lp), "rand_dir_max_viol": float(mx_dir), "cg_info": cg_info}
        row["max_viol_all_4"] = mx_all
        row["max_map_err"] = mx_map_err
        wit_audit[wname] = row
        print(f"  WITNESS {wname} (k={k:2d}): max_map_err={mx_map_err:.2e}  max_viol_all_4={mx_all:+.2e}", flush=True)

    return {
        "nosym_cross_check": nosym_res,
        "pool_v5_audit": p5_audit,
        "witness_audit": wit_audit,
        "audit_s": time.perf_counter() - t0,
    }


if __name__ == "__main__":
    print("Compiling 8-thread C99 BnB exact 2-color pricing engine...", flush=True)
    compile_pricing_lib(force=True)
    meta = build_c7sq_meta()
    print("Building Z2-symmetry-broken packed independent-set covers...", flush=True)
    covers = {}
    for nm in ("tc_a0", "tc_a1", "tc_a2", "tc_a3"):
        c = build_packed_cover(meta, nm, use_z2_sym=True)
        covers[nm] = c
        extra = f" (c3={c['n_c3']}, c4={c['n_c4']})" if "n_c3" in c else ""
        print(f"  {nm}: n_sets={c['n_sets']}{extra} ({c['build_s']:.2f}s)", flush=True)
    print("Seeding TwoColorSeparators (8-thread C99 BnB oracle)...", flush=True)
    seps = {}
    for nm in ("tc_a0", "tc_a1", "tc_a2", "tc_a3"):
        t0 = time.perf_counter()
        seps[nm] = TwoColorSeparator(covers[nm], meta, n_seed=60, n_threads=8)
        print(f"  {nm}: dim={seps[nm].dim}, seed_pool={len(seps[nm].pool)}, "
              f"calls={seps[nm].total_price_calls}, total={time.perf_counter()-t0:.2f}s "
              f"(avg {1000*seps[nm].total_price_s/max(1,seps[nm].total_price_calls):.1f} ms/call)", flush=True)

    res7 = json.loads((ps.C7 / "results.json").read_text())
    res8 = json.loads((ps.C8 / "results.json").read_text())
    audit = run_mandatory_audit(seps, meta, res7, res8)
    (HERE / "audit_2color.json").write_text(json.dumps(audit, indent=2, allow_nan=False))
    print(f"\nALL MANDATORY 2-COLOR SLAB AUDITS PASSED! ({audit['audit_s']:.1f}s)")
