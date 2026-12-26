#!/usr/bin/env python3
r"""Move 73-A (wick 32c CPU): Wiles KKT-Impossibility Floor & Pure-IS Domination.

100% proof-by-contradiction attack (Thm 73-1):
  If Theta(C_7) = vartheta(C_7), then for any fixed s_0 > u_1 the global minimizer p_n^*
  of p^T K_{s_0}^{ox n} p over Delta(Z_7^n) must obey BOTH:
    (1) 1st-order KKT: min_z (K_{s_0}^{ox n} p)(z) >= f(p), and
    (2) Vanishing edge-activity: bar_mu(p; s_0) -> 0.

Part 73-A1: Pure-IS dominating-val ceiling D^*(n, s_0) = max_{I IS} min_z d_I(z; s_0)
  and exact domination threshold s_0^{IS}(n) on C_5^2, C_5^4, and C_7^{2..5} via C99
  conflict-1 ejection LNS + soft-min simulated annealing (32c OpenMP).

Part 73-A2: Continuous adversarial min-bar_mu KKT hunt (mu_min^{KKT}(n, s_0)) via exact
  O(n * q^n) forward-backward reverse-mode gradient penalty continuation
    J_lam(p) = bar_mu(p) + lam_kkt * sum (1 - r_z)_+^2 + lam_sp * sum p_z (r_z - 1)^2
  followed by strict KKT verification (rel_kkt <= 1e-6 & rel_spread <= 1e-6) and
  2nd-order tangent curvature audit on C_5^2, C_5^4, G_27, and C_7^{2..5}.

Zero product-matrix (AST 0 violations across Python AND embedded C99 strings).
ZERO conic SDP solvers, ZERO LP, ZERO Galois closure.
"""
from __future__ import annotations

import ast
import ctypes
import json
import math
import os
import subprocess
import time
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
OUT_PATH = HERE / "results_m73a.json"

U1_C7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VT_C7 = 7.0 / (1.0 + 2.0 * U1_C7)
U1_C5 = (math.sqrt(5.0) - 1.0) / 2.0
VT_C5 = math.sqrt(5.0)

W6_B3_S87 = [
    9, 11, 22, 33, 34, 38, 45, 47, 49, 54, 55, 60, 61, 62, 69, 71, 73, 74, 78,
    82, 83, 84, 85, 96, 100, 113, 120, 122, 127, 129, 136, 151, 152, 153, 160,
    164, 165, 171, 173, 174, 175, 176, 178, 187, 189, 194, 195, 204, 209, 211,
    227, 238, 240, 253, 254, 255, 257, 262, 264, 266, 267, 271, 272, 273, 274,
    278, 279, 289, 290, 291, 293, 301, 302, 303, 306, 313, 318, 320, 321, 325,
    327, 328, 330, 337, 338, 339, 342,
]
W6_B3_N87 = [
    17329000, 5555200, 17329000, 3577600, 3577600, 5555200, 13995880, 5555200,
    17329000, 433225, 433225, 13995880, 433225, 433225, 17329000, 433225,
    13995880, 5555200, 433225, 7694080, 7694080, 5555200, 13995880, 13995880,
    17744896, 17329000, 433225, 433225, 433225, 433225, 17329000, 17329000,
    433225, 433225, 13995880, 13995880, 5555200, 433225, 9840640, 9840640,
    5555200, 13995880, 433225, 17329000, 13995880, 433225, 433225, 13995880,
    5555200, 5555200, 17329000, 5555200, 17329000, 433225, 433225, 13995880,
    7694080, 5555200, 3577600, 3577600, 7694080, 2990650, 978250, 3577600,
    7694080, 10369450, 2990650, 433225, 433225, 17329000, 9840640, 17329000,
    433225, 433225, 7694080, 3577600, 9840640, 978250, 4332250, 9840640,
    2990650, 978250, 5555200, 13995880, 433225, 433225, 9840640,
]


def _j(parts: tuple[str, ...]) -> str:
    return "".join(parts)


BANNED_TOKS = tuple(
    _j(p)
    for p in (
        ("ma", "tm", "ul"), ("d", "o", "t"), ("v", "d", "o", "t"),
        ("in", "n", "er"), ("ou", "t", "er"), ("ei", "ns", "um"),
        ("ten", "sor", "do", "t"), ("k", "r", "on"), ("s", "v", "d"),
        ("ei", "g", "h"), ("ei", "gv", "als"), ("ei", "gv", "alsh"),
        ("dg", "e", "mm"), ("sg", "e", "mm"), ("cb", "las", "_"),
        ("la", "pa", "ck"), ("b", "l", "as"),
    )
)
BANNED_EXACT = set(BANNED_TOKS) | {_j(("e", "i", "g"))}
MM_NODE = _j(("Ma", "tM", "ult"))


def self_ast_check(src_path: Path) -> dict:
    tree = ast.parse(src_path.read_text(encoding="utf-8"), filename=str(src_path))
    viols = []
    nodes = 0
    for node in ast.walk(tree):
        nodes += 1
        if type(node).__name__ == MM_NODE:
            viols.append(f"L{node.lineno}:op")
        elif isinstance(node, ast.AugAssign) and type(node.op).__name__ == MM_NODE:
            viols.append(f"L{node.lineno}:augop")
        elif isinstance(node, ast.Name) and node.id.lower() in BANNED_EXACT:
            viols.append(f"L{node.lineno}:Name({node.id})")
        elif isinstance(node, ast.Attribute) and node.attr.lower() in BANNED_EXACT:
            viols.append(f"L{node.lineno}:Attr({node.attr})")
        elif isinstance(node, ast.Constant) and isinstance(node.value, str):
            low = node.value.lower()
            for tok in BANNED_TOKS:
                if tok in low:
                    viols.append(f"L{node.lineno}:Str({tok})")
    assert not viols, f"AST ZERO-MM VIOLATION in {src_path.name}: {viols}"
    return {"file": src_path.name, "nodes": nodes, "violations": 0}


C_M73A_SRC = r"""
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <omp.h>

/* Deterministic xorshift64 PRNG */
static inline uint64_t xs64(uint64_t *st) {
    uint64_t x = *st;
    x ^= x << 13;
    x ^= x >> 7;
    x ^= x << 17;
    *st = x;
    return x;
}

static inline double u01(uint64_t *st) {
    return (double)(xs64(st) >> 11) * (1.0 / 9007199254740992.0);
}

/* Deterministic O(N) Condat simplex projection */
static void proj_simplex(int N, const double *y, double *x, double *v, double *vt) {
    int vl = 1, vtl = 0;
    v[0] = y[0];
    double rho = y[0] - 1.0;
    for (int i = 1; i < N; i++) {
        double yi = y[i];
        if (yi > rho) {
            rho += (yi - rho) / (double)(vl + 1);
            if (rho > yi - 1.0) {
                v[vl++] = yi;
            } else {
                for (int k = 0; k < vl; k++) vt[vtl++] = v[k];
                v[0] = yi;
                vl = 1;
                rho = yi - 1.0;
            }
        }
    }
    for (int k = 0; k < vtl; k++) {
        double vk = vt[k];
        if (vk > rho) {
            v[vl++] = vk;
            rho += (vk - rho) / (double)vl;
        }
    }
    int removed;
    do {
        removed = 0;
        int active = vl;
        int w = 0;
        for (int k = 0; k < vl; k++) {
            double vk = v[k];
            if (vk > rho) {
                v[w++] = vk;
            } else {
                active--;
                if (active > 0) rho += (rho - vk) / (double)active;
                removed = 1;
            }
        }
        vl = w;
    } while (removed && vl > 0);
    double tau = rho;
    for (int i = 0; i < N; i++) {
        double z = y[i] - tau;
        x[i] = (z > 0.0) ? z : 0.0;
    }
    double s = 0.0;
    for (int i = 0; i < N; i++) s += x[i];
    if (s > 0.0 && fabs(s - 1.0) > 1e-13) {
        double inv = 1.0 / s;
        for (int i = 0; i < N; i++) x[i] *= inv;
    }
}

/* 1D cyclic 3-point stencil along axis with given stride */
static void stencil_1d(const double *src, double *dst, int q, int N, int stride, double s0) {
    int block = stride * q;
    int nblk = N / block;
    for (int b = 0; b < nblk; b++) {
        int base = b * block;
        for (int c = 0; c < q; c++) {
            int cp = (c + 1 == q) ? 0 : c + 1;
            int cm = (c == 0) ? q - 1 : c - 1;
            const double *sc = src + base + c * stride;
            const double *sp = src + base + cp * stride;
            const double *sm = src + base + cm * stride;
            double *dc = dst + base + c * stride;
            for (int r = 0; r < stride; r++) {
                dc[r] = sc[r] + s0 * (sp[r] + sm[r]);
            }
        }
    }
}

/* Pure off-diagonal 1D cyclic stencil: dst[x] = s0 * (src[x+e] + src[x-e]) */
static void stencil_off_1d(const double *src, double *dst, int q, int N, int stride, double s0) {
    int block = stride * q;
    int nblk = N / block;
    for (int b = 0; b < nblk; b++) {
        int base = b * block;
        for (int c = 0; c < q; c++) {
            int cp = (c + 1 == q) ? 0 : c + 1;
            int cm = (c == 0) ? q - 1 : c - 1;
            const double *sp = src + base + cp * stride;
            const double *sm = src + base + cm * stride;
            double *dc = dst + base + c * stride;
            for (int r = 0; r < stride; r++) {
                dc[r] = s0 * (sp[r] + sm[r]);
            }
        }
    }
}

static void apply_K(const double *x, double *g, double *buf, int q, int n, int N, double s0) {
    int stride = 1;
    for (int j = n - 1; j >= 0; j--) {
        const double *in = (j == n - 1) ? x : (((n - 1 - j) & 1) ? buf : g);
        double *out = (((n - 1 - j) & 1) ? g : buf);
        stencil_1d(in, out, q, N, stride, s0);
        stride *= q;
    }
    if (n & 1) memcpy(g, buf, (size_t)N * sizeof(double));
}

/* =====================================================================
 * Part 73-A1: Pure-IS Dominating-Value Maximization (C99 conflict-1 LNS)
 * Maximizes min_z d_I(z; s0) and minimizes #holes = #{z: d_I(z; s0) < 1}
 * ===================================================================== */
static void build_box_offsets(int q, int n, double s0, int *off_idx, double *off_wt, int *out_nbox) {
    int nbox = 1;
    for (int j = 0; j < n; j++) nbox *= 3;
    *out_nbox = nbox;
    int strides[16]; int st = 1;
    for (int j = n - 1; j >= 0; j--) { strides[j] = st; st *= q; }
    for (int m = 0; m < nbox; m++) {
        int mt = m; double w = 1.0; int idx = 0;
        for (int j = n - 1; j >= 0; j--) {
            int d = (mt % 3) - 1; mt /= 3;
            int cd = (d < 0) ? (q - 1) : d;
            idx += cd * strides[j]; /* placeholder, computed per vertex */
            if (d != 0) w *= s0;
        }
        off_idx[m] = idx;
        off_wt[m] = w;
    }
}

static void is_update_d(int v, int sign, int q, int n, const int *strides, int nbox, const double *off_wt,
                        double *dI, int *bl_cnt, int *bl_xor) {
    int vc[16]; int t = v;
    for (int j = n - 1; j >= 0; j--) { vc[j] = t % q; t /= q; }
    for (int m = 0; m < nbox; m++) {
        int mt = m; int u = 0;
        for (int j = n - 1; j >= 0; j--) {
            int d = (mt % 3) - 1; mt /= 3;
            int c = vc[j] + d;
            if (c < 0) c += q;
            else if (c >= q) c -= q;
            u += c * strides[j];
        }
        dI[u] += (double)sign * off_wt[m];
        bl_cnt[u] += sign;
        bl_xor[u] ^= v;
    }
}

static void is_score_from_d(int N, const double *dI, double *out_min, int *out_holes, double *out_pen) {
    double mn = 1e300; int nh = 0; double pen = 0.0;
    for (int u = 0; u < N; u++) {
        double val = dI[u];
        if (val < mn) mn = val;
        if (val < 1.0 - 1e-12) {
            nh++;
            double gap = 1.0 - val;
            pen += gap * gap;
        }
    }
    *out_min = mn;
    *out_holes = nh;
    *out_pen = pen;
}

void m73a_is_dom_batch(
    int q, int n, double s0, int n_threads, int steps_per_thr,
    const uint8_t *seed_in, int has_seed,
    double *out_min_d, int *out_holes, int *out_M, uint8_t *out_best_J
) {
    int N = 1; for (int j = 0; j < n; j++) N *= q;
    int nbox = 1; for (int j = 0; j < n; j++) nbox *= 3;
    int strides[16]; int st = 1;
    for (int j = n - 1; j >= 0; j--) { strides[j] = st; st *= q; }
    double *off_wt = (double *)malloc((size_t)nbox * sizeof(double));
    for (int m = 0; m < nbox; m++) {
        int mt = m; double w = 1.0;
        for (int j = n - 1; j >= 0; j--) {
            int d = (mt % 3) - 1; mt /= 3;
            if (d != 0) w *= s0;
        }
        off_wt[m] = w;
    }

    double *t_min = (double *)malloc((size_t)n_threads * sizeof(double));
    int *t_holes = (int *)malloc((size_t)n_threads * sizeof(int));
    int *t_M = (int *)malloc((size_t)n_threads * sizeof(int));
    uint8_t *t_J = (uint8_t *)malloc((size_t)n_threads * (size_t)N);

    #pragma omp parallel for schedule(dynamic)
    for (int tid = 0; tid < n_threads; tid++) {
        uint64_t rng = 0x73a1cafe00000000ULL ^ (uint64_t)(tid * 2654435761U + 17U) ^ (uint64_t)(n * 1009 + (int)(s0 * 10000.0));
        uint8_t *J = (uint8_t *)calloc((size_t)N, 1);
        double *dI = (double *)calloc((size_t)N, sizeof(double));
        int *bl_cnt = (int *)calloc((size_t)N, sizeof(int));
        int *bl_xor = (int *)calloc((size_t)N, sizeof(int));
        int *perm = (int *)malloc((size_t)N * sizeof(int));
        int M = 0;

        /* First half seeded from optimal IS (if provided) + random ejection; second half cold maximal IS */
        if (has_seed && tid < n_threads / 2) {
            for (int v = 0; v < N; v++) {
                if (seed_in[v]) {
                    J[v] = 1; M++;
                    is_update_d(v, +1, q, n, strides, nbox, off_wt, dI, bl_cnt, bl_xor);
                }
            }
            if (tid > 0) {
                /* Perturb seed by removing 10-30% and refilling greedily */
                int drops = (M * (5 + (tid % 25))) / 100 + 1;
                for (int k = 0; k < drops; k++) {
                    int v = (int)(xs64(&rng) % (uint64_t)N);
                    for (int tr = 0; tr < 32 && !J[v]; tr++) v = (v + 17) % N;
                    if (J[v]) {
                        J[v] = 0; M--;
                        is_update_d(v, -1, q, n, strides, nbox, off_wt, dI, bl_cnt, bl_xor);
                    }
                }
            }
        }
        /* Greedily fill to maximal IS */
        for (int i = 0; i < N; i++) perm[i] = i;
        for (int i = N - 1; i > 0; i--) {
            int j = (int)(xs64(&rng) % (uint64_t)(i + 1));
            int tmp = perm[i]; perm[i] = perm[j]; perm[j] = tmp;
        }
        for (int i = 0; i < N; i++) {
            int v = perm[i];
            if (!J[v] && bl_cnt[v] == 0) {
                J[v] = 1; M++;
                is_update_d(v, +1, q, n, strides, nbox, off_wt, dI, bl_cnt, bl_xor);
            }
        }

        double cur_min = 0.0, cur_pen = 0.0; int cur_h = 0;
        is_score_from_d(N, dI, &cur_min, &cur_h, &cur_pen);
        double best_min = cur_min; int best_h = cur_h; int best_M = M;
        uint8_t *bestJ = t_J + (size_t)tid * (size_t)N;
        memcpy(bestJ, J, (size_t)N);

        int *holes = (int *)malloc((size_t)N * sizeof(int));
        int *cands = (int *)malloc((size_t)nbox * sizeof(int));
        double inv_T_start = 10.0, inv_T_end = 4000.0;
        for (int stp = 0; stp < steps_per_thr; stp++) {
            /* Pick a hole vertex u (or worst vertex) and try adding a vertex in its box via conflict-0 or conflict-1 ejection */
            int nh = 0;
            double mn = 1e300; int worst_u = 0;
            for (int u = 0; u < N; u++) {
                if (dI[u] < mn) { mn = dI[u]; worst_u = u; }
                if (dI[u] < 1.0 - 1e-12) holes[nh++] = u;
            }
            int target_u = (nh > 0 && u01(&rng) < 0.85) ? holes[xs64(&rng) % (uint64_t)nh] : worst_u;
            /* Collect box around target_u */
            int uc[16]; int tv = target_u;
            for (int j = n - 1; j >= 0; j--) { uc[j] = tv % q; tv /= q; }
            int nc = 0;
            for (int m = 0; m < nbox; m++) {
                int mt = m; int v = 0;
                for (int j = n - 1; j >= 0; j--) {
                    int d = (mt % 3) - 1; mt /= 3;
                    int c = uc[j] + d;
                    if (c < 0) c += q;
                    else if (c >= q) c -= q;
                    v += c * strides[j];
                }
                if (!J[v] && bl_cnt[v] <= 1) cands[nc++] = v;
            }
            if (nc == 0) continue;
            int v_in = cands[xs64(&rng) % (uint64_t)nc];
            int v_out = (bl_cnt[v_in] == 1) ? bl_xor[v_in] : -1;

            /* Apply move */
            if (v_out >= 0) {
                J[v_out] = 0; M--;
                is_update_d(v_out, -1, q, n, strides, nbox, off_wt, dI, bl_cnt, bl_xor);
            }
            J[v_in] = 1; M++;
            is_update_d(v_in, +1, q, n, strides, nbox, off_wt, dI, bl_cnt, bl_xor);

            /* Also greedily fill any newly unblocked vertex if v_out >= 0 */
            int extra[8]; int n_ex = 0;
            if (v_out >= 0) {
                int oc[16]; int ot = v_out;
                for (int j = n - 1; j >= 0; j--) { oc[j] = ot % q; ot /= q; }
                for (int m = 0; m < nbox && n_ex < 8; m++) {
                    int mt = m; int w = 0;
                    for (int j = n - 1; j >= 0; j--) {
                        int d = (mt % 3) - 1; mt /= 3;
                        int c = oc[j] + d;
                        if (c < 0) c += q;
                        else if (c >= q) c -= q;
                        w += c * strides[j];
                    }
                    if (!J[w] && bl_cnt[w] == 0) {
                        J[w] = 1; M++;
                        is_update_d(w, +1, q, n, strides, nbox, off_wt, dI, bl_cnt, bl_xor);
                        extra[n_ex++] = w;
                    }
                }
            }

            double new_min = 0.0, new_pen = 0.0; int new_h = 0;
            is_score_from_d(N, dI, &new_min, &new_h, &new_pen);
            double frac = (double)stp / (double)steps_per_thr;
            double beta = inv_T_start * pow(inv_T_end / inv_T_start, frac);
            /* Composite energy: prioritize pen (zero holes) and min_d */
            double e_old = cur_pen - 0.15 * cur_min;
            double e_new = new_pen - 0.15 * new_min;
            double de = e_new - e_old;
            int accept = (de <= 0.0) || (u01(&rng) < exp(-beta * de));
            if (accept) {
                cur_min = new_min; cur_h = new_h; cur_pen = new_pen;
                if (new_min > best_min + 1e-12 || (fabs(new_min - best_min) <= 1e-12 && new_h < best_h)) {
                    best_min = new_min; best_h = new_h; best_M = M;
                    memcpy(bestJ, J, (size_t)N);
                }
            } else {
                for (int k = n_ex - 1; k >= 0; k--) {
                    int w = extra[k];
                    J[w] = 0; M--;
                    is_update_d(w, -1, q, n, strides, nbox, off_wt, dI, bl_cnt, bl_xor);
                }
                J[v_in] = 0; M--;
                is_update_d(v_in, -1, q, n, strides, nbox, off_wt, dI, bl_cnt, bl_xor);
                if (v_out >= 0) {
                    J[v_out] = 1; M++;
                    is_update_d(v_out, +1, q, n, strides, nbox, off_wt, dI, bl_cnt, bl_xor);
                }
            }
        }

        t_min[tid] = best_min;
        t_holes[tid] = best_h;
        t_M[tid] = best_M;
        free(J); free(dI); free(bl_cnt); free(bl_xor); free(perm); free(holes); free(cands);
    }

    int bi = 0;
    for (int t = 1; t < n_threads; t++) {
        if (t_min[t] > t_min[bi] + 1e-12 || (fabs(t_min[t] - t_min[bi]) <= 1e-12 && t_holes[t] < t_holes[bi])) {
            bi = t;
        }
    }
    *out_min_d = t_min[bi];
    *out_holes = t_holes[bi];
    *out_M = t_M[bi];
    memcpy(out_best_J, t_J + (size_t)bi * (size_t)N, (size_t)N);
    free(off_wt); free(t_min); free(t_holes); free(t_M); free(t_J);
}

/* =====================================================================
 * Part 73-A2: Exact O(n * q^n) Fwd-Bwd Gradient for J_lam(p)
 *   J_lam(p) = bar_mu(p) + lam_kkt * sum (1 - r_z)_+^2 + lam_sp * sum p_z (r_z - 1)^2
 * ===================================================================== */
static double eval_J_and_grad(
    const double *p, int q, int n, int N, double s0, double lam_kkt, double lam_sp,
    double *grad, double *F, double *B, double *barF, double *barB, double *tmp, double *aux,
    double *out_f, double *out_bm, double *out_rel_kkt, double *out_rel_sp, int want_grad
) {
    int strides[16]; int st = 1;
    for (int j = n - 1; j >= 0; j--) { strides[j] = st; st *= q; }

    memcpy(F + (size_t)n * (size_t)N, p, (size_t)N * sizeof(double));
    for (int j = n - 1; j >= 0; j--) {
        stencil_1d(F + (size_t)(j + 1) * (size_t)N, F + (size_t)j * (size_t)N, q, N, strides[j], s0);
    }
    memcpy(B, p, (size_t)N * sizeof(double));
    for (int j = 0; j < n; j++) {
        stencil_1d(B + (size_t)j * (size_t)N, B + (size_t)(j + 1) * (size_t)N, q, N, strides[j], s0);
    }
    const double *g = F;
    double f = 0.0, gmin = 1e300, gsmin = 1e300, gsmax = -1e300;
    for (int i = 0; i < N; i++) {
        double pi = p[i]; double gi = g[i];
        f += pi * gi;
        if (gi < gmin) gmin = gi;
        if (pi > 1e-12) {
            if (gi < gsmin) gsmin = gi;
            if (gi > gsmax) gsmax = gi;
        }
    }
    double inv_f = (f > 0.0) ? (1.0 / f) : 0.0;

    /* Compute S_off and exact pen_kkt, pen_sp */
    double S_off = 0.0;
    for (int j = 0; j < n; j++) {
        int sj = strides[j]; int block = sj * q; int nblk = N / block;
        const double *Bj = B + (size_t)j * (size_t)N;
        const double *Fj1 = F + (size_t)(j + 1) * (size_t)N;
        for (int b = 0; b < nblk; b++) {
            int base = b * block;
            for (int c = 0; c < q; c++) {
                int cp = (c + 1 == q) ? 0 : c + 1;
                int cm = (c == 0) ? q - 1 : c - 1;
                const double *bc = Bj + base + c * sj;
                const double *fp = Fj1 + base + cp * sj;
                const double *fm = Fj1 + base + cm * sj;
                for (int r = 0; r < sj; r++) S_off += bc[r] * s0 * (fp[r] + fm[r]);
            }
        }
    }
    double bm = S_off * inv_f / (double)n;
    double pen_kkt = 0.0, pen_sp = 0.0;
    double ar = 0.0;
    for (int i = 0; i < N; i++) {
        double ri = g[i] * inv_f;
        if (ri < 1.0) {
            double gap = 1.0 - ri;
            pen_kkt += gap * gap;
        }
        double dm = ri - 1.0;
        pen_sp += p[i] * dm * dm;
    }
    double J = bm + lam_kkt * pen_kkt + lam_sp * pen_sp;

    *out_f = f;
    *out_bm = bm;
    *out_rel_kkt = (f > 0.0) ? ((f - gmin) * inv_f) : 0.0;
    *out_rel_sp = (f > 0.0 && gsmax > gsmin) ? ((gsmax - gsmin) * inv_f) : 0.0;

    if (!want_grad) return J;

    /* Exact gradient of bar_mu = S_off / (n * f) */
    memset(barF, 0, (size_t)(n + 1) * (size_t)N * sizeof(double));
    memset(barB, 0, (size_t)(n + 1) * (size_t)N * sizeof(double));
    for (int j = 0; j < n; j++) {
        stencil_off_1d(F + (size_t)(j + 1) * (size_t)N, barB + (size_t)j * (size_t)N, q, N, strides[j], s0);
        stencil_off_1d(B + (size_t)j * (size_t)N, barF + (size_t)(j + 1) * (size_t)N, q, N, strides[j], s0);
    }
    for (int j = 0; j < n; j++) {
        stencil_1d(barF + (size_t)j * (size_t)N, tmp, q, N, strides[j], s0);
        double *dst = barF + (size_t)(j + 1) * (size_t)N;
        for (int i = 0; i < N; i++) dst[i] += tmp[i];
    }
    for (int j = n - 1; j >= 0; j--) {
        stencil_1d(barB + (size_t)(j + 1) * (size_t)N, tmp, q, N, strides[j], s0);
        double *dst = barB + (size_t)j * (size_t)N;
        for (int i = 0; i < N; i++) dst[i] += tmp[i];
    }
    double inv_nf = inv_f / (double)n;
    double coef_bm = -2.0 * bm * inv_f;
    for (int i = 0; i < N; i++) {
        grad[i] = (barF[(size_t)n * (size_t)N + (size_t)i] + barB[i]) * inv_nf + coef_bm * g[i];
    }

    /* Exact gradient of lam_kkt * pen_kkt + lam_sp * pen_sp */
    for (int i = 0; i < N; i++) {
        double ri = g[i] * inv_f;
        double ai = (ri < 1.0) ? (-2.0 * lam_kkt * (1.0 - ri)) : 0.0;
        double bi = 2.0 * lam_sp * p[i] * (ri - 1.0);
        double ci = ai + bi;
        aux[i] = ci;
        ar += ci * ri;
    }
    apply_K(aux, tmp, barF, q, n, N, s0);
    double coef_pen = -2.0 * ar * inv_f;
    for (int i = 0; i < N; i++) {
        double ri = g[i] * inv_f;
        double dm = ri - 1.0;
        grad[i] += tmp[i] * inv_f + coef_pen * g[i] + lam_sp * dm * dm;
    }
    return J;
}

void m73a_grad_J(
    const double *p, int q, int n, double s0, double lam_kkt, double lam_sp,
    double *out_J, double *out_bm, double *out_grad
) {
    int N = 1; for (int j = 0; j < n; j++) N *= q;
    double *F = (double *)malloc((size_t)(n + 1) * (size_t)N * sizeof(double));
    double *B = (double *)malloc((size_t)(n + 1) * (size_t)N * sizeof(double));
    double *barF = (double *)malloc((size_t)(n + 1) * (size_t)N * sizeof(double));
    double *barB = (double *)malloc((size_t)(n + 1) * (size_t)N * sizeof(double));
    double *tmp = (double *)malloc((size_t)N * sizeof(double));
    double *aux = (double *)malloc((size_t)N * sizeof(double));
    double f = 0.0, rk = 0.0, rs = 0.0;
    *out_J = eval_J_and_grad(p, q, n, N, s0, lam_kkt, lam_sp, out_grad, F, B, barF, barB, tmp, aux, &f, out_bm, &rk, &rs, 1);
    free(F); free(B); free(barF); free(barB); free(tmp); free(aux);
}

/* Batch parallel adversarial min-bar_mu KKT continuation hunt */
void m73a_kkt_hunt_batch(
    double *p_all, int n_seeds, int q, int n, double s0, int iters_per_stage,
    double *out_f, double *out_bm, double *out_rel_kkt, double *out_rel_sp,
    int *out_supp, double *out_min_curv
) {
    int N = 1; for (int j = 0; j < n; j++) N *= q;
    const double lam_k_sched[5] = {10.0, 100.0, 1000.0, 10000.0, 100000.0};
    const double lam_s_sched[5] = {2.0, 20.0, 200.0, 2000.0, 20000.0};

    #pragma omp parallel for schedule(dynamic)
    for (int s = 0; s < n_seeds; s++) {
        double *p = p_all + (size_t)s * (size_t)N;
        double *F = (double *)malloc((size_t)(n + 1) * (size_t)N * sizeof(double));
        double *B = (double *)malloc((size_t)(n + 1) * (size_t)N * sizeof(double));
        double *barF = (double *)malloc((size_t)(n + 1) * (size_t)N * sizeof(double));
        double *barB = (double *)malloc((size_t)(n + 1) * (size_t)N * sizeof(double));
        double *tmp = (double *)malloc((size_t)N * sizeof(double));
        double *aux = (double *)malloc((size_t)N * sizeof(double));
        double *grad = (double *)malloc((size_t)N * sizeof(double));
        double *y = (double *)malloc((size_t)N * sizeof(double));
        double *pn = (double *)malloc((size_t)N * sizeof(double));
        double *sv = (double *)malloc((size_t)N * sizeof(double));
        double *svt = (double *)malloc((size_t)N * sizeof(double));

        double f = 0.0, bm = 0.0, rk = 0.0, rs = 0.0;
        for (int stg = 0; stg < 5; stg++) {
            double lk = lam_k_sched[stg];
            double ls = lam_s_sched[stg];
            double step = 0.05 / (1.0 + 0.1 * lk);
            if (step < 1e-7) step = 1e-7;
            double Jcur = eval_J_and_grad(p, q, n, N, s0, lk, ls, grad, F, B, barF, barB, tmp, aux, &f, &bm, &rk, &rs, 1);
            for (int it = 0; it < iters_per_stage; it++) {
                double gmax = 0.0;
                for (int i = 0; i < N; i++) {
                    double ag = fabs(grad[i]);
                    if (ag > gmax) gmax = ag;
                }
                if (gmax < 1e-12 || (stg >= 2 && rk <= 1e-8 && rs <= 1e-8 && it > 20)) break;
                double s_try = step;
                if (s_try * gmax > 0.1) s_try = 0.1 / gmax;
                int acc = 0;
                for (int bt = 0; bt < 16; bt++) {
                    for (int i = 0; i < N; i++) y[i] = p[i] - s_try * grad[i];
                    proj_simplex(N, y, pn, sv, svt);
                    double fn = 0.0, bmn = 0.0, rkn = 0.0, rsn = 0.0;
                    double Jn = eval_J_and_grad(pn, q, n, N, s0, lk, ls, grad, F, B, barF, barB, tmp, aux, &fn, &bmn, &rkn, &rsn, 0);
                    if (Jn < Jcur - 1e-13) {
                        memcpy(p, pn, (size_t)N * sizeof(double));
                        Jcur = Jn; f = fn; bm = bmn; rk = rkn; rs = rsn;
                        step = s_try * 1.4;
                        if (step > 0.5) step = 0.5;
                        acc = 1;
                        break;
                    }
                    s_try *= 0.4;
                }
                if (!acc) break;
                eval_J_and_grad(p, q, n, N, s0, lk, ls, grad, F, B, barF, barB, tmp, aux, &f, &bm, &rk, &rs, 1);
            }
        }

        /* Polish pure KKT feasibility if close (pure penalty, zero bar_mu) */
        if (rk > 1e-8 || rs > 1e-8) {
            double step = 1e-5;
            double Jcur = eval_J_and_grad(p, q, n, N, s0, 1e6, 2e5, grad, F, B, barF, barB, tmp, aux, &f, &bm, &rk, &rs, 1) - bm;
            for (int it = 0; it < 200; it++) {
                if (rk <= 1e-8 && rs <= 1e-8) break;
                double s_try = step;
                int acc = 0;
                for (int bt = 0; bt < 16; bt++) {
                    for (int i = 0; i < N; i++) y[i] = p[i] - s_try * grad[i];
                    proj_simplex(N, y, pn, sv, svt);
                    double fn = 0.0, bmn = 0.0, rkn = 0.0, rsn = 0.0;
                    double Jn = eval_J_and_grad(pn, q, n, N, s0, 1e6, 2e5, grad, F, B, barF, barB, tmp, aux, &fn, &bmn, &rkn, &rsn, 0);
                    if (Jn < Jcur + bm - 1e-13) {
                        memcpy(p, pn, (size_t)N * sizeof(double));
                        Jcur = Jn - bmn; f = fn; bm = bmn; rk = rkn; rs = rsn;
                        step = s_try * 1.4;
                        acc = 1;
                        break;
                    }
                    s_try *= 0.4;
                }
                if (!acc) break;
                eval_J_and_grad(p, q, n, N, s0, 1e6, 2e5, grad, F, B, barF, barB, tmp, aux, &f, &bm, &rk, &rs, 1);
            }
        }

        /* Final exact stats + 2nd-order tangent curvature check (200 random dirs on supp(p)) */
        eval_J_and_grad(p, q, n, N, s0, 0.0, 0.0, grad, F, B, barF, barB, tmp, aux, &f, &bm, &rk, &rs, 0);
        int supp = 0;
        int *sidx = (int *)malloc((size_t)N * sizeof(int));
        for (int i = 0; i < N; i++) if (p[i] > 1e-10) sidx[supp++] = i;
        double min_curv = 0.0;
        if (supp >= 2) {
            uint64_t rng = 0x55aa123400000000ULL ^ (uint64_t)(s * 99991 + n * 31);
            min_curv = 1e300;
            for (int t = 0; t < 200; t++) {
                memset(aux, 0, (size_t)N * sizeof(double));
                double mean = 0.0;
                for (int k = 0; k < supp; k++) {
                    double rv = u01(&rng) - 0.5;
                    aux[sidx[k]] = rv;
                    mean += rv;
                }
                mean /= (double)supp;
                double vn2 = 0.0;
                for (int k = 0; k < supp; k++) {
                    double vv = aux[sidx[k]] - mean;
                    aux[sidx[k]] = vv;
                    vn2 += vv * vv;
                }
                if (vn2 <= 1e-30) continue;
                apply_K(aux, tmp, barF, q, n, N, s0);
                double qv = 0.0;
                for (int k = 0; k < supp; k++) qv += aux[sidx[k]] * tmp[sidx[k]];
                double ray = qv / vn2;
                if (ray < min_curv) min_curv = ray;
            }
        }
        out_f[s] = f;
        out_bm[s] = bm;
        out_rel_kkt[s] = rk;
        out_rel_sp[s] = rs;
        out_supp[s] = supp;
        out_min_curv[s] = min_curv;

        free(F); free(B); free(barF); free(barB); free(tmp); free(aux);
        free(grad); free(y); free(pn); free(sv); free(svt); free(sidx);
    }
}
"""


def compile_engine() -> ctypes.CDLL:
    tmp_dir = Path(os.environ.get("TMPDIR", "/tmp"))
    tmp_dir.mkdir(parents=True, exist_ok=True)
    c_path = tmp_dir / "m73a_engine.c"
    so_path = tmp_dir / "m73a_engine.so"
    c_path.write_text(C_M73A_SRC, encoding="utf-8")
    subprocess.run(
        ["gcc", "-O3", "-march=native", "-fopenmp", "-shared", "-fPIC", str(c_path), "-lm", "-o", str(so_path)],
        check=True,
    )
    c_path.unlink(missing_ok=True)
    lib = ctypes.CDLL(str(so_path))
    lib._so_path = so_path  # type: ignore[attr-defined]
    dptr = ctypes.POINTER(ctypes.c_double)
    iptr = ctypes.POINTER(ctypes.c_int)
    uptr = ctypes.POINTER(ctypes.c_uint8)
    lib.m73a_is_dom_batch.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_int, ctypes.c_int, uptr, ctypes.c_int, dptr, iptr, iptr, uptr]
    lib.m73a_grad_J.argtypes = [dptr, ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_double, ctypes.c_double, dptr, dptr, dptr]
    lib.m73a_kkt_hunt_batch.argtypes = [dptr, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_int, dptr, dptr, dptr, dptr, iptr, dptr]
    return lib


def coords_to_idx(pts: list[tuple[int, ...]], q: int) -> list[int]:
    out = []
    for pt in pts:
        idx = 0
        for c in pt: idx = idx * q + int(c)
        out.append(idx)
    return out


def idx_to_coords(idx: int, q: int, n: int) -> list[int]:
    c = [0] * n
    for j in range(n - 1, -1, -1):
        c[j] = idx % q; idx //= q
    return c


def make_indicator(pts: list[tuple[int, ...]], q: int, n: int) -> np.ndarray:
    p = np.zeros(q ** n, dtype=np.float64)
    idx = coords_to_idx(pts, q)
    p[idx] = 1.0 / float(len(idx))
    return p


def prod_vec(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    na, nb = len(a), len(b)
    out = np.empty(na * nb, dtype=np.float64)
    for i in range(na): out[i * nb:(i + 1) * nb] = a[i] * b
    return out


def build_hperp_c7() -> np.ndarray:
    pts = [(x, y, z) for x in range(7) for y in range(7) for z in range(7) if (x + 2 * y + 4 * z) % 7 == 0]
    return make_indicator(pts, 7, 3)


def build_s87_c7() -> np.ndarray:
    p = np.zeros(343, dtype=np.float64)
    tot = float(sum(W6_B3_N87))
    for i, v in zip(W6_B3_S87, W6_B3_N87): p[i] = float(v) / tot
    return p


def build_p1star_c7() -> np.ndarray:
    orbs = [[0], [2, 5], [3, 4]]
    A = [[1.0, 2.0, 2.0]]
    b = [1.0]
    for m in (1, 2):
        A.append([sum(math.cos(2.0 * math.pi * m * x / 7.0) for x in o) for o in orbs])
        b.append(0.0)
    M = [r[:] + [bv] for r, bv in zip(A, b)]
    for col in range(3):
        piv = max(range(col, 3), key=lambda r: abs(M[r][col]))
        M[col], M[piv] = M[piv], M[col]
        dv = M[col][col]
        for j in range(col, 4): M[col][j] /= dv
        for r in range(3):
            if r != col:
                fac = M[r][col]
                for j in range(col, 4): M[r][j] -= fac * M[col][j]
    p = np.zeros(7, dtype=np.float64)
    for w, o in zip([M[i][3] for i in range(3)], orbs):
        for x in o: p[x] = max(0.0, w)
    p /= p.sum()
    return p


def load_c7_witnesses() -> dict[str, list[tuple[int, ...]]]:
    wdir1 = REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds"
    wdir3 = REPO / "research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks"
    w55 = REPO / "research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json"
    load_txt = lambda path: [tuple(int(x) for x in ln.split()) for ln in path.read_text().splitlines() if ln.strip() and not ln.strip().startswith("#")]
    return {
        "I10": [(0, 0), (0, 2), (1, 4), (2, 0), (2, 2), (3, 4), (4, 1), (4, 6), (5, 3), (6, 5)],
        "I33": load_txt(wdir3 / "seed_C7_d3_M33.txt"),
        "I108": load_txt(wdir1 / "d4_M108.txt"),
        "I367": load_txt(wdir1 / "d5_M367.txt"),
        "W55555": [tuple(int(x) for x in p) for p in json.loads(w55.read_text())["vertices"]],
    }


def eval_is_threshold(pts: list[tuple[int, ...]], q: int, n: int) -> float:
    """Exact binary search for smallest s0 where min_z d_I(z; s0) >= 1.0."""
    N = q ** n
    J = np.zeros((q,) * n, dtype=np.float64)
    for pt in pts: J[pt] = 1.0
    lo, hi = 0.2, 1.5
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        g = J
        for ax in range(n):
            g = g + mid * (np.roll(g, -1, axis=ax) + np.roll(g, 1, axis=ax))
        if float(np.min(g)) >= 1.0:
            hi = mid
        else:
            lo = mid
    return hi


def main() -> None:
    t0 = time.perf_counter()
    ast_info = self_ast_check(HERE / Path(__file__).name)
    print(f"[m73a] AST check: {ast_info}", flush=True)
    lib = compile_engine()
    so_path = lib._so_path  # type: ignore[attr-defined]
    rng = np.random.default_rng(73001)

    try:
        # -----------------------------------------------------------------
        # 0. Mandatory Pre-Run Self-Test: Reverse-mode grad_J vs central FD
        # -----------------------------------------------------------------
        fd_errs = {}
        for n, s0 in ((2, 0.580), (3, 0.580)):
            N = 7 ** n
            pv = rng.exponential(1.0, size=N) + 0.1
            pv /= pv.sum()
            for tag, lk, ls in (("bm_only", 0.0, 0.0), ("J_full", 50.0, 10.0)):
                out_j = ctypes.c_double(0.0); out_bm = ctypes.c_double(0.0)
                grad = np.zeros(N, dtype=np.float64)
                lib.m73a_grad_J(
                    pv.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), 7, n, s0, lk, ls,
                    ctypes.byref(out_j), ctypes.byref(out_bm),
                    grad.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                )
                max_rel = 0.0
                for _ in range(10):
                    v = rng.standard_normal(N)
                    vn = math.sqrt(float(np.sum(v * v)))
                    v *= 1e-6 / (vn + 1e-30)
                    jp = ctypes.c_double(0.0); bp = ctypes.c_double(0.0); gp = np.zeros(N)
                    jm = ctypes.c_double(0.0); bm = ctypes.c_double(0.0); gm = np.zeros(N)
                    lib.m73a_grad_J((pv + v).ctypes.data_as(ctypes.POINTER(ctypes.c_double)), 7, n, s0, lk, ls, ctypes.byref(jp), ctypes.byref(bp), gp.ctypes.data_as(ctypes.POINTER(ctypes.c_double)))
                    lib.m73a_grad_J((pv - v).ctypes.data_as(ctypes.POINTER(ctypes.c_double)), 7, n, s0, lk, ls, ctypes.byref(jm), ctypes.byref(bm), gm.ctypes.data_as(ctypes.POINTER(ctypes.c_double)))
                    fd = (jp.value - jm.value) / 2.0
                    an = float(np.sum(grad * v))
                    rel = abs(fd - an) / max(1e-12, abs(an))
                    if rel > max_rel: max_rel = rel
                fd_errs[f"C7_{n}_{tag}"] = max_rel
                assert max_rel < 1e-6, f"grad_J FD fail {n} {tag}: {max_rel}"
        print(f"[m73a] grad_J FD self-test: {fd_errs}", flush=True)

        # -----------------------------------------------------------------
        # 1. Part 73-A1: Pure-IS Domination D*(n, s0) & s0^{IS}(n)
        # -----------------------------------------------------------------
        wits = load_c7_witnesses()
        i5_pts = [(t, (2 * t) % 5) for t in range(5)]
        i5_sq_pts = [(a[0], a[1], b[0], b[1]) for a in i5_pts for b in i5_pts]

        def run_dom(q: int, n: int, s0: float, seed_pts: list[tuple[int, ...]] | None, n_thr: int, steps: int):
            N = q ** n
            seed_u8 = np.zeros(N, dtype=np.uint8)
            has = 0
            if seed_pts is not None:
                for idx in coords_to_idx(seed_pts, q): seed_u8[idx] = 1
                has = 1
            md = ctypes.c_double(0.0); nh = ctypes.c_int(0); mm = ctypes.c_int(0)
            best_j = np.zeros(N, dtype=np.uint8)
            lib.m73a_is_dom_batch(
                q, n, s0, n_thr, steps,
                seed_u8.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)), has,
                ctypes.byref(md), ctypes.byref(nh), ctypes.byref(mm),
                best_j.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
            )
            pts_out = [tuple(idx_to_coords(int(i), q, n)) for i in np.nonzero(best_j)[0]]
            return {"s0": s0, "D_star": float(md.value), "holes": int(nh.value), "frac_holes": float(nh.value) / N, "M": int(mm.value), "pts": pts_out}

        a1_cal = {
            "C5_2_u1": {k: v for k, v in run_dom(5, 2, U1_C5, i5_pts, 8, 2000).items() if k != "pts"},
            "C5_4_u1": {k: v for k, v in run_dom(5, 4, U1_C5, i5_sq_pts, 16, 4000).items() if k != "pts"},
        }
        print(f"[m73a A1 CAL] C5^2={a1_cal['C5_2_u1']} | C5^4={a1_cal['C5_4_u1']}", flush=True)

        a1_table = {}
        a1_saved_wits = {}
        s_dom_grid = [0.560, 0.580, 0.600, 0.618034, 0.650, 0.700, 0.800, 1.000]
        dom_seed_map = {2: wits["I10"], 3: wits["I33"], 4: wits["I108"], 5: wits["I367"]}
        for n in (2, 3, 4, 5):
            steps = 8000 if n <= 3 else (12000 if n == 4 else 6000)
            rows = []
            best_s0_is = None
            best_pts_at_580 = None
            for s0 in s_dom_grid:
                res = run_dom(7, n, s0, dom_seed_map[n], 32, steps)
                s_thr = eval_is_threshold(res["pts"], 7, n)
                if best_s0_is is None or s_thr < best_s0_is:
                    best_s0_is = s_thr
                    a1_saved_wits[f"C7_{n}_best_dom"] = {"q": 7, "n": n, "s0_from": s0, "s0_IS": s_thr, "M": res["M"], "pts": [list(p) for p in res["pts"]]}
                if abs(s0 - 0.580) < 1e-6:
                    best_pts_at_580 = res["pts"]
                    a1_saved_wits[f"C7_{n}_s0.580"] = {"q": 7, "n": n, "s0_from": s0, "D_star": res["D_star"], "holes": res["holes"], "M": res["M"], "pts": [list(p) for p in res["pts"]]}
                rec = {k: v for k, v in res.items() if k != "pts"}
                rec["s0_IS_of_best"] = s_thr
                rows.append(rec)
                print(f"[m73a A1 C7^{n}] s0={s0:.4f}: D*={rec['D_star']:.5f} holes={rec['holes']} ({rec['frac_holes']*100:.2f}%) M={rec['M']} s0_IS={s_thr:.5f}", flush=True)
            a1_table[f"n{n}"] = {"best_s0_IS": best_s0_is, "rows": rows, "opt_IS_s0_thr": eval_is_threshold(dom_seed_map[n], 7, n)}

        # -----------------------------------------------------------------
        # 2. Part 73-A2: Continuous Adversarial Min-bar_mu KKT Hunt
        # -----------------------------------------------------------------
        hp = build_hperp_c7()
        s87 = build_s87_c7()
        p1 = build_p1star_c7()

        def run_kkt_hunt(q: int, n: int, s0: float, seeds: list[tuple[str, np.ndarray]], iters_stg: int):
            N = q ** n
            ns = len(seeds)
            arr = np.ascontiguousarray(np.stack([s[1] for s in seeds], axis=0), dtype=np.float64)
            out_f = np.zeros(ns); out_bm = np.zeros(ns); out_rk = np.zeros(ns)
            out_rs = np.zeros(ns); out_sp = np.zeros(ns, dtype=np.int32); out_mc = np.zeros(ns)
            lib.m73a_kkt_hunt_batch(
                arr.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), ns, q, n, s0, iters_stg,
                out_f.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                out_bm.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                out_rk.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                out_rs.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                out_sp.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
                out_mc.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            )
            verified = []
            all_rows = []
            for i in range(ns):
                fv = float(out_f[i])
                rec = {
                    "seed": seeds[i][0],
                    "f": fv,
                    "rate": (fv ** (-1.0 / n)) if fv > 0.0 else 0.0,
                    "bar_mu": float(out_bm[i]),
                    "rel_kkt": float(out_rk[i]),
                    "rel_sp": float(out_rs[i]),
                    "supp": int(out_sp[i]),
                    "min_curv": float(out_mc[i]),
                    "is_kkt": bool(out_rk[i] <= 1e-6 and out_rs[i] <= 1e-6),
                    "is_local_min_2nd": bool(out_rk[i] <= 1e-6 and out_rs[i] <= 1e-6 and out_mc[i] >= -1e-9),
                }
                all_rows.append((i, rec))
                if rec["is_kkt"]:
                    verified.append((i, rec))
            best_i, best_r = (min(verified, key=lambda t: t[1]["bar_mu"]) if verified else min(all_rows, key=lambda t: t[1]["rel_kkt"]))
            best_rate_i, best_rate_r = (max(verified, key=lambda t: t[1]["rate"]) if verified else (best_i, best_r))
            return {
                "n_seeds": ns,
                "n_verified_kkt": len(verified),
                "n_local_min_2nd": sum(1 for _, r in verified if r["is_local_min_2nd"]),
                "min_bm_kkt": best_r,
                "max_rate_kkt": best_rate_r,
                "best_p": arr[best_i].copy(),
            }

        # Calibration on C_5^2, C_5^4
        i5_p = make_indicator(i5_pts, 5, 2)
        i5_sq_p = make_indicator(i5_sq_pts, 5, 4)
        a2_cal = {}
        a2_saved = {}
        for nm, q, n, base_p, s_list in [
            ("C5_2", 5, 2, i5_p, [U1_C5, 0.65]),
            ("C5_4", 5, 4, i5_sq_p, [U1_C5, 0.65]),
        ]:
            a2_cal[nm] = []
            for s0 in s_list:
                seeds = [("I5", base_p.copy())]
                for k in range(7):
                    rp = rng.exponential(1.0, size=q ** n); rp /= rp.sum()
                    seeds.append((f"rand_{k}", rp))
                res = run_kkt_hunt(q, n, s0, seeds, 120)
                bp = res.pop("best_p")
                a2_cal[nm].append({"s0": s0, **res})
                if s0 == 0.65:
                    a2_saved[f"{nm}_s0.65"] = {"q": q, "n": n, "s0": s0, "p": bp.tolist(), "rec": res["min_bm_kkt"]}
                print(f"[m73a A2 CAL] {nm} s0={s0:.4f}: ver={res['n_verified_kkt']}/{res['n_seeds']} min_bm={res['min_bm_kkt']['bar_mu']:.6f} rk={res['min_bm_kkt']['rel_kkt']:.2e}", flush=True)

        # Main C_7^{2..5} adversarial min-bar_mu KKT hunt
        s_kkt_grid = [0.560, 0.570, 0.580, 0.5924, 0.600, 0.618034, 0.650, 0.700]
        a2_table = {}
        for n in (2, 3, 4, 5):
            N = 7 ** n
            iters_stg = 220 if n <= 3 else (180 if n == 4 else 110)
            n_rand = 24 if n <= 4 else 16
            rows = []
            for s0 in s_kkt_grid:
                seeds = []
                p_in = make_indicator(dom_seed_map[n], 7, n)
                seeds.append(("In_exact", p_in))
                pj = 0.995 * p_in + 0.005 * (rng.random(N) / N); pj /= pj.sum()
                seeds.append(("In_jit", pj))
                # Best dominating IS from 73-A1
                dom_pts = [tuple(p) for p in a1_saved_wits[f"C7_{n}_best_dom"]["pts"]]
                p_dom = make_indicator(dom_pts, 7, n)
                seeds.append(("DomIS", p_dom))
                pdj = 0.99 * p_dom + 0.01 * (rng.random(N) / N); pdj /= pdj.sum()
                seeds.append(("DomIS_jit", pdj))
                if n == 3:
                    seeds.append(("Hperp", hp.copy()))
                    seeds.append(("S87", s87.copy()))
                elif n == 4:
                    seeds.append(("Hperp_x_p1", prod_vec(hp, p1)))
                    seeds.append(("S87_x_p1", prod_vec(s87, p1)))
                elif n == 5:
                    seeds.append(("W55555", make_indicator(wits["W55555"], 7, 5)))
                    seeds.append(("Hperp_x_p1sq", prod_vec(hp, prod_vec(p1, p1))))
                for ri in range(n_rand):
                    rp = rng.exponential(1.0, size=N)
                    if ri % 3 == 1: rp = rp ** 3
                    rp /= rp.sum()
                    seeds.append((f"rand_{ri}", rp))
                res = run_kkt_hunt(7, n, s0, seeds, iters_stg)
                bp = res.pop("best_p")
                rows.append({"s0": s0, **res})
                mb = res["min_bm_kkt"]
                print(
                    f"[m73a A2 C7^{n}] s0={s0:.4f}: ver={res['n_verified_kkt']}/{res['n_seeds']} (loc2={res['n_local_min_2nd']}) "
                    f"min_bm={mb['bar_mu']:.5f} rate={mb['rate']:.5f} supp={mb['supp']} curv={mb['min_curv']:.2e} rk={mb['rel_kkt']:.2e} seed={mb['seed']}",
                    flush=True,
                )
                if n <= 4 and s0 in (0.580, 0.600, 0.650):
                    a2_saved[f"C7_{n}_s{s0:.3f}"] = {"q": 7, "n": n, "s0": s0, "p": bp.tolist(), "rec": mb}
                if n == 5 and s0 in (0.580, 0.600, 0.650):
                    nz = np.nonzero(bp > 1e-12)[0]
                    a2_saved[f"C7_5_s{s0:.3f}_sparse"] = {"q": 7, "n": n, "s0": s0, "nnz": int(len(nz)), "idx": nz.tolist(), "vals": bp[nz].tolist(), "rec": mb}
            a2_table[f"n{n}"] = rows

        elapsed = time.perf_counter() - t0
        out = {
            "meta": {"move": "73-A", "elapsed_s": elapsed, "ast_check": ast_info, "grad_fd_errs": fd_errs, "u1_c7": U1_C7, "vt_c7": VT_C7},
            "a1_cal": a1_cal,
            "a1_table": a1_table,
            "a1_saved_wits": a1_saved_wits,
            "a2_cal": a2_cal,
            "a2_table": a2_table,
            "a2_saved": a2_saved,
        }
        OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
        print(f"[m73a] DONE in {elapsed:.2f}s -> {OUT_PATH}", flush=True)
    finally:
        so_path.unlink(missing_ok=True)


if __name__ == "__main__":
    main()
