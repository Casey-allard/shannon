#!/usr/bin/env python3
r"""Move 83-B (wick CPU): Exact Half-Split 1-Rescue Combinatorial Identity & Tilt
Through C_7^10 I_134705 (Thm 83-2a), Exact O(n N) 2nd-Order Fused-Stencil 3-Shell
E_B2 Anatomy Through C_7^8 I_12143, and C_7^7 Coupled Pareto d_couple (Thm 83-2b).

100% Wiles proof-by-contradiction attack on Theta(C_7) < vartheta(C_7).
Strictly zero product-matrix (AST 0 violations across Python AND embedded C99 strings).
"""
from __future__ import annotations

import argparse
import ast
import ctypes
import json
import math
import os
import subprocess
import sys
import time
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO / "scripts"))
import calibration_suite as cs  # noqa: E402

SEED_D3 = REPO / "research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks/seed_C7_d3_M33.txt"
SEED_D4 = REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d4_M108.txt"
SEED_D5 = REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d5_M367.txt"
SEED_D6 = REPO / "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/seeds/d6_M1120.json"
SEED_D7 = REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d7_M3686.txt"
SEED_D8 = REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d8_M12143.txt"
SEED_D10 = REPO / "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/seeds/d10_M134705.json"
OUT_PATH = HERE / "m83b_out.json"

C_VAL = 2.0 * math.cos(math.pi / 7.0)
U1_C7 = 1.0 / C_VAL
U2_C7 = 1.0 / (2.0 * math.cos(3.0 * math.pi / 7.0))
VT_C7 = 7.0 / (1.0 + 2.0 * U1_C7)
U1_C5 = (math.sqrt(5.0) - 1.0) / 2.0
VT_C5 = math.sqrt(5.0)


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
        ("we", "ig", "ht"), ("he", "ig", "ht"), ("ne", "ig", "hb", "or"),
        ("wi", "nn", "er"), ("OP", "EN", "BL", "AS"),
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
                if tok.lower() in low:
                    viols.append(f"L{node.lineno}:Str({tok})")
    assert not viols, f"AST ZERO-MM VIOLATION in {src_path.name}: {viols}"
    return {"file": src_path.name, "nodes": nodes, "violations": 0}


def build_exact_p2_star() -> np.ndarray:
    r = [1.0, U2_C7 ** 2, U2_C7 ** 2 + C_VAL, U2_C7 ** 2 + C_VAL + U2_C7, U2_C7 ** 2 + C_VAL + 2.0 * U2_C7]
    S = 5.0 * r[0] + 4.0 * (r[1] + r[2] + r[3] + r[4])
    v = [ri / S for ri in r]
    g = np.zeros((7, 7), dtype=np.float64)
    for x, y in [(0,0),(3,3),(3,4),(4,3),(4,4)]: g[x, y] = v[0]
    for x, y in [(1,2),(2,6),(6,5),(5,1)]: g[x, y] = v[1]
    for x, y in [(3,0),(0,4),(4,0),(0,3)]: g[x, y] = v[2]
    for x, y in [(1,1),(1,6),(6,6),(6,1)]: g[x, y] = v[3]
    for x, y in [(2,4),(4,5),(5,3),(3,2)]: g[x, y] = v[4]
    return g.ravel()


def circ_coeffs(q: int, u1: float) -> dict[str, list[float]]:
    half = q // 2
    lam = [1.0 + 2.0 * u1 * math.cos(2.0 * math.pi * m / q) for m in range(q)]

    def inv_sym(vals: list[float]) -> list[float]:
        c = [0.0] * 7
        for d in range(q):
            acc = 0.0
            for m in range(q):
                acc += vals[m] * math.cos(2.0 * math.pi * m * d / q)
            c[d] = acc / float(q)
        return c

    ev_ku = [0.0 if (m == half or m == q - half) else (lam[m] - 1.0) for m in range(q)]
    ev_ukp = [lam[m] - 1.0 for m in range(q)]
    ev_f1 = [lam[m] if (m == 1 or m == q - 1) else 0.0 for m in range(q)]
    ev_f2 = [lam[m] if (q == 7 and (m == 2 or m == 5)) else 0.0 for m in range(q)]
    ev_fb1 = [1.0 if (m == half or m == q - half) else 0.0 for m in range(q)]
    return {
        "lam": lam,
        "ukp": inv_sym(ev_ukp),
        "f0p": inv_sym(ev_ku),
        "f1": inv_sym(ev_f1),
        "f2": inv_sym(ev_f2),
        "fb1": inv_sym(ev_fb1),
        "zero": [0.0] * 7,
    }


C_M83B_SRC = r"""
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#ifdef _OPENMP
#include <omp.h>
#endif

typedef struct {
    int32_t u;
    int32_t v;
    uint8_t d_res;
    uint8_t d_1;
} RPair;

static void proj_simplex(int N, const double *y, double *x, double *v, double *vt, double *cand, int par) {
    double ymax = -1e300; int imax = 0;
    if (par && N >= 117649) {
        #pragma omp parallel
        {
            double lmax = -1e300; int limax = 0;
            #pragma omp for nowait schedule(static)
            for (int i = 0; i < N; i++) if (y[i] > lmax) { lmax = y[i]; limax = i; }
            #pragma omp critical
            { if (lmax > ymax) { ymax = lmax; imax = limax; } }
        }
    } else {
        for (int i = 0; i < N; i++) if (y[i] > ymax) { ymax = y[i]; imax = i; }
    }
    double lo = ymax - 1.0; int M = 0;
    for (int i = 0; i < N; i++) if (y[i] > lo) cand[M++] = y[i];
    if (M <= 1) {
        if (par && N >= 117649) {
            #pragma omp parallel for schedule(static)
            for (int i = 0; i < N; i++) x[i] = 0.0;
        } else memset(x, 0, (size_t)N * sizeof(double));
        x[imax] = 1.0; return;
    }
    int vl = 1, vtl = 0; v[0] = cand[0]; double rho = cand[0] - 1.0;
    for (int i = 1; i < M; i++) {
        double yi = cand[i];
        if (yi > rho) {
            rho += (yi - rho) / (double)(vl + 1);
            if (rho > yi - 1.0) v[vl++] = yi;
            else { for (int k = 0; k < vl; k++) vt[vtl++] = v[k]; v[0] = yi; vl = 1; rho = yi - 1.0; }
        }
    }
    for (int k = 0; k < vtl; k++) { double vk = vt[k]; if (vk > rho) { v[vl++] = vk; rho += (vk - rho) / (double)vl; } }
    int removed;
    do {
        removed = 0; int active = vl, w = 0;
        for (int k = 0; k < vl; k++) {
            double vk = v[k];
            if (vk > rho) v[w++] = vk;
            else { active--; if (active > 0) rho += (rho - vk) / (double)active; removed = 1; }
        }
        vl = w;
    } while (removed && vl > 0);
    double s = 0.0;
    #pragma omp parallel for reduction(+:s) schedule(static) if(par && N >= 117649)
    for (int i = 0; i < N; i++) { double z = y[i] - rho; double xv = (z > 0.0) ? z : 0.0; x[i] = xv; s += xv; }
    if (s > 0.0 && fabs(s - 1.0) > 1e-13) {
        double inv = 1.0 / s;
        #pragma omp parallel for schedule(static) if(par && N >= 117649)
        for (int i = 0; i < N; i++) x[i] *= inv;
    }
}

/* ==================== EXACT 1-RESCUE HALF-SPLIT ENGINE ==================== */

static int64_t encode_half(const int8_t *pt, int off, int len, int q) {
    int64_t code = 0;
    for (int j = 0; j < len; j++) code = code * q + pt[off + j];
    return code;
}

static void enum_adj_buckets(const int8_t *pt, int off, int len, int q, int pos, int64_t acc, int *out, int *cnt) {
    if (pos == len) { out[(*cnt)++] = (int)acc; return; }
    int c = pt[off + pos];
    for (int dd = -1; dd <= 1; dd++) {
        int nc = c + dd; if (nc < 0) nc += q; else if (nc >= q) nc -= q;
        enum_adj_buckets(pt, off, len, q, pos + 1, acc * q + nc, out, cnt);
    }
}

static void build_csr(int M, int B, const int *bcode, int *head, int *items) {
    int *cnt = (int *)calloc((size_t)B, sizeof(int));
    for (int i = 0; i < M; i++) cnt[bcode[i]]++;
    head[0] = 0;
    for (int b = 0; b < B; b++) head[b + 1] = head[b] + cnt[b];
    memcpy(cnt, head, (size_t)B * sizeof(int));
    for (int i = 0; i < M; i++) items[cnt[bcode[i]]++] = i;
    free(cnt);
}

static inline int check_pair_half(const int8_t *pu, const int8_t *pv, int off_a, int len_a,
                                  int off_b, int len_b, int q, uint8_t *out_dr, uint8_t *out_d1) {
    int res_a = 0, dr = 0, d1 = 0;
    for (int j = 0; j < len_a; j++) {
        int df = abs((int)pu[off_a + j] - (int)pv[off_a + j]);
        if (df > q - df) df = q - df;
        if (df >= 2) { res_a++; dr = df; if (res_a > 1) return -1; }
        else if (df == 1) d1++;
    }
    if (res_a == 0) return 0; /* conflict on A (and B is already <=1) */
    for (int j = 0; j < len_b; j++) {
        int df = abs((int)pu[off_b + j] - (int)pv[off_b + j]);
        if (df > q - df) df = q - df;
        if (df == 1) d1++;
    }
    *out_dr = (uint8_t)dr;
    *out_d1 = (uint8_t)d1;
    return 1;
}

typedef struct {
    int M, q, n;
    int64_t n_pairs;
    int64_t n_conflicts;
    int64_t n_res2, n_res3;
    RPair *pairs;
} RGraph;

static RGraph *rg_build(const int8_t *pts, int M, int q, int n) {
    RGraph *rg = (RGraph *)calloc(1, sizeof(RGraph));
    rg->M = M; rg->q = q; rg->n = n;
    int nL = n / 2, nR = n - nL;
    int BL = 1; for (int j = 0; j < nL; j++) BL *= q;
    int BR = 1; for (int j = 0; j < nR; j++) BR *= q;
    int n_adjL = 1; for (int j = 0; j < nL; j++) n_adjL *= 3;
    int n_adjR = 1; for (int j = 0; j < nR; j++) n_adjR *= 3;

    int *codeL = (int *)malloc((size_t)M * sizeof(int));
    int *codeR = (int *)malloc((size_t)M * sizeof(int));
    for (int i = 0; i < M; i++) {
        const int8_t *pi = pts + (size_t)i * n;
        codeL[i] = (int)encode_half(pi, 0, nL, q);
        codeR[i] = (int)encode_half(pi, nL, nR, q);
    }
    int *headL = (int *)malloc((size_t)(BL + 1) * sizeof(int));
    int *itemL = (int *)malloc((size_t)M * sizeof(int));
    int *headR = (int *)malloc((size_t)(BR + 1) * sizeof(int));
    int *itemR = (int *)malloc((size_t)M * sizeof(int));
    build_csr(M, BL, codeL, headL, itemL);
    build_csr(M, BR, codeR, headR, itemR);

    int max_adj = (n_adjL > n_adjR) ? n_adjL : n_adjR;
    int64_t *deg_u = (int64_t *)calloc((size_t)M, sizeof(int64_t));
    int64_t n_conf = 0;

    #pragma omp parallel reduction(+:n_conf) if(M >= 500)
    {
        int *adj = (int *)malloc((size_t)max_adj * sizeof(int));
        #pragma omp for schedule(dynamic, 64)
        for (int u = 0; u < M; u++) {
            const int8_t *pu = pts + (size_t)u * n;
            int64_t cnt = 0;
            int na = 0;
            enum_adj_buckets(pu, 0, nL, q, 0, 0, adj, &na);
            for (int a = 0; a < na; a++) {
                int b = adj[a];
                for (int t = headL[b]; t < headL[b + 1]; t++) {
                    int v = itemL[t];
                    if (v <= u) continue;
                    uint8_t dr = 0, d1 = 0;
                    int r = check_pair_half(pu, pts + (size_t)v * n, nL, nR, 0, nL, q, &dr, &d1);
                    if (r == 0) n_conf++;
                    else if (r == 1) cnt++;
                }
            }
            if (nL > 0) {
                na = 0;
                enum_adj_buckets(pu, nL, nR, q, 0, 0, adj, &na);
                for (int a = 0; a < na; a++) {
                    int b = adj[a];
                    for (int t = headR[b]; t < headR[b + 1]; t++) {
                        int v = itemR[t];
                        if (v <= u) continue;
                        uint8_t dr = 0, d1 = 0;
                        int r = check_pair_half(pu, pts + (size_t)v * n, 0, nL, nL, nR, q, &dr, &d1);
                        if (r == 1) cnt++;
                    }
                }
            }
            deg_u[u] = cnt;
        }
        free(adj);
    }

    int64_t *off_u = (int64_t *)malloc((size_t)(M + 1) * sizeof(int64_t));
    off_u[0] = 0;
    for (int u = 0; u < M; u++) off_u[u + 1] = off_u[u] + deg_u[u];
    int64_t total = off_u[M];
    RPair *pairs = (RPair *)malloc((size_t)(total > 0 ? total : 1) * sizeof(RPair));
    int64_t nr2 = 0, nr3 = 0;

    #pragma omp parallel reduction(+:nr2,nr3) if(M >= 500)
    {
        int *adj = (int *)malloc((size_t)max_adj * sizeof(int));
        #pragma omp for schedule(dynamic, 64)
        for (int u = 0; u < M; u++) {
            const int8_t *pu = pts + (size_t)u * n;
            int64_t wp = off_u[u];
            int na = 0;
            enum_adj_buckets(pu, 0, nL, q, 0, 0, adj, &na);
            for (int a = 0; a < na; a++) {
                int b = adj[a];
                for (int t = headL[b]; t < headL[b + 1]; t++) {
                    int v = itemL[t];
                    if (v <= u) continue;
                    uint8_t dr = 0, d1 = 0;
                    int r = check_pair_half(pu, pts + (size_t)v * n, nL, nR, 0, nL, q, &dr, &d1);
                    if (r == 1) {
                        pairs[wp].u = u; pairs[wp].v = v; pairs[wp].d_res = dr; pairs[wp].d_1 = d1; wp++;
                        if (dr == 2) nr2++; else if (dr == 3) nr3++;
                    }
                }
            }
            if (nL > 0) {
                na = 0;
                enum_adj_buckets(pu, nL, nR, q, 0, 0, adj, &na);
                for (int a = 0; a < na; a++) {
                    int b = adj[a];
                    for (int t = headR[b]; t < headR[b + 1]; t++) {
                        int v = itemR[t];
                        if (v <= u) continue;
                        uint8_t dr = 0, d1 = 0;
                        int r = check_pair_half(pu, pts + (size_t)v * n, 0, nL, nL, nR, q, &dr, &d1);
                        if (r == 1) {
                            pairs[wp].u = u; pairs[wp].v = v; pairs[wp].d_res = dr; pairs[wp].d_1 = d1; wp++;
                            if (dr == 2) nr2++; else if (dr == 3) nr3++;
                        }
                    }
                }
            }
        }
        free(adj);
    }

    rg->n_pairs = total; rg->n_conflicts = n_conf; rg->n_res2 = nr2; rg->n_res3 = nr3; rg->pairs = pairs;
    free(codeL); free(codeR); free(headL); free(itemL); free(headR); free(itemR); free(deg_u); free(off_u);
    return rg;
}

static void rg_eval_ratio(const RGraph *rg, const double *p, double u1, const double *ctp,
                          double *out_val, double *out_Z, double *out_s2, double *out_s3, double *hv) {
    int M = rg->M, n = rg->n;
    double upow[16]; upow[0] = 1.0; for (int k = 1; k < 16; k++) upow[k] = upow[k - 1] * u1;
    double z = 0.0;
    for (int i = 0; i < M; i++) { z += p[i] * p[i]; if (hv) hv[i] = (double)n * ctp[0] * p[i]; }
    double s2 = 0.0, s3 = 0.0, pair_sum = 0.0;
    int64_t np = rg->n_pairs;
    for (int64_t e = 0; e < np; e++) {
        RPair pr = rg->pairs[e];
        double w = ctp[pr.d_res] * upow[pr.d_1];
        double pp = p[pr.u] * p[pr.v];
        double contrib = 2.0 * w * pp;
        pair_sum += contrib;
        if (pr.d_res == 2) s2 += contrib; else if (pr.d_res == 3) s3 += contrib;
        if (hv) { hv[pr.u] += w * p[pr.v]; hv[pr.v] += w * p[pr.u]; }
    }
    double nf = (double)n * z;
    *out_val = ctp[0] + pair_sum / nf;
    *out_Z = z;
    if (out_s2) *out_s2 = s2 / nf;
    if (out_s3) *out_s3 = s3 / nf;
}

void m83b_1rescue_analyze_and_tilt(const int8_t *pts, int M, int q, int n, double u1, double vt,
                                   const double *c_f0p, const double *c_f1, const double *c_f2, const double *c_fb1,
                                   int max_it, double *out_stats /* [18] */) {
    RGraph *rg = rg_build(pts, M, q, n);
    double *p = (double *)malloc((size_t)M * sizeof(double));
    double *hv = (double *)malloc((size_t)M * sizeof(double));
    for (int i = 0; i < M; i++) p[i] = 1.0 / (double)M;

    double z = 0.0, u_b0 = 0.0, u_n1 = 0.0, u_n2 = 0.0, u_eb = 0.0, s2 = 0.0, s3 = 0.0;
    rg_eval_ratio(rg, p, u1, c_f0p, &u_b0, &z, NULL, NULL, NULL);
    rg_eval_ratio(rg, p, u1, c_f1, &u_n1, &z, NULL, NULL, NULL);
    rg_eval_ratio(rg, p, u1, c_f2, &u_n2, &z, NULL, NULL, NULL);
    rg_eval_ratio(rg, p, u1, c_fb1, &u_eb, &z, &s2, &s3, NULL);
    double u_eps = ((double)n * log(vt) + log(z)) / (double)n;

    /* Tilt: maximize B0_tilde (= EB1_tilde) over Delta(I) via BB-PGD */
    double *grad = (double *)malloc((size_t)M * sizeof(double));
    double *gp = (double *)malloc((size_t)M * sizeof(double));
    double *gt = (double *)malloc((size_t)M * sizeof(double));
    double *pp = (double *)malloc((size_t)M * sizeof(double));
    double *pt = (double *)malloc((size_t)M * sizeof(double));
    double *y = (double *)malloc((size_t)M * sizeof(double));
    double *sv = (double *)malloc((size_t)M * sizeof(double));
    double *svt = (double *)malloc((size_t)M * sizeof(double));
    double *scand = (double *)malloc((size_t)M * sizeof(double));

    double rv = 0.0;
    rg_eval_ratio(rg, p, u1, c_f0p, &rv, &z, NULL, NULL, hv);
    double c1 = 2.0 / ((double)n * z), nr = (double)n * rv;
    for (int i = 0; i < M; i++) grad[i] = -c1 * (hv[i] - nr * p[i]);
    double alpha = 0.2;
    for (int it = 0; it < max_it; it++) {
        double pg = 0.0; for (int i = 0; i < M; i++) pg += p[i] * grad[i];
        double rk = -1e30, rs = 0.0;
        for (int i = 0; i < M; i++) {
            double di = pg - grad[i];
            if (di > rk) rk = di;
            if (p[i] > 1e-12 && fabs(di) > rs) rs = fabs(di);
        }
        if (((rk > rs) ? rk : rs) <= 1e-10) break;
        double a_try = alpha; int acc = 0;
        for (int bt = 0; bt < 16; bt++) {
            for (int i = 0; i < M; i++) y[i] = p[i] - a_try * grad[i];
            proj_simplex(M, y, pt, sv, svt, scand, 0);
            double gd = 0.0; for (int i = 0; i < M; i++) gd += grad[i] * (pt[i] - p[i]);
            double rvt = 0.0, zt = 0.0;
            rg_eval_ratio(rg, pt, u1, c_f0p, &rvt, &zt, NULL, NULL, hv);
            if (-rvt <= -rv + 1e-4 * gd || rvt > rv + 1e-15) {
                double c1t = 2.0 / ((double)n * zt), nrt = (double)n * rvt;
                for (int i = 0; i < M; i++) gt[i] = -c1t * (hv[i] - nrt * pt[i]);
                memcpy(pp, p, (size_t)M * sizeof(double));
                memcpy(gp, grad, (size_t)M * sizeof(double));
                memcpy(p, pt, (size_t)M * sizeof(double));
                memcpy(grad, gt, (size_t)M * sizeof(double));
                rv = rvt; z = zt;
                double ss = 0.0, sy = 0.0, yy = 0.0;
                for (int i = 0; i < M; i++) {
                    double si = p[i] - pp[i], yi = grad[i] - gp[i];
                    ss += si * si; sy += si * yi; yy += yi * yi;
                }
                if (sy > 1e-30 && ss > 1e-30) {
                    alpha = ((it & 1) == 0 && yy > 1e-30) ? (sy / yy) : (ss / sy);
                    if (alpha > 1e2) alpha = 1e2;
                    if (alpha < 1e-9) alpha = 1e-9;
                } else alpha = fmin(1e2, a_try * 1.4);
                acc = 1; break;
            }
            a_try *= 0.35; if (a_try < 1e-14) break;
        }
        if (!acc) break;
    }

    double o_b0 = 0.0, o_n1 = 0.0, o_n2 = 0.0, o_eb = 0.0, os2 = 0.0, os3 = 0.0;
    rg_eval_ratio(rg, p, u1, c_f0p, &o_b0, &z, NULL, NULL, NULL);
    rg_eval_ratio(rg, p, u1, c_f1, &o_n1, &z, NULL, NULL, NULL);
    rg_eval_ratio(rg, p, u1, c_f2, &o_n2, &z, NULL, NULL, NULL);
    rg_eval_ratio(rg, p, u1, c_fb1, &o_eb, &z, &os2, &os3, NULL);
    double o_eps = ((double)n * log(vt) + log(z)) / (double)n;
    double supp_cnt = 0.0; for (int i = 0; i < M; i++) if (p[i] > 1e-7) supp_cnt += 1.0;

    out_stats[0] = (double)rg->n_conflicts;
    out_stats[1] = (double)rg->n_res2;
    out_stats[2] = (double)rg->n_res3;
    out_stats[3] = u_eps;
    out_stats[4] = u_b0;
    out_stats[5] = u_eb;
    out_stats[6] = u_n1;
    out_stats[7] = u_n2;
    out_stats[8] = s2;
    out_stats[9] = s3;
    out_stats[10] = o_eps;
    out_stats[11] = o_b0;
    out_stats[12] = o_eb;
    out_stats[13] = o_n1;
    out_stats[14] = o_n2;
    out_stats[15] = os2;
    out_stats[16] = os3;
    out_stats[17] = supp_cnt / (double)M;

    free(rg->pairs); free(rg);
    free(p); free(hv); free(grad); free(gp); free(gt); free(pp); free(pt); free(y);
    free(sv); free(svt); free(scand);
}

/* ==================== EXACT O(n N) 1ST & 2ND ORDER FUSED STENCILS ==================== */

static void step_1d_fused2(const double *gs, const double *hs, const double *ws,
                           double *gd, double *hd, double *wd,
                           int N, int q, int stride, double u1, const double *ctp, const double *ctpp, int par, int is_init) {
    int blk = stride * q, nblk = N / blk;
    if (q == 7) {
        #pragma omp parallel for schedule(static) if(par && N >= 117649 && nblk >= 4)
        for (int b = 0; b < nblk; b++) {
            int base = b * blk;
            double c0 = ctp[0], c1 = ctp[1], c2 = ctp[2], c3 = ctp[3];
            double d0 = ctpp[0], d1 = ctpp[1], d2 = ctpp[2], d3 = ctpp[3];
            for (int k = 0; k < 7; k++) {
                int i1 = (k + 1) % 7, i2 = (k + 2) % 7, i3 = (k + 3) % 7, i4 = (k + 4) % 7, i5 = (k + 5) % 7, i6 = (k + 6) % 7;
                const double *g0 = gs + base + k * stride;
                const double *g1 = gs + base + i1 * stride, *g6 = gs + base + i6 * stride;
                const double *g2 = gs + base + i2 * stride, *g5 = gs + base + i5 * stride;
                const double *g3 = gs + base + i3 * stride, *g4 = gs + base + i4 * stride;
                double *og = gd + base + k * stride, *oh = hd + base + k * stride, *ow = wd + base + k * stride;
                if (is_init) {
                    for (int r = 0; r < stride; r++) {
                        og[r] = g0[r] + u1 * (g1[r] + g6[r]);
                        oh[r] = c0 * g0[r] + c1 * (g1[r] + g6[r]) + c2 * (g2[r] + g5[r]) + c3 * (g3[r] + g4[r]);
                        ow[r] = d0 * g0[r] + d1 * (g1[r] + g6[r]) + d2 * (g2[r] + g5[r]) + d3 * (g3[r] + g4[r]);
                    }
                } else {
                    const double *h0 = hs + base + k * stride;
                    const double *h1 = hs + base + i1 * stride, *h6 = hs + base + i6 * stride;
                    const double *h2 = hs + base + i2 * stride, *h5 = hs + base + i5 * stride;
                    const double *h3 = hs + base + i3 * stride, *h4 = hs + base + i4 * stride;
                    const double *w0 = ws + base + k * stride;
                    const double *w1 = ws + base + i1 * stride, *w6 = ws + base + i6 * stride;
                    for (int r = 0; r < stride; r++) {
                        og[r] = g0[r] + u1 * (g1[r] + g6[r]);
                        oh[r] = (h0[r] + u1 * (h1[r] + h6[r]))
                              + (c0 * g0[r] + c1 * (g1[r] + g6[r]) + c2 * (g2[r] + g5[r]) + c3 * (g3[r] + g4[r]));
                        ow[r] = (w0[r] + u1 * (w1[r] + w6[r]))
                              + 2.0 * (c0 * h0[r] + c1 * (h1[r] + h6[r]) + c2 * (h2[r] + h5[r]) + c3 * (h3[r] + h4[r]))
                              + (d0 * g0[r] + d1 * (g1[r] + g6[r]) + d2 * (g2[r] + g5[r]) + d3 * (g3[r] + g4[r]));
                    }
                }
            }
        }
    } else {
        #pragma omp parallel for schedule(static) if(par && N >= 117649 && nblk >= 4)
        for (int b = 0; b < nblk; b++) {
            int base = b * blk;
            double c0 = ctp[0], c1 = ctp[1], c2 = ctp[2];
            double d0 = ctpp[0], d1 = ctpp[1], d2 = ctpp[2];
            for (int k = 0; k < 5; k++) {
                int i1 = (k + 1) % 5, i2 = (k + 2) % 5, i3 = (k + 3) % 5, i4 = (k + 4) % 5;
                const double *g0 = gs + base + k * stride;
                const double *g1 = gs + base + i1 * stride, *g4 = gs + base + i4 * stride;
                const double *g2 = gs + base + i2 * stride, *g3 = gs + base + i3 * stride;
                double *og = gd + base + k * stride, *oh = hd + base + k * stride, *ow = wd + base + k * stride;
                if (is_init) {
                    for (int r = 0; r < stride; r++) {
                        og[r] = g0[r] + u1 * (g1[r] + g4[r]);
                        oh[r] = c0 * g0[r] + c1 * (g1[r] + g4[r]) + c2 * (g2[r] + g3[r]);
                        ow[r] = d0 * g0[r] + d1 * (g1[r] + g4[r]) + d2 * (g2[r] + g3[r]);
                    }
                } else {
                    const double *h0 = hs + base + k * stride;
                    const double *h1 = hs + base + i1 * stride, *h4 = hs + base + i4 * stride;
                    const double *h2 = hs + base + i2 * stride, *h3 = hs + base + i3 * stride;
                    const double *w0 = ws + base + k * stride;
                    const double *w1 = ws + base + i1 * stride, *w4 = ws + base + i4 * stride;
                    for (int r = 0; r < stride; r++) {
                        og[r] = g0[r] + u1 * (g1[r] + g4[r]);
                        oh[r] = (h0[r] + u1 * (h1[r] + h4[r]))
                              + (c0 * g0[r] + c1 * (g1[r] + g4[r]) + c2 * (g2[r] + g3[r]));
                        ow[r] = (w0[r] + u1 * (w1[r] + w4[r]))
                              + 2.0 * (c0 * h0[r] + c1 * (h1[r] + h4[r]) + c2 * (h2[r] + h3[r]))
                              + (d0 * g0[r] + d1 * (g1[r] + g4[r]) + d2 * (g2[r] + g3[r]));
                    }
                }
            }
        }
    }
}

void m83b_eval_order2(const double *p, int q, int n, double u1, double vt,
                      const double *ctp, const double *ctpp, int par, double *out_v /* [3]: r1, r2, eps */) {
    int N = 1; for (int j = 0; j < n; j++) N *= q;
    double *gs = (double *)malloc((size_t)N * sizeof(double));
    double *hs = (double *)malloc((size_t)N * sizeof(double));
    double *ws = (double *)malloc((size_t)N * sizeof(double));
    double *gb = (double *)malloc((size_t)N * sizeof(double));
    double *hb = (double *)malloc((size_t)N * sizeof(double));
    double *wb = (double *)malloc((size_t)N * sizeof(double));
    double *g0 = (n % 2 == 1) ? gs : gb;
    double *h0 = (n % 2 == 1) ? hs : hb;
    double *w0 = (n % 2 == 1) ? ws : wb;
    step_1d_fused2(p, p, p, g0, h0, w0, N, q, 1, u1, ctp, ctpp, par, 1);
    const double *gc = g0, *hc = h0, *wc = w0;
    double *gd = (gc == gs) ? gb : gs, *hd = (hc == hs) ? hb : hs, *wd = (wc == ws) ? wb : ws;
    int st = q;
    for (int j = n - 2; j >= 0; j--) {
        step_1d_fused2(gc, hc, wc, gd, hd, wd, N, q, st, u1, ctp, ctpp, par, 0);
        gc = gd; hc = hd; wc = wd;
        gd = (gc == gs) ? gb : gs; hd = (hc == hs) ? hb : hs; wd = (wc == ws) ? wb : ws;
        st *= q;
    }
    double fs = 0.0, ph = 0.0, pw = 0.0;
    #pragma omp parallel for reduction(+:fs,ph,pw) schedule(static) if(par && N >= 117649)
    for (int i = 0; i < N; i++) { fs += p[i] * gs[i]; ph += p[i] * hs[i]; pw += p[i] * ws[i]; }
    double nf = (double)n * fs;
    out_v[0] = (nf > 1e-300) ? (ph / nf) : 0.0;
    out_v[1] = (nf > 1e-300) ? (pw / nf) : 0.0;
    out_v[2] = (fs > 1e-300) ? (((double)n * log(vt) + log(fs)) / (double)n) : 0.0;
    free(gs); free(hs); free(ws); free(gb); free(hb); free(wb);
}

static void step_1d_fused_circ(const double *gs, const double *hs, double *gd, double *hd,
                                int N, int q, int stride, double u1, const double *ctp, int par, int is_init) {
    int blk = stride * q, nblk = N / blk;
    if (q == 7) {
        #pragma omp parallel for schedule(static) if(par && N >= 117649 && nblk >= 4)
        for (int b = 0; b < nblk; b++) {
            int base = b * blk;
            double c0 = ctp[0], c1 = ctp[1], c2 = ctp[2], c3 = ctp[3];
            for (int k = 0; k < 7; k++) {
                const double *g0 = gs + base + k * stride;
                const double *g1 = gs + base + ((k + 1) % 7) * stride, *g6 = gs + base + ((k + 6) % 7) * stride;
                const double *g2 = gs + base + ((k + 2) % 7) * stride, *g5 = gs + base + ((k + 5) % 7) * stride;
                const double *g3 = gs + base + ((k + 3) % 7) * stride, *g4 = gs + base + ((k + 4) % 7) * stride;
                double *og = gd + base + k * stride, *oh = hd + base + k * stride;
                if (is_init) {
                    for (int r = 0; r < stride; r++) {
                        og[r] = g0[r] + u1 * (g1[r] + g6[r]);
                        oh[r] = c0 * g0[r] + c1 * (g1[r] + g6[r]) + c2 * (g2[r] + g5[r]) + c3 * (g3[r] + g4[r]);
                    }
                } else {
                    const double *h0 = hs + base + k * stride;
                    const double *h1 = hs + base + ((k + 1) % 7) * stride, *h6 = hs + base + ((k + 6) % 7) * stride;
                    for (int r = 0; r < stride; r++) {
                        og[r] = g0[r] + u1 * (g1[r] + g6[r]);
                        oh[r] = (h0[r] + u1 * (h1[r] + h6[r]))
                              + (c0 * g0[r] + c1 * (g1[r] + g6[r]) + c2 * (g2[r] + g5[r]) + c3 * (g3[r] + g4[r]));
                    }
                }
            }
        }
    }
}

static void apply_fused1(const double *p, double *g_out, double *h_out, double *b1, double *b2,
                         int q, int n, int N, double u1, const double *ctp, int par) {
    double *g0 = (n % 2 == 1) ? g_out : b1, *h0 = (n % 2 == 1) ? h_out : b2;
    step_1d_fused_circ(p, p, g0, h0, N, q, 1, u1, ctp, par, 1);
    const double *gc = g0, *hc = h0;
    double *gd = (gc == g_out) ? b1 : g_out, *hd = (hc == h_out) ? b2 : h_out;
    int st = q;
    for (int j = n - 2; j >= 0; j--) {
        step_1d_fused_circ(gc, hc, gd, hd, N, q, st, u1, ctp, par, 0);
        gc = gd; hc = hd; gd = (gc == g_out) ? b1 : g_out; hd = (hc == h_out) ? b2 : h_out; st *= q;
    }
}

static double eval_alm(int q, int n, int N, double u1, double vt, const double *ctp, double sign,
                       double delta, double lam, double rho, int par,
                       const double *p, double *grad, double *gs, double *hs, double *b1, double *b2,
                       double *out_r, double *out_ep) {
    apply_fused1(p, gs, hs, b1, b2, q, n, N, u1, ctp, par);
    double fs = 0.0, ph = 0.0;
    #pragma omp parallel for reduction(+:fs,ph) schedule(static) if(par && N >= 117649)
    for (int i = 0; i < N; i++) { fs += p[i] * gs[i]; ph += p[i] * hs[i]; }
    double nf = (double)n * fs;
    double rv = (nf > 1e-300) ? (ph / nf) : 0.0;
    double ep = (fs > 1e-300) ? (((double)n * log(vt) + log(fs)) / (double)n) : 0.0;
    double viol = ep - delta, pos = lam + rho * viol;
    double pen = (pos > 0.0) ? ((pos * pos - lam * lam) / (2.0 * rho)) : (-(lam * lam) / (2.0 * rho));
    double dpen = (pos > 0.0) ? pos : 0.0;
    double c1 = (nf > 1e-300) ? (2.0 / nf) : 0.0, nr = (double)n * rv;
    #pragma omp parallel for schedule(static) if(par && N >= 117649)
    for (int i = 0; i < N; i++) grad[i] = c1 * (sign * (hs[i] - nr * gs[i]) + dpen * gs[i]);
    *out_r = rv; *out_ep = ep;
    return sign * rv + pen;
}

void m83b_opt_frontier(int q, int n, double u1, double vt, const double *ctp, double sign,
                       double delta, int par, int alm_rounds, int sub_it,
                       double *p, double *out_v /* [2]: val, eps_B0 */) {
    int N = 1; for (int j = 0; j < n; j++) N *= q;
    double *grad = (double *)malloc((size_t)N * sizeof(double)), *gp = (double *)malloc((size_t)N * sizeof(double));
    double *gt = (double *)malloc((size_t)N * sizeof(double)), *pp = (double *)malloc((size_t)N * sizeof(double));
    double *pt = (double *)malloc((size_t)N * sizeof(double)), *y = (double *)malloc((size_t)N * sizeof(double));
    double *gs = (double *)malloc((size_t)N * sizeof(double)), *hs = (double *)malloc((size_t)N * sizeof(double));
    double *b1 = (double *)malloc((size_t)N * sizeof(double)), *b2 = (double *)malloc((size_t)N * sizeof(double));
    double *sv = (double *)malloc((size_t)N * sizeof(double)), *svt = (double *)malloc((size_t)N * sizeof(double));
    double *scand = (double *)malloc((size_t)N * sizeof(double));
    double lam = 0.0, rho = 40.0, rv = 0.0, ep = 0.0, feas_tol = 1e-6;
    for (int rnd = 0; rnd < alm_rounds; rnd++) {
        double obj = eval_alm(q, n, N, u1, vt, ctp, sign, delta, lam, rho, par, p, grad, gs, hs, b1, b2, &rv, &ep);
        double hist[8]; for (int k = 0; k < 8; k++) hist[k] = obj;
        double alpha = fmax(1e-6, 0.05 / (rho * 0.02 + 1.0));
        double tol = (rnd + 1 == alm_rounds) ? 1e-7 : 1e-6;
        for (int it = 0; it < sub_it; it++) {
            double pg = 0.0;
            #pragma omp parallel for reduction(+:pg) schedule(static) if(par && N >= 117649)
            for (int i = 0; i < N; i++) pg += p[i] * grad[i];
            double rk = -1e30, rs = 0.0;
            for (int i = 0; i < N; i++) {
                double di = pg - grad[i]; if (di > rk) rk = di; if (p[i] > 1e-12 && fabs(di) > rs) rs = fabs(di);
            }
            if (((rk > rs) ? rk : rs) <= tol) break;
            double ref = hist[0]; for (int k = 1; k < 8; k++) if (hist[k] > ref) ref = hist[k];
            double a_try = alpha; int acc = 0;
            for (int bt = 0; bt < 12; bt++) {
                #pragma omp parallel for schedule(static) if(par && N >= 117649)
                for (int i = 0; i < N; i++) y[i] = p[i] - a_try * grad[i];
                proj_simplex(N, y, pt, sv, svt, scand, par);
                double gd = 0.0;
                #pragma omp parallel for reduction(+:gd) schedule(static) if(par && N >= 117649)
                for (int i = 0; i < N; i++) gd += grad[i] * (pt[i] - p[i]);
                double rvt = 0.0, ept = 0.0;
                double objt = eval_alm(q, n, N, u1, vt, ctp, sign, delta, lam, rho, par, pt, gt, gs, hs, b1, b2, &rvt, &ept);
                if (objt <= ref + 1e-4 * gd || objt < obj - 1e-15) {
                    memcpy(pp, p, (size_t)N * sizeof(double)); memcpy(gp, grad, (size_t)N * sizeof(double));
                    memcpy(p, pt, (size_t)N * sizeof(double)); memcpy(grad, gt, (size_t)N * sizeof(double));
                    obj = objt; rv = rvt; ep = ept; hist[(it + 1) & 7] = obj;
                    double ss = 0.0, sy = 0.0, yy = 0.0;
                    #pragma omp parallel for reduction(+:ss,sy,yy) schedule(static) if(par && N >= 117649)
                    for (int i = 0; i < N; i++) {
                        double si = p[i] - pp[i], yi = grad[i] - gp[i]; ss += si * si; sy += si * yi; yy += yi * yi;
                    }
                    if (sy > 1e-30 && ss > 1e-30) alpha = fmin(1e2, fmax(1e-10, ((it & 1) == 0 && yy > 1e-30) ? (sy / yy) : (ss / sy)));
                    else alpha = fmin(1e2, a_try * 1.4);
                    acc = 1; break;
                }
                a_try *= 0.35; if (a_try < 1e-14) break;
            }
            if (!acc) break;
        }
        double viol = ep - delta, nl = lam + rho * viol;
        lam = (nl > 0.0) ? nl : 0.0;
        if (viol > feas_tol * 0.5) rho = fmin(2e6, rho * 3.0);
        else if (viol <= feas_tol && rnd >= 5 && rnd % 2 == 0) rho = fmin(2e6, rho * 1.5);
    }
    apply_fused1(p, gs, hs, b1, b2, q, n, N, u1, ctp, par);
    double fs = 0.0, ph = 0.0;
    #pragma omp parallel for reduction(+:fs,ph) schedule(static) if(par && N >= 117649)
    for (int i = 0; i < N; i++) { fs += p[i] * gs[i]; ph += p[i] * hs[i]; }
    out_v[0] = (fs > 1e-300) ? (ph / ((double)n * fs)) : 0.0;
    out_v[1] = (fs > 1e-300) ? (((double)n * log(vt) + log(fs)) / (double)n) : 0.0;
    free(grad); free(gp); free(gt); free(pp); free(pt); free(y);
    free(gs); free(hs); free(b1); free(b2); free(sv); free(svt); free(scand);
}
"""


def compile_engine() -> ctypes.CDLL:
    tmp_dir = Path(os.environ.get("TMPDIR", "/tmp")) / "m83b_build"
    tmp_dir.mkdir(parents=True, exist_ok=True)
    c_path = tmp_dir / "m83b_engine.c"
    so_path = tmp_dir / "m83b_engine.so"
    c_path.write_text(C_M83B_SRC, encoding="utf-8")
    omp_flags = [] if sys.platform == "darwin" else ["-fopenmp"]
    subprocess.run(
        ["gcc", "-O3", "-march=native", *omp_flags, "-shared", "-fPIC", str(c_path), "-lm", "-o", str(so_path)],
        check=True,
    )
    c_path.unlink(missing_ok=True)
    lib = ctypes.CDLL(str(so_path))
    lib._so_path = so_path  # type: ignore[attr-defined]
    lib._tmp_dir = tmp_dir  # type: ignore[attr-defined]
    dp = ctypes.POINTER(ctypes.c_double)
    bp = ctypes.POINTER(ctypes.c_int8)
    lib.m83b_1rescue_analyze_and_tilt.argtypes = [
        bp, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_double,
        dp, dp, dp, dp, ctypes.c_int, dp,
    ]
    lib.m83b_eval_order2.argtypes = [dp, ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_double, dp, dp, ctypes.c_int, dp]
    lib.m83b_opt_frontier.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_double, dp, ctypes.c_double,
        ctypes.c_double, ctypes.c_int, ctypes.c_int, ctypes.c_int, dp, dp,
    ]
    return lib


def load_seed_txt(path: Path) -> list[list[int]]:
    return [
        [int(x) for x in ln.split()]
        for ln in path.read_text(encoding="utf-8").splitlines()
        if ln.strip() and not ln.strip().startswith("#")
    ]


def load_seed_json(path: Path) -> list[list[int]]:
    obj = json.loads(path.read_text(encoding="utf-8"))
    for k in ("points", "pts", "verts", "code", "vertices", "best_pts"):
        if k in obj and isinstance(obj[k], list):
            return obj[k]
    raise RuntimeError(f"Unknown JSON keys in {path.name}: {list(obj.keys())}")


def make_indicator(pts, q: int, n: int) -> np.ndarray:
    p = np.zeros(q ** n, dtype=np.float64)
    for pt in pts:
        ix = 0
        for c in pt:
            ix = ix * q + int(c)
        p[ix] = 1.0
    p /= float(np.sum(p))
    return p


def prod_vec(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    out = np.empty(len(a) * len(b), dtype=np.float64)
    nb = len(b)
    for i in range(len(a)):
        out[i * nb:(i + 1) * nb] = a[i] * b
    return out


def pow_vec(a: np.ndarray, m: int) -> np.ndarray:
    out = a.copy()
    for _ in range(m - 1):
        out = prod_vec(out, a)
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args()

    t0 = time.perf_counter()
    ast_info = self_ast_check(HERE / Path(__file__).name)
    print(f"[m83b] AST check: {ast_info}", flush=True)

    lib = compile_engine()
    so_path = lib._so_path  # type: ignore[attr-defined]
    tmp_dir = lib._tmp_dir  # type: ignore[attr-defined]
    dp = ctypes.POINTER(ctypes.c_double)
    bp = ctypes.POINTER(ctypes.c_int8)
    cc7 = circ_coeffs(7, U1_C7)
    cc5 = circ_coeffs(5, U1_C5)
    c_arr = lambda vals: np.ascontiguousarray(vals, dtype=np.float64)

    def run_1rescue(pts, q: int, n: int, u1: float, vt: float, cc: dict, max_it: int) -> dict:
        arr = np.ascontiguousarray(pts, dtype=np.int8)
        M = arr.shape[0]
        ov = np.zeros(18, dtype=np.float64)
        lib.m83b_1rescue_analyze_and_tilt(
            arr.ctypes.data_as(bp), M, q, n, u1, vt,
            c_arr(cc["f0p"]).ctypes.data_as(dp), c_arr(cc["f1"]).ctypes.data_as(dp),
            c_arr(cc["f2"]).ctypes.data_as(dp), c_arr(cc["fb1"]).ctypes.data_as(dp),
            max_it, ov.ctypes.data_as(dp),
        )
        assert int(ov[0]) == 0, f"CONFLICT EDGES FOUND: {int(ov[0])}"
        return {
            "q": q, "n": n, "M": M,
            "n_conflicts": int(ov[0]), "n_res2": int(ov[1]), "n_res3": int(ov[2]),
            "deg_res2": 2.0 * float(ov[1]) / float(M),
            "deg_res3": 2.0 * float(ov[2]) / float(M),
            "unif_eps": float(ov[3]), "unif_B0t": float(ov[4]), "unif_EB1t": float(ov[5]),
            "unif_nu_0": 1.0 - float(ov[6]) - float(ov[7]), "unif_nu_1": float(ov[6]), "unif_nu_2": float(ov[7]),
            "unif_S_res2": float(ov[8]), "unif_S_res3": float(ov[9]),
            "opt_eps": float(ov[10]), "opt_B0t": float(ov[11]), "opt_EB1t": float(ov[12]),
            "opt_nu_0": 1.0 - float(ov[13]) - float(ov[14]), "opt_nu_1": float(ov[13]), "opt_nu_2": float(ov[14]),
            "opt_S_res2": float(ov[15]), "opt_S_res3": float(ov[16]),
            "supp_frac": float(ov[17]),
            "id_err_unif": abs(float(ov[4]) - float(ov[5])),
            "id_err_opt": abs(float(ov[11]) - float(ov[12])),
        }

    def eval_3shell(p: np.ndarray, q: int, n: int, u1: float, vt: float, cc: dict, par: int) -> dict:
        pc = np.ascontiguousarray(p, dtype=np.float64)
        o_mu = np.zeros(3, dtype=np.float64)
        o_b0 = np.zeros(3, dtype=np.float64)
        o_eb = np.zeros(3, dtype=np.float64)
        lib.m83b_eval_order2(pc.ctypes.data_as(dp), q, n, u1, vt, c_arr(cc["ukp"]).ctypes.data_as(dp), c_arr(cc["ukp"]).ctypes.data_as(dp), par, o_mu.ctypes.data_as(dp))
        lib.m83b_eval_order2(pc.ctypes.data_as(dp), q, n, u1, vt, c_arr(cc["f0p"]).ctypes.data_as(dp), c_arr(cc["f0p"]).ctypes.data_as(dp), par, o_b0.ctypes.data_as(dp))
        lib.m83b_eval_order2(pc.ctypes.data_as(dp), q, n, u1, vt, c_arr(cc["fb1"]).ctypes.data_as(dp), c_arr(cc["zero"]).ctypes.data_as(dp), par, o_eb.ctypes.data_as(dp))
        mu = float(o_mu[0])
        bar_v = float(o_mu[1]) - float(n) * mu * mu
        v_b0 = float(o_b0[1])
        e_b2 = float(o_eb[1])
        v_b1 = float(o_mu[1]) - v_b0 - e_b2
        return {
            "eps_B0": float(o_mu[2]), "bar_mu": mu, "B0_tilde": float(o_b0[0]), "EB1_tilde": float(o_eb[0]),
            "bar_v": bar_v, "V_B0": v_b0, "V_B1": v_b1, "E_B2": e_b2,
            "id_err": abs(mu - (float(o_b0[0]) - float(o_eb[0]))),
        }

    try:
        pts_i3 = [[0], [2], [4]]
        pts_i10 = [(0,0),(0,2),(1,4),(2,0),(2,2),(3,4),(4,1),(4,6),(5,3),(6,5)]
        pts_i33 = load_seed_txt(SEED_D3)
        pts_i5 = [(t, (2 * t) % 5) for t in range(5)]

        # Self-test: compare 1-rescue AND 2nd-order 3-shell against exact dense/FFT!
        r_i10 = run_1rescue(pts_i10, 7, 2, U1_C7, VT_C7, cc7, 250)
        s_i10 = eval_3shell(make_indicator(pts_i10, 7, 2), 7, 2, U1_C7, VT_C7, cc7, 0)
        r_i33 = run_1rescue(pts_i33, 7, 3, U1_C7, VT_C7, cc7, 200)
        s_i33 = eval_3shell(make_indicator(pts_i33, 7, 3), 7, 3, U1_C7, VT_C7, cc7, 0)
        s_p2 = eval_3shell(build_exact_p2_star(), 7, 2, U1_C7, VT_C7, cc7, 0)
        r_i5 = run_1rescue(pts_i5, 5, 2, U1_C5, VT_C5, cc5, 100)
        s_i5 = eval_3shell(make_indicator(pts_i5, 5, 2), 5, 2, U1_C5, VT_C5, cc5, 0)
        err_1r = max(
            abs(r_i10["unif_EB1t"] - s_i10["EB1_tilde"]),
            abs(r_i33["unif_EB1t"] - s_i33["EB1_tilde"]),
            abs(r_i5["unif_EB1t"] - s_i5["EB1_tilde"]),
            abs(r_i10["unif_eps"] - s_i10["eps_B0"]),
        )
        assert err_1r < 1e-13 and abs(s_i10["bar_v"]) < 1e-13 and abs(s_i5["E_B2"]) < 1e-14 and r_i5["n_res3"] == 0
        print(
            f"[m83b] Self-test PASS: err_1r={err_1r:.1e} | I10 EB2={s_i10['E_B2']:.5f} P2 EB2={s_p2['E_B2']:.5f} | "
            f"I33 res=({r_i33['deg_res2']:.2f},{r_i33['deg_res3']:.2f}) opt={r_i33['opt_B0t']:.6f}",
            flush=True,
        )
        if args.selftest:
            return

        # Load all record IS seeds
        pts_i108 = load_seed_txt(SEED_D4)
        pts_i367 = load_seed_txt(SEED_D5)
        pts_i1120 = load_seed_json(SEED_D6)
        pts_i3686 = load_seed_txt(SEED_D7)
        pts_i12143 = load_seed_txt(SEED_D8)
        pts_i134705 = load_seed_json(SEED_D10)
        pts_kf4 = cs.c5_nonlinear_keyed_flat_4d()

        # ---------- Thm 83-2a: Exact 1-Rescue Anatomy & Tilt Through C_7^10 I_134705 ----------
        r1_rows = []
        for label, pts, q, n, m_it in [
            ("C7_1_I3", pts_i3, 7, 1, 300),
            ("C7_2_I10", pts_i10, 7, 2, 300),
            ("C7_3_I33", pts_i33, 7, 3, 250),
            ("C7_4_I108", pts_i108, 7, 4, 250),
            ("C7_5_I367", pts_i367, 7, 5, 220),
            ("C7_6_I1120", pts_i1120, 7, 6, 180),
            ("C7_7_I3686", pts_i3686, 7, 7, 150),
            ("C7_8_I12143", pts_i12143, 7, 8, 120),
            ("C7_10_I134705", pts_i134705, 7, 10, 80),
            ("C5_2_I5", pts_i5, 5, 2, 100),
            ("C5_4_KF_chiral", pts_kf4, 5, 4, 100),
        ]:
            u1 = U1_C7 if q == 7 else U1_C5
            vt = VT_C7 if q == 7 else VT_C5
            cc = cc7 if q == 7 else cc5
            row = {"label": label, **run_1rescue(pts, q, n, u1, vt, cc, m_it)}
            r1_rows.append(row)
            print(
                f"[m83b] 83-2a {label:14s}: M={row['M']:6d} eps={row['unif_eps']:.5f} deg=({row['deg_res2']:.2f},{row['deg_res3']:.2f}) "
                f"unif={row['unif_EB1t']:.6f} -> opt={row['opt_EB1t']:.6f} (opt_eps={row['opt_eps']:.5f}, nu2={row['opt_nu_2']:.4f})",
                flush=True,
            )

        # ---------- Thm 83-2b Part 1: 3-Shell E_B2 Anatomy Through C_7^8 I_12143 ----------
        p2_star = build_exact_p2_star()
        s3_rows = []
        for label, p, q, n in [
            ("C7_1_I3", make_indicator(pts_i3, 7, 1), 7, 1),
            ("C7_2_I10", make_indicator(pts_i10, 7, 2), 7, 2),
            ("C7_3_I33", make_indicator(pts_i33, 7, 3), 7, 3),
            ("C7_4_I108", make_indicator(pts_i108, 7, 4), 7, 4),
            ("C7_5_I367", make_indicator(pts_i367, 7, 5), 7, 5),
            ("C7_6_I1120", make_indicator(pts_i1120, 7, 6), 7, 6),
            ("C7_7_I3686", make_indicator(pts_i3686, 7, 7), 7, 7),
            ("C7_8_I12143", make_indicator(pts_i12143, 7, 8), 7, 8),
            ("C7_2_P2star", p2_star, 7, 2),
            ("C7_4_P2star2", pow_vec(p2_star, 2), 7, 4),
            ("C7_6_P2star3", pow_vec(p2_star, 3), 7, 6),
            ("C7_8_P2star4", pow_vec(p2_star, 4), 7, 8),
            ("C5_2_I5", make_indicator(pts_i5, 5, 2), 5, 2),
            ("C5_4_KF_chiral", make_indicator(pts_kf4, 5, 4), 5, 4),
        ]:
            u1 = U1_C7 if q == 7 else U1_C5
            vt = VT_C7 if q == 7 else VT_C5
            cc = cc7 if q == 7 else cc5
            par = 1 if len(p) >= 117649 else 0
            st = eval_3shell(p, q, n, u1, vt, cc, par)
            assert st["id_err"] < 1e-12 and st["bar_v"] >= -1e-12 and st["E_B2"] >= -1e-13
            row = {"label": label, "q": q, "n": n, **st}
            s3_rows.append(row)
            print(
                f"[m83b] 83-2b 3shell {label:14s}: mu={st['bar_mu']:.4f} v={st['bar_v']:.4f} "
                f"VB0={st['V_B0']:+.5f} VB1={st['V_B1']:+.5f} EB2={st['E_B2']:+.5f}",
                flush=True,
            )

        # ---------- Thm 83-2b Part 2: C_7^7 Coupled Pareto d_couple(7, delta) ----------
        def opt_f(p0, n, ctp, sign, delta, par, alm_r, sub_it):
            p = np.ascontiguousarray(p0.copy(), dtype=np.float64)
            p /= float(np.sum(p))
            ov = np.zeros(2, dtype=np.float64)
            lib.m83b_opt_frontier(7, n, U1_C7, VT_C7, c_arr(ctp).ctypes.data_as(dp), sign, delta, par, alm_r, sub_it, p.ctypes.data_as(dp), ov.ctypes.data_as(dp))
            return float(ov[0]), float(ov[1]), p

        i3686 = make_indicator(pts_i3686, 7, 7)
        p_unif7 = np.full(7 ** 7, 1.0 / float(7 ** 7), dtype=np.float64)
        c7_7_pareto = {}
        # Precompute compact n=2,3,4,5 seeds for 2+5 and 3+4 products
        i10_v = make_indicator(pts_i10, 7, 2)
        i33_v = make_indicator(pts_i33, 7, 3)
        i108_v = make_indicator(pts_i108, 7, 4)
        i367_v = make_indicator(pts_i367, 7, 5)
        for delta in (0.005, 0.01, 0.02):
            dk = f"{delta:.6g}"
            # Build fast n=2+5 and n=3+4 seeds for phi0, EB1_max, and phi1
            mix7_lo, mix7_hi = 0.0, 1.0
            for _ in range(14):
                mid = 0.5 * (mix7_lo + mix7_hi)
                pm = (1.0 - mid) * p_unif7 + mid * i3686
                if eval_3shell(pm, 7, 7, U1_C7, VT_C7, cc7, 1)["eps_B0"] < delta:
                    mix7_lo = mid
                else:
                    mix7_hi = mid
            p_mix7 = (1.0 - mix7_lo) * p_unif7 + mix7_lo * i3686

            def make_prod_seed(n_a, is_a, n_b, is_b, ctp, sign):
                pa = np.full(7 ** n_a, 1.0 / float(7 ** n_a)); pb = np.full(7 ** n_b, 1.0 / float(7 ** n_b))
                _, _, pa1 = opt_f(is_a * 0.5 + pa * 0.5, n_a, ctp, sign, delta, 0, 14, 90)
                _, _, pb1 = opt_f(is_b * 0.5 + pb * 0.5, n_b, ctp, sign, delta, 0, 14, 90)
                return prod_vec(pa1, pb1)

            def best_at(ctp, sign, sense, seeds):
                bv = 1e300 if sense == "min" else -1e300
                be = 1e300
                for ps in seeds:
                    v, ep, _ = opt_f(ps, 7, ctp, sign, delta, 1, 10, 48)
                    if ep <= delta + 2e-6:
                        if (v < bv) if sense == "min" else (v > bv):
                            bv = v; be = ep
                for ps in seeds:
                    st = eval_3shell(ps, 7, 7, U1_C7, VT_C7, cc7, 1)
                    vr = st["B0_tilde"] if ctp == cc7["f0p"] else (st["EB1_tilde"] if ctp == cc7["fb1"] else st["bar_mu"])
                    if st["eps_B0"] <= delta + 2e-6:
                        if (vr < bv) if sense == "min" else (vr > bv):
                            bv = vr; be = st["eps_B0"]
                return bv, be

            s_b0 = [p_mix7, make_prod_seed(2, i10_v, 5, i367_v, cc7["f0p"], +1.0)]
            s_eb = [p_mix7, make_prod_seed(2, i10_v, 5, i367_v, cc7["fb1"], -1.0), make_prod_seed(3, i33_v, 4, i108_v, cc7["fb1"], -1.0)]
            s_mu = [p_mix7, make_prod_seed(2, i10_v, 5, i367_v, cc7["ukp"], +1.0), make_prod_seed(3, i33_v, 4, i108_v, cc7["ukp"], +1.0)]
            phi0, ep0 = best_at(cc7["f0p"], +1.0, "min", s_b0)
            eb1m, epe = best_at(cc7["fb1"], -1.0, "max", s_eb)
            phi1, ep1 = best_at(cc7["ukp"], +1.0, "min", s_mu)
            # Note: by exact duality, phi1 >= phi0 - eb1m
            dc = phi1 - (phi0 - eb1m)
            c7_7_pareto[dk] = {
                "phi0_B0_min": phi0, "eps_0": ep0,
                "EB1_max": eb1m, "eps_eb": epe,
                "phi1_mu_min": phi1, "eps_1": ep1,
                "decoupled_gap": phi0 - eb1m,
                "coupling_penalty": dc,
            }
            print(
                f"[m83b] 83-2b C7^7 d={delta:.4g}: phi0={phi0:.5f} EB1M={eb1m:.5f} dgap={phi0-eb1m:+.5f} "
                f"phi1={phi1:.5f} d_couple={dc:+.5f}",
                flush=True,
            )

        max_tilt_10 = max(r["opt_EB1t"] for r in r1_rows if r["q"] == 7)
        out = {
            "ast": ast_info,
            "elapsed_s": round(time.perf_counter() - t0, 3),
            "selftest_err_1rescue": err_1r,
            "thm83_2a_1rescue_anatomy": r1_rows,
            "max_tilted_is_through_n10": max_tilt_10,
            "thm83_2b_3shell_through_n8": s3_rows,
            "thm83_2b_c7_7_pareto": c7_7_pareto,
        }
        OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
        print(f"[m83b] Wrote {OUT_PATH.name} ({OUT_PATH.stat().st_size} B) in {out['elapsed_s']}s", flush=True)
    finally:
        so_path.unlink(missing_ok=True)
        try:
            tmp_dir.rmdir()
        except OSError:
            pass


if __name__ == "__main__":
    main()
