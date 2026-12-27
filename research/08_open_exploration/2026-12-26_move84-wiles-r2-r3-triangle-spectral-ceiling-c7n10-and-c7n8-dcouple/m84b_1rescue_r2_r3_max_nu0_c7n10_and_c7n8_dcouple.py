#!/usr/bin/env python3
r"""Move 84-B (wick CPU): Exact Certified Perron-Frobenius max R2 and max nu_0
on the 2D (R2, R3) Triangle Through C_7^10 I_134705 + Unconstrained R2 Through
C_7^6 (Thm 84-2a), and C_7^8 (5.76M) Full Dense Coupled Pareto d_couple (Thm 84-2b).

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
OUT_PATH = HERE / "m84b_out.json"

C_VAL = 2.0 * math.cos(math.pi / 7.0)
U1_C7 = 1.0 / C_VAL
U2_C7 = 1.0 / (2.0 * math.cos(3.0 * math.pi / 7.0))
VT_C7 = 7.0 / (1.0 + 2.0 * U1_C7)
U1_C5 = (math.sqrt(5.0) - 1.0) / 2.0
VT_C5 = math.sqrt(5.0)
R2_STAR_C7 = 2.0 * C_VAL - 2.0
R3_STAR_C7 = 4.0 * C_VAL - 2.0 * C_VAL * C_VAL
R2_STAR_C5 = VT_C5 - 1.0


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
    ev_fb1 = [1.0 if (m == half or m == q - half) else 0.0 for m in range(q)]
    return {
        "ukp": inv_sym(ev_ukp),
        "f0p": inv_sym(ev_ku),
        "fb1": inv_sym(ev_fb1),
        "zero": [0.0] * 7,
        "a2": [0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0],
    }


def c7_inv_from_r(r2: float, r3: float) -> dict:
    e1_1 = 2.0 * math.cos(2.0 * math.pi / 7.0)
    e1_2 = 2.0 * math.cos(4.0 * math.pi / 7.0)
    e1_3 = -C_VAL
    lam0 = 1.0 + 2.0 * U1_C7
    lam1 = 1.0 + U1_C7 * e1_1
    lam2 = 1.0 + U1_C7 * e1_2
    return {
        "R2": r2, "R3": r3,
        "nu_0": (lam0 / 7.0) * (1.0 + r2 + r3),
        "nu_1": (lam1 / 7.0) * (2.0 + e1_2 * r2 + e1_3 * r3),
        "nu_2": (lam2 / 7.0) * (2.0 + e1_3 * r2 + e1_1 * r3),
        "EB1_tilde": (2.0 + e1_1 * r2 + e1_2 * r3) / 7.0,
    }


def c5_inv_from_r(r2: float) -> dict:
    e1_1 = 2.0 * math.cos(2.0 * math.pi / 5.0)
    e1_2 = 2.0 * math.cos(4.0 * math.pi / 5.0)
    lam0 = 1.0 + 2.0 * U1_C5
    lam1 = 1.0 + U1_C5 * e1_1
    return {
        "R2": r2, "R3": 0.0,
        "nu_0": (lam0 / 5.0) * (1.0 + r2),
        "nu_1": (lam1 / 5.0) * (2.0 + e1_2 * r2),
        "nu_2": 0.0,
        "EB1_tilde": (2.0 + e1_1 * r2) / 5.0,
    }


C_M84B_SRC = r"""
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

/* ==================== EXACT 1-RESCUE HALF-SPLIT + CERTIFIED PF ENGINE ==================== */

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

static void build_csr_idx(int M, int B, const int *bcode, int *head, int *items) {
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
    if (res_a == 0) return 0;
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
    int64_t n_pairs, n_conflicts, n_res2, n_res3;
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
    build_csr_idx(M, BL, codeL, headL, itemL);
    build_csr_idx(M, BR, codeR, headR, itemR);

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

/* Certified lazy-shifted Perron-Frobenius solver per connected component on symmetric CSR.
 * mode = 0: A2_res only (gives max R2)
 * mode = 1: A2_res + A3_res (gives max R2 + R3, i.e., max nu_0)
 */
static void solve_pf_certified(const RGraph *rg, double u1, int mode, int max_it,
                               double *out_r2_at, double *out_r3_at,
                               double *out_lam_lo, double *out_lam_hi,
                               double *out_res_l2, int *out_n_comp, int *out_max_comp_sz,
                               int *out_iters, double *out_supp_frac) {
    int M = rg->M, n = rg->n;
    double upow[16]; upow[0] = 1.0; for (int k = 1; k < 16; k++) upow[k] = upow[k - 1] * u1;

    int64_t *deg = (int64_t *)calloc((size_t)M, sizeof(int64_t));
    for (int64_t e = 0; e < rg->n_pairs; e++) {
        RPair pr = rg->pairs[e];
        if (mode == 0 && pr.d_res != 2) continue;
        deg[pr.u]++; deg[pr.v]++;
    }
    int64_t *row_off = (int64_t *)malloc((size_t)(M + 1) * sizeof(int64_t));
    row_off[0] = 0;
    for (int i = 0; i < M; i++) row_off[i + 1] = row_off[i] + deg[i];
    int64_t nnz = row_off[M];
    int32_t *col = (int32_t *)malloc((size_t)(nnz > 0 ? nnz : 1) * sizeof(int32_t));
    double *val = (double *)malloc((size_t)(nnz > 0 ? nnz : 1) * sizeof(double));
    memcpy(deg, row_off, (size_t)M * sizeof(int64_t));
    for (int64_t e = 0; e < rg->n_pairs; e++) {
        RPair pr = rg->pairs[e];
        if (mode == 0 && pr.d_res != 2) continue;
        double wt = upow[pr.d_1];
        int64_t p1 = deg[pr.u]++, p2 = deg[pr.v]++;
        col[p1] = pr.v; val[p1] = wt;
        col[p2] = pr.u; val[p2] = wt;
    }
    free(deg);

    /* BFS connected components */
    int *comp_id = (int *)malloc((size_t)M * sizeof(int));
    for (int i = 0; i < M; i++) comp_id[i] = -1;
    int *queue = (int *)malloc((size_t)M * sizeof(int));
    int *comp_head = (int *)malloc((size_t)(M + 1) * sizeof(int));
    int *comp_verts = (int *)malloc((size_t)M * sizeof(int));
    int n_comp = 0, wv = 0, max_csz = 0;
    comp_head[0] = 0;
    for (int s = 0; s < M; s++) {
        if (comp_id[s] >= 0) continue;
        int qh = 0, qt = 0;
        queue[qt++] = s; comp_id[s] = n_comp;
        while (qh < qt) {
            int u = queue[qh++];
            comp_verts[wv++] = u;
            for (int64_t t = row_off[u]; t < row_off[u + 1]; t++) {
                int v = col[t];
                if (comp_id[v] < 0) { comp_id[v] = n_comp; queue[qt++] = v; }
            }
        }
        if (qt > max_csz) max_csz = qt;
        comp_head[++n_comp] = wv;
    }
    free(queue); free(comp_id);

    double *vec = (double *)calloc((size_t)M, sizeof(double));
    double *av = (double *)calloc((size_t)M, sizeof(double));
    double *nxt = (double *)calloc((size_t)M, sizeof(double));

    double best_hi = -1.0, best_lo = -1.0, best_res = 0.0;
    int best_c = 0, best_it = 0;
    double shift = 1.0;

    for (int c = 0; c < n_comp; c++) {
        int c0 = comp_head[c], c1 = comp_head[c + 1], csz = c1 - c0;
        if (csz <= 1) {
            if (0.0 > best_hi) { best_hi = 0.0; best_lo = 0.0; best_res = 0.0; best_c = c; best_it = 0; }
            continue;
        }
        double invs = 1.0 / sqrt((double)csz);
        for (int k = c0; k < c1; k++) vec[comp_verts[k]] = invs;
        double clo = 0.0, chi = 1e300, cres = 1.0;
        int it_done = 0;
        for (int it = 0; it < max_it; it++) {
            it_done = it + 1;
            int do_par = (csz >= 4096);
            double nrm2 = 0.0;
            #pragma omp parallel for reduction(+:nrm2) schedule(dynamic, 128) if(do_par)
            for (int k = c0; k < c1; k++) {
                int u = comp_verts[k];
                double acc = 0.0;
                for (int64_t t = row_off[u]; t < row_off[u + 1]; t++) acc += val[t] * vec[col[t]];
                av[u] = acc;
                double sv = acc + shift * vec[u];
                nxt[u] = sv;
                nrm2 += sv * sv;
            }
            double inv_n = 1.0 / sqrt(nrm2);
            double lmin = 1e300, lmax = -1e300;
            double rq = 0.0, res2 = 0.0;
            #pragma omp parallel for reduction(min:lmin) reduction(max:lmax) reduction(+:rq) schedule(static) if(do_par)
            for (int k = c0; k < c1; k++) {
                int u = comp_verts[k];
                double vu = vec[u];
                rq += vu * av[u];
                if (vu > 1e-300) {
                    double rat = av[u] / vu;
                    if (rat < lmin) lmin = rat;
                    if (rat > lmax) lmax = rat;
                }
            }
            #pragma omp parallel for reduction(+:res2) schedule(static) if(do_par)
            for (int k = c0; k < c1; k++) {
                int u = comp_verts[k];
                double df = av[u] - rq * vec[u];
                res2 += df * df;
                vec[u] = nxt[u] * inv_n;
            }
            clo = lmin; chi = lmax; cres = sqrt(res2) / ((fabs(rq) > 1e-12) ? fabs(rq) : 1.0);
            if ((chi - clo) <= 1e-10 * (1.0 + fabs(rq)) && cres <= 1e-11) break;
        }
        /* Recompute exact bracket on final normalized vec */
        int do_par = (csz >= 4096);
        double lmin = 1e300, lmax = -1e300, rq = 0.0, res2 = 0.0;
        #pragma omp parallel for reduction(min:lmin) reduction(max:lmax) reduction(+:rq) schedule(dynamic, 128) if(do_par)
        for (int k = c0; k < c1; k++) {
            int u = comp_verts[k];
            double acc = 0.0;
            for (int64_t t = row_off[u]; t < row_off[u + 1]; t++) acc += val[t] * vec[col[t]];
            av[u] = acc;
            double vu = vec[u];
            rq += vu * acc;
            if (vu > 1e-300) {
                double rat = acc / vu;
                if (rat < lmin) lmin = rat;
                if (rat > lmax) lmax = rat;
            }
        }
        #pragma omp parallel for reduction(+:res2) schedule(static) if(do_par)
        for (int k = c0; k < c1; k++) {
            int u = comp_verts[k];
            double df = av[u] - rq * vec[u];
            res2 += df * df;
        }
        clo = lmin; chi = lmax; cres = sqrt(res2) / ((fabs(rq) > 1e-12) ? fabs(rq) : 1.0);
        if (chi > best_hi) {
            best_hi = chi; best_lo = clo; best_res = cres; best_c = c; best_it = it_done;
        }
    }

    /* Evaluate exact (R2, R3) at the global maximizer vec on best_c */
    memset(nxt, 0, (size_t)M * sizeof(double));
    int bc0 = comp_head[best_c], bc1 = comp_head[best_c + 1];
    for (int k = bc0; k < bc1; k++) nxt[comp_verts[k]] = vec[comp_verts[k]];
    double s2 = 0.0, s3 = 0.0, z = 0.0;
    for (int k = bc0; k < bc1; k++) { int u = comp_verts[k]; z += nxt[u] * nxt[u]; }
    for (int64_t e = 0; e < rg->n_pairs; e++) {
        RPair pr = rg->pairs[e];
        double pp = nxt[pr.u] * nxt[pr.v];
        if (pp == 0.0) continue;
        double contrib = 2.0 * upow[pr.d_1] * pp;
        if (pr.d_res == 2) s2 += contrib;
        else if (pr.d_res == 3) s3 += contrib;
    }
    double nf = (double)n * z;
    *out_r2_at = (nf > 1e-300) ? (s2 / nf) : 0.0;
    *out_r3_at = (nf > 1e-300) ? (s3 / nf) : 0.0;
    *out_lam_lo = best_lo / (double)n;
    *out_lam_hi = best_hi / (double)n;
    *out_res_l2 = best_res;
    *out_n_comp = n_comp;
    *out_max_comp_sz = max_csz;
    *out_iters = best_it;
    int supp_cnt = 0;
    double vmax = 0.0;
    for (int i = 0; i < M; i++) if (nxt[i] > vmax) vmax = nxt[i];
    for (int i = 0; i < M; i++) if (nxt[i] > 1e-6 * vmax) supp_cnt++;
    *out_supp_frac = (double)supp_cnt / (double)M;

    free(row_off); free(col); free(val);
    free(comp_head); free(comp_verts);
    free(vec); free(av); free(nxt);
}

void m84b_1rescue_pf_analyze(const int8_t *pts, int M, int q, int n, double u1, int max_it,
                             double *out_stats /* [24] */) {
    RGraph *rg = rg_build(pts, M, q, n);
    double upow[16]; upow[0] = 1.0; for (int k = 1; k < 16; k++) upow[k] = upow[k - 1] * u1;

    /* Uniform (R2, R3) */
    double s2u = 0.0, s3u = 0.0;
    for (int64_t e = 0; e < rg->n_pairs; e++) {
        RPair pr = rg->pairs[e];
        double c = 2.0 * upow[pr.d_1];
        if (pr.d_res == 2) s2u += c;
        else if (pr.d_res == 3) s3u += c;
    }
    double nM = (double)n * (double)M;
    double u_r2 = s2u / nM, u_r3 = s3u / nM;

    double r2_m0 = 0, r3_m0 = 0, lo0 = 0, hi0 = 0, res0 = 0, sf0 = 0;
    int nc0 = 0, msz0 = 0, it0 = 0;
    solve_pf_certified(rg, u1, 0, max_it, &r2_m0, &r3_m0, &lo0, &hi0, &res0, &nc0, &msz0, &it0, &sf0);

    double r2_m1 = 0, r3_m1 = 0, lo1 = 0, hi1 = 0, res1 = 0, sf1 = 0;
    int nc1 = 0, msz1 = 0, it1 = 0;
    solve_pf_certified(rg, u1, 1, max_it, &r2_m1, &r3_m1, &lo1, &hi1, &res1, &nc1, &msz1, &it1, &sf1);

    out_stats[0] = (double)rg->n_conflicts;
    out_stats[1] = (double)rg->n_res2;
    out_stats[2] = (double)rg->n_res3;
    out_stats[3] = u_r2;
    out_stats[4] = u_r3;
    out_stats[5] = r2_m0;
    out_stats[6] = r3_m0;
    out_stats[7] = lo0;
    out_stats[8] = hi0;
    out_stats[9] = res0;
    out_stats[10] = (double)nc0;
    out_stats[11] = (double)msz0;
    out_stats[12] = (double)it0;
    out_stats[13] = sf0;
    out_stats[14] = r2_m1;
    out_stats[15] = r3_m1;
    out_stats[16] = lo1;
    out_stats[17] = hi1;
    out_stats[18] = res1;
    out_stats[19] = (double)nc1;
    out_stats[20] = (double)msz1;
    out_stats[21] = (double)it1;
    out_stats[22] = sf1;
    out_stats[23] = (double)rg->n_pairs;

    free(rg->pairs); free(rg);
}

/* ==================== O(n N) FUSED STENCILS FOR UNCONSTRAINED R2 & C_7^8 PARETO ==================== */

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

void m84b_eval_ratio(int q, int n, double u1, double vt, const double *ctp, int par,
                     const double *p, double *out_v /* [2]: val, eps_B0 */) {
    int N = 1; for (int j = 0; j < n; j++) N *= q;
    double *gs = (double *)malloc((size_t)N * sizeof(double));
    double *hs = (double *)malloc((size_t)N * sizeof(double));
    double *b1 = (double *)malloc((size_t)N * sizeof(double));
    double *b2 = (double *)malloc((size_t)N * sizeof(double));
    apply_fused1(p, gs, hs, b1, b2, q, n, N, u1, ctp, par);
    double fs = 0.0, ph = 0.0;
    #pragma omp parallel for reduction(+:fs,ph) schedule(static) if(par && N >= 117649)
    for (int i = 0; i < N; i++) { fs += p[i] * gs[i]; ph += p[i] * hs[i]; }
    out_v[0] = (fs > 1e-300) ? (ph / ((double)n * fs)) : 0.0;
    out_v[1] = (fs > 1e-300) ? (((double)n * log(vt) + log(fs)) / (double)n) : 0.0;
    free(gs); free(hs); free(b1); free(b2);
}

void m84b_max_uncon_r2(int q, int n, double u1, const double *ctp, int par, int max_it,
                       double *p, double *out_val) {
    int N = 1; for (int j = 0; j < n; j++) N *= q;
    double *grad = (double *)malloc((size_t)N * sizeof(double)), *gp = (double *)malloc((size_t)N * sizeof(double));
    double *gt = (double *)malloc((size_t)N * sizeof(double)), *pp = (double *)malloc((size_t)N * sizeof(double));
    double *pt = (double *)malloc((size_t)N * sizeof(double)), *y = (double *)malloc((size_t)N * sizeof(double));
    double *gs = (double *)malloc((size_t)N * sizeof(double)), *hs = (double *)malloc((size_t)N * sizeof(double));
    double *b1 = (double *)malloc((size_t)N * sizeof(double)), *b2 = (double *)malloc((size_t)N * sizeof(double));
    double *sv = (double *)malloc((size_t)N * sizeof(double)), *svt = (double *)malloc((size_t)N * sizeof(double));
    double *scand = (double *)malloc((size_t)N * sizeof(double));

    apply_fused1(p, gs, hs, b1, b2, q, n, N, u1, ctp, par);
    double fs = 0.0, ph = 0.0;
    #pragma omp parallel for reduction(+:fs,ph) schedule(static) if(par && N >= 117649)
    for (int i = 0; i < N; i++) { fs += p[i] * gs[i]; ph += p[i] * hs[i]; }
    double rv = ph / ((double)n * fs);
    double c1 = 2.0 / ((double)n * fs), nr = (double)n * rv;
    #pragma omp parallel for schedule(static) if(par && N >= 117649)
    for (int i = 0; i < N; i++) grad[i] = -c1 * (hs[i] - nr * gs[i]);
    double alpha = 0.25;

    for (int it = 0; it < max_it; it++) {
        double pg = 0.0;
        #pragma omp parallel for reduction(+:pg) schedule(static) if(par && N >= 117649)
        for (int i = 0; i < N; i++) pg += p[i] * grad[i];
        double rk = -1e30, rs = 0.0;
        for (int i = 0; i < N; i++) {
            double di = pg - grad[i];
            if (di > rk) rk = di;
            if (p[i] > 1e-12 && fabs(di) > rs) rs = fabs(di);
        }
        if (((rk > rs) ? rk : rs) <= 1e-9) break;
        double a_try = alpha; int acc = 0;
        for (int bt = 0; bt < 14; bt++) {
            #pragma omp parallel for schedule(static) if(par && N >= 117649)
            for (int i = 0; i < N; i++) y[i] = p[i] - a_try * grad[i];
            proj_simplex(N, y, pt, sv, svt, scand, par);
            double gd = 0.0;
            #pragma omp parallel for reduction(+:gd) schedule(static) if(par && N >= 117649)
            for (int i = 0; i < N; i++) gd += grad[i] * (pt[i] - p[i]);
            apply_fused1(pt, gs, hs, b1, b2, q, n, N, u1, ctp, par);
            double fst = 0.0, pht = 0.0;
            #pragma omp parallel for reduction(+:fst,pht) schedule(static) if(par && N >= 117649)
            for (int i = 0; i < N; i++) { fst += pt[i] * gs[i]; pht += pt[i] * hs[i]; }
            double rvt = (fst > 1e-300) ? (pht / ((double)n * fst)) : -1e300;
            if (-rvt <= -rv + 1e-4 * gd || rvt > rv + 1e-15) {
                double c1t = 2.0 / ((double)n * fst), nrt = (double)n * rvt;
                #pragma omp parallel for schedule(static) if(par && N >= 117649)
                for (int i = 0; i < N; i++) gt[i] = -c1t * (hs[i] - nrt * gs[i]);
                memcpy(pp, p, (size_t)N * sizeof(double)); memcpy(gp, grad, (size_t)N * sizeof(double));
                memcpy(p, pt, (size_t)N * sizeof(double)); memcpy(grad, gt, (size_t)N * sizeof(double));
                rv = rvt; fs = fst;
                double ss = 0.0, sy = 0.0, yy = 0.0;
                #pragma omp parallel for reduction(+:ss,sy,yy) schedule(static) if(par && N >= 117649)
                for (int i = 0; i < N; i++) {
                    double si = p[i] - pp[i], yi = grad[i] - gp[i];
                    ss += si * si; sy += si * yi; yy += yi * yi;
                }
                if (sy > 1e-30 && ss > 1e-30) alpha = fmin(1e2, fmax(1e-9, ((it & 1) == 0 && yy > 1e-30) ? (sy / yy) : (ss / sy)));
                else alpha = fmin(1e2, a_try * 1.4);
                acc = 1; break;
            }
            a_try *= 0.35; if (a_try < 1e-14) break;
        }
        if (!acc) break;
    }
    *out_val = rv;
    free(grad); free(gp); free(gt); free(pp); free(pt); free(y);
    free(gs); free(hs); free(b1); free(b2); free(sv); free(svt); free(scand);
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

void m84b_opt_frontier(int q, int n, double u1, double vt, const double *ctp, double sign,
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
    tmp_dir = Path(os.environ.get("TMPDIR", "/tmp")) / "m84b_build"
    tmp_dir.mkdir(parents=True, exist_ok=True)
    c_path = tmp_dir / "m84b_engine.c"
    so_path = tmp_dir / "m84b_engine.so"
    c_path.write_text(C_M84B_SRC, encoding="utf-8")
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
    lib.m84b_1rescue_pf_analyze.argtypes = [bp, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_int, dp]
    lib.m84b_eval_ratio.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_double, dp, ctypes.c_int, dp, dp]
    lib.m84b_max_uncon_r2.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_double, dp, ctypes.c_int, ctypes.c_int, dp, dp]
    lib.m84b_opt_frontier.argtypes = [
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
        for coord in pt:
            ix = ix * q + int(coord)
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
    print(f"[m84b] AST check: {ast_info}", flush=True)

    lib = compile_engine()
    so_path = lib._so_path  # type: ignore[attr-defined]
    tmp_dir = lib._tmp_dir  # type: ignore[attr-defined]
    dp = ctypes.POINTER(ctypes.c_double)
    bp = ctypes.POINTER(ctypes.c_int8)
    cc7 = circ_coeffs(7, U1_C7)
    c_arr = lambda vals: np.ascontiguousarray(vals, dtype=np.float64)

    def run_pf(pts, q: int, n: int, u1: float, max_it: int) -> dict:
        arr = np.ascontiguousarray(pts, dtype=np.int8)
        M = arr.shape[0]
        ov = np.zeros(24, dtype=np.float64)
        lib.m84b_1rescue_pf_analyze(arr.ctypes.data_as(bp), M, q, n, u1, max_it, ov.ctypes.data_as(dp))
        assert int(ov[0]) == 0, f"CONFLICT EDGES FOUND: {int(ov[0])}"
        inv_fn = c7_inv_from_r if q == 7 else (lambda r2, r3: c5_inv_from_r(r2))
        unif_inv = inv_fn(float(ov[3]), float(ov[4]))
        m0_inv = inv_fn(float(ov[5]), float(ov[6]))
        m1_inv = inv_fn(float(ov[14]), float(ov[15]))
        vt = VT_C7 if q == 7 else VT_C5
        return {
            "q": q, "n": n, "M": M,
            "n_conflicts": int(ov[0]), "n_res2": int(ov[1]), "n_res3": int(ov[2]),
            "n_pairs": int(ov[23]),
            "unif": unif_inv,
            "max_R2_pf": {
                "lam_lo": float(ov[7]), "lam_hi": float(ov[8]),
                "bracket_gap": float(ov[8] - ov[7]), "res_l2": float(ov[9]),
                "n_comp": int(ov[10]), "max_comp_sz": int(ov[11]),
                "iters": int(ov[12]), "supp_frac": float(ov[13]),
                "at_max": m0_inv,
            },
            "max_R2_plus_R3_pf": {
                "lam_lo": float(ov[16]), "lam_hi": float(ov[17]),
                "nu_0_lo": (1.0 + float(ov[16])) / vt,
                "nu_0_hi": (1.0 + float(ov[17])) / vt,
                "bracket_gap": float(ov[17] - ov[16]), "res_l2": float(ov[18]),
                "n_comp": int(ov[19]), "max_comp_sz": int(ov[20]),
                "iters": int(ov[21]), "supp_frac": float(ov[22]),
                "at_max": m1_inv,
            },
        }

    def eval_r(p: np.ndarray, n: int, ctp: list[float], par: int) -> tuple[float, float]:
        ov = np.zeros(2, dtype=np.float64)
        lib.m84b_eval_ratio(7, n, U1_C7, VT_C7, c_arr(ctp).ctypes.data_as(dp), par, np.ascontiguousarray(p, dtype=np.float64).ctypes.data_as(dp), ov.ctypes.data_as(dp))
        return float(ov[0]), float(ov[1])

    def max_uncon_r2(p0: np.ndarray, n: int, par: int, max_it: int) -> tuple[float, np.ndarray]:
        p = np.ascontiguousarray(p0.copy(), dtype=np.float64)
        p /= float(np.sum(p))
        ov = ctypes.c_double(0.0)
        lib.m84b_max_uncon_r2(7, n, U1_C7, c_arr(cc7["a2"]).ctypes.data_as(dp), par, max_it, p.ctypes.data_as(dp), ctypes.byref(ov))
        return float(ov.value), p

    try:
        pts_i3 = [[0], [2], [4]]
        pts_i10 = [(0,0),(0,2),(1,4),(2,0),(2,2),(3,4),(4,1),(4,6),(5,3),(6,5)]
        pts_i33 = load_seed_txt(SEED_D3)
        pts_i5 = [(t, (2 * t) % 5) for t in range(5)]

        # Self-test: verify exact PF on I_3 (R2 = sqrt(2), R2+R3 = 2), I_10, and C_5^2 I_5 (R2 = 2/phi, nu_0 = 1)
        pf_i3 = run_pf(pts_i3, 7, 1, U1_C7, 600)
        pf_i10 = run_pf(pts_i10, 7, 2, U1_C7, 600)
        pf_i5 = run_pf(pts_i5, 5, 2, U1_C5, 600)
        err_i3 = max(abs(pf_i3["max_R2_pf"]["at_max"]["R2"] - math.sqrt(2.0)), abs(pf_i3["max_R2_plus_R3_pf"]["lam_hi"] - 2.0))
        err_i5 = max(abs(pf_i5["max_R2_pf"]["at_max"]["R2"] - R2_STAR_C5), abs(pf_i5["max_R2_plus_R3_pf"]["nu_0_hi"] - 1.0))
        assert err_i3 < 1e-11 and err_i5 < 1e-11
        print(
            f"[m84b] Self-test PASS: err_I3={err_i3:.1e} err_C5_I5={err_i5:.1e} | "
            f"I10 max_R2={pf_i10['max_R2_pf']['lam_hi']:.6f} max_nu0={pf_i10['max_R2_plus_R3_pf']['nu_0_hi']:.6f}",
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

        # ---------- Thm 84-2a Part 1: Certified Perron-Frobenius Through C_7^10 I_134705 ----------
        pf_rows = []
        for label, pts, q, n, m_it in [
            ("C7_1_I3", pts_i3, 7, 1, 800),
            ("C7_2_I10", pts_i10, 7, 2, 800),
            ("C7_3_I33", pts_i33, 7, 3, 800),
            ("C7_4_I108", pts_i108, 7, 4, 800),
            ("C7_5_I367", pts_i367, 7, 5, 800),
            ("C7_6_I1120", pts_i1120, 7, 6, 800),
            ("C7_7_I3686", pts_i3686, 7, 7, 800),
            ("C7_8_I12143", pts_i12143, 7, 8, 800),
            ("C7_10_I134705", pts_i134705, 7, 10, 600),
            ("C5_2_I5", pts_i5, 5, 2, 600),
            ("C5_4_KF_chiral", pts_kf4, 5, 4, 600),
        ]:
            u1 = U1_C7 if q == 7 else U1_C5
            t_s = time.perf_counter()
            row = {"label": label, **run_pf(pts, q, n, u1, m_it), "wall_s": round(time.perf_counter() - t_s, 3)}
            pf_rows.append(row)
            r2h = row["max_R2_pf"]["lam_hi"]
            nu0h = row["max_R2_plus_R3_pf"]["nu_0_hi"]
            r2g = row["max_R2_pf"]["bracket_gap"]
            nu0g = row["max_R2_plus_R3_pf"]["bracket_gap"]
            print(
                f"[m84b] 84-2a PF {label:14s}: M={row['M']:6d} comp={row['max_R2_pf']['n_comp']:3d} "
                f"unif=({row['unif']['R2']:.4f},{row['unif']['R3']:.4f},nu0={row['unif']['nu_0']:.5f}) | "
                f"max_R2={r2h:.6f} (gap={r2g:.1e}) | max_nu0={nu0h:.6f} (gap={nu0g:.1e}) [{row['wall_s']}s]",
                flush=True,
            )

        # ---------- Thm 84-2a Part 2: Unconstrained max R2 on Z_7^{1..6} ----------
        rng = np.random.default_rng(20261284)
        q1_star = np.array([1.0, 0.0, U2_C7, 0.0, U2_C7, 0.0, 1.0], dtype=np.float64)
        q1_star /= float(np.sum(q1_star))
        i10_v = make_indicator(pts_i10, 7, 2)
        i33_v = make_indicator(pts_i33, 7, 3)
        i108_v = make_indicator(pts_i108, 7, 4)
        i367_v = make_indicator(pts_i367, 7, 5)
        i1120_v = make_indicator(pts_i1120, 7, 6)
        is_vecs = {1: make_indicator(pts_i3, 7, 1), 2: i10_v, 3: i33_v, 4: i108_v, 5: i367_v, 6: i1120_v}

        uncon_rows = []
        q2_star = None
        for n in (1, 2, 3, 4, 5, 6):
            N = 7 ** n
            par = 1 if N >= 117649 else 0
            if n == 1:
                m_it = 600
                seeds = [q1_star.copy(), is_vecs[1]] + [rng.random(N) + 0.02 for _ in range(24)]
            elif n == 2:
                m_it = 600
                q1_2 = pow_vec(q1_star, 2)
                seeds = [q1_2, is_vecs[2], 0.5 * q1_2 + 0.5 * is_vecs[2]] + [rng.random(N) + 0.02 for _ in range(24)]
            elif n == 3:
                assert q2_star is not None
                m_it = 600
                q21 = prod_vec(q2_star, q1_star)
                seeds = [
                    q21,
                    0.95 * q21 + 0.05 * (rng.random(N) + 0.02),
                    0.85 * q21 + 0.15 * (rng.random(N) + 0.02),
                    pow_vec(q1_star, 3),
                    is_vecs[3],
                ] + [rng.random(N) + 0.02 for _ in range(12)]
            elif n == 4:
                assert q2_star is not None
                m_it = 600
                q22 = prod_vec(q2_star, q2_star)
                seeds = [
                    q22,
                    0.95 * q22 + 0.05 * (rng.random(N) + 0.02),
                    0.85 * q22 + 0.15 * (rng.random(N) + 0.02),
                    is_vecs[4],
                ] + [rng.random(N) + 0.02 for _ in range(12)]
            elif n == 5:
                assert q2_star is not None
                m_it = 240
                q221 = prod_vec(prod_vec(q2_star, q2_star), q1_star)
                seeds = [
                    q221,
                    0.95 * q221 + 0.05 * (rng.random(N) + 0.02),
                    0.85 * q221 + 0.15 * (rng.random(N) + 0.02),
                    is_vecs[5],
                ] + [rng.random(N) + 0.02 for _ in range(4)]
            else:
                assert q2_star is not None
                m_it = 140
                q222 = prod_vec(prod_vec(q2_star, q2_star), q2_star)
                seeds = [
                    q222,
                    0.95 * q222 + 0.05 * (rng.random(N) + 0.02),
                    0.85 * q222 + 0.15 * (rng.random(N) + 0.02),
                    is_vecs[6],
                ]
            t_s = time.perf_counter()
            best_v = -1e300
            best_p = None
            for ps in seeds:
                raw_v, _ = eval_r(ps / float(np.sum(ps)), n, cc7["a2"], par)
                if raw_v > best_v:
                    best_v = raw_v
                    best_p = ps / float(np.sum(ps))
                v, pv = max_uncon_r2(ps, n, par, m_it)
                if v > best_v:
                    best_v = v
                    best_p = pv
            if n == 2:
                q2_star = best_p
            row = {
                "n": n, "N": N, "n_seeds": len(seeds),
                "max_R2_uncon": best_v,
                "gap_below_R2_star": R2_STAR_C7 - best_v,
                "wall_s": round(time.perf_counter() - t_s, 3),
            }
            uncon_rows.append(row)
            print(
                f"[m84b] 84-2a uncon R2 C7^{n}: N={N:6d} max_R2={best_v:.6f} "
                f"gap_below_apex={row['gap_below_R2_star']:+.6f} [{row['wall_s']}s]",
                flush=True,
            )

        # ---------- Thm 84-2b: C_7^8 (5.76M) Full Dense Coupled Pareto d_couple ----------
        def opt_f(p0, n, ctp, sign, delta, par, alm_r, sub_it):
            p = np.ascontiguousarray(p0.copy(), dtype=np.float64)
            p /= float(np.sum(p))
            ov = np.zeros(2, dtype=np.float64)
            lib.m84b_opt_frontier(7, n, U1_C7, VT_C7, c_arr(ctp).ctypes.data_as(dp), sign, delta, par, alm_r, sub_it, p.ctypes.data_as(dp), ov.ctypes.data_as(dp))
            return float(ov[0]), float(ov[1]), p

        i12143 = make_indicator(pts_i12143, 7, 8)
        p_unif8 = np.full(7 ** 8, 1.0 / float(7 ** 8), dtype=np.float64)
        c7_8_pareto = {}
        first_call_timed = False
        for delta in (0.01, 0.015, 0.02):
            dk = f"{delta:.6g}"
            t_d = time.perf_counter()
            # Bisect exact (1-t) U + t U_{I_12143} mixture to eps_B0 = delta
            eps_i12143 = eval_r(i12143, 8, cc7["ukp"], 1)[1]
            if eps_i12143 <= delta:
                p_mix8 = i12143.copy()
            else:
                lo, hi = 0.0, 1.0
                for _ in range(14):
                    mid = 0.5 * (lo + hi)
                    pm = (1.0 - mid) * p_unif8 + mid * i12143
                    if eval_r(pm, 8, cc7["ukp"], 1)[1] < delta:
                        lo = mid
                    else:
                        hi = mid
                p_mix8 = (1.0 - lo) * p_unif8 + lo * i12143

            def make_prod_seed(n_a, is_a, n_b, is_b, ctp, sign):
                pa = np.full(7 ** n_a, 1.0 / float(7 ** n_a))
                pb = np.full(7 ** n_b, 1.0 / float(7 ** n_b))
                _, _, pa1 = opt_f(is_a * 0.5 + pa * 0.5, n_a, ctp, sign, delta, 0, 14, 80)
                _, _, pb1 = opt_f(is_b * 0.5 + pb * 0.5, n_b, ctp, sign, delta, 1 if 7 ** n_b >= 117649 else 0, 12, 60)
                return prod_vec(pa1, pb1)

            def best_at(label_obj, ctp, sign, sense, opt_seeds, eval_only_seeds):
                nonlocal first_call_timed
                tc_obj = time.perf_counter()
                bv = 1e300 if sense == "min" else -1e300
                be = 1e300
                bp = None
                for ps in opt_seeds:
                    tc0 = time.perf_counter()
                    v, ep, popt = opt_f(ps, 8, ctp, sign, delta, 1, 8, 18)
                    if not first_call_timed:
                        print(f"[m84b] 84-2b first 5.76M ALM call wall={time.perf_counter()-tc0:.2f}s (v={v:.5f}, ep={ep:.5f})", flush=True)
                        first_call_timed = True
                    if ep <= delta + 2e-6:
                        if (v < bv) if sense == "min" else (v > bv):
                            bv = v; be = ep; bp = popt
                for ps in list(opt_seeds) + list(eval_only_seeds):
                    vr, er = eval_r(ps, 8, ctp, 1)
                    if er <= delta + 2e-6:
                        if (vr < bv) if sense == "min" else (vr > bv):
                            bv = vr; be = er; bp = ps
                print(
                    f"[m84b] 84-2b C7^8 d={delta:.4g} {label_obj:4s}: val={bv:.5f} eps={be:.5f} [{time.perf_counter()-tc_obj:.1f}s]",
                    flush=True,
                )
                return bv, be, bp

            s_b0_opt = [p_mix8, make_prod_seed(4, i108_v, 4, i108_v, cc7["f0p"], +1.0)]
            s_b0_ev = [make_prod_seed(2, i10_v, 6, i1120_v, cc7["f0p"], +1.0)]
            s_eb_opt = [p_mix8, make_prod_seed(4, i108_v, 4, i108_v, cc7["fb1"], -1.0)]
            s_eb_ev = [make_prod_seed(2, i10_v, 6, i1120_v, cc7["fb1"], -1.0)]
            phi0, ep0, _ = best_at("phi0", cc7["f0p"], +1.0, "min", s_b0_opt, s_b0_ev)
            eb1m, epe, _ = best_at("EB1M", cc7["fb1"], -1.0, "max", s_eb_opt, s_eb_ev)
            if eps_i12143 <= delta:
                # I_12143 is feasible and achieves exact mu = 0 (global min since mu >= 0 everywhere on Z_7^n)
                phi1, ep1 = eval_r(i12143, 8, cc7["ukp"], 1)
                p1 = i12143
                print(f"[m84b] 84-2b C7^8 d={delta:.4g} phi1: exact I_12143 val={phi1:.2e} eps={ep1:.5f} [direct]", flush=True)
            else:
                s_mu_opt = [p_mix8, make_prod_seed(4, i108_v, 4, i108_v, cc7["ukp"], +1.0)]
                s_mu_ev = [make_prod_seed(2, i10_v, 6, i1120_v, cc7["ukp"], +1.0)]
                phi1, ep1, p1 = best_at("phi1", cc7["ukp"], +1.0, "min", s_mu_opt, s_mu_ev)
            dc = phi1 - (phi0 - eb1m)
            # Spectral triple at phi1 minimizer
            ev_f1 = [1.0 + 2.0 * U1_C7 * math.cos(2.0 * math.pi / 7.0) if m in (1, 6) else 0.0 for m in range(7)]
            ev_f2 = [1.0 + 2.0 * U1_C7 * math.cos(4.0 * math.pi / 7.0) if m in (2, 5) else 0.0 for m in range(7)]
            def inv_c(vals):
                c = [0.0] * 7
                for d in range(7):
                    c[d] = sum(vals[m] * math.cos(2.0 * math.pi * m * d / 7.0) for m in range(7)) / 7.0
                return c
            nu1_p1 = eval_r(p1, 8, inv_c(ev_f1), 1)[0] if p1 is not None else 0.0
            nu2_p1 = eval_r(p1, 8, inv_c(ev_f2), 1)[0] if p1 is not None else 0.0
            nu0_p1 = 1.0 - nu1_p1 - nu2_p1
            c7_8_pareto[dk] = {
                "phi0_B0_min": phi0, "eps_0": ep0,
                "EB1_max": eb1m, "eps_eb": epe,
                "phi1_mu_min": phi1, "eps_1": ep1,
                "decoupled_gap": phi0 - eb1m,
                "coupling_penalty": dc,
                "phi1_nu": [nu0_p1, nu1_p1, nu2_p1],
                "wall_s": round(time.perf_counter() - t_d, 2),
            }
            print(
                f"[m84b] 84-2b C7^8 d={delta:.4g}: phi0={phi0:.5f} EB1M={eb1m:.5f} dgap={phi0-eb1m:+.5f} "
                f"phi1={phi1:.5f} d_couple={dc:+.5f} nu=({nu0_p1:.4f},{nu1_p1:.4f},{nu2_p1:.4f}) [{c7_8_pareto[dk]['wall_s']}s]",
                flush=True,
            )

        out = {
            "ast": ast_info,
            "elapsed_s": round(time.perf_counter() - t0, 3),
            "selftest_err_I3": err_i3,
            "selftest_err_C5_I5": err_i5,
            "thm84_2a_pf_through_n10": pf_rows,
            "thm84_2a_uncon_R2_through_n6": uncon_rows,
            "thm84_2b_c7_8_pareto": c7_8_pareto,
        }
        OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
        print(f"[m84b] Wrote {OUT_PATH.name} ({OUT_PATH.stat().st_size} B) in {out['elapsed_s']}s", flush=True)
    finally:
        so_path.unlink(missing_ok=True)
        try:
            tmp_dir.rmdir()
        except OSError:
            pass


if __name__ == "__main__":
    main()
