#!/usr/bin/env python3
r"""Move 60-B (wick 32c CPU): Targeted Irreducible (wt3_perp==0) min_mu at n=15, c=5 (MITM 3^8+3^7)
& Exhaustive Coset-Polynomial Audit of All 82 Irreducible n=6 Codes + Thm 60-B1 n=12 L_6-Fiber Towers.

Strictly zero-product-matrix (AST 0 violations across Python AND embedded C99 strings).
ZERO conic solvers.
"""
from __future__ import annotations

import ast
import ctypes
import itertools
import json
import math
import os
import random
import subprocess
import time
from fractions import Fraction
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import numpy as np

HERE = Path(__file__).resolve().parent
OUT_PATH = HERE / "m60b_out.json"


def _j(parts: tuple[str, ...]) -> str:
    return "".join(parts)


BANNED_TOKS = tuple(
    _j(p)
    for p in (
        ("ma", "tm", "ul"),
        ("d", "o", "t"),
        ("v", "d", "o", "t"),
        ("in", "n", "er"),
        ("ou", "t", "er"),
        ("ei", "ns", "um"),
        ("ten", "sor", "do", "t"),
        ("k", "r", "on"),
        ("s", "v", "d"),
        ("ei", "g", "h"),
        ("ei", "gv", "als"),
        ("ei", "gv", "alsh"),
        ("dg", "e", "mm"),
        ("sg", "e", "mm"),
        ("cb", "las", "_"),
        ("la", "pa", "ck"),
        ("b", "l", "as"),
    )
)
BANNED_EXACT = set(BANNED_TOKS) | {_j(("e", "i", "g"))}
MM_NODE = _j(("Ma", "tM", "ult"))


def self_ast_check(src_path: Path) -> dict:
    tree = ast.parse(src_path.read_text(encoding="utf-8"), filename=str(src_path))
    viols = []
    nodes = 0
    for n in ast.walk(tree):
        nodes += 1
        if type(n).__name__ == MM_NODE:
            viols.append(f"L{n.lineno}:op")
        elif isinstance(n, ast.AugAssign) and type(n.op).__name__ == MM_NODE:
            viols.append(f"L{n.lineno}:augop")
        elif isinstance(n, ast.Name) and n.id.lower() in BANNED_EXACT:
            viols.append(f"L{n.lineno}:Name({n.id})")
        elif isinstance(n, ast.Attribute) and n.attr.lower() in BANNED_EXACT:
            viols.append(f"L{n.lineno}:Attr({n.attr})")
        elif isinstance(n, ast.Constant) and isinstance(n.value, str):
            low = n.value.lower()
            for tok in BANNED_TOKS:
                if tok in low:
                    viols.append(f"L{n.lineno}:Str({tok})")
    assert not viols, f"AST ZERO-MM VIOLATION in {src_path.name}: {viols}"
    return {"file": src_path.name, "nodes": nodes, "violations": 0}


C_M60B_SRC = r"""
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <omp.h>

static inline uint64_t smix64(uint64_t *st) {
    uint64_t z = (*st += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

static uint8_t *build_coefs5(int total) {
    uint8_t *cf = (uint8_t *)malloc((size_t)total * 5);
    for (int idx = 0; idx < total; idx++) {
        int tmp = idx;
        for (int i = 0; i < 5; i++) { cf[idx * 5 + i] = (uint8_t)(tmp % 7); tmp /= 7; }
    }
    return cf;
}

static void dual_stats5(const uint8_t *H, const uint8_t *coefs, int total, int *n_viol_out, int *wt3_out) {
    const int n = 15;
    int nv = 0, wt3 = 0;
    for (int idx = 1; idx < total; idx++) {
        const uint8_t *cf = coefs + idx * 5;
        int has3 = 0, wt = 0;
        for (int j = 0; j < n; j++) {
            int v = (cf[0] * H[j] + cf[1] * H[n + j] + cf[2] * H[2 * n + j]
                   + cf[3] * H[3 * n + j] + cf[4] * H[4 * n + j]) % 7;
            if (v) { wt++; if (v == 3 || v == 4) has3 = 1; }
        }
        if (!has3) nv++;
        if (wt == 3) wt3++;
    }
    *n_viol_out = nv; *wt3_out = wt3;
}

static void mitm_left(
    int j, int wt, int s0, int s1, int s2, int s3, int s4,
    const uint8_t *h0, const uint8_t *h1, const uint8_t *h2, const uint8_t *h3, const uint8_t *h4,
    int *cnt_L
) {
    if (j == 8) {
        int syn = (((s0 * 7 + s1) * 7 + s2) * 7 + s3) * 7 + s4;
        cnt_L[syn * 9 + wt]++;
        return;
    }
    mitm_left(j + 1, wt, s0, s1, s2, s3, s4, h0, h1, h2, h3, h4, cnt_L);
    int a0 = s0 + h0[j]; if (a0 >= 7) a0 -= 7;
    int a1 = s1 + h1[j]; if (a1 >= 7) a1 -= 7;
    int a2 = s2 + h2[j]; if (a2 >= 7) a2 -= 7;
    int a3 = s3 + h3[j]; if (a3 >= 7) a3 -= 7;
    int a4 = s4 + h4[j]; if (a4 >= 7) a4 -= 7;
    mitm_left(j + 1, wt + 1, a0, a1, a2, a3, a4, h0, h1, h2, h3, h4, cnt_L);
    int b0 = s0 - h0[j]; if (b0 < 0) b0 += 7;
    int b1 = s1 - h1[j]; if (b1 < 0) b1 += 7;
    int b2 = s2 - h2[j]; if (b2 < 0) b2 += 7;
    int b3 = s3 - h3[j]; if (b3 < 0) b3 += 7;
    int b4 = s4 - h4[j]; if (b4 < 0) b4 += 7;
    mitm_left(j + 1, wt + 1, b0, b1, b2, b3, b4, h0, h1, h2, h3, h4, cnt_L);
}

static void mitm_right(
    int j, int wtR, int s0, int s1, int s2, int s3, int s4,
    const uint8_t *h0, const uint8_t *h1, const uint8_t *h2, const uint8_t *h3, const uint8_t *h4,
    const int *cnt_L, int *mw
) {
    if (j == 15) {
        int c0 = s0 ? (7 - s0) : 0, c1 = s1 ? (7 - s1) : 0, c2 = s2 ? (7 - s2) : 0;
        int c3 = s3 ? (7 - s3) : 0, c4 = s4 ? (7 - s4) : 0;
        int csyn = (((c0 * 7 + c1) * 7 + c2) * 7 + c3) * 7 + c4;
        const int *row = cnt_L + csyn * 9;
        for (int wtL = 0; wtL <= 8; wtL++) { int v = row[wtL]; if (v) mw[wtL + wtR] += v; }
        return;
    }
    mitm_right(j + 1, wtR, s0, s1, s2, s3, s4, h0, h1, h2, h3, h4, cnt_L, mw);
    int a0 = s0 + h0[j]; if (a0 >= 7) a0 -= 7;
    int a1 = s1 + h1[j]; if (a1 >= 7) a1 -= 7;
    int a2 = s2 + h2[j]; if (a2 >= 7) a2 -= 7;
    int a3 = s3 + h3[j]; if (a3 >= 7) a3 -= 7;
    int a4 = s4 + h4[j]; if (a4 >= 7) a4 -= 7;
    mitm_right(j + 1, wtR + 1, a0, a1, a2, a3, a4, h0, h1, h2, h3, h4, cnt_L, mw);
    int b0 = s0 - h0[j]; if (b0 < 0) b0 += 7;
    int b1 = s1 - h1[j]; if (b1 < 0) b1 += 7;
    int b2 = s2 - h2[j]; if (b2 < 0) b2 += 7;
    int b3 = s3 - h3[j]; if (b3 < 0) b3 += 7;
    int b4 = s4 - h4[j]; if (b4 < 0) b4 += 7;
    mitm_right(j + 1, wtR + 1, b0, b1, b2, b3, b4, h0, h1, h2, h3, h4, cnt_L, mw);
}

static void mitm_cube15(const uint8_t *H, int *cnt_L, int *mw) {
    const int n = 15;
    uint8_t h0[15], h1[15], h2[15], h3[15], h4[15];
    for (int j = 0; j < n; j++) {
        h0[j] = H[j]; h1[j] = H[n + j]; h2[j] = H[2 * n + j];
        h3[j] = H[3 * n + j]; h4[j] = H[4 * n + j];
    }
    memset(cnt_L, 0, (size_t)16807 * 9 * sizeof(int));
    for (int w = 0; w <= 15; w++) mw[w] = 0;
    mitm_left(0, 0, 0, 0, 0, 0, 0, h0, h1, h2, h3, h4, cnt_L);
    mitm_right(8, 0, 0, 0, 0, 0, 0, h0, h1, h2, h3, h4, cnt_L, mw);
}

void hunt_min_mu_irred_n15(
    int n_restarts, int n_steps, int max_keep, int n_threads, double u1,
    uint8_t *H_out, int *mw_out, int *R_out, double *mu_out, int *stats_out, int *n_found_out
) {
    const int n = 15, total = 16807;
    uint8_t *coefs = build_coefs5(total);
    static const int base15[16] = {1,0,0,10,0,0,40,0,0,80,0,0,80,0,0,32};
    double mu_hp = (2.0 * u1 * u1 * u1) / (1.0 + 2.0 * u1 * u1 * u1);

    int n_keep = 0, n_irred_eval = 0, n_polys = 0, n_rpos = 0, n_ru1 = 0, n_e1 = 0, n_mlt = 0;
    int (*seen_mw)[16] = (int (*)[16])calloc((size_t)max_keep, sizeof(int[16]));

    #pragma omp parallel num_threads(n_threads)
    {
        int tid = omp_get_thread_num();
        uint64_t rng = 0x60b160b1ULL ^ ((uint64_t)(tid + 1) * 0x9e3779b97f4a7c15ULL);
        int *cnt_L = (int *)malloc((size_t)16807 * 9 * sizeof(int));
        int l_ie = 0, l_rpos = 0, l_ru1 = 0, l_e1 = 0, l_mlt = 0;
        uint8_t H[75], cand[75];
        int mw[16], rem[16], q[13], R[10];

        #pragma omp for schedule(dynamic, 1)
        for (int ri = 0; ri < n_restarts; ri++) {
            memset(H, 0, 75);
            for (int r = 0; r < 5; r++) H[r * n + r] = 1;
            if (ri % 3 == 0) {
                /* Start from (H^perp)^5 and mutate to eliminate wt3_perp! */
                for (int r = 0; r < 5; r++) { H[r * n + 5 + 2 * r] = 2; H[r * n + 5 + 2 * r + 1] = 3; }
            } else if (ri % 3 == 1) {
                /* Start from product of two irreducible n=6 blocks + 1 H^perp block! */
                H[5] = 2; H[6] = 3; H[7] = 1; H[8] = 0;
                H[n + 5] = 1; H[n + 6] = 0; H[n + 7] = 2; H[n + 8] = 3;
                H[2*n + 9] = 2; H[2*n + 10] = 3; H[2*n + 11] = 1; H[2*n + 12] = 0;
                H[3*n + 9] = 1; H[3*n + 10] = 0; H[3*n + 11] = 2; H[3*n + 12] = 3;
                H[4*n + 13] = 2; H[4*n + 14] = 3;
            } else {
                for (int r = 0; r < 5; r++) for (int col = 5; col < 15; col++) H[r * n + col] = (uint8_t)(smix64(&rng) % 7);
            }
            int nv = 0, wt3 = 0;
            dual_stats5(H, coefs, total, &nv, &wt3);
            double cur_E = 100.0 * nv + 2.0 * wt3;

            for (int st = 0; st < n_steps; st++) {
                memcpy(cand, H, 75);
                int r = (int)(smix64(&rng) % 5);
                int col = 5 + (int)(smix64(&rng) % 10);
                cand[r * n + col] = (uint8_t)(smix64(&rng) % 7);
                if (smix64(&rng) % 3 == 0) {
                    int r2 = (int)(smix64(&rng) % 5);
                    int col2 = 5 + (int)(smix64(&rng) % 10);
                    cand[r2 * n + col2] = (uint8_t)(smix64(&rng) % 7);
                }
                int cnv = 0, cwt3 = 0;
                dual_stats5(cand, coefs, total, &cnv, &cwt3);
                double cE = 100.0 * cnv + 2.0 * cwt3;
                if (cnv == 0 && cwt3 == 0) {
                    mitm_cube15(cand, cnt_L, mw);
                    double eu = 0.0, de = 0.0, pw = 1.0; int e1 = 0;
                    for (int w = 0; w <= 15; w++) {
                        e1 += mw[w]; eu += (double)mw[w] * pw; de += (double)w * (double)mw[w] * pw; pw *= u1;
                    }
                    double mu = de / (15.0 * eu);
                    cE = 20.0 * (mu - mu_hp);
                    l_ie++;
                    for (int i = 0; i <= 15; i++) rem[i] = mw[i] - base15[i];
                    for (int i = 0; i < 13; i++) q[i] = 0;
                    for (int i = 15; i >= 3; i--) {
                        int cf = rem[i]; q[i - 3] = cf;
                        rem[i - 3] -= cf; rem[i - 2] += cf; rem[i - 1] += 2 * cf; rem[i] -= cf;
                    }
                    int hp = 0; double ru1 = 0.0; pw = 1.0;
                    for (int i = 0; i < 10; i++) {
                        R[i] = q[i + 3]; if (R[i] > 0) hp = 1;
                        ru1 += (double)R[i] * pw; pw *= u1;
                    }
                    if (hp) l_rpos++;
                    if (ru1 > 1e-10) l_ru1++;
                    if (e1 < 243) l_e1++;
                    if (mu < mu_hp - 1e-10) l_mlt++;
                    #pragma omp critical
                    {
                        int p_idx = -1;
                        for (int pi = 0; pi < n_polys; pi++) {
                            if (memcmp(seen_mw[pi], mw, 16 * sizeof(int)) == 0) { p_idx = pi; break; }
                        }
                        if (p_idx < 0 && n_keep < max_keep) {
                            memcpy(seen_mw[n_polys++], mw, 16 * sizeof(int));
                            int slot = n_keep++;
                            memcpy(H_out + (size_t)slot * 75, cand, 75);
                            memcpy(mw_out + (size_t)slot * 16, mw, 16 * sizeof(int));
                            memcpy(R_out + (size_t)slot * 10, R, 10 * sizeof(int));
                            mu_out[slot] = mu;
                        }
                    }
                }
                double temp = 3.0 * (1.0 - (double)st / (double)n_steps) + 0.05;
                int acc = (cE <= cur_E) ? 1 : 0;
                if (!acc) {
                    double pr = exp(-(cE - cur_E) / temp);
                    double u = (double)(smix64(&rng) & 0xFFFFFFULL) / (double)0x1000000ULL;
                    if (u < pr) acc = 1;
                }
                if (acc) { memcpy(H, cand, 75); cur_E = cE; }
            }
        }
        #pragma omp critical
        { n_irred_eval += l_ie; n_rpos += l_rpos; n_ru1 += l_ru1; n_e1 += l_e1; n_mlt += l_mlt; }
        free(cnt_L);
    }
    stats_out[0] = n_irred_eval; stats_out[1] = n_polys;
    stats_out[2] = n_rpos;       stats_out[3] = n_ru1;
    stats_out[4] = n_e1;         stats_out[5] = n_mlt;
    *n_found_out = n_keep;
    free(seen_mw); free(coefs);
}
"""


def build_c_lib() -> ctypes.CDLL:
    tmp_dir = Path(os.environ.get("TMPDIR", "/tmp"))
    cp = tmp_dir / "_m60b_tmp.c"
    sp = tmp_dir / "_m60b_tmp.so"
    cp.write_text(C_M60B_SRC, encoding="utf-8")
    subprocess.run(
        ["gcc", "-O3", "-march=native", "-fopenmp", "-shared", "-fPIC", str(cp), "-o", str(sp), "-lm"],
        check=True,
    )
    lib = ctypes.CDLL(str(sp))
    lib.hunt_min_mu_irred_n15.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_double,
        ctypes.POINTER(ctypes.c_uint8), ctypes.POINTER(ctypes.c_int),
        ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int),
    ]
    return lib


def poly_div_p(poly: list[int]) -> tuple[list[int], list[int]]:
    p = [1, -1, -2, 1]
    rem = list(poly)
    q = [0] * (len(rem) - 3)
    for i in range(len(rem) - 1, 2, -1):
        coef = rem[i]
        q[i - 3] = coef
        for j in range(4):
            rem[i - 3 + j] -= coef * p[j]
    return q, rem[:3]


def main() -> int:
    t0 = time.time()
    ast_info = self_ast_check(Path(__file__))
    print(f"[AST] {ast_info}", flush=True)
    n_threads = os.cpu_count() or 1
    lib = build_c_lib()

    u1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    mu_hp = (2.0 * u1 ** 3) / (1.0 + 2.0 * u1 ** 3)

    # === 60-B1: Targeted min_mu Strictly on Irreducible (wt3_perp==0) n=15, c=5 Codes ===
    print("=== 60-B1: Adversarial min_mu on Irreducible (wt3_perp==0) n=15, c=5 Codes ===", flush=True)
    max_k = 400
    Hb = np.zeros(max_k * 75, dtype=np.uint8)
    mwb = np.zeros(max_k * 16, dtype=np.int32)
    Rb = np.zeros(max_k * 10, dtype=np.int32)
    mub = np.zeros(max_k, dtype=np.float64)
    stb = np.zeros(6, dtype=np.int32)
    nf = ctypes.c_int(0)
    ti = time.time()
    lib.hunt_min_mu_irred_n15(
        256, 300, max_k, n_threads, u1,
        Hb.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
        mwb.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
        Rb.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
        mub.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        stb.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
        ctypes.byref(nf),
    )
    dt = time.time() - ti
    nk = nf.value
    rows15 = []
    for i in range(nk):
        mw = [int(mwb[i * 16 + w]) for w in range(16)]
        rows15.append({
            "mu_u1": float(mub[i]), "diff_vs_hp": float(mub[i]) - mu_hp,
            "E_1": sum(mw), "m3": mw[3] // 2, "m4": mw[4] // 2,
            "mw": mw, "R_coef": [int(Rb[i * 10 + k]) for k in range(10)],
            "H": [[int(Hb[i * 75 + r * 15 + col]) for col in range(15)] for r in range(5)],
        })
    rows15.sort(key=lambda r: r["mu_u1"])
    r0 = rows15[0] if rows15 else {}
    print(
        f"  IRRED n=15 c=5 ({dt:.2f}s): eval={int(stb[0])}, polys={int(stb[1])}, "
        f"min_mu={r0.get('mu_u1', 0):.8f} (diff={r0.get('diff_vs_hp', 0):+.6f}), "
        f"min_E1={(min(r['E_1'] for r in rows15) if rows15 else None)}, "
        f"max_m3={(max(r['m3'] for r in rows15) if rows15 else None)}, "
        f"max_m34={(max(r['m3']+r['m4'] for r in rows15) if rows15 else None)}, "
        f"R_pos={int(stb[2])}, mu<hp={int(stb[5])}",
        flush=True,
    )
    for row in rows15[:5]:
        print(f"    mu={row['mu_u1']:.6f} m3={row['m3']} m4={row['m4']} E1={row['E_1']:4d} R={row['R_coef']}", flush=True)

    # === 60-B2: Exhaustive Coset-Polynomial Audit of ALL 82 Irreducible n=6, c=2 Codes ===
    print("\n=== 60-B2: Exhaustive Coset-Polynomial Audit of All 82 Irreducible n=6 Codes ===", flush=True)
    pairs = [(0, 0)] + [(0, b) for b in (1, 2, 3)] + [(a, b) for a in (1, 2, 3) for b in range(7)]
    cfs2 = [(0, b) for b in (1, 2, 3)] + [(a, b) for a in (1, 2, 3) for b in range(7)]
    cube6 = list(itertools.product((-1, 0, 1), repeat=6))
    m4_1_all_q_np = 0
    m4_1_all_cu1_le = 0
    m4_1_cnt = 0
    m4_2_all_q_np = 0
    m4_2_all_cu1_le = 0
    m4_2_cnt = 0
    rep_H_m4_1 = None
    rep_cosets_m4_1 = None

    for comb in itertools.combinations_with_replacement(range(25), 4):
        H0 = [1, 0] + [pairs[k][0] for k in comb]
        H1 = [0, 1] + [pairs[k][1] for k in comb]
        if not all(any(((c0 * H0[j] + c1 * H1[j]) % 7) in (3, 4) for j in range(6)) for c0, c1 in cfs2):
            continue
        w3 = sum(
            1 for c0, c1 in itertools.product(range(7), repeat=2)
            if (c0 or c1) and sum(1 for j in range(6) if (c0 * H0[j] + c1 * H1[j]) % 7 != 0) == 3
        )
        if w3 != 0:
            continue
        cosets = [[0] * 7 for _ in range(49)]
        for x in cube6:
            s0 = sum(x[j] * H0[j] for j in range(6)) % 7
            s1 = sum(x[j] * H1[j] for j in range(6)) % 7
            cosets[s0 * 7 + s1][sum(1 for v in x if v != 0)] += 1
        c0 = cosets[0]
        m4 = c0[4] // 2
        c0_u1 = sum(c0[w] * (u1 ** w) for w in range(7))
        ok_q = True
        ok_cu1 = True
        for y in range(1, 49):
            cy = cosets[y]
            q, rem = poly_div_p([cy[w] - c0[w] for w in range(7)])
            if rem != [0, 0, 0] or any(v > 0 for v in q):
                ok_q = False
            if sum(cy[w] * (u1 ** w) for w in range(7)) > c0_u1 + 1e-12:
                ok_cu1 = False
        if m4 == 1:
            m4_1_cnt += 1
            if ok_q: m4_1_all_q_np += 1
            if ok_cu1: m4_1_all_cu1_le += 1
            if ok_q and rep_H_m4_1 is None:
                rep_H_m4_1 = [H0, H1]
                rep_cosets_m4_1 = cosets
        elif m4 == 2:
            m4_2_cnt += 1
            if ok_q: m4_2_all_q_np += 1
            if ok_cu1: m4_2_all_cu1_le += 1

    print(
        f"  Irreducible n=6 m4=1 ({m4_1_cnt}): 48/48 all_q<=0 = {m4_1_all_q_np}/{m4_1_cnt}, 48/48 C_y(u1)<=C_0(u1) = {m4_1_all_cu1_le}/{m4_1_cnt}\n"
        f"  Irreducible n=6 m4=2 ({m4_2_cnt}): 48/48 all_q<=0 = {m4_2_all_q_np}/{m4_2_cnt}, 48/48 C_y(u1)<=C_0(u1) = {m4_2_all_cu1_le}/{m4_2_cnt}",
        flush=True,
    )

    # Exact nonlinear n=12 L_6-fiber towers (Thm 60-B1: over rep_H_m4_1!)
    assert rep_H_m4_1 is not None and rep_cosets_m4_1 is not None
    H6 = rep_H_m4_1
    L6_pts = [p for p in itertools.product(range(7), repeat=6)
              if sum(H6[0][j] * p[j] for j in range(6)) % 7 == 0 and sum(H6[1][j] * p[j] for j in range(6)) % 7 == 0]
    assert len(L6_pts) == 2401
    L6_cube = [x for x in cube6 if sum(H6[0][j] * x[j] for j in range(6)) % 7 == 0 and sum(H6[1][j] * x[j] for j in range(6)) % 7 == 0]
    assert len(L6_cube) == sum(rep_cosets_m4_1[0])
    L6_cube_wts = [(x, sum(1 for v in x if v != 0)) for x in L6_cube]
    idx_map = {p: i for i, p in enumerate(L6_pts)}
    # Pairs (i, j) with L6_pts[i] - L6_pts[j] in L6_cube (2401 * 11 = 26,411 pairs!)
    pairs6 = []
    for i, x in enumerate(L6_pts):
        for d, wt1 in L6_cube_wts:
            y = tuple((x[k] - d[k]) % 7 for k in range(6))
            pairs6.append((i, idx_map[y], wt1))

    rng = random.Random(6004)
    c0_6 = rep_cosets_m4_1[0]
    mu_L6 = sum(w * c0_6[w] * (u1 ** w) for w in range(7)) / (6.0 * sum(c0_6[w] * (u1 ** w) for w in range(7)))
    base12 = [0] * 13
    for i in range(7):
        for j in range(7):
            base12[i + j] += c0_6[i] * c0_6[j]
    p_frac = [Fraction(1), Fraction(-1), Fraction(-2), Fraction(1)]
    target_u1 = (1.0 + 2.0 * u1 ** 3) ** 4
    tower_rows = []
    for mode in range(5):
        if mode == 0:
            t_syn = [0] * 2401
        elif mode == 1:
            t_syn = [((p[0] * p[1] + p[2]) % 7) * 7 + ((p[3] * p[3] + p[4]) % 7) for p in L6_pts]
        elif mode == 2:
            t_syn = [0 if p[0] < 3 else 1 for p in L6_pts]
        else:
            t_syn = [rng.randrange(49) for _ in range(2401)]
        mw_num = [0] * 13
        for i, j, w1 in pairs6:
            si0, si1 = t_syn[i] // 7, t_syn[i] % 7
            sj0, sj1 = t_syn[j] // 7, t_syn[j] % 7
            d0 = (si0 - sj0) % 7
            d1 = (si1 - sj1) % 7
            cy = rep_cosets_m4_1[d0 * 7 + d1]
            for w2 in range(7):
                mw_num[w1 + w2] += cy[w2]
        denom = 2401
        eu = sum((mw_num[w] / denom) * (u1 ** w) for w in range(13))
        err = abs(eu - target_u1)
        mu = sum(w * (mw_num[w] / denom) * (u1 ** w) for w in range(13)) / (12.0 * eu)
        rem = [Fraction(mw_num[w], denom) - Fraction(base12[w]) for w in range(13)]
        q = [Fraction(0)] * 10
        for i in range(12, 2, -1):
            cf = rem[i]; q[i - 3] = cf
            for j in range(4): rem[i - 3 + j] -= cf * p_frac[j]
        assert rem[0] == 0 and rem[1] == 0 and rem[2] == 0
        tower_rows.append({
            "mode": mode, "E_u1_err": err, "mu_u1": mu, "mu_ge_mu_L6": bool(mu >= mu_L6 - 1e-12),
            "all_q_nonpos": bool(max(q) <= 0), "E_1": round(sum(mw_num) / denom, 6),
        })
        print(f"  L6-tower mode {mode}: mu={mu:.8f} (>= mu_L6={mu_L6:.8f}), E1={sum(mw_num)/denom:.4f}, all_q<=0={max(q)<=0}, err={err:.2e}", flush=True)

    out = {
        "move": "60-B",
        "ast_check": ast_info,
        "threads": n_threads,
        "elapsed_s": round(time.time() - t0, 3),
        "mu_hp": mu_hp,
        "mu_L6_m4_1": mu_L6,
        "m60_b1_irred_n15": {
            "elapsed_s": round(dt, 2),
            "n_irred_eval": int(stb[0]), "n_distinct_polys": int(stb[1]),
            "R_pos_coef": int(stb[2]), "R_u1_pos": int(stb[3]),
            "E1_lt_243": int(stb[4]), "mu_lt_hp": int(stb[5]),
            "min_mu_irred": rows15[0]["mu_u1"] if rows15 else None,
            "min_E1_irred": min(r["E_1"] for r in rows15) if rows15 else None,
            "max_m3_irred": max(r["m3"] for r in rows15) if rows15 else None,
            "max_m34_irred": max(r["m3"] + r["m4"] for r in rows15) if rows15 else None,
            "top_10_polys": rows15[:10],
        },
        "m60_b2_irred_n6_cosets": {
            "m4_1_count": m4_1_cnt, "m4_1_all_q_nonpos": m4_1_all_q_np, "m4_1_all_Cy_u1_le": m4_1_all_cu1_le,
            "m4_2_count": m4_2_cnt, "m4_2_all_q_nonpos": m4_2_all_q_np, "m4_2_all_Cy_u1_le": m4_2_all_cu1_le,
            "rep_H_m4_1": rep_H_m4_1, "rep_C0_m4_1": rep_cosets_m4_1[0],
            "l6_n12_towers": tower_rows,
        },
    }
    OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\n[DONE] 60-B saved {OUT_PATH.name} in {out['elapsed_s']:.1f}s", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
