#!/usr/bin/env python3
r"""Move 66-A (wick 32c CPU): Native C99 Bitwise Incremental-Counter Hyperplane Search.

Searches for exact binary u_1-tight sets J subseteq Z_q^n (E_line === 0, and E_2d === 0
on C_7^4) using uint64_t bitsets + O(L_cnt) exact integer residue-offset updates
(ZERO LP, ZERO floating-point in the delta loop, ZERO matrix products).

Calibration controls (MANDATORY FIRST):
  1. C_5^3 (13 lines, no 2D): M=25 MUST hit E_line === 0; M=15,20 stay E_line > 0 (Thm 64-A1).
  2. C_7^4 (272 lines + 294 2D): M=343 cold random AND OA/perturbed-subgroup seeded starts.

Main targets:
  3. C_7^4 M=245 (M/7=35, M/49=5): cold random + OA-seeded (E_2d === 0 at step 0).
  4. C_7^4 M=294 (M/7=42, M/49=6): cold random + OA-seeded (E_2d === 0 at step 0).

Strictly zero-product-matrix (AST 0 violations across Python AND embedded C99 strings).
"""
from __future__ import annotations

import ast
import ctypes
import json
import math
import os
import subprocess
import time
from collections import Counter
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import numpy as np

HERE = Path(__file__).resolve().parent
OUT_PATH = HERE / "m66a_out.json"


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


C_M66A_SRC = r"""
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <omp.h>

static inline uint64_t splitmix64(uint64_t *s) {
    uint64_t z = (*s += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

static inline double u01(uint64_t *s) {
    return (double)(splitmix64(s) >> 11) * (1.0 / 9007199254740992.0);
}

static inline void compute_energies_from_bits(
    const uint64_t *bits, int N, int q, int L_cnt, int use_2d,
    int tgt_line, int tgt_2d, int n2d,
    const uint8_t *res, const uint16_t *m2d,
    int16_t *diff_line, int16_t *diff_2d,
    int64_t *E_line_out, int64_t *E_2d_out
) {
    for (int i = 0; i < L_cnt * q; i++) diff_line[i] = (int16_t)(-tgt_line);
    if (use_2d) {
        for (int i = 0; i < n2d; i++) diff_2d[i] = (int16_t)(-tgt_2d);
    }
    int nwords = (N + 63) >> 6;
    for (int w = 0; w < nwords; w++) {
        uint64_t m = bits[w];
        while (m) {
            int b = __builtin_ctzll(m);
            int x = (w << 6) + b;
            m &= m - 1ULL;
            const uint8_t *rx = res + (size_t)x * (size_t)L_cnt;
            for (int L = 0; L < L_cnt; L++) {
                diff_line[L * q + rx[L]]++;
            }
            if (use_2d) {
                const uint16_t *mx = m2d + (size_t)x * 6;
                for (int k = 0; k < 6; k++) diff_2d[mx[k]]++;
            }
        }
    }
    int64_t el = 0, e2 = 0;
    for (int i = 0; i < L_cnt * q; i++) {
        int64_t d = (int64_t)diff_line[i];
        el += d * d;
    }
    if (use_2d) {
        for (int i = 0; i < n2d; i++) {
            int64_t d = (int64_t)diff_2d[i];
            e2 += d * d;
        }
    }
    *E_line_out = el;
    *E_2d_out = e2;
}

static inline int popcount_bits(const uint64_t *bits, int nwords) {
    int c = 0;
    for (int w = 0; w < nwords; w++) c += __builtin_popcountll(bits[w]);
    return c;
}

void run_bitwise_sa_search(
    int N, int q, int M, int L_cnt, int use_2d, int n2d,
    const uint8_t *res,
    const uint16_t *m2d,
    int init_mode,          /* 0=random, 1=seed_exact, 2=seed_plus_perturb */
    const uint16_t *seed_J,
    int n_perturb,
    int n_threads,
    int64_t steps_per_thread,
    int n_cycles,
    int K_cand,
    int w2d_lo,
    int w2d_hi,
    double T_hi_lo,
    double T_hi_hi,
    double T_lo_lo,
    double T_lo_hi,
    uint64_t base_seed,
    int stop_on_zero,
    /* outputs */
    int64_t *best_E_tot_out,
    int64_t *best_E_line_out,
    int64_t *best_E_2d_out,
    uint16_t *best_J_out,
    int *hits_zero_out,
    int64_t *total_steps_out,
    int *drift_err_out,
    int64_t *thread_E_line_out,
    int64_t *thread_E_2d_out
) {
    int tgt_line = M / q;
    int tgt_2d = (use_2d ? (M / 49) : 0);
    int nwords = (N + 63) >> 6;
    volatile int found_flag = 0;
    int64_t global_best_tot = (int64_t)1 << 60;
    int64_t global_best_line = (int64_t)1 << 60;
    int64_t global_best_2d = (int64_t)1 << 60;
    int hits_zero = 0;
    int drift_err = 0;
    int64_t total_steps = 0;

    omp_set_num_threads(n_threads);

    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        uint64_t rng = base_seed + (uint64_t)(tid + 1) * 0xD1B54A32D192ED03ULL;
        int w2d = use_2d ? ((tid & 1) ? w2d_hi : w2d_lo) : 0;
        double frac_t = (n_threads > 1) ? ((double)tid / (double)(n_threads - 1)) : 0.5;
        double T_hi = T_hi_lo * pow(T_hi_hi / T_hi_lo, frac_t);
        double T_lo = T_lo_lo * pow(T_lo_hi / T_lo_lo, frac_t);
        int64_t cycle_len = steps_per_thread / (int64_t)n_cycles;
        if (cycle_len < 1000) cycle_len = 1000;

        uint64_t bits[64];
        memset(bits, 0, sizeof(bits));
        uint16_t *in_list = (uint16_t *)malloc((size_t)M * sizeof(uint16_t));
        uint16_t *out_list = (uint16_t *)malloc((size_t)(N - M) * sizeof(uint16_t));
        int16_t *loc = (int16_t *)malloc((size_t)N * sizeof(int16_t));
        uint16_t *perm = (uint16_t *)malloc((size_t)N * sizeof(uint16_t));
        int16_t *diff_line = (int16_t *)malloc((size_t)(L_cnt * q) * sizeof(int16_t));
        int16_t *diff_2d = (int16_t *)malloc((size_t)(n2d > 0 ? n2d : 1) * sizeof(int16_t));
        uint16_t *best_local_J = (uint16_t *)malloc((size_t)M * sizeof(uint16_t));
        int *bad_lines = (int *)malloc((size_t)L_cnt * sizeof(int));
        int *bad_2d = (int *)malloc((size_t)(n2d > 0 ? n2d : 1) * sizeof(int));

        /* Initialize membership */
        if (init_mode == 0) {
            for (int i = 0; i < N; i++) perm[i] = (uint16_t)i;
            for (int i = N - 1; i > 0; i--) {
                int j = (int)(splitmix64(&rng) % (uint64_t)(i + 1));
                uint16_t tmp = perm[i]; perm[i] = perm[j]; perm[j] = tmp;
            }
            for (int i = 0; i < M; i++) {
                uint16_t x = perm[i];
                in_list[i] = x; loc[x] = (int16_t)i;
                bits[x >> 6] |= (1ULL << (x & 63));
            }
            for (int i = M; i < N; i++) {
                uint16_t x = perm[i];
                out_list[i - M] = x; loc[x] = (int16_t)(i - M);
            }
        } else {
            for (int i = 0; i < M; i++) {
                uint16_t x = seed_J[i];
                bits[x >> 6] |= (1ULL << (x & 63));
            }
            int ni = 0, no = 0;
            for (int x = 0; x < N; x++) {
                if ((bits[x >> 6] >> (x & 63)) & 1ULL) {
                    in_list[ni] = (uint16_t)x; loc[x] = (int16_t)ni; ni++;
                } else {
                    out_list[no] = (uint16_t)x; loc[x] = (int16_t)no; no++;
                }
            }
            if (init_mode == 2 && n_perturb > 0) {
                for (int p = 0; p < n_perturb; p++) {
                    int io = (int)(splitmix64(&rng) % (uint64_t)M);
                    int ii = (int)(splitmix64(&rng) % (uint64_t)(N - M));
                    uint16_t xo = in_list[io], xi = out_list[ii];
                    bits[xo >> 6] ^= (1ULL << (xo & 63));
                    bits[xi >> 6] ^= (1ULL << (xi & 63));
                    in_list[io] = xi; loc[xi] = (int16_t)io;
                    out_list[ii] = xo; loc[xo] = (int16_t)ii;
                }
            }
        }

        int64_t E_line = 0, E_2d = 0;
        compute_energies_from_bits(
            bits, N, q, L_cnt, use_2d, tgt_line, tgt_2d, n2d,
            res, m2d, diff_line, diff_2d, &E_line, &E_2d
        );
        int64_t E_tot = E_line + (int64_t)w2d * E_2d;
        int64_t best_local_rank = E_line + E_2d * (use_2d ? 4 : 0);
        int64_t best_local_line = E_line;
        int64_t best_local_2d = E_2d;
        memcpy(best_local_J, in_list, (size_t)M * sizeof(uint16_t));

        int64_t my_steps = 0;
        int my_drift = 0;
        int greedy_tail = 50000;
        int64_t total_prop = steps_per_thread + greedy_tail;

        for (int64_t step = 0; step < total_prop; step++) {
            if (stop_on_zero && found_flag) break;
            if (E_line == 0 && E_2d == 0) {
                best_local_rank = 0; best_local_line = 0; best_local_2d = 0;
                memcpy(best_local_J, in_list, (size_t)M * sizeof(uint16_t));
                if (stop_on_zero) found_flag = 1;
                break;
            }
            my_steps++;
            double temp = 0.0;
            if (step < steps_per_thread) {
                double cyc_pos = (double)(step % cycle_len) / (double)cycle_len;
                temp = T_hi * pow(T_lo / T_hi, cyc_pos);
            }

            uint16_t xo = 0, xi = 0;
            int io = 0, ii = 0;
            int64_t best_dE_line = 0, best_dE_2d = 0, best_dE_tot = (int64_t)1 << 60;

            uint64_t rv = splitmix64(&rng) % 100;
            int mode = 0;
            if (rv < 50) mode = 1;           /* violated line directed best-of-K */
            else if (use_2d && rv < 75 && E_2d > 0) mode = 2; /* violated 2D directed best-of-K */
            else mode = 0;                   /* uniform best-of-1 */

            if (mode == 1) {
                int L_pick = 0;
                int found_L = 0;
                for (int tries = 0; tries < 8; tries++) {
                    int Lc = (int)(splitmix64(&rng) % (uint64_t)L_cnt);
                    const int16_t *dl = diff_line + Lc * q;
                    int has_p = 0, has_n = 0;
                    for (int r = 0; r < q; r++) {
                        if (dl[r] > 0) has_p = 1;
                        else if (dl[r] < 0) has_n = 1;
                    }
                    if (has_p && has_n) { L_pick = Lc; found_L = 1; break; }
                }
                if (!found_L) {
                    int nb = 0;
                    for (int Lc = 0; Lc < L_cnt; Lc++) {
                        const int16_t *dl = diff_line + Lc * q;
                        for (int r = 0; r < q; r++) {
                            if (dl[r] != 0) { bad_lines[nb++] = Lc; break; }
                        }
                    }
                    if (nb > 0) {
                        L_pick = bad_lines[splitmix64(&rng) % (uint64_t)nb];
                        found_L = 1;
                    }
                }
                if (found_L) {
                    const int16_t *dl = diff_line + L_pick * q;
                    int r_over = -1, r_under = -1;
                    int max_ov = 0, min_un = 0;
                    for (int r = 0; r < q; r++) {
                        if (dl[r] > max_ov) { max_ov = dl[r]; r_over = r; }
                        if (dl[r] < min_un) { min_un = dl[r]; r_under = r; }
                    }
                    /* Pick x_out in J with residue r_over (up to 16 probes) */
                    io = (int)(splitmix64(&rng) % (uint64_t)M);
                    xo = in_list[io];
                    if (r_over >= 0) {
                        for (int tr = 0; tr < 16; tr++) {
                            int cand_io = (int)(splitmix64(&rng) % (uint64_t)M);
                            uint16_t cx = in_list[cand_io];
                            if (res[(size_t)cx * (size_t)L_cnt + L_pick] == (uint8_t)r_over) {
                                io = cand_io; xo = cx; break;
                            }
                        }
                    }
                    const uint8_t *rxo = res + (size_t)xo * (size_t)L_cnt;
                    const uint16_t *mxo = use_2d ? (m2d + (size_t)xo * 6) : NULL;
                    int kc = (K_cand > 1) ? K_cand : 1;
                    int picked = 0;
                    for (int tr = 0; tr < kc; tr++) {
                        int cand_ii = (int)(splitmix64(&rng) % (uint64_t)(N - M));
                        uint16_t cx = out_list[cand_ii];
                        if (r_under >= 0 && tr < kc - 1) {
                            /* nudge toward r_under */
                            if (res[(size_t)cx * (size_t)L_cnt + L_pick] != (uint8_t)r_under) {
                                int cand_ii2 = (int)(splitmix64(&rng) % (uint64_t)(N - M));
                                uint16_t cx2 = out_list[cand_ii2];
                                if (res[(size_t)cx2 * (size_t)L_cnt + L_pick] == (uint8_t)r_under) {
                                    cand_ii = cand_ii2; cx = cx2;
                                }
                            }
                        }
                        const uint8_t *rxi = res + (size_t)cx * (size_t)L_cnt;
                        int64_t del = 0, de2 = 0;
                        for (int L = 0; L < L_cnt; L++) {
                            int ro = rxo[L], ri = rxi[L];
                            if (ro != ri) {
                                const int16_t *dLp = diff_line + L * q;
                                del += 2 * ((int64_t)dLp[ri] - (int64_t)dLp[ro] + 1);
                            }
                        }
                        if (use_2d) {
                            const uint16_t *mxi = m2d + (size_t)cx * 6;
                            for (int k = 0; k < 6; k++) {
                                int bo = mxo[k], bi = mxi[k];
                                if (bo != bi) {
                                    de2 += 2 * ((int64_t)diff_2d[bi] - (int64_t)diff_2d[bo] + 1);
                                }
                            }
                        }
                        int64_t det = del + (int64_t)w2d * de2;
                        if (!picked || det < best_dE_tot) {
                            picked = 1;
                            best_dE_line = del; best_dE_2d = de2; best_dE_tot = det;
                            ii = cand_ii; xi = cx;
                        }
                    }
                } else {
                    mode = 0;
                }
            } else if (mode == 2) {
                int nb = 0;
                for (int b = 0; b < n2d; b++) {
                    if (diff_2d[b] > 0) bad_2d[nb++] = b;
                }
                int pair_pick = 0;
                int b_over = -1;
                if (nb > 0) {
                    b_over = bad_2d[splitmix64(&rng) % (uint64_t)nb];
                    pair_pick = b_over / 49;
                }
                io = (int)(splitmix64(&rng) % (uint64_t)M);
                xo = in_list[io];
                if (b_over >= 0) {
                    for (int tr = 0; tr < 32; tr++) {
                        int cand_io = (int)(splitmix64(&rng) % (uint64_t)M);
                        uint16_t cx = in_list[cand_io];
                        if (m2d[(size_t)cx * 6 + pair_pick] == (uint16_t)b_over) {
                            io = cand_io; xo = cx; break;
                        }
                    }
                }
                const uint8_t *rxo = res + (size_t)xo * (size_t)L_cnt;
                const uint16_t *mxo = m2d + (size_t)xo * 6;
                int kc = (K_cand > 1) ? K_cand : 1;
                int picked = 0;
                for (int tr = 0; tr < kc; tr++) {
                    int cand_ii = (int)(splitmix64(&rng) % (uint64_t)(N - M));
                    uint16_t cx = out_list[cand_ii];
                    const uint16_t *mxi = m2d + (size_t)cx * 6;
                    /* prefer dropping into an underfull bucket on pair_pick */
                    if (diff_2d[mxi[pair_pick]] >= 0 && tr < kc - 1) {
                        int cand_ii2 = (int)(splitmix64(&rng) % (uint64_t)(N - M));
                        uint16_t cx2 = out_list[cand_ii2];
                        if (diff_2d[m2d[(size_t)cx2 * 6 + pair_pick]] < 0) {
                            cand_ii = cand_ii2; cx = cx2; mxi = m2d + (size_t)cx * 6;
                        }
                    }
                    const uint8_t *rxi = res + (size_t)cx * (size_t)L_cnt;
                    int64_t del = 0, de2 = 0;
                    for (int L = 0; L < L_cnt; L++) {
                        int ro = rxo[L], ri = rxi[L];
                        if (ro != ri) {
                            const int16_t *dLp = diff_line + L * q;
                            del += 2 * ((int64_t)dLp[ri] - (int64_t)dLp[ro] + 1);
                        }
                    }
                    for (int k = 0; k < 6; k++) {
                        int bo = mxo[k], bi = mxi[k];
                        if (bo != bi) {
                            de2 += 2 * ((int64_t)diff_2d[bi] - (int64_t)diff_2d[bo] + 1);
                        }
                    }
                    int64_t det = del + (int64_t)w2d * de2;
                    if (!picked || det < best_dE_tot) {
                        picked = 1;
                        best_dE_line = del; best_dE_2d = de2; best_dE_tot = det;
                        ii = cand_ii; xi = cx;
                    }
                }
            }

            if (mode == 0) {
                io = (int)(splitmix64(&rng) % (uint64_t)M);
                ii = (int)(splitmix64(&rng) % (uint64_t)(N - M));
                xo = in_list[io]; xi = out_list[ii];
                const uint8_t *rxo = res + (size_t)xo * (size_t)L_cnt;
                const uint8_t *rxi = res + (size_t)xi * (size_t)L_cnt;
                int64_t del = 0, de2 = 0;
                for (int L = 0; L < L_cnt; L++) {
                    int ro = rxo[L], ri = rxi[L];
                    if (ro != ri) {
                        const int16_t *dLp = diff_line + L * q;
                        del += 2 * ((int64_t)dLp[ri] - (int64_t)dLp[ro] + 1);
                    }
                }
                if (use_2d) {
                    const uint16_t *mxo = m2d + (size_t)xo * 6;
                    const uint16_t *mxi = m2d + (size_t)xi * 6;
                    for (int k = 0; k < 6; k++) {
                        int bo = mxo[k], bi = mxi[k];
                        if (bo != bi) {
                            de2 += 2 * ((int64_t)diff_2d[bi] - (int64_t)diff_2d[bo] + 1);
                        }
                    }
                }
                best_dE_line = del; best_dE_2d = de2; best_dE_tot = del + (int64_t)w2d * de2;
            }

            int accept = 0;
            if (best_dE_tot <= 0) {
                accept = 1;
            } else if (temp > 0.0) {
                double ex = -(double)best_dE_tot / temp;
                if (ex > -40.0 && u01(&rng) < exp(ex)) accept = 1;
            }

            if (accept) {
                const uint8_t *rxo = res + (size_t)xo * (size_t)L_cnt;
                const uint8_t *rxi = res + (size_t)xi * (size_t)L_cnt;
                for (int L = 0; L < L_cnt; L++) {
                    int ro = rxo[L], ri = rxi[L];
                    if (ro != ri) {
                        diff_line[L * q + ro]--;
                        diff_line[L * q + ri]++;
                    }
                }
                if (use_2d) {
                    const uint16_t *mxo = m2d + (size_t)xo * 6;
                    const uint16_t *mxi = m2d + (size_t)xi * 6;
                    for (int k = 0; k < 6; k++) {
                        int bo = mxo[k], bi = mxi[k];
                        if (bo != bi) {
                            diff_2d[bo]--;
                            diff_2d[bi]++;
                        }
                    }
                }
                bits[xo >> 6] ^= (1ULL << (xo & 63));
                bits[xi >> 6] ^= (1ULL << (xi & 63));
                in_list[io] = xi; loc[xi] = (int16_t)io;
                out_list[ii] = xo; loc[xo] = (int16_t)ii;
                E_line += best_dE_line;
                E_2d += best_dE_2d;
                E_tot += best_dE_tot;

                int64_t rk = E_line + E_2d * (use_2d ? 4 : 0);
                if (rk < best_local_rank || (rk == best_local_rank && E_line < best_local_line)) {
                    best_local_rank = rk;
                    best_local_line = E_line;
                    best_local_2d = E_2d;
                    memcpy(best_local_J, in_list, (size_t)M * sizeof(uint16_t));
                }
            }
        }

        /* Recompute energies from bits[] to prove zero drift */
        int64_t check_line = 0, check_2d = 0;
        compute_energies_from_bits(
            bits, N, q, L_cnt, use_2d, tgt_line, tgt_2d, n2d,
            res, m2d, diff_line, diff_2d, &check_line, &check_2d
        );
        int pc = popcount_bits(bits, nwords);
        if (check_line != E_line || check_2d != E_2d || pc != M) my_drift = 1;

        thread_E_line_out[tid] = best_local_line;
        thread_E_2d_out[tid] = best_local_2d;

        #pragma omp critical
        {
            total_steps += my_steps;
            if (my_drift) drift_err = 1;
            if (best_local_line == 0 && best_local_2d == 0) hits_zero++;
            if (best_local_rank < global_best_tot ||
                (best_local_rank == global_best_tot && best_local_line < global_best_line)) {
                global_best_tot = best_local_rank;
                global_best_line = best_local_line;
                global_best_2d = best_local_2d;
                memcpy(best_J_out, best_local_J, (size_t)M * sizeof(uint16_t));
            }
        }

        free(in_list); free(out_list); free(loc); free(perm);
        free(diff_line); free(diff_2d); free(best_local_J);
        free(bad_lines); free(bad_2d);
    }

    *best_E_tot_out = global_best_tot;
    *best_E_line_out = global_best_line;
    *best_E_2d_out = global_best_2d;
    *hits_zero_out = hits_zero;
    *total_steps_out = total_steps;
    *drift_err_out = drift_err;
}
"""


def compile_c99_lib() -> ctypes.CDLL:
    c_path = HERE / "lib_m66a.c"
    so_path = HERE / "lib_m66a.so"
    c_path.write_text(C_M66A_SRC, encoding="utf-8")
    subprocess.run(
        ["gcc", "-O3", "-march=native", "-fopenmp", "-shared", "-fPIC", str(c_path), "-o", str(so_path), "-lm"],
        check=True,
    )
    lib = ctypes.CDLL(str(so_path))
    lib.run_bitwise_sa_search.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.POINTER(ctypes.c_uint8),
        ctypes.POINTER(ctypes.c_uint16),
        ctypes.c_int,
        ctypes.POINTER(ctypes.c_uint16),
        ctypes.c_int,
        ctypes.c_int,
        ctypes.c_int64,
        ctypes.c_int,
        ctypes.c_int,
        ctypes.c_int,
        ctypes.c_int,
        ctypes.c_double,
        ctypes.c_double,
        ctypes.c_double,
        ctypes.c_double,
        ctypes.c_uint64,
        ctypes.c_int,
        ctypes.POINTER(ctypes.c_int64),
        ctypes.POINTER(ctypes.c_int64),
        ctypes.POINTER(ctypes.c_int64),
        ctypes.POINTER(ctypes.c_uint16),
        ctypes.POINTER(ctypes.c_int),
        ctypes.POINTER(ctypes.c_int64),
        ctypes.POINTER(ctypes.c_int),
        ctypes.POINTER(ctypes.c_int64),
        ctypes.POINTER(ctypes.c_int64),
    ]
    lib.run_bitwise_sa_search.restype = None
    return lib


def lee_val(x: int, q: int) -> int:
    return x if x <= q // 2 else q - x


def is_gal_bad(xi: tuple[int, ...], q: int) -> bool:
    r = q // 2
    for a in range(1, q):
        if all(lee_val((a * c) % q, q) < r for c in xi):
            return True
    return False


def canon_line(xi: tuple[int, ...], q: int) -> tuple[int, ...]:
    for c in xi:
        if c != 0:
            inv = pow(c, q - 2, q)
            return tuple((inv * v) % q for v in xi)
    raise ValueError("zero vector")


def lee_type(xi: tuple[int, ...], q: int) -> tuple[int, ...]:
    return tuple(sorted(lee_val(c, q) for c in xi))


def build_lines_and_tables(q: int, n: int):
    N = q ** n
    seen = set()
    lines = []
    for idx in range(1, N):
        t = idx
        coords = [0] * n
        for j in range(n):
            coords[j] = t % q
            t //= q
        xi = tuple(coords)
        if not is_gal_bad(xi, q):
            continue
        cl = canon_line(xi, q)
        if cl not in seen:
            seen.add(cl)
            lines.append(cl)
    lines.sort()
    L_cnt = len(lines)
    res = np.zeros((N, L_cnt), dtype=np.uint8)
    pts = []
    for idx in range(N):
        t = idx
        coords = [0] * n
        for j in range(n):
            coords[j] = t % q
            t //= q
        pts.append(coords)
        for L_id, xi in enumerate(lines):
            s = 0
            for j in range(n):
                s += xi[j] * coords[j]
            res[idx, L_id] = s % q
    if q == 7 and n == 4:
        pairs = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
        m2d = np.zeros((N, 6), dtype=np.uint16)
        for idx, c in enumerate(pts):
            for k, (a, b) in enumerate(pairs):
                m2d[idx, k] = k * 49 + c[a] * 7 + c[b]
        n2d = 294
    else:
        m2d = np.zeros((1, 1), dtype=np.uint16)
        n2d = 0
    return pts, lines, np.ascontiguousarray(res), np.ascontiguousarray(m2d), n2d


def exact_verify_J(J_list: list[int], q: int, n: int, M: int, lines: list[tuple[int, ...]], use_2d: bool) -> dict:
    assert len(J_list) == M
    assert len(set(J_list)) == M
    tgt_line = M // q
    E_line = 0
    unsat_lines = 0
    max_imbal = 0
    bad_type_counter: Counter[str] = Counter()
    coords_J = []
    for idx in J_list:
        t = idx
        c = [0] * n
        for j in range(n):
            c[j] = t % q
            t //= q
        coords_J.append(c)

    for xi in lines:
        cnt = [0] * q
        for c in coords_J:
            s = 0
            for j in range(n):
                s += xi[j] * c[j]
            cnt[s % q] += 1
        line_e = 0
        for r in range(q):
            d = cnt[r] - tgt_line
            line_e += d * d
            if abs(d) > max_imbal:
                max_imbal = abs(d)
        if line_e > 0:
            unsat_lines += 1
            lt = str(lee_type(xi, q))
            bad_type_counter[lt] += 1
        E_line += line_e

    E_2d = 0
    unsat_2d = 0
    if use_2d:
        tgt_2d = M // 49
        pairs = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
        for a, b in pairs:
            cnt2 = [0] * 49
            for c in coords_J:
                cnt2[c[a] * 7 + c[b]] += 1
            for v in cnt2:
                d = v - tgt_2d
                if d != 0:
                    unsat_2d += 1
                E_2d += d * d

    return {
        "M": M,
        "E_line": int(E_line),
        "E_2d": int(E_2d),
        "unsat_lines": int(unsat_lines),
        "total_lines": len(lines),
        "unsat_2d": int(unsat_2d),
        "max_line_imbal": int(max_imbal),
        "bad_line_lee_types": dict(bad_type_counter.most_common(12)),
    }


def pure_py_mu_c5_3(J_list: list[int]) -> tuple[float, float]:
    q, n = 5, 3
    N = 125
    u = np.zeros((5, 5, 5), dtype=np.complex128)
    invM = 1.0 / len(J_list)
    for idx in J_list:
        i0 = idx % 5
        i1 = (idx // 5) % 5
        i2 = idx // 25
        u[i0, i1, i2] = invM
    uhat = np.fft.fftn(u)
    u1 = 1.0 / (2.0 * math.cos(math.pi / 5.0))
    ck = [2.0 * math.cos(2.0 * math.pi * k / 5.0) for k in range(5)]
    lk = [1.0 + u1 * ck[k] for k in range(5)]
    sk = [(u1 * ck[k] / lk[k]) if lee_val(k, 5) < 2 else 0.0 for k in range(5)]
    a_val = 0.0
    d_val = 0.0
    max_gal = 0.0
    for i0 in range(5):
        for i1 in range(5):
            for i2 in range(5):
                p2 = float(uhat[i0, i1, i2].real ** 2 + uhat[i0, i1, i2].imag ** 2)
                if (i0, i1, i2) != (0, 0, 0) and is_gal_bad((i0, i1, i2), 5):
                    mag = math.sqrt(p2)
                    if mag > max_gal:
                        max_gal = mag
                nn = 0
                prod = 1.0
                ss = 0.0
                for xi in (i0, i1, i2):
                    if lee_val(xi, 5) == 2:
                        nn += 1
                    else:
                        prod *= lk[xi]
                        ss += sk[xi]
                hL = prod if nn == 0 else 0.0
                hD = (prod * ss) if nn == 0 else (-prod if nn == 1 else 0.0)
                a_val += p2 * hL / N
                d_val += p2 * hD / N
    return float(d_val / (n * a_val)), float(max_gal)


def pure_py_mu_c7_4(J_list: list[int]) -> tuple[float, float]:
    q, n = 7, 4
    N = 2401
    u = np.zeros((7, 7, 7, 7), dtype=np.complex128)
    invM = 1.0 / len(J_list)
    for idx in J_list:
        t = idx
        i0 = t % 7; t //= 7
        i1 = t % 7; t //= 7
        i2 = t % 7; t //= 7
        i3 = t
        u[i0, i1, i2, i3] = invM
    uhat = np.fft.fftn(u)
    u1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    ck = [2.0 * math.cos(2.0 * math.pi * k / 7.0) for k in range(7)]
    lk = [1.0 + u1 * ck[k] for k in range(7)]
    sk = [(u1 * ck[k] / lk[k]) if lee_val(k, 7) < 3 else 0.0 for k in range(7)]
    a_val = 0.0
    d_val = 0.0
    max_gal = 0.0
    for i0 in range(7):
        for i1 in range(7):
            for i2 in range(7):
                for i3 in range(7):
                    p2 = float(uhat[i0, i1, i2, i3].real ** 2 + uhat[i0, i1, i2, i3].imag ** 2)
                    if (i0, i1, i2, i3) != (0, 0, 0, 0) and is_gal_bad((i0, i1, i2, i3), 7):
                        mag = math.sqrt(p2)
                        if mag > max_gal:
                            max_gal = mag
                    nn = 0
                    prod = 1.0
                    ss = 0.0
                    for xi in (i0, i1, i2, i3):
                        if lee_val(xi, 7) == 3:
                            nn += 1
                        else:
                            prod *= lk[xi]
                            ss += sk[xi]
                    hL = prod if nn == 0 else 0.0
                    hD = (prod * ss) if nn == 0 else (-prod if nn == 1 else 0.0)
                    a_val += p2 * hL / N
                    d_val += p2 * hD / N
    return float(d_val / (n * a_val)), float(max_gal)


def make_oa_seed_c7_4(k_cosets: int) -> np.ndarray:
    """Build exact OA(49*k, 4, 7, 2) via k disjoint cosets of {(u, v, u+v, u+2v)}."""
    J = []
    for s in range(k_cosets):
        for u in range(7):
            for v in range(7):
                c0 = u
                c1 = v
                c2 = (u + v) % 7
                c3 = (u + 2 * v + s) % 7
                J.append(c0 + 7 * (c1 + 7 * (c2 + 7 * c3)))
    assert len(J) == 49 * k_cosets
    assert len(set(J)) == 49 * k_cosets
    return np.array(J, dtype=np.uint16)


def make_hp_v1_seed_c7_4() -> np.ndarray:
    """H^perp x V_1 = {(x0,x1,x2,x3) : x0 + 2*x1 + 3*x2 === 0 mod 7} (343 pts)."""
    J = []
    for x0 in range(7):
        for x1 in range(7):
            for x2 in range(7):
                if (x0 + 2 * x1 + 3 * x2) % 7 == 0:
                    for x3 in range(7):
                        J.append(x0 + 7 * (x1 + 7 * (x2 + 7 * x3)))
    assert len(J) == 343
    return np.array(J, dtype=np.uint16)


def run_case(
    lib: ctypes.CDLL,
    name: str,
    q: int,
    n: int,
    M: int,
    lines: list[tuple[int, ...]],
    res: np.ndarray,
    m2d: np.ndarray,
    use_2d: int,
    n2d: int,
    init_mode: int,
    seed_arr: np.ndarray,
    n_perturb: int,
    n_threads: int,
    steps_per_thread: int,
    n_cycles: int,
    K_cand: int,
    w2d_lo: int,
    w2d_hi: int,
    T_hi_lo: float,
    T_hi_hi: float,
    T_lo_lo: float,
    T_lo_hi: float,
    base_seed: int,
    stop_on_zero: int,
) -> dict:
    N = q ** n
    L_cnt = len(lines)
    best_E_tot = ctypes.c_int64(0)
    best_E_line = ctypes.c_int64(0)
    best_E_2d = ctypes.c_int64(0)
    best_J = np.zeros(M, dtype=np.uint16)
    hits_zero = ctypes.c_int(0)
    total_steps = ctypes.c_int64(0)
    drift_err = ctypes.c_int(0)
    t_E_line = np.zeros(n_threads, dtype=np.int64)
    t_E_2d = np.zeros(n_threads, dtype=np.int64)

    t0 = time.perf_counter()
    lib.run_bitwise_sa_search(
        N, q, M, L_cnt, use_2d, n2d,
        res.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
        m2d.ctypes.data_as(ctypes.POINTER(ctypes.c_uint16)),
        init_mode,
        seed_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_uint16)),
        n_perturb,
        n_threads,
        steps_per_thread,
        n_cycles,
        K_cand,
        w2d_lo,
        w2d_hi,
        T_hi_lo,
        T_hi_hi,
        T_lo_lo,
        T_lo_hi,
        base_seed,
        stop_on_zero,
        ctypes.byref(best_E_tot),
        ctypes.byref(best_E_line),
        ctypes.byref(best_E_2d),
        best_J.ctypes.data_as(ctypes.POINTER(ctypes.c_uint16)),
        ctypes.byref(hits_zero),
        ctypes.byref(total_steps),
        ctypes.byref(drift_err),
        t_E_line.ctypes.data_as(ctypes.POINTER(ctypes.c_int64)),
        t_E_2d.ctypes.data_as(ctypes.POINTER(ctypes.c_int64)),
    )
    elapsed = time.perf_counter() - t0
    assert drift_err.value == 0, f"ENERGY DRIFT in {name}!"

    J_list = sorted(int(x) for x in best_J.tolist())
    v = exact_verify_J(J_list, q, n, M, lines, bool(use_2d))
    assert v["E_line"] == best_E_line.value, f"E_line mismatch {v['E_line']} vs {best_E_line.value}"
    assert v["E_2d"] == best_E_2d.value, f"E_2d mismatch {v['E_2d']} vs {best_E_2d.value}"

    rec = {
        "name": name,
        "q": q,
        "n": n,
        "M": M,
        "init_mode": init_mode,
        "n_perturb": n_perturb,
        "n_threads": n_threads,
        "steps_per_thread": int(steps_per_thread),
        "total_steps": int(total_steps.value),
        "steps_per_sec": round(float(total_steps.value) / max(elapsed, 1e-6), 1),
        "elapsed_s": round(elapsed, 3),
        "hits_zero": int(hits_zero.value),
        "drift_err": int(drift_err.value),
        "verify": v,
        "thread_E_line_min": int(t_E_line.min()),
        "thread_E_line_med": int(np.median(t_E_line)),
        "thread_E_line_max": int(t_E_line.max()),
        "thread_E_2d_min": int(t_E_2d.min()),
    }
    if v["E_line"] == 0:
        if q == 5 and n == 3:
            mu, gal = pure_py_mu_c5_3(J_list)
        elif q == 7 and n == 4:
            mu, gal = pure_py_mu_c7_4(J_list)
        else:
            mu, gal = None, None
        rec["mu_exact"] = mu
        rec["gal_err_dft"] = gal
        rec["solution_J"] = J_list
    print(
        f"[{name}] M={M} hits0={rec['hits_zero']}/{n_threads} "
        f"E_line={v['E_line']} E_2d={v['E_2d']} unsat={v['unsat_lines']}/{v['total_lines']} "
        f"steps={rec['total_steps']} ({rec['steps_per_sec']/1e6:.2f}M/s) t={elapsed:.2f}s"
        + (f" mu={rec['mu_exact']:.8f} gal={rec['gal_err_dft']:.2e}" if "mu_exact" in rec else ""),
        flush=True,
    )
    return rec


def main() -> None:
    t_all = time.perf_counter()
    ast_res = self_ast_check(Path(__file__).resolve())
    print(f"[AST] {ast_res}", flush=True)
    lib = compile_c99_lib()

    pts5, lines5, res5, m2d5, n2d5 = build_lines_and_tables(5, 3)
    assert len(lines5) == 13, f"expected 13 lines on C_5^3, got {len(lines5)}"
    pts7, lines7, res7, m2d7, n2d7 = build_lines_and_tables(7, 4)
    assert len(lines7) == 272, f"expected 272 lines on C_7^4, got {len(lines7)}"

    dummy_seed = np.zeros(1, dtype=np.uint16)
    seed_hp_v1 = make_hp_v1_seed_c7_4()
    seed_oa_5 = make_oa_seed_c7_4(5)
    seed_oa_6 = make_oa_seed_c7_4(6)
    seed_oa_7 = make_oa_seed_c7_4(7)

    # Quick sanity check on seeds
    hp_v = exact_verify_J(seed_hp_v1.tolist(), 7, 4, 343, lines7, True)
    oa5_v = exact_verify_J(seed_oa_5.tolist(), 7, 4, 245, lines7, True)
    oa6_v = exact_verify_J(seed_oa_6.tolist(), 7, 4, 294, lines7, True)
    oa7_v = exact_verify_J(seed_oa_7.tolist(), 7, 4, 343, lines7, True)
    assert hp_v["E_line"] == 0 and hp_v["E_2d"] == 0
    assert oa5_v["E_2d"] == 0 and oa6_v["E_2d"] == 0 and oa7_v["E_2d"] == 0
    print(f"[Seeds] hp_v1 E={hp_v['E_line']}/{hp_v['E_2d']} | oa5 E={oa5_v['E_line']}/{oa5_v['E_2d']} | oa6 E={oa6_v['E_line']}/{oa6_v['E_2d']} | oa7 E={oa7_v['E_line']}/{oa7_v['E_2d']}", flush=True)

    runs = []
    # Calibration 1: C_5^3 (13 lines, no 2D)
    runs.append(run_case(lib, "cal_c5_3_M25_cold", 5, 3, 25, lines5, res5, m2d5, 0, n2d5, 0, dummy_seed, 0, 32, 500_000, 4, 16, 0, 0, 4.0, 20.0, 0.05, 0.3, 1001, 0))
    runs.append(run_case(lib, "cal_c5_3_M20_cold", 5, 3, 20, lines5, res5, m2d5, 0, n2d5, 0, dummy_seed, 0, 32, 500_000, 4, 16, 0, 0, 4.0, 20.0, 0.05, 0.3, 1002, 0))
    runs.append(run_case(lib, "cal_c5_3_M15_cold", 5, 3, 15, lines5, res5, m2d5, 0, n2d5, 0, dummy_seed, 0, 32, 500_000, 4, 16, 0, 0, 4.0, 20.0, 0.05, 0.3, 1003, 0))

    # Calibration 2: C_7^4 M=343 (cold + perturbed H^perp x V_1 + OA(343) seeded)
    runs.append(run_case(lib, "cal_c7_4_M343_cold", 7, 4, 343, lines7, res7, m2d7, 1, n2d7, 0, dummy_seed, 0, 32, 2_000_000, 4, 16, 2, 8, 8.0, 45.0, 0.05, 0.4, 2001, 0))
    runs.append(run_case(lib, "cal_c7_4_M343_perturb100", 7, 4, 343, lines7, res7, m2d7, 1, n2d7, 2, seed_hp_v1, 100, 32, 1_500_000, 4, 16, 2, 8, 8.0, 40.0, 0.05, 0.4, 2002, 0))
    runs.append(run_case(lib, "cal_c7_4_M343_oa_seed", 7, 4, 343, lines7, res7, m2d7, 1, n2d7, 1, seed_oa_7, 0, 32, 1_500_000, 4, 16, 2, 8, 8.0, 40.0, 0.05, 0.4, 2003, 0))

    # Main targets: C_7^4 M=245 and M=294 (cold + OA-seeded with E_2d === 0 at step 0)
    runs.append(run_case(lib, "main_c7_4_M245_cold", 7, 4, 245, lines7, res7, m2d7, 1, n2d7, 0, dummy_seed, 0, 32, 3_000_000, 4, 16, 2, 8, 8.0, 45.0, 0.05, 0.4, 3001, 1))
    runs.append(run_case(lib, "main_c7_4_M245_oa_seed", 7, 4, 245, lines7, res7, m2d7, 1, n2d7, 1, seed_oa_5, 0, 32, 3_000_000, 4, 16, 2, 8, 8.0, 45.0, 0.05, 0.4, 3002, 1))
    runs.append(run_case(lib, "main_c7_4_M294_cold", 7, 4, 294, lines7, res7, m2d7, 1, n2d7, 0, dummy_seed, 0, 32, 3_000_000, 4, 16, 2, 8, 8.0, 45.0, 0.05, 0.4, 4001, 1))
    runs.append(run_case(lib, "main_c7_4_M294_oa_seed", 7, 4, 294, lines7, res7, m2d7, 1, n2d7, 1, seed_oa_6, 0, 32, 3_000_000, 4, 16, 2, 8, 8.0, 45.0, 0.05, 0.4, 4002, 1))

    # Also test relaxed line-only (use_2d=0) at M=245, 294? Wait: exact 2D marginals are implied by Galois-bad wt<=2 lines, so keeping use_2d=1 is exact.
    cal_c5_ok = (runs[0]["verify"]["E_line"] == 0) and (runs[1]["verify"]["E_line"] > 0) and (runs[2]["verify"]["E_line"] > 0)
    cal_c7_cold_ok = (runs[3]["verify"]["E_line"] == 0 and runs[3]["verify"]["E_2d"] == 0)
    cal_c7_pert_ok = (runs[4]["verify"]["E_line"] == 0 and runs[4]["verify"]["E_2d"] == 0)
    cal_c7_oa_ok = (runs[5]["verify"]["E_line"] == 0 and runs[5]["verify"]["E_2d"] == 0)

    out = {
        "campaign": "move66_66a_c99_bitwise_hyperplane_search",
        "ast_check": ast_res,
        "line_counts": {"C_5^3": len(lines5), "C_7^4": len(lines7)},
        "seed_checks": {"hp_v1": hp_v, "oa_5": oa5_v, "oa_6": oa6_v, "oa_7": oa7_v},
        "calibration": {
            "c5_3_exact_ok": cal_c5_ok,
            "c7_4_M343_cold_hit0": cal_c7_cold_ok,
            "c7_4_M343_perturb100_hit0": cal_c7_pert_ok,
            "c7_4_M343_oa_seed_hit0": cal_c7_oa_ok,
        },
        "runs": runs,
        "total_elapsed_s": round(time.perf_counter() - t_all, 3),
    }
    OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"[DONE] wrote {OUT_PATH} ({OUT_PATH.stat().st_size} B) in {out['total_elapsed_s']}s", flush=True)


if __name__ == "__main__":
    main()
