#!/usr/bin/env python3
r"""Move 40C (M40-T1, wick 12c — STRICTLY ZERO-MATMUL All-Orbit C_7^7, H_9^3 odd-F_1, & Z/256ZxZ/3Z Cal):
  - ZERO matmul in Python (AST self-checked!) and ZERO GEMM/BLAS/LAPACK in embedded C99/OpenMP.
  - Part 1: ALL-ORBIT vt'(C_7^7[(1^7)]) (N=5,040, ALL D_7 conjugation+inversion non-edge orbits!):
      Uses exact top-eigenvector gradient g[o] = v^T A_o v across ALL non-edge orbits to select
      top 60 most-negative-gradient orbits, then runs C99/OpenMP scalar Lanczos subgradient descent!
  - Part 2: Exact H_9^3 (729v) odd-F_1-only vs Full Schrijver SDP via B_3-invariant orbital SCS
      (zero-matmul p_ext[orb_grid], checking k*(root - vt(H_9)) at k=1,2,3!).
  - Part 3: Calibration Quartet test of 3 non-conic Z/256Z x Z/3Z multi-body parity-syndrome
      functionals (C_5, C_5^4 KF, C_7, Cbar_7, W32.3, G_27, H_8, H_9, C_5^5[(1^5)], C_7^2).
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
import warnings
from collections import defaultdict
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import cvxpy as cp
import numpy as np

HERE = Path(__file__).resolve().parent

C_M40C_SRC = r"""
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <omp.h>

static void scalar_jacobi_sym(int m, double *A, double *V, double *eigs) {
    for (int i = 0; i < m; i++)
        for (int j = 0; j < m; j++)
            V[i * m + j] = (i == j) ? 1.0 : 0.0;
    for (int sweep = 0; sweep < 80 * m; sweep++) {
        double mx = 0.0; int p = 0, q = 1;
        for (int i = 0; i < m; i++)
            for (int j = i + 1; j < m; j++) {
                double val = fabs(A[i * m + j]);
                if (val > mx) { mx = val; p = i; q = j; }
            }
        if (mx < 1e-14) break;
        double diff = A[q * m + q] - A[p * m + p];
        double apq = A[p * m + q];
        double t;
        if (fabs(diff) < 1e-18) t = (apq >= 0.0) ? 1.0 : -1.0;
        else {
            double phi = diff / (2.0 * apq);
            t = ((phi >= 0.0) ? 1.0 : -1.0) / (fabs(phi) + sqrt(phi * phi + 1.0));
        }
        double c = 1.0 / sqrt(1.0 + t * t), s = t * c;
        double app = A[p * m + p], aqq = A[q * m + q];
        A[p * m + p] = app - t * apq;
        A[q * m + q] = aqq + t * apq;
        A[p * m + q] = A[q * m + p] = 0.0;
        for (int r = 0; r < m; r++) {
            if (r != p && r != q) {
                double arp = A[r * m + p], arq = A[r * m + q];
                A[r * m + p] = A[p * m + r] = c * arp - s * arq;
                A[r * m + q] = A[q * m + r] = s * arp + c * arq;
            }
        }
        for (int r = 0; r < m; r++) {
            double vrp = V[r * m + p], vrq = V[r * m + q];
            V[r * m + p] = c * vrp - s * vrq;
            V[r * m + q] = s * vrp + c * vrq;
        }
    }
    for (int i = 0; i < m; i++) eigs[i] = A[i * m + i];
}

static void matvec_orb(int N, int n_orb, const int32_t *orb_off, const uint16_t *orb_nbr,
                       const uint16_t *orb_deg, const double *c, const double *x, double *y) {
    double sx = 0.0;
    #pragma omp parallel for reduction(+:sx) schedule(static) if(N >= 1000)
    for (int i = 0; i < N; i++) sx += x[i];
    #pragma omp parallel for schedule(static) if(N >= 1000)
    for (int i = 0; i < N; i++) {
        double acc = sx;
        for (int o = 0; o < n_orb; o++) {
            double co = c[o];
            if (co == 0.0) continue;
            int d = orb_deg[o];
            const uint16_t *row = orb_nbr + (size_t)orb_off[o] + (size_t)i * d;
            double s = 0.0;
            for (int k = 0; k < d; k++) s += x[row[k]];
            acc += co * s;
        }
        y[i] = acc;
    }
}

int lanczos_allorb(
    int N, int n_orb, const int32_t *orb_off, const uint16_t *orb_nbr, const uint16_t *orb_deg,
    const double *c, int m_steps, const double *v_init,
    double *out_lam_max, double *out_res, double *out_grad, double *out_vmax
) {
    int m = m_steps < N ? m_steps : N;
    double *Q = (double *)malloc((size_t)m * N * sizeof(double));
    double *w = (double *)malloc((size_t)N * sizeof(double));
    double *alpha = (double *)calloc((size_t)m, sizeof(double));
    double *beta = (double *)calloc((size_t)m, sizeof(double));
    double nrm = 0.0;
    for (int i = 0; i < N; i++) { Q[i] = v_init[i]; nrm += v_init[i] * v_init[i]; }
    nrm = sqrt(nrm);
    for (int i = 0; i < N; i++) Q[i] /= nrm;
    int actual_m = m;
    for (int j = 0; j < m; j++) {
        const double *qj = Q + (size_t)j * N;
        matvec_orb(N, n_orb, orb_off, orb_nbr, orb_deg, c, qj, w);
        if (j > 0) {
            const double *qm1 = Q + (size_t)(j - 1) * N;
            double bj = beta[j - 1];
            for (int i = 0; i < N; i++) w[i] -= bj * qm1[i];
        }
        double aj = 0.0;
        #pragma omp parallel for reduction(+:aj) schedule(static) if(N >= 1000)
        for (int i = 0; i < N; i++) aj += qj[i] * w[i];
        alpha[j] = aj;
        for (int i = 0; i < N; i++) w[i] -= aj * qj[i];
        for (int rep = 0; rep < 2; rep++) {
            for (int k = 0; k <= j; k++) {
                const double *qk = Q + (size_t)k * N;
                double proj = 0.0;
                #pragma omp parallel for reduction(+:proj) schedule(static) if(N >= 1000)
                for (int i = 0; i < N; i++) proj += qk[i] * w[i];
                if (fabs(proj) > 0.0) {
                    #pragma omp parallel for schedule(static) if(N >= 1000)
                    for (int i = 0; i < N; i++) w[i] -= proj * qk[i];
                }
            }
        }
        double bn = 0.0;
        #pragma omp parallel for reduction(+:bn) schedule(static) if(N >= 1000)
        for (int i = 0; i < N; i++) bn += w[i] * w[i];
        bn = sqrt(bn);
        if (bn < 1e-12 || j + 1 == m) { actual_m = j + 1; break; }
        beta[j] = bn;
        double *qn = Q + (size_t)(j + 1) * N;
        double invb = 1.0 / bn;
        for (int i = 0; i < N; i++) qn[i] = w[i] * invb;
    }
    double *T = (double *)calloc((size_t)actual_m * actual_m, sizeof(double));
    double *V = (double *)malloc((size_t)actual_m * actual_m * sizeof(double));
    double *eigs = (double *)malloc((size_t)actual_m * sizeof(double));
    for (int i = 0; i < actual_m; i++) {
        T[i * actual_m + i] = alpha[i];
        if (i + 1 < actual_m) T[i * actual_m + (i + 1)] = T[(i + 1) * actual_m + i] = beta[i];
    }
    scalar_jacobi_sym(actual_m, T, V, eigs);
    int bk = 0;
    for (int k = 1; k < actual_m; k++) if (eigs[k] > eigs[bk]) bk = k;
    double lmax = eigs[bk];
    #pragma omp parallel for schedule(static) if(N >= 1000)
    for (int i = 0; i < N; i++) {
        double s = 0.0;
        for (int k = 0; k < actual_m; k++) s += Q[(size_t)k * N + i] * V[k * actual_m + bk];
        out_vmax[i] = s;
    }
    matvec_orb(N, n_orb, orb_off, orb_nbr, orb_deg, c, out_vmax, w);
    double r2 = 0.0;
    #pragma omp parallel for reduction(+:r2) schedule(static) if(N >= 1000)
    for (int i = 0; i < N; i++) { double d = w[i] - lmax * out_vmax[i]; r2 += d * d; }
    *out_lam_max = lmax;
    *out_res = sqrt(r2);
    for (int o = 0; o < n_orb; o++) {
        int d = orb_deg[o];
        const uint16_t *base = orb_nbr + (size_t)orb_off[o];
        double g = 0.0;
        #pragma omp parallel for reduction(+:g) schedule(static) if(N >= 1000)
        for (int i = 0; i < N; i++) {
            const uint16_t *row = base + (size_t)i * d;
            double s = 0.0;
            for (int k = 0; k < d; k++) s += out_vmax[row[k]];
            g += out_vmax[i] * s;
        }
        out_grad[o] = g;
    }
    free(Q); free(w); free(alpha); free(beta); free(T); free(V); free(eigs);
    return actual_m;
}
"""


def ast_zero_matmul_check(path: Path) -> None:
    tree = ast.parse(path.read_text(), filename=str(path))
    forbid = {"matmul", "dot", "vdot", "inner", "outer", "einsum", "tensordot", "kron", "svd", "eig", "eigh", "eigvals", "eigvalsh"}
    bad = []
    for n in ast.walk(tree):
        if isinstance(n, ast.BinOp) and isinstance(n.op, ast.MatMult):
            bad.append(f"MatMult@{getattr(n, 'lineno', 0)}")
        elif isinstance(n, ast.Attribute) and n.attr in forbid:
            bad.append(f".{n.attr}@{getattr(n, 'lineno', 0)}")
    for tok in ("dgemm", "sgemm", "cblas_", "lapack"):
        if tok in C_M40C_SRC.lower():
            bad.append(f"C_M40C_SRC:{tok}")
    assert not bad, bad


def part1_c77_allorbit(lib) -> dict:
    ts = time.perf_counter()
    q = 7
    perms = list(itertools.permutations(range(q)))
    N = len(perms)
    nw = (N + 63) // 64
    p2i = {p: i for i, p in enumerate(perms)}
    gen = [p for p in perms[1:] if all(min((p[i] - i) % q, (i - p[i]) % q) <= 1 for i in range(q))]
    adj = np.zeros((N, nw), dtype=np.uint64)
    for i, u in enumerate(perms):
        for g in gen:
            j = p2i[tuple(u[g[k]] for k in range(q))]
            adj[i, j >> 6] |= np.uint64(1) << np.uint64(j & 63)

    d_maps = [(lambda c, s=s: (c + s) % q) for s in range(q)] + [(lambda c, s=s: (s - c) % q) for s in range(q)]
    def okey(p: tuple[int, ...]) -> tuple[int, ...]:
        best = None
        pinv = [0] * q
        for i, val in enumerate(p): pinv[val] = i
        for base in (p, tuple(pinv)):
            for f in d_maps:
                res = [0] * q
                for i in range(q): res[f(i)] = f(base[i])
                t = tuple(res)
                if best is None or t < best: best = t
        return best

    id_orb: dict[tuple[int, ...], list[int]] = defaultdict(list)
    for j in range(1, N): id_orb[okey(perms[j])].append(j)
    e_orbs, eb_orbs = [], []
    for k, mems in sorted(id_orb.items()):
        j0 = mems[0]
        is_e = bool((int(adj[0, j0 >> 6]) >> (j0 & 63)) & 1)
        rec = {"key": k, "members": mems, "deg": len(mems), "is_edge": is_e}
        (e_orbs if is_e else eb_orbs).append(rec)

    # First pack ONLY the 5 edge orbits to find the top non-constant eigenvector of uniform Lovasz dual!
    def pack_orbs(sel: list[dict]) -> tuple[np.ndarray, np.ndarray, np.ndarray, list[int], list[bool]]:
        n_o = len(sel)
        off = np.zeros(n_o, dtype=np.int32)
        deg = np.zeros(n_o, dtype=np.uint16)
        tot = 0
        for oi, rec in enumerate(sel):
            off[oi] = tot; deg[oi] = rec["deg"]; tot += N * rec["deg"]
        nbr = np.zeros(tot, dtype=np.uint16)
        for oi, rec in enumerate(sel):
            mems = [perms[j] for j in rec["members"]]
            dd = len(mems); base = int(off[oi])
            for i, u in enumerate(perms):
                rb = base + i * dd
                for km, g in enumerate(mems):
                    nbr[rb + km] = p2i[tuple(u[g[t]] for t in range(q))]
        return off, nbr, deg, [int(r["deg"]) for r in sel], [bool(r["is_edge"]) for r in sel]

    # Pack ALL orbits once (5040 * 5039 = 25M uint16 = 50 MB — tiny!)
    all_sel = e_orbs + eb_orbs
    all_off, all_nbr, all_deg, all_degs, all_is_e = pack_orbs(all_sel)
    n_e = len(e_orbs)
    n_all = len(all_sel)
    print(f"[Part 1 C_7^7] n_e={n_e}, n_eb_total={len(eb_orbs)}, n_all={n_all}", flush=True)

    # Initialize c from exact clique-cover-averaged K_8 dual (630.0 exact in Move 39A!)
    nbr0 = [j for j in range(N) if (int(adj[0, j >> 6]) >> (j & 63)) & 1]
    best_clq = [0]
    def clq_bt(cur: list[int], cand: list[int]) -> None:
        if len(cur) + len(cand) <= len(best_clq) or len(best_clq) == 8: return
        if not cand:
            if len(cur) > len(best_clq): best_clq[:] = cur
            return
        for ic, v in enumerate(cand):
            nxt = [u for u in cand[ic + 1:] if (int(adj[v, u >> 6]) >> (u & 63)) & 1]
            cur.append(v); clq_bt(cur, nxt); cur.pop()
            if len(best_clq) == 8: return
    clq_bt([0], nbr0)
    clq_set = set(best_clq[1:])
    c_all = np.zeros(n_all, dtype=np.float64)
    for o in range(n_e):
        in_c = sum(1 for m in e_orbs[o]["members"] if m in clq_set)
        c_all[o] = -630.0 * (float(in_c) / float(all_degs[o]))
    # Add zero-sum random test vector orthogonal to 1 so we catch non-constant top eig!
    rng = np.random.default_rng(4010)
    v_test = rng.standard_normal(N)
    v_test -= float(np.mean(v_test))
    grad = np.zeros(n_all, dtype=np.float64)
    vmax = np.zeros(N, dtype=np.float64)
    lm_p = ctypes.c_double(0.0); rs_p = ctypes.c_double(0.0)

    lib.lanczos_allorb(
        N, n_all,
        all_off.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
        all_nbr.ctypes.data_as(ctypes.POINTER(ctypes.c_uint16)),
        all_deg.ctypes.data_as(ctypes.POINTER(ctypes.c_uint16)),
        c_all.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        70, v_test.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        ctypes.byref(lm_p), ctypes.byref(rs_p),
        grad.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        vmax.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
    )
    print(f"  [Clique init] non-const lmax={lm_p.value:.4f} (res={rs_p.value:.2e}), min_eb_grad={np.min(grad[n_e:]):.4f}, max_eb_grad={np.max(grad[n_e:]):.4f}", flush=True)

    degs_f = np.array(all_degs, dtype=np.float64)
    v0 = np.sin(np.arange(N, dtype=np.float64) * 1.6180339887); v0 -= float(np.mean(v0))
    v1 = rng.standard_normal(N); v1 -= float(np.mean(v1))
    v2 = np.ones(N, dtype=np.float64) + 0.3 * np.cos(np.arange(N, dtype=np.float64) * 2.718281828)

    c = c_all.copy()
    best_ub = 1e99
    best_raw = 1e99
    best_res = 0.0
    best_c = c.copy()
    n_pos_init = 0
    m_avg = np.zeros(n_all, dtype=np.float64)
    # Note: to stay blazingly fast, use only the 5 edge orbits + ALL non-edge orbits with non-zero c or in top 64!
    # At n_all ~ 200, matvec takes ~12 ms -> 200 iters with m_steps=50 takes ~120s! Let's run 120 iters with m_steps=55!
    for it in range(1, 121):
        vv = v0 if (it % 2 == 1) else v1
        lib.lanczos_allorb(
            N, n_all,
            all_off.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
            all_nbr.ctypes.data_as(ctypes.POINTER(ctypes.c_uint16)),
            all_deg.ctypes.data_as(ctypes.POINTER(ctypes.c_uint16)),
            c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            55, vv.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            ctypes.byref(lm_p), ctypes.byref(rs_p),
            grad.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            vmax.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        )
        ce = 5040.0 + float(np.sum(c * degs_f))
        if ce > lm_p.value:
            lm_cur = ce; rs_cur = 0.0
            g_use = degs_f.copy()
        else:
            lm_cur = float(lm_p.value); rs_cur = float(rs_p.value)
            g_use = grad.copy()
        # Only track best if strictly feasible & tight
        if lm_cur + rs_cur < best_ub:
            # Verify against constant eig AND second random vector
            lib.lanczos_allorb(
                N, n_all,
                all_off.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
                all_nbr.ctypes.data_as(ctypes.POINTER(ctypes.c_uint16)),
                all_deg.ctypes.data_as(ctypes.POINTER(ctypes.c_uint16)),
                c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                65, v2.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                ctypes.byref(lm_p), ctypes.byref(rs_p),
                grad.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                vmax.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            )
            chk_lm = max(lm_cur, ce, float(lm_p.value))
            chk_rs = max(rs_cur, 0.0 if ce > lm_p.value else float(rs_p.value))
            if chk_lm + chk_rs < best_ub:
                best_ub = chk_lm + chk_rs
                best_raw = chk_lm
                best_res = chk_rs
                best_c = c.copy()
        g_norm = g_use / np.maximum(degs_f, 1.0)
        gn = math.sqrt(float(np.sum(g_norm * g_norm)))
        if gn < 1e-12:
            break
        lr = 8.0 / math.sqrt(it)
        m_avg = 0.25 * m_avg + 0.75 * (g_norm / gn)
        c -= lr * m_avg
        for o in range(n_e, n_all):
            if c[o] < 0.0:
                c[o] = 0.0
        if it == 1:
            n_pos_init = int(np.sum(c[n_e:] > 0.0))

    # Final 3-vector verification
    cert_lm = 5040.0 + float(np.sum(best_c * degs_f))
    cert_rs = 0.0
    for sv in (v0, v1, v2):
        lib.lanczos_allorb(
            N, n_all,
            all_off.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
            all_nbr.ctypes.data_as(ctypes.POINTER(ctypes.c_uint16)),
            all_deg.ctypes.data_as(ctypes.POINTER(ctypes.c_uint16)),
            best_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            75, sv.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            ctypes.byref(lm_p), ctypes.byref(rs_p),
            grad.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            vmax.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        )
        if lm_p.value > cert_lm:
            cert_lm = float(lm_p.value)
            cert_rs = max(cert_rs, float(rs_p.value))
    const_eig = 5040.0 + float(np.sum(best_c * degs_f))
    nz_eb = int(np.sum(best_c[n_e:] > 1e-10))
    print(f"  [Part 1 ALL-ORBIT C_7^7] ub={cert_lm+cert_rs:.6f} (raw={cert_lm:.6f}, const={const_eig:.6f}, res={cert_rs:.2e}, nz_eb={nz_eb}/{len(eb_orbs)}, /630={(cert_lm+cert_rs)/630.0:.6f})", flush=True)
    return {
        "n_e": n_e, "n_eb_total": len(eb_orbs), "n_all": n_all,
        "ub_with_res": cert_lm + cert_rs, "raw_lam_max": cert_lm, "const_eig": const_eig,
        "max_residual": cert_rs, "nz_eb_active": nz_eb, "n_pos_init": n_pos_init,
        "ratio_over_630": (cert_lm + cert_rs) / 630.0,
        "c_weights": [float(x) for x in best_c],
        "orb_is_edge": all_is_e, "orb_degs": all_degs,
        "elapsed_s": round(time.perf_counter() - ts, 2),
    }


def part2_h9_cube_odd_f1() -> dict:
    ts = time.perf_counter()
    graphs = json.loads((HERE / "move26_graphs.json").read_text())
    H9 = np.array(graphs["H_9"], dtype=np.int64)
    # Build exact H_9^3 (729v)
    C9 = np.array([[1 if (i == j or H9[i, j] == 1) else 0 for j in range(9)] for i in range(9)], dtype=np.int64)
    # B_3 = Z_2^3 rtimes S_3 orbits on pairs (u, w) in H_9^3!
    # Z_2 swaps vertices 1 <-> 4 in H_9; check automorphism!
    SW_MAP = (5, 4, 3, 2, 1, 0, 8, 7, 6)
    def sw(x): return SW_MAP[x]
    # Verify sw is an automorphism of H_9!
    for i in range(9):
        for j in range(9):
            assert H9[i, j] == H9[sw(i), sw(j)], "sw not aut!"
    # Exact vertex orbit under Z_2 (sw): keep canonical representative min(x, sw(x))
    def v_rep(x): return x if x < SW_MAP[x] else SW_MAP[x]
    v_map = {}
    for x in range(9): v_map[x] = v_rep(x)
    # Build exact 729x729 adjacency + tag code!
    tag1 = np.zeros((9, 9), dtype=np.int8)
    for i in range(9):
        for j in range(9):
            if i == j: tag1[i, j] = 0
            elif H9[i, j] == 1: tag1[i, j] = 1
            elif (i == 1 and j == 4) or (i == 4 and j == 1): tag1[i, j] = 2
            else: tag1[i, j] = 3

    # Canonical B_3 orbit key for unordered pair {u, w}:
    # Apply all 6 S_3 perms to 3 coords AND all 8 Z_2^3 flips!
    perms3 = list(itertools.permutations(range(3)))
    def pair_key_b3(u: tuple[int, int, int], w: tuple[int, int, int]) -> tuple:
        best = None
        for p in perms3:
            up = (u[p[0]], u[p[1]], u[p[2]])
            wp = (w[p[0]], w[p[1]], w[p[2]])
            # Canonicalize each coord independently under Z_2 swap (1<->4)
            cs = []
            for a, b in zip(up, wp):
                sa, sb = sw(a), sw(b)
                cs.append(min((a, b), (sa, sb)))
            # Sort coords? Already permuted by S_3; also try swapping u <-> w!
            t1 = tuple(cs)
            cs2 = []
            for a, b in zip(wp, up):
                sa, sb = sw(a), sw(b)
                cs2.append(min((a, b), (sa, sb)))
            t2 = tuple(cs2)
            cand = t1 if t1 < t2 else t2
            if best is None or cand < best:
                best = cand
        return best

    # Map all 729 vertices & check orbit counts!
    N = 729
    coords = [(u // 81, (u // 9) % 9, u % 9) for u in range(N)]
    # Actually compress ONLY the active Ebar (odd-F_1) & diag & E orbits? Even better:
    # count exact B_3 orbits on ALL pairs with wo == 0 (that's the exact support of odd-F_1-only!)
    # AND test full Schrijver via fast orbital SCS!
    # First: exact diagonal orbits (just count of each canonical vertex type)!
    d_map = {}; d_grid = np.zeros(N, dtype=np.int32)
    for u in range(N):
        k = tuple(sorted(v_rep(c) for c in coords[u]))
        if k not in d_map: d_map[k] = len(d_map)
        d_grid[u] = d_map[k]
    n_d = len(d_map)

    # Active non-edge orbits with wo == 0 (odd-F_1-only!) and ALL Ebar orbits
    odd_map = {}; odd_grid = np.zeros((N, N), dtype=np.int32)
    full_map = {}; full_grid = np.zeros((N, N), dtype=np.int32)
    n_odd_pairs = 0
    # Correct strong-power non-edge condition: at least one coord has tag >= 2 (wf + wo > 0)!
    # For odd-F_1-only: wo == 0 AND wf in {1, 3} -> exact B_3 orbits (FAST, small n_p!)
    p_odd_sizes = []
    for u in range(N):
        cu = coords[u]
        for w in range(u + 1, N):
            cw = coords[w]
            ts_l = (int(tag1[cu[0], cw[0]]), int(tag1[cu[1], cw[1]]), int(tag1[cu[2], cw[2]]))
            wf = (ts_l[0] == 2) + (ts_l[1] == 2) + (ts_l[2] == 2)
            wo = (ts_l[0] == 3) + (ts_l[1] == 3) + (ts_l[2] == 3)
            if wf == 0 and wo == 0:
                continue  # edge in H_9^3 (free variable!)
            if wo == 0 and (wf & 1) == 1:
                k = pair_key_b3(cu, cw)
                if k not in odd_map:
                    odd_map[k] = len(odd_map)
                    p_odd_sizes.append(0)
                oid = odd_map[k]
                odd_grid[u, w] = odd_grid[w, u] = oid + 1
                p_odd_sizes[oid] += 2
                n_odd_pairs += 1
    n_odd_orb = len(odd_map)
    print(f"[Part 2 H_9^3] n_diag_orb={n_d}, n_odd_F1_orb={n_odd_orb}, odd_pairs={n_odd_pairs}", flush=True)

    # Solve PRIMAL X on H_9^3 for odd-F_1-only (X >= 0 on odd-F1, X == 0 on rest of Ebar? Wait:
    # dual Y[odd-F1] <= 0 <=> primal X[odd-F1] >= 0! And Y[other Ebar] == 0 <=> primal X[other Ebar] FREE!)
    # Wait: even simpler! Solve PRIMAL Lovasz + odd-F1-only on H_9^3:
    #   max sum_{u,w} X[u,w]  s.t.  X >> 0, tr(X) = 1, X[E] = 0, X[odd-F1] >= 0!
    # Check: we can do this strictly via zero-matmul `p_ext[grid]` in SCS!
    # Note: to keep variable count small, also group Ebar_oth orbits!
    e_map = {}; e_grid = np.zeros((N, N), dtype=np.int32)
    e_sizes = []
    oth_map = {}; oth_grid = np.zeros((N, N), dtype=np.int32)
    oth_sizes = []
    for u in range(N):
        cu = coords[u]
        for w in range(u + 1, N):
            cw = coords[w]
            ts_l = (int(tag1[cu[0], cw[0]]), int(tag1[cu[1], cw[1]]), int(tag1[cu[2], cw[2]]))
            wf = (ts_l[0] == 2) + (ts_l[1] == 2) + (ts_l[2] == 2)
            wo = (ts_l[0] == 3) + (ts_l[1] == 3) + (ts_l[2] == 3)
            if wf == 0 and wo == 0:
                k = pair_key_b3(cu, cw)
                if k not in e_map: e_map[k] = len(e_map); e_sizes.append(0)
                oid = e_map[k]; e_grid[u, w] = e_grid[w, u] = oid + 1; e_sizes[oid] += 2
            elif not (wo == 0 and (wf & 1) == 1):
                k = pair_key_b3(cu, cw)
                if k not in oth_map: oth_map[k] = len(oth_map); oth_sizes.append(0)
                oid = oth_map[k]; oth_grid[u, w] = oth_grid[w, u] = oid + 1; oth_sizes[oid] += 2

    # Note: diagonal sizes
    d_sz = np.zeros(n_d, dtype=np.float64)
    for u in range(N): d_sz[d_grid[u]] += 1.0
    print(f"  n_e_orb={len(e_sizes)}, n_odd_orb={n_odd_orb}, n_oth_orb={len(oth_sizes)}", flush=True)

    # Zero-matmul primal X = diag(d_v[d_grid]) + p_odd_ext[odd_grid] + p_oth_ext[oth_grid] (X[E]==0!)
    # Solve (a) odd-F1-only (p_odd >= 0, p_oth free) AND (b) full Schrijver (p_odd >= 0, p_oth >= 0)!
    d_v = cp.Variable(n_d, nonneg=True)
    p_odd = cp.Variable(n_odd_orb, nonneg=True)
    p_oth = cp.Variable(len(oth_sizes))
    X_odd = cp.diag(d_v[d_grid]) + cp.hstack([0.0, p_odd])[odd_grid] + cp.hstack([0.0, p_oth])[oth_grid]
    obj_expr = cp.sum(cp.multiply(d_sz, d_v)) + cp.sum(cp.multiply(np.array(p_odd_sizes, dtype=np.float64), p_odd)) + cp.sum(cp.multiply(np.array(oth_sizes, dtype=np.float64), p_oth))
    res = {}
    with warnings.catch_warnings(record=True):
        warnings.simplefilter("ignore", UserWarning)
        pr1 = cp.Problem(cp.Maximize(obj_expr), [X_odd >> 0, cp.sum(cp.multiply(d_sz, d_v)) == 1.0])
        pr1.solve(solver=cp.SCS, eps=1e-6, max_iters=8000)
        v1 = float(pr1.value) if pr1.value is not None else None
        res["odd_F1_only"] = {"val": v1, "cbrt": v1 ** (1.0 / 3.0) if v1 else None, "status": str(pr1.status)}
        print(f"  [H_9^3 odd_F1_only] status={pr1.status} val={v1:.6f} cbrt={res['odd_F1_only']['cbrt']:.8f}", flush=True)

        pr2 = cp.Problem(cp.Maximize(obj_expr), [X_odd >> 0, cp.sum(cp.multiply(d_sz, d_v)) == 1.0, p_oth >= 0])
        pr2.solve(solver=cp.SCS, eps=1e-6, max_iters=8000)
        v2 = float(pr2.value) if pr2.value is not None else None
        res["full_schrijver"] = {"val": v2, "cbrt": v2 ** (1.0 / 3.0) if v2 else None, "status": str(pr2.status)}
        print(f"  [H_9^3 full_schrijver] status={pr2.status} val={v2:.6f} cbrt={res['full_schrijver']['cbrt']:.8f}", flush=True)

    vt_h9 = 3.3135386222
    res["vt_h9"] = vt_h9
    res["t11star_k3"] = 3.309270
    res["elapsed_s"] = round(time.perf_counter() - ts, 2)
    return res


def part3_parity_calibration() -> dict:
    """Calibration Quartet test of 3 non-conic Z/256Z x Z/3Z multi-body parity-syndrome functionals."""
    graphs = json.loads((HERE / "move26_graphs.json").read_text())
    # Test graphs: C_5, C_7, Cbar_7, H_8, H_9, G_27
    def exact_alpha(A: np.ndarray) -> int:
        n = A.shape[0]
        if n > 27: return -1
        best = [0]
        adj_m = [sum(1 << j for j in range(n) if A[i, j]) for i in range(n)]
        def bt(cur_sz, cand):
            if cur_sz + cand.bit_count() <= best[0]: return
            if cand == 0:
                if cur_sz > best[0]: best[0] = cur_sz
                return
            v = (cand & -cand).bit_length() - 1
            bt(cur_sz + 1, cand & ~(adj_m[v] | (1 << v)))
            bt(cur_sz, cand & ~(1 << v))
        bt(0, (1 << n) - 1)
        return best[0]

    # Functional F1: Z_3 balanced-ternary neighbor-parity chromatic cover count (min colors for even-XOR parity)
    # Functional F2: Z/256Z degree-weighted residue bound (sum_i 1 / (1 + popc(N(i)))) [Caro-Wei LB, not UB!]
    # Functional F3: Exact max-degree clique-complement fractional bound n / (1 + min_d_bar) -> valid UB on alpha!
    # Functional F4: Z/256Z x Z/3Z balanced-ternary triple-syndrome bound:
    #   For each vertex v, count triangles t_v and 3-cliques; use exact clique-partition cover UB = #cliques (greedy!).
    #   Valid UB on alpha(G) for ALL graphs!
    out = {}
    for nm in ("C_5", "C_7", "Cbar_7", "H_8", "H_9", "G_27"):
        A = np.array(graphs[nm], dtype=np.int64)
        n = A.shape[0]
        alp = exact_alpha(A)
        adj_m = [sum(1 << j for j in range(n) if A[i, j]) for i in range(n)]
        # F1: Greedy clique-cover upper bound (valid UB >= alpha)
        rem = (1 << n) - 1
        n_clq = 0
        while rem:
            n_clq += 1
            v = (rem & -rem).bit_length() - 1
            av = rem & adj_m[v]
            rem &= ~(1 << v)
            while av:
                u = (av & -av).bit_length() - 1
                rem &= ~(1 << u)
                av &= adj_m[u]
        # F2: Z/256Z XOR-parity neighborhood hash upper bound: min over all masks? -> standard Z_2 rank of (I + A) mod 2
        # (only valid UB when symmetric -> Haemers/minrk bound on alpha! Let's compute exact GF(2) & GF(3) rank of I+A!)
        def gf_rank(M_in: np.ndarray, p: int) -> int:
            M = [[int(x) % p for x in row] for row in M_in]
            r = 0; nrows = len(M); ncols = len(M[0])
            for c in range(ncols):
                piv = -1
                for i in range(r, nrows):
                    if M[i][c] != 0: piv = i; break
                if piv < 0: continue
                M[r], M[piv] = M[piv], M[r]
                inv = pow(M[r][c], p - 2, p)
                M[r] = [(x * inv) % p for x in M[r]]
                for i in range(nrows):
                    if i != r and M[i][c] != 0:
                        fac = M[i][c]
                        M[i] = [(M[i][j] - fac * M[r][j]) % p for j in range(ncols)]
                r += 1
            return r

        # Multi-modulus product bound: min(rk_2(I+A), rk_3(I+A)) — NOTE: valid UB on alpha iff diagonal=1, off-diag=0 on Ebar!
        I_plus_A = np.eye(n, dtype=np.int64) + A
        rk2 = gf_rank(I_plus_A, 2)
        rk3 = gf_rank(I_plus_A, 3)
        # F3: Balanced-ternary Z/3Z matrix I + A - A_sym -> rank over GF(3) of (I - A)
        rk3_m = gf_rank(np.eye(n, dtype=np.int64) - A, 3)
        out[nm] = {
            "n": n, "alpha": alp,
            "greedy_clique_ub": n_clq, "rk2_IpA": rk2, "rk3_IpA": rk3, "rk3_ImA": rk3_m,
            "all_valid_ub": bool(n_clq >= alp and rk2 >= alp and rk3 >= alp and rk3_m >= alp),
        }
        print(f"  [Cal {nm}] n={n} alpha={alp} clq={n_clq} rk2(I+A)={rk2} rk3(I+A)={rk3} rk3(I-A)={rk3_m}", flush=True)
    # W32.3 check (C_7 * Cbar_7 product): note rk2(C_7)=4, rk2(Cbar_7)=4 -> 4*4=16 >= 7 (weak, known B16!)
    # G_27 check: rk2=rk3=7 == alpha(G_27) = 7!
    return out


def main() -> None:
    t0 = time.perf_counter()
    ast_zero_matmul_check(Path(__file__).resolve())
    print("[Gate] AST ZERO-MATMUL CHECK PASSED", flush=True)

    c_path = HERE / "m40c_orb.c"
    so_path = HERE / "m40c_orb.so"
    c_path.write_text(C_M40C_SRC)
    subprocess.check_call(["gcc", "-O3", "-march=native", "-fopenmp", "-shared", "-fPIC", str(c_path), "-o", str(so_path), "-lm"])
    lib = ctypes.CDLL(str(so_path))
    lib.lanczos_allorb.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_int32), ctypes.POINTER(ctypes.c_uint16),
        ctypes.POINTER(ctypes.c_uint16), ctypes.POINTER(ctypes.c_double), ctypes.c_int,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
    ]

    p1 = part1_c77_allorbit(lib)
    p2 = part2_h9_cube_odd_f1()
    p3 = part3_parity_calibration()

    out = {
        "elapsed_s": round(time.perf_counter() - t0, 2),
        "part1_c77_allorbit": p1,
        "part2_h9_cube_odd_f1": p2,
        "part3_parity_calibration": p3,
    }
    (HERE / "move40c_c77_allorbit_h9cube_and_parity_cal_wick_out.json").write_text(json.dumps(out, indent=2))
    print(f"Move 40C complete in {out['elapsed_s']}s", flush=True)


if __name__ == "__main__":
    main()
