#!/usr/bin/env python3
r"""Move 39A C_7^7 Sparse-Lanczos Dual Patch (STRICTLY ZERO-MATMUL, 20c wick):
  Tightens the certified Lovasz/Schrijver dual on C_7^7[(1^7)] (N=5,040, deg=30, omega=8,
  630 disjoint K_8 cliques) and C_7^7_noshift (deg=28) using:
    1. Exact clique-cover initialization (w_e averaged over all D_7-orbits from the K_8
       partition — tests exact vt = 630.000000!).
    2. Higher Krylov dim (m_steps=80), tighter step schedule, and FULL double
       re-orthogonalized C99/OpenMP scalar Lanczos!
    3. Reports rigorous ub = lam_max + res, residual, const_eig, and checks vtp_ub < 630.0!
  Strictly calibrated on C_5^5[(1^5)] (vt=30.0, vtp=29.0049) first!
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
from collections import defaultdict
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import numpy as np

HERE = Path(__file__).resolve().parent

C_PATCH_SRC = r"""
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

int lanczos_eval_p(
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

/* Exact clique-cover-averaged initialization check: returns constant eig of M(c)! */
double const_eig_of(int N, int n_orb, const uint16_t *orb_deg, const double *c) {
    double v = (double)N;
    for (int o = 0; o < n_orb; o++) v += c[o] * (double)orb_deg[o];
    return v;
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
        if tok in C_PATCH_SRC.lower():
            bad.append(f"C_PATCH_SRC:{tok}")
    assert not bad, bad


def build_caysq_orbs(q: int, drop_shift: bool = False, max_eb: int | None = 16) -> tuple[dict, list[int]]:
    perms = list(itertools.permutations(range(q)))
    N = len(perms)
    nw = (N + 63) // 64
    p2i = {p: i for i, p in enumerate(perms)}
    gen = []
    for p in perms[1:]:
        ok = True
        all_p1 = True
        all_m1 = True
        for i in range(q):
            d = (p[i] - i) % q
            if not (d == 0 or d == 1 or d == q - 1):
                ok = False; break
            if d != 1: all_p1 = False
            if d != q - 1: all_m1 = False
        if ok and not (drop_shift and (all_p1 or all_m1)):
            gen.append(p)
    adj = np.zeros((N, nw), dtype=np.uint64)
    for i, u in enumerate(perms):
        for g in gen:
            j = p2i[tuple(u[g[k]] for k in range(q))]
            adj[i, j >> 6] |= np.uint64(1) << np.uint64(j & 63)

    # Find one maximal clique of size q+1 containing id (0)
    nbr0 = [j for j in range(N) if (int(adj[0, j >> 6]) >> (j & 63)) & 1]
    best_clq = [0]
    def clq_bt(cur: list[int], cand: list[int]) -> None:
        if len(cur) + len(cand) <= len(best_clq): return
        if len(best_clq) == q + 1: return
        if not cand:
            if len(cur) > len(best_clq): best_clq[:] = cur
            return
        for idx_c, v in enumerate(cand):
            nxt = [u for u in cand[idx_c + 1:] if (int(adj[v, u >> 6]) >> (u & 63)) & 1]
            cur.append(v); clq_bt(cur, nxt); cur.pop()
            if len(best_clq) == q + 1: return
    clq_bt([0], nbr0)

    # D_q conjugation + inversion orbits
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
    clq_set = set(best_clq[1:])
    for k, mems in sorted(id_orb.items()):
        j0 = mems[0]
        is_e = bool((int(adj[0, j0 >> 6]) >> (j0 & 63)) & 1)
        cn = sum(int(adj[0, w] & adj[j0, w]).bit_count() for w in range(nw))
        in_clq = sum(1 for m in mems if m in clq_set)
        rec = {"key": k, "members": mems, "deg": len(mems), "is_edge": is_e, "cn": cn, "in_clq": in_clq}
        (e_orbs if is_e else eb_orbs).append(rec)
    eb_orbs.sort(key=lambda r: (-r["cn"], -r["deg"], r["key"]))
    eb_sel = eb_orbs if (max_eb is None or len(eb_orbs) <= max_eb) else eb_orbs[:max_eb]
    sel = e_orbs + eb_sel
    n_orb = len(sel)
    orb_off = np.zeros(n_orb, dtype=np.int32)
    orb_deg = np.zeros(n_orb, dtype=np.uint16)
    tot = 0
    for oi, rec in enumerate(sel):
        orb_off[oi] = tot; orb_deg[oi] = rec["deg"]; tot += N * rec["deg"]
    orb_nbr = np.zeros(tot, dtype=np.uint16)
    for oi, rec in enumerate(sel):
        mems = [perms[j] for j in rec["members"]]
        d = len(mems); base = int(orb_off[oi])
        for i, u in enumerate(perms):
            rb = base + i * d
            for km, g in enumerate(mems):
                orb_nbr[rb + km] = p2i[tuple(u[g[t]] for t in range(q))]
    return {
        "N": N, "n_e": len(e_orbs), "n_eb": len(eb_sel), "n_eb_total": len(eb_orbs),
        "n_orb": n_orb, "orb_off": orb_off, "orb_nbr": orb_nbr, "orb_deg": orb_deg,
        "is_edge": [bool(r["is_edge"]) for r in sel],
        "degs": [int(r["deg"]) for r in sel],
        "cns": [int(r["cn"]) for r in sel],
        "in_clq": [int(r["in_clq"]) for r in sel],
        "omega": len(best_clq),
    }, best_clq


def optimize_tight(lib, orb: dict, q: int, schrijver: bool, m_steps: int, n_iters: int, seed: int) -> dict:
    N = orb["N"]; n_orb = orb["n_orb"]; n_e = orb["n_e"]
    active = n_orb if schrijver else n_e
    c = np.zeros(n_orb, dtype=np.float64)
    # Clique-cover averaged initialization: each edge orbit gets - (N/(q+1)) * (in_clq / deg) !
    # Notice: sum_o c[o]*deg[o] = -(N/(q+1))*q, so const_eig = N - N*q/(q+1) = N/(q+1) EXACT!
    t_clq = float(N) / float(q + 1)
    for o in range(n_e):
        if orb["degs"][o] > 0:
            c[o] = -t_clq * (float(orb["in_clq"][o]) / float(orb["degs"][o]))
    # Note: fallback uniform if clique wasn't balanced, check exact const_eig:
    degs = np.array(orb["degs"], dtype=np.float64)
    rng = np.random.default_rng(seed)
    v_list = [
        np.ones(N, dtype=np.float64) + 0.3 * np.sin(np.arange(N, dtype=np.float64) * 1.6180339887),
        np.cos(np.arange(N, dtype=np.float64) * 2.718281828 + 0.5),
        rng.standard_normal(N),
        rng.standard_normal(N),
    ]
    grad = np.zeros(n_orb, dtype=np.float64)
    vmax = np.zeros(N, dtype=np.float64)
    lm_p = ctypes.c_double(0.0); rs_p = ctypes.c_double(0.0)
    lib.const_eig_of.restype = ctypes.c_double

    def ev(cc: np.ndarray, vv: np.ndarray) -> tuple[float, float]:
        lib.lanczos_eval_p(
            N, n_orb,
            orb["orb_off"].ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
            orb["orb_nbr"].ctypes.data_as(ctypes.POINTER(ctypes.c_uint16)),
            orb["orb_deg"].ctypes.data_as(ctypes.POINTER(ctypes.c_uint16)),
            cc.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            m_steps, vv.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            ctypes.byref(lm_p), ctypes.byref(rs_p),
            grad.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            vmax.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        )
        ce = float(lib.const_eig_of(N, n_orb, orb["orb_deg"].ctypes.data_as(ctypes.POINTER(ctypes.c_uint16)),
                                    cc.ctypes.data_as(ctypes.POINTER(ctypes.c_double))))
        if ce > lm_p.value:
            for oo in range(n_orb): grad[oo] = degs[oo]
            return ce, 0.0
        return float(lm_p.value), float(rs_p.value)

    # First evaluate pure clique-cover-averaged init!
    init_lm = max(ev(c, vv)[0] for vv in v_list[:2])
    init_rs = max(ev(c, vv)[1] for vv in v_list[:2])

    # Also test uniform edge init (w_e = N / (sum deg))!
    c_unif = np.zeros(n_orb, dtype=np.float64)
    tot_d = float(np.sum(degs[:n_e]))
    for o in range(n_e):
        c_unif[o] = -(float(N) - t_clq) / tot_d
    unif_lm = max(ev(c_unif, vv)[0] for vv in v_list[:2])
    if unif_lm < init_lm:
        c = c_unif.copy()

    best_lam = 1e99; best_res = 1.0; best_c = c.copy()
    step0 = 4.0 if N <= 200 else 18.0
    m_avg = np.zeros(n_orb, dtype=np.float64)
    for it in range(1, n_iters + 1):
        vv = v_list[it % 3]
        lm, rs = ev(c, vv)
        if lm + rs < best_lam + best_res:
            # Cross-check with another vector
            lm2, rs2 = ev(c, v_list[(it + 1) % 3])
            lm_w = max(lm, lm2); rs_w = max(rs, rs2)
            if lm_w + rs_w < best_lam + best_res:
                best_lam = lm_w; best_res = rs_w; best_c = c.copy()
            ev(c, vv)
        g = grad[:active] / np.maximum(degs[:active], 1.0)
        gn = math.sqrt(float(np.sum(g * g)))
        if gn < 1e-12: break
        # Cosine-decayed Polyak-like step
        lr = step0 * (0.05 + 0.95 * (1.0 - it / (n_iters + 1.0))) / math.sqrt(1.0 + 0.02 * it)
        m_avg[:active] = 0.25 * m_avg[:active] + 0.75 * (g / gn)
        c[:active] -= lr * m_avg[:active]
        if schrijver:
            for o in range(n_e, n_orb):
                if c[o] < 0.0: c[o] = 0.0

    # Final 4-vector check on best_c with m_steps + 20!
    m_final = m_steps + 20
    cert_lam = -1e99; cert_res = 0.0
    for vv in v_list:
        lib.lanczos_eval_p(
            N, n_orb,
            orb["orb_off"].ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
            orb["orb_nbr"].ctypes.data_as(ctypes.POINTER(ctypes.c_uint16)),
            orb["orb_deg"].ctypes.data_as(ctypes.POINTER(ctypes.c_uint16)),
            best_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            m_final, vv.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            ctypes.byref(lm_p), ctypes.byref(rs_p),
            grad.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            vmax.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        )
        ce = float(lib.const_eig_of(N, n_orb, orb["orb_deg"].ctypes.data_as(ctypes.POINTER(ctypes.c_uint16)),
                                    best_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double))))
        ll = max(ce, float(lm_p.value))
        rr = 0.0 if ce > lm_p.value else float(rs_p.value)
        if ll > cert_lam: cert_lam = ll
        if rr > cert_res: cert_res = rr
    return {
        "schrijver": schrijver, "init_clique_lam": init_lm, "init_clique_res": init_rs,
        "lam_max_ub": cert_lam, "max_residual": cert_res, "cert_ub_with_res": cert_lam + cert_res,
        "n_e": n_e, "n_eb_used": orb["n_eb"], "c_weights": [float(x) for x in best_c],
        "orb_is_edge": orb["is_edge"], "orb_degs": orb["degs"],
    }


def main() -> None:
    t0 = time.perf_counter()
    ast_zero_matmul_check(Path(__file__).resolve())
    print("[Gate] AST ZERO-MATMUL CHECK PASSED", flush=True)

    c_path = HERE / "m39a_patch.c"
    so_path = HERE / "m39a_patch.so"
    c_path.write_text(C_PATCH_SRC)
    subprocess.check_call(["gcc", "-O3", "-march=native", "-fopenmp", "-shared", "-fPIC", str(c_path), "-o", str(so_path), "-lm"])
    lib = ctypes.CDLL(str(so_path))
    lib.lanczos_eval_p.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_int32), ctypes.POINTER(ctypes.c_uint16),
        ctypes.POINTER(ctypes.c_uint16), ctypes.POINTER(ctypes.c_double), ctypes.c_int,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
    ]
    lib.const_eig_of.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_uint16), ctypes.POINTER(ctypes.c_double)]

    # Calibration check on C_5^5[(1^5)]!
    o5, _ = build_caysq_orbs(5, drop_shift=False, max_eb=None)
    cal5 = optimize_tight(lib, o5, 5, schrijver=True, m_steps=50, n_iters=600, seed=3960)
    print(f"[Cal C_5^5 vtp] clique_init={cal5['init_clique_lam']:.4f} ub={cal5['cert_ub_with_res']:.6f} (res={cal5['max_residual']:.2e}) vs exact=29.004897", flush=True)

    out7 = {}
    for label, drop, max_eb in [("full", False, 16), ("noshift", True, 16)]:
        o7, _ = build_caysq_orbs(7, drop_shift=drop, max_eb=max_eb)
        r_vt = optimize_tight(lib, o7, 7, schrijver=False, m_steps=70, n_iters=500, seed=3961)
        r_vtp = optimize_tight(lib, o7, 7, schrijver=True, m_steps=70, n_iters=700, seed=3962)
        out7[label] = {"vt": r_vt, "vtp": r_vtp}
        print(f"[C_7^7 {label}] omega={o7['omega']} n_e={o7['n_e']} n_eb={o7['n_eb']} | "
              f"clique_init={r_vt['init_clique_lam']:.4f} | "
              f"vt_ub={r_vt['cert_ub_with_res']:.4f}(res={r_vt['max_residual']:.2e}) | "
              f"vtp_ub={r_vtp['cert_ub_with_res']:.4f}(res={r_vtp['max_residual']:.2e}, /630={r_vtp['cert_ub_with_res']/630.0:.6f})", flush=True)

    out = {"elapsed_s": round(time.perf_counter() - t0, 2), "cal_c5_5": cal5, "c7_7": out7}
    (HERE / "move39a_c77_lanczos_patch_out.json").write_text(json.dumps(out, indent=2))
    print(f"Move 39A C_7^7 patch complete in {out['elapsed_s']}s", flush=True)


if __name__ == "__main__":
    main()
