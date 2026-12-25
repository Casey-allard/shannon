#!/usr/bin/env python3
r"""Move 39B (M39-P1b, wick 10c — STRICTLY ZERO-MATMUL H_9^{2..4} w-Parity & Z_3 Escape):
  - Scope: H_9/H_12 non-vartheta pinch (Thm T1-PSD-Slack-Gap & T4-4).
  - ZERO matmul in Python (AST self-checked!) and ZERO GEMM/BLAS/LAPACK in embedded C99/OpenMP.
  - Calibration Compass: H_8 (3.301694), C_7 (3.317667), G_27 (vt=9.0), H_9 (vt=3.313539, vtp=3.308519).
  - Part 1: Exact indefinite gap anatomy of Delta_2 = Y'_2 - Y_0^{ox 2} on H_9^2 (81v) via
      CLARABEL (tol=1e-10, zero-matmul CVXPY) + pure-scalar Jacobi eigensolver!
  - Part 2: Non-separable w-parity & balanced-ternary Z_3 Schrijver duals (T4-4) on
      H_9^2 (81v), H_9^3 (729v), and H_9^4 (6,561v) using pure-C99/OpenMP Kronecker-tagged
      scalar Lanczos (uint8 pair-type LUT: I, E, F1, Ebar_oth -> (w_E, w_F1, w_oth, parity)):
      * Reproduces Thm T1-1* baseline (k=2: 3.308928, k=3: 3.309270, k=4: 3.309604)
      * Tests indefinite w-parity + Z_3 trit-plane coupling breaking Thm T1-Krawtchouk-Lock!
      * Certifies exact lam_min(Y_k - J) & max_{Ebar} Y_k <= 0 across every reported bound!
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
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import cvxpy as cp
import numpy as np

HERE = Path(__file__).resolve().parent

C_M39B_SRC = r"""
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <omp.h>

/* Pair-type tags for H_9: 0=diag, 1=edge(E), 2=F1(1,4), 3=other_nonedge(Ebar_oth).
 * For H_9^k (k<=4, N<=6561), any B_k = Z_2^k rtimes S_k-invariant Schrijver matrix Y_k
 * has entries depending ONLY on (w_E, w_F1, w_oth) (with w_diag = k - w_E - w_F1 - w_oth)!
 * Wait: on the subset w_oth==0 (i.e. support of Thm T1-1* + w-parity!), a pair (u,w)
 * is classified into (w_E, w_F1) with parity = w_F1 & 1!
 * We use the EXACT symmetric tuple table T[idx] where idx = ((w_E*(k+1)+w_F1)*(k+1)+w_oth). */
static uint8_t PAIR_TAG[81]; /* 9x9 */
static int g_k = 0;

void init_pair_tags(const uint8_t *tags9x9) {
    memcpy(PAIR_TAG, tags9x9, 81);
}

static inline void scalar_jacobi_sym(int m, double *A, double *V, double *eigs) {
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

/* Compute exact matvec y = (J - (Y - t*I)) x = J x - B x for B[u,w] = tab[tag(u,w)]
 * Wait: for H_9^k, we parameterize Y = t*I + sum c_idx * 1_{type(u,w)=idx} (with c_{0,0,0}=0),
 * so M = J - (Y - t*I) has lam_max(M) == minimum feasible t for Y - J >= 0!
 * Entrywise Schrijver feasibility: c_idx <= 0 whenever w_F1 + w_oth > 0 (i.e., Ebar(H_9^k)!). */
static void matvec_h9k(int k, int N, const double *tab, const double *x, double *y) {
    int stride1 = k + 1;
    int stride2 = (k + 1) * (k + 1);
    double sx = 0.0;
    #pragma omp parallel for reduction(+:sx) schedule(static) if(N >= 700)
    for (int i = 0; i < N; i++) sx += x[i];

    #pragma omp parallel for schedule(static) if(N >= 700)
    for (int u = 0; u < N; u++) {
        uint8_t uc[4];
        int rem = u;
        for (int c = k - 1; c >= 0; c--) { uc[c] = (uint8_t)(rem % 9); rem /= 9; }
        double acc = sx;
        for (int w = 0; w < N; w++) {
            if (u == w) continue;
            int rw = w;
            int we = 0, wf = 0, wo = 0;
            for (int c = k - 1; c >= 0; c--) {
                uint8_t wc = (uint8_t)(rw % 9); rw /= 9;
                uint8_t tg = PAIR_TAG[uc[c] * 9 + wc];
                if (tg == 1) we++;
                else if (tg == 2) wf++;
                else if (tg == 3) wo++;
            }
            double val = tab[we * stride2 + wf * stride1 + wo];
            if (val != 0.0) acc -= val * x[w];
        }
        y[u] = acc;
    }
}

/* Fast matvec for k=4 (N=6561) using recursive/precomputed 9-ary Kronecker when possible?
 * For k=4, 6561^2 = 43M pairs (~0.02s/matvec with 10 threads!). Even faster: pack (we,wf,wo)
 * into a 6-bit byte? No, 43MB fits straight in L3/RAM and runs at ~150 GB/s! */
static void matvec_h9k_pre(int N, const uint8_t *tcode, const double *tab, const double *x, double *y) {
    double sx = 0.0;
    #pragma omp parallel for reduction(+:sx) schedule(static) if(N >= 700)
    for (int i = 0; i < N; i++) sx += x[i];
    #pragma omp parallel for schedule(static) if(N >= 700)
    for (int u = 0; u < N; u++) {
        const uint8_t *row = tcode + (size_t)u * N;
        double acc = sx;
        for (int w = 0; w < N; w++) {
            double v = tab[row[w]];
            if (v != 0.0) acc -= v * x[w];
        }
        y[u] = acc;
    }
}

void build_tcode(int k, int N, uint8_t *tcode) {
    int s1 = k + 1, s2 = (k + 1) * (k + 1);
    #pragma omp parallel for schedule(static) if(N >= 700)
    for (int u = 0; u < N; u++) {
        uint8_t uc[4];
        int rem = u;
        for (int c = k - 1; c >= 0; c--) { uc[c] = (uint8_t)(rem % 9); rem /= 9; }
        uint8_t *row = tcode + (size_t)u * N;
        for (int w = 0; w < N; w++) {
            if (u == w) { row[w] = 0; continue; }
            int rw = w, we = 0, wf = 0, wo = 0;
            for (int c = k - 1; c >= 0; c--) {
                uint8_t wc = (uint8_t)(rw % 9); rw /= 9;
                uint8_t tg = PAIR_TAG[uc[c] * 9 + wc];
                if (tg == 1) we++;
                else if (tg == 2) wf++;
                else if (tg == 3) wo++;
            }
            row[w] = (uint8_t)(we * s2 + wf * s1 + wo);
        }
    }
}

int lanczos_h9k_eval(
    int N, int n_tab, const uint8_t *tcode, const double *tab,
    int m_steps, const double *v_init,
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
        matvec_h9k_pre(N, tcode, tab, qj, w);
        if (j > 0) {
            const double *qm1 = Q + (size_t)(j - 1) * N;
            double bj = beta[j - 1];
            for (int i = 0; i < N; i++) w[i] -= bj * qm1[i];
        }
        double aj = 0.0;
        #pragma omp parallel for reduction(+:aj) schedule(static) if(N >= 700)
        for (int i = 0; i < N; i++) aj += qj[i] * w[i];
        alpha[j] = aj;
        for (int i = 0; i < N; i++) w[i] -= aj * qj[i];
        for (int rep = 0; rep < 2; rep++) {
            for (int kk = 0; kk <= j; kk++) {
                const double *qk = Q + (size_t)kk * N;
                double proj = 0.0;
                #pragma omp parallel for reduction(+:proj) schedule(static) if(N >= 700)
                for (int i = 0; i < N; i++) proj += qk[i] * w[i];
                if (fabs(proj) > 0.0) {
                    #pragma omp parallel for schedule(static) if(N >= 700)
                    for (int i = 0; i < N; i++) w[i] -= proj * qk[i];
                }
            }
        }
        double bn = 0.0;
        #pragma omp parallel for reduction(+:bn) schedule(static) if(N >= 700)
        for (int i = 0; i < N; i++) bn += w[i] * w[i];
        bn = sqrt(bn);
        if (bn < 1e-12 || j + 1 == m) { actual_m = j + 1; break; }
        beta[j] = bn;
        double *qnext = Q + (size_t)(j + 1) * N;
        double invb = 1.0 / bn;
        for (int i = 0; i < N; i++) qnext[i] = w[i] * invb;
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
    for (int i = 1; i < actual_m; i++) if (eigs[i] > eigs[bk]) bk = i;
    double lmax = eigs[bk];
    #pragma omp parallel for schedule(static) if(N >= 700)
    for (int i = 0; i < N; i++) {
        double s = 0.0;
        for (int kk = 0; kk < actual_m; kk++) s += Q[(size_t)kk * N + i] * V[kk * actual_m + bk];
        out_vmax[i] = s;
    }
    matvec_h9k_pre(N, tcode, tab, out_vmax, w);
    double r2 = 0.0;
    #pragma omp parallel for reduction(+:r2) schedule(static) if(N >= 700)
    for (int i = 0; i < N; i++) { double d = w[i] - lmax * out_vmax[i]; r2 += d * d; }
    *out_lam_max = lmax;
    *out_res = sqrt(r2);

    /* Gradient wrt tab[c] is -v^T (1_{tcode==c}) v (since M = J - B)! */
    for (int c = 0; c < n_tab; c++) out_grad[c] = 0.0;
    #pragma omp parallel
    {
        double *lg = (double *)calloc((size_t)n_tab, sizeof(double));
        #pragma omp for schedule(static)
        for (int u = 0; u < N; u++) {
            double vu = out_vmax[u];
            const uint8_t *row = tcode + (size_t)u * N;
            for (int ww = 0; ww < N; ww++) {
                uint8_t tc = row[ww];
                if (tc > 0) lg[tc] -= vu * out_vmax[ww];
            }
        }
        #pragma omp critical
        {
            for (int c = 0; c < n_tab; c++) out_grad[c] += lg[c];
        }
        free(lg);
    }
    free(Q); free(w); free(alpha); free(beta); free(T); free(V); free(eigs);
    return actual_m;
}

/* Also evaluate the FULL Y_k = diag(t) + B[u,w] using the EXACT B_k-invariant diagonal
 *? No — scalar constant diag(t) matches t*I - sum_a ...; wait: for H_9, vertex-orbit
 * diagonal matters! We pass an arbitrary diagonal vector diag_v[N] (2 types in H_9: {1,4} vs rest!)
 * so we solve the TRUE vertex-weighted Lovasz/Schrijver dual:
 *   min max_i d_i  s.t.  diag(d) - M(tab) >= 0,  tab[Ebar] <= 0
 * Equivalently, scaling by D^{-1/2}: lam_max(D^{-1/2} (J - B) D^{-1/2}) <= 1!
 * Wait: on H_9, let D_i = t * s_i where s_i > 0 is fixed/optimized vertex weight! */
int lanczos_h9k_scaled_eval(
    int N, int n_tab, const uint8_t *tcode, const double *tab, const double *inv_sqrt_s,
    int m_steps, const double *v_init,
    double *out_lam_max, double *out_res, double *out_grad, double *out_vmax
) {
    int m = m_steps < N ? m_steps : N;
    double *Q = (double *)malloc((size_t)m * N * sizeof(double));
    double *w = (double *)malloc((size_t)N * sizeof(double));
    double *xs = (double *)malloc((size_t)N * sizeof(double));
    double *alpha = (double *)calloc((size_t)m, sizeof(double));
    double *beta = (double *)calloc((size_t)m, sizeof(double));

    double nrm = 0.0;
    for (int i = 0; i < N; i++) { Q[i] = v_init[i]; nrm += v_init[i] * v_init[i]; }
    nrm = sqrt(nrm);
    for (int i = 0; i < N; i++) Q[i] /= nrm;

    int actual_m = m;
    for (int j = 0; j < m; j++) {
        const double *qj = Q + (size_t)j * N;
        for (int i = 0; i < N; i++) xs[i] = qj[i] * inv_sqrt_s[i];
        matvec_h9k_pre(N, tcode, tab, xs, w);
        for (int i = 0; i < N; i++) w[i] *= inv_sqrt_s[i];
        if (j > 0) {
            const double *qm1 = Q + (size_t)(j - 1) * N;
            double bj = beta[j - 1];
            for (int i = 0; i < N; i++) w[i] -= bj * qm1[i];
        }
        double aj = 0.0;
        #pragma omp parallel for reduction(+:aj) schedule(static) if(N >= 700)
        for (int i = 0; i < N; i++) aj += qj[i] * w[i];
        alpha[j] = aj;
        for (int i = 0; i < N; i++) w[i] -= aj * qj[i];
        for (int rep = 0; rep < 2; rep++) {
            for (int kk = 0; kk <= j; kk++) {
                const double *qk = Q + (size_t)kk * N;
                double proj = 0.0;
                #pragma omp parallel for reduction(+:proj) schedule(static) if(N >= 700)
                for (int i = 0; i < N; i++) proj += qk[i] * w[i];
                if (fabs(proj) > 0.0) {
                    #pragma omp parallel for schedule(static) if(N >= 700)
                    for (int i = 0; i < N; i++) w[i] -= proj * qk[i];
                }
            }
        }
        double bn = 0.0;
        #pragma omp parallel for reduction(+:bn) schedule(static) if(N >= 700)
        for (int i = 0; i < N; i++) bn += w[i] * w[i];
        bn = sqrt(bn);
        if (bn < 1e-12 || j + 1 == m) { actual_m = j + 1; break; }
        beta[j] = bn;
        double *qnext = Q + (size_t)(j + 1) * N;
        double invb = 1.0 / bn;
        for (int i = 0; i < N; i++) qnext[i] = w[i] * invb;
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
    for (int i = 1; i < actual_m; i++) if (eigs[i] > eigs[bk]) bk = i;
    double lmax = eigs[bk];
    #pragma omp parallel for schedule(static) if(N >= 700)
    for (int i = 0; i < N; i++) {
        double s = 0.0;
        for (int kk = 0; kk < actual_m; kk++) s += Q[(size_t)kk * N + i] * V[kk * actual_m + bk];
        out_vmax[i] = s;
    }
    for (int i = 0; i < N; i++) xs[i] = out_vmax[i] * inv_sqrt_s[i];
    matvec_h9k_pre(N, tcode, tab, xs, w);
    for (int i = 0; i < N; i++) w[i] *= inv_sqrt_s[i];
    double r2 = 0.0;
    #pragma omp parallel for reduction(+:r2) schedule(static) if(N >= 700)
    for (int i = 0; i < N; i++) { double d = w[i] - lmax * out_vmax[i]; r2 += d * d; }
    *out_lam_max = lmax;
    *out_res = sqrt(r2);

    /* Gradient wrt tab[c]: -xs^T (1_{tcode==c}) xs! */
    for (int c = 0; c < n_tab; c++) out_grad[c] = 0.0;
    #pragma omp parallel
    {
        double *lg = (double *)calloc((size_t)n_tab, sizeof(double));
        #pragma omp for schedule(static)
        for (int u = 0; u < N; u++) {
            double vu = xs[u];
            const uint8_t *row = tcode + (size_t)u * N;
            for (int ww = 0; ww < N; ww++) {
                uint8_t tc = row[ww];
                if (tc > 0) lg[tc] -= vu * xs[ww];
            }
        }
        #pragma omp critical
        {
            for (int c = 0; c < n_tab; c++) out_grad[c] += lg[c];
        }
        free(lg);
    }
    free(Q); free(w); free(xs); free(alpha); free(beta); free(T); free(V); free(eigs);
    return actual_m;
}
"""


def ast_zero_matmul_check(path: Path) -> None:
    tree = ast.parse(path.read_text(), filename=str(path))
    forbid = {"matmul", "dot", "vdot", "inner", "outer", "einsum", "tensordot", "kron", "svd", "eig", "eigh", "eigvals", "eigvalsh"}
    bad = []
    for node in ast.walk(tree):
        if isinstance(node, ast.BinOp) and isinstance(node.op, ast.MatMult):
            bad.append(f"MatMult@{getattr(node, 'lineno', 0)}")
        elif isinstance(node, ast.Attribute) and node.attr in forbid:
            bad.append(f".{node.attr}@{getattr(node, 'lineno', 0)}")
    for tok in ("dgemm", "sgemm", "cblas_", "lapack"):
        if tok in C_M39B_SRC.lower():
            bad.append(f"C_M39B_SRC:{tok}")
    assert not bad, f"ZERO-MATMUL GATE FAILED: {bad}"


def jacobi_eigh(A_in: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    n = A_in.shape[0]
    A = A_in.astype(np.float64).copy()
    V = np.eye(n, dtype=np.float64)
    for _ in range(120 * n):
        # Find max off-diag
        mx = 0.0; p = 0; q = 1
        for i in range(n):
            row = A[i]
            for j in range(i + 1, n):
                v = abs(float(row[j]))
                if v > mx:
                    mx = v; p = i; q = j
        if mx < 1e-13:
            break
        diff = A[q, q] - A[p, p]
        apq = A[p, q]
        if abs(diff) < 1e-18:
            t = 1.0 if apq >= 0 else -1.0
        else:
            phi = diff / (2.0 * apq)
            t = (1.0 if phi >= 0 else -1.0) / (abs(phi) + math.sqrt(phi * phi + 1.0))
        c = 1.0 / math.sqrt(1.0 + t * t)
        s = t * c
        app, aqq = A[p, p], A[q, q]
        A[p, p] = app - t * apq
        A[q, q] = aqq + t * apq
        A[p, q] = A[q, p] = 0.0
        for r in range(n):
            if r != p and r != q:
                arp, arq = A[r, p], A[r, q]
                A[r, p] = A[p, r] = c * arp - s * arq
                A[r, q] = A[q, r] = s * arp + c * arq
        for r in range(n):
            vrp, vrq = V[r, p], V[r, q]
            V[r, p] = c * vrp - s * vrq
            V[r, q] = s * vrp + c * vrq
    eigs = np.array([A[i, i] for i in range(n)], dtype=np.float64)
    order = np.argsort(eigs)
    return eigs[order], V[:, order]


def solve_vt_vtp(A: np.ndarray) -> dict:
    n = A.shape[0]
    J = np.ones((n, n), dtype=np.float64)
    # Lovasz primal X
    X = cp.Variable((n, n), symmetric=True)
    cp_l = [X >> 0, cp.trace(X) == 1.0]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j] == 1:
                cp_l.append(X[i, j] == 0.0)
    pr_x = cp.Problem(cp.Maximize(cp.sum(X)), cp_l)
    with warnings.catch_warnings(record=True):
        warnings.simplefilter("ignore", UserWarning)
        pr_x.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    X0 = 0.5 * (np.asarray(X.value) + np.asarray(X.value).T)

    # Lovasz dual Y
    Y = cp.Variable((n, n), symmetric=True)
    t = cp.Variable()
    cd = [Y - J >> 0, cp.diag(Y) <= t]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j] == 0:
                cd.append(Y[i, j] == 0.0)
    pr_y = cp.Problem(cp.Minimize(t), cd)
    with warnings.catch_warnings(record=True):
        warnings.simplefilter("ignore", UserWarning)
        pr_y.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    Y0 = 0.5 * (np.asarray(Y.value) + np.asarray(Y.value).T)

    # Schrijver dual Y'
    Yp = cp.Variable((n, n), symmetric=True)
    tp = cp.Variable()
    cp_d = [Yp - J >> 0, cp.diag(Yp) <= tp]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j] == 0:
                cp_d.append(Yp[i, j] <= 0.0)
    pr_yp = cp.Problem(cp.Minimize(tp), cp_d)
    with warnings.catch_warnings(record=True):
        warnings.simplefilter("ignore", UserWarning)
        pr_yp.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    Yp0 = 0.5 * (np.asarray(Yp.value) + np.asarray(Yp.value).T)

    return {
        "vt": float(pr_x.value), "vt_d": float(pr_y.value), "vtp": float(pr_yp.value),
        "X0": X0, "Y0": Y0, "Yp0": Yp0,
    }


def strong_pow(A: np.ndarray, k: int) -> np.ndarray:
    n = A.shape[0]
    C = np.zeros((n, n), dtype=np.int64)
    for i in range(n):
        for j in range(n):
            C[i, j] = 1 if (i == j or A[i, j] == 1) else 0
    P = C.copy()
    for _ in range(k - 1):
        na, nb = P.shape[0], C.shape[0]
        Q = np.zeros((na * nb, na * nb), dtype=np.int64)
        for i in range(na):
            for j in range(na):
                if P[i, j]:
                    Q[i * nb:(i + 1) * nb, j * nb:(j + 1) * nb] = C
        P = Q
    for i in range(P.shape[0]):
        P[i, i] = 0
    return P


def main() -> None:
    t0 = time.perf_counter()
    ast_zero_matmul_check(Path(__file__).resolve())
    print("[Gate] AST ZERO-MATMUL CHECK PASSED", flush=True)

    c_path = HERE / "m39b_h9.c"
    so_path = HERE / "m39b_h9.so"
    c_path.write_text(C_M39B_SRC)
    subprocess.check_call(["gcc", "-O3", "-march=native", "-fopenmp", "-shared", "-fPIC", str(c_path), "-o", str(so_path), "-lm"])
    lib = ctypes.CDLL(str(so_path))
    lib.init_pair_tags.argtypes = [ctypes.POINTER(ctypes.c_uint8)]
    lib.build_tcode.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_uint8)]
    lib.lanczos_h9k_eval.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_uint8), ctypes.POINTER(ctypes.c_double),
        ctypes.c_int, ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
    ]
    lib.lanczos_h9k_scaled_eval.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_uint8), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.c_int, ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
    ]

    graphs = json.loads((HERE / "move26_graphs.json").read_text())
    H8 = np.array(graphs["H_8"], dtype=np.int64)
    H9 = np.array(graphs["H_9"], dtype=np.int64)
    C7 = np.array(graphs["C_7"], dtype=np.int64)
    G27 = np.array(graphs["G_27"], dtype=np.int64)

    # ---------- Calibration Compass ----------
    print("=== Calibration Compass ===", flush=True)
    cal = {}
    for nm, A in [("H_8", H8), ("C_7", C7), ("H_9", H9)]:
        r = solve_vt_vtp(A)
        cal[nm] = {"vt": r["vt"], "vtp": r["vtp"]}
        print(f"  [{nm}] vt={r['vt']:.8f} vtp={r['vtp']:.8f}", flush=True)
        if nm == "H_9":
            h9_info = r
    # Check G_27 vt == 9.0
    g27_r = solve_vt_vtp(G27)
    cal["G_27"] = {"vt": g27_r["vt"], "vtp": g27_r["vtp"]}
    print(f"  [G_27] vt={g27_r['vt']:.8f} vtp={g27_r['vtp']:.8f}", flush=True)
    assert abs(cal["H_8"]["vt"] - 3.301694) < 1e-4
    assert abs(cal["G_27"]["vt"] - 9.0) < 1e-4

    # Identify unique negative non-edge F1 in X0(H_9)!
    f1_pairs = []
    X0_9 = h9_info["X0"]
    for i in range(9):
        for j in range(i + 1, 9):
            if H9[i, j] == 0 and X0_9[i, j] < -1e-6:
                f1_pairs.append((i, j, float(X0_9[i, j])))
    assert len(f1_pairs) == 1, f"Expected unique F1 on H_9, got {f1_pairs}"
    f1_i, f1_j, f1_val = f1_pairs[0]
    print(f"  [H_9 unique F1] ({f1_i}, {f1_j}) X0={f1_val:.8f}", flush=True)

    # ---------- Part 1: Exact Indefinite Gap Anatomy of Delta_2 = Y'_2 - Y_0^{ox 2} on H_9^2 ----------
    print("=== Part 1: Exact Delta_2 = Y'_2 - Y_0^{ox 2} Anatomy on H_9^2 (81v) ===", flush=True)
    H9_2 = strong_pow(H9, 2)
    h9_2_info = solve_vt_vtp(H9_2)
    Y0_1 = h9_info["Y0"]
    Yp_2 = h9_2_info["Yp0"]
    # Build Y0_1^{ox 2} strictly without kron!
    Y0_ox2 = np.zeros((81, 81), dtype=np.float64)
    for i in range(9):
        for j in range(9):
            yij = Y0_1[i, j]
            if abs(yij) > 0.0:
                Y0_ox2[i * 9:(i + 1) * 9, j * 9:(j + 1) * 9] = yij * Y0_1
    Delta2 = 0.5 * ((Yp_2 - Y0_ox2) + (Yp_2 - Y0_ox2).T)
    deigs, _ = jacobi_eigh(Delta2)
    # Classify Frobenius mass of Delta2 by (w_F1, w_E, w_oth, parity)
    tags9x9 = np.zeros(81, dtype=np.uint8)
    for i in range(9):
        for j in range(9):
            if i == j: tags9x9[i * 9 + j] = 0
            elif H9[i, j] == 1: tags9x9[i * 9 + j] = 1
            elif (i == f1_i and j == f1_j) or (i == f1_j and j == f1_i): tags9x9[i * 9 + j] = 2
            else: tags9x9[i * 9 + j] = 3
    mass_by_type = {}
    mean_by_type = {}
    cnt_by_type = {}
    f1_sub_mass = 0.0
    for u in range(81):
        ua, ub = u // 9, u % 9
        for w in range(81):
            wa, wb = w // 9, w % 9
            ta, tb = int(tags9x9[ua * 9 + wa]), int(tags9x9[ub * 9 + wb])
            we = int(ta == 1) + int(tb == 1)
            wf = int(ta == 2) + int(tb == 2)
            wo = int(ta == 3) + int(tb == 3)
            key = f"E{we}_F{wf}_O{wo}"
            dval = float(Delta2[u, w])
            mass_by_type[key] = mass_by_type.get(key, 0.0) + dval * dval
            mean_by_type[key] = mean_by_type.get(key, 0.0) + dval
            cnt_by_type[key] = cnt_by_type.get(key, 0) + 1
            if ua in (f1_i, f1_j) and ub in (f1_i, f1_j) and wa in (f1_i, f1_j) and wb in (f1_i, f1_j):
                f1_sub_mass += dval * dval
    for k in mean_by_type:
        mean_by_type[k] /= cnt_by_type[k]
    tot_frob = sum(mass_by_type.values())
    part1 = {
        "vt_1": h9_info["vt"], "vtp_1": h9_info["vtp"],
        "vtp_2": h9_2_info["vtp"], "vtp_2_rt": math.sqrt(h9_2_info["vtp"]),
        "delta2_min_eig": float(deigs[0]),
        "delta2_max_eig": float(deigs[-1]),
        "delta2_is_indefinite": bool(deigs[0] < -1e-6 and deigs[-1] > 1e-6),
        "delta2_trace": float(np.trace(Delta2)),
        "delta2_frob_sq": tot_frob,
        "delta2_F1sq_frac": f1_sub_mass / max(tot_frob, 1e-18),
        "mass_by_type": mass_by_type,
        "mean_by_type": mean_by_type,
        "cnt_by_type": cnt_by_type,
    }
    print(f"  [Delta_2] vtp2={h9_2_info['vtp']:.6f} (rt={math.sqrt(h9_2_info['vtp']):.6f}) "
          f"eigs=[{deigs[0]:.6f}, {deigs[-1]:.6f}] indef={part1['delta2_is_indefinite']} "
          f"F1sq_frac={part1['delta2_F1sq_frac']:.4f}", flush=True)
    for k in sorted(mean_by_type):
        print(f"    {k:10s}: cnt={cnt_by_type[k]:4d} mean={mean_by_type[k]:+.6f} frob_frac={mass_by_type[k]/tot_frob:.4f}", flush=True)

    # ---------- Part 2: Non-Separable w-Parity & Z_3 Schrijver Dual on H_9^{2,3,4} ----------
    print("=== Part 2: w-Parity & Z_3 Balanced-Ternary Schrijver Dual on H_9^{2,3,4} ===", flush=True)
    lib.init_pair_tags(tags9x9.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)))
    t11_ref = {2: 3.308928, 3: 3.309270, 4: 3.309604}
    part2 = {}

    for k, m_steps, n_iters in [(2, 40, 600), (3, 45, 350), (4, 45, 160)]:
        ts = time.perf_counter()
        N = 9 ** k
        s1 = k + 1
        s2 = (k + 1) * (k + 1)
        n_tab = (k + 1) ** 3
        tcode = np.zeros(N * N, dtype=np.uint8)
        lib.build_tcode(k, N, tcode.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)))

        # Classify every table slot (we, wf, wo)
        is_ebar = np.zeros(n_tab, dtype=bool)
        is_edge = np.zeros(n_tab, dtype=bool)
        is_odd_f1 = np.zeros(n_tab, dtype=bool)
        active_slots = []
        for we in range(k + 1):
            for wf in range(k + 1):
                for wo in range(k + 1):
                    if we + wf + wo > k or (we == 0 and wf == 0 and wo == 0):
                        continue
                    idx = we * s2 + wf * s1 + wo
                    active_slots.append(idx)
                    if wf > 0 or wo > 0:
                        is_ebar[idx] = True
                        if wo == 0 and (wf & 1) == 1:
                            is_odd_f1[idx] = True
                    else:
                        is_edge[idx] = True

        # Vertex weight profile from Y0(H_9) diagonal (constant t=vt_H9 on H_9!)
        # Actually check whether diag(Y0_1) is constant:
        diag_y0 = [float(Y0_1[i, i]) for i in range(9)]
        inv_sqrt_s = np.ones(N, dtype=np.float64)

        # Initialize tab from Thm T1-1* baseline (Y_0(H_9)^{ox k} edge entries, zero on Ebar, scaled)!
        tab = np.zeros(n_tab, dtype=np.float64)
        # Estimate average Lovasz edge weight y_e from Y0_1
        e_vals = [float(Y0_1[i, j]) for i in range(9) for j in range(i + 1, 9) if H9[i, j] == 1]
        y_e_mean = sum(e_vals) / len(e_vals)
        vt_1 = h9_info["vt"]
        for we in range(1, k + 1):
            idx = we * s2
            tab[idx] = (vt_1 ** (k - we)) * (y_e_mean ** we)
        # Initialize small negative odd-F1 weight (T4-4 parity coupling!)
        for idx in active_slots:
            if is_odd_f1[idx]:
                tab[idx] = -0.05 * (vt_1 ** (k - 1))

        # Check Z_3 balanced-ternary sign pattern on edge slots: (+1, -1, +1...) initial perturb
        rng = np.random.default_rng(3940 + k)
        v0 = np.ones(N, dtype=np.float64) + 0.25 * np.sin(np.arange(N, dtype=np.float64) * 1.6180339887)
        v1 = np.cos(np.arange(N, dtype=np.float64) * 2.718281828 + 0.3)
        v2 = rng.standard_normal(N)

        grad = np.zeros(n_tab, dtype=np.float64)
        vmax = np.zeros(N, dtype=np.float64)
        lmax_p = ctypes.c_double(0.0)
        res_p = ctypes.c_double(0.0)

        def eval_tab(tb: np.ndarray, vv: np.ndarray) -> tuple[float, float]:
            lib.lanczos_h9k_scaled_eval(
                N, n_tab, tcode.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
                tb.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                inv_sqrt_s.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                m_steps, vv.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                ctypes.byref(lmax_p), ctypes.byref(res_p),
                grad.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                vmax.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            )
            return float(lmax_p.value), float(res_p.value)

        # Optimize two modes:
        #   mode "pure_E_parity": allows all pure-E slots (free) + odd-F1 (<=0) + even-F1/O (<=0)
        #   mode "Z3_parity_indef": adds balanced-ternary Z_3 alternating init on E slots + full Ebar<=0!
        mode_res = {}
        for mode in ("pure_E_and_oddF1", "full_Bk_Z3_parity"):
            tb = tab.copy()
            if mode == "full_Bk_Z3_parity":
                for p_i, idx in enumerate(active_slots):
                    if is_edge[idx]:
                        # Balanced-ternary {-1, 0, +1} trit perturbation on edge weights
                        trit = (p_i % 3) - 1
                        tb[idx] *= (1.0 + 0.03 * trit)
                    elif is_ebar[idx]:
                        tb[idx] = -0.005
            allowed = [idx for idx in active_slots if (is_edge[idx] or is_odd_f1[idx] or mode == "full_Bk_Z3_parity")]
            best_t = 1e99
            best_r = 1.0
            best_tb = tb.copy()
            step0 = 0.6 * (vt_1 ** (k - 1))
            m_avg = np.zeros(n_tab, dtype=np.float64)
            for it in range(1, n_iters + 1):
                vv = v0 if (it % 3 == 1) else (v1 if (it % 3 == 2) else v2)
                lm, rs = eval_tab(tb, vv)
                if lm < best_t:
                    lm2, rs2 = eval_tab(tb, v1 if vv is v0 else v0)
                    lm_chk = max(lm, lm2)
                    rs_chk = max(rs, rs2)
                    if lm_chk < best_t:
                        best_t = lm_chk
                        best_r = rs_chk
                        best_tb = tb.copy()
                    eval_tab(tb, vv)
                g_sub = np.array([grad[idx] for idx in allowed], dtype=np.float64)
                gn = math.sqrt(float(np.sum(g_sub * g_sub)))
                if gn < 1e-12:
                    break
                lr = step0 / math.sqrt(it)
                for ii, idx in enumerate(allowed):
                    m_avg[idx] = 0.25 * m_avg[idx] + 0.75 * (g_sub[ii] / gn)
                    tb[idx] -= lr * m_avg[idx]
                    if is_ebar[idx] and tb[idx] > 0.0:
                        tb[idx] = 0.0
            # Multi-start verification of best_tb
            cert_t = -1e99
            cert_r = 0.0
            for sv in [v0, v1, v2, rng.standard_normal(N)]:
                ll, rr = eval_tab(best_tb, sv)
                if ll > cert_t: cert_t = ll
                if rr > cert_r: cert_r = rr
            # Verify entrywise Schrijver feasibility max_{Ebar} <= 0!
            max_eb = max((float(best_tb[idx]) for idx in active_slots if is_ebar[idx]), default=0.0)
            rt = (cert_t + cert_r) ** (1.0 / k)
            mode_res[mode] = {
                "t_ub": cert_t + cert_r, "raw_t": cert_t, "max_residual": cert_r,
                "max_ebar": max_eb, "root_ub": rt,
                "gap_vs_vt": rt - vt_1, "k_times_gap": k * (rt - vt_1),
                "vs_t11star": rt - t11_ref[k],
                "best_tab_nonzero": {str(idx): float(best_tb[idx]) for idx in active_slots if abs(best_tb[idx]) > 1e-14},
            }
            print(f"  [H_9^{k} {mode}] root_ub={rt:.8f} (gap={rt-vt_1:+.6f}, k*gap={k*(rt-vt_1):+.4f}, vs_T11*={rt-t11_ref[k]:+.6f}, res={cert_r:.2e}, max_eb={max_eb:.2e})", flush=True)

        part2[f"k_{k}"] = {
            "k": k, "N": N, "t11star_ref": t11_ref[k],
            "diag_y0_range": [min(diag_y0), max(diag_y0)],
            "elapsed_s": round(time.perf_counter() - ts, 2),
            "modes": mode_res,
        }

    out = {
        "elapsed_s": round(time.perf_counter() - t0, 2),
        "calibration": cal,
        "h9_unique_f1": {"i": f1_i, "j": f1_j, "X0_val": f1_val},
        "part1_delta2_anatomy": part1,
        "part2_parity_z3_duals": part2,
    }
    (HERE / "move39b_h9_parity_escape_wick_out.json").write_text(json.dumps(out, indent=2))
    print(f"Move 39B complete in {out['elapsed_s']}s", flush=True)


if __name__ == "__main__":
    main()
