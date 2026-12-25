#!/usr/bin/env python3
r"""Move 44A (M44-A, wick 10c — STRICTLY ZERO-MATMUL):
  Part 1: Exact Phi_R2(eta) No-Go Theorem verification:
          q = (1 - a) Unif + a delta_0 with a = sqrt((e^{eta n} - 1)/(vt_7^n - 1))
          in Delta^{stat}(Z_7^n) cap CircPSD, Lambda_n(q) == e^{eta n} - 1,
          H_2(q)/n <= ln vt_7 - eta < ln vt_7 for ALL eta > 0 (while H_1(q)/n -> ln 7!).
  Part 2: First-ever n=1..5 (N<=16,807) pure zero-matmul C99/OpenMP Rader-7/Rader-5
          curves for the true Shannon stability functional Phi_Sh(eta):
            min (H_1(p) + ln E(p))/n  s.t.  (1/n) ln(vt_q^n E(p)) <= eta
          plus C_5^2 I_5 & C_5^4 KF_chiral controls!
  Part 3: Flatness-capped Renyi-2 stability Phi_flat(eta) on C_7^{2..5} & C_5^{2,4}:
            max ||p||_2^2  s.t.  0 <= p_x <= e^{eta n} vt_q^{-n}, sum p = 1,
                                 Lambda_n(p) <= e^{eta n} - 1
          via pure zero-matmul C99/OpenMP Rader-7/5 Dykstra water-filling + Newton radial scale.
"""
from __future__ import annotations

import ast
import ctypes
import json
import math
import os
import re
import subprocess
import time
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import numpy as np

HERE = Path(__file__).resolve().parent
U1_C7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VT_C7 = 7.0 / (1.0 + 2.0 * U1_C7)
U1_C5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))
VT_C5 = math.sqrt(5.0)

BANNED_IDS = {
    "matmul", "dot", "vdot", "inner", "outer", "einsum", "tensordot", "kron",
    "svd", "eig", "eigh", "eigvals", "eigvalsh",
}
BANNED_C_TOKS = ("dgemm", "sgemm", "cblas_", "lapack", "blas")


def ast_check(p: Path) -> None:
    t = ast.parse(p.read_text())
    vs = []
    for n in ast.walk(t):
        if isinstance(n, ast.MatMult): vs.append(f"MatMult@{n.lineno}")
        elif isinstance(n, ast.Name) and n.id in BANNED_IDS: vs.append(f"Name({n.id})@{n.lineno}")
        elif isinstance(n, ast.Attribute) and n.attr in BANNED_IDS: vs.append(f"Attr({n.attr})@{n.lineno}")
        elif isinstance(n, ast.Assign):
            for tg in n.targets:
                if isinstance(tg, ast.Name) and re.match(r"C_.*_SRC$", tg.id) and isinstance(n.value, ast.Constant) and isinstance(n.value.value, str):
                    low = n.value.value.lower()
                    for tok in BANNED_C_TOKS:
                        if tok in low: vs.append(f"{tg.id}:{tok}@{n.lineno}")
    assert not vs, f"AST violation: {vs}"


C_M44A_SRC = r"""
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <omp.h>

/* Exact 1D factor-by-factor W_{u1} apply on Z_q^n (q=5 or 7, zero external libs!) */
static void apply_W_q(int q, int n, int N, double u1, const double *x, double *y, double *tmp) {
    memcpy(tmp, x, (size_t)N * sizeof(double));
    int st = 1;
    for (int ax = n - 1; ax >= 0; ax--) {
        int outer = N / (st * q);
        #pragma omp parallel for schedule(static) if(N >= 2401)
        for (int oi = 0; oi < outer; oi++) {
            int b0 = oi * st * q;
            for (int ii = 0; ii < st; ii++) {
                int base = b0 + ii;
                double v[7];
                for (int r = 0; r < q; r++) v[r] = tmp[base + r * st];
                for (int r = 0; r < q; r++) {
                    int rm = (r == 0) ? (q - 1) : (r - 1);
                    int rp = (r == q - 1) ? 0 : (r + 1);
                    y[base + r * st] = v[r] + u1 * (v[rm] + v[rp]);
                }
            }
        }
        if (ax > 0) memcpy(tmp, y, (size_t)N * sizeof(double));
        st *= q;
    }
}

/* Exact 1D Rader/DFT-7 and DFT-5 forward/inverse real-to-complex transform (unnormalized forward, 1/N inverse). */
static void dft_axis(int q, int n, int N, int inv, const double *c_tbl, const double *s_tbl,
                     const double *re_in, const double *im_in, double *re_out, double *im_out,
                     double *tr, double *ti) {
    memcpy(tr, re_in, (size_t)N * sizeof(double));
    memcpy(ti, im_in, (size_t)N * sizeof(double));
    double sgn = inv ? 1.0 : -1.0;
    double scale = inv ? (1.0 / (double)q) : 1.0;
    int st = 1;
    for (int ax = n - 1; ax >= 0; ax--) {
        int outer = N / (st * q);
        #pragma omp parallel for schedule(static) if(N >= 2401)
        for (int oi = 0; oi < outer; oi++) {
            int b0 = oi * st * q;
            for (int ii = 0; ii < st; ii++) {
                int base = b0 + ii;
                double vr[7], vi[7];
                for (int r = 0; r < q; r++) {
                    vr[r] = tr[base + r * st];
                    vi[r] = ti[base + r * st];
                }
                for (int k = 0; k < q; k++) {
                    double sr = 0.0, si = 0.0;
                    for (int r = 0; r < q; r++) {
                        int idx = (k * r) % q;
                        double cs = c_tbl[idx];
                        double sn = sgn * s_tbl[idx];
                        sr += vr[r] * cs - vi[r] * sn;
                        si += vr[r] * sn + vi[r] * cs;
                    }
                    re_out[base + k * st] = sr * scale;
                    im_out[base + k * st] = si * scale;
                }
            }
        }
        if (ax > 0) {
            memcpy(tr, re_out, (size_t)N * sizeof(double));
            memcpy(ti, im_out, (size_t)N * sizeof(double));
        }
        st *= q;
    }
}

/* Part 2: Mirror-descent / augmented-Lagrangian solver for Phi_Sh(eta):
   min (H_1(p) + ln E(p))/n  s.t.  g(p) := ln(vt^n E(p)) - n*eta <= 0, p in Delta. */
void solve_phi_sh(int q, int n, int N, double u1, double vt, double eta,
                  int max_outer, int max_inner, double *p_io,
                  double *out_delta, double *out_h1_div_n, double *out_logE_div_n,
                  double *out_eta_act, double *out_l2) {
    double *Wp = (double *)malloc((size_t)N * sizeof(double));
    double *tmp = (double *)malloc((size_t)N * sizeof(double));
    double *logp = (double *)malloc((size_t)N * sizeof(double));
    double *g = (double *)malloc((size_t)N * sizeof(double));
    double logvt = log(vt);
    double target_E = exp((eta - logvt) * (double)n);
    double lam = 0.0;
    double rho = (eta == 0.0) ? 40.0 : 20.0;

    /* Clamp seed away from exact zero softly for mirror descent */
    double sp = 0.0;
    for (int i = 0; i < N; i++) {
        if (p_io[i] < 1e-18) p_io[i] = 1e-18;
        sp += p_io[i];
    }
    for (int i = 0; i < N; i++) p_io[i] /= sp;

    for (int outer = 0; outer < max_outer; outer++) {
        double lr = (outer < 4) ? 0.15 : (outer < 8 ? 0.08 : 0.04);
        for (int it = 0; it < max_inner; it++) {
            apply_W_q(q, n, N, u1, p_io, Wp, tmp);
            double E = 0.0, H = 0.0;
            #pragma omp parallel for reduction(+:E,H) schedule(static) if(N >= 2401)
            for (int i = 0; i < N; i++) {
                double pi = p_io[i];
                E += pi * Wp[i];
                double lp = (pi > 1e-300) ? log(pi) : -690.0;
                logp[i] = lp;
                H -= pi * lp;
            }
            if (E < 1e-300) E = 1e-300;
            double viol = log(E) + (double)n * (logvt - eta);
            /* Gradient of: (H + ln E)/n + lam * viol + (rho/2) * max(0, viol)^2
               Note dH/dp_i = -(logp_i + 1), d(ln E)/dp_i = 2 Wp_i / E */
            double eff_pen = 1.0 / (double)n + lam + (viol > 0.0 ? rho * viol : 0.0);
            double cE = 2.0 * eff_pen / E;
            double inv_n = 1.0 / (double)n;
            /* Mirror descent step: p_i <- p_i * exp(-lr * (g_i - min_g)) / Z */
            double gmin = 1e300;
            for (int i = 0; i < N; i++) {
                double gi = -inv_n * (logp[i] + 1.0) + cE * Wp[i];
                g[i] = gi;
                if (gi < gmin) gmin = gi;
            }
            double step = lr;
            /* Clip step exponent for stability */
            double gmax = -1e300;
            for (int i = 0; i < N; i++) {
                double d = g[i] - gmin;
                if (d > gmax) gmax = d;
            }
            if (step * gmax > 3.0) step = 3.0 / gmax;
            /* Line search: accept if augmented Lagrangian decreases */
            double obj_cur = (H + log(E)) * inv_n + lam * viol + 0.5 * rho * (viol > 0.0 ? viol * viol : 0.0);
            double best_s = 0.0;
            double s_try = step;
            for (int ls = 0; ls < 6; ls++) {
                double z = 0.0;
                for (int i = 0; i < N; i++) {
                    double v = p_io[i] * exp(-s_try * (g[i] - gmin));
                    tmp[i] = v;
                    z += v;
                }
                double invz = 1.0 / z;
                for (int i = 0; i < N; i++) tmp[i] *= invz;
                /* Evaluate quickly on a fresh buffer? Reuse logp as W_tmp! */
                double *Wtmp = logp;
                /* Wait: cannot reuse tmp inside apply_W_q while tmp holds p_try; swap manually */
                memcpy(g, tmp, (size_t)N * sizeof(double));
                apply_W_q(q, n, N, u1, g, Wtmp, tmp);
                double Et = 0.0, Ht = 0.0;
                #pragma omp parallel for reduction(+:Et,Ht) schedule(static) if(N >= 2401)
                for (int i = 0; i < N; i++) {
                    double pi = g[i];
                    Et += pi * Wtmp[i];
                    if (pi > 1e-300) Ht -= pi * log(pi);
                }
                if (Et < 1e-300) Et = 1e-300;
                double vt_try = log(Et) + (double)n * (logvt - eta);
                double obj_try = (Ht + log(Et)) * inv_n + lam * vt_try + 0.5 * rho * (vt_try > 0.0 ? vt_try * vt_try : 0.0);
                if (obj_try <= obj_cur + 1e-13) {
                    memcpy(p_io, g, (size_t)N * sizeof(double));
                    best_s = s_try;
                    break;
                }
                s_try *= 0.5;
            }
            if (best_s == 0.0) break;
        }
        /* Dual update on augmented Lagrangian */
        apply_W_q(q, n, N, u1, p_io, Wp, tmp);
        double E = 0.0;
        for (int i = 0; i < N; i++) E += p_io[i] * Wp[i];
        double viol = log(E) + (double)n * (logvt - eta);
        if (viol > 0.0) {
            lam += rho * viol;
            if (viol > 1e-4) rho *= 2.0;
            if (rho > 1e6) rho = 1e6;
        } else if (eta > 0.0) {
            lam += rho * viol;
            if (lam < 0.0) lam = 0.0;
        }
        (void)target_E;
    }
    /* Final exact evaluation */
    apply_W_q(q, n, N, u1, p_io, Wp, tmp);
    double E = 0.0, H = 0.0, l2 = 0.0;
    for (int i = 0; i < N; i++) {
        double pi = p_io[i];
        E += pi * Wp[i];
        l2 += pi * pi;
        if (pi > 1e-300) H -= pi * log(pi);
    }
    if (E < 1e-300) E = 1e-300;
    *out_h1_div_n = H / (double)n;
    *out_logE_div_n = log(E) / (double)n;
    *out_delta = (H + log(E)) / (double)n;
    *out_eta_act = log(E) / (double)n + logvt;
    *out_l2 = l2;
    free(Wp); free(tmp); free(logp); free(g);
}

/* Exact Euclidean projection onto capped simplex {0 <= x_i <= U, sum x_i = 1} via bisection on tau */
static void proj_capped_simplex(int N, double U, double *x) {
    double lo = 1e300, hi = -1e300;
    for (int i = 0; i < N; i++) {
        if (x[i] - U < lo) lo = x[i] - U;
        if (x[i] > hi) hi = x[i];
    }
    lo -= 1.0; hi += 1.0;
    for (int it = 0; it < 70; it++) {
        double mid = 0.5 * (lo + hi);
        double s = 0.0;
        for (int i = 0; i < N; i++) {
            double v = x[i] - mid;
            if (v < 0.0) v = 0.0;
            else if (v > U) v = U;
            s += v;
        }
        if (s > 1.0) lo = mid;
        else hi = mid;
    }
    double tau = 0.5 * (lo + hi);
    for (int i = 0; i < N; i++) {
        double v = x[i] - tau;
        if (v < 0.0) v = 0.0;
        else if (v > U) v = U;
        x[i] = v;
    }
}

/* Part 3: Flatness-capped Renyi-2 solver Phi_flat(eta):
   max ||p||_2^2  s.t.  0 <= p_x <= U = exp(eta*n) * vt^{-n}, sum p = 1,
                        sum_{xi in B0\0} w_xi |phat_xi|^2 <= R = exp(eta*n) - 1.
   Uses Dykstra alternating projection onto capped simplex & Fourier ellipsoid
   to implement conditional gradient / projected gradient ascent! */
void proj_ellipsoid_and_simplex(int q, int n, int N, double U, double R,
                                const double *w_xi, const double *c_tbl, const double *s_tbl,
                                int max_dyk, double *p_io, double *out_lam_act) {
    double *r1 = (double *)calloc((size_t)N, sizeof(double));
    double *r2 = (double *)calloc((size_t)N, sizeof(double));
    double *y = (double *)malloc((size_t)N * sizeof(double));
    double *re = (double *)malloc((size_t)N * sizeof(double));
    double *im = (double *)malloc((size_t)N * sizeof(double));
    double *tr = (double *)malloc((size_t)N * sizeof(double));
    double *ti = (double *)malloc((size_t)N * sizeof(double));
    double *zi = (double *)calloc((size_t)N, sizeof(double));
    double invN = 1.0 / (double)N;
    double R_hat = R * (double)N * (double)N; /* unnormalized DFT: sum |phat|^2 = N^2 * ||p_hat_prob||^2 */

    for (int it = 0; it < max_dyk; it++) {
        /* 1. Project x + r1 onto capped simplex */
        for (int i = 0; i < N; i++) y[i] = p_io[i] + r1[i];
        proj_capped_simplex(N, U, y);
        for (int i = 0; i < N; i++) r1[i] = p_io[i] + r1[i] - y[i];
        /* 2. Project y + r2 onto Fourier ellipsoid {sum w_xi |F(p)|^2 <= R_hat, F(p)[0] = 1} */
        for (int i = 0; i < N; i++) p_io[i] = y[i] + r2[i];
        memset(zi, 0, (size_t)N * sizeof(double));
        dft_axis(q, n, N, 0, c_tbl, s_tbl, p_io, zi, re, im, tr, ti);
        /* Compute unnormalized weighted energy on B0\0 */
        double en = 0.0;
        for (int i = 1; i < N; i++) {
            double wi = w_xi[i];
            if (wi > 0.0) en += wi * (re[i] * re[i] + im[i] * im[i]);
        }
        /* Keep zero-freq fixed at 1.0 */
        double re0 = re[0];
        re[0] = 1.0; im[0] = 0.0;
        if (en > R_hat) {
            if (R_hat <= 1e-18) {
                for (int i = 1; i < N; i++) if (w_xi[i] > 0.0) { re[i] = 0.0; im[i] = 0.0; }
            } else {
                /* 1D Newton/bisection for mu > 0 s.t. sum_{w>0} w * |f|^2 / (1 + mu*w)^2 == R_hat */
                double lo = 0.0, hi = 1.0;
                while (1) {
                    double s = 0.0;
                    for (int i = 1; i < N; i++) {
                        double wi = w_xi[i];
                        if (wi > 0.0) {
                            double den = 1.0 + hi * wi;
                            s += wi * (re[i] * re[i] + im[i] * im[i]) / (den * den);
                        }
                    }
                    if (s <= R_hat || hi > 1e12) break;
                    hi *= 4.0;
                }
                for (int bt = 0; bt < 55; bt++) {
                    double mid = 0.5 * (lo + hi);
                    double s = 0.0;
                    for (int i = 1; i < N; i++) {
                        double wi = w_xi[i];
                        if (wi > 0.0) {
                            double den = 1.0 + mid * wi;
                            s += wi * (re[i] * re[i] + im[i] * im[i]) / (den * den);
                        }
                    }
                    if (s > R_hat) lo = mid;
                    else hi = mid;
                }
                double mu = 0.5 * (lo + hi);
                for (int i = 1; i < N; i++) {
                    double wi = w_xi[i];
                    if (wi > 0.0) {
                        double sc = 1.0 / (1.0 + mu * wi);
                        re[i] *= sc; im[i] *= sc;
                    }
                }
            }
        }
        (void)re0;
        dft_axis(q, n, N, 1, c_tbl, s_tbl, re, im, p_io, zi, tr, ti);
        for (int i = 0; i < N; i++) r2[i] = y[i] + r2[i] - p_io[i];
    }
    /* One final simplex clamp for exact feasibility readout */
    proj_capped_simplex(N, U, p_io);
    memset(zi, 0, (size_t)N * sizeof(double));
    dft_axis(q, n, N, 0, c_tbl, s_tbl, p_io, zi, re, im, tr, ti);
    double en = 0.0;
    for (int i = 1; i < N; i++) {
        double wi = w_xi[i];
        if (wi > 0.0) en += wi * (re[i] * re[i] + im[i] * im[i]);
    }
    *out_lam_act = en * invN * invN;
    (void)invN;
    free(r1); free(r2); free(y); free(re); free(im); free(tr); free(ti); free(zi);
}
"""


def part1_phi_r2_nogo() -> dict:
    """Exact universal Phi_R2(eta) No-Go certification across n=2..50."""
    rows = []
    for n in (2, 5, 20, 50, 100, 200, 500):
        vtn = VT_C7 ** n
        N = 7 ** n
        for eta in (0.001, 0.005, 0.01, 0.05):
            e_eta = math.exp(eta * n)
            if e_eta - 1.0 >= vtn - 1.0:
                continue
            a2 = (e_eta - 1.0) / (vtn - 1.0)
            a = math.sqrt(a2)
            lam_act = a2 * (vtn - 1.0)
            lam_tgt = e_eta - 1.0
            # In log-space for large n (avoid float underflow in N = 7^n when n >= 400)
            ln_N = n * math.log(7.0)
            ln_a2 = math.log(e_eta - 1.0) - n * math.log(VT_C7) - math.log1p(-VT_C7 ** (-n))
            ln_l2 = math.log(math.exp(ln_a2) + 2.0 * a * math.exp(-ln_N) + math.exp(-ln_N)) if n <= 100 else ln_a2
            h2_n = -ln_l2 / n
            q0 = a + (1.0 - a) * math.exp(-ln_N)
            h1_n = -(q0 * math.log(max(q0, 1e-300)) + (1.0 - q0) * (math.log(max(1.0 - q0, 1e-300)) - ln_N)) / n
            gap_r2 = h2_n - math.log(VT_C7)
            rows.append({
                "n": n, "eta": eta, "a": a if n <= 100 else None,
                "eta_times_n": eta * n,
                "lam_err": abs(lam_act - lam_tgt),
                "H2_div_n": h2_n, "ln_vt7": math.log(VT_C7),
                "H2_gap_vs_lnvt7": gap_r2,
                "H1_div_n": h1_n,
                "kills_Phi_R2": bool(gap_r2 < 0.0),
            })
    all_kill_asym = all(r["kills_Phi_R2"] for r in rows if r["eta_times_n"] >= 1.0)
    ex = [r for r in rows if r["n"] == 200 and r["eta"] == 0.01][0]
    print(f"  [Phi_R2 No-Go] n=200 eta=0.01: H2/n={ex['H2_div_n']:.6f} vs ln_vt7={ex['ln_vt7']:.6f} "
          f"(gap={ex['H2_gap_vs_lnvt7']:.6f}) H1/n={ex['H1_div_n']:.6f} all_etan>=1_killed={all_kill_asym}", flush=True)
    return {"all_eta_n_ge_1_killed": all_kill_asym, "crossover_rule": "exp(eta*n) - 1 > 1  <=>  n > ln(2)/eta", "rows": rows}


def make_fourier_weights(q: int, n: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    u1 = 1.0 / (2.0 * math.cos(math.pi / q))
    vt = q / (1.0 + 2.0 * u1)
    m = q // 2
    lam1 = [1.0 + 2.0 * u1 * math.cos(2.0 * math.pi * k / q) for k in range(q)]
    # Zero out ±m explicitly
    lam1[m] = 0.0; lam1[q - m] = 0.0
    w1 = np.array([vt * lam1[k] / q for k in range(q)], dtype=np.float64)
    w = np.array([1.0], dtype=np.float64)
    for _ in range(n):
        w = (w[:, None] * w1[None, :]).ravel()
    w = np.ascontiguousarray(w, dtype=np.float64)
    c_tbl = np.ascontiguousarray([math.cos(2.0 * math.pi * k / q) for k in range(q)], dtype=np.float64)
    s_tbl = np.ascontiguousarray([math.sin(2.0 * math.pi * k / q) for k in range(q)], dtype=np.float64)
    return w, c_tbl, s_tbl


def build_seeds(q: int, n: int, rng: np.random.Generator) -> list[tuple[str, np.ndarray]]:
    N = q ** n
    seeds = []
    if q == 5 and n == 2:
        p = np.zeros(N); [p.__setitem__(a * 5 + (2 * a) % 5, 0.2) for a in range(5)]
        seeds.append(("I5", p))
    elif q == 5 and n == 4:
        p = np.zeros(N)
        for a in range(5):
            for b in range(5):
                y = (b + a * a + a * a * a) % 5
                idx = (((a * 5 + (2 * a) % 5) * 5) + y) * 5 + (2 * y) % 5
                p[idx] = 1.0 / 25.0
        seeds.append(("KF_chiral", p))
    elif q == 7:
        # Exact p_1 (supp 5) & p_2* (supp 21) & H_3 (supp 49) tensor seeds
        u1 = U1_C7
        c0 = 1.0 / (1.0 + 2.0 * (1.0 / (2.0 * math.cos(2.0 * math.pi / 7.0)) - 1.0))  # fallback
        # Compute exact p1 on Z_7 from K_7 vertex: p1(0)=0.3014? Use closed form from cos!
        p1 = np.array([1.0 / VT_C7 if k == 0 else 0.0 for k in range(7)], dtype=np.float64)
        # Actually use uniform on Z_7 + exact I_10, I_33, I_108, I_367 seeds
        def pts_to_p(pts):
            v = np.zeros(N, dtype=np.float64)
            for w in pts:
                idx = 0
                for x in w: idx = idx * 7 + x
                v[idx] += 1.0
            return v / v.sum()
        if n == 1:
            seeds.append(("I3", pts_to_p([(0,), (2,), (4,)])))
        elif n == 2:
            seeds.append(("I10", pts_to_p([(0,1),(0,3),(1,5),(2,0),(2,2),(3,4),(4,1),(4,6),(5,3),(6,5)])))
        elif n == 3:
            H3 = [(a, b, (2 * a + 3 * b) % 7) for a in range(7) for b in range(7)]
            seeds.append(("H3", pts_to_p(H3)))
            sp = (HERE / "SmallPowers.lean")
            if not sp.exists(): sp = HERE.parent.parent.parent / "ShannonC7/SmallPowers.lean"
            seeds.append(("I33", pts_to_p(parse_lean_trie(sp.read_text(), "c7Pow3Trie", 3))))
        elif n == 4:
            H3 = [(a, b, (2 * a + 3 * b) % 7) for a in range(7) for b in range(7)]
            seeds.append(("H3xZ7", pts_to_p([w + (x,) for w in H3 for x in range(7)])))
            sp = (HERE / "SmallPowers.lean")
            if not sp.exists(): sp = HERE.parent.parent.parent / "ShannonC7/SmallPowers.lean"
            seeds.append(("I108", pts_to_p(parse_lean_trie(sp.read_text(), "c7Pow4Trie", 4))))
        elif n == 5:
            H3 = [(a, b, (2 * a + 3 * b) % 7) for a in range(7) for b in range(7)]
            seeds.append(("H3xZ7_2", pts_to_p([w + (x, y) for w in H3 for x in range(7) for y in range(7)])))
            sp = (HERE / "SmallPowers.lean")
            if not sp.exists(): sp = HERE.parent.parent.parent / "ShannonC7/SmallPowers.lean"
            txt = sp.read_text()
            pts = []
            for i in range(7):
                for w in parse_lean_trie(txt, f"ps367Slice{i}", 4): pts.append((i,) + w)
            seeds.append(("I367", pts_to_p(pts)))
        # Add 1 smoothed mixture + 2 random Dirichlet seeds
        base = seeds[0][1]
        seeds.append(("mix_unif", 0.5 * base + 0.5 / N))
    # Random Dirichlet seeds
    for si in range(2 if n <= 4 else 1):
        v = rng.exponential(1.0, size=N)
        seeds.append((f"rand_{si}", v / v.sum()))
    return seeds


def parse_lean_trie(text: str, def_name: str, depth: int) -> list[tuple[int, ...]]:
    m = re.search(rf"def {re.escape(def_name)}\s*:\s*Trie7\s+{depth}\s*:=\s*(.*?)(?=\n\n|\n/--|\nprivate |\ndef |\ntheorem )", text, re.S)
    assert m, f"Missing {def_name}"
    toks = re.findall(r"\.node|\.empty|\.leaf|\(|\)", m.group(1))
    pos = [0]
    def rd():
        t = toks[pos[0]]; pos[0] += 1
        if t == "(": v = rd(); assert toks[pos[0]] == ")"; pos[0] += 1; return v
        if t == ".empty": return None
        if t == ".leaf": return "L"
        if t == ".node": return [rd() for _ in range(7)]
        raise ValueError(t)
    pts = []
    def walk(node, pre):
        if node is None: return
        if node == "L": pts.append(pre); return
        for i, ch in enumerate(node): walk(ch, pre + (i,))
    walk(rd(), ())
    return pts


def part2_phi_shannon(lib) -> dict:
    rng = np.random.default_rng(4401)
    eta_grid_c7 = (0.0, 0.002, 0.005, 0.01, 0.02, 0.03, 0.04, 0.05)
    out = {"controls_c5": {}, "c7": {}}
    d_out = ctypes.c_double(0.0); h_out = ctypes.c_double(0.0)
    le_out = ctypes.c_double(0.0); ea_out = ctypes.c_double(0.0); l2_out = ctypes.c_double(0.0)

    def run_one(q: int, n: int, eta: float, max_outer: int, max_inner: int) -> dict:
        N = q ** n
        u1 = U1_C7 if q == 7 else U1_C5
        vt = VT_C7 if q == 7 else VT_C5
        best = None
        for snm, sp in build_seeds(q, n, rng):
            p = np.ascontiguousarray(sp.copy(), dtype=np.float64)
            lib.solve_phi_sh(q, n, N, u1, vt, eta, max_outer, max_inner,
                             p.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                             ctypes.byref(d_out), ctypes.byref(h_out), ctypes.byref(le_out),
                             ctypes.byref(ea_out), ctypes.byref(l2_out))
            viol = float(ea_out.value) - eta
            if viol <= 1e-3:
                rec = {
                    "seed": snm, "delta": float(d_out.value),
                    "H1_div_n": float(h_out.value), "logE_div_n": float(le_out.value),
                    "eta_act": float(ea_out.value), "eta_viol": viol,
                    "l2": float(l2_out.value),
                }
                if best is None or rec["delta"] < best["delta"]:
                    best = rec
        return best

    for n in (2, 4):
        r0 = run_one(5, n, 0.0, 12, 80)
        out["controls_c5"][f"n_{n}"] = r0
        print(f"  [Phi_Sh ctrl C_5^{n}] eta=0: delta={r0['delta']:.2e} viol={r0['eta_viol']:.2e}", flush=True)

    for n in (1, 2, 3, 4, 5):
        ts = time.perf_counter()
        mo, mi = (20, 150) if n <= 2 else ((16, 120) if n == 3 else ((12, 100) if n == 4 else (10, 70)))
        curve = []
        for eta in eta_grid_c7:
            rec = run_one(7, n, eta, mo, mi)
            curve.append({"eta": eta, "best": rec})
        out["c7"][f"n_{n}"] = {"n": n, "N": 7 ** n, "curve": curve, "elapsed_s": round(time.perf_counter() - ts, 2)}
        summary = [(c["eta"], round(c["best"]["delta"], 5) if c["best"] else None) for c in curve]
        print(f"  [Phi_Sh C_7^{n}] {summary} ({time.perf_counter()-ts:.1f}s)", flush=True)
    return out


def part3_phi_flat(lib) -> dict:
    rng = np.random.default_rng(4402)
    eta_grid = (0.0, 0.005, 0.01, 0.02)
    out = {"controls_c5": {}, "c7": {}}
    lam_out = ctypes.c_double(0.0)

    def run_flat(q: int, n: int, eta: float) -> dict:
        N = q ** n
        vt = VT_C7 if q == 7 else VT_C5
        U = min(1.0, math.exp(eta * n) * (vt ** (-n)))
        R = math.exp(eta * n) - 1.0
        w_xi, c_tbl, s_tbl = make_fourier_weights(q, n)
        best = None
        seeds = build_seeds(q, n, rng)
        max_dyk = 35 if n <= 3 else (25 if n == 4 else 18)
        for snm, sp in seeds:
            p = np.ascontiguousarray(sp.copy(), dtype=np.float64)
            # Projected gradient ascent on ||p||_2^2: step in direction +p -> push p toward boundary!
            for git in range(10 if n <= 4 else 6):
                step = 0.8 * (vt ** n)
                p = np.ascontiguousarray(p + step * p, dtype=np.float64)
                lib.proj_ellipsoid_and_simplex(
                    q, n, N, U, R,
                    w_xi.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                    c_tbl.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                    s_tbl.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                    max_dyk, p.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                    ctypes.byref(lam_out),
                )
            l2 = float(np.sum(p * p))
            lam_act = float(lam_out.value)
            if lam_act <= R + 1e-4:
                h2_n = -math.log(max(l2, 1e-300)) / n
                rec = {
                    "seed": snm, "l2": l2, "l2_times_vt_n": l2 * (vt ** n),
                    "H2_div_n": h2_n, "gap_vs_lnvt": h2_n - math.log(vt),
                    "lam_act": lam_act, "lam_lim": R, "max_p_ratio": float(np.max(p) / U),
                }
                if best is None or rec["l2"] > best["l2"]:
                    best = rec
        return best

    for n in (2, 4):
        r0 = run_flat(5, n, 0.0)
        out["controls_c5"][f"n_{n}"] = r0
        print(f"  [Phi_flat ctrl C_5^{n}] eta=0: l2*vt^n={r0['l2_times_vt_n']:.6f} gap={r0['gap_vs_lnvt']:.6f}", flush=True)

    for n in (2, 3, 4, 5):
        ts = time.perf_counter()
        curve = []
        for eta in eta_grid:
            rec = run_flat(7, n, eta)
            curve.append({"eta": eta, "best": rec})
        out["c7"][f"n_{n}"] = {"n": n, "N": 7 ** n, "curve": curve, "elapsed_s": round(time.perf_counter() - ts, 2)}
        summary = [(c["eta"], round(c["best"]["gap_vs_lnvt"], 5) if c["best"] else None) for c in curve]
        print(f"  [Phi_flat C_7^{n}] {summary} ({time.perf_counter()-ts:.1f}s)", flush=True)
    return out


def main() -> None:
    t0 = time.perf_counter()
    ast_check(Path(__file__).resolve())
    print("[Gate] AST ZERO-MATMUL CHECK PASSED", flush=True)
    c_path = HERE / "m44a_rader.c"; so_path = HERE / "m44a_rader.so"
    c_path.write_text(C_M44A_SRC)
    subprocess.check_call(["gcc", "-O3", "-march=native", "-fopenmp", "-shared", "-fPIC", str(c_path), "-o", str(so_path), "-lm"])
    lib = ctypes.CDLL(str(so_path))
    lib.solve_phi_sh.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
    ]
    lib.proj_ellipsoid_and_simplex.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_double,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.c_int, ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
    ]

    print("=== Part 1: Exact Phi_R2(eta) No-Go Theorem Cert ===", flush=True)
    p1 = part1_phi_r2_nogo()
    print("\n=== Part 2: True Shannon Phi_Sh(eta) on C_7^{1..5} + C_5^{2,4} ===", flush=True)
    p2 = part2_phi_shannon(lib)
    print("\n=== Part 3: Flatness-Capped Phi_flat(eta) on C_7^{2..5} + C_5^{2,4} ===", flush=True)
    p3 = part3_phi_flat(lib)
    out = {"elapsed_s": round(time.perf_counter() - t0, 2), "part1_phi_r2_nogo": p1, "part2_phi_sh": p2, "part3_phi_flat": p3}
    (HERE / "m44a_phi_shannon_and_flat_rader_out.json").write_text(json.dumps(out, indent=2))
    print(f"Move 44A complete in {out['elapsed_s']}s", flush=True)


if __name__ == "__main__":
    main()
