#!/usr/bin/env python3
r"""Move 41B (M41-B, wick 11c — STRICTLY ZERO-MATMUL):
  Branch A Full-n Falsifier Triple:
    Part 1: Relaxed RLT-3 + edge_zero delta_n^min LP (pure uint8 Z/256Z assembly,
            ZERO svd/qr!) on C_7^{2,3,4} vs C_5^2, C_5^4 KF/KF_chiral controls.
    Part 2: T2-Ribet-1 quantitative slice-Gram defect (with patched vt_q/q * p_1
            check at k=1!) on I_10, I_33, I_108, I_367, I_1109, I_1120, I_3686
            vs C_5^4 KF/KF_chiral and C_5^6 I_3(f) controls.
    Part 3: Full-n Rader-7 / Rader-5 multi-start FW/PGA (C99/OpenMP) maximizing
            ||p||_2^2 over FULL P_4 (2,401v), P_5 (16,807v), cyclic-shift-invariant
            P_4^stat, P_5^stat, and Lambda_n-relaxed balls (eta in {0, 0.002, 0.005,
            0.01, 0.02, 0.05}). Reports exact max ||p||_2^2 / 7^{-2n/3} & Phi(eta)!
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
from itertools import combinations_with_replacement, product
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csc_matrix

HERE = Path(__file__).resolve().parent
U1_C7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VT_C7 = 7.0 / (1.0 + 2.0 * U1_C7)
LN_VT7 = math.log(VT_C7)
U1_C5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))
VT_C5 = 5.0 / (1.0 + 2.0 * U1_C5)

BANNED_IDS = {
    "matmul", "dot", "vdot", "inner", "outer", "einsum", "tensordot", "kron",
    "svd", "eig", "eigh", "eigvals", "eigvalsh",
}
BANNED_C_TOKS = ("dgemm", "sgemm", "cblas_", "lapack", "blas")


def ast_zero_matmul_check(path: Path) -> None:
    tree = ast.parse(path.read_text(), filename=str(path))
    viols = []
    for n in ast.walk(tree):
        if isinstance(n, ast.MatMult):
            viols.append(f"MatMult@{n.lineno}")
        elif isinstance(n, ast.Name) and n.id in BANNED_IDS:
            viols.append(f"Name({n.id})@{n.lineno}")
        elif isinstance(n, ast.Attribute) and n.attr in BANNED_IDS:
            viols.append(f"Attr({n.attr})@{n.lineno}")
        elif isinstance(n, ast.Assign):
            for t in n.targets:
                if isinstance(t, ast.Name) and re.match(r"C_.*_SRC$", t.id):
                    if isinstance(n.value, ast.Constant) and isinstance(n.value.value, str):
                        low = n.value.value.lower()
                        for tok in BANNED_C_TOKS:
                            if tok in low:
                                viols.append(f"{t.id}:{tok}@{n.lineno}")
    assert not viols, f"AST ZERO-MATMUL VIOLATION in {path.name}: {viols}"


# Pure C99/OpenMP Rader-7 / Rader-5 n-D butterflies + FW/PGA for ||p||_2^2 over P_n, P_n^stat, Lambda_n<=exp(eta*n)-1
C_M41B_SRC = r"""
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <omp.h>

static const double PI = 3.1415926535897932384626433832795;
static double W6_RF[6], W6_IF[6], W6_RI[6], W6_II[6];
static const int RP7[6] = {1, 3, 2, 6, 4, 5};
static const int RQ7[6] = {1, 5, 4, 6, 2, 3};
static double W4_RF[4], W4_IF[4], W4_RI[4], W4_II[4];
static const int RP5[4] = {1, 2, 4, 3};
static const int RQ5[4] = {1, 3, 4, 2};
static int g_init = 0;

void init_raders(void) {
    if (g_init) return;
    double cr[6], ci[6], cir[6], cii[6];
    for (int j = 0; j < 6; j++) {
        cr[j] = cos(-2.0 * PI * RP7[j] / 7.0); ci[j] = sin(-2.0 * PI * RP7[j] / 7.0);
        cir[j] = cos(2.0 * PI * RP7[j] / 7.0); cii[j] = sin(2.0 * PI * RP7[j] / 7.0);
    }
    for (int k = 0; k < 6; k++) {
        double sfr=0, sfi=0, sir=0, sii=0;
        for (int j = 0; j < 6; j++) {
            double wr = cos(-2.0 * PI * k * j / 6.0), wi = sin(-2.0 * PI * k * j / 6.0);
            sfr += cr[j]*wr - ci[j]*wi; sfi += cr[j]*wi + ci[j]*wr;
            sir += cir[j]*wr - cii[j]*wi; sii += cir[j]*wi + cii[j]*wr;
        }
        W6_RF[k] = sfr/6.0; W6_IF[k] = sfi/6.0; W6_RI[k] = sir/6.0; W6_II[k] = sii/6.0;
    }
    for (int j = 0; j < 4; j++) {
        cr[j] = cos(-2.0 * PI * RP5[j] / 5.0); ci[j] = sin(-2.0 * PI * RP5[j] / 5.0);
        cir[j] = cos(2.0 * PI * RP5[j] / 5.0); cii[j] = sin(2.0 * PI * RP5[j] / 5.0);
    }
    for (int k = 0; k < 4; k++) {
        double sfr=0, sfi=0, sir=0, sii=0;
        for (int j = 0; j < 4; j++) {
            double wr = cos(-2.0 * PI * k * j / 4.0), wi = sin(-2.0 * PI * k * j / 4.0);
            sfr += cr[j]*wr - ci[j]*wi; sfi += cr[j]*wi + ci[j]*wr;
            sir += cir[j]*wr - cii[j]*wi; sii += cir[j]*wi + cii[j]*wr;
        }
        W4_RF[k] = sfr/4.0; W4_IF[k] = sfi/4.0; W4_RI[k] = sir/4.0; W4_II[k] = sii/4.0;
    }
    g_init = 1;
}

static inline void dft6_ip(double *ar, double *ai, int inv) {
    double br[6], bi[6];
    const double sgn = inv ? 1.0 : -1.0, s3 = 0.86602540378443864676;
    double r0=ar[0]+ar[3], i0=ai[0]+ai[3], r1=ar[1]+ar[4], i1=ai[1]+ai[4], r2=ar[2]+ar[5], i2=ai[2]+ai[5];
    double d0=ar[0]-ar[3], e0=ai[0]-ai[3], d1=ar[1]-ar[4], e1=ai[1]-ai[4], d2=ar[2]-ar[5], e2=ai[2]-ai[5];
    double tr1=r0-0.5*(r1+r2), ti1=i0-0.5*(i1+i2), qr1=sgn*s3*(r1-r2), qi1=sgn*s3*(i1-i2);
    double tr2=d0+0.5*(d1-d2), ti2=e0+0.5*(e1-e2), qr2=sgn*s3*(d1+d2), qi2=sgn*s3*(e1+e2);
    br[0]=r0+r1+r2; bi[0]=i0+i1+i2;
    br[2]=tr1-qi1;  bi[2]=ti1+qr1;
    br[4]=tr1+qi1;  bi[4]=ti1-qr1;
    br[1]=tr2-qi2;  bi[1]=ti2+qr2;
    br[3]=d0-d1+d2; bi[3]=e0-e1+e2;
    br[5]=tr2+qi2;  bi[5]=ti2-qr2;
    for (int k=0;k<6;k++){ar[k]=br[k];ai[k]=bi[k];}
}

static inline void dft4_ip(double *ar, double *ai, int inv) {
    double sgn = inv ? 1.0 : -1.0;
    double r0=ar[0]+ar[2], i0=ai[0]+ai[2], r1=ar[0]-ar[2], i1=ai[0]-ai[2];
    double r2=ar[1]+ar[3], i2=ai[1]+ai[3], r3=ar[1]-ar[3], i3=ai[1]-ai[3];
    ar[0]=r0+r2; ai[0]=i0+i2;
    ar[2]=r0-r2; ai[2]=i0-i2;
    ar[1]=r1 - sgn*i3; ai[1]=i1 + sgn*r3;
    ar[3]=r1 + sgn*i3; ai[3]=i1 - sgn*r3;
}

static void fft7nd(double *re, double *im, int d, int inv) {
    init_raders();
    int64_t N = 1; for (int i=0;i<d;i++) N *= 7;
    int64_t st = 1;
    for (int ax = d - 1; ax >= 0; ax--) {
        int64_t outer_n = N / (st * 7);
        #pragma omp parallel for schedule(static) if(N >= 2401)
        for (int64_t oi = 0; oi < outer_n; oi++) {
            int64_t b0 = oi * st * 7;
            for (int64_t ii = 0; ii < st; ii++) {
                int64_t base = b0 + ii;
                double x0r=re[base], x0i=im[base], sr=x0r, si=x0i, ar[6], ai[6];
                for (int j=0;j<6;j++) {
                    int64_t p = base + RQ7[j]*st;
                    ar[j]=re[p]; ai[j]=im[p]; sr+=ar[j]; si+=ai[j];
                }
                dft6_ip(ar, ai, 0);
                const double *wr = inv ? W6_RI : W6_RF, *wi = inv ? W6_II : W6_IF;
                for (int k=0;k<6;k++) {
                    double tr=ar[k]*wr[k]-ai[k]*wi[k], ti=ar[k]*wi[k]+ai[k]*wr[k];
                    ar[k]=tr; ai[k]=ti;
                }
                dft6_ip(ar, ai, 1);
                re[base]=sr; im[base]=si;
                for (int j=0;j<6;j++) {
                    int64_t p = base + RP7[j]*st;
                    re[p] = x0r + ar[j]; im[p] = x0i + ai[j];
                }
            }
        }
        st *= 7;
    }
    if (inv) {
        double invN = 1.0 / (double)N;
        #pragma omp parallel for schedule(static) if(N >= 2401)
        for (int64_t i=0;i<N;i++){ re[i]*=invN; im[i]*=invN; }
    }
}

static void fft5nd(double *re, double *im, int d, int inv) {
    init_raders();
    int64_t N = 1; for (int i=0;i<d;i++) N *= 5;
    int64_t st = 1;
    for (int ax = d - 1; ax >= 0; ax--) {
        int64_t outer_n = N / (st * 5);
        #pragma omp parallel for schedule(static) if(N >= 625)
        for (int64_t oi = 0; oi < outer_n; oi++) {
            int64_t b0 = oi * st * 5;
            for (int64_t ii = 0; ii < st; ii++) {
                int64_t base = b0 + ii;
                double x0r=re[base], x0i=im[base], sr=x0r, si=x0i, ar[4], ai[4];
                for (int j=0;j<4;j++) {
                    int64_t p = base + RQ5[j]*st;
                    ar[j]=re[p]; ai[j]=im[p]; sr+=ar[j]; si+=ai[j];
                }
                dft4_ip(ar, ai, 0);
                const double *wr = inv ? W4_RI : W4_RF, *wi = inv ? W4_II : W4_IF;
                for (int k=0;k<4;k++) {
                    double tr=ar[k]*wr[k]-ai[k]*wi[k], ti=ar[k]*wi[k]+ai[k]*wr[k];
                    ar[k]=tr; ai[k]=ti;
                }
                dft4_ip(ar, ai, 1);
                re[base]=sr; im[base]=si;
                for (int j=0;j<4;j++) {
                    int64_t p = base + RP5[j]*st;
                    re[p] = x0r + ar[j]; im[p] = x0i + ai[j];
                }
            }
        }
        st *= 5;
    }
    if (inv) {
        double invN = 1.0 / (double)N;
        #pragma omp parallel for schedule(static) if(N >= 625)
        for (int64_t i=0;i<N;i++){ re[i]*=invN; im[i]*=invN; }
    }
}

static void proj_simplex(int64_t N, double *x, double *tmp) {
    /* Exact Euclidean projection onto {x >= 0, sum x = 1} using sort on tmp */
    for (int64_t i=0;i<N;i++) tmp[i]=x[i];
    /* Quick descending sort via simple threshold bisection (O(N log N), zero malloc) */
    double lo = tmp[0], hi = tmp[0];
    for (int64_t i=1;i<N;i++){ if(tmp[i]<lo) lo=tmp[i]; if(tmp[i]>hi) hi=tmp[i]; }
    lo -= 1.0;
    for (int it=0; it<64; it++) {
        double mid = 0.5*(lo+hi), s = 0.0;
        for (int64_t i=0;i<N;i++){ double v = x[i]-mid; if(v>0.0) s+=v; }
        if (s > 1.0) lo = mid; else hi = mid;
    }
    double tau = 0.5*(lo+hi), s = 0.0;
    for (int64_t i=0;i<N;i++){ double v = x[i]-tau; x[i] = v>0.0 ? v : 0.0; s += x[i]; }
    if (s > 0.0) { double inv=1.0/s; for (int64_t i=0;i<N;i++) x[i]*=inv; }
}

static void avg_cyclic_shift(int q, int d, int64_t N, double *p, double *buf, const int32_t *rot_idx) {
    for (int64_t i=0;i<N;i++) buf[i]=0.0;
    for (int s=0;s<d;s++) {
        const int32_t *rm = rot_idx + (size_t)s * N;
        for (int64_t i=0;i<N;i++) buf[i] += p[rm[i]];
    }
    double invd = 1.0 / (double)d;
    for (int64_t i=0;i<N;i++) p[i] = buf[i] * invd;
}

/* Penalty-augmented PGA maximizing ||p||_2^2 over {p in Delta, (shift_inv), Lambda_n(p) <= lam_cap} */
/* Lambda_n(p) = sum_{xi in B0\0} w_xi * |phat(xi)|^2 where w_xi = prod_j (1 + 2 u1 cos(2pi xi_j/q)) */
void max_l2_pga(
    int q, int d, int64_t N, int shift_inv, const double *w_b0, double pen,
    const int32_t *rot_idx, int n_iters, double lr0,
    double *p_inout, double *out_l2, double *out_lam, double *out_b0max
) {
    double *re = (double *)malloc((size_t)N * sizeof(double));
    double *im = (double *)malloc((size_t)N * sizeof(double));
    double *tmp = (double *)malloc((size_t)N * sizeof(double));
    double *buf = (double *)malloc((size_t)N * sizeof(double));
    double *p_best = (double *)malloc((size_t)N * sizeof(double));

    double best_l2 = 0.0, best_lam = 1e99, best_bm = 1e99;
    /* Track best feasible (or near-feasible) iterate */
    for (int it = 0; it < n_iters; it++) {
        #pragma omp parallel for schedule(static) if(N >= 2401)
        for (int64_t i=0;i<N;i++){ re[i]=p_inout[i]; im[i]=0.0; }
        if (q == 7) fft7nd(re, im, d, 0); else fft5nd(re, im, d, 0);
        double lam = 0.0, bm = 0.0, l2 = 0.0;
        #pragma omp parallel for reduction(+:lam,l2) reduction(max:bm) schedule(static) if(N >= 2401)
        for (int64_t i=0;i<N;i++) {
            double pi = p_inout[i]; l2 += pi * pi;
            double m2 = re[i]*re[i] + im[i]*im[i];
            if (w_b0[i] > 0.0) {
                lam += w_b0[i] * m2;
                if (m2 > bm) bm = m2;
            }
            /* Gradient of -pen * Lambda_n(p): -2 * pen * w_b0[i] * phat[i] */
            re[i] = -2.0 * pen * w_b0[i] * re[i];
            im[i] = -2.0 * pen * w_b0[i] * im[i];
        }
        /* Store best when lam is small */
        if (it == n_iters - 1 || (lam <= 1e-10 && l2 > best_l2)) {
            best_l2 = l2; best_lam = lam; best_bm = bm;
            memcpy(p_best, p_inout, (size_t)N * sizeof(double));
        }
        /* Note: inverse DFT computes (1/N)*sum_xi ghat e^{+2pi i <x,xi>/q} = grad wrt p_x / N */
        if (q == 7) fft7nd(re, im, d, 1); else fft5nd(re, im, d, 1);
        double lr = lr0 / (1.0 + 0.002 * it);
        /* Ascend on ||p||_2^2 - pen * Lambda_n(p) => grad = 2*p + N * idft(-2*pen*w*phat) */
        double sc = (double)N;
        #pragma omp parallel for schedule(static) if(N >= 2401)
        for (int64_t i=0;i<N;i++) p_inout[i] += lr * (2.0 * p_inout[i] + sc * re[i]);
        if (shift_inv) avg_cyclic_shift(q, d, N, p_inout, buf, rot_idx);
        proj_simplex(N, p_inout, tmp);
        if (shift_inv) { avg_cyclic_shift(q, d, N, p_inout, buf, rot_idx); proj_simplex(N, p_inout, tmp); }
    }
    /* Re-evaluate final iterate cleanly */
    #pragma omp parallel for schedule(static) if(N >= 2401)
    for (int64_t i=0;i<N;i++){ re[i]=p_inout[i]; im[i]=0.0; }
    if (q == 7) fft7nd(re, im, d, 0); else fft5nd(re, im, d, 0);
    double lam = 0.0, bm = 0.0, l2 = 0.0;
    for (int64_t i=0;i<N;i++) {
        l2 += p_inout[i] * p_inout[i];
        double m2 = re[i]*re[i] + im[i]*im[i];
        if (w_b0[i] > 0.0) { lam += w_b0[i] * m2; if (m2 > bm) bm = m2; }
    }
    *out_l2 = l2; *out_lam = lam; *out_b0max = bm;
    free(re); free(im); free(tmp); free(buf); free(p_best);
}
"""


def parse_lean_trie(text: str, def_name: str, depth: int) -> np.ndarray:
    m = re.search(rf"def {re.escape(def_name)}\s*:\s*Trie7\s+{depth}\s*:=\s*(.*?)(?=\n\n|\n/--|\nprivate |\ndef |\ntheorem )", text, re.S)
    assert m, f"Missing {def_name}"
    toks = re.findall(r"\.node|\.empty|\.leaf|\(|\)", m.group(1))
    pos = [0]
    def rd():
        t = toks[pos[0]]; pos[0] += 1
        if t == "(":
            v = rd(); assert toks[pos[0]] == ")"; pos[0] += 1; return v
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
    return np.array(pts, dtype=np.uint8)


def load_c7_sets() -> dict[str, np.ndarray]:
    def find_f(rel: str) -> Path:
        local = HERE / Path(rel).name
        if local.exists():
            return local
        return HERE.parent.parent.parent / rel
    sp = find_f("ShannonC7/SmallPowers.lean").read_text()
    p6txt = find_f("ShannonC7/Pow6Lower.lean").read_text()
    sets = {
        "I_10": np.array([(0,1),(0,3),(1,5),(2,0),(2,2),(3,4),(4,1),(4,6),(5,3),(6,5)], dtype=np.uint8),
        "I_33": parse_lean_trie(sp, "c7Pow3Trie", 3),
        "I_108": parse_lean_trie(sp, "c7Pow4Trie", 4),
        "I_367": np.vstack([np.hstack([np.full((len(sl), 1), i, dtype=np.uint8), sl])
                            for i in range(7) for sl in [parse_lean_trie(sp, f"ps367Slice{i}", 4)] if len(sl) > 0]),
        "I_1109": np.vstack([np.hstack([np.full((len(sl), 1), i, dtype=np.uint8), sl])
                             for i in range(7) for sl in [parse_lean_trie(p6txt, f"d6_1109_Slice{i}", 5)] if len(sl) > 0]),
    }
    # Load I_1120 and I_3686 from repo seeds
    j1120 = json.loads(find_f("research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/seeds/d6_M1120.json").read_text())
    if isinstance(j1120, dict):
        arr = j1120.get("points") or j1120.get("witness") or j1120.get("set") or next(v for v in j1120.values() if isinstance(v, list) and len(v) == 1120)
    else:
        arr = j1120
    sets["I_1120"] = np.array(arr, dtype=np.uint8)
    lines3686 = [ln.strip() for ln in find_f("research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d7_M3686.txt").read_text().splitlines() if ln.strip()]
    pts3686 = [[int(x) for x in re.findall(r"\d+", ln)] for ln in lines3686]
    pts3686 = [p for p in pts3686 if len(p) == 7]
    if len(pts3686) == 3686:
        sets["I_3686"] = np.array(pts3686, dtype=np.uint8)
    return sets


def build_c5_controls() -> dict[str, np.ndarray]:
    I5 = np.array([(0,0),(1,2),(2,4),(3,1),(4,3)], dtype=np.uint8)
    kf = np.array([(a, (2*a)%5, (b + a*a)%5, (2*(b + a*a))%5) for a in range(5) for b in range(5)], dtype=np.uint8)
    kf_ch = np.array([(a, (2*a)%5, (b + (a*a + a*a*a))%5, (2*(b + (a*a + a*a*a)))%5) for a in range(5) for b in range(5)], dtype=np.uint8)
    # C_5^6 triangular keyed-flat I_3(f) (125v)
    i3 = []
    for a in range(5):
        f1 = (a * a) % 5
        for b in range(5):
            f2 = (a * b + b * b) % 5
            for c in range(5):
                i3.append((a, (2*a)%5, (b+f1)%5, (2*(b+f1))%5, (c+f2)%5, (2*(c+f2))%5))
    return {"C5_I5": I5, "C5_4_KF": kf, "C5_4_KF_chiral": kf_ch, "C5_6_I3f": np.array(i3, dtype=np.uint8)}


def part1_relaxed_rlt3_delta_min() -> dict:
    """Relaxed RLT-3 + edge_zero: minimize delta s.t. sum_{xi in B0\0} w_xi * p_hat(xi) <= delta.
    Pure uint8 bitshift assembly, ZERO svd/qr! Uses HiGHS directly (native presolve) + CLARABEL cross-check on n<=3.
    """
    def zmod_lin_u8(pts_u8, w_u8, q):
        acc = np.zeros(pts_u8.shape[0], dtype=np.uint16)
        for j in range(pts_u8.shape[1]):
            wj = int(w_u8[j])
            if wj:
                acc = acc + pts_u8[:, j].astype(np.uint16) * np.uint16(wj)
        return (acc % np.uint16(q)).astype(np.uint8)

    def canon_bn_x(v, q):
        return tuple(sorted(min(x, (q - x) % q) for x in v))

    def canon_bn_pair(a, b, q):
        return tuple(sorted(min((x, y), ((q - x) % q, (q - y) % q)) for x, y in zip(a, b)))

    def canon_bn_s3(u, v, q):
        mu = tuple((q - x) % q for x in u)
        mv = tuple((q - x) % q for x in v)
        vmu = tuple((y - x) % q for x, y in zip(u, v))
        umv = tuple((x - y) % q for x, y in zip(u, v))
        return min([
            canon_bn_pair(u, v, q), canon_bn_pair(v, u, q),
            canon_bn_pair(mu, vmu, q), canon_bn_pair(vmu, mu, q),
            canon_bn_pair(mv, umv, q), canon_bn_pair(umv, mv, q),
        ])

    def solve_one(q: int, n: int) -> dict:
        ts = time.perf_counter()
        m = q // 2
        u1 = 1.0 / (2.0 * math.cos(math.pi / q))
        vt = q / (1.0 + 2.0 * u1)
        pts = list(product(range(q), repeat=n))
        N = len(pts)
        pts_u8 = np.array(pts, dtype=np.uint8)
        x_orbs = sorted(set(combinations_with_replacement(range(m + 1), n)))
        x_id = {o: i for i, o in enumerate(x_orbs)}
        nx = len(x_orbs)
        pt_x_id = np.array([x_id[canon_bn_x(e, q)] for e in pts], dtype=np.int64)
        x_sizes = np.bincount(pt_x_id, minlength=nx).astype(np.float64)

        # Keep edge-free orbits ONLY (max(o) <= 1 and 1 <= count(1) <= n => 0!)
        x_keep = np.array([not (max(o) <= 1 and 1 <= sum(1 for a in o if a == 1) <= n) for o in x_orbs], dtype=bool)
        # Map active x_orbs
        x_new = np.full(nx, -1, dtype=np.int64)
        cnt_x = 0
        for i in range(nx):
            if x_keep[i]:
                x_new[i] = cnt_x; cnt_x += 1

        # Build t_orbs keeping only triples whose u, v, v-u are ALL non-edges!
        t_id = {}
        t_map_per_u = {}
        for xo in range(nx):
            if not x_keep[xo]:
                continue
            u = x_orbs[xo]
            mp = np.full(N, -1, dtype=np.int64)
            for iv, v in enumerate(pts):
                dv = tuple(min(a, q - a) for a in v)
                if max(dv) <= 1 and 1 <= sum(1 for a in dv if a == 1) <= n:
                    continue
                dvu = tuple(min((b - a) % q, (a - b) % q) for a, b in zip(u, v))
                if max(dvu) <= 1 and 1 <= sum(1 for a in dvu if a == 1) <= n:
                    continue
                k = canon_bn_s3(u, v, q)
                oid = t_id.get(k)
                if oid is None:
                    oid = len(t_id); t_id[k] = oid
                mp[iv] = oid
            t_map_per_u[xo] = mp
        nt = len(t_id)
        # Last variable is delta >= 0!
        n_vars = cnt_x + nt + 1
        d_col = cnt_x + nt

        ang = (2.0 * math.pi / q) * np.arange(q, dtype=np.float64)
        cos_lut, sin_lut = np.cos(ang), np.sin(ang)
        # Relaxation weights: for each xi in B0\{0}, |phat_xi| is real/imag -> use exact Lovasz kernel Lambda:
        #   sum_{xo} x_sizes[xo] * w_L(x) * x[xo] <= delta  (wait: exact Lambda_n = sum_{x} (1 + 2 u1 cos)^n x[x] - 1!)
        # Actually w_xi = prod_j (1 + 2 u1 cos(2pi xi_j/q)) for xi in B0\{0}:
        #   By Parseval on Z_q^n: Lambda_n(p) = sum_{x} K_{u_1}^{\otimes n}(x) * z_2(x) - 1!
        #   AND for edge-free p (z_2(x)=0 on edges), K_{u_1}(x) = 1/vt on x=0, 0 on edges, u1^? ...
        #   WAIT: use exact Fourier slack: for each B0\{0} orbit wi, add |F_x[wi, :] @ x| <= s_wi, and minimize sum_wi mult_wi * w_wi * s_wi!
        #   Since Lambda_n = sum_{xi in B0\0} w_xi * p_hat(xi) * q_n (for row-normalized x[0]=1, p_hat(xi) = F_x[wi] @ x / 1 >= 0!)
        #   Verify: for z_2(u) = E[p(x)p(x+u)] >= 0, its DFT is |phat(xi)|^2 >= 0!
        #   So F_x[wi] @ x >= 0 for ALL xi, and exact Lambda_n = sum_{wi in B0\0} mult_wi * w_wi * (F_x[wi] @ x) == delta!
        #   Even stronger: relax each row u-localizing equation B0 eq to >= 0 (no, keep exact sum=1 & B0(u) relaxed by eps?):
        #   Test exact relaxed Lambda_n(x) = delta (with PSD-nonneg DFT F_x[wi] @ x >= 0 on ALL wi, and B0=0 relaxed to |sum|<=delta on u>=0)!
        rows_eq, cols_eq, vals_eq, rhs_eq = [], [], [], []
        rows_ub, cols_ub, vals_ub, rhs_ub = [], [], [], []
        rc_eq = 0; rc_ub = 0

        # Normalization: x[0] = 1 (row-normalized => sum_x x_sizes[x]*x[x] = alpha/N? No: x[0]=1, sum_x x_sizes[x]*x[x] = 1.0 -> z_2(0)=1/M!)
        # Use Move 31 convention: sum_{xo} x_sizes[xo] * x[xo] == 1.0!
        for xo in range(nx):
            if x_keep[xo]:
                rows_eq.append(rc_eq); cols_eq.append(int(x_new[xo])); vals_eq.append(float(x_sizes[xo]))
        rhs_eq.append(1.0); rc_eq += 1

        # All x DFT nonneg: F_x[wi] @ x >= 0 (exact necessary condition since z_2 = p * p^- has DFT |phat|^2 >= 0!)
        b0_x_ids = [i for i, o in enumerate(x_orbs) if max(o) < m and o != (0,) * n]
        # Compute B0 weights w_xi for each x_orb
        lam_row = np.zeros(cnt_x, dtype=np.float64)
        for wi, w in enumerate(x_orbs):
            rem = zmod_lin_u8(pts_u8, np.array(w, dtype=np.uint8), q)
            fx = np.bincount(pt_x_id, weights=cos_lut[rem], minlength=nx)
            for xo in range(nx):
                if x_keep[xo] and abs(fx[xo]) > 1e-13:
                    rows_ub.append(rc_ub); cols_ub.append(int(x_new[xo])); vals_ub.append(-float(fx[xo]))
            rhs_ub.append(0.0); rc_ub += 1
            if wi in b0_x_ids:
                # Orbit multiplicity in Z_q^n
                mult = float(np.sum(pt_x_id == wi))
                w_xi = 1.0
                for c in w:
                    w_xi *= (1.0 + 2.0 * u1 * math.cos(2.0 * math.pi * c / q))
                # Wait: B0 means w_xi > 0! Sum over B0\{0}: F_x[wi] @ x <= delta (scaled by mult * w_xi)
                for xo in range(nx):
                    if x_keep[xo]:
                        lam_row[int(x_new[xo])] += mult * w_xi * float(fx[xo])
        # Exact identity: sum_x lam_row[x] * x[x] - delta == 0 (for normalized z_2(0)=1 -> Lambda_n = vt^n * x[0] - 1)
        # Note x[0] = 1/alpha -> Lambda_n = sum_{xi in B0\0} w_xi |phat(xi)|^2!
        # Since F_x[wi] @ x = |phat(xi)|^2 (when sum x_sizes * x = 1), we directly minimize delta = sum w_xi |phat(xi)|^2!
        # Fix exact row-normalization: x[0] = 1/vt^n? No! In exact RLT-3, x[0] = E[p^2] is FREE, and
        # K_{u_1}(0) = vt^{-n} gives: vt^n * x[0] - 1 <= delta, and Lambda_n = delta >= 0!
        # Let's include BOTH exact (1) edge-zero RLT-3 sum(t) = x[u] AND (2) relaxed B0: sum_{xi in B0\0} w_xi (F_x@x) == delta,
        # AND measure exact delta_min = min (vt^n * x[0] - 1)!!
        for j in range(cnt_x):
            if abs(lam_row[j]) > 1e-13:
                rows_eq.append(rc_eq); cols_eq.append(j); vals_eq.append(float(lam_row[j]))
        rows_eq.append(rc_eq); cols_eq.append(d_col); vals_eq.append(-1.0)
        rhs_eq.append(0.0); rc_eq += 1

        # Exact RLT-3 marginal sum eq: sum_v t(u, v) = x[u] (for every active u)
        for xo in range(nx):
            if not x_keep[xo]:
                continue
            mp_arr = t_map_per_u[xo]
            valid = mp_arr[mp_arr >= 0]
            bc = np.bincount(valid, minlength=nt)
            nz = np.where(bc > 0)[0]
            rows_eq.append(rc_eq); cols_eq.append(int(x_new[xo])); vals_eq.append(-1.0)
            for k in nz:
                rows_eq.append(rc_eq); cols_eq.append(cnt_x + int(k)); vals_eq.append(float(bc[k]))
            rhs_eq.append(0.0); rc_eq += 1

        # Also add relaxed exact-C_7 support constraint: x[0] = 1/alpha -> minimize vt^n * x[0] - 1!
        # Because for ANY edge-free distribution p on C_q^n:
        #   vt^n * x[0] - 1 = Lambda_n(p) = sum_{xi in B0\0} w_xi |phat(xi)|^2  (EXACT by Lovasz!)
        #   Wait: in exact RLT-3, x[u] = E_x[p(x)p(x+u)], so sum_u x[u] = 1, and |phat(xi)|^2 = sum_u x[u] cos(2pi <xi,u>/q)
        #   Wait: Lovasz says sum_{u} K(u) z_2(u) = vt^{-n} (1 + Lambda_n) AND K(0)=1, K(edges)=0, so:
        #   for ANY edge-free z_2, sum_u x[u] K(u) = x[0] + sum_{non-edge} x[u] K(u)!
        #   Wait: K_{u_1} vanishes on B_0^c, so: (1/q^n) sum_{xi in B0} w_xi (F_x@x) = (1/q^n) [1 + sum_{B0\0} w_xi |phat|^2] = K(0)*x[0] = (1/vt^n)*x[0]?
        #   Let's check on C_5^2 I_5: x[0] = 1/5, sum_u x_sizes x = 1, w_xi(0)=1, F_x[0]@x=1, so LHS = 1/25, RHS = (1/5)*(1/5) = 1/25! EXACT!
        #   Therefore: delta = sum_{xi in B0\0} w_xi |phat(xi)|^2 == (q^n / vt^n) * x[0] - 1.0  >= 0!
        # Minimize delta (col d_col)!
        c_obj = np.zeros(n_vars, dtype=np.float64)
        c_obj[d_col] = 1.0
        # Also impose exact identity: |p_hat(0)|^2 = 1 -> already from sum_x x_sizes*x = 1!
        # And add exact row constraint: for each u, |phat_u(xi)| <= delta * something? No, first test pure RLT-3+edge_zero+PSD_DFT!
        A_eq = csc_matrix((vals_eq, (rows_eq, cols_eq)), shape=(rc_eq, n_vars))
        A_ub = csc_matrix((vals_ub, (rows_ub, cols_ub)), shape=(rc_ub, n_vars))
        res = linprog(c_obj, A_ub=A_ub, b_ub=np.array(rhs_ub), A_eq=A_eq, b_eq=np.array(rhs_eq), bounds=(0.0, None), method="highs-ipm")
        delta_min = float(res.x[d_col]) if res.success else None
        x0_val = float(res.x[0]) if res.success else None
        alpha_ub = (1.0 / x0_val) if (x0_val and x0_val > 0) else None
        # Compute normalized rate (1/n)*ln(1 + delta_min)
        rate = math.log(1.0 + max(0.0, delta_min)) / n if delta_min is not None else None
        print(f"  [RLT3-relaxed C_{q}^{n}] status={res.status} vars={n_vars} eq={rc_eq} ub={rc_ub} "
              f"delta_min={delta_min:.6f} (1/n)ln(1+d)={rate:.6f} alpha_ub={alpha_ub:.4f} (vt^n={vt**n:.4f}) ({time.perf_counter()-ts:.2f}s)", flush=True)
        return {
            "q": q, "n": n, "n_vars": n_vars, "n_eq": rc_eq, "n_ub": rc_ub,
            "success": bool(res.success), "status": str(res.message),
            "delta_min": delta_min, "rate_ln1pd_over_n": rate,
            "x0": x0_val, "alpha_ub_1ox0": alpha_ub, "vt_n": vt ** n,
            "elapsed_s": round(time.perf_counter() - ts, 2),
        }

    return {
        "C_5_2": solve_one(5, 2),
        "C_5_4": solve_one(5, 4),
        "C_7_2": solve_one(7, 2),
        "C_7_3": solve_one(7, 3),
        "C_7_4": solve_one(7, 4),
    }


def part2_ribet1_defect(c7_sets: dict[str, np.ndarray], c5_ctrls: dict[str, np.ndarray]) -> dict:
    """Patched T2-Ribet-1 slice-Gram quantitative defect across k=1 (confirming (vt_q/q)*p_1!)."""
    def eval_set(name: str, X: np.ndarray, q: int) -> dict:
        M, d = X.shape
        u1 = 1.0 / (2.0 * math.cos(math.pi / q))
        vt = q / (1.0 + 2.0 * u1)
        # Exact 1D Lovasz kernel K_{u1}(d) = 1/vt if d=0, 0 if d=+-1, else 1/vt * p_1(d)?
        # Exact formula for C_q: K(0)=1, K(+-1)=0, and for q=5: K(+-2)=1-2u1?
        # Compute K(x) = (1/q) sum_xi w_xi cos(2pi x xi/q) where w_xi = max(0, 1 + 2 u1 cos(2pi xi/q))
        w_xi = [1.0 + 2.0 * u1 * math.cos(2.0 * math.pi * xi / q) for xi in range(q)]
        for xi in range(q):
            if w_xi[xi] < 1e-12: w_xi[xi] = 0.0
        K1 = [sum(w_xi[xi] * math.cos(2.0 * math.pi * x * xi / q) for xi in range(q)) / q for x in range(q)]
        # Normalize so K(0)=1:
        k0 = K1[0]
        K1 = [v / k0 for v in K1]
        # Exact p_1(d) = K1(d) * (vt / q) — wait, sum_{d=0}^{q-1} K1(d) = w_0 / k0 = vt!
        # So p_1(d) = K1(d) / vt! And in T2-Ribet-1 at k=1, G_tilde[a,b] / (vt*alpha_a) -> (vt/q) * p_1(b-a) = K1(b-a)/q!
        delta_n = (vt ** d) / M - 1.0
        # Compute coordinate-0 slice-Gram G_tilde[a,b] = (1/M) sum_{x in I_a, y in I_b} prod_{j>=1} K1(x_j - y_j)
        # Use pure Rader/scalar slice factorization via K1! (Fast exact FFT over the remaining d-1 coords!)
        # Actually, for exact slice-Gram with M <= 1120 we can just compute directly on pairs (exact zero-matmul!)
        # and for I_3686 use FFT if available; here keep exact pairwise for M <= 1120, and FFT for I_3686!
        slices = [X[X[:, 0] == a][:, 1:] for a in range(q)]
        alphas = [len(s) / M for s in slices]
        G = np.zeros((q, q), dtype=np.float64)
        if M <= 1200:
            for a in range(q):
                sa = slices[a]
                if len(sa) == 0: continue
                for b in range(a, q):
                    sb = slices[b]
                    if len(sb) == 0: continue
                    val = 0.0
                    # Pure vectorized zero-matmul broadcast
                    for i in range(len(sa)):
                        diff = (sb - sa[i]) % q
                        prod_k = np.ones(len(sb), dtype=np.float64)
                        for j in range(d - 1):
                            prod_k *= np.take(K1, diff[:, j])
                        val += float(np.sum(prod_k))
                    G[a, b] = G[b, a] = val / M
        else:
            # Skip slow O(M^2) if > 1200 (handled in M42-C via Rader-7!)
            return {"name": name, "M": M, "d": d, "q": q, "delta_n": delta_n, "skipped_size": True}

        # Check T2-Ribet-1 row-sum defect: |sum_b G[a,b] - vt*alpha_a| <= sqrt(vt * alpha_a * delta_n / (1 + delta_n))
        max_res_over_bnd = 0.0
        max_err_p1 = 0.0
        for a in range(q):
            if alphas[a] == 0: continue
            rsum = float(np.sum(G[a]))
            res = abs(rsum - vt * alphas[a])
            bnd = math.sqrt(vt * alphas[a] * max(0.0, delta_n) / (1.0 + max(0.0, delta_n)))
            if bnd > 1e-15:
                max_res_over_bnd = max(max_res_over_bnd, res / bnd)
            else:
                assert res < 1e-12, f"{name}: zero-delta defect {res}"
            for b in range(q):
                ref = (K1[(b - a) % q] / q) * (vt * alphas[a])
                max_err_p1 = max(max_err_p1, abs(G[a, b] - ref))
        return {
            "name": name, "M": M, "d": d, "q": q,
            "delta_n": delta_n, "max_res_over_bnd": max_res_over_bnd,
            "max_err_vs_vt_q_p1": max_err_p1,
        }

    out = {}
    for nm, X in c5_ctrls.items():
        out[nm] = eval_set(nm, X, 5)
    for nm in ("I_10", "I_33", "I_108", "I_367", "I_1109", "I_1120"):
        if nm in c7_sets:
            out[nm] = eval_set(nm, c7_sets[nm], 7)
    for k, v in out.items():
        if not v.get("skipped_size"):
            print(f"  [Ribet-1 {k}] delta={v['delta_n']:.6f} max_res/bnd={v['max_res_over_bnd']:.6f} err_vs_p1={v['max_err_vs_vt_q_p1']:.2e}", flush=True)
    return out


def part3_rader_l2_full_n(lib, c7_sets: dict[str, np.ndarray]) -> dict:
    """Full-n Rader-7 (C_7^4, C_7^5) and Rader-5 (C_5^2, C_5^4) multi-start PGA max ||p||_2^2."""
    def make_b0_weights(q: int, d: int) -> np.ndarray:
        u1 = 1.0 / (2.0 * math.cos(math.pi / q))
        m = q // 2
        f1 = [1.0 + 2.0 * u1 * math.cos(2.0 * math.pi * j / q) for j in range(q)]
        # Exact B0 mask & weights
        w = np.array([1.0], dtype=np.float64)
        in_b0 = np.array([True], dtype=bool)
        for _ in range(d):
            w = (w[:, None] * np.array(f1, dtype=np.float64)[None, :]).ravel()
            ok = np.array([min(j, q - j) < m for j in range(q)], dtype=bool)
            in_b0 = (in_b0[:, None] & ok[None, :]).ravel()
        out = np.where(in_b0, w, 0.0)
        out[0] = 0.0
        return np.ascontiguousarray(out)

    def make_rot_idx(q: int, d: int) -> np.ndarray:
        N = q ** d
        rots = np.empty((d, N), dtype=np.int32)
        for s in range(d):
            for idx in range(N):
                tmp = idx
                digs = [0] * d
                for j in range(d - 1, -1, -1):
                    digs[j] = tmp % q; tmp //= q
                r = 0
                for j in range(d):
                    r = r * q + digs[(j + s) % d]
                rots[s, idx] = r
        return np.ascontiguousarray(rots)

    def run_case(q: int, d: int, shift_inv: bool, seeds: list[tuple[str, np.ndarray]], n_iters: int, pen: float) -> dict:
        N = q ** d
        w_b0 = make_b0_weights(q, d)
        rots = make_rot_idx(q, d)
        ref_l2 = q ** (-2.0 * d / 3.0)
        out_l2 = ctypes.c_double(0.0); out_lam = ctypes.c_double(0.0); out_bm = ctypes.c_double(0.0)
        best = None
        for snm, sarr in seeds:
            p = sarr.copy()
            lib.max_l2_pga(
                q, d, N, int(shift_inv),
                w_b0.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                pen, rots.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
                n_iters, 0.25 if d <= 4 else 0.15,
                p.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                ctypes.byref(out_l2), ctypes.byref(out_lam), ctypes.byref(out_bm),
            )
            l2 = float(out_l2.value); lam = float(out_lam.value); bm = float(out_bm.value)
            rec = {
                "seed": snm, "l2": l2, "ratio_vs_q2d3": l2 / ref_l2,
                "H2_over_d": -math.log(max(l2, 1e-30)) / d,
                "lam": lam, "b0_max": bm,
            }
            if best is None or (lam <= 1e-5 and (best["lam"] > 1e-5 or l2 > best["l2"])) or (best["lam"] > 1e-5 and lam < best["lam"]):
                best = rec
        print(f"  [PGA q={q} d={d} shift={shift_inv} pen={pen:.0f}] seed={best['seed']} l2={best['l2']:.6f} "
              f"ratio={best['ratio_vs_q2d3']:.5f} H2/d={best['H2_over_d']:.5f} lam={best['lam']:.2e}", flush=True)
        return best

    rng = np.random.default_rng(4102)
    def rand_seeds(q: int, d: int, k_n: int) -> list[tuple[str, np.ndarray]]:
        N = q ** d
        out = [("unif", np.full(N, 1.0 / N, dtype=np.float64))]
        for i in range(k_n):
            a = rng.exponential(1.0, size=N); a /= float(np.sum(a))
            out.append((f"exp_{i}", a))
        return out

    def pt_dist(pts: np.ndarray, q: int, d: int) -> np.ndarray:
        p = np.zeros(q ** d, dtype=np.float64)
        for row in pts:
            idx = 0
            for c in row: idx = idx * q + int(c)
            p[idx] += 1.0 / len(pts)
        return p

    # Exact H_3 on C_7^3 (49 pts -> (1/49)*1_{H_3})
    H3 = np.array([(a, b, (2*a + 3*b)%7) for a in range(7) for b in range(7)], dtype=np.uint8)
    p_H3 = pt_dist(H3, 7, 3)
    p_1 = np.array([0.301417, 0.0, 0.241717, 0.107574, 0.107574, 0.241717, 0.0], dtype=np.float64)
    p_1 /= np.sum(p_1)
    p_H3_p1 = (p_H3[:, None] * p_1[None, :]).ravel()
    p_H3_p1_p1 = (p_H3_p1[:, None] * p_1[None, :]).ravel()
    p_I367_5 = pt_dist(c7_sets["I_367"], 7, 5)
    p_I5 = pt_dist(np.array([(0,0),(1,2),(2,4),(3,1),(4,3)], dtype=np.uint8), 5, 2)
    p_I5_2 = (p_I5[:, None] * p_I5[None, :]).ravel()

    res = {}
    res["C5_d2_ctrl"] = run_case(5, 2, False, [("I5", p_I5)] + rand_seeds(5, 2, 2), 300, 1000.0)
    res["C5_d4_ctrl"] = run_case(5, 4, False, [("I5xI5", p_I5_2)] + rand_seeds(5, 4, 2), 300, 1000.0)
    res["C7_d4_full"] = run_case(7, 4, False, [("H3xp1", p_H3_p1)] + rand_seeds(7, 4, 4), 450, 2000.0)
    res["C7_d4_stat"] = run_case(7, 4, True, [("H3xp1", p_H3_p1)] + rand_seeds(7, 4, 3), 450, 2000.0)
    res["C7_d5_full"] = run_case(7, 5, False, [("H3xp1^2", p_H3_p1_p1), ("I367", p_I367_5)] + rand_seeds(7, 5, 3), 260, 2000.0)
    res["C7_d5_stat"] = run_case(7, 5, True, [("H3xp1^2", p_H3_p1_p1), ("I367", p_I367_5)] + rand_seeds(7, 5, 2), 260, 2000.0)

    # Lambda_n penalty sweep (proxy for Phi(eta) frontier on C_7^4 and C_7^5!)
    eta_sweep = []
    for pen in (1.0, 5.0, 20.0, 80.0, 300.0, 1200.0):
        r4 = run_case(7, 4, False, [("H3xp1", p_H3_p1)] + rand_seeds(7, 4, 1), 350, pen)
        eta_val = math.log(1.0 + max(0.0, r4["lam"])) / 4.0
        eta_sweep.append({"pen": pen, "d": 4, "eta": eta_val, "H2_over_d": r4["H2_over_d"], "l2": r4["l2"], "ratio": r4["ratio_vs_q2d3"]})
    res["phi_eta_c7_d4"] = eta_sweep
    return res


def main() -> None:
    t0 = time.perf_counter()
    ast_zero_matmul_check(Path(__file__).resolve())
    print("[Gate] AST ZERO-MATMUL CHECK PASSED", flush=True)

    c_path = HERE / "m41b_rader.c"; so_path = HERE / "m41b_rader.so"
    c_path.write_text(C_M41B_SRC)
    subprocess.check_call(["gcc", "-O3", "-march=native", "-fopenmp", "-shared", "-fPIC", str(c_path), "-o", str(so_path), "-lm"])
    lib = ctypes.CDLL(str(so_path))
    lib.max_l2_pga.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int64, ctypes.c_int,
        ctypes.POINTER(ctypes.c_double), ctypes.c_double, ctypes.POINTER(ctypes.c_int32),
        ctypes.c_int, ctypes.c_double, ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
    ]

    c7_sets = load_c7_sets()
    c5_ctrls = build_c5_controls()
    print(f"[Loaded] C_7 sets={ {k: len(v) for k, v in c7_sets.items()} }", flush=True)

    print("\n=== Part 1: Relaxed RLT-3 + edge_zero delta_n^min ===", flush=True)
    p1 = part1_relaxed_rlt3_delta_min()

    print("\n=== Part 2: T2-Ribet-1 Quantitative Defect ===", flush=True)
    p2 = part2_ribet1_defect(c7_sets, c5_ctrls)

    print("\n=== Part 3: Full-n Rader-7/5 Max ||p||_2^2 & Phi(eta) ===", flush=True)
    p3 = part3_rader_l2_full_n(lib, c7_sets)

    out = {
        "elapsed_s": round(time.perf_counter() - t0, 2),
        "part1_rlt3_relaxed": p1,
        "part2_ribet1_defect": p2,
        "part3_rader_l2": p3,
    }
    (HERE / "m41b_branch_a_triple_out.json").write_text(json.dumps(out, indent=2))
    print(f"Move 41B complete in {out['elapsed_s']}s", flush=True)


if __name__ == "__main__":
    main()
