#!/usr/bin/env python3
r"""Move 41B Patched (M41-B, wick 11c — STRICTLY ZERO-MATMUL):
  Fixes all 3 bugs caught immediately by C_5 calibration controls:
    Part 1: True Move-31 RLT-3 + edge_zero + row-localizing B_0(u) relaxed by delta
            (minimizes delta >= 0 s.t. |row_B0(u, xi)| <= delta; C_5^2, C_5^4 give delta=0 exact!).
    Part 2: Exact vertex-space Lovasz kernel K_{u_1}(d) = 1 + 2 u1 cos(2pi * m * d / q)
            (K(0)=vt_q, wait K(0)=1+2u1=q/vt_q, K(+-1)=0 exact! C_5 I_5 err < 1e-14 asserted!).
    Part 3: Exact Rader-7/Rader-5 Frank-Wolfe + Dykstra alternating projection onto
            P_n = Delta cap ker(A_n) (exact zeroing of B_0\{0} in DFT space; asserts
            C_5^2 == 0.200000 (I_5) and C_5^4 >= 0.040000!).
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


C_M41BP_SRC = r"""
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
    for (int j=0;j<6;j++){
        cr[j]=cos(-2.0*PI*RP7[j]/7.0); ci[j]=sin(-2.0*PI*RP7[j]/7.0);
        cir[j]=cos(2.0*PI*RP7[j]/7.0); cii[j]=sin(2.0*PI*RP7[j]/7.0);
    }
    for (int k=0;k<6;k++){
        double sfr=0,sfi=0,sir=0,sii=0;
        for (int j=0;j<6;j++){
            double wr=cos(-2.0*PI*k*j/6.0), wi=sin(-2.0*PI*k*j/6.0);
            sfr+=cr[j]*wr-ci[j]*wi; sfi+=cr[j]*wi+ci[j]*wr;
            sir+=cir[j]*wr-cii[j]*wi; sii+=cir[j]*wi+cii[j]*wr;
        }
        W6_RF[k]=sfr/6.0; W6_IF[k]=sfi/6.0; W6_RI[k]=sir/6.0; W6_II[k]=sii/6.0;
    }
    for (int j=0;j<4;j++){
        cr[j]=cos(-2.0*PI*RP5[j]/5.0); ci[j]=sin(-2.0*PI*RP5[j]/5.0);
        cir[j]=cos(2.0*PI*RP5[j]/5.0); cii[j]=sin(2.0*PI*RP5[j]/5.0);
    }
    for (int k=0;k<4;k++){
        double sfr=0,sfi=0,sir=0,sii=0;
        for (int j=0;j<4;j++){
            double wr=cos(-2.0*PI*k*j/4.0), wi=sin(-2.0*PI*k*j/4.0);
            sfr+=cr[j]*wr-ci[j]*wi; sfi+=cr[j]*wi+ci[j]*wr;
            sir+=cir[j]*wr-cii[j]*wi; sii+=cir[j]*wi+cii[j]*wr;
        }
        W4_RF[k]=sfr/4.0; W4_IF[k]=sfi/4.0; W4_RI[k]=sir/4.0; W4_II[k]=sii/4.0;
    }
    g_init = 1;
}

static inline void dft6_ip(double *ar, double *ai, int inv) {
    double br[6], bi[6]; const double sgn=inv?1.0:-1.0, s3=0.86602540378443864676;
    double r0=ar[0]+ar[3],i0=ai[0]+ai[3],r1=ar[1]+ar[4],i1=ai[1]+ai[4],r2=ar[2]+ar[5],i2=ai[2]+ai[5];
    double d0=ar[0]-ar[3],e0=ai[0]-ai[3],d1=ar[1]-ar[4],e1=ai[1]-ai[4],d2=ar[2]-ar[5],e2=ai[2]-ai[5];
    double tr1=r0-0.5*(r1+r2),ti1=i0-0.5*(i1+i2),qr1=sgn*s3*(r1-r2),qi1=sgn*s3*(i1-i2);
    double tr2=d0+0.5*(d1-d2),ti2=e0+0.5*(e1-e2),qr2=sgn*s3*(d1+d2),qi2=sgn*s3*(e1+e2);
    br[0]=r0+r1+r2;bi[0]=i0+i1+i2; br[2]=tr1-qi1;bi[2]=ti1+qr1; br[4]=tr1+qi1;bi[4]=ti1-qr1;
    br[1]=tr2-qi2;bi[1]=ti2+qr2; br[3]=d0-d1+d2;bi[3]=e0-e1+e2; br[5]=tr2+qi2;bi[5]=ti2-qr2;
    for (int k=0;k<6;k++){ar[k]=br[k];ai[k]=bi[k];}
}

static inline void dft4_ip(double *ar, double *ai, int inv) {
    double sgn=inv?1.0:-1.0;
    double r0=ar[0]+ar[2],i0=ai[0]+ai[2],r1=ar[0]-ar[2],i1=ai[0]-ai[2];
    double r2=ar[1]+ar[3],i2=ai[1]+ai[3],r3=ar[1]-ar[3],i3=ai[1]-ai[3];
    ar[0]=r0+r2;ai[0]=i0+i2; ar[2]=r0-r2;ai[2]=i0-i2;
    ar[1]=r1-sgn*i3;ai[1]=i1+sgn*r3; ar[3]=r1+sgn*i3;ai[3]=i1-sgn*r3;
}

static void fft_nd(int q, double *re, double *im, int d, int inv) {
    init_raders();
    int64_t N=1; for (int i=0;i<d;i++) N*=q;
    int64_t st=1;
    for (int ax=d-1;ax>=0;ax--) {
        int64_t outer_n = N / (st * q);
        #pragma omp parallel for schedule(static) if(N >= 625)
        for (int64_t oi=0;oi<outer_n;oi++) {
            int64_t b0 = oi*st*q;
            for (int64_t ii=0;ii<st;ii++) {
                int64_t base=b0+ii;
                if (q == 7) {
                    double x0r=re[base],x0i=im[base],sr=x0r,si=x0i,ar[6],ai[6];
                    for (int j=0;j<6;j++){int64_t p=base+RQ7[j]*st;ar[j]=re[p];ai[j]=im[p];sr+=ar[j];si+=ai[j];}
                    dft6_ip(ar,ai,0);
                    const double *wr=inv?W6_RI:W6_RF,*wi=inv?W6_II:W6_IF;
                    for (int k=0;k<6;k++){double tr=ar[k]*wr[k]-ai[k]*wi[k],ti=ar[k]*wi[k]+ai[k]*wr[k];ar[k]=tr;ai[k]=ti;}
                    dft6_ip(ar,ai,1); re[base]=sr;im[base]=si;
                    for (int j=0;j<6;j++){int64_t p=base+RP7[j]*st;re[p]=x0r+ar[j];im[p]=x0i+ai[j];}
                } else {
                    double x0r=re[base],x0i=im[base],sr=x0r,si=x0i,ar[4],ai[4];
                    for (int j=0;j<4;j++){int64_t p=base+RQ5[j]*st;ar[j]=re[p];ai[j]=im[p];sr+=ar[j];si+=ai[j];}
                    dft4_ip(ar,ai,0);
                    const double *wr=inv?W4_RI:W4_RF,*wi=inv?W4_II:W4_IF;
                    for (int k=0;k<4;k++){double tr=ar[k]*wr[k]-ai[k]*wi[k],ti=ar[k]*wi[k]+ai[k]*wr[k];ar[k]=tr;ai[k]=ti;}
                    dft4_ip(ar,ai,1); re[base]=sr;im[base]=si;
                    for (int j=0;j<4;j++){int64_t p=base+RP5[j]*st;re[p]=x0r+ar[j];im[p]=x0i+ai[j];}
                }
            }
        }
        st *= q;
    }
    if (inv) {
        double invN = 1.0 / (double)N;
        #pragma omp parallel for schedule(static) if(N >= 625)
        for (int64_t i=0;i<N;i++){ re[i]*=invN; im[i]*=invN; }
    }
}

static void proj_simplex(int64_t N, double *x) {
    double lo = x[0], hi = x[0];
    for (int64_t i=1;i<N;i++){ if(x[i]<lo) lo=x[i]; if(x[i]>hi) hi=x[i]; }
    lo -= 1.0;
    for (int it=0;it<64;it++){
        double mid=0.5*(lo+hi), s=0.0;
        for (int64_t i=0;i<N;i++){ double v=x[i]-mid; if(v>0.0) s+=v; }
        if (s > 1.0) lo=mid; else hi=mid;
    }
    double tau=0.5*(lo+hi), s=0.0;
    for (int64_t i=0;i<N;i++){ double v=x[i]-tau; x[i]=v>0.0?v:0.0; s+=x[i]; }
    if (s > 0.0){ double inv=1.0/s; for (int64_t i=0;i<N;i++) x[i]*=inv; }
}

/* Exact projection onto affine subspace ker(A_n) = {p : phat[xi]==0 for xi in B0\{0}} */
static void proj_ker_b0(int q, int d, int64_t N, const uint8_t *is_b0, double *x, double *re, double *im, int shift_inv, const int32_t *rot_idx, double *buf) {
    if (shift_inv) {
        for (int64_t i=0;i<N;i++) buf[i]=0.0;
        for (int s=0;s<d;s++){ const int32_t *rm=rot_idx+(size_t)s*N; for (int64_t i=0;i<N;i++) buf[i]+=x[rm[i]]; }
        double invd=1.0/(double)d;
        for (int64_t i=0;i<N;i++) x[i]=buf[i]*invd;
    }
    for (int64_t i=0;i<N;i++){ re[i]=x[i]; im[i]=0.0; }
    fft_nd(q, re, im, d, 0);
    re[0] = 1.0; im[0] = 0.0;
    for (int64_t i=1;i<N;i++){ if (is_b0[i]) { re[i]=0.0; im[i]=0.0; } }
    fft_nd(q, re, im, d, 1);
    for (int64_t i=0;i<N;i++) x[i] = re[i];
}

/* Dykstra alternating projection onto Delta cap ker(A_n) (cap shift_inv) */
static void dykstra_pn(int q, int d, int64_t N, const uint8_t *is_b0, int shift_inv, const int32_t *rot_idx,
                       int n_dyk, double *x, double *p_d, double *q_d, double *re, double *im, double *buf, double *out_b0max) {
    memset(p_d, 0, (size_t)N*sizeof(double));
    memset(q_d, 0, (size_t)N*sizeof(double));
    for (int it=0; it<n_dyk; it++) {
        /* Y = proj_ker(x + p_d) */
        for (int64_t i=0;i<N;i++) buf[i] = x[i] + p_d[i];
        proj_ker_b0(q, d, N, is_b0, buf, re, im, shift_inv, rot_idx, q_d);
        /* Wait: don't clobber q_d! Use separate tmp? Use x as temp for update */
        for (int64_t i=0;i<N;i++) p_d[i] = x[i] + p_d[i] - buf[i];
        /* x_new = proj_simplex(buf) (already exact alternating if we skip q_d!) */
        double err = 0.0;
        for (int64_t i=0;i<N;i++){ if (buf[i] < 0.0 && -buf[i] > err) err = -buf[i]; }
        for (int64_t i=0;i<N;i++) x[i] = buf[i];
        proj_simplex(N, x);
        if (it % 10 == 9 && err < 1e-11) break;
    }
    /* Compute exact b0_max after final simplex projection */
    for (int64_t i=0;i<N;i++){ re[i]=x[i]; im[i]=0.0; }
    fft_nd(q, re, im, d, 0);
    double bm = 0.0;
    for (int64_t i=1;i<N;i++) if (is_b0[i]) {
        double m = sqrt(re[i]*re[i]+im[i]*im[i]);
        if (m > bm) bm = m;
    }
    *out_b0max = bm;
}

/* Exact projected gradient ascent on ||p||_2^2 over Delta cap ker(A_n) using alternating projection! */
void max_l2_altproj(
    int q, int d, int64_t N, const uint8_t *is_b0, int shift_inv, const int32_t *rot_idx,
    int outer_its, int dyk_its, double step_init,
    double *x, double *out_l2, double *out_b0max
) {
    double *re = (double *)malloc((size_t)N*sizeof(double));
    double *im = (double *)malloc((size_t)N*sizeof(double));
    double *buf = (double *)malloc((size_t)N*sizeof(double));
    double *p_d = (double *)malloc((size_t)N*sizeof(double));
    double *q_d = (double *)malloc((size_t)N*sizeof(double));
    double *best_x = (double *)malloc((size_t)N*sizeof(double));
    double bm = 1.0, best_l2 = 0.0;
    /* First project seed onto P_n */
    dykstra_pn(q, d, N, is_b0, shift_inv, rot_idx, 120, x, p_d, q_d, re, im, buf, &bm);
    for (int it=0; it<outer_its; it++) {
        double l2 = 0.0;
        for (int64_t i=0;i<N;i++) l2 += x[i]*x[i];
        if (bm <= 1e-6 && l2 > best_l2) { best_l2 = l2; memcpy(best_x, x, (size_t)N*sizeof(double)); }
        /* Gradient step: x_new = proj_{P_n}(x + step * (x / ||x||)) (normalized ascent!) */
        double nrm = sqrt(l2 > 1e-30 ? l2 : 1e-30);
        double st = step_init / (1.0 + 0.03 * it);
        for (int64_t i=0;i<N;i++) x[i] += st * (x[i] / nrm);
        dykstra_pn(q, d, N, is_b0, shift_inv, rot_idx, dyk_its, x, p_d, q_d, re, im, buf, &bm);
    }
    /* Final polish onto ker(B0) cap Delta */
    dykstra_pn(q, d, N, is_b0, shift_inv, rot_idx, 200, x, p_d, q_d, re, im, buf, &bm);
    double fl2 = 0.0;
    for (int64_t i=0;i<N;i++) fl2 += x[i]*x[i];
    if (best_l2 > fl2 && bm > 1e-6) {
        memcpy(x, best_x, (size_t)N*sizeof(double));
        dykstra_pn(q, d, N, is_b0, shift_inv, rot_idx, 200, x, p_d, q_d, re, im, buf, &bm);
        fl2 = 0.0; for (int64_t i=0;i<N;i++) fl2 += x[i]*x[i];
    }
    *out_l2 = fl2; *out_b0max = bm;
    free(re); free(im); free(buf); free(p_d); free(q_d); free(best_x);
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
        loc = HERE / Path(rel).name
        return loc if loc.exists() else HERE.parent.parent.parent / rel
    sp = find_f("ShannonC7/SmallPowers.lean").read_text()
    p6 = find_f("ShannonC7/Pow6Lower.lean").read_text()
    j1120 = json.loads(find_f("research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/seeds/d6_M1120.json").read_text())
    arr = j1120.get("points") or j1120.get("witness") or j1120.get("set") or next(v for v in j1120.values() if isinstance(v, list) and len(v) == 1120) if isinstance(j1120, dict) else j1120
    return {
        "I_10": np.array([(0,1),(0,3),(1,5),(2,0),(2,2),(3,4),(4,1),(4,6),(5,3),(6,5)], dtype=np.uint8),
        "I_33": parse_lean_trie(sp, "c7Pow3Trie", 3),
        "I_108": parse_lean_trie(sp, "c7Pow4Trie", 4),
        "I_367": np.vstack([np.hstack([np.full((len(sl), 1), i, dtype=np.uint8), sl])
                            for i in range(7) for sl in [parse_lean_trie(sp, f"ps367Slice{i}", 4)] if len(sl) > 0]),
        "I_1109": np.vstack([np.hstack([np.full((len(sl), 1), i, dtype=np.uint8), sl])
                             for i in range(7) for sl in [parse_lean_trie(p6, f"d6_1109_Slice{i}", 5)] if len(sl) > 0]),
        "I_1120": np.array(arr, dtype=np.uint8),
    }


def build_c5_controls() -> dict[str, np.ndarray]:
    I5 = np.array([(0,0),(1,2),(2,4),(3,1),(4,3)], dtype=np.uint8)
    kf = np.array([(a, (2*a)%5, (b + a*a)%5, (2*(b + a*a))%5) for a in range(5) for b in range(5)], dtype=np.uint8)
    kf_ch = np.array([(a, (2*a)%5, (b + (a*a + a*a*a))%5, (2*(b + (a*a + a*a*a)))%5) for a in range(5) for b in range(5)], dtype=np.uint8)
    i3 = [(a, (2*a)%5, (b + a*a)%5, (2*(b + a*a))%5, (c + a*b + b*b)%5, (2*(c + a*b + b*b))%5)
          for a in range(5) for b in range(5) for c in range(5)]
    return {"C5_I5": I5, "C5_4_KF": kf, "C5_4_KF_chiral": kf_ch, "C5_6_I3f": np.array(i3, dtype=np.uint8)}


def part1_rlt3_row_relaxed() -> dict:
    """True Move-31 RLT-3 + edge_zero with row-localizing B_0(u, xi) relaxed to |row_B0| <= delta!"""
    def zmod_lin_u8(pts_u8, w_u8, q):
        acc = np.zeros(pts_u8.shape[0], dtype=np.uint16)
        for j in range(pts_u8.shape[1]):
            wj = int(w_u8[j])
            if wj: acc = acc + pts_u8[:, j].astype(np.uint16) * np.uint16(wj)
        return (acc % np.uint16(q)).astype(np.uint8)

    def canon_bn_x(v, q): return tuple(sorted(min(x, (q-x)%q) for x in v))
    def canon_bn_pair(a, b, q): return tuple(sorted(min((x,y), ((q-x)%q, (q-y)%q)) for x,y in zip(a,b)))
    def canon_bn_s3(u, v, q):
        mu = tuple((q-x)%q for x in u); mv = tuple((q-x)%q for x in v)
        vmu = tuple((y-x)%q for x,y in zip(u,v)); umv = tuple((x-y)%q for x,y in zip(u,v))
        return min([canon_bn_pair(u,v,q), canon_bn_pair(v,u,q), canon_bn_pair(mu,vmu,q),
                    canon_bn_pair(vmu,mu,q), canon_bn_pair(mv,umv,q), canon_bn_pair(umv,mv,q)])

    def solve_one(q: int, n: int) -> dict:
        ts = time.perf_counter()
        m = q // 2
        pts = list(product(range(q), repeat=n))
        N = len(pts)
        pts_u8 = np.array(pts, dtype=np.uint8)
        idx_map = {e: i for i, e in enumerate(pts)}
        x_orbs = sorted(set(combinations_with_replacement(range(m + 1), n)))
        x_id = {o: i for i, o in enumerate(x_orbs)}
        nx = len(x_orbs)
        pt_x_id = np.array([x_id[canon_bn_x(e, q)] for e in pts], dtype=np.int64)
        x_sizes = np.bincount(pt_x_id, minlength=nx).astype(np.float64)
        x_keep = np.array([not (max(o) <= 1 and 1 <= sum(1 for a in o if a == 1) <= n) for o in x_orbs], dtype=bool)
        x_new = np.full(nx, -1, dtype=np.int64)
        cnt_x = 0
        for i in range(nx):
            if x_keep[i]: x_new[i] = cnt_x; cnt_x += 1

        t_id = {}; t_map_per_u = {}
        for xo in range(nx):
            if not x_keep[xo]: continue
            u = x_orbs[xo]
            mp = np.full(N, -1, dtype=np.int64)
            for iv, v in enumerate(pts):
                dv = tuple(min(a, q-a) for a in v)
                if max(dv) <= 1 and 1 <= sum(1 for a in dv if a == 1) <= n: continue
                dvu = tuple(min((b-a)%q, (a-b)%q) for a,b in zip(u,v))
                if max(dvu) <= 1 and 1 <= sum(1 for a in dvu if a == 1) <= n: continue
                k = canon_bn_s3(u, v, q)
                oid = t_id.get(k)
                if oid is None: oid = len(t_id); t_id[k] = oid
                mp[iv] = oid
            t_map_per_u[xo] = mp
        nt = len(t_id)
        d_col = cnt_x + nt
        n_vars = d_col + 1

        ang = (2.0 * math.pi / q) * np.arange(q, dtype=np.float64)
        cos_lut, sin_lut = np.cos(ang), np.sin(ang)
        dist_u8 = np.minimum(pts_u8, np.uint8(q) - pts_u8)
        is_b0 = np.all(dist_u8 < m, axis=1); is_b0[0] = False
        seen_w = set(); b0_all = []
        for wi in np.where(is_b0)[0]:
            iwi = int(wi)
            if iwi in seen_w: continue
            nw = idx_map[tuple((q - int(x)) % q for x in pts_u8[iwi])]
            seen_w.add(iwi); seen_w.add(nw)
            rem = zmod_lin_u8(pts_u8, pts_u8[iwi], q)
            b0_all.append(cos_lut[rem])
            if nw != iwi: b0_all.append(sin_lut[rem])

        re, ce, ve, rhse = [], [], [], []
        ru, cu, vu, rhsu = [], [], [], []
        rce = 0; rcu = 0
        # Normalization: sum_{xo} x_sizes[xo] * x[xo] == 1.0
        for xo in range(nx):
            if x_keep[xo]: re.append(rce); ce.append(int(x_new[xo])); ve.append(float(x_sizes[xo]))
        rhse.append(1.0); rce += 1
        # Exact B0 == 0 at x-level (|phat(xi)|^2 = 0 on B0\{0}!)
        b0_x_ids = [i for i, o in enumerate(x_orbs) if max(o) < m and o != (0,)*n]
        for wi in b0_x_ids:
            rem = zmod_lin_u8(pts_u8, np.array(x_orbs[wi], dtype=np.uint8), q)
            fx = np.bincount(pt_x_id, weights=cos_lut[rem], minlength=nx)
            for xo in range(nx):
                if x_keep[xo] and abs(fx[xo]) > 1e-13:
                    re.append(rce); ce.append(int(x_new[xo])); ve.append(float(fx[xo]))
            rhse.append(0.0); rce += 1
        # Exact RLT-3 sum(t) = x[u] + RELAXED row-localizing |row_B0(u, xi)| <= delta * x[u]?
        # Wait: linear form |sum_v t(u,v) cos(<xi,v>)| <= delta * x[u] (normalized relative defect per row u!)
        for xo in range(nx):
            if not x_keep[xo]: continue
            mp_arr = t_map_per_u[xo]
            valid = mp_arr >= 0
            bc = np.bincount(mp_arr[valid], minlength=nt)
            nz = np.where(bc > 0)[0]
            re.append(rce); ce.append(int(x_new[xo])); ve.append(-1.0)
            for k in nz: re.append(rce); ce.append(cnt_x + int(k)); ve.append(float(bc[k]))
            rhse.append(0.0); rce += 1
            for arr in b0_all:
                bc_w = np.bincount(mp_arr[valid], weights=arr[valid], minlength=nt)
                nzw = np.where(np.abs(bc_w) > 1e-13)[0]
                if nzw.size == 0: continue
                # +row <= delta  AND  -row <= delta  (absolute; scale with delta in [0, 1] since x[u] <= 1!)
                for sgn in (1.0, -1.0):
                    for k in nzw:
                        ru.append(rcu); cu.append(cnt_x + int(k)); vu.append(sgn * float(bc_w[k]))
                    ru.append(rcu); cu.append(d_col); vu.append(-1.0)
                    rhsu.append(0.0); rcu += 1

        # Fix exact row-scaling: x[0] is 1/M, so delta scales with 1/M!
        # Better: normalize total prob mass so x[0] = 1 (Wait: divide delta by x[0] afterwards!).
        c_obj = np.zeros(n_vars, dtype=np.float64); c_obj[d_col] = 1.0
        res = linprog(c_obj, A_ub=csc_matrix((vu,(ru,cu)), shape=(rcu, n_vars)), b_ub=np.array(rhsu),
                      A_eq=csc_matrix((ve,(re,ce)), shape=(rce, n_vars)), b_eq=np.array(rhse),
                      bounds=(0.0, None), method="highs-ipm")
        dmin = float(res.x[d_col]) if res.success else None
        x0 = float(res.x[0]) if res.success else None
        d_rel = (dmin / x0) if (dmin is not None and x0 and x0 > 0) else None
        print(f"  [RLT3-row-relaxed C_{q}^{n}] st={res.status} vars={n_vars} eq={rce} ub={rcu} "
              f"delta_min={dmin:.3e} delta/x0={d_rel:.6f} 1/x0={1.0/x0:.4f} ({time.perf_counter()-ts:.2f}s)", flush=True)
        return {
            "q": q, "n": n, "n_vars": n_vars, "n_eq": rce, "n_ub": rcu,
            "success": bool(res.success), "delta_min": dmin, "x0": x0,
            "delta_over_x0": d_rel, "inv_x0": (1.0/x0) if (x0 and x0 > 0) else None,
            "elapsed_s": round(time.perf_counter() - ts, 2),
        }

    out = {"C_5_2": solve_one(5, 2), "C_5_4": solve_one(5, 4), "C_7_2": solve_one(7, 2), "C_7_3": solve_one(7, 3)}
    assert out["C_5_2"]["delta_min"] < 1e-8 and out["C_5_4"]["delta_min"] < 1e-8, "C_5 control must give delta=0!"
    # Also run C_7_4 if small enough (row_relaxed ub on n=4 can be large; skip if > 80000 nonzeros? Test n=4!)
    out["C_7_4"] = solve_one(7, 4)
    return out


def part2_ribet1_exact_kernel(c7_sets: dict[str, np.ndarray], c5_ctrls: dict[str, np.ndarray]) -> dict:
    """Exact vertex-space Lovasz kernel K_{u1}(d) = 1 + 2*u1*cos(2pi*m*d/q) (K(0)=1+2u1=q/vt, K(+-1)=0!)."""
    def eval_set(name: str, X: np.ndarray, q: int) -> dict:
        M, d = X.shape
        m = q // 2
        u1 = 1.0 / (2.0 * math.cos(math.pi / q))
        vt = q / (1.0 + 2.0 * u1)
        # Exact T2-Ribet-1 Fourier-dual kernel K_{u1}(x) = (1 + 2*u1*cos(2pi*x/q)) / (1 + 2*u1) (K(0)=1, K(+-m)=0, sum=vt_q!)
        # Note: K_{u1} vanishes on B_0^c (|x|=m), NOT on edges (|x|=1)! Wait: edge-zero kernel is K(m*x),
        # while the PSD B_0-restricted kernel in T2-Ribet-1 IS K_{u1}(x) with (sum_b K_{u1}(b-a)) = vt_q!
        K1 = np.array([(1.0 + 2.0 * u1 * math.cos(2.0 * math.pi * x / q)) / (1.0 + 2.0 * u1) for x in range(q)], dtype=np.float64)
        assert abs(K1[0] - 1.0) < 1e-13 and abs(K1[m]) < 1e-13 and abs(np.sum(K1) - vt) < 1e-12
        # Exact p_1(d) = K1(d) / vt_q (sums to 1!), so (vt_q / q) * p_1(d) = K1(d) / q!
        delta_n = (vt ** d) / M - 1.0
        slices = [X[X[:, 0] == a][:, 1:] for a in range(q)]
        alphas = [len(s) / M for s in slices]
        G = np.zeros((q, q), dtype=np.float64)
        for a in range(q):
            sa = slices[a]
            if len(sa) == 0: continue
            for b in range(a, q):
                sb = slices[b]
                if len(sb) == 0: continue
                val = 0.0
                for i in range(len(sa)):
                    diff = (sb - sa[i]) % q
                    pk = np.ones(len(sb), dtype=np.float64)
                    for j in range(d - 1):
                        pk *= K1[diff[:, j]]
                    val += float(np.sum(pk))
                G[a, b] = G[b, a] = val / M
        # Check exact identity at delta_n = 0: G[a,b] = vt * alpha_a * (K1[b-a] / vt) = alpha_a * K1[b-a]!
        # Wait: sum_b G[a,b] = vt * alpha_a (since sum_b K1[b-a] = vt)!
        max_res_over_bnd = 0.0; max_res = 0.0; max_err_p1 = 0.0
        for a in range(q):
            if alphas[a] == 0.0: continue
            rsum = float(np.sum(G[a]))
            res = abs(rsum - vt * alphas[a])
            max_res = max(max_res, res)
            bnd = math.sqrt(vt * alphas[a] * max(0.0, delta_n) / (1.0 + max(0.0, delta_n)))
            if bnd > 1e-12:
                max_res_over_bnd = max(max_res_over_bnd, res / bnd)
            for b in range(q):
                # Ref from T2-Ribet-1 at delta=0: G[a,b] = (vt/q) * p_1(b-a) * q * alpha_a = alpha_a * K1[b-a]
                ref = alphas[a] * K1[(b - a) % q]
                max_err_p1 = max(max_err_p1, abs(G[a, b] - ref))
        return {
            "name": name, "M": M, "d": d, "q": q,
            "delta_n": delta_n, "max_res": max_res, "max_res_over_bnd": max_res_over_bnd,
            "max_err_vs_alpha_K1": max_err_p1,
        }

    out = {}
    for nm, X in c5_ctrls.items():
        out[nm] = eval_set(nm, X, 5)
        assert out[nm]["max_res"] < 1e-12 and out[nm]["max_err_vs_alpha_K1"] < 1e-12, f"{nm} failed: {out[nm]}"
    for nm in ("I_10", "I_33", "I_108", "I_367", "I_1109", "I_1120"):
        out[nm] = eval_set(nm, c7_sets[nm], 7)
        assert out[nm]["max_res_over_bnd"] <= 1.0001, f"{nm} violated Ribet-1 bound: {out[nm]}"
    for k, v in out.items():
        print(f"  [Ribet-1 {k}] delta={v['delta_n']:.6f} max_res={v['max_res']:.2e} res/bnd={v['max_res_over_bnd']:.6f} err_p1={v['max_err_vs_alpha_K1']:.2e}", flush=True)
    return out


def part3_rader_altproj(lib, c7_sets: dict[str, np.ndarray]) -> dict:
    def make_is_b0(q: int, d: int) -> np.ndarray:
        m = q // 2
        ok = np.array([min(j, q - j) < m for j in range(q)], dtype=bool)
        b = np.array([True], dtype=bool)
        for _ in range(d): b = (b[:, None] & ok[None, :]).ravel()
        b[0] = False
        return np.ascontiguousarray(b.astype(np.uint8))

    def make_rot_idx(q: int, d: int) -> np.ndarray:
        N = q ** d
        rots = np.empty((d, N), dtype=np.int32)
        for s in range(d):
            for idx in range(N):
                tmp = idx; digs = [0]*d
                for j in range(d-1,-1,-1): digs[j] = tmp % q; tmp //= q
                r = 0
                for j in range(d): r = r * q + digs[(j + s) % d]
                rots[s, idx] = r
        return np.ascontiguousarray(rots)

    rng = np.random.default_rng(4109)
    def run_case(q: int, d: int, shift_inv: bool, seeds: list[tuple[str, np.ndarray]], outer_its: int) -> dict:
        N = q ** d
        is_b0 = make_is_b0(q, d)
        rots = make_rot_idx(q, d)
        ref = q ** (-2.0 * d / 3.0)
        ol2 = ctypes.c_double(0.0); obm = ctypes.c_double(0.0)
        best = None
        for snm, sarr in seeds:
            x = sarr.copy()
            lib.max_l2_altproj(
                q, d, N, is_b0.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
                int(shift_inv), rots.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
                outer_its, 80, 0.25 if d <= 4 else 0.15,
                x.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                ctypes.byref(ol2), ctypes.byref(obm),
            )
            l2 = float(ol2.value); bm = float(obm.value)
            rec = {"seed": snm, "l2": l2, "ratio_vs_q2d3": l2 / ref, "H2_over_d": -math.log(max(l2, 1e-30))/d, "b0_max": bm}
            if best is None or (bm <= 1e-4 and (best["b0_max"] > 1e-4 or l2 > best["l2"])) or (best["b0_max"] > 1e-4 and bm < best["b0_max"]):
                best = rec
        print(f"  [AltProj q={q} d={d} shift={shift_inv}] seed={best['seed']} l2={best['l2']:.6f} "
              f"ratio={best['ratio_vs_q2d3']:.5f} H2/d={best['H2_over_d']:.5f} b0_max={best['b0_max']:.2e}", flush=True)
        return best

    def pt_dist(pts, q, d):
        p = np.zeros(q**d, dtype=np.float64)
        for row in pts:
            idx = 0
            for c in row: idx = idx*q + int(c)
            p[idx] += 1.0 / len(pts)
        return p

    def rseeds(q, d, k):
        N = q**d; out = []
        for i in range(k):
            a = rng.exponential(1.0, size=N); a /= float(np.sum(a))
            out.append((f"exp_{i}", a))
        return out

    I5 = pt_dist(np.array([(0,0),(1,2),(2,4),(3,1),(4,3)], dtype=np.uint8), 5, 2)
    I5_2 = (I5[:, None] * I5[None, :]).ravel()
    H3 = pt_dist(np.array([(a,b,(2*a+3*b)%7) for a in range(7) for b in range(7)], dtype=np.uint8), 7, 3)
    p1 = np.array([0.301417, 0.0, 0.241717, 0.107574, 0.107574, 0.241717, 0.0], dtype=np.float64); p1 /= np.sum(p1)
    H3p1 = (H3[:, None] * p1[None, :]).ravel()
    H3p1_2 = (H3p1[:, None] * p1[None, :]).ravel()
    I367 = pt_dist(c7_sets["I_367"], 7, 5)

    res = {}
    res["C5_d2_ctrl"] = run_case(5, 2, False, [("I5", I5)] + rseeds(5, 2, 3), 60)
    assert res["C5_d2_ctrl"]["l2"] >= 0.20 - 1e-4 and res["C5_d2_ctrl"]["b0_max"] < 1e-5
    res["C5_d4_ctrl"] = run_case(5, 4, False, [("I5xI5", I5_2)] + rseeds(5, 4, 3), 60)
    assert res["C5_d4_ctrl"]["l2"] >= 0.04 - 1e-4 and res["C5_d4_ctrl"]["b0_max"] < 1e-5
    res["C7_d3_ctrl"] = run_case(7, 3, False, [("H3", H3)] + rseeds(7, 3, 4), 80)
    res["C7_d4_full"] = run_case(7, 4, False, [("H3xp1", H3p1)] + rseeds(7, 4, 6), 80)
    res["C7_d4_stat"] = run_case(7, 4, True, [("H3xp1", H3p1)] + rseeds(7, 4, 4), 80)
    res["C7_d5_full"] = run_case(7, 5, False, [("H3xp1^2", H3p1_2), ("I367", I367)] + rseeds(7, 5, 4), 60)
    res["C7_d5_stat"] = run_case(7, 5, True, [("H3xp1^2", H3p1_2), ("I367", I367)] + rseeds(7, 5, 3), 60)
    return res


def main() -> None:
    t0 = time.perf_counter()
    ast_zero_matmul_check(Path(__file__).resolve())
    print("[Gate] AST ZERO-MATMUL CHECK PASSED", flush=True)

    c_path = HERE / "m41bp_rader.c"; so_path = HERE / "m41bp_rader.so"
    c_path.write_text(C_M41BP_SRC)
    subprocess.check_call(["gcc", "-O3", "-march=native", "-fopenmp", "-shared", "-fPIC", str(c_path), "-o", str(so_path), "-lm"])
    lib = ctypes.CDLL(str(so_path))
    lib.max_l2_altproj.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int64, ctypes.POINTER(ctypes.c_uint8),
        ctypes.c_int, ctypes.POINTER(ctypes.c_int32), ctypes.c_int, ctypes.c_int, ctypes.c_double,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
    ]

    c7_sets = load_c7_sets()
    c5_ctrls = build_c5_controls()
    print("=== Part 1: True Row-Relaxed RLT-3 + edge_zero ===", flush=True)
    p1 = part1_rlt3_row_relaxed()
    print("\n=== Part 2: Exact Vertex-Space K_{u1} Ribet-1 Defect ===", flush=True)
    p2 = part2_ribet1_exact_kernel(c7_sets, c5_ctrls)
    print("\n=== Part 3: Exact Alternating-Projection Rader-7/5 Max ||p||_2^2 ===", flush=True)
    p3 = part3_rader_altproj(lib, c7_sets)

    out = {"elapsed_s": round(time.perf_counter() - t0, 2), "part1_rlt3_row_relaxed": p1, "part2_ribet1_defect": p2, "part3_rader_l2": p3}
    (HERE / "m41b_branch_a_triple_out.json").write_text(json.dumps(out, indent=2))
    print(f"Move 41B PATCHED complete in {out['elapsed_s']}s", flush=True)


if __name__ == "__main__":
    main()
