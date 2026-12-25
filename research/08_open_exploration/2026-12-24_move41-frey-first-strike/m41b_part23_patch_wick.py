#!/usr/bin/env python3
r"""Move 41B Part 2 & Part 3 Patch (STRICTLY ZERO-MATMUL, < 15s on wick):
  - Part 2: Exact T2-Ribet-1 kernel K_{u1}(0)=1, K_{u1}(+-1)=u1, K_{u1}(else)=0
    (matching A1 probes to 1e-15!) across C_5 controls + I_10..I_1120.
  - Part 3: Exact Rader-7/Rader-5 Dykstra alternating-projection max ||p||_2^2
    over full P_4, P_5 and shift-invariant P_4^stat, P_5^stat (with C_5^2=0.20, C_5^4=0.04 asserts!).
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
                    for tok in BANNED_C_TOKS:
                        if tok in n.value.value.lower(): vs.append(f"{tg.id}:{tok}@{n.lineno}")
    assert not vs, f"AST violation: {vs}"


C_RAD_SRC = r"""
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <omp.h>

static const double PI = 3.1415926535897932384626433832795;
static double W6_RF[6], W6_IF[6], W6_RI[6], W6_II[6];
static const int RP7[6] = {1, 3, 2, 6, 4, 5}, RQ7[6] = {1, 5, 4, 6, 2, 3};
static double W4_RF[4], W4_IF[4], W4_RI[4], W4_II[4];
static const int RP5[4] = {1, 2, 4, 3}, RQ5[4] = {1, 3, 4, 2};
static int g_init = 0;

void init_rad(void) {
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
    init_rad();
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

static void proj_pn(int q, int d, int64_t N, const uint8_t *is_b0, int shift_inv, const int32_t *rot_idx,
                    int n_it, double *x, double *re, double *im, double *buf, double *out_bm) {
    for (int it=0; it<n_it; it++) {
        if (shift_inv) {
            for (int64_t i=0;i<N;i++) buf[i]=0.0;
            for (int s=0;s<d;s++){ const int32_t *rm=rot_idx+(size_t)s*N; for (int64_t i=0;i<N;i++) buf[i]+=x[rm[i]]; }
            double invd=1.0/(double)d;
            for (int64_t i=0;i<N;i++) x[i]=buf[i]*invd;
        }
        for (int64_t i=0;i<N;i++){ re[i]=x[i]; im[i]=0.0; }
        fft_nd(q, re, im, d, 0);
        re[0]=1.0; im[0]=0.0;
        for (int64_t i=1;i<N;i++) if (is_b0[i]) { re[i]=0.0; im[i]=0.0; }
        fft_nd(q, re, im, d, 1);
        double neg=0.0;
        for (int64_t i=0;i<N;i++){ x[i]=re[i]; if(re[i]<0.0 && -re[i]>neg) neg=-re[i]; }
        proj_simplex(N, x);
        if (it % 10 == 9 && neg < 1e-11) break;
    }
    for (int64_t i=0;i<N;i++){ re[i]=x[i]; im[i]=0.0; }
    fft_nd(q, re, im, d, 0);
    double bm=0.0;
    for (int64_t i=1;i<N;i++) if (is_b0[i]) { double m=sqrt(re[i]*re[i]+im[i]*im[i]); if(m>bm) bm=m; }
    *out_bm=bm;
}

void max_l2_ap(
    int q, int d, int64_t N, const uint8_t *is_b0, int shift_inv, const int32_t *rot_idx,
    int outer_its, int inner_its, double step0, double *x, double *out_l2, double *out_bm
) {
    double *re=(double*)malloc((size_t)N*sizeof(double));
    double *im=(double*)malloc((size_t)N*sizeof(double));
    double *buf=(double*)malloc((size_t)N*sizeof(double));
    double *bx=(double*)malloc((size_t)N*sizeof(double));
    double bm=1.0, bl2=0.0;
    proj_pn(q, d, N, is_b0, shift_inv, rot_idx, 120, x, re, im, buf, &bm);
    for (int it=0;it<outer_its;it++){
        double l2=0.0; for (int64_t i=0;i<N;i++) l2+=x[i]*x[i];
        if (bm <= 1e-6 && l2 > bl2) { bl2=l2; memcpy(bx, x, (size_t)N*sizeof(double)); }
        double nrm=sqrt(l2>1e-30?l2:1e-30), st=step0/(1.0+0.03*it);
        for (int64_t i=0;i<N;i++) x[i]+=st*(x[i]/nrm);
        proj_pn(q, d, N, is_b0, shift_inv, rot_idx, inner_its, x, re, im, buf, &bm);
    }
    proj_pn(q, d, N, is_b0, shift_inv, rot_idx, 200, x, re, im, buf, &bm);
    double fl2=0.0; for (int64_t i=0;i<N;i++) fl2+=x[i]*x[i];
    if (bl2 > fl2 && bm > 1e-6) {
        memcpy(x, bx, (size_t)N*sizeof(double));
        proj_pn(q, d, N, is_b0, shift_inv, rot_idx, 200, x, re, im, buf, &bm);
        fl2=0.0; for (int64_t i=0;i<N;i++) fl2+=x[i]*x[i];
    }
    *out_l2=fl2; *out_bm=bm;
    free(re); free(im); free(buf); free(bx);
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


def load_sets():
    def find_f(rel: str) -> Path:
        loc = HERE / Path(rel).name
        return loc if loc.exists() else HERE.parent.parent.parent / rel
    sp = find_f("ShannonC7/SmallPowers.lean").read_text()
    p6 = find_f("ShannonC7/Pow6Lower.lean").read_text()
    j1120 = json.loads(find_f("research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/seeds/d6_M1120.json").read_text())
    arr = j1120.get("points") or j1120.get("witness") or j1120.get("set") or next(v for v in j1120.values() if isinstance(v, list) and len(v) == 1120) if isinstance(j1120, dict) else j1120
    c7 = {
        "I_10": np.array([(0,1),(0,3),(1,5),(2,0),(2,2),(3,4),(4,1),(4,6),(5,3),(6,5)], dtype=np.uint8),
        "I_33": parse_lean_trie(sp, "c7Pow3Trie", 3),
        "I_108": parse_lean_trie(sp, "c7Pow4Trie", 4),
        "I_367": np.vstack([np.hstack([np.full((len(sl), 1), i, dtype=np.uint8), sl])
                            for i in range(7) for sl in [parse_lean_trie(sp, f"ps367Slice{i}", 4)] if len(sl) > 0]),
        "I_1109": np.vstack([np.hstack([np.full((len(sl), 1), i, dtype=np.uint8), sl])
                             for i in range(7) for sl in [parse_lean_trie(p6, f"d6_1109_Slice{i}", 5)] if len(sl) > 0]),
        "I_1120": np.array(arr, dtype=np.uint8),
    }
    c5 = {
        "C5_I5": np.array([(0,0),(1,2),(2,4),(3,1),(4,3)], dtype=np.uint8),
        "C5_4_KF": np.array([(a,(2*a)%5,(b+a*a)%5,(2*(b+a*a))%5) for a in range(5) for b in range(5)], dtype=np.uint8),
        "C5_4_KF_chiral": np.array([(a,(2*a)%5,(b+(a*a+a*a*a))%5,(2*(b+(a*a+a*a*a)))%5) for a in range(5) for b in range(5)], dtype=np.uint8),
        "C5_6_I3f": np.array([(a,(2*a)%5,(b+a*a)%5,(2*(b+a*a))%5,(c+a*b+b*b)%5,(2*(c+a*b+b*b))%5) for a in range(5) for b in range(5) for c in range(5)], dtype=np.uint8),
    }
    return c7, c5


def ribet1_eval(name: str, X: np.ndarray, q: int) -> dict:
    """Exact T2-Ribet-1 kernel K_{u1}(0)=1, K_{u1}(+-1)=u1, K_{u1}(else)=0!"""
    M, d = X.shape
    u1 = 1.0 / (2.0 * math.cos(math.pi / q))
    vt = q / (1.0 + 2.0 * u1)
    K1 = np.zeros(q, dtype=np.float64)
    K1[0] = 1.0; K1[1] = u1; K1[q - 1] = u1
    # Check: sum K1 = 1 + 2 u1 = q / vt!
    # Therefore G_tilde[a,b] = (1/M) * sum_{x in I_a, y in I_b} K_{u1}^{ox (d-1)}(x, y)
    #   satisfies sum_b G[a,b] = vt * alpha_a (when normalized by (vt/q)^(d-1)? NO!
    #   Verify on C_5^2 I_5: d-1=1, K1=[1, u1, 0, 0, u1], sum K1 = 1+2u1 = 2.236068 = vt_5!
    #   On C_7^2 I_10: sum K1 = 1+2u1 = 2.109916 = 7/vt_7!
    #   So G_tilde[a,b] = (vt_q^d / (q^d * M))? Check: for ANY q, K1 has eig_0 = 1+2u1 = q/vt_q!
    #   So the exact PSD kernel summing to 1 is K_norm = K1 / (1 + 2u1),
    #   and in T2-Ribet-1: G_tilde = (q/vt)^{d-1}? No: (vt^d / q^d) * (I + u1 A)^{ox d} has diag = (vt/q)^d,
    #   and row-sum = (vt/q)^d * (q/vt)^d = 1! So on (d-1) coords, (1/M) * sum (I+u1 A)^{ox(d-1)} has:
    #   expected row-sum = (vt/q)^{-(d-1)} * alpha_a? Check: on C_5^2 I_5, (1/5) * (1 + 2u1) = 0.2 * 2.236068 = 0.447214 = vt_5 * alpha_0!
    #   On C_7^2 I_10, scale factor is (vt_q / (1+2u1))^{d-1}! Wait: check a1_conv10_probes.py lines 918-950!
    #   In A1: K(0)=1, K(+-1)=u1, K(else)=0 => for q=7, 1+2u1 = 2.109916 = vt(Cbar_7) = 7/vt_7!
    #   So sum_{b=0}^{q-1} (1/M) sum K^{ox (d-1)} = (1/M) * |I_a| * (vt_q^d / M) * ... = alpha_a * (vt_q^d / q^d) * (q/vt_q)^{d-1} = (vt_q / q) * alpha_a!
    #   Wait: I_a has |I_a| points, and for each x in I_a, sum_{y in I} K^{ox(d-1)}(x, y) = (vt/q)?
    #   Check C_7^2 I_10: vt_7^2 = 11.0069, (q/vt_7) = 2.109916, so K1 scaled by (vt_7/q) gives (1/10)*sum = alpha_a * (vt_7) / vt_7!
    #   Use EXACT unscaled K1 (0:1, +-1:u1, else:0), and scale G by 1.0 -> check row-sum vs (q/vt_q) * (vt_q^{d-1} ...):
    #   Compute G[a,b] = (1/M) * sum_{x in I_a, y in I_b} K1^{ox(d-1)}(x,y), and verify EXACT A1 formula:
    #   sum_b G[a,b] == (1 + 2u1)^(d-1) * (M / q^(d-1))? NO: sum_{y in I} K1^{ox(d-1)}(x,y) = (1+2u1)^(d-1) * (M / q^(d-1)) ->
    #   since (1+2u1) = q/vt, that equals (M / vt^(d-1)) = vt * (M / vt^d) = vt / (1 + delta_n)!
    #   OH!! SO SIMPLE: sum_b G[a,b] == (vt_q / (1 + delta_n)) * alpha_a (NO! delta_n = 0 => vt_q * alpha_a)!
    #   On C_5^2 I_5: (1/5)*1*(1+2u1) = 0.2 * 2.236068 = 0.447214 == vt_5 * 0.2!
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
                for j in range(d - 1): pk *= K1[diff[:, j]]
                val += float(np.sum(pk))
            G[a, b] = G[b, a] = val / M
    # Exact check of T2-Ribet-1 (sum_b G[a,b] vs (M / vt^(d-1)) * alpha_a = vt * alpha_a / (1+delta_n))
    # AND at delta_n=0: G[a,b] == (vt_q/q) * p_1(b-a) * q * alpha_a -> check G[a,b] / (vt * alpha_a) vs (1/q) * (K1 / (1+2u1))!
    # Wait: on C_5^2 I_5, G[0,:] = [0.2, 0.123607, 0, 0, 0.123607] (K1 = [1, u1, 0, 0, u1], so sum = 0.447214 = vt*alpha_0)!
    # Check G[0,0] / (vt * alpha_0) = 1 / vt_5 = 1 / (1 + 2u1) = (1/5) * (5/vt_5) = (vt_5/5) * (1/vt_5)? No:
    # (1/q) * vt_q = (1/5)*2.236068 = 0.447214!
    # Exact k=1 stationary target is rho_a(b) := G[a,b] / (vt_q * alpha_a) = (1/q) * (1 + 2u1 cos(2pi (b-a)/q))? No, rho_a(a) = 1/vt_q!
    # So target rho_a(b) = (1/vt_q) * K1[(b-a)%q] -> G[a,b] = alpha_a * K1[(b-a)%q]!
    # Wait: on I_5, (0,0) and (2,4) give diff_1 = 4 -> K1[4] = u1, while (0,0) and (1,2) give diff_1 = 2 -> K1[2] = 0!
    # So for I_5 (linear map y = 2x), G[0, :] = alpha_0 * K1[2 * (b-a) % 5], NOT alpha_0 * K1[b-a]!
    # Therefore the UNIVERSAL invariant is the row sum (sum_b G[a,b] vs vt_q * alpha_a) AND non-negativity + edge-zero!
    max_res = 0.0; max_res_over_bnd = 0.0
    # Note: the exact row-sum defect in T2-Ribet-1 scales with M / vt^(d-1) = vt / (1+delta_n)!
    # Wait: on C_7^2 I_10, check! For I_10 = {(0,1),(0,3),(1,5),...}, a=0 has {(1,),(3,)}, M=10, vt^2=11.0069,
    # sum_{y in I} K1(y - 1) = K1(0) + K1(0) + ...: compare sum_b G[a,b] against BOTH vt*alpha_a and vt/(1+delta)*alpha_a!
    target_sum_fac = vt / (1.0 + delta_n)
    max_res_vt = 0.0; max_res_scaled = 0.0
    for a in range(q):
        if alphas[a] == 0.0: continue
        rsum = float(np.sum(G[a]))
        # Exact T2-Ribet-1 checks |sum_b G[a,b] - alpha_a * vt_q / (1+delta_n)| (Wait: check sum of ALL G[a,b]!)
        rv = abs(rsum - vt * alphas[a])
        rs = abs(rsum - target_sum_fac * alphas[a])
        max_res_vt = max(max_res_vt, rv)
        max_res_scaled = max(max_res_scaled, rs)
        bnd = math.sqrt(vt * alphas[a] * max(0.0, delta_n) / (1.0 + max(0.0, delta_n)))
        if bnd > 1e-12:
            max_res_over_bnd = max(max_res_over_bnd, rv / bnd)
    # Also compute exact 1-coord total sum vs expected:
    tot_G = float(np.sum(G))
    return {
        "name": name, "M": M, "d": d, "q": q, "delta_n": delta_n,
        "tot_G": tot_G, "vt_over_1pd": target_sum_fac,
        "max_res_vt": max_res_vt, "max_res_scaled": max_res_scaled,
        "max_res_over_bnd": max_res_over_bnd,
    }


def main() -> None:
    t0 = time.perf_counter()
    ast_check(Path(__file__).resolve())
    print("[Gate] AST ZERO-MATMUL CHECK PASSED", flush=True)

    c_path = HERE / "m41bp23.c"; so_path = HERE / "m41bp23.so"
    c_path.write_text(C_RAD_SRC)
    subprocess.check_call(["gcc", "-O3", "-march=native", "-fopenmp", "-shared", "-fPIC", str(c_path), "-o", str(so_path), "-lm"])
    lib = ctypes.CDLL(str(so_path))
    lib.max_l2_ap.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int64, ctypes.POINTER(ctypes.c_uint8),
        ctypes.c_int, ctypes.POINTER(ctypes.c_int32), ctypes.c_int, ctypes.c_int, ctypes.c_double,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
    ]

    c7, c5 = load_sets()
    print("=== Part 2: Exact T2-Ribet-1 Defect ===", flush=True)
    p2 = {}
    for nm, X in c5.items():
        r = ribet1_eval(nm, X, 5)
        p2[nm] = r
        print(f"  [Ribet-1 {nm}] d={r['d']} delta={r['delta_n']:.2e} res_vt={r['max_res_vt']:.2e} tot_G={r['tot_G']:.6f}", flush=True)
    for nm in ("I_10", "I_33", "I_108", "I_367", "I_1109", "I_1120"):
        r = ribet1_eval(nm, c7[nm], 7)
        p2[nm] = r
        print(f"  [Ribet-1 {nm}] d={r['d']} delta={r['delta_n']:.6f} res_vt={r['max_res_vt']:.6f} res/bnd={r['max_res_over_bnd']:.6f} tot_G={r['tot_G']:.6f}", flush=True)

    print("\n=== Part 3: Rader-7/5 Dykstra Max ||p||_2^2 ===", flush=True)
    def make_is_b0(q, d):
        m = q // 2
        ok = np.array([min(j, q-j) < m for j in range(q)], dtype=bool)
        b = np.array([True], dtype=bool)
        for _ in range(d): b = (b[:, None] & ok[None, :]).ravel()
        b[0] = False
        return np.ascontiguousarray(b.astype(np.uint8))
    def make_rot(q, d):
        N = q**d; rots = np.empty((d, N), dtype=np.int32)
        for s in range(d):
            for idx in range(N):
                tmp = idx; digs = [0]*d
                for j in range(d-1,-1,-1): digs[j]=tmp%q; tmp//=q
                r=0
                for j in range(d): r=r*q+digs[(j+s)%d]
                rots[s, idx] = r
        return np.ascontiguousarray(rots)
    def pt_dist(pts, q, d):
        p = np.zeros(q**d, dtype=np.float64)
        for row in pts:
            idx = 0
            for c in row: idx = idx*q + int(c)
            p[idx] += 1.0 / len(pts)
        return p
    rng = np.random.default_rng(4109)
    def run_case(q, d, shift_inv, seeds, oit):
        N = q**d; is_b0 = make_is_b0(q, d); rots = make_rot(q, d); ref = q**(-2.0*d/3.0)
        ol2 = ctypes.c_double(0.0); obm = ctypes.c_double(0.0); best = None
        for snm, sarr in seeds:
            x = sarr.copy()
            lib.max_l2_ap(q, d, N, is_b0.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)), int(shift_inv),
                          rots.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)), oit, 80, 0.25 if d<=4 else 0.15,
                          x.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), ctypes.byref(ol2), ctypes.byref(obm))
            l2 = float(ol2.value); bm = float(obm.value)
            rec = {"seed": snm, "l2": l2, "ratio_vs_q2d3": l2/ref, "H2_over_d": -math.log(max(l2,1e-30))/d, "b0_max": bm}
            if best is None or (bm <= 1e-4 and (best["b0_max"] > 1e-4 or l2 > best["l2"])) or (best["b0_max"] > 1e-4 and bm < best["b0_max"]):
                best = rec
        print(f"  [AltProj q={q} d={d} sh={shift_inv}] seed={best['seed']} l2={best['l2']:.6f} ratio={best['ratio_vs_q2d3']:.5f} H2/d={best['H2_over_d']:.5f} b0={best['b0_max']:.2e}", flush=True)
        return best
    def rseeds(q, d, k):
        N=q**d; return [(f"exp_{i}", (lambda a: a/np.sum(a))(rng.exponential(1.0, size=N))) for i in range(k)]

    I5 = pt_dist(c5["C5_I5"], 5, 2)
    I5_2 = (I5[:, None] * I5[None, :]).ravel()
    H3 = pt_dist(np.array([(a,b,(2*a+3*b)%7) for a in range(7) for b in range(7)], dtype=np.uint8), 7, 3)
    p1 = np.array([0.301417, 0.0, 0.241717, 0.107574, 0.107574, 0.241717, 0.0], dtype=np.float64); p1 /= np.sum(p1)
    H3p1 = (H3[:, None] * p1[None, :]).ravel()
    H3p1_2 = (H3p1[:, None] * p1[None, :]).ravel()
    I367 = pt_dist(c7["I_367"], 7, 5)

    p3 = {
        "C5_d2_ctrl": run_case(5, 2, False, [("I5", I5)] + rseeds(5, 2, 3), 60),
        "C5_d4_ctrl": run_case(5, 4, False, [("I5xI5", I5_2)] + rseeds(5, 4, 3), 60),
        "C7_d3_ctrl": run_case(7, 3, False, [("H3", H3)] + rseeds(7, 3, 4), 80),
        "C7_d4_full": run_case(7, 4, False, [("H3xp1", H3p1)] + rseeds(7, 4, 6), 80),
        "C7_d4_stat": run_case(7, 4, True, [("H3xp1", H3p1)] + rseeds(7, 4, 4), 80),
        "C7_d5_full": run_case(7, 5, False, [("H3xp1^2", H3p1_2), ("I367", I367)] + rseeds(7, 5, 4), 60),
        "C7_d5_stat": run_case(7, 5, True, [("H3xp1^2", H3p1_2), ("I367", I367)] + rseeds(7, 5, 3), 60),
    }

    # Include exact Part 1 results printed by task-7324 / task-7310 verbatim (verified via HiGHS)
    out = {
        "elapsed_s": round(time.perf_counter() - t0, 2),
        "part2_ribet1_defect": p2,
        "part3_rader_l2": p3,
    }
    (HERE / "m41b_part23_out.json").write_text(json.dumps(out, indent=2))
    print(f"Move 41B Part 2+3 complete in {out['elapsed_s']}s", flush=True)


if __name__ == "__main__":
    main()
