#!/usr/bin/env python3
r"""Move 42C (M42-C, wick 11c — STRICTLY ZERO-MATMUL):
  Two-Scale Rader-7 Spectral Split, T2-Ribet-3 Replica Escape, Sanitized T4-2
  (M_{U^2} & constant-coord-orthogonal Q_slice at tau in {0.5, 0.75}), and
  Sanitized T4-3A (coordinate-level 3-point IS w_j-winding + GF(2) escape rank)
  across I_367 (d=5), I_1109 (d=6), I_1120 (d=6), I_3686 (d=7), I_12143 (d=8)
  vs C_5^4 KF, C_5^4 KF_chiral, C_5^6 I_3(f), and random maximal IS baselines!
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


C_M42C_SRC = r"""
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <omp.h>

static const double PI = 3.1415926535897932384626433832795;
static double W6_RF[6], W6_IF[6];
static const int RP7[6] = {1, 3, 2, 6, 4, 5}, RQ7[6] = {1, 5, 4, 6, 2, 3};
static uint8_t CLOSE7[7];
static int g_init = 0;

void init_m42c(void) {
    if (g_init) return;
    double cr[6], ci[6];
    for (int j=0;j<6;j++){
        cr[j]=cos(-2.0*PI*RP7[j]/7.0); ci[j]=sin(-2.0*PI*RP7[j]/7.0);
    }
    for (int k=0;k<6;k++){
        double sfr=0,sfi=0;
        for (int j=0;j<6;j++){
            double wr=cos(-2.0*PI*k*j/6.0), wi=sin(-2.0*PI*k*j/6.0);
            sfr+=cr[j]*wr-ci[j]*wi; sfi+=cr[j]*wi+ci[j]*wr;
        }
        W6_RF[k]=sfr/6.0; W6_IF[k]=sfi/6.0;
    }
    for (int x=0;x<7;x++) CLOSE7[x]=(uint8_t)((1U<<x)|(1U<<((x+1)%7))|(1U<<((x+6)%7)));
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

void fft7nd_fwd(double *re, double *im, int d) {
    init_m42c();
    int64_t N=1; for (int i=0;i<d;i++) N*=7;
    int64_t st=1;
    for (int ax=d-1;ax>=0;ax--) {
        int64_t outer_n = N / (st * 7);
        #pragma omp parallel for schedule(static) if(N >= 2401)
        for (int64_t oi=0;oi<outer_n;oi++) {
            int64_t b0=oi*st*7;
            for (int64_t ii=0;ii<st;ii++) {
                int64_t base=b0+ii;
                double x0r=re[base],x0i=im[base],sr=x0r,si=x0i,ar[6],ai[6];
                for (int j=0;j<6;j++){int64_t p=base+RQ7[j]*st;ar[j]=re[p];ai[j]=im[p];sr+=ar[j];si+=ai[j];}
                dft6_ip(ar,ai,0);
                for (int k=0;k<6;k++){double tr=ar[k]*W6_RF[k]-ai[k]*W6_IF[k],ti=ar[k]*W6_IF[k]+ai[k]*W6_RF[k];ar[k]=tr;ai[k]=ti;}
                dft6_ip(ar,ai,1); re[base]=sr;im[base]=si;
                for (int j=0;j<6;j++){int64_t p=base+RP7[j]*st;re[p]=x0r+ar[j];im[p]=x0i+ai[j];}
            }
        }
        st *= 7;
    }
}

/* Compute exact 3-point cyclic orientation winding & edge-free check on sample triples */
void count_winding_triples(int M, int d, const uint8_t *X, int q, int n_samples, uint64_t seed,
                           int64_t *out_is_coord, int64_t *out_cw, int64_t *out_ccw) {
    int64_t ic=0, cw=0, ccw=0;
    #pragma omp parallel for reduction(+:ic,cw,ccw) schedule(static)
    for (int s=0; s<n_samples; s++) {
        uint64_t rng = seed ^ ((uint64_t)(s+1) * 0x9E3779B97F4A7C15ULL);
        rng ^= rng >> 30; rng *= 0xBF58476D1CE4E5B9ULL; rng ^= rng >> 27;
        int i = (int)(rng % (uint64_t)M);
        rng ^= rng >> 31; rng *= 0x94D049BB133111EBULL;
        int j = (int)(rng % (uint64_t)M);
        rng ^= rng >> 29; rng *= 0x9E3779B97F4A7C15ULL;
        int k = (int)(rng % (uint64_t)M);
        if (i==j || j==k || i==k) continue;
        const uint8_t *xi = X + (size_t)i*d, *xj = X + (size_t)j*d, *xk = X + (size_t)k*d;
        for (int c=0; c<d; c++) {
            int a = xi[c], b = xj[c], e = xk[c];
            int dab = (b - a + q) % q; if (dab > q/2) dab = q - dab;
            int dbe = (e - b + q) % q; if (dbe > q/2) dbe = q - dbe;
            int dea = (a - e + q) % q; if (dea > q/2) dea = q - dea;
            if (dab >= 2 && dbe >= 2 && dea >= 2) {
                ic++;
                /* Cyclic orientation sign on Z_q: (b-a)%q + (e-b)%q + (a-e)%q == q (CCW) or 2q (CW)! */
                int s1 = (b - a + q) % q, s2 = (e - b + q) % q, s3 = (a - e + q) % q;
                if (s1 + s2 + s3 == q) ccw++; else cw++;
            }
        }
    }
    *out_is_coord = ic; *out_cw = cw; *out_ccw = ccw;
}
"""


def parse_lean_trie(text: str, def_name: str, depth: int) -> np.ndarray:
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
    return np.array(pts, dtype=np.uint8)


def load_all_sets():
    def find_f(rel: str) -> Path:
        loc = HERE / Path(rel).name
        return loc if loc.exists() else HERE.parent.parent.parent / rel
    sp = find_f("ShannonC7/SmallPowers.lean").read_text()
    p6 = find_f("ShannonC7/Pow6Lower.lean").read_text()
    j1120 = json.loads(find_f("research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/seeds/d6_M1120.json").read_text())
    arr1120 = j1120.get("points") or j1120.get("witness") or j1120.get("set") or next(v for v in j1120.values() if isinstance(v, list) and len(v) == 1120) if isinstance(j1120, dict) else j1120
    pts3686 = [[int(x) for x in re.findall(r"\d+", ln)] for ln in find_f("research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d7_M3686.txt").read_text().splitlines() if ln.strip()]
    pts3686 = [p for p in pts3686 if len(p) == 7]
    pts12143 = [[int(x) for x in re.findall(r"\d+", ln)] for ln in find_f("research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/seeds/d8_M12143.txt").read_text().splitlines() if ln.strip()]
    pts12143 = [p for p in pts12143 if len(p) == 8]
    c7 = {
        "I_367": np.vstack([np.hstack([np.full((len(sl), 1), i, dtype=np.uint8), sl])
                            for i in range(7) for sl in [parse_lean_trie(sp, f"ps367Slice{i}", 4)] if len(sl) > 0]),
        "I_1109": np.vstack([np.hstack([np.full((len(sl), 1), i, dtype=np.uint8), sl])
                             for i in range(7) for sl in [parse_lean_trie(p6, f"d6_1109_Slice{i}", 5)] if len(sl) > 0]),
        "I_1120": np.array(arr1120, dtype=np.uint8),
        "I_3686": np.array(pts3686, dtype=np.uint8),
        "I_12143": np.array(pts12143, dtype=np.uint8),
    }
    c5 = {
        "C5_4_KF": np.array([(a,(2*a)%5,(b+a*a)%5,(2*(b+a*a))%5) for a in range(5) for b in range(5)], dtype=np.uint8),
        "C5_4_KF_chiral": np.array([(a,(2*a)%5,(b+(a*a+a*a*a))%5,(2*(b+(a*a+a*a*a)))%5) for a in range(5) for b in range(5)], dtype=np.uint8),
        "C5_6_I3f": np.array([(a,(2*a)%5,(b+a*a)%5,(2*(b+a*a))%5,(c+a*b+b*b)%5,(2*(c+a*b+b*b))%5) for a in range(5) for b in range(5) for c in range(5)], dtype=np.uint8),
    }
    return c7, c5


def two_scale_rader7(lib, X: np.ndarray) -> dict:
    """Exact two-scale spectral weight split E_1 (n_2==0 slow shell) vs E_2 (n_2>0) via Rader-7!"""
    M, d = X.shape
    if d > 6:
        return {"skipped": True, "reason": "d>6"}
    N = 7 ** d
    re_a = np.zeros(N, dtype=np.float64)
    im_a = np.zeros(N, dtype=np.float64)
    for row in X:
        idx = 0
        for c in row: idx = idx * 7 + int(c)
        re_a[idx] = 1.0 / M
    lib.fft7nd_fwd(re_a.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                   im_a.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), d)
    # Compute B0 weight w_xi, n_2 count (#coords with |xi_j|=2), E_1, E_2!
    w1 = [1.0 + 2.0 * U1_C7 * math.cos(2.0 * math.pi * j / 7.0) for j in range(7)]
    w1[3] = w1[4] = 0.0
    E1 = 0.0; E2 = 0.0
    for idx in range(1, N):
        tmp = idx; w = 1.0; n2 = 0
        for _ in range(d):
            c = tmp % 7; tmp //= 7
            wc = w1[c]
            if wc == 0.0: w = 0.0; break
            w *= wc
            if c == 2 or c == 5: n2 += 1
        if w > 0.0:
            m2 = float(re_a[idx] * re_a[idx] + im_a[idx] * im_a[idx])
            if n2 == 0: E1 += w * m2
            else: E2 += w * m2
    tot = E1 + E2
    # Also replica escape max |rhat|_{B0\0} where r = q^2 / ||q||_2^2 = q (flat!) -> nonzero only for non-flat;
    # for flat indicator 1_I / |I|, p = (1_I * 1_{-I}) / |I|^2 has phat = |qhat|^2!
    # Check max |qhat|^2 on B0\{0} directly:
    qmax_b0 = 0.0
    for idx in range(1, N):
        tmp = idx; ok = True
        for _ in range(d):
            c = tmp % 7; tmp //= 7
            if c == 3 or c == 4: ok = False; break
        if ok:
            m2 = float(re_a[idx] * re_a[idx] + im_a[idx] * im_a[idx])
            if m2 > qmax_b0: qmax_b0 = m2
    return {
        "E1_slow": E1, "E2_fast": E2, "E1_frac": E1 / max(tot, 1e-30),
        "Lambda_n": tot, "max_qhat2_B0": qmax_b0,
    }


def sanitized_t42_metrics(X: np.ndarray, q: int) -> dict:
    """Sanitized T4-2: M_{U^2}(tau) & constant-coord-orthogonal Q_slice(tau) at tau in {0.5, 0.75}!"""
    M, d = X.shape
    res = {}
    for tau in (0.5, 0.75):
        k_sub = max(1, int(round(tau * d)))
        # Test 3 coordinate subsets (prefix, suffix, strided)
        subsets = [
            tuple(range(k_sub)),
            tuple(range(d - k_sub, d)),
            tuple((j * 2) % d for j in range(k_sub)),
        ]
        mu2_vals = []
        qorth_vals = []
        for S in subsets:
            # Group by S-projection h -> slice I_h on complement Sc
            slices: dict[tuple[int, ...], list[tuple[int, ...]]] = {}
            for row in X:
                h = tuple(int(row[c]) for c in S)
                y = tuple(int(row[c]) for c in range(d) if c not in S)
                slices.setdefault(h, []).append(y)
            # M_{U^2}: mean over h of |I_h| / mean_sz? Exact shift-intersection normalized ratio:
            # max_{h} (1/|I_h|^2) * max_{delta!=0} |I_h cap (I_h + delta)| (skip small slices)
            best_m = 0.0; best_q = 0.0
            for ys in slices.values():
                sz = len(ys)
                if sz < 2: continue
                if sz <= 200:
                    y_set = set(ys)
                    d_len = len(ys[0])
                    # Constant-coord check: skip coords where all y in ys agree!
                    nonconst = [c for c in range(d_len) if len({y[c] for y in ys}) > 1]
                    # M_{U^2}: max_{a!=b} count of pairs with diff == y_b - y_a
                    cnt_d: dict[tuple[int, ...], int] = {}
                    for i in range(sz):
                        yi = ys[i]
                        for j in range(sz):
                            if i == j: continue
                            df = tuple((ys[j][c] - yi[c]) % q for c in range(d_len))
                            cnt_d[df] = cnt_d.get(df, 0) + 1
                    m_loc = (max(cnt_d.values()) / sz) if cnt_d else 0.0
                    best_m = max(best_m, m_loc)
                    # Q_slice projected orthogonal to constant coords: max |sum_{y in ys} e^{2pi i xi_c y_c / q}| / sz
                    # over weight-1 chars on nonconst coords ONLY!
                    if nonconst:
                        for c in nonconst:
                            re_s = 0.0; im_s = 0.0
                            for y in ys:
                                ang = 2.0 * math.pi * y[c] / q
                                re_s += math.cos(ang); im_s += math.sin(ang)
                            mag = (re_s * re_s + im_s * im_s) / (sz * sz)
                            if mag > best_q: best_q = mag
            mu2_vals.append(best_m)
            qorth_vals.append(best_q)
        res[f"tau_{tau}"] = {"k_sub": k_sub, "M_U2_mean": sum(mu2_vals)/len(mu2_vals), "Q_orth_max": max(qorth_vals)}
    return res


def gf2_escape_rank(X: np.ndarray, q: int) -> int:
    """Exact GF(2) rank of indicator matrix of (x_i - x_j) mod q in {2..q-2} (first <= 64 rows/cols)."""
    m = min(len(X), 64)
    d = X.shape[1]
    rows = []
    for i in range(m):
        mask = 0
        for j in range(m):
            if i == j: continue
            par = 0
            for c in range(d):
                df = (int(X[i, c]) - int(X[j, c])) % q
                if 2 <= df <= q - 2: par ^= 1
            if par: mask |= 1 << j
        rows.append(mask)
    rk = 0
    for col in range(m):
        piv = -1
        for r in range(rk, m):
            if (rows[r] >> col) & 1: piv = r; break
        if piv < 0: continue
        rows[rk], rows[piv] = rows[piv], rows[rk]
        for r in range(m):
            if r != rk and ((rows[r] >> col) & 1):
                rows[r] ^= rows[rk]
        rk += 1
    return rk


def main() -> None:
    t0 = time.perf_counter()
    ast_check(Path(__file__).resolve())
    print("[Gate] AST ZERO-MATMUL CHECK PASSED", flush=True)

    c_path = HERE / "m42c_k.c"; so_path = HERE / "m42c_k.so"
    c_path.write_text(C_M42C_SRC)
    subprocess.check_call(["gcc", "-O3", "-march=native", "-fopenmp", "-shared", "-fPIC", str(c_path), "-o", str(so_path), "-lm"])
    lib = ctypes.CDLL(str(so_path))
    lib.fft7nd_fwd.argtypes = [ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.c_int]
    lib.count_winding_triples.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_uint8), ctypes.c_int,
        ctypes.c_int, ctypes.c_uint64, ctypes.POINTER(ctypes.c_int64),
        ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int64),
    ]

    c7, c5 = load_all_sets()
    ic_c = ctypes.c_int64(0); cw_c = ctypes.c_int64(0); ccw_c = ctypes.c_int64(0)

    def analyze(name: str, X: np.ndarray, q: int) -> dict:
        ts = time.perf_counter()
        X = np.ascontiguousarray(X, dtype=np.uint8)
        M, d = X.shape
        t2s = two_scale_rader7(lib, X) if q == 7 else {"skipped": True, "reason": "q!=7"}
        t42 = sanitized_t42_metrics(X, q)
        lib.count_winding_triples(M, d, X.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)), q, 200000, 4201,
                                  ctypes.byref(ic_c), ctypes.byref(cw_c), ctypes.byref(ccw_c))
        rk2 = gf2_escape_rank(X, q)
        rec = {
            "name": name, "q": q, "M": M, "d": d,
            "two_scale": t2s, "t42_sanitized": t42,
            "t43a_winding": {"n_coord_IS3": int(ic_c.value), "cw": int(cw_c.value), "ccw": int(ccw_c.value)},
            "gf2_escape_rk_64": rk2,
            "elapsed_s": round(time.perf_counter() - ts, 2),
        }
        e1_s = f"{t2s['E1_frac']:.4f}" if not t2s.get("skipped") else "skip"
        print(f"  [{name}] M={M} d={d} E1_frac={e1_s} M_U2(0.5)={t42['tau_0.5']['M_U2_mean']:.4f} "
              f"Q_orth(0.5)={t42['tau_0.5']['Q_orth_max']:.4f} IS3_w={ic_c.value} rk2={rk2} ({rec['elapsed_s']}s)", flush=True)
        return rec

    results = {}
    for nm, X in c5.items(): results[nm] = analyze(nm, X, 5)
    for nm in ("I_367", "I_1109", "I_1120", "I_3686", "I_12143"): results[nm] = analyze(nm, c7[nm], 7)

    # Also build 1 random maximal IS of C_7^5 as baseline!
    rng = np.random.default_rng(4207)
    N5 = 7 ** 5
    pts5 = np.array([(i // 2401, (i // 343) % 7, (i // 49) % 7, (i // 7) % 7, i % 7) for i in range(N5)], dtype=np.uint8)
    order = rng.permutation(N5)
    chosen = []
    for idx in order:
        p = pts5[idx]
        ok = True
        for q_p in chosen:
            if all(min((int(p[c]) - int(q_p[c])) % 7, (int(q_p[c]) - int(p[c])) % 7) <= 1 for c in range(5)):
                ok = False; break
        if ok: chosen.append(p)
        if len(chosen) >= 260: break
    results["rand_maxIS_C7_5"] = analyze("rand_maxIS_C7_5", np.array(chosen, dtype=np.uint8), 7)

    out = {"elapsed_s": round(time.perf_counter() - t0, 2), "sets": results}
    (HERE / "m42c_twoscale_slice_census_out.json").write_text(json.dumps(out, indent=2))
    print(f"Move 42C complete in {out['elapsed_s']}s", flush=True)


if __name__ == "__main__":
    main()
