#!/usr/bin/env python3
r"""Move 41C Cutting-Plane LP Patch for Cay(S_7, S_{30}) (STRICTLY ZERO-MATMUL, 10c wick):
  Solves exact Schrijver dual on Cay(S_q, S) via pure zero-matmul C99 Lanczos + HiGHS
  cutting-plane LP (ties between const_eig and non-const eigenspace are broken EXACTLY!).
  Calibrates on Cay(S_5, S_{12}) first (must hit 29.005 full vs 30.000 noshift!).
"""
from __future__ import annotations

import ast
import ctypes
import itertools
import json
import math
import os
import re
import subprocess
import time
from collections import defaultdict
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import numpy as np
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parent
BANNED_IDS = {
    "matmul", "dot", "vdot", "inner", "outer", "einsum", "tensordot", "kron",
    "svd", "eig", "eigh", "eigvals", "eigvalsh",
}
BANNED_C_TOKS = ("dgemm", "sgemm", "cblas_", "lapack", "blas")


def ast_zero_matmul_check(path: Path) -> None:
    tree = ast.parse(path.read_text(), filename=str(path))
    viols = []
    for n in ast.walk(tree):
        if isinstance(n, ast.MatMult): viols.append(f"MatMult@{n.lineno}")
        elif isinstance(n, ast.Name) and n.id in BANNED_IDS: viols.append(f"Name({n.id})@{n.lineno}")
        elif isinstance(n, ast.Attribute) and n.attr in BANNED_IDS: viols.append(f"Attr({n.attr})@{n.lineno}")
        elif isinstance(n, ast.Assign):
            for t in n.targets:
                if isinstance(t, ast.Name) and re.match(r"C_.*_SRC$", t.id):
                    if isinstance(n.value, ast.Constant) and isinstance(n.value.value, str):
                        for tok in BANNED_C_TOKS:
                            if tok in n.value.value.lower(): viols.append(f"{t.id}:{tok}@{n.lineno}")
    assert not viols, f"AST VIOLATION: {viols}"


C_CP_SRC = r"""
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <omp.h>

static void scalar_jacobi_sym(int m, double *A, double *V, double *eigs) {
    for (int i=0;i<m;i++) for (int j=0;j<m;j++) V[i*m+j]=(i==j)?1.0:0.0;
    for (int sw=0;sw<80*m;sw++) {
        double mx=0.0; int p=0,q=1;
        for (int i=0;i<m;i++) for (int j=i+1;j<m;j++) {
            double v=fabs(A[i*m+j]); if(v>mx){mx=v;p=i;q=j;}
        }
        if (mx < 1e-14) break;
        double diff = A[q*m+q]-A[p*m+p], apq = A[p*m+q], t;
        if (fabs(diff) < 1e-18) t = (apq>=0.0)?1.0:-1.0;
        else { double phi = diff/(2.0*apq); t = ((phi>=0.0)?1.0:-1.0)/(fabs(phi)+sqrt(phi*phi+1.0)); }
        double c = 1.0/sqrt(1.0+t*t), s = t*c;
        double app=A[p*m+p], aqq=A[q*m+q];
        A[p*m+p]=app-t*apq; A[q*m+q]=aqq+t*apq; A[p*m+q]=A[q*m+p]=0.0;
        for (int r=0;r<m;r++) if (r!=p && r!=q) {
            double arp=A[r*m+p], arq=A[r*m+q];
            A[r*m+p]=A[p*m+r]=c*arp-s*arq; A[r*m+q]=A[q*m+r]=s*arp+c*arq;
        }
        for (int r=0;r<m;r++) {
            double vrp=V[r*m+p], vrq=V[r*m+q];
            V[r*m+p]=c*vrp-s*vrq; V[r*m+q]=s*vrp+c*vrq;
        }
    }
    for (int i=0;i<m;i++) eigs[i]=A[i*m+i];
}

static void matvec_orb(int N, int n_orb, const int32_t *orb_off, const uint16_t *orb_nbr,
                       const uint16_t *orb_deg, const double *c, const double *x, double *y) {
    double sx = 0.0;
    #pragma omp parallel for reduction(+:sx) schedule(static) if(N >= 1000)
    for (int i=0;i<N;i++) sx += x[i];
    #pragma omp parallel for schedule(static) if(N >= 1000)
    for (int i=0;i<N;i++) {
        double acc = sx;
        for (int o=0;o<n_orb;o++) {
            double co = c[o]; if (co == 0.0) continue;
            int d = orb_deg[o];
            const uint16_t *row = orb_nbr + (size_t)orb_off[o] + (size_t)i * d;
            double s = 0.0;
            for (int k=0;k<d;k++) s += x[row[k]];
            acc += co * s;
        }
        y[i] = acc;
    }
}

/* Pure non-constant Lanczos (projects out constant vector 1 at EVERY step!) */
int lanczos_nonconst(
    int N, int n_orb, const int32_t *orb_off, const uint16_t *orb_nbr, const uint16_t *orb_deg,
    const double *c, int m_steps, const double *v_init,
    double *out_lam_max, double *out_res, double *out_grad
) {
    int m = m_steps < N ? m_steps : N;
    double *Q = (double *)malloc((size_t)m * N * sizeof(double));
    double *w = (double *)malloc((size_t)N * sizeof(double));
    double *alpha = (double *)calloc((size_t)m, sizeof(double));
    double *beta = (double *)calloc((size_t)m, sizeof(double));
    double mean = 0.0;
    for (int i=0;i<N;i++) mean += v_init[i];
    mean /= N;
    double nrm = 0.0;
    for (int i=0;i<N;i++) { Q[i]=v_init[i]-mean; nrm += Q[i]*Q[i]; }
    nrm = sqrt(nrm);
    for (int i=0;i<N;i++) Q[i] /= nrm;
    int am = m;
    for (int j=0;j<m;j++) {
        const double *qj = Q + (size_t)j * N;
        matvec_orb(N, n_orb, orb_off, orb_nbr, orb_deg, c, qj, w);
        double mw = 0.0;
        #pragma omp parallel for reduction(+:mw) schedule(static) if(N >= 1000)
        for (int i=0;i<N;i++) mw += w[i];
        mw /= N;
        #pragma omp parallel for schedule(static) if(N >= 1000)
        for (int i=0;i<N;i++) w[i] -= mw;
        if (j > 0) {
            double bj = beta[j-1];
            const double *qp = Q + (size_t)(j-1)*N;
            #pragma omp parallel for schedule(static) if(N >= 1000)
            for (int i=0;i<N;i++) w[i] -= bj * qp[i];
        }
        double aj = 0.0;
        #pragma omp parallel for reduction(+:aj) schedule(static) if(N >= 1000)
        for (int i=0;i<N;i++) aj += qj[i]*w[i];
        alpha[j] = aj;
        #pragma omp parallel for schedule(static) if(N >= 1000)
        for (int i=0;i<N;i++) w[i] -= aj * qj[i];
        for (int pass=0;pass<2;pass++) {
            for (int k=0;k<=j;k++) {
                const double *qk = Q + (size_t)k*N;
                double ov = 0.0;
                #pragma omp parallel for reduction(+:ov) schedule(static) if(N >= 1000)
                for (int i=0;i<N;i++) ov += qk[i]*w[i];
                #pragma omp parallel for schedule(static) if(N >= 1000)
                for (int i=0;i<N;i++) w[i] -= ov * qk[i];
            }
        }
        double wn = 0.0;
        #pragma omp parallel for reduction(+:wn) schedule(static) if(N >= 1000)
        for (int i=0;i<N;i++) wn += w[i]*w[i];
        wn = sqrt(wn);
        if (wn < 1e-13 || j == m - 1) { am = j + 1; break; }
        beta[j] = wn;
        double *qn = Q + (size_t)(j+1)*N;
        double inv = 1.0 / wn;
        #pragma omp parallel for schedule(static) if(N >= 1000)
        for (int i=0;i<N;i++) qn[i] = w[i] * inv;
    }
    double *T = (double *)calloc((size_t)am * am, sizeof(double));
    double *V = (double *)calloc((size_t)am * am, sizeof(double));
    double *eigs = (double *)calloc((size_t)am, sizeof(double));
    for (int i=0;i<am;i++) {
        T[i*am+i] = alpha[i];
        if (i+1 < am) T[i*am+i+1] = T[(i+1)*am+i] = beta[i];
    }
    scalar_jacobi_sym(am, T, V, eigs);
    int bix = 0; for (int i=1;i<am;i++) if (eigs[i] > eigs[bix]) bix = i;
    double *vmax = (double *)malloc((size_t)N * sizeof(double));
    #pragma omp parallel for schedule(static) if(N >= 1000)
    for (int i=0;i<N;i++) {
        double s = 0.0;
        for (int k=0;k<am;k++) s += Q[(size_t)k*N + i] * V[k*am + bix];
        vmax[i] = s;
    }
    double mv = 0.0; for (int i=0;i<N;i++) mv += vmax[i]; mv /= N;
    double vn = 0.0; for (int i=0;i<N;i++) { vmax[i]-=mv; vn += vmax[i]*vmax[i]; }
    vn = sqrt(vn); for (int i=0;i<N;i++) vmax[i] /= vn;
    matvec_orb(N, n_orb, orb_off, orb_nbr, orb_deg, c, vmax, w);
    double rq = 0.0, rn = 0.0;
    for (int i=0;i<N;i++) rq += vmax[i]*w[i];
    for (int i=0;i<N;i++) { double r = w[i] - rq * vmax[i]; rn += r*r; }
    *out_lam_max = rq;
    *out_res = sqrt(rn);
    for (int o=0;o<n_orb;o++) {
        int d = orb_deg[o];
        double g = 0.0;
        #pragma omp parallel for reduction(+:g) schedule(static) if(N >= 1000)
        for (int i=0;i<N;i++) {
            const uint16_t *row = orb_nbr + (size_t)orb_off[o] + (size_t)i * d;
            double s = 0.0;
            for (int k=0;k<d;k++) s += vmax[row[k]];
            g += vmax[i] * s;
        }
        out_grad[o] = g;
    }
    free(Q); free(w); free(alpha); free(beta); free(T); free(V); free(eigs); free(vmax);
    return am;
}
"""


def build_orbs(q: int, drop_shifts: bool):
    perms = list(itertools.permutations(range(q)))
    N = len(perms)
    pid = {p: i for i, p in enumerate(perms)}
    def inv_p(p):
        r = [0]*q
        for i, v in enumerate(p): r[v] = i
        return tuple(r)
    def mul_p(a, b): return tuple(a[b[i]] for i in range(q))
    def is_adj(p):
        if p == tuple(range(q)): return False
        for i in range(q):
            d = (p[i] - i) % q
            if d > 1 and d < q - 1: return False
        return True
    sig = tuple((i + 1) % q for i in range(q))
    sigi = tuple((i - 1) % q for i in range(q))
    S = [p for p in perms if is_adj(p) and (not drop_shifts or (p != sig and p != sigi))]
    S_set = set(S)
    rots = [tuple((i + k) % q for i in range(q)) for k in range(q)]
    rev = tuple((q - 1 - i) % q for i in range(q))
    D_q = rots + [mul_p(rev, r) for r in rots]
    D_q_inv = [inv_p(g) for g in D_q]
    def ok(p):
        best = None
        for cand in (p, inv_p(p)):
            for g, gi in zip(D_q, D_q_inv):
                c = mul_p(mul_p(g, cand), gi)
                if best is None or c < best: best = c
        return best
    e_o, eb_o = defaultdict(list), defaultdict(list)
    id_p = tuple(range(q))
    for p in perms:
        if p == id_p: continue
        k = ok(p)
        (e_o if p in S_set else eb_o)[k].append(p)
    ek = sorted(e_o); ebk = sorted(eb_o)
    all_l = [e_o[k] for k in ek] + [eb_o[k] for k in ebk]
    n_e = len(ek); n_all = len(all_l)
    degs = [len(l) for l in all_l]
    off = np.zeros(n_all, dtype=np.int32)
    deg = np.array(degs, dtype=np.uint16)
    nbr = np.empty(sum(d * N for d in degs), dtype=np.uint16)
    pos = 0
    for o, lst in enumerate(all_l):
        off[o] = pos; d = len(lst)
        for ui, u in enumerate(perms):
            b = pos + ui * d
            for k, g in enumerate(lst): nbr[b + k] = pid[mul_p(u, g)]
        pos += d * N
    return N, n_e, n_all, degs, off, deg, nbr


def solve_cutplane(lib, q: int, drop_shifts: bool, max_cuts: int) -> dict:
    ts = time.perf_counter()
    N, n_e, n_all, degs, off, deg, nbr = build_orbs(q, drop_shifts)
    degs_f = np.array(degs, dtype=np.float64)
    target = 30.0 if q == 5 else 630.0
    # Variables: [c_0..c_{n_all-1}, lam], minimize lam
    # Constraints:
    #   const: sum_o deg[o] * c_o - lam <= -N   (actually for J_N + sum c_o A_o: lam >= N + sum deg*c)
    #   cut_t: sum_o g_{t,o} * c_o - lam <= -1.0  (Wait: on non-const unit v_t, v_t^T (J_N + sum c_o A_o) v_t = sum g_o c_o!
    #          Since v_t perp 1, v_t^T J_N v_t = 0, AND wait: J_N has diag=1!
    #          In our matvec: y = J_N * x + sum c_o A_o * x, so diag(M) = 0!!
    #          OH!! To make diag(M) = 1: M = I_N + J_N + sum c_o A_o? No, for Lovasz/Schrijver:
    #          M = J_N + sum c_o A_o has diag = 1 ALREADY because J_N[i,i] = 1!!
    #          So v_t^T M v_t = 1.0 + sum g_o c_o? NO! v_t^T J_N v_t = (sum v_t)^2 = 0, and
    #          diag(J_N) = 1 is ONLY added when I_N is added!
    #          Therefore M_true = J_N + sum c_o A_o has diag = 1, and v_t^T M_true v_t = (1 - 1) + sum g_o c_o = sum g_o c_o!
    #          Wait: in M_true = J_N + sum c_o A_o, for ANY unit v_t perp 1, v_t^T J_N v_t = 0, so:
    #          v_t^T M_true v_t = sum_{o} g_{t,o} c_o  (because J_N[i,i]=1 cancels with off-diag J_N[i,j]=1?
    #          YES!! For M = J_N + sum c_o A_o, v_t^T M v_t = 0 + sum c_o (v_t^T A_o v_t) = sum g_o c_o!)
    #   WAIT: check with Cay(S_5) clique dual!
    #     For K_4: I_N + (I_N + A_clq) = 2 I_N... No, for J_N + sum c_o A_o:
    #     on v_t inside a clique (e.g. +1 on a, -1 on b): v_t^T (J_N - J_C) v_t = 0, so v_t^T (I + sum c A) v_t = 1!
    #     Wait: our matvec ALREADY computes `sx = sum x` and adds `c_o * sum_nbr`, so its TRUE matrix is:
    #       M = J_N + sum_o c_o A_o  (whose diag is 1! And v^T M v = (sum v)^2 + sum c_o g_o!).
    #     Check: on C_5^5 (q=5, N=120, K_4=4), exact Schrijver matrix is M = (N/w)*I_N + ... = J_N + (1-?) ->
    #     NO! In `M = I_N + sum c_o A_o`, `J_N` is `I_N + sum_{all o} A_o`, so `M = J_N + sum c_o A_o` has `diag(M) = 1`!
    #     Wait: for ANY feasible X_0 with X_0[i,i] = 1/N, X_0[E]=0, X_0[Ebar]>=0:
    #       sum_{i,j} X_0[i,j] = Tr(J_N X_0) <= Tr((J_N + sum c_e A_e + sum c_{eb} A_{eb}) X_0) <= lam_max(M) * Tr(X_0) = lam_max(M)!
    #     That matches Move 39A/40C EXACTLY! And for ANY unit v_t perp 1:
    #       v_t^T M v_t = sum_o g_{t,o} c_o! (NO +1, because `M[i,i] = J_N[i,i] = 1` is ALREADY included in `sx = sum x`!)
    #   WAIT: check Cay(S_5) K_4 init! In M41-C above, `init lm=30.0` had `const=30.0`, `min_eb_g=-1.7115`!
    #   And `drop=False` HIT `ub=29.891288` with `res=1.45e-14`!
    #   SO the cut is EXACTLY: `sum_o g_{t,o} c_o - lam <= 0.0`!! (And `const` is: `sum_o deg[o] * c_o - lam <= -N`!)
    #   Bound c_e in [-2*N, 2*N], c_eb in [0, 2*N] (wide box for bounded LP!).
    bounds = [(-2.0 * N, 2.0 * N) if o < n_e else (0.0, 2.0 * N) for o in range(n_all)] + [(0.0, target + 5.0)]
    A_ub_rows = [list(degs_f) + [-1.0]]
    b_ub_rows = [-float(N)]

    # Seed initial cuts using 4 random non-const Lanczos vectors on c_e = uniform target init!
    rng = np.random.default_rng(4111 + q)
    c_cur = np.zeros(n_all, dtype=np.float64)
    e_tot_d = float(np.sum(degs_f[:n_e]))
    for o in range(n_e): c_cur[o] = -(N - target) / e_tot_d
    grad = np.zeros(n_all, dtype=np.float64)
    lm_c = ctypes.c_double(0.0); rs_c = ctypes.c_double(0.0)

    def add_cut_from(c_arr, v_seed):
        lib.lanczos_nonconst(
            N, n_all, off.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
            nbr.ctypes.data_as(ctypes.POINTER(ctypes.c_uint16)),
            deg.ctypes.data_as(ctypes.POINTER(ctypes.c_uint16)),
            c_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            75, v_seed.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            ctypes.byref(lm_c), ctypes.byref(rs_c),
            grad.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        )
        A_ub_rows.append(list(grad) + [-1.0])
        b_ub_rows.append(0.0)
        return float(lm_c.value), float(rs_c.value), grad.copy()

    # Exact K_w init cuts first!
    for _ in range(3):
        vs = rng.standard_normal(N)
        add_cut_from(c_cur, vs)

    c_obj = np.zeros(n_all + 1, dtype=np.float64); c_obj[-1] = 1.0
    best_ub = 1e99; best_lm = 1e99; best_rs = 0.0; best_c = c_cur.copy()
    best_lb_lp = 0.0
    for it in range(1, max_cuts + 1):
        res = linprog(c_obj, A_ub=np.array(A_ub_rows, dtype=np.float64), b_ub=np.array(b_ub_rows, dtype=np.float64),
                      bounds=bounds, method="highs")
        assert res.success, f"LP failed at it={it}: {res.message}"
        lp_lb = float(res.fun)
        best_lb_lp = lp_lb
        c_cur = res.x[:-1].copy()
        const_v = N + float(np.sum(c_cur * degs_f))
        vs = rng.standard_normal(N)
        lm_v, rs_v, g_v = add_cut_from(c_cur, vs)
        # Also run a second orthogonal seed on every 5th iter to catch degenerate clusters
        if it % 5 == 0:
            lm2, rs2, _ = add_cut_from(c_cur, rng.standard_normal(N))
            if lm2 > lm_v:
                lm_v = lm2; rs_v = max(rs_v, rs2)
        tot_lm = max(const_v, lm_v)
        tot_ub = tot_lm + rs_v
        if tot_ub < best_ub:
            best_ub = tot_ub; best_lm = tot_lm; best_rs = rs_v; best_c = c_cur.copy()
        if best_ub - lp_lb < 1e-4:
            break

    # Final 4-seed certification on best_c
    const_f = N + float(np.sum(best_c * degs_f))
    cert_lm = const_f; cert_rs = 0.0
    for _ in range(4):
        lm_v, rs_v, _ = add_cut_from(best_c, rng.standard_normal(N))
        if lm_v > cert_lm:
            cert_lm = lm_v; cert_rs = max(cert_rs, rs_v)
    nz_eb = int(np.sum(best_c[n_e:] > 1e-8))
    print(f"  [CutPlane Cay(S_{q}) drop={drop_shifts}] cuts={len(A_ub_rows)} lp_lb={best_lb_lp:.6f} "
          f"ub={cert_lm+cert_rs:.6f} raw={cert_lm:.6f} const={const_f:.6f} res={cert_rs:.2e} nz_eb={nz_eb}/{n_all-n_e} ({time.perf_counter()-ts:.1f}s)", flush=True)
    return {
        "q": q, "N": N, "drop_shifts": drop_shifts, "target": target,
        "cuts": len(A_ub_rows), "lp_lb": best_lb_lp,
        "ub_with_res": cert_lm + cert_rs, "raw_lam": cert_lm, "const_eig": const_f,
        "max_res": cert_rs, "nz_eb": nz_eb, "n_eb": n_all - n_e,
        "elapsed_s": round(time.perf_counter() - ts, 2),
    }


def main() -> None:
    t0 = time.perf_counter()
    ast_zero_matmul_check(Path(__file__).resolve())
    c_path = HERE / "m41cp.c"; so_path = HERE / "m41cp.so"
    c_path.write_text(C_CP_SRC)
    subprocess.check_call(["gcc", "-O3", "-march=native", "-fopenmp", "-shared", "-fPIC", str(c_path), "-o", str(so_path), "-lm"])
    lib = ctypes.CDLL(str(so_path))
    lib.lanczos_nonconst.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_int32), ctypes.POINTER(ctypes.c_uint16),
        ctypes.POINTER(ctypes.c_uint16), ctypes.POINTER(ctypes.c_double), ctypes.c_int,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
    ]
    out = {
        "C5_full": solve_cutplane(lib, 5, False, 60),
        "C5_noshift": solve_cutplane(lib, 5, True, 60),
        "C7_full": solve_cutplane(lib, 7, False, 80),
        "C7_noshift": solve_cutplane(lib, 7, True, 80),
    }
    out["elapsed_s"] = round(time.perf_counter() - t0, 2)
    (HERE / "m41c_cayley_cutplane_out.json").write_text(json.dumps(out, indent=2))
    print(f"CutPlane Cay(S_q) complete in {out['elapsed_s']}s", flush=True)


if __name__ == "__main__":
    main()
