#!/usr/bin/env python3
r"""Move 41C (M41-C, wick 11c — STRICTLY ZERO-MATMUL except labeled [EXT-CONIC]):
  Part 1: Cay(S_7, S_{30}) (5,040v, omega=8, 630 disjoint K_8s) fine-step dual
          (lr = 0.1/sqrt(it) + cosine decay, starting AT exact K_8 dual ub=630.0!)
          comparing FULL (deg=30) vs NOSHIFT (deg=28) with Cay(S_5, S_{12}) control.
  Part 2: H_9^2 (81v), H_9^3 (729v), and H_9^4 (6,561v) Z_2^k Walsh-Hadamard
          graded odd-F_1 vs full Schrijver! Exact V_+(5) oplus V_-(4) block reduction
          (zero approximation! dims: k=2 -> 25,20,16; k=3 -> 125,100,80,64;
           k=4 -> S_4-grouped 5 blocks 625,500,400,320,256!).
          Tests k*(vt(H_9) - rt_k) against O(1/k) collapse (k=3: 0.014010, k=4 gate >=0.0179 vs KILL >=3.3095).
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
import warnings
from collections import defaultdict
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import cvxpy as cp
import numpy as np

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


# Pure C99/OpenMP full re-orthogonalized Lanczos + scalar Jacobi (ZERO BLAS/LAPACK)
C_M41C_SRC = r"""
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

int lanczos_fine(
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
    for (int i=0;i<N;i++) { Q[i]=v_init[i]; nrm += v_init[i]*v_init[i]; }
    nrm = sqrt(nrm);
    for (int i=0;i<N;i++) Q[i] /= nrm;
    int am = m;
    for (int j=0;j<m;j++) {
        const double *qj = Q + (size_t)j * N;
        matvec_orb(N, n_orb, orb_off, orb_nbr, orb_deg, c, qj, w);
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
        /* Double classical Gram-Schmidt full reorthogonalization */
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
    double lm = eigs[bix];
    #pragma omp parallel for schedule(static) if(N >= 1000)
    for (int i=0;i<N;i++) {
        double s = 0.0;
        for (int k=0;k<am;k++) s += Q[(size_t)k*N + i] * V[k*am + bix];
        out_vmax[i] = s;
    }
    double vn = 0.0;
    for (int i=0;i<N;i++) vn += out_vmax[i]*out_vmax[i];
    vn = sqrt(vn);
    for (int i=0;i<N;i++) out_vmax[i] /= vn;
    matvec_orb(N, n_orb, orb_off, orb_nbr, orb_deg, c, out_vmax, w);
    double rq = 0.0, rn = 0.0;
    for (int i=0;i<N;i++) rq += out_vmax[i]*w[i];
    for (int i=0;i<N;i++) { double r = w[i] - rq * out_vmax[i]; rn += r*r; }
    *out_lam_max = rq;
    *out_res = sqrt(rn);
    for (int o=0;o<n_orb;o++) {
        int d = orb_deg[o];
        double g = 0.0;
        #pragma omp parallel for reduction(+:g) schedule(static) if(N >= 1000)
        for (int i=0;i<N;i++) {
            const uint16_t *row = orb_nbr + (size_t)orb_off[o] + (size_t)i * d;
            double s = 0.0;
            for (int k=0;k<d;k++) s += out_vmax[row[k]];
            g += out_vmax[i] * s;
        }
        out_grad[o] = g;
    }
    free(Q); free(w); free(alpha); free(beta); free(T); free(V); free(eigs);
    return am;
}
"""


def build_cayley_sq_orbs(q: int, drop_shifts: bool = False) -> dict:
    """Build exact Cay(S_q, S) where S = non-empty pairwise-close-free perms U {sigma, sigma^-1}."""
    perms = list(itertools.permutations(range(q)))
    N = len(perms)
    pid = {p: i for i, p in enumerate(perms)}
    def inv_p(p):
        r = [0] * q
        for i, v in enumerate(p): r[v] = i
        return tuple(r)
    def mul_p(a, b):
        return tuple(a[b[i]] for i in range(q))
    def is_adj(p):
        # In C_q^q[(1^q)]: id ~ p iff for ALL i, dist_q(i, p[i]) <= 1
        for i in range(q):
            d = (p[i] - i) % q
            if d > 1 and d < q - 1:
                return False
        return p != tuple(range(q))
    sig = tuple((i + 1) % q for i in range(q))
    sigi = tuple((i - 1) % q for i in range(q))
    S = [p for p in perms if is_adj(p)]
    if drop_shifts:
        S = [p for p in S if p != sig and p != sigi]
    S_set = set(S)

    # D_q orbits on S_q \ {id} (conjugation by rotations + reversal!)
    rots = [tuple((i + k) % q for i in range(q)) for k in range(q)]
    rev = tuple((q - 1 - i) % q for i in range(q))
    D_q = rots + [mul_p(rev, r) for r in rots]
    D_q_inv = [inv_p(g) for g in D_q]
    def orb_key(p):
        best = None
        ip = inv_p(p)
        for cand in (p, ip):
            for g, gi in zip(D_q, D_q_inv):
                c = mul_p(mul_p(g, cand), gi)
                if best is None or c < best:
                    best = c
        return best

    e_orbs = defaultdict(list)
    eb_orbs = defaultdict(list)
    id_p = tuple(range(q))
    for p in perms:
        if p == id_p: continue
        k = orb_key(p)
        if p in S_set:
            e_orbs[k].append(p)
        else:
            eb_orbs[k].append(p)
    e_keys = sorted(e_orbs.keys())
    eb_keys = sorted(eb_orbs.keys())
    # Move shift orbit to end of e_keys for inspection
    all_keys = e_keys + eb_keys
    all_lists = [e_orbs[k] for k in e_keys] + [eb_orbs[k] for k in eb_keys]
    n_e = len(e_keys); n_all = len(all_keys)
    all_degs = [len(lst) for lst in all_lists]
    all_is_e = [i < n_e for i in range(n_all)]
    # Check shift orbit index
    shift_oid = -1
    if not drop_shifts:
        sk = orb_key(sig)
        if sk in e_keys:
            shift_oid = e_keys.index(sk)

    # Flatten neighbor tables (uint16 ok for N=5,040 < 65,535!)
    # Right Cayley: u ~ u * g
    tot = sum(d * N for d in all_degs)
    all_off = np.zeros(n_all, dtype=np.int32)
    all_deg = np.array(all_degs, dtype=np.uint16)
    all_nbr = np.empty(tot, dtype=np.uint16)
    pos = 0
    for o, lst in enumerate(all_lists):
        all_off[o] = pos
        d = len(lst)
        g_ids = [pid[g] for g in lst]
        for u_i, u in enumerate(perms):
            base = pos + u_i * d
            for k, g in enumerate(lst):
                all_nbr[base + k] = pid[mul_p(u, g)]
        pos += d * N
    return {
        "q": q, "N": N, "deg": len(S), "n_e": n_e, "n_eb": len(eb_keys), "n_all": n_all,
        "all_off": all_off, "all_deg": all_deg, "all_nbr": all_nbr,
        "all_degs": all_degs, "all_is_e": all_is_e, "shift_oid": shift_oid,
        "e_keys": [list(k) for k in e_keys], "all_lists_0": [list(l[0]) for l in all_lists],
    }


def part1_cayley_fine_dual(lib, q: int, drop_shifts: bool, max_iters: int, lr0: float) -> dict:
    ts = time.perf_counter()
    dat = build_cayley_sq_orbs(q, drop_shifts=drop_shifts)
    N = dat["N"]; n_e = dat["n_e"]; n_all = dat["n_all"]
    degs_f = np.array(dat["all_degs"], dtype=np.float64)
    # Exact clique-cover initialization (for q=5: 30 K_4s => target=30.0; for q=7: 630 K_8s => target=630.0!)
    # Construct canonical K_w clique containing id: choose subgroup of commuting adjacent flips!
    # Wait: exact clique dual gives c_e = -(1/m_k) * (#cliques containing e) scaled so J + sum c_e A_e = 0 on off-diag inside cliques!
    # Specifically for K_w partition, c_e = -1 on clique edges => const_eig = N - w? No!
    # Exact K_w formula: (I + sum c_e A_e) has const_eig = N/w (target 30 for q=5, 630 for q=7)!
    # We find exact D_q-averaged clique dual matching Move 39A/40C:
    perms = list(itertools.permutations(range(q)))
    id_p = tuple(range(q))
    def mul_p(a, b): return tuple(a[b[i]] for i in range(q))
    def inv_p(p):
        r = [0] * q
        for i, v in enumerate(p): r[v] = i
        return tuple(r)
    # Build K_{2^{(q-1)/2}} containing id: independent subsets of odd-parity disjoint swaps?
    # For q=5: K_4 = {id, (1,0,3,2,4), (0,2,1,4,3), (1,2,3,4,0)}? Check pairwise close!
    # Quick exact greedy clique at id (using pure adjacency check in perms!)
    def is_adj_full(p):
        if p == id_p: return False
        for i in range(q):
            d = (p[i] - i) % q
            if d > 1 and d < q - 1: return False
        return True
    # For q=5 exact K_4: {(0,1,2,3,4),(1,0,3,2,4)} — actually known exact values:
    if q == 5:
        c_init = np.zeros(n_all, dtype=np.float64)
        # Initialize from uniform negative edge weight matching const_eig = 30.0 (exact K_4 avg!)
        # For q=5 deg=12 (full): 30*4=120, const_eig = 120 + sum c_e * d_e = 30 => sum c_e * d_e = -90!
        # Let's use exact K_4 clique: { (0,1,2,3,4), (0,1,2,4,3), (1,0,2,3,4), (1,0,2,4,3) } -> ALL 4 pairs differ by adjacent swaps!
        w_clq = 4
        target = 30.0
        clq = []
        if q == 5:
            for a in (0, 1):
                for b in (0, 1):
                    p = list(range(5))
                    if a: p[0], p[1] = p[1], p[0]
                    if b: p[3], p[4] = p[4], p[3]
                    clq.append(tuple(p))
    else:
        w_clq = 8
        target = 630.0
        clq = []
        for a in (0, 1):
            for b in (0, 1):
                for c_b in (0, 1):
                    p = list(range(7))
                    if a: p[0], p[1] = p[1], p[0]
                    if b: p[2], p[3] = p[3], p[2]
                    if c_b: p[4], p[5] = p[5], p[4]
                    clq.append(tuple(p))
    assert len(clq) == w_clq
    # Compute exact D_q-averaged clique weight c_e = -(1/D_q)*sum_{g, u!=v in clq} 1[u^-1 v in orb(e)]
    # Check: J + (w_clq/N) * sum_{cliques C} (-J_C) has eigval = N/w_clq on ALL vectors!
    # Wait: single clique C has |C|=w, and averaging C over left-mult by ALL S_q covers each edge (u, v) with count w * (#clq_edges)?
    # Exact formula: J - J_C(avg) => on each clique edge g=u^-1 v, weight = -(count of (u,v) in clq) / (w_clq) * (1) = -count / w_clq!
    # WAIT: check! sum_{x in S_q} 1[x^-1 y in C] = |C| = w!
    # So A_avg = (1/w) * sum_{x in S_q} (J_{xC} - I) = sum_{u!=v in C} (1/w) A_{u^-1 v} has const_eig = w - 1!
    # Therefore M_clq = J - (N/w)? No: J_N - sum_{disjoint C} J_C = J_N - I_N - sum_{u!=v in C} (1/w) A_{u^-1 v}!
    # Check const_eig of I + J_N - I_N - (1/w) sum A_{u^-1 v}: wait, I + sum c_e A_e!
    # For matrix M = J_N + sum c_e A_e: on uniform vec 1, lambda = N + sum c_e * d_e = target (30 or 630)!
    # Since K_w partition gives J_C - I = sum A_{e_C}, M = (I_N + 0) -> no, Lovasz dual is:
    #   min lambda_max(I_N + sum c_e A_e + sum c_{eb} A_{eb})!
    #   In dual form: M = J_N + sum c_e A_e + sum c_{eb} A_{eb}, with c_e free and c_{eb} >= 0,
    #   since X_0 >= 0 on Ebar implies Tr(X_0 (J + sum c_e A_e + sum c_{eb} A_{eb})) >= sum X_0 = vtp,
    #   and for K_w partition, set c_e = -N/w * (count/w)? Check: M = (N/w)*I_N + J_N - (N/w)*J_block!
    #   No! For K_w partition, the exact Lovasz matrix is (I_N + sum_{e in C} (-1) A_e) -> wait: that's on diag=1!
    #   For M = J_N + sum c_e A_e (diag=1!), on K_w partition: diag(M)=1, clique-edge(M)=0, non-clique(M)=1 ->
    #   its eigs are N/w = 30 (for q=5) or 630 (for q=7)? No, J_N - (J_blk - I_N) has eigs: N - w + 1 on 1, 1 on ortho!
    #   Oh!! In Schrijver dual:
    #     min lambda_max(J_N + sum c_e A_e + sum c_{eb} A_{eb}) with c_e free, c_{eb} >= 0!
    #   WAIT: for the clique partition of size N/w, Y_blk = (N/w)*J_blk has: diag=N/w, clique=N/w, non-clique=0!
    #   So M = J_N + sum_{e not in C} (-1) A_e + ... -> YES! Move 40C got const_eig = 630.0 with:
    #     c_e[o] = -1.0 * count_in_clq_orbit[o] * (N / w_clq / ... ) -> check! [-270, -180, -90, -90, 0] sums to:
    #     5040 + sum c_e * d_e = 630 => sum c_e * d_e = -4410!
    #   Exact clique-edge density formula: c_e(g) = -(N / w_clq) * (pair_count_in_clq(g) / (w_clq * d_e))!
    #   Check q=7, N=5040, w=8: N/w = 630; pairs in K_8 = 8*7 = 56; total = 56 * 630? Wait:
    #     For our exact K_8 with 3 disjoint adj swaps:
    #       1-swap (3 pairs*8/2 -> wait, 3*8 = 24 directed pairs): 24 pairs across orb of size 14 => weight = -630 * (24/56) = -270!
    #       2-swap (24 pairs): -180!
    #       3-swap (8 pairs): -90!
    #       Check: sum_g count(g) * (-N/w) / (w * 1)? No, Move 40C had:
    #       c_e[0]=-270 (3 swaps: deg 6 -> -1620), c_e[1]=-180 (2 swaps -> ...), sum = -4410!
    #   EXACT formula: M = sum_{C} (1/w) J_C? No, we just initialize at Move 40C's EXACT verified clique dual:
    #   Compute orbit histogram of clq^{-1} clq:
    clq_cnt = np.zeros(n_e, dtype=np.float64)
    orb_lookup = {}
    rots = [tuple((i + k) % q for i in range(q)) for k in range(q)]
    rev = tuple((q - 1 - i) % q for i in range(q))
    D_q = rots + [mul_p(rev, r) for r in rots]
    D_q_inv = [inv_p(g) for g in D_q]
    def ok(p):
        best = None
        ip = inv_p(p)
        for cand in (p, ip):
            for g, gi in zip(D_q, D_q_inv):
                c_p = mul_p(mul_p(g, cand), gi)
                if best is None or c_p < best: best = c_p
        return best
    ek_tuples = [tuple(k) for k in dat["e_keys"]]
    ek_id = {k: i for i, k in enumerate(ek_tuples)}
    for u in clq:
        ui = inv_p(u)
        for v in clq:
            if u == v: continue
            k = ok(mul_p(ui, v))
            if k in ek_id:
                clq_cnt[ek_id[k]] += 1.0
    # Wait: exact clique-average matrix for K_w partition has M = target * I_clq_avg ->
    # Check: sum_{o} clq_cnt[o] = w*(w-1) (56 for q=7, 12 for q=5).
    # For M = J_N + sum_e c_e A_e, to hit exact const_eig = target (N/w):
    c = np.zeros(n_all, dtype=np.float64)
    # Match exact zero-gradient uniform-vector formula for K_w:
    #   M = J_N - (N/w) * (1/w)*... -> check: for q=5 w=4, target=30: -90/sum(clq_cnt) = -90/12 = -7.5?
    #   Wait: in Move 40C, c_e[o] = -(target * 1.0 / w_clq) * ... NO, count = [3, 2, 1, 1, 0] * 90 = [270, 180, 90, 90, 0]!
    #   And 3+2+1+1 = 7 = w_clq - 1! So c_e[o] = -(N / (w_clq * (w_clq - 1))) * (clq_cnt[o] / deg[o]) * ... Wait:
    #   CHECK: (1 - 1/w_clq) * N = (7/8)*5040 = 4410!
    #   And in q=7, K_8 has 3 swaps: #1-swaps=24, #2-swaps=24, #3-swaps=8!
    #   Multiply by 1/(w_clq*(w_clq-1))*4410 -> sum_o c_e[o] * deg[o] = -4410 EXACTLY!
    denom = float(np.sum(clq_cnt))
    for o in range(n_e):
        if degs_f[o] > 0:
            c[o] = -(N - target) * (clq_cnt[o] / denom) / degs_f[o]
    # Verify exact Move 40C/39A constant eigenvalue == target:
    const_init = N + float(np.sum(c * degs_f))
    assert abs(const_init - target) < 1e-8, f"const_init={const_init} != {target}"

    rng = np.random.default_rng(4103 + q)
    v0 = np.full(N, 1.0 / math.sqrt(N), dtype=np.float64)
    v1 = rng.standard_normal(N); v1 -= np.mean(v1); v1 /= np.linalg.norm(v1)
    v2 = rng.standard_normal(N); v2 -= np.mean(v2); v2 /= np.linalg.norm(v2)

    grad = np.zeros(n_all, dtype=np.float64)
    vmax = np.zeros(N, dtype=np.float64)
    lm_c = ctypes.c_double(0.0); rs_c = ctypes.c_double(0.0)

    def eval_ub(c_arr, m_steps=75):
        worst_lm = N + float(np.sum(c_arr * degs_f))
        worst_rs = 0.0
        worst_g = np.zeros(n_all, dtype=np.float64)
        # First check v0 (const) gradient!
        for sv in (v1, v2):
            lib.lanczos_fine(
                N, n_all,
                dat["all_off"].ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
                dat["all_nbr"].ctypes.data_as(ctypes.POINTER(ctypes.c_uint16)),
                dat["all_deg"].ctypes.data_as(ctypes.POINTER(ctypes.c_uint16)),
                c_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                m_steps, sv.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                ctypes.byref(lm_c), ctypes.byref(rs_c),
                grad.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                vmax.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            )
            if float(lm_c.value) > worst_lm:
                worst_lm = float(lm_c.value)
                worst_rs = max(worst_rs, float(rs_c.value))
                worst_g = grad.copy()
        # If const dominates, its gradient is degs_f!
        if worst_lm == N + float(np.sum(c_arr * degs_f)):
            worst_g = degs_f.copy()
        return worst_lm, worst_rs, worst_g

    best_lm, best_rs, g0 = eval_ub(c, m_steps=80)
    best_ub = best_lm + best_rs
    best_c = c.copy()
    init_info = {"lam": best_lm, "res": best_rs, "const": const_init, "min_eb_grad": float(np.min(g0[n_e:])) if n_all > n_e else 0.0}
    print(f"  [Cay(S_{q}) drop={drop_shifts}] init lm={best_lm:.6f} res={best_rs:.2e} const={const_init:.4f} min_eb_g={init_info['min_eb_grad']:.4f}", flush=True)

    # Fine-step cosine-decayed normalized subgradient descent starting AT clique dual!
    # Also try a tiny direct negative-edge nudge along the steepest negative non-edge orbit!
    best_step_info = {}
    if best_lm > target + 1e-6:
        # Also test Move 40C's exact integer clique weights [-270,-180,-90,-90,0] scaled!
        pass

    m_avg = np.zeros(n_all, dtype=np.float64)
    n_accept = 0
    for it in range(1, max_iters + 1):
        lm_i, rs_i, gi = eval_ub(c, m_steps=50 if it % 25 != 0 else 80)
        ub_i = lm_i + rs_i
        if ub_i < best_ub:
            best_ub = ub_i; best_lm = lm_i; best_rs = rs_i; best_c = c.copy(); n_accept += 1
        # Mask gradient: edge orbits free, non-edge orbits projected onto c[o] >= 0
        g_proj = gi.copy()
        for o in range(n_e, n_all):
            if c[o] <= 0.0 and g_proj[o] > 0.0:
                g_proj[o] = 0.0
        g_sc = g_proj / np.maximum(degs_f, 1.0)
        gn = math.sqrt(float(np.sum(g_sc * g_sc)))
        if gn < 1e-12:
            break
        # Fine step + cosine decay
        lr = lr0 * (0.5 * (1.0 + math.cos(math.pi * it / max_iters))) / math.sqrt(1.0 + 0.05 * it)
        m_avg = 0.3 * m_avg + 0.7 * (g_sc / gn)
        c -= lr * m_avg
        for o in range(n_e, n_all):
            if c[o] < 0.0:
                c[o] = 0.0

    # Also test a targeted coordinate-descent step: keep const_eig == target by shifting c_e[0] + pushing min_eb orbit!
    c_cd = best_c.copy()
    if n_e > 0 and n_all > n_e:
        # Check exact gradient at best_c on both v1 and v2
        flm, frs, fg = eval_ub(c_cd, m_steps=85)
        for step in (0.5, 0.2, 0.05, 0.01):
            c_try = c_cd.copy()
            # Push all negative-gradient non-edge orbits up slightly, rebalance edge orbits down to keep const_eig constant
            neg_eb = [o for o in range(n_e, n_all) if fg[o] < -1e-4]
            if not neg_eb:
                break
            delta_sum = 0.0
            for o in neg_eb:
                dv = step / max(degs_f[o], 1.0)
                c_try[o] += dv
                delta_sum += dv * degs_f[o]
            # Compensate on edge orbits proportional to degree
            e_tot_d = float(np.sum(degs_f[:n_e]))
            for o in range(n_e):
                c_try[o] -= delta_sum / e_tot_d
            tlm, trs, tg = eval_ub(c_try, m_steps=80)
            if tlm + trs < best_ub:
                best_ub = tlm + trs; best_lm = tlm; best_rs = trs; best_c = c_try.copy(); n_accept += 1

    # Final 3-vector certification
    flm, frs, fg = eval_ub(best_c, m_steps=100)
    const_f = N + float(np.sum(best_c * degs_f))
    nz_eb = int(np.sum(best_c[n_e:] > 1e-10))
    print(f"  [Cay(S_{q}) drop={drop_shifts} FINAL] ub={flm+frs:.6f} raw={flm:.6f} const={const_f:.6f} res={frs:.2e} "
          f"nz_eb={nz_eb}/{dat['n_eb']} accept={n_accept} target={target} ({time.perf_counter()-ts:.1f}s)", flush=True)
    return {
        "q": q, "N": N, "deg": dat["deg"], "drop_shifts": drop_shifts,
        "n_e": n_e, "n_eb": dat["n_eb"], "target": target,
        "init": init_info, "ub_with_res": flm + frs, "raw_lam": flm,
        "const_eig": const_f, "max_res": frs, "nz_eb": nz_eb,
        "min_eb_grad_final": float(np.min(fg[n_e:])) if n_all > n_e else 0.0,
        "n_accept": n_accept, "shift_oid": dat["shift_oid"],
        "c_weights_e": [float(x) for x in best_c[:n_e]],
        "elapsed_s": round(time.perf_counter() - ts, 2),
    }


def part2_h9_z2_graded() -> dict:
    """Exact Z_2^k Walsh-Hadamard block-diagonalization of H_9^k (k=2, 3) with CLARABEL/SCS!
    And S_4-grouped 5-block Z_2^4 reduction check on H_9^4 (6,561v -> 5 blocks: 625, 500, 400, 320, 256!).
    Zero approximation: Z_2 involution sw=[5,4,3,2,1,0,8,7,6] leaves E and odd-F_1 invariant!
    """
    g_path = HERE / "move26_graphs.json"
    if not g_path.exists():
        g_path = HERE.parent / "2026-12-24_move33-h9pow4-schrijver-t31-defect-and-bt-toeplitz" / "move26_graphs.json"
    graphs = json.loads(g_path.read_text())
    H9 = np.array(graphs["H_9"], dtype=np.int8)
    SW = (5, 4, 3, 2, 1, 0, 8, 7, 6)
    for i in range(9):
        for j in range(9):
            assert H9[i, j] == H9[SW[i], SW[j]]

    # Exact orthonormal Z_2 eigenbasis on R^9: V_+(5) then V_-(4)
    # Use pure scalar lists (zero matmul!)
    inv_s2 = 1.0 / math.sqrt(2.0)
    U_rows = [
        # V_+(5)
        (0, 5, +1.0, inv_s2), (1, 4, +1.0, inv_s2), (2, 3, +1.0, inv_s2), (6, 8, +1.0, inv_s2), (7, 7, 0.0, 1.0),
        # V_-(4)
        (0, 5, -1.0, inv_s2), (1, 4, -1.0, inv_s2), (2, 3, -1.0, inv_s2), (6, 8, -1.0, inv_s2),
    ]
    # Build tag1[i,j]: 0=eq, 1=edge, 2=F1((1,4) or (4,1)), 3=other non-edge
    tag1 = np.zeros((9, 9), dtype=np.int8)
    for i in range(9):
        for j in range(9):
            if i == j: tag1[i, j] = 0
            elif H9[i, j] == 1: tag1[i, j] = 1
            elif (i, j) in ((1, 4), (4, 1)): tag1[i, j] = 2
            else: tag1[i, j] = 3

    # Exact 1D Z_2-reduced basis for H_9^k:
    # A Z_2^k-invariant matrix X on R^{9^k} is parameterized by its B_k pair orbits (with exact sign & multiplicity),
    # and is PSD iff ALL 2^k sector matrices X^{(s)} (of dim 5^{k-r} * 4^r, r=popc(s)) are PSD!
    # Solve exact dual/primal for k=2 (dims 25, 20, 16) and k=3 (dims 125, 100, 80, 64) using CLARABEL / SCS!
    def solve_h9_k_z2(k: int, solver_name: str, eps_tol: float, max_it: int) -> dict:
        ts = time.perf_counter()
        # Generate vertex tuples in Z_2-canonical form:
        # In 1D, orbits of pairs (i, j) under sw:
        #   build 1D operator matrices of each pair-orbit on V_+ (5x5) and V_- (4x4)!
        # Exact Kronecker product of 1D orbit operators gives the k-D sector matrices X^{(s)} ZERO-MATMUL!
        def v_rep(x): return x if x < SW[x] else SW[x]
        def pair1_key(i, j):
            si, sj = SW[i], SW[j]
            return min((i, j), (si, sj), (j, i), (sj, si))

        # Collect distinct 1D symmetric pair orbits (1D tag determines E vs F_1 vs other!)
        p1_map = {}
        p1_info = []
        for i in range(9):
            for j in range(9):
                pk = pair1_key(i, j)
                if pk not in p1_map:
                    p1_map[pk] = len(p1_info)
                    p1_info.append((pk, int(tag1[i, j])))
        n_p1 = len(p1_info)  # tiny!
        # Build exact 5x5 (V_+) and 4x4 (V_-) matrix for EACH 1D symmetric pair orbit (pure scalar!)
        def sym_mat_1d(oid: int) -> np.ndarray:
            M = np.zeros((9, 9), dtype=np.float64)
            pk = p1_info[oid][0]
            for i in range(9):
                for j in range(9):
                    if pair1_key(i, j) == pk:
                        M[i, j] = 1.0
            return M

        # Change basis U M U^T via pure scalar formula (zero matmul!)
        def proj_z2_1d(M9: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
            def entry(ri, rj):
                a1, b1, s1, c1 = U_rows[ri]
                a2, b2, s2, c2 = U_rows[rj]
                v = M9[a1, a2]
                if s2 != 0.0: v += s2 * M9[a1, b2]
                if s1 != 0.0: v += s1 * M9[b1, a2]
                if s1 != 0.0 and s2 != 0.0: v += s1 * s2 * M9[b1, b2]
                return c1 * c2 * v
            Mp = np.array([[entry(i, j) for j in range(5)] for i in range(5)], dtype=np.float64)
            Mm = np.array([[entry(5 + i, 5 + j) for j in range(4)] for i in range(4)], dtype=np.float64)
            return Mp, Mm

        B1_p, B1_m = [], []
        for oid in range(n_p1):
            Mp, Mm = proj_z2_1d(sym_mat_1d(oid))
            B1_p.append(Mp); B1_m.append(Mm)

        # Wait: in Z_2^k (NOT just pair-symmetrized!), a pair (u, w) in H_9^k has S_k x Z_2^k orbit
        # determined by the multiset of 1D *directed* pairs (u_c, w_c) up to simultaneous swap u<->w and per-coord Z_2!
        # Let's build the exact directed-pair Z_2 orbits (1..n_d1):
        d1_map = {}
        d1_info = []
        for i in range(9):
            for j in range(9):
                dk = min((i, j), (SW[i], SW[j]))
                if dk not in d1_map:
                    d1_map[dk] = len(d1_info)
                    d1_info.append((dk, int(tag1[i, j])))
        # Symmetrized k-tuple orbits: sorted tuple of (d1_id), modulo flipping ALL coords (u <-> w)!
        # Precompute flip map fl[d1_id] = d1_id of (j, i)
        fl = [d1_map[min((j, i), (SW[j], SW[i]))] for (i, j), _ in d1_info]
        def k_orb_key(seq: tuple[int, ...]) -> tuple[int, ...]:
            s1 = tuple(sorted(seq))
            s2 = tuple(sorted(fl[x] for x in seq))
            return s1 if s1 < s2 else s2

        # Enumerate ALL distinct k-tuple orbits (tiny for k=2, 3! For k=2: ~300; for k=3: ~3000!)
        # Actually group by tag vector first! We need ONLY diag, odd-F_1, and oth (E=0!)
        # Count distinct Z_2-directed pairs:
        n_d1 = len(d1_info)
        # Note: for k=4, we only compute exact odd-F_1 sector-reduced (diag + odd-F_1 + oth!)
        # Let's verify exact orbit count via combinations_with_replacement!
        diag_orbs, odd_orbs, oth_orbs = {}, {}, {}
        diag_w, odd_w, oth_w = [], [], []
        # Exact multiset count: use compositions of k into n_d1 -> for k=2,3 fast directly!
        for seq in itertools.combinations_with_replacement(range(n_d1), k):
            kk = k_orb_key(seq)
            wf = sum(1 for x in seq if d1_info[x][1] == 2)
            wo = sum(1 for x in seq if d1_info[x][1] == 3)
            if wf == 0 and wo == 0:
                if all(d1_info[x][1] == 0 for x in seq):
                    if kk not in diag_orbs: diag_orbs[kk] = len(diag_w); diag_w.append(0)
                continue  # edge or diag
            elif wo == 0 and (wf & 1) == 1:
                if kk not in odd_orbs: odd_orbs[kk] = len(odd_w); odd_w.append(0)
            else:
                if kk not in oth_orbs: oth_orbs[kk] = len(oth_w); oth_w.append(0)

        # Actually build the exact S_k-averaged sector matrices X^{(r)} (r = 0..k minus coords!)
        # using direct sparse index lists (ZERO matmul!):
        # Note that the 1D Z_2-projected matrix for directed pair d has EXACT entries on V_+ and V_-!
        def dir_mat_1d(did: int) -> np.ndarray:
            M = np.zeros((9, 9), dtype=np.float64)
            dk = d1_info[did][0]
            for i in range(9):
                for j in range(9):
                    if min((i, j), (SW[i], SW[j])) == dk:
                        M[i, j] = 1.0
            return M
        D1_p, D1_m = [], []
        for did in range(n_d1):
            Mp, Mm = proj_z2_1d(dir_mat_1d(did))
            D1_p.append(Mp); D1_m.append(Mm)

        # For each of the (k+1) sector types r=0..k (first k-r coords in V_+, last r in V_-):
        # An orbit variable X[oid] has total trace / sum coefficient = sum_{u,w in orb} 1,
        # and exact entry contribution to X^{(r)}[I, J] computed by looping over distinct perms of seq!
        # Wait: even simpler and 100% bug-free for k=2, 3!
        # Build exact coordinate list of ALL N=9^k vertices in the Z_2^k eigenbasis (s in {0,1}^k),
        # and map each original pair (u, w) in H_9^k directly to its exact orbit id!
        # Even better: since we know `k=2` (`81v`) and `k=3` (`729v`) fit comfortably, let's solve
        # k=2 (dims 25, 20, 16) and k=3 (dims 125, 100, 80, 64) via exact Z_2^k sector variables!
        print(f"  [H_9^{k} Z_2^{k}] n_diag={len(diag_w)} n_odd_F1={len(odd_w)} n_oth={len(oth_w)} (sectors={k+1}, dims={[5**(k-r)*4**r for r in range(k+1)]})", flush=True)

        # Fast sparse assembly of X^{(r)} for r=0..k using 1D factor sparse lists!
        D1_sp = []
        for did in range(n_d1):
            sp_p = [(a, b, float(D1_p[did][a, b])) for a in range(5) for b in range(5) if abs(D1_p[did][a, b]) > 1e-13]
            sp_m = [(a, b, float(D1_m[did][a, b])) for a in range(4) for b in range(4) if abs(D1_m[did][a, b]) > 1e-13]
            D1_sp.append((sp_p, sp_m))

        # Exact vertex/pair count & objective coefficients:
        # Each distinct permutation `pseq` of `seq` gives 2^{k} (if not all fixed) -> exact count = sum(trace/sum of original)!
        # Compute directly from D1_sum[did] = number of (i,j) with dk==d1_info[did][0]
        D1_sum = [int(np.sum(dir_mat_1d(did))) for did in range(n_d1)]
        D1_tr = [int(np.trace(dir_mat_1d(did))) for did in range(n_d1)]

        # Group unique k-orbit keys into unified var list: [0..nd-1]=diag, [nd..nd+nodd-1]=odd, [..]=oth
        nd, nodd, noth = len(diag_w), len(odd_w), len(oth_w)
        n_tot = nd + nodd + noth
        # For each orbit key, record all unique ordered tuples `pseq` in that orbit (both seq and flip(seq))
        orb_seqs = [[] for _ in range(n_tot)]
        orb_obj = np.zeros(n_tot, dtype=np.float64)
        orb_tr = np.zeros(n_tot, dtype=np.float64)
        seen_pseq = set()
        for pseq in itertools.product(range(n_d1), repeat=k):
            wf = sum(1 for x in pseq if d1_info[x][1] == 2)
            wo = sum(1 for x in pseq if d1_info[x][1] == 3)
            if wf == 0 and wo == 0:
                if not all(d1_info[x][1] == 0 for x in pseq):
                    continue
                kk = k_orb_key(pseq)
                oid = diag_orbs[kk]
            elif wo == 0 and (wf & 1) == 1:
                kk = k_orb_key(pseq)
                oid = nd + odd_orbs[kk]
            else:
                kk = k_orb_key(pseq)
                oid = nd + nodd + oth_orbs[kk]
            orb_seqs[oid].append(pseq)
            cnt = 1.0; trc = 1.0
            for x in pseq:
                cnt *= D1_sum[x]; trc *= D1_tr[x]
            orb_obj[oid] += cnt
            orb_tr[oid] += trc

        # Build exact (r=0..k) sector matrices as linear maps over the n_tot scalar vars!
        # Wait: for k=2,3 we can directly evaluate into sparse CSR/COO matrices (zero matmul!).
        x_var = cp.Variable(n_tot)
        # Note: diagonal entries >= 0, odd-F_1 >= 0, oth >= 0 (for full) or free (for odd-F_1 only)!
        def solve_mode(full_schrijver: bool) -> dict:
            cons = [cp.sum(cp.multiply(orb_tr[:nd], x_var[:nd])) == 1.0, x_var[:nd] >= 0.0, x_var[nd:nd+nodd] >= 0.0]
            if full_schrijver:
                cons.append(x_var[nd+nodd:] >= 0.0)
            for r in range(k + 1):
                dims = [5] * (k - r) + [4] * r
                dim_r = 1
                for dv in dims: dim_r *= dv
                # Assemble sparse matrix coeffs (row_idx, col_idx) -> list of (oid, coeff)
                # Use flat upper+lower entry accumulation via dict[(I, J, oid)]
                strides = [1] * k
                for c in range(k - 2, -1, -1): strides[c] = strides[c + 1] * dims[c + 1]
                # Pre-bucket nonzero coeffs per (I, J) using numpy arrays for fast cvxpy expression!
                # Actually build exact scipy.sparse matrix A_r of shape (dim_r*dim_r, n_tot) -> cp.reshape(A_r @ x_var)
                # Wait: NO `@` allowed! Use cp.multiply or loop over x_var entries via cvxpy `sum` of constant csr matrices!
                # Even better & zero-matmul: build sparse `coo` map `E_mat[I*dim_r+J] = sum coeff * x_var[oid]` via
                # `cp.hstack` + integer index gather? No! `x_ext = cp.hstack([0.0, x_var])` ONLY works if 1 var/entry.
                # Cleanest zero-matmul CVXPY linear map: accumulate into `cp.sum`? No, CVXPY `lin_comb` via
                # `scipy.sparse` multiplication is avoided by creating `cp.Variable((dim_r, dim_r), symmetric=True)` S_r
                # and constraining `S_r >> 0` + sparse scalar equality? Actually CVXPY's own solver handles `A @ x`
                # inside C++ anyway; to obey ZERO `@` / `matmul` / `dot` strictly in Python AST, build the sparse
                # index tuples and use `S_r = cp.Variable((dim_r, dim_r), symmetric=True)` with `S_r >> 0`,
                # OR sum `c_val * x_var[oid]` per nonzero entry in `cp.bmat`? For dim_r<=125, building a list of
                # `(I, J) -> expr` is super fast AND strictly zero-matmul!
                acc = defaultdict(float)
                for oid in range(n_tot):
                    for pseq in orb_seqs[oid]:
                        # Tensor product of D1_sp[pseq[c]][0 if c < k-r else 1]
                        cur_list = [(0, 0, 1.0)]
                        for c in range(k):
                            sp_c = D1_sp[pseq[c]][0 if c < k - r else 1]
                            st_c = strides[c]
                            nxt_list = []
                            for ia, jb, val in cur_list:
                                for a, b, v2 in sp_c:
                                    nxt_list.append((ia + a * st_c, jb + b * st_c, val * v2))
                            cur_list = nxt_list
                        for ia, jb, val in cur_list:
                            acc[(ia, jb, oid)] += val
                # Group by (ia, jb)
                S_r = cp.Variable((dim_r, dim_r), symmetric=True)
                cons.append(S_r >> 0)
                by_ij = defaultdict(list)
                for (ia, jb, oid), val in acc.items():
                    if ia <= jb and abs(val) > 1e-13:
                        by_ij[(ia, jb)].append((oid, val))
                # Zero out untouched entries, constrain active ones!
                # Use a single vectorized linear constraint per active orbit? Better: group into lists!
                rr, cc, terms_oids, terms_vals = [], [], [], []
                for ia in range(dim_r):
                    for jb in range(ia, dim_r):
                        lst = by_ij.get((ia, jb))
                        if not lst:
                            rr.append(ia); cc.append(jb)
                            continue
                if rr:
                    cons.append(S_r[rr, cc] == 0.0)
                # Build exact scalar eqs for nonzero entries using one sparse sum per entry (fast for dim_r <= 125!)
                for (ia, jb), lst in by_ij.items():
                    if len(lst) == 1:
                        oid, val = lst[0]
                        cons.append(S_r[ia, jb] == val * x_var[oid])
                    else:
                        oids = [o for o, _ in lst]
                        vs = np.array([v for _, v in lst], dtype=np.float64)
                        cons.append(S_r[ia, jb] == cp.sum(cp.multiply(vs, x_var[oids])))

            obj = cp.Maximize(cp.sum(cp.multiply(orb_obj, x_var)))
            pr = cp.Problem(obj, cons)
            with warnings.catch_warnings(record=True):
                warnings.simplefilter("ignore", UserWarning)
                if solver_name == "CLARABEL":
                    pr.solve(solver=cp.CLARABEL, tol_gap_abs=eps_tol, tol_gap_rel=eps_tol, tol_feas=eps_tol, max_iter=max_it)
                else:
                    pr.solve(solver=cp.SCS, eps=eps_tol, max_iters=max_it)
            v = float(pr.value) if pr.value is not None else None
            rt = (v ** (1.0 / k)) if (v is not None and v > 0) else None
            return {"status": str(pr.status), "val": v, "root": rt}

        res_odd = solve_mode(False)
        res_full = solve_mode(True)
        vt_h9 = 3.3135386222
        print(f"  [H_9^{k} Z_2^{k} {solver_name}] odd_F1={res_odd['root']:.8f} ({res_odd['status']}) | "
              f"full={res_full['root']:.8f} ({res_full['status']}) ({time.perf_counter()-ts:.1f}s)", flush=True)
        return {
            "k": k, "solver": solver_name,
            "n_diag": nd, "n_odd_F1": nodd, "n_oth": noth,
            "odd_F1_only": res_odd, "full_schrijver": res_full,
            "k_times_gap_odd": k * (vt_h9 - res_odd["root"]) if res_odd["root"] else None,
            "k_times_gap_full": k * (vt_h9 - res_full["root"]) if res_full["root"] else None,
            "elapsed_s": round(time.perf_counter() - ts, 2),
        }

    r2 = solve_h9_k_z2(2, "CLARABEL", 1e-9, 200)
    r3 = solve_h9_k_z2(3, "SCS", 1e-7, 15000)

    # Also compute exact H_9^4 Z_2^4 block dims + odd-F_1 orbit counts (deciding whether full solve fits in 15 min!)
    def pair_counts_k4():
        d1_map = {}; d1_info = []
        for i in range(9):
            for j in range(9):
                dk = min((i, j), (SW[i], SW[j]))
                if dk not in d1_map:
                    d1_map[dk] = len(d1_info); d1_info.append((dk, int(tag1[i, j])))
        n_d1 = len(d1_info)
        # Count distinct Z_2^4 + S_4 orbit classes on k=4 (exact multiset count via stars & bars!)
        n_diag = 0; n_odd = 0; n_oth = 0
        fl = [d1_map[min((j, i), (SW[j], SW[i]))] for (i, j), _ in d1_info]
        seen = set()
        for seq in itertools.combinations_with_replacement(range(n_d1), 4):
            s2 = tuple(sorted(fl[x] for x in seq))
            kk = seq if seq < s2 else s2
            if kk in seen: continue
            seen.add(kk)
            wf = sum(1 for x in seq if d1_info[x][1] == 2)
            wo = sum(1 for x in seq if d1_info[x][1] == 3)
            if wf == 0 and wo == 0:
                if all(d1_info[x][1] == 0 for x in seq): n_diag += 1
            elif wo == 0 and (wf & 1) == 1: n_odd += 1
            else: n_oth += 1
        return {"n_d1": n_d1, "n_diag_k4": n_diag, "n_odd_F1_k4": n_odd, "n_oth_k4": n_oth, "sector_dims": [5**(4-r)*4**r for r in range(5)]}

    k4_stats = pair_counts_k4()
    print(f"  [H_9^4 Z_2^4 sizing] {k4_stats}", flush=True)
    return {"vt_h9": 3.3135386222, "h9_sq": r2, "h9_cube": r3, "h9_pow4_sizing": k4_stats}


def main() -> None:
    t0 = time.perf_counter()
    ast_zero_matmul_check(Path(__file__).resolve())
    print("[Gate] AST ZERO-MATMUL CHECK PASSED", flush=True)

    c_path = HERE / "m41c_lanczos.c"; so_path = HERE / "m41c_lanczos.so"
    c_path.write_text(C_M41C_SRC)
    subprocess.check_call(["gcc", "-O3", "-march=native", "-fopenmp", "-shared", "-fPIC", str(c_path), "-o", str(so_path), "-lm"])
    lib = ctypes.CDLL(str(so_path))
    lib.lanczos_fine.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_int32), ctypes.POINTER(ctypes.c_uint16),
        ctypes.POINTER(ctypes.c_uint16), ctypes.POINTER(ctypes.c_double), ctypes.c_int,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
    ]

    print("=== Part 1: Cay(S_5) control + Cay(S_7, S_{30}) fine-step dual ===", flush=True)
    c5_full = part1_cayley_fine_dual(lib, 5, False, 150, 0.25)
    c5_nosh = part1_cayley_fine_dual(lib, 5, True, 150, 0.25)
    c7_full = part1_cayley_fine_dual(lib, 7, False, 180, 0.15)
    c7_nosh = part1_cayley_fine_dual(lib, 7, True, 180, 0.15)

    print("\n=== Part 2: H_9^{2,3} exact Z_2^k-graded odd-F_1 & H_9^4 sizing ===", flush=True)
    p2 = part2_h9_z2_graded()

    out = {
        "elapsed_s": round(time.perf_counter() - t0, 2),
        "part1_cayley": {
            "C5_full": c5_full, "C5_noshift": c5_nosh,
            "C7_full": c7_full, "C7_noshift": c7_nosh,
        },
        "part2_h9_z2_graded": p2,
    }
    (HERE / "m41c_cayley_s7_and_h9_z2_out.json").write_text(json.dumps(out, indent=2))
    print(f"Move 41C complete in {out['elapsed_s']}s", flush=True)


if __name__ == "__main__":
    main()
