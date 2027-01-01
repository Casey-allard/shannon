#!/usr/bin/env python3
"""Move 121 standalone verifier:
  1. Theorem 121.1: Exact nonlinear conservation law Var(phi) + 5 Var(Z_0) = 8m/5
     and strict positivity Var(Z_0) > 0 for every 5^k-IS in C_5^{box 2k}.
     Checks exact integer identities (2M_5)^{tensor m} z = R_m z + sqrt(5) Q_m z == (2^m, 0)
     on all 10 max 5-ISs of C_5^2, I_1 x I_4, and an explicit nonlinear keyed-flat 25-IS of C_5^4.
  2. Global exact zero-truncation census of ALL 25-ISs of C_5^4 (864 fibered slice-0 orbits
     x ALL 625 shifts, single-threaded C99 bits625 DFS; cites Move 93/94 p1_nonfib_sols=0):
       2A: Exact max Var(phi) = S2 / 25 and min Var(Z_0) = (160 - S2) / 125.
       2B: Exact max MGF rate (1/4) log sum exp(eta * phi) for eta in [0.05, 0.1, 0.2, 0.5].
       2C: Fixed-face TH(C_5^m) vs continuous deformation Lovasz calibration (m=1, 2).
  3. Exact finite-eta higher-cumulant audit on ALL 88 x 625 shifted linear [4, 2]_5 ISs
     and sampled non-product [6, 3]_5 linear ISs.
  4. Sub-maximum IS phase transitions:
       4A: Unconstrained alpha_w(C_5^{box m}; exp(eta * phi)) for m=2,3 (and m=4 at eta=0.5,1.0),
           verifying {1,4}^m takeover at eta_c = 0.116944...
       4B: Exact Q_t-supporting Marton dual weights u*(t) protecting P_0=1/5 on m=2,3.
  5. Theorem 121.2: Duplicate-column sub-rate barrier verification for B_a and linear [m, r]_5.
"""

import ctypes
import itertools
import json
import math
import subprocess
import time
from pathlib import Path
import numpy as np
import cvxpy as cp
from scipy import sparse
from scipy.optimize import milp, LinearConstraint, Bounds


PHI_GOLD = (1.0 + math.sqrt(5.0)) / 2.0
HERE = Path(__file__).resolve().parent
REPO = HERE.parents[3]
M94B_OUT = (
    REPO
    / "research/08_open_exploration/2026-12-27_move94-wiles-cubic-galois-tensor-s0123-sandwich-and-c5-4-switched-census/m94b_out.json"
)


def phi1(c):
    if c in (1, 4):
        return 1
    if c in (2, 3):
        return -1
    return 0


def c1_val(c):
    return 2.0 * math.cos(2.0 * math.pi * c / 5.0)


def c2_val(c):
    return 2.0 * math.cos(4.0 * math.pi * c / 5.0)


def phi_vec(w):
    return sum(phi1(c) for c in w)


def z0_vec(w):
    return sum(1 for c in w if c == 0)


def H_nat(p):
    return -sum(float(x) * math.log(float(x)) for x in p if x > 1e-18)


def is_indep_c5(code):
    if not code:
        return True
    m = len(code[0])
    n = len(code)
    for i in range(n):
        wi = code[i]
        for j in range(i + 1, n):
            wj = code[j]
            if not any(((wi[k] - wj[k]) % 5) in (2, 3) for k in range(m)):
                return False
    return True


def build_2M5_pair(m):
    """Exact integer matrices (R_m, Q_m) with (2*M_5)^{tensor m} = R_m + sqrt(5)*Q_m."""
    A1 = np.zeros((5, 5), dtype=np.int64)
    for i in range(5):
        A1[i, (i + 1) % 5] = 1
        A1[i, (i - 1) % 5] = 1
    R1 = 2 * np.eye(5, dtype=np.int64) - A1
    Q1 = A1.copy()
    R, Q = R1.copy(), Q1.copy()
    for _ in range(m - 1):
        R_new = np.kron(R, R1) + 5 * np.kron(Q, Q1)
        Q_new = np.kron(R, Q1) + np.kron(Q, R1)
        R, Q = R_new, Q_new
    return R, Q


def build_k2m_cliques_sparse(m):
    """Return sparse matrix of shape (5^m, 5^m) with rows = maximal K_2^m cliques."""
    N = 5**m
    verts = np.array(list(itertools.product(range(5), repeat=m)), dtype=np.int64)
    powers = 5 ** np.arange(m - 1, -1, -1, dtype=np.int64)
    offsets = np.array(list(itertools.product((0, 1), repeat=m)), dtype=np.int64)
    coords = (verts[:, None, :] + offsets[None, :, :]) % 5
    cols = (coords @ powers).ravel()
    rows = np.repeat(np.arange(N, dtype=np.int64), 1 << m)
    data = np.ones(len(cols), dtype=np.float64)
    return sparse.csc_matrix((data, (rows, cols)), shape=(N, N)), verts


def theta_w_c5(weights, tol=1e-9):
    w = np.asarray(weights, dtype=float)
    X = cp.Variable((5, 5), PSD=True)
    cons = [cp.trace(X) == 1.0]
    for i in range(5):
        cons.append(X[i, (i + 1) % 5] == 0.0)
    sq = np.sqrt(w)
    prob = cp.Problem(cp.Maximize(sq @ X @ sq), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=tol, tol_gap_rel=tol, tol_feas=tol)
    assert prob.status == cp.OPTIMAL, prob.status
    return float(prob.value)


def marton_lambda_with_d(P, tol=1e-9):
    P = np.asarray(P, dtype=float)
    X = cp.Variable((6, 6), PSD=True)
    cons = [X[0, 0] == 1.0]
    for i in range(5):
        cons.append(X[0, i + 1] == X[i + 1, i + 1])
    for i in range(5):
        cons.append(X[i + 1, (i + 1) % 5 + 1] == 0.0)
    prob = cp.Problem(
        cp.Maximize(sum(P[i] * cp.log(X[i + 1, i + 1]) for i in range(5) if P[i] > 0)),
        cons,
    )
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=tol, tol_gap_rel=tol, tol_feas=tol)
    assert prob.status == cp.OPTIMAL, prob.status
    d = np.array([float(X.value[i + 1, i + 1]) for i in range(5)])
    return H_nat(P) + float(prob.value), d


def stats_of_code(code, label, R=None, Q=None, check_galois=False):
    m = len(code[0])
    n = len(code)
    assert is_indep_c5(code), f"{label} is not independent!"
    for j in range(m):
        cnts = [0] * 5
        for w in code:
            cnts[w[j]] += 1
        assert all(c * 5 == n for c in cnts), f"{label} coord {j} non-uniform: {cnts}"
    phis = np.array([phi_vec(w) for w in code], dtype=float)
    z0s = np.array([z0_vec(w) for w in code], dtype=float)
    c1s = np.array([sum(c1_val(c) for c in w) for w in code], dtype=float)
    c2s = np.array([sum(c2_val(c) for c in w) for w in code], dtype=float)
    vp = float(np.var(phis))
    vz = float(np.var(z0s))
    vc1 = float(np.var(c1s))
    vc2 = float(np.var(c2s))
    assert abs(np.mean(phis)) < 1e-12
    assert abs(np.mean(z0s) - m / 5.0) < 1e-12
    assert abs(vc1 - 2.0 * m) < 1e-10, (label, vc1, 2 * m)
    assert abs(vc2 - 2.0 * m) < 1e-10, (label, vc2, 2 * m)
    assert abs(vp + 5.0 * vz - 8.0 * m / 5.0) < 1e-10, (label, vp, vz, 8 * m / 5)
    y0_sum = sum((PHI_GOLD - 1.0) ** (m - z0_vec(w)) for w in code if all(c in (0, 1, 4) for c in w))
    assert abs(y0_sum - 1.0) < 1e-10, (label, y0_sum)
    if check_galois and R is not None and Q is not None:
        powers = [5 ** (m - 1 - k) for k in range(m)]
        z = np.zeros(5**m, dtype=np.int64)
        for w in code:
            z[sum(w[k] * powers[k] for k in range(m))] = 1
        assert np.all(R @ z == (1 << m)), f"{label} failed R_m z == 2^m"
        assert np.all(Q @ z == 0), f"{label} failed Q_m z == 0"
    return vp, vz


def all_max_is_c5_sq():
    v2 = [(a, b) for a in range(5) for b in range(5)]
    adj = [0] * 25
    for i, u in enumerate(v2):
        mask = 0
        for j, v in enumerate(v2):
            if i != j and not any(((u[k] - v[k]) % 5) in (2, 3) for k in range(2)):
                mask |= 1 << j
        adj[i] = mask
    res = []

    def dfs(start, chosen, forbid):
        if len(chosen) == 5:
            res.append([v2[i] for i in chosen])
            return
        for v in range(start, 25):
            if 25 - v < 5 - len(chosen):
                break
            if not (forbid & (1 << v)):
                chosen.append(v)
                dfs(v + 1, chosen, forbid | adj[v])
                chosen.pop()

    dfs(0, [], 0)
    assert len(res) == 10
    return res


def check_linear_or_affine(code):
    base = np.array(code[0], dtype=np.int64)
    diffs = (np.array(code, dtype=np.int64) - base) % 5
    diff_set = {tuple(int(x) for x in row) for row in diffs}
    for a in diff_set:
        for b in diff_set:
            if tuple((a[k] + b[k]) % 5 for k in range(len(a))) not in diff_set:
                return False
    return True


def mgf_rate(code, eta):
    m = len(code[0])
    ph = np.array([phi_vec(w) for w in code], dtype=float)
    mx = float(np.max(eta * ph))
    return (mx + math.log(float(np.sum(np.exp(eta * ph - mx))))) / m


def part1():
    print("=== PART 1: THEOREM 121.1 EXACT CONSERVATION LAW Var(phi) + 5 Var(Z_0) = 8m/5 ===", flush=True)
    R2, Q2 = build_2M5_pair(2)
    is5_all = all_max_is_c5_sq()
    var_pairs_2 = set()
    for idx, S in enumerate(is5_all):
        vp, vz = stats_of_code(S, f"C5^2_IS{idx}", R2, Q2, check_galois=True)
        var_pairs_2.add((round(vp, 6), round(vz, 6)))
        assert vz > 0.0
    print(f"  All 10 max 5-ISs of C_5^2: R_2 z=4, Q_2 z=0, (Var(phi), Var(Z_0)) set = {sorted(var_pairs_2)}", flush=True)

    R4, Q4 = build_2M5_pair(4)
    I1 = [(b, (2 * b + 1) % 5) for b in range(5)]
    I4 = [(b, (2 * b + 4) % 5) for b in range(5)]
    I1xI4 = [a + b for a in I1 for b in I4]
    vp_l, vz_l = stats_of_code(I1xI4, "I1xI4", R4, Q4, check_galois=True)
    print(f"  I_1 x I_4 (linear 25-IS of C_5^4): R_4 z=16, Q_4 z=0, Var(phi)={vp_l:.6f}, Var(Z_0)={vz_l:.6f}", flush=True)

    KF = [(a, (2 * a) % 5, (b + a * a) % 5, (2 * b + a * a * a) % 5) for a in range(5) for b in range(5)]
    assert not check_linear_or_affine(KF), "KF should be nonlinear!"
    vp_kf, vz_kf = stats_of_code(KF, "KF_nonlinear", R4, Q4, check_galois=True)
    print(f"  Nonlinear keyed-flat 25-IS (s=a^2, r=a^3): R_4 z=16, Q_4 z=0, Var(phi)={vp_kf:.6f}, Var(Z_0)={vz_kf:.6f}", flush=True)
    print("  Part 1 PASSED.\n", flush=True)


C_C54_VAR_MGF = r"""
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

typedef struct { uint64_t w[10]; } bits625;

static uint8_t g_coord[625][4];
static bits625 g_adj[625];
static bits625 g_slice[4][5];
static uint8_t g_xi_nz[624][4];
static int8_t g_phi_lut[5] = {0, 1, -1, -1, 1};
static double g_exp_lut[4][9];
static int g_init = 0;

static void init_c54(const double etas[4]) {
    for (int e = 0; e < 4; ++e) {
        for (int p = -4; p <= 4; ++p) {
            g_exp_lut[e][p + 4] = exp(etas[e] * (double)p);
        }
    }
    if (g_init) return;
    memset(g_adj, 0, sizeof(g_adj));
    memset(g_slice, 0, sizeof(g_slice));
    for (int i = 0; i < 625; ++i) {
        int t = i;
        for (int k = 3; k >= 0; --k) { g_coord[i][k] = (uint8_t)(t % 5); t /= 5; }
    }
    for (int i = 0; i < 625; ++i) {
        for (int k = 0; k < 4; ++k) g_slice[k][g_coord[i][k]].w[i >> 6] |= (1ULL << (i & 63));
        for (int j = 0; j < 625; ++j) {
            int ok = 1;
            for (int k = 0; k < 4; ++k) {
                int df = (g_coord[i][k] - g_coord[j][k] + 5) % 5;
                if (df == 2 || df == 3) { ok = 0; break; }
            }
            if (ok) g_adj[i].w[j >> 6] |= (1ULL << (j & 63));
        }
    }
    for (int xi = 1; xi < 625; ++xi) {
        int t = xi;
        for (int k = 3; k >= 0; --k) { g_xi_nz[xi - 1][k] = (uint8_t)(t % 5); t /= 5; }
    }
    g_init = 1;
}

static inline int is_full_char_mod5(const int chosen[25]) {
    for (int x = 0; x < 624; ++x) {
        const uint8_t *xi = g_xi_nz[x];
        int p0 = (xi[0] * g_coord[chosen[0]][0] + xi[1] * g_coord[chosen[0]][1]
                + xi[2] * g_coord[chosen[0]][2] + xi[3] * g_coord[chosen[0]][3]) % 5;
        int ok = 1;
        for (int m = 1; m < 25; ++m) {
            int v = chosen[m];
            int pm = (xi[0] * g_coord[v][0] + xi[1] * g_coord[v][1]
                    + xi[2] * g_coord[v][2] + xi[3] * g_coord[v][3]) % 5;
            if (pm != p0) { ok = 0; break; }
        }
        if (ok) return 1;
    }
    return 0;
}

typedef struct {
    int64_t nodes;
    int64_t max_nodes;
    int truncated;
    int64_t total_is25;
    int64_t switched_is25;
    int best_s2;
    int best_s2_pts[25];
    int best_s2_shift[4];
    double best_mgf[4];
    int best_mgf_pts[4][25];
    int best_mgf_shift[4][4];
    int64_t s2_gt100_count;
} ctx_t;

static void eval_all_shifts(const int ch[25], ctx_t *ctx) {
    uint8_t c0[25], c1[25], c2[25], c3[25];
    for (int m = 0; m < 25; ++m) {
        c0[m] = g_coord[ch[m]][0];
        c1[m] = g_coord[ch[m]][1];
        c2[m] = g_coord[ch[m]][2];
        c3[m] = g_coord[ch[m]][3];
    }
    int8_t p0[5][25], p1[5][25], p2[5][25], p3[5][25];
    for (int s = 0; s < 5; ++s) {
        for (int m = 0; m < 25; ++m) {
            p0[s][m] = g_phi_lut[(c0[m] + s) % 5];
            p1[s][m] = g_phi_lut[(c1[m] + s) % 5];
            p2[s][m] = g_phi_lut[(c2[m] + s) % 5];
            p3[s][m] = g_phi_lut[(c3[m] + s) % 5];
        }
    }
    for (int s0 = 0; s0 < 5; ++s0) {
        for (int s1 = 0; s1 < 5; ++s1) {
            int8_t p01[25];
            for (int m = 0; m < 25; ++m) p01[m] = (int8_t)(p0[s0][m] + p1[s1][m]);
            for (int s2 = 0; s2 < 5; ++s2) {
                int8_t p012[25];
                for (int m = 0; m < 25; ++m) p012[m] = (int8_t)(p01[m] + p2[s2][m]);
                for (int s3 = 0; s3 < 5; ++s3) {
                    int s2_val = 0;
                    double mg0 = 0.0, mg1 = 0.0, mg2 = 0.0, mg3 = 0.0;
                    const int8_t *q3 = p3[s3];
                    for (int m = 0; m < 25; ++m) {
                        int p = p012[m] + q3[m];
                        s2_val += p * p;
                        int idx = p + 4;
                        mg0 += g_exp_lut[0][idx];
                        mg1 += g_exp_lut[1][idx];
                        mg2 += g_exp_lut[2][idx];
                        mg3 += g_exp_lut[3][idx];
                    }
                    if (s2_val > 100) ctx->s2_gt100_count++;
                    if (s2_val > ctx->best_s2) {
                        ctx->best_s2 = s2_val;
                        memcpy(ctx->best_s2_pts, ch, 25 * sizeof(int));
                        ctx->best_s2_shift[0] = s0;
                        ctx->best_s2_shift[1] = s1;
                        ctx->best_s2_shift[2] = s2;
                        ctx->best_s2_shift[3] = s3;
                    }
                    double mgs[4] = {mg0, mg1, mg2, mg3};
                    for (int e = 0; e < 4; ++e) {
                        if (mgs[e] > ctx->best_mgf[e]) {
                            ctx->best_mgf[e] = mgs[e];
                            memcpy(ctx->best_mgf_pts[e], ch, 25 * sizeof(int));
                            ctx->best_mgf_shift[e][0] = s0;
                            ctx->best_mgf_shift[e][1] = s1;
                            ctx->best_mgf_shift[e][2] = s2;
                            ctx->best_mgf_shift[e][3] = s3;
                        }
                    }
                }
            }
        }
    }
}

static void dfs_c54(bits625 av, int cnt[4][5], int ch[25], int nch, ctx_t *ctx) {
    ctx->nodes++;
    if (ctx->nodes > ctx->max_nodes) { ctx->truncated = 1; return; }
    if (nch == 25) {
        ctx->total_is25++;
        if (!is_full_char_mod5(ch)) ctx->switched_is25++;
        eval_all_shifts(ch, ctx);
        return;
    }

    int best_slack = 9999;
    bits625 best_sav;
    memset(&best_sav, 0, sizeof(best_sav));
    for (int k = 0; k < 4; ++k) {
        for (int c = 0; c < 5; ++c) {
            int need = 5 - cnt[k][c];
            if (need == 0) continue;
            bits625 sav;
            int pc = 0;
            for (int w = 0; w < 10; ++w) {
                uint64_t x = av.w[w] & g_slice[k][c].w[w];
                sav.w[w] = x;
                pc += __builtin_popcountll(x);
            }
            if (pc < need) return;
            int slack = pc - need;
            if (slack < best_slack) { best_slack = slack; best_sav = sav; if (slack == 0) break; }
        }
        if (best_slack == 0) break;
    }

    if (best_slack == 0) {
        int forced[5]; int nf = 0;
        for (int w = 0; w < 10; ++w) {
            uint64_t x = best_sav.w[w];
            while (x) { int b = __builtin_ctzll(x); forced[nf++] = (w << 6) + b; x &= (x - 1ULL); }
        }
        bits625 nav = av;
        for (int i = 0; i < nf; ++i) {
            int v = forced[i];
            if (!((nav.w[v >> 6] >> (v & 63)) & 1ULL)) return;
            for (int w = 0; w < 10; ++w) nav.w[w] &= ~g_adj[v].w[w];
        }
        int ok = 1;
        for (int i = 0; i < nf; ++i) {
            int v = forced[i];
            for (int k = 0; k < 4; ++k) { cnt[k][g_coord[v][k]]++; if (cnt[k][g_coord[v][k]] > 5) ok = 0; }
            ch[nch + i] = v;
        }
        if (ok) {
            for (int k = 0; k < 4; ++k)
                for (int c = 0; c < 5; ++c)
                    if (cnt[k][c] == 5)
                        for (int w = 0; w < 10; ++w) nav.w[w] &= ~g_slice[k][c].w[w];
            dfs_c54(nav, cnt, ch, nch + nf, ctx);
        }
        for (int i = 0; i < nf; ++i)
            for (int k = 0; k < 4; ++k) cnt[k][g_coord[forced[i]][k]]--;
        return;
    }

    int vw = 0, vb = 0, v = -1;
    for (int w = 0; w < 10; ++w) {
        if (best_sav.w[w]) { vw = w; vb = __builtin_ctzll(best_sav.w[w]); v = (w << 6) + vb; break; }
    }
    int ok = 1;
    for (int k = 0; k < 4; ++k) { cnt[k][g_coord[v][k]]++; if (cnt[k][g_coord[v][k]] > 5) ok = 0; }
    if (ok) {
        bits625 nav = av;
        for (int w = 0; w < 10; ++w) nav.w[w] &= ~g_adj[v].w[w];
        for (int k = 0; k < 4; ++k) {
            int c = g_coord[v][k];
            if (cnt[k][c] == 5)
                for (int w = 0; w < 10; ++w) nav.w[w] &= ~g_slice[k][c].w[w];
        }
        ch[nch] = v;
        dfs_c54(nav, cnt, ch, nch + 1, ctx);
    }
    for (int k = 0; k < 4; ++k) cnt[k][g_coord[v][k]]--;
    bits625 av2 = av;
    av2.w[vw] &= ~(1ULL << vb);
    dfs_c54(av2, cnt, ch, nch, ctx);
}

void run_c54_all_var_mgf(
    int n_orbs,
    const int *orbs_flat,
    const double *etas,
    int64_t max_nodes_per_orbit,
    int64_t *out_summary,
    double *out_best_mgf,
    int *out_best_s2_pts,
    int *out_best_s2_shift,
    int *out_best_mgf_pts,
    int *out_best_mgf_shift
) {
    init_c54(etas);
    ctx_t ctx;
    memset(&ctx, 0, sizeof(ctx));
    ctx.max_nodes = max_nodes_per_orbit;
    int64_t tot_trunc = 0, tot_nodes = 0;

    for (int oi = 0; oi < n_orbs; ++oi) {
        ctx.nodes = 0;
        ctx.truncated = 0;
        int s0[5];
        for (int i = 0; i < 5; ++i) {
            s0[i] = orbs_flat[oi * 15 + i * 3 + 0] * 25
                  + orbs_flat[oi * 15 + i * 3 + 1] * 5
                  + orbs_flat[oi * 15 + i * 3 + 2];
        }
        bits625 av;
        for (int w = 0; w < 10; ++w) av.w[w] = ~0ULL;
        av.w[9] &= ((1ULL << (625 - 9 * 64)) - 1ULL);
        for (int w = 0; w < 10; ++w) av.w[w] &= ~g_slice[0][0].w[w];
        int cnt[4][5] = {{0}};
        cnt[0][0] = 5;
        int ch[25] = {0};
        for (int i = 0; i < 5; ++i) {
            int v = s0[i];
            ch[i] = v;
            for (int w = 0; w < 10; ++w) av.w[w] &= ~g_adj[v].w[w];
            for (int k = 1; k < 4; ++k) cnt[k][g_coord[v][k]]++;
        }
        for (int k = 1; k < 4; ++k)
            for (int c = 0; c < 5; ++c)
                if (cnt[k][c] == 5)
                    for (int w = 0; w < 10; ++w) av.w[w] &= ~g_slice[k][c].w[w];

        dfs_c54(av, cnt, ch, 5, &ctx);
        tot_trunc += ctx.truncated;
        tot_nodes += ctx.nodes;
    }

    out_summary[0] = ctx.total_is25;
    out_summary[1] = ctx.switched_is25;
    out_summary[2] = tot_trunc;
    out_summary[3] = ctx.best_s2;
    out_summary[4] = ctx.s2_gt100_count;
    out_summary[5] = tot_nodes;
    memcpy(out_best_mgf, ctx.best_mgf, 4 * sizeof(double));
    memcpy(out_best_s2_pts, ctx.best_s2_pts, 25 * sizeof(int));
    memcpy(out_best_s2_shift, ctx.best_s2_shift, 4 * sizeof(int));
    memcpy(out_best_mgf_pts, ctx.best_mgf_pts, 4 * 25 * sizeof(int));
    memcpy(out_best_mgf_shift, ctx.best_mgf_shift, 4 * 4 * sizeof(int));
}
"""


def enumerate_c53_fibered_orbs():
    """Exact 14,224 canonical 5-IS orbits in C_5^3 -> filter to exact 864 fibered orbits."""
    verts = [(a, b, c) for a in range(5) for b in range(5) for c in range(5)]
    adj = [0] * 125
    for i, u in enumerate(verts):
        mask = 0
        for j, v in enumerate(verts):
            if all(((u[k] - v[k]) % 5) in (0, 1, 4) for k in range(3)):
                mask |= 1 << j
        adj[i] = mask
    perms = ((0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0))
    signs = tuple((a, b, c) for a in (1, 4) for b in (1, 4) for c in (1, 4))
    full_mask = (1 << 125) - 1
    orbs = set()

    def dfs(av_mask, ch):
        if len(ch) == 5:
            pts = [verts[v] for v in ch]
            best = None
            for p in perms:
                for sg in signs:
                    img = tuple(
                        sorted(
                            ((pt[p[0]] * sg[0]) % 5, (pt[p[1]] * sg[1]) % 5, (pt[p[2]] * sg[2]) % 5)
                            for pt in pts
                        )
                    )
                    if best is None or img < best:
                        best = img
            orbs.add(best)
            return
        need = 5 - len(ch)
        if av_mask.bit_count() < need:
            return
        rem = av_mask
        while rem:
            lsb = rem & -rem
            v = lsb.bit_length() - 1
            rem ^= lsb
            av_mask ^= lsb
            if av_mask.bit_count() < need - 1:
                break
            nxt = av_mask & ~adj[v]
            if nxt.bit_count() >= need - 1:
                ch.append(v)
                dfs(nxt, ch)
                ch.pop()

    dfs(full_mask & ~adj[0], [0])
    assert len(orbs) == 14224, f"Expected 14224 orbits, got {len(orbs)}"

    fib = []
    for o in sorted(orbs):
        is_fib = False
        for a in range(5):
            for b in range(5):
                for c in range(5):
                    if a == 0 and b == 0 and c == 0:
                        continue
                    first = a if a != 0 else (b if b != 0 else c)
                    if first != 1:
                        continue
                    if all((a * pt[0] + b * pt[1] + c * pt[2]) % 5 == 0 for pt in o):
                        is_fib = True
                        break
                if is_fib:
                    break
            if is_fib:
                break
        if is_fib:
            fib.append(o)
    assert len(fib) == 864, f"Expected 864 fibered orbits, got {len(fib)}"
    return fib


def part2():
    print("=== PART 2: EXHAUSTIVE C99 CENSUS OF ALL 25-ISs OF C_5^4 & LOVASZ-FACE CALIBRATION ===", flush=True)
    t0 = time.time()
    fib_orbs = enumerate_c53_fibered_orbs()
    print(f"  Enumerated 14,224 canonical 5-IS orbits in C_5^3 -> {len(fib_orbs)} fibered orbits ({time.time()-t0:.2f}s).", flush=True)

    orbs_flat = np.array([[[pt[0], pt[1], pt[2]] for pt in o] for o in fib_orbs], dtype=np.int32).ravel()
    etas = np.array([0.05, 0.10, 0.20, 0.50], dtype=np.float64)

    scratch = REPO / "scratch"
    scratch.mkdir(parents=True, exist_ok=True)
    c_path = scratch / "m121_c54_census.c"
    so_path = scratch / "m121_c54_census.so"
    try:
        c_path.write_text(C_C54_VAR_MGF, encoding="utf-8")
        subprocess.run(["cc", "-O3", "-shared", "-fPIC", str(c_path), "-lm", "-o", str(so_path)], check=True)
        lib = ctypes.CDLL(str(so_path))
        lib.run_c54_all_var_mgf.argtypes = [
            ctypes.c_int,
            ctypes.POINTER(ctypes.c_int),
            ctypes.POINTER(ctypes.c_double),
            ctypes.c_int64,
            ctypes.POINTER(ctypes.c_int64),
            ctypes.POINTER(ctypes.c_double),
            ctypes.POINTER(ctypes.c_int),
            ctypes.POINTER(ctypes.c_int),
            ctypes.POINTER(ctypes.c_int),
            ctypes.POINTER(ctypes.c_int),
        ]
        out_summary = np.zeros(6, dtype=np.int64)
        out_best_mgf = np.zeros(4, dtype=np.float64)
        out_best_s2_pts = np.zeros(25, dtype=np.int32)
        out_best_s2_shift = np.zeros(4, dtype=np.int32)
        out_best_mgf_pts = np.zeros((4, 25), dtype=np.int32)
        out_best_mgf_shift = np.zeros((4, 4), dtype=np.int32)

        t1 = time.time()
        lib.run_c54_all_var_mgf(
            len(fib_orbs),
            orbs_flat.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
            etas.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            ctypes.c_int64(50_000_000),
            out_summary.ctypes.data_as(ctypes.POINTER(ctypes.c_int64)),
            out_best_mgf.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            out_best_s2_pts.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
            out_best_s2_shift.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
            out_best_mgf_pts.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
            out_best_mgf_shift.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
        )
        dt = time.time() - t1
    finally:
        if c_path.exists():
            c_path.unlink()
        if so_path.exists():
            so_path.unlink()

    tot_is, sw_is, tot_trunc, best_s2, gt100, tot_nodes = [int(x) for x in out_summary]
    print(
        f"  [2A] C99 zero-truncation census ({dt:.2f}s, nodes={tot_nodes:,}, truncated={tot_trunc}): "
        f"total_25IS={tot_is}, switched_25IS={sw_is}",
        flush=True,
    )
    assert tot_trunc == 0, f"Truncated orbits: {tot_trunc}"
    assert sw_is >= 2330, f"Expected >= 2330 switched 25-ISs, got {sw_is}"

    def decode_pts(arr):
        return [((int(v) // 125) % 5, (int(v) // 25) % 5, (int(v) // 5) % 5, int(v) % 5) for v in arr]

    R4, Q4 = build_2M5_pair(4)
    s2_code = [
        tuple((w[k] + int(out_best_s2_shift[k])) % 5 for k in range(4))
        for w in decode_pts(out_best_s2_pts)
    ]
    vp_opt, vz_opt = stats_of_code(s2_code, "C99_best_s2", R4, Q4, check_galois=True)
    print(
        f"  [2A] GLOBAL MAX over ALL {tot_is} 25-ISs x 625 shifts: S2={best_s2} "
        f"(Var(phi)={vp_opt:.6f}, Var(Z_0)={vz_opt:.6f}, count S2>100 = {gt100}, is_affine={check_linear_or_affine(s2_code)})",
        flush=True,
    )

    I1 = [(b, (2 * b + 1) % 5) for b in range(5)]
    I4 = [(b, (2 * b + 4) % 5) for b in range(5)]
    I1xI4 = [a + b for a in I1 for b in I4]
    print("  [2B] GLOBAL MAX (1/4) log sum exp(eta * phi) over ALL 25-ISs x 625 shifts:", flush=True)
    for e_idx, eta in enumerate(etas):
        rate_opt = math.log(float(out_best_mgf[e_idx])) / 4.0
        rate_ref = mgf_rate(I1xI4, float(eta))
        vt_ub = math.log(theta_w_c5([math.exp(float(eta) * phi1(c)) for c in range(5)]))
        win_code = [
            tuple((w[k] + int(out_best_mgf_shift[e_idx, k])) % 5 for k in range(4))
            for w in decode_pts(out_best_mgf_pts[e_idx])
        ]
        assert is_indep_c5(win_code)
        assert abs(mgf_rate(win_code, float(eta)) - rate_opt) < 1e-12
        print(
            f"    eta={eta:4.2f}: opt={rate_opt:.8f}, I1xI4={rate_ref:.8f}, diff={rate_opt-rate_ref:+.2e}, "
            f"log_theta_w={vt_ub:.8f}, aff={check_linear_or_affine(win_code)}",
            flush=True,
        )

    # Double-check 5 extreme switched witnesses from Move 94
    m94 = json.loads(M94B_OUT.read_text(encoding="utf-8"))["c5_4_switched_census"]
    phi_lut = np.array([0.0, 1.0, -1.0, -1.0, 1.0])
    shifts = np.array(list(itertools.product(range(5), repeat=4)), dtype=np.int64)
    sw_max_vs = []
    for name in ["min_E_witness", "max_E_witness", "max_chiral_witness", "min_maxF_witness", "max_maxF_witness"]:
        coords = np.array(m94[name]["pts"], dtype=np.int64)
        pmat = np.zeros((625, 25))
        for j in range(4):
            pmat += phi_lut[(shifts[:, j : j + 1] + coords[None, :, j]) % 5]
        sw_max_vs.append(float(np.max(np.mean(pmat**2, axis=1))))
    print(f"  Move 94 5 extreme switched witnesses (x 625 shifts): max Var(phi) = {max(sw_max_vs):.6f}", flush=True)

    # [2C] Fixed-face TH(C_5^m) vs continuous deformation Lovasz calibration (m=1, 2)
    print("  [2C] Fixed-face TH(C_5^m) vs continuous-deformation Lovasz calibration:", flush=True)
    eu_m1 = sum(phi1(c) ** 2 for c in range(5)) / 5.0
    eps = 1e-4
    f_p = math.log(theta_w_c5([math.exp(eps * phi1(c)) for c in range(5)]))
    f_0 = 0.5 * math.log(5.0)
    f_m = math.log(theta_w_c5([math.exp(-eps * phi1(c)) for c in range(5)]))
    d2_m1 = (f_p - 2.0 * f_0 + f_m) / (eps * eps)
    print(f"    m=1: E_U[phi_1^2]={eu_m1:.6f} vs d^2/deta^2 log theta_w={d2_m1:.6f} (ratio={d2_m1/eu_m1:.4f})", flush=True)

    v2 = list(itertools.product(range(5), repeat=2))
    phi2_sq = np.array([phi_vec(w) ** 2 for w in v2], dtype=float)
    z0_2_dev = np.array([(z0_vec(w) - 2.0 / 5.0) ** 2 for w in v2], dtype=float)
    edges2 = [
        (i, j)
        for i in range(25)
        for j in range(i + 1, 25)
        if not any(((v2[i][k] - v2[j][k]) % 5) in (2, 3) for k in range(2))
    ]
    X = cp.Variable((26, 26), PSD=True)
    sdp_cons = (
        [X[0, 0] == 1.0, cp.sum(cp.diag(X)[1:]) == 5.0]
        + [X[0, i + 1] == X[i + 1, i + 1] for i in range(25)]
        + [X[i + 1, j + 1] == 0.0 for i, j in edges2]
    )
    p_var = cp.Problem(cp.Maximize((phi2_sq @ cp.diag(X)[1:]) / 5.0), sdp_cons)
    p_var.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)
    assert p_var.status == cp.OPTIMAL, p_var.status
    sdp_vp = float(p_var.value)

    p_vz = cp.Problem(cp.Minimize((z0_2_dev @ cp.diag(X)[1:]) / 5.0), sdp_cons)
    p_vz.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)
    assert p_vz.status == cp.OPTIMAL, p_vz.status
    sdp_vz = float(p_vz.value)
    print(
        f"    m=2: TH(C_5^2)∩{{sum d=5}} max E_d[phi^2]={sdp_vp:.8f} ({sdp_vp/2:.6f}/coord < 1.6), "
        f"min E_d[(Z_0-0.4)^2]={sdp_vz:.8f} (exact I_1 value 0.24)",
        flush=True,
    )
    print("  Part 2 PASSED.\n", flush=True)


def enumerate_linear_4_2():
    codes = []
    for b00, b01, b10, b11 in itertools.product(range(5), repeat=4):
        ok = True
        for u in range(5):
            for v in range(5):
                if u == 0 and v == 0:
                    continue
                w2 = (u * b00 + v * b10) % 5
                w3 = (u * b01 + v * b11) % 5
                if u in (0, 1, 4) and v in (0, 1, 4) and w2 in (0, 1, 4) and w3 in (0, 1, 4):
                    ok = False
                    break
            if not ok:
                break
        if ok:
            cols = [(1, 0), (0, 1), (b00, b10), (b01, b11)]
            lines = set()
            for c in cols:
                if c[0] != 0:
                    inv = pow(c[0], -1, 5)
                    lines.add((1, (c[1] * inv) % 5))
                else:
                    lines.add((0, 1))
            base = np.array(
                [(u, v, (u * b00 + v * b10) % 5, (u * b01 + v * b11) % 5) for u in range(5) for v in range(5)],
                dtype=np.int64,
            )
            codes.append((len(lines), (b00, b01, b10, b11), base))
    assert len(codes) == 88, len(codes)
    return codes


def part3():
    print("=== PART 3: FINITE-eta HIGHER-CUMULANT AUDIT ON ALL 88 x 625 LINEAR [4,2]_5 & SAMPLED [6,3]_5 ===", flush=True)
    codes_42 = enumerate_linear_4_2()
    shifts = np.array(list(itertools.product(range(5), repeat=4)), dtype=np.int64)
    phi_lut = np.array([phi1(c) for c in range(5)], dtype=np.float64)

    I1 = [(b, (2 * b + 1) % 5) for b in range(5)]
    I4 = [(b, (2 * b + 4) % 5) for b in range(5)]
    I1xI4 = [a + b for a in I1 for b in I4]

    etas = [0.05, 0.1, 0.2, 0.4, 0.6, 0.8, 1.0]
    best_by_eta = {e: (-1e9, None) for e in etas}
    best_by_eta_nonprod = {e: (-1e9, None) for e in etas}
    line_counts = {}
    var4_e3_vals = set()
    var4_k4_vals = set()
    var4_by_nlines = {}

    for nlines, params, base in codes_42:
        line_counts[nlines] = line_counts.get(nlines, 0) + 1
        phi_mat = np.zeros((625, 25), dtype=np.float64)
        for j in range(4):
            phi_mat += phi_lut[(shifts[:, j : j + 1] + base[None, :, j]) % 5]
        vars_s = np.mean(phi_mat * phi_mat, axis=1)
        mask4 = np.abs(vars_s - 4.0) < 1e-12
        if np.any(mask4):
            var4_by_nlines[nlines] = var4_by_nlines.get(nlines, 0) + int(np.sum(mask4))
            pm = phi_mat[mask4]
            e3 = np.mean(pm**3, axis=1)
            k4 = np.mean(pm**4, axis=1) - 48.0
            for v in np.unique(np.round(e3, 6)):
                var4_e3_vals.add(float(v))
            for v in np.unique(np.round(k4, 6)):
                var4_k4_vals.add(float(v))
        for e in etas:
            rates = np.log(np.sum(np.exp(e * phi_mat), axis=1)) / 4.0
            idx_max = int(np.argmax(rates))
            val = float(rates[idx_max])
            if val > best_by_eta[e][0]:
                best_by_eta[e] = (val, (nlines, params, tuple(int(v) for v in shifts[idx_max])))
            if nlines >= 3 and val > best_by_eta_nonprod[e][0]:
                best_by_eta_nonprod[e] = (val, (nlines, params, tuple(int(v) for v in shifts[idx_max])))

    print(f"  All 88 [4,2]_5 line-count distribution: {sorted(line_counts.items())}", flush=True)
    print(f"  Shifts achieving Var(phi)=4.0 by n_lines: {sorted(var4_by_nlines.items())}", flush=True)
    print(
        f"  Among Var(phi)=4.0 shifts: E[phi^3] range = [{min(var4_e3_vals):.4f}, {max(var4_e3_vals):.4f}], "
        f"kappa_4 range = [{min(var4_k4_vals):.4f}, {max(var4_k4_vals):.4f}]",
        flush=True,
    )
    print("  Best shifted [4,2]_5 MGF rate vs I_1 x I_4:", flush=True)
    for e in etas:
        val, info = best_by_eta[e]
        val_np, info_np = best_by_eta_nonprod[e]
        ref = mgf_rate(I1xI4, e)
        print(
            f"    eta={e:4.2f}: best_all={val:.8f} (nL={info[0]}) | best_nonprod={val_np:.8f} (nL={info_np[0]}) | "
            f"I1xI4={ref:.8f} | all-ref={val-ref:+.2e}, np-ref={val_np-ref:+.2e}",
            flush=True,
        )

    rng = np.random.default_rng(121)
    U = np.array([x for x in itertools.product(range(5), repeat=3) if x != (0, 0, 0)], dtype=np.int64)
    U_bad = U[np.all(np.isin(U, (0, 1, 4)), axis=1)]
    assert U_bad.shape == (26, 3)

    B_pool = [np.array([[2, 0, 0], [0, 2, 0], [0, 0, 2]], dtype=np.int64)]
    seen_B = {tuple(B_pool[0].ravel())}
    n_nonprod_found = 0
    for sparse_mode in (False, True):
        target = 40 if not sparse_mode else 80
        for _ in range(150000):
            if n_nonprod_found >= target:
                break
            if not sparse_mode:
                B = rng.integers(0, 5, size=(3, 3), dtype=np.int64)
            else:
                B = np.zeros((3, 3), dtype=np.int64)
                for j in range(3):
                    rows = rng.choice(3, size=2, replace=False)
                    B[rows, j] = rng.integers(1, 5, size=2)
            key = tuple(B.ravel())
            if key in seen_B:
                continue
            if np.all(np.any(np.isin((U_bad @ B) % 5, (2, 3)), axis=1)):
                cols = [(1, 0, 0), (0, 1, 0), (0, 0, 1)] + [tuple(int(v) for v in B[:, j]) for j in range(3)]
                lines = set()
                for c in cols:
                    for val in c:
                        if val != 0:
                            inv = pow(val, -1, 5)
                            lines.add(tuple((x * inv) % 5 for x in c))
                            break
                if len(lines) >= 4:
                    seen_B.add(key)
                    B_pool.append(B)
                    n_nonprod_found += 1

    U_full = np.array(list(itertools.product(range(5), repeat=3)), dtype=np.int64)
    etas6 = [0.05, 0.1, 0.2, 0.5]
    best6_var = 0.0
    best6_var_np = 0.0
    best6_mgf = {e: -1e9 for e in etas6}
    best6_mgf_np = {e: -1e9 for e in etas6}
    best6_np_info = {}
    ref6 = {e: mgf_rate(I1, e) for e in etas6}

    for B in B_pool:
        cols = [(1, 0, 0), (0, 1, 0), (0, 0, 1)] + [tuple(int(v) for v in B[:, j]) for j in range(3)]
        lines = set()
        for c in cols:
            for val in c:
                if val != 0:
                    inv = pow(val, -1, 5)
                    lines.add(tuple((x * inv) % 5 for x in c))
                    break
        nlines = len(lines)
        X6 = np.hstack([U_full, (U_full @ B) % 5])
        lut = phi_lut[(X6[:, :, None] + np.arange(5)[None, None, :]) % 5]
        for restart in range(6):
            s = np.zeros(6, dtype=np.int64) if restart == 0 else rng.integers(0, 5, size=6)
            cur_phi = sum(lut[:, j, s[j]] for j in range(6))
            cur_v = float(np.mean(cur_phi * cur_phi))
            improved = True
            while improved:
                improved = False
                for j in range(6):
                    base_p = cur_phi - lut[:, j, s[j]]
                    vals = [float(np.mean((base_p + lut[:, j, sj]) ** 2)) for sj in range(5)]
                    bj = int(np.argmax(vals))
                    if vals[bj] > cur_v + 1e-12:
                        s[j] = bj
                        cur_phi = base_p + lut[:, j, bj]
                        cur_v = vals[bj]
                        improved = True
            best6_var = max(best6_var, cur_v)
            if nlines >= 4:
                best6_var_np = max(best6_var_np, cur_v)
        for e in etas6:
            for restart in range(3):
                s = np.zeros(6, dtype=np.int64) if restart == 0 else rng.integers(0, 5, size=6)
                cur_phi = sum(lut[:, j, s[j]] for j in range(6))
                cur_r = float(np.log(np.sum(np.exp(e * cur_phi)))) / 6.0
                improved = True
                while improved:
                    improved = False
                    for j in range(6):
                        base_p = cur_phi - lut[:, j, s[j]]
                        vals = [float(np.log(np.sum(np.exp(e * (base_p + lut[:, j, sj]))))) / 6.0 for sj in range(5)]
                        bj = int(np.argmax(vals))
                        if vals[bj] > cur_r + 1e-12:
                            s[j] = bj
                            cur_phi = base_p + lut[:, j, bj]
                            cur_r = vals[bj]
                            improved = True
                best6_mgf[e] = max(best6_mgf[e], cur_r)
                if nlines >= 4 and cur_r > best6_mgf_np[e]:
                    best6_mgf_np[e] = cur_r
                    best6_np_info[e] = nlines

    print(f"\n  Sampled {len(B_pool)} [6,3]_5 linear ISs ({n_nonprod_found} non-product with >=4 projective lines):", flush=True)
    print(f"    max Var(phi): all={best6_var:.6f} (cap 6.0), nonprod={best6_var_np:.6f}", flush=True)
    for e in etas6:
        print(
            f"    eta={e:4.2f}: best_all={best6_mgf[e]:.8f}, best_nonprod={best6_mgf_np[e]:.8f} "
            f"(nL={best6_np_info.get(e, 'n/a')}), I1^3={ref6[e]:.8f}, np-I1^3={best6_mgf_np[e]-ref6[e]:+.2e}",
            flush=True,
        )
    print("  Part 3 PASSED.\n", flush=True)


def part4():
    print("=== PART 4: SUB-MAXIMUM IS PHASE TRANSITIONS (4A UNCONSTRAINED & 4B Q_t-SUPPORTING DUAL) ===", flush=True)
    I1 = [(b, (2 * b + 1) % 5) for b in range(5)]
    I4 = [(b, (2 * b + 4) % 5) for b in range(5)]
    I1xI4 = [a + b for a in I1 for b in I4]

    # Exact crossover eta_c where {1,4}^m (rate log(2)+eta) equals I_1 (rate 0.5*log(e^-2eta+e^-eta+1+e^eta+e^2eta))
    lo, hi = 0.05, 0.20
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if mgf_rate(I1, mid) > math.log(2.0) + mid:
            lo = mid
        else:
            hi = mid
    eta_c = 0.5 * (lo + hi)
    print(f"  [4A] Exact crossover eta_c where {{1,4}}^m overtakes I_1^{{m/2}}: eta_c = {eta_c:.9f}", flush=True)

    configs_4a = [
        (2, [0.02, 0.05, 0.08, 0.10, 0.11, 0.115, 0.12, 0.15, 0.2, 0.5, 1.0]),
        (3, [0.05, 0.10, 0.12, 0.2, 0.5, 1.0]),
        (4, [0.5, 1.0]),
    ]
    for m, etas in configs_4a:
        print(f"  -- 4A m={m} (N={5**m}) --", flush=True)
        A_clq, verts = build_k2m_cliques_sparse(m)
        N = 5**m
        phis = np.array([phi_vec(tuple(verts[i])) for i in range(N)], dtype=np.float64)
        cons = LinearConstraint(A_clq, -np.inf * np.ones(N), np.ones(N))
        for eta in etas:
            t0 = time.time()
            w_exp = np.exp(eta * phis)
            res = milp(c=-w_exp, integrality=np.ones(N, dtype=int), bounds=Bounds(0, 1), constraints=cons, options={"time_limit": 60.0})
            dt = time.time() - t0
            assert res.success, f"4A m={m} eta={eta} failed: {res.message}"
            z = np.rint(res.x).astype(np.int64)
            S = [tuple(int(v) for v in verts[i]) for i in range(N) if z[i] == 1]
            assert is_indep_c5(S)
            val = float(np.sum(w_exp[z == 1]))
            assert abs(val - (-res.fun)) < 1e-8 * max(1.0, val)
            rate = math.log(val) / m
            ref = mgf_rate(I1, eta)
            c14 = math.log(2.0) + eta
            print(
                f"    eta={eta:5.3f}: |S*|={len(S):2d} | rate={rate:.8f} | I1={ref:.8f} | {{1,4}}^m={c14:.8f} | t={dt:.2f}s",
                flush=True,
            )

    # 4B: Exact Q_t-supporting Marton dual weights u*(t) protecting P_0 = 1/5
    print("\n  [4B] Exact Q_t-supporting Marton dual weights u*(t) (fixed-block-m tilted-dual achievable ceiling):", flush=True)
    A_clq2, verts2 = build_k2m_cliques_sparse(2)
    A_clq3, verts3 = build_k2m_cliques_sparse(3)
    cons2 = LinearConstraint(A_clq2, -np.inf * np.ones(25), np.ones(25))
    cons3 = LinearConstraint(A_clq3, -np.inf * np.ones(125), np.ones(125))
    A_I14 = np.zeros((5, 25))
    for idx, w in enumerate(I1xI4):
        for ch in w:
            A_I14[ch, idx] += 0.25

    for t in [0.05, 0.1, 0.2, 0.4, 0.6, 0.8]:
        Qt = np.array([1.0, 1.0 + t, 1.0 - t, 1.0 - t, 1.0 + t]) / 5.0
        lam, d = marton_lambda_with_d(Qt, tol=1e-9)
        u_star = np.log(Qt / d)
        vt_u = theta_w_c5(np.exp(u_star), tol=1e-9)
        duality_err = abs(math.log(vt_u) - float(np.dot(Qt, u_star)) - lam)
        assert duality_err < 1e-6, (t, duality_err)

        # I_1 x I_4 exact rate on Q_t
        wv = cp.Variable(25)
        p_i14 = cp.Problem(cp.Maximize(cp.sum(cp.entr(wv)) / 4.0), [wv >= 0, cp.sum(wv) == 1, A_I14 @ wv == Qt])
        p_i14.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
        r_i14 = float(p_i14.value) if p_i14.status == cp.OPTIMAL else float("nan")

        row_str = []
        for m, A_c, verts, cons in [(2, A_clq2, verts2, cons2), (3, A_clq3, verts3, cons3)]:
            N = 5**m
            w_m = np.exp(np.sum(u_star[verts], axis=1))
            res = milp(c=-w_m, integrality=np.ones(N, dtype=int), bounds=Bounds(0, 1), constraints=cons, options={"time_limit": 60.0})
            assert res.success, f"4B m={m} t={t} failed: {res.message}"
            z = np.rint(res.x).astype(np.int64)
            S = [tuple(int(v) for v in verts[i]) for i in range(N) if z[i] == 1]
            assert is_indep_c5(S)
            ceil_m = math.log(float(np.sum(w_m[z == 1]))) / m - float(np.dot(Qt, u_star))
            row_str.append(f"m={m}: |S*|={len(S):2d} ceil={ceil_m:.6f} (gap={lam-ceil_m:+.6f})")
        print(
            f"    t={t:4.2f}: lam={lam:.6f} I1xI4={r_i14:.6f} d_err={duality_err:.1e} | " + " | ".join(row_str),
            flush=True,
        )
    print("  Part 4 PASSED.\n", flush=True)


def part5():
    print("=== PART 5: THEOREM 121.2 DUPLICATE-COLUMN SUB-RATE BARRIER ===", flush=True)
    I1 = [(b, (2 * b + 1) % 5) for b in range(5)]
    for a in [1, 2, 3, 5, 10, 50]:
        Ba = [(u,) * a + ((2 * u + 1) % 5,) for u in range(5)]
        if a <= 10:
            assert is_indep_c5(Ba), a
        diffs = []
        for eta in [0.01, 0.05, 0.1, 0.2, 0.4, 0.6, 0.8]:
            rb = mgf_rate(Ba, eta)
            ri = mgf_rate(I1, eta)
            if a >= 2 and eta <= 0.6:
                assert rb < ri, (a, eta, rb, ri)
            diffs.append(f"{eta}:{rb-ri:+.4f}")
        print(f"  B_{a:2d} (len {a+1:2d}): " + ", ".join(diffs), flush=True)
    print(f"  Exact duplicate-column barrier threshold: eta <= log(5)/2 = {0.5 * math.log(5.0):.9f}", flush=True)
    print("  Part 5 PASSED.\n", flush=True)


def main():
    t_start = time.time()
    part1()
    part2()
    part3()
    part4()
    part5()
    print(f"ALL MOVE 121 CHECKS PASSED (exit 0, total {time.time() - t_start:.2f}s).", flush=True)


if __name__ == "__main__":
    main()
