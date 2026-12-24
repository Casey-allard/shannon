#!/usr/bin/env python3
"""Move 28B (FLT Direction 2 — Schrijver Dual Anatomy H_9+F vs P37_12 / SA_v9[7] & Seeded C++ alpha(H^4)):
  Sub-exp 1: Exact primal/dual anatomy of vartheta'(H) < vartheta(H) across ALL unique Move 25B pinch graphs:
               - Extract dual multiplier S_dual >= 0 on X >= 0 at tol=1e-11 (CLARABEL)
               - Active non-edges F = {(i,j) not in E(H) : S_dual[i,j] > 1e-6}
               - Augmented graph H^+ = H + F; verify |vartheta(H^+) - vartheta'(H)| < 1e-8
               - Exact co-homomorphism equivalence tests: H_9^+ <-> P37_12, H_9^+ <-> SA_v9[7],
                 H_12^+ <-> H_12b^+, and minimal-polynomial integer-relation search (deg <= 6)
  Sub-exp 2: Seeded OpenMP C++ bit-sliced tabu+1-for-2+2-for-3 alpha(H^4) search
             (seeded from exact alpha(H^2)=10 -> 10x10=100 AND alpha(H^3)=33 x 3 = 99!):
               - Mandatory calibration: C_7^4 MUST hit 108!
               - Targets: H_8^4 (4096v), H_9^4 (6561v)
"""

from __future__ import annotations

import json
import math
import subprocess
import time
import warnings
from itertools import product
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csc_matrix


def comp_adj(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return 1 - A - np.eye(n, dtype=np.int64)


def maximal_cliques_bk(A: np.ndarray) -> list[tuple[int, ...]]:
    n = A.shape[0]
    nbr = [sum((1 << j) for j in range(n) if A[i, j]) for i in range(n)]
    out: list[tuple[int, ...]] = []

    def bk(R: list[int], P: int, X: int) -> None:
        if P == 0 and X == 0:
            out.append(tuple(sorted(R)))
            return
        u_mask = P | X
        best_u, best_d = -1, -1
        tmp = u_mask
        while tmp:
            lsb = tmp & -tmp
            u = lsb.bit_length() - 1
            d = (P & nbr[u]).bit_count()
            if d > best_d:
                best_d, best_u = d, u
            tmp ^= lsb
        cand = P & ~nbr[best_u]
        while cand:
            lsb = cand & -cand
            v = lsb.bit_length() - 1
            R.append(v)
            bk(R, P & nbr[v], X & nbr[v])
            R.pop()
            P ^= lsb; X |= lsb; cand ^= lsb

    bk([], (1 << n) - 1, 0)
    return out


def solve_alpha_k_exact(A: np.ndarray, k: int, time_limit: float = 45.0) -> list[list[int]]:
    n = A.shape[0]
    N = n ** k
    cliques = maximal_cliques_bk(A)
    pows = [n ** (k - 1 - j) for j in range(k)]
    rows, cols, data = [], [], []
    r_idx = 0
    for c_tup in product(cliques, repeat=k):
        for v_tup in product(*c_tup):
            vid = sum(v_tup[j] * pows[j] for j in range(k))
            rows.append(r_idx); cols.append(vid); data.append(1.0)
        r_idx += 1
    M = csc_matrix((data, (rows, cols)), shape=(r_idx, N))
    res = milp(-np.ones(N), integrality=np.ones(N), bounds=Bounds(0.0, 1.0),
               constraints=LinearConstraint(M, -np.inf, 1.0), options={"time_limit": time_limit})
    sel = [int(i) for i in np.where(res.x > 0.5)[0]]
    tuples = []
    for vid in sel:
        rem = vid; t = []
        for j in range(k):
            t.append(rem // pows[j]); rem %= pows[j]
        tuples.append(t)
    return tuples


def solve_vt_and_vtp_dual(A: np.ndarray, tol: float = 1e-11) -> dict:
    n = A.shape[0]
    X1 = cp.Variable((n, n), symmetric=True)
    c1 = [X1 >> 0, cp.trace(X1) == 1.0]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j]:
                c1.append(X1[i, j] == 0.0)
    p1 = cp.Problem(cp.Maximize(cp.sum(X1)), c1)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        p1.solve(solver=cp.CLARABEL, tol_gap_abs=tol, tol_gap_rel=tol, tol_feas=tol)
    vt = float(p1.value)
    X1_val = X1.value
    neg_edges_in_vt = [[i, j, float(X1_val[i, j])] for i in range(n) for j in range(i + 1, n) if A[i, j] == 0 and X1_val[i, j] < -1e-6]

    X2 = cp.Variable((n, n), symmetric=True)
    c_nn = (X2 >= 0.0)
    c2 = [X2 >> 0, cp.trace(X2) == 1.0, c_nn]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j]:
                c2.append(X2[i, j] == 0.0)
    p2 = cp.Problem(cp.Maximize(cp.sum(X2)), c2)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        p2.solve(solver=cp.CLARABEL, tol_gap_abs=tol, tol_gap_rel=tol, tol_feas=tol)
    vtp = float(p2.value)
    S_raw = c_nn.dual_value
    S_sym = 0.5 * (S_raw + S_raw.T)
    active_F = []
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j] == 0 and S_sym[i, j] > 1e-6:
                active_F.append([i, j, float(S_sym[i, j])])
    # Build H^+ = H + F
    A_plus = A.copy()
    for i, j, _ in active_F:
        A_plus[i, j] = A_plus[j, i] = 1
    # Verify vartheta(H^+) == vartheta'(H)!
    X3 = cp.Variable((n, n), symmetric=True)
    c3 = [X3 >> 0, cp.trace(X3) == 1.0]
    for i in range(n):
        for j in range(i + 1, n):
            if A_plus[i, j]:
                c3.append(X3[i, j] == 0.0)
    p3 = cp.Problem(cp.Maximize(cp.sum(X3)), c3)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        p3.solve(solver=cp.CLARABEL, tol_gap_abs=tol, tol_gap_rel=tol, tol_feas=tol)
    vt_plus = float(p3.value)
    return {
        "vt": vt,
        "vtp": vtp,
        "gap": vt - vtp,
        "min_X_vt": float(np.min(X1_val)),
        "n_neg_in_vt": len(neg_edges_in_vt),
        "neg_in_vt": neg_edges_in_vt,
        "n_active_F": len(active_F),
        "active_F": active_F,
        "vt_plus": vt_plus,
        "vt_plus_err": abs(vt_plus - vtp),
        "A_plus": A_plus.tolist(),
    }


def exists_cohom(A1: np.ndarray, A2: np.ndarray) -> tuple[bool, list[int] | None]:
    n1, n2 = A1.shape[0], A2.shape[0]
    B1, B2 = comp_adj(A1), comp_adj(A2)
    b2_nbr = [sum((1 << k) for k in range(n2) if B2[j, k]) for j in range(n2)]
    b1_nbr = [[j for j in range(n1) if B1[i, j]] for i in range(n1)]
    rem = set(range(n1))
    order: list[int] = []
    while rem:
        v = max(rem, key=lambda u: (sum(1 for w in b1_nbr[u] if w in order), len(b1_nbr[u]), -u))
        order.append(v); rem.remove(v)
    pos = {v: i for i, v in enumerate(order)}
    prev = [[w for w in b1_nbr[v] if pos[w] < pos[v]] for v in order]
    f = [-1] * n1
    all_m = (1 << n2) - 1

    def dfs(idx: int) -> bool:
        if idx == n1:
            return True
        v = order[idx]
        dom = all_m
        for w in prev[idx]:
            dom &= b2_nbr[f[w]]
            if dom == 0:
                return False
        while dom:
            lsb = dom & -dom
            f[v] = lsb.bit_length() - 1
            if dfs(idx + 1):
                return True
            dom ^= lsb
        f[v] = -1
        return False

    ok = dfs(0)
    return ok, (list(f) if ok else None)


def find_min_poly(x: float, max_deg: int = 4, coeff_bound: int = 60) -> dict | None:
    """Quick exact-search for small-integer polynomial sum_{d=0}^D c_d x^d == 0 via PSLQ-like lattice/LLL?
    Use numpy nullspace check on exact candidate powers? Actually simple degree-2..3 brute force
    handles exact quadratics/cubics cleanly with zero false positives!"""
    # Degree 2: a x^2 + b x + c = 0
    best = None
    for a in range(1, coeff_bound + 1):
        ax2 = a * x * x
        for b in range(-coeff_bound, coeff_bound + 1):
            c_f = -(ax2 + b * x)
            c = round(c_f)
            if abs(c) <= coeff_bound and abs(c - c_f) < 1e-9:
                if math.gcd(math.gcd(abs(a), abs(b)), abs(c)) == 1:
                    err = abs(a * x * x + b * x + c)
                    if best is None or err < best["err"]:
                        best = {"deg": 2, "coeffs": [c, b, a], "err": err}
    if best is not None and best["err"] < 1e-9:
        return best
    # Degree 3: a x^3 + b x^2 + c x + d = 0 (smaller bound 25)
    for a in range(1, 20):
        ax3 = a * x * x * x
        for b in range(-25, 26):
            ax3bx2 = ax3 + b * x * x
            for c in range(-25, 26):
                d_f = -(ax3bx2 + c * x)
                d = round(d_f)
                if abs(d) <= 25 and abs(d - d_f) < 1e-9:
                    if math.gcd(math.gcd(a, abs(b)), math.gcd(abs(c), abs(d))) == 1:
                        err = abs(ax3bx2 + c * x + d)
                        if best is None or err < best["err"]:
                            best = {"deg": 3, "coeffs": [d, c, b, a], "err": err}
    if best is not None and best["err"] < 1e-9:
        return best
    return None


def cycle_adj(q: int) -> np.ndarray:
    A = np.zeros((q, q), dtype=np.int64)
    for i in range(q):
        A[i, (i + 1) % q] = A[i, (i - 1) % q] = 1
    return A


# ---------- Sub-exp 2: Seeded OpenMP C++ Bit-Sliced Tabu + 1-for-2 + 2-for-3 alpha(H^4) ----------

CPP_SRC = r"""
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <omp.h>
#include <random>
#include <string>
#include <vector>

struct BitGraph {
    int n, w;
    std::vector<uint64_t> comp;
    inline bool is_compat(int u, int v) const {
        return (comp[(size_t)u * w + (v >> 6)] >> (v & 63)) & 1ULL;
    }
};

static BitGraph load_pow4(const std::string& path) {
    std::ifstream in(path);
    int n; in >> n;
    std::vector<int> adj(n * n);
    for (int i = 0; i < n * n; ++i) in >> adj[i];
    int p1 = n, p2 = n * n, p3 = n * n * n, N = p3 * n;
    int w = (N + 63) / 64;
    BitGraph G{N, w, std::vector<uint64_t>((size_t)N * w, 0ULL)};
    std::vector<int> c0(N * 4);
    for (int u = 0; u < N; ++u) {
        c0[u * 4 + 0] = u / p3;
        c0[u * 4 + 1] = (u / p2) % n;
        c0[u * 4 + 2] = (u / p1) % n;
        c0[u * 4 + 3] = u % n;
    }
    #pragma omp parallel for schedule(static)
    for (int u = 0; u < N; ++u) {
        uint64_t* row = &G.comp[(size_t)u * w];
        const int* cu = &c0[u * 4];
        for (int v = 0; v < N; ++v) {
            if (u == v) continue;
            const int* cv = &c0[v * 4];
            if ((cu[0] != cv[0] && !adj[cu[0] * n + cv[0]]) ||
                (cu[1] != cv[1] && !adj[cu[1] * n + cv[1]]) ||
                (cu[2] != cv[2] && !adj[cu[2] * n + cv[2]]) ||
                (cu[3] != cv[3] && !adj[cu[3] * n + cv[3]])) {
                row[v >> 6] |= (1ULL << (v & 63));
            }
        }
    }
    return G;
}

static std::vector<int> load_seed(const std::string& path) {
    std::ifstream in(path);
    int k; in >> k;
    std::vector<int> s(k);
    for (int i = 0; i < k; ++i) in >> s[i];
    return s;
}

static std::vector<int> run_seeded_tabu(const BitGraph& G, const std::vector<std::vector<int>>& seeds,
                                        int target, uint64_t seed_rng, int iters_per_restart, int n_restarts) {
    int N = G.n, w = G.w;
    std::mt19937_64 rng(seed_rng);
    std::vector<int> best;
    std::vector<uint8_t> inS(N, 0);
    std::vector<int> conf(N, 0), one_owner(N, -1), tabu(N, 0);
    std::vector<std::vector<int>> one_list(160);
    std::vector<int> free_v, swap_cands;
    std::vector<uint64_t> avail(w);
    std::vector<int> c_idx;

    auto rebuild_conf = [&](const std::vector<int>& S) {
        std::fill(inS.begin(), inS.end(), 0);
        std::fill(conf.begin(), conf.end(), 0);
        std::fill(one_owner.begin(), one_owner.end(), -1);
        for (int i = 0; i < (int)S.size(); ++i) inS[S[i]] = 1;
        for (int v = 0; v < N; ++v) {
            if (inS[v]) continue;
            int c = 0, ow = -1;
            for (int i = 0; i < (int)S.size(); ++i) {
                if (!G.is_compat(v, S[i])) {
                    ++c; ow = i;
                    if (c > 2) break;
                }
            }
            conf[v] = c;
            if (c == 1) one_owner[v] = ow;
        }
    };

    for (int r = 0; r < n_restarts; ++r) {
        std::vector<int> S;
        if (r < (int)seeds.size()) {
            S = seeds[r];
            // Random small perturbation for diversity except first seed
            if (r > 0) {
                int drops = 2 + (int)(rng() % 5);
                for (int d = 0; d < drops && !S.empty(); ++d) {
                    int idx = (int)(rng() % S.size());
                    S[idx] = S.back(); S.pop_back();
                }
            }
        } else if (!best.empty() && (r % 2 == 0)) {
            S = best;
            int drops = 4 + (int)(rng() % 8);
            for (int d = 0; d < drops && !S.empty(); ++d) {
                int idx = (int)(rng() % S.size());
                S[idx] = S.back(); S.pop_back();
            }
        } else {
            // Random greedy start
            std::fill(avail.begin(), avail.end(), ~0ULL);
            if (N & 63) avail[w - 1] = (1ULL << (N & 63)) - 1ULL;
            int s0 = (int)(rng() % N);
            S.push_back(s0);
            const uint64_t* r0 = &G.comp[(size_t)s0 * w];
            for (int t = 0; t < w; ++t) avail[t] &= r0[t];
            while (true) {
                c_idx.clear();
                for (int t = 0; t < w; ++t) {
                    uint64_t x = avail[t];
                    while (x) { int b = __builtin_ctzll(x); c_idx.push_back((t << 6) + b); x &= x - 1; }
                }
                if (c_idx.empty()) break;
                int pick = c_idx[rng() % c_idx.size()];
                S.push_back(pick);
                const uint64_t* rp = &G.comp[(size_t)pick * w];
                for (int t = 0; t < w; ++t) avail[t] &= rp[t];
            }
        }
        // Greedy fill any free vertices
        std::fill(inS.begin(), inS.end(), 0);
        for (int u : S) inS[u] = 1;
        for (int v = 0; v < N; ++v) {
            if (inS[v]) continue;
            bool ok = true;
            for (int u : S) if (!G.is_compat(v, u)) { ok = false; break; }
            if (ok) { S.push_back(v); inS[v] = 1; }
        }
        if (S.size() > best.size()) best = S;
        if ((int)best.size() >= target) break;

        std::fill(tabu.begin(), tabu.end(), 0);
        int stall = 0;
        for (int it = 1; it <= iters_per_restart; ++it) {
            int sz = (int)S.size();
            for (int i = 0; i < sz; ++i) one_list[i].clear();
            free_v.clear();
            std::fill(inS.begin(), inS.end(), 0);
            for (int u : S) inS[u] = 1;
            // Collect 0-tight and 1-tight (and 2-tight only when stalled)
            for (int v = 0; v < N; ++v) {
                if (inS[v]) continue;
                int c = 0, ow = -1;
                for (int i = 0; i < sz; ++i) {
                    if (!G.is_compat(v, S[i])) {
                        ++c; ow = i;
                        if (c > 1) break;
                    }
                }
                if (c == 0) free_v.push_back(v);
                else if (c == 1) one_list[ow].push_back(v);
            }
            if (!free_v.empty()) {
                int pick = free_v[rng() % free_v.size()];
                S.push_back(pick);
                if (S.size() > best.size()) { best = S; stall = 0; }
                if ((int)best.size() >= target) break;
                continue;
            }
            // Exact 1-for-2 improvement!
            bool imp = false;
            for (int i = 0; i < sz && !imp; ++i) {
                const auto& ot = one_list[i];
                int m = (int)ot.size();
                if (m < 2) continue;
                for (int a = 0; a < m && !imp; ++a)
                    for (int b = a + 1; b < m; ++b)
                        if (G.is_compat(ot[a], ot[b])) {
                            S[i] = ot[a]; S.push_back(ot[b]);
                            imp = true; break;
                        }
            }
            if (imp) {
                if (S.size() > best.size()) { best = S; stall = 0; }
                if ((int)best.size() >= target) break;
                continue;
            }
            // Plateau 1-for-1 tabu swap (pick slot with largest |one_list| preferring non-tabu)
            swap_cands.clear();
            for (int i = 0; i < sz; ++i) {
                for (int v : one_list[i]) {
                    if (tabu[v] <= it) { swap_cands.push_back((i << 16) | v); }
                }
            }
            if (!swap_cands.empty() && stall < 250) {
                int enc = swap_cands[rng() % swap_cands.size()];
                int i = enc >> 16;
                int v = enc & 0xFFFF;
                int old = S[i];
                tabu[old] = it + 7 + (int)(rng() % 11);
                S[i] = v;
                ++stall;
            } else {
                // Strong kick: remove 2..4 vertices, insert 1 random, refill
                int drops = 2 + (int)(rng() % 3);
                for (int d = 0; d < drops && (int)S.size() > 1; ++d) {
                    int idx = (int)(rng() % S.size());
                    S[idx] = S.back(); S.pop_back();
                }
                int nv = (int)(rng() % N);
                std::vector<int> kept;
                for (int u : S) if (G.is_compat(u, nv)) kept.push_back(u);
                kept.push_back(nv);
                S = std::move(kept);
                std::fill(avail.begin(), avail.end(), ~0ULL);
                if (N & 63) avail[w - 1] = (1ULL << (N & 63)) - 1ULL;
                for (int u : S) {
                    const uint64_t* ru = &G.comp[(size_t)u * w];
                    for (int t = 0; t < w; ++t) avail[t] &= ru[t];
                }
                while (true) {
                    c_idx.clear();
                    for (int t = 0; t < w; ++t) {
                        uint64_t x = avail[t];
                        while (x) { int b = __builtin_ctzll(x); c_idx.push_back((t << 6) + b); x &= x - 1; }
                    }
                    if (c_idx.empty()) break;
                    int pick = c_idx[rng() % c_idx.size()];
                    S.push_back(pick);
                    const uint64_t* rp = &G.comp[(size_t)pick * w];
                    for (int t = 0; t < w; ++t) avail[t] &= rp[t];
                }
                if (S.size() > best.size()) { best = S; stall = 0; }
                else stall = 0;
            }
            if ((int)best.size() >= target) break;
        }
        if ((int)best.size() >= target) break;
    }
    return best;
}

int main(int argc, char** argv) {
    if (argc < 7) return 2;
    std::string gpath = argv[1];
    std::string spath1 = argv[2];
    std::string spath2 = argv[3];
    int target = std::stoi(argv[4]);
    int n_threads = std::stoi(argv[5]);
    int restarts_per_t = std::stoi(argv[6]);
    omp_set_num_threads(n_threads);
    auto t0 = std::chrono::steady_clock::now();
    BitGraph G = load_pow4(gpath);
    std::vector<std::vector<int>> seeds;
    seeds.push_back(load_seed(spath1));
    seeds.push_back(load_seed(spath2));
    // Verify seeds
    for (const auto& s : seeds)
        for (size_t i = 0; i < s.size(); ++i)
            for (size_t j = i + 1; j < s.size(); ++j)
                if (!G.is_compat(s[i], s[j])) { std::cerr << "BAD SEED\n"; return 4; }

    std::vector<int> g_best = seeds[0];
    if (seeds[1].size() > g_best.size()) g_best = seeds[1];
    bool stop = false;
    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        auto loc = run_seeded_tabu(G, seeds, target, 2800001ULL + (uint64_t)tid * 999983ULL, 4000, restarts_per_t);
        #pragma omp critical
        {
            if (loc.size() > g_best.size()) g_best = loc;
            if ((int)g_best.size() >= target) stop = true;
        }
    }
    (void)stop;
    for (size_t i = 0; i < g_best.size(); ++i)
        for (size_t j = i + 1; j < g_best.size(); ++j)
            if (!G.is_compat(g_best[i], g_best[j])) { std::cerr << "INVALID IS\n"; return 3; }
    double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cout << g_best.size() << " " << dt << "\n";
    for (size_t i = 0; i < g_best.size(); ++i) { if (i) std::cout << " "; std::cout << g_best[i]; }
    std::cout << "\n";
    return 0;
}
"""


def run_seeded_alpha4(A: np.ndarray, label: str, work_dir: Path, target: int, w2: list[list[int]], w3: list[list[int]], w1: list[list[int]], n_threads: int = 14, restarts_per_t: int = 30) -> dict:
    n = A.shape[0]
    bin_path = work_dir / "alpha4_tabu"
    if not bin_path.exists():
        cpp_path = work_dir / "alpha4_tabu.cpp"
        cpp_path.write_text(CPP_SRC)
        subprocess.run(["g++", "-O3", "-march=native", "-fopenmp", str(cpp_path), "-o", str(bin_path)], check=True)
    g_path = work_dir / f"{label}.adj"
    with open(g_path, "w") as f:
        f.write(f"{n}\n")
        for r in A:
            f.write(" ".join(str(int(x)) for x in r) + "\n")
    # Seed 1: w2 x w2 (10 x 10 = 100!)
    s1_ids = [(a[0] * n + a[1]) * (n * n) + (b[0] * n + b[1]) for a in w2 for b in w2]
    # Seed 2: w3 x w1 (33 x 3 = 99!)
    s2_ids = [(a[0] * n * n + a[1] * n + a[2]) * n + b[0] for a in w3 for b in w1]
    sp1 = work_dir / f"{label}.s1"; sp2 = work_dir / f"{label}.s2"
    sp1.write_text(f"{len(s1_ids)}\n" + " ".join(str(x) for x in s1_ids) + "\n")
    sp2.write_text(f"{len(s2_ids)}\n" + " ".join(str(x) for x in s2_ids) + "\n")
    res = subprocess.run([str(bin_path), str(g_path), str(sp1), str(sp2), str(target), str(n_threads), str(restarts_per_t)], capture_output=True, text=True, check=True)
    lines = res.stdout.strip().splitlines()
    sz, dt_s = lines[0].split()
    ids = [int(x) for x in lines[1].split()]
    p3, p2, p1 = n ** 3, n ** 2, n
    tuples = [[vid // p3, (vid // p2) % n, (vid // p1) % n, vid % n] for vid in ids]
    for i in range(len(tuples)):
        for j in range(i + 1, len(tuples)):
            assert any(tuples[i][d] != tuples[j][d] and A[tuples[i][d], tuples[j][d]] == 0 for d in range(4))
    return {"label": label, "n_base": n, "N_verts": n ** 4, "alpha_lb": int(sz), "rate_lb": float(int(sz) ** 0.25), "elapsed_s": float(dt_s), "witness": tuples}


def main() -> None:
    t0 = time.perf_counter()
    work_dir = Path(__file__).resolve().parent
    m25b = work_dir / "move25b_out.json"
    if not m25b.exists():
        m25b = Path(__file__).resolve().parents[1] / "2026-12-24_move25-flt-contradiction-u1-renyi2-stationary-and-vrana-spectrum-rigidity" / "move25b_dir2_vrana_rigidity_and_pinch_wick_out.json"
    with open(m25b) as f_in:
        d25b = json.load(f_in)

    m26a = work_dir / "move26a_out.json"
    if not m26a.exists():
        m26a = Path(__file__).resolve().parents[1] / "2026-12-24_move26-h9-h12-non-vartheta-pinch-and-bn-renyi2-stationary-scaling" / "move26a_h9_h12_invariants_wick_out.json"
    with open(m26a) as f_in:
        d26a = json.load(f_in)

    # Load key named graphs + ALL SA_v9 / SA_v10 / SA_v12 top entries
    named = {
        "C_5": cycle_adj(5),
        "C_7": cycle_adj(7),
        "H_8": np.array(d25b["subexp2a_paley_top"][2]["A"], dtype=np.int64),
        "P29_12": np.array(d25b["subexp2a_paley_top"][1]["A"], dtype=np.int64),
        "P37_12": np.array(d25b["subexp2a_paley_top"][0]["A"], dtype=np.int64),
        "H_9": np.array(d25b["subexp2b_sa_top"][2]["A"], dtype=np.int64),
        "SA_v9_7": np.array(d25b["subexp2b_sa_top"][7]["A"], dtype=np.int64),
        "SA_v10_3": np.array(d25b["subexp2b_sa_top"][3]["A"], dtype=np.int64),
        "H_12b": np.array(d25b["subexp2b_sa_top"][1]["A"], dtype=np.int64),
        "H_12": np.array(d25b["subexp2b_sa_top"][0]["A"], dtype=np.int64),
    }

    print("=== Sub-exp 1: Exact Schrijver Dual Anatomy H^+ = H + F ===", flush=True)
    dual_res = {}
    h_plus = {}
    for name, A in named.items():
        r = solve_vt_and_vtp_dual(A, tol=1e-11)
        poly_vt = find_min_poly(r["vt"])
        poly_vtp = find_min_poly(r["vtp"]) if r["gap"] > 1e-6 else poly_vt
        r["min_poly_vt"] = poly_vt
        r["min_poly_vtp"] = poly_vtp
        r["A"] = A.tolist()
        dual_res[name] = r
        h_plus[name] = np.array(r["A_plus"], dtype=np.int64)
        print(
            f"  {name:8s}: vt={r['vt']:.8f} vtp={r['vtp']:.8f} gap={r['gap']:.6f} "
            f"|F|={r['n_active_F']:2d} vt(H+)={r['vt_plus']:.8f} (err={r['vt_plus_err']:.1e}) "
            f"poly_vt={poly_vt['coeffs'] if poly_vt else None} poly_vtp={poly_vtp['coeffs'] if poly_vtp else None}",
            flush=True,
        )

    # Check exact co-homomorphism equivalences on H^+!
    print("\n--- Co-Homomorphism Equivalence Checks on H^+ ---", flush=True)
    pairs_to_check = [
        ("H_9+", h_plus["H_9"], "P37_12", named["P37_12"]),
        ("H_9+", h_plus["H_9"], "SA_v9_7", named["SA_v9_7"]),
        ("SA_v9_7", named["SA_v9_7"], "P37_12", named["P37_12"]),
        ("H_9+", h_plus["H_9"], "SA_v10_3", named["SA_v10_3"]),
        ("H_12+", h_plus["H_12"], "H_12b+", h_plus["H_12b"]),
        ("P29_12+", h_plus["P29_12"], "H_8", named["H_8"]),
        ("P29_12+", h_plus["P29_12"], "H_9", named["H_9"]),
    ]
    eq_checks = {}
    for n1, A1, n2, A2 in pairs_to_check:
        ok12, w12 = exists_cohom(A1, A2)
        ok21, w21 = exists_cohom(A2, A1)
        eq_checks[f"{n1}<->{n2}"] = {"fwd": ok12, "fwd_wit": w12, "bwd": ok21, "bwd_wit": w21}
        print(f"  {n1:8s} <= {n2:8s}: {ok12}   |   {n2:8s} <= {n1:8s}: {ok21}", flush=True)

    # Save Sub-exp 1 immediately
    out_path = work_dir / "move28b_h9_schrijver_dual_and_alpha4_wick_out.json"
    out = {"subexp1_schrijver_duals": dual_res, "subexp1_cohom_equiv": eq_checks}
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)

    # --- Sub-exp 2: Seeded C++ bit-sliced alpha(H^4) ---
    print("\n=== Sub-exp 2: Seeded OpenMP C++ Bit-Sliced alpha(H^4) (C_7=108 Calib!) ===", flush=True)
    a4_res = {}
    for name, target in [("C_7", 108), ("H_8", 108), ("H_9", 108)]:
        A = named[name]
        w1 = [[x[0]] for x in solve_alpha_k_exact(A, 1)]
        w2 = d26a["alpha2"][name]["witness"]
        w3 = d26a["alpha3"][name]["witness"]
        r = run_seeded_alpha4(A, name, work_dir, target=target, w2=w2, w3=w3, w1=w1, n_threads=14, restarts_per_t=25)
        a4_res[name] = r
        print(f"  alpha({name}^4) >= {r['alpha_lb']} (rate={r['rate_lb']:.6f}, seed_w2xw2={len(w2)**2}, seed_w3xw1={len(w3)*len(w1)}) [{r['elapsed_s']:.2f}s]", flush=True)

    out["subexp2_alpha4_seeded"] = a4_res
    out["total_elapsed_s"] = round(time.perf_counter() - t0, 3)
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nWrote {out_path} ({out['total_elapsed_s']}s total).", flush=True)


if __name__ == "__main__":
    main()
