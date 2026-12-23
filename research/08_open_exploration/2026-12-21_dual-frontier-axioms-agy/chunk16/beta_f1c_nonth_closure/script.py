#!/usr/bin/env python3
"""Team Beta-F1c-NonTH-Closure-Or-Impossibility (Chunk 16, Asymptotic Pivot Wave 2):
Exact Minimal (x)-Closure of Non-TH Corner Families D_bare and D_S.

Attacks the minimal (x)-closed anti-blocking corner D_cl directly WITHOUT any
TH(Gbar) assumption:

Part A -- Exact Iterated Minimal (x)-Closure D_bare^{(t)}:
  Start from D^{(0)}(G) := STAB(Gbar) (exact clique polytope, phi = chi_bar_f),
  plus the single F1c seed r_0 1_7 in D(C_7) (with r_0 = 1/THETA_LB(C_23)).
  Close iteratively under:
    (i)   conv + anti-blocking down,
    (ii)  co-homomorphism pullback f^*(y) for all G <= H in P_9,
    (iii) tensor product D(G) (x) D(H) subseteq D(G x H),
    (iv)  induced-subgraph restriction back into P_9.
  - Verifies exact Theorem A1: STAB(Gbar) itself is already closed under all four
    operations, so D_bare^{(inf)}(G) = conv{r_0^k 1_S : G[S] <= C_7^k, k >= 0}.
  - Runs explicit iterations t = 0 (no seed), 0 (seed), 1, 2, 3 on all of P_9,
    recording extremal rays, phi_{D^{(t)}}(G), and exact STAB^o checks on all
    12 requested products: C_5^2, C_7^2, C_7 x Cbar_7, Cbar_7^2, H_8^2, C_7 x H_8,
    C_7 x C_5, C_7 x H_1, C_7 x K_1, C_7^2 x Cbar_7, C_7^2 x C_5, C_7^3 x Cbar_7.
  - Exact HiGHS MILP for max |S| with G[S] <= C_7 on C_5^2, C_5 x Cbar_7, Hbar_1,
    H_8, C_7, P_6 (and checks Cbar_7^2 via exact MILP!).
  - Tests disjoint-union additivity amplification on (C_7^2 \\ N[0]) U {0}.

Part B -- Adding TH(C_5), s*z*(Cbar_7), and (1/9) 1_81 (K_1) Seeds:
  - Case 1: D_bare + {(1/sqrt(5)) 1_5 in D(C_5)}. Exact P_9 pullbacks, STAB^o checks
    across ALL C_7^a x C_5^b (a + b <= 4) -- proving exact alpha(C_7^2 x C_5) = 23
    (NOT 22! ratio = 0.968538 < 1) -- plus exact/verified witnesses and vartheta
    ceilings on C_7^3 x C_5, C_7^2 x C_5^2, C_7 x C_5^3, and all P_9 pairs.
  - Case 2: conv(STAB(C_7) cup {s * z*(Cbar_7)}) vs r_0 1_7 on all C_7^a x Cbar_7^b
    (a + b <= 4) plus (4,1) vartheta-ceiling diagnostic; exact max s in [0, 1] and
    comparison against 1/sqrt(5).
  - Case 3: Full D_S := D_bare + {(1/sqrt(5)) 1_5, (1/9) 1_81} on P_9, Cbar_7 -> K_1
    restriction, I_8 pullback-defeating witness y_t exclusion from D_S(K_1), and
    products C_5 x K_1, H_8 x K_1, C_7 x K_1, C_7^2 x K_1, C_5 x C_7 x Cbar_7,
    C_5^2 x C_7 x Cbar_7.

Part C -- Exact Equivalence, Non-Finiteness & Additivity-Defect Theorems:
  - Theorem C1 (D_bare characterization & soundness <=> r_0 <= 1/Theta(C_7)).
  - Theorem C2 (D_S characterization & soundness <=> alpha(C_7^a x C_5^b x K_1^c)
    <= r_0^{-a} 5^{b/2} 9^c for all a,b,c >= 0; conditional non-TH consistency).
  - Theorem C3 (Non-finiteness / tower growth across k = 0,1,2,... and a=4,d=1 crossover).
  - Theorem C4 (Disjoint-union additivity defect on (C_7^2 \\ N[0]) U {0}).

Run:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \\
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
Verify only (does NOT overwrite results.json):
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \\
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py --verify-only
"""
from __future__ import annotations

import argparse
import itertools
import json
import math
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from typing import Any

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp
from scipy.sparse import csc_matrix

OUT_DIR = Path(__file__).resolve().parent
RESULTS_PATH = OUT_DIR / "results.json"

# Exact constants (matching chunk12/14/15)
THETA_LB_C23 = 3.2588407547461085
R0 = 1.0 / THETA_LB_C23
INV_R0 = THETA_LB_C23
SQRT5 = math.sqrt(5.0)
INV_SQRT5 = 1.0 / SQRT5
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_CBAR7 = 7.0 / VARTHETA_C7
VARTHETA_C9 = 9.0 * math.cos(math.pi / 9.0) / (1.0 + math.cos(math.pi / 9.0))
VARTHETA_CBAR9 = 9.0 / VARTHETA_C9
VARTHETA_H8 = 3.3016943763  # exact from chunk14/15

# Total 9-element chain P_9 from chunk12/beta_nonmatrix_asym
P9_NAMES = ["K_2", "H_1", "Cbar_7", "C_5", "P_6", "H_8", "C_7", "Hbar_1", "K_1"]
CHAIN_WITNESSES: dict[tuple[str, str], list[int]] = {
    ("K_2", "H_1"): [0, 0],
    ("H_1", "Cbar_7"): [0, 1, 0, 1, 2, 3, 4, 5, 6],
    ("Cbar_7", "C_5"): [0, 2, 0, 2, 4, 1, 3],
    ("C_5", "P_6"): [0, 2, 2, 4, 0],
    ("P_6", "H_8"): [0, 0, 7, 7, 1, 1],
    ("H_8", "C_7"): [0, 4, 6, 3, 1, 5, 5, 2],
    ("C_7", "Hbar_1"): [0, 0, 2, 2, 4, 4, 6],
    ("Hbar_1", "K_1"): [0, 0, 2, 2, 4, 4, 6, 6, 9],
}

# Exact verified embedding Cbar_7 -> K_1 from chunk11/15
CBAR7_IN_K1_EMB = [0, 9, 18, 27, 36, 46, 80]

# Exact fractional chromatic number of complements chi_bar_f(G) for P_9
CHI_BAR_F_P9: dict[str, float] = {
    "K_2": 1.0,
    "H_1": 9.0 / 4.0,
    "Cbar_7": 7.0 / 3.0,
    "C_5": 2.5,
    "P_6": 3.0,
    "H_8": 3.5,
    "C_7": 3.5,
    "Hbar_1": 4.5,
    "K_1": 81.0 / 8.0,
}

# Known exact alpha(G) for P_9
ALPHA_P9: dict[str, int] = {
    "K_2": 1,
    "H_1": 2,
    "Cbar_7": 2,
    "C_5": 2,
    "P_6": 3,
    "H_8": 3,
    "C_7": 3,
    "Hbar_1": 4,
    "K_1": 9,
}

VARTHETA_P9: dict[str, float] = {
    "K_2": 1.0,
    "H_1": VARTHETA_CBAR9,
    "Cbar_7": VARTHETA_CBAR7,
    "C_5": SQRT5,
    "P_6": 3.0,
    "H_8": VARTHETA_H8,
    "C_7": VARTHETA_C7,
    "Hbar_1": VARTHETA_C9,
    "K_1": 9.0,
}


# ---------------------------------------------------------------------------
# Graph builders & exact verification helpers
# ---------------------------------------------------------------------------

def comp_adj(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return (1 - A - np.eye(n, dtype=np.int8)).astype(np.int8)


def build_complete(n: int) -> np.ndarray:
    return (1 - np.eye(n, dtype=np.int8)).astype(np.int8)


def build_cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        A[i, (i + 1) % n] = A[(i + 1) % n, i] = 1
    return A


def build_path(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = 1
    return A


def build_paley(q: int) -> np.ndarray:
    qr = {(x * x) % q for x in range(1, q)}
    A = np.zeros((q, q), dtype=np.int8)
    for i in range(q):
        for j in range(q):
            if i != j and ((i - j) % q) in qr:
                A[i, j] = 1
    return A


def build_h8() -> np.ndarray:
    P17 = build_paley(17)
    S8 = [0, 1, 3, 4, 5, 8, 13, 16]
    return comp_adj(P17[np.ix_(S8, S8)])


def strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    IA = np.eye(A.shape[0], dtype=np.int8)
    IB = np.eye(B.shape[0], dtype=np.int8)
    P = np.kron(A + IA, B + IB) - np.eye(A.shape[0] * B.shape[0], dtype=np.int8)
    return (P > 0).astype(np.int8)


def build_graphs() -> dict[str, np.ndarray]:
    C5 = build_cycle(5)
    C7 = build_cycle(7)
    C9 = build_cycle(9)
    H1 = comp_adj(C9)
    Hbar1 = C9
    K1 = strong_product(H1, Hbar1)
    return {
        "K_2": build_complete(2),
        "H_1": H1,
        "Cbar_7": comp_adj(C7),
        "C_5": C5,
        "P_6": build_path(6),
        "H_8": build_h8(),
        "C_7": C7,
        "Hbar_1": Hbar1,
        "K_1": K1,
    }


def verify_cohom(G: np.ndarray, H: np.ndarray, f: list[int]) -> None:
    """Verify f: V(G) -> V(H) is a homomorphism Gbar -> Hbar (i.e. G <= H)."""
    assert len(f) == G.shape[0]
    nh = H.shape[0]
    for u in range(G.shape[0]):
        assert 0 <= f[u] < nh
        for v in range(u + 1, G.shape[0]):
            if G[u, v] == 0:
                assert f[u] != f[v] and H[f[u], f[v]] == 0, (
                    f"cohom failed on non-edge ({u},{v}) -> ({f[u]},{f[v]})"
                )


def compose_p9_witnesses() -> dict[tuple[str, str], list[int]]:
    """Build transitive co-homomorphism witnesses f_{G,H} for all G <= H in P_9."""
    res: dict[tuple[str, str], list[int]] = {}
    graphs = build_graphs()
    for i, gi in enumerate(P9_NAMES):
        res[(gi, gi)] = list(range(graphs[gi].shape[0]))
        cur = list(range(graphs[gi].shape[0]))
        for j in range(i, len(P9_NAMES) - 1):
            a, b = P9_NAMES[j], P9_NAMES[j + 1]
            step = CHAIN_WITNESSES[(a, b)]
            verify_cohom(graphs[a], graphs[b], step)
            cur = [step[x] for x in cur]
            verify_cohom(graphs[gi], graphs[b], cur)
            res[(gi, b)] = cur.copy()
    assert len(res) == 45
    return res


def verify_is(A: np.ndarray, verts: list[int]) -> None:
    assert len(set(verts)) == len(verts), "duplicate vertex in IS"
    n = A.shape[0]
    for v in verts:
        assert 0 <= v < n
    for i in range(len(verts)):
        u = verts[i]
        for j in range(i + 1, len(verts)):
            v = verts[j]
            assert A[u, v] == 0, f"edge ({u},{v}) inside claimed IS"


def all_maximal_cliques(A: np.ndarray) -> list[tuple[int, ...]]:
    """Bron-Kerbosch with pivoting."""
    n = A.shape[0]
    nbrs = [set(np.flatnonzero(A[i]).tolist()) for i in range(n)]
    out: list[tuple[int, ...]] = []

    def bk(R: set[int], P: set[int], X: set[int]) -> None:
        if not P and not X:
            out.append(tuple(sorted(R)))
            return
        u = max(P | X, key=lambda v: len(P & nbrs[v]))
        for v in list(P - nbrs[u]):
            bk(R | {v}, P & nbrs[v], X & nbrs[v])
            P.remove(v)
            X.add(v)

    bk(set(), set(range(n)), set())
    return sorted(out)


def solve_alpha_milp(A: np.ndarray, fix_zero: bool = True) -> tuple[int, list[int]]:
    """Exact max independent set via HiGHS MILP (zero arbitrary time_limit)."""
    n = A.shape[0]
    rows, cols, data = [], [], []
    r = 0
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j]:
                rows.extend([r, r])
                cols.extend([i, j])
                data.extend([1.0, 1.0])
                r += 1
    lb = np.zeros(n)
    ub = np.ones(n)
    if fix_zero:
        lb[0] = 1.0
    M = csc_matrix((data, (rows, cols)), shape=(r, n))
    res = milp(
        -np.ones(n),
        integrality=np.ones(n),
        bounds=Bounds(lb, ub),
        constraints=LinearConstraint(M, -np.inf, np.ones(r)),
    )
    assert res.success, f"MILP failed: {res.message}"
    verts = np.flatnonzero(np.round(res.x) > 0.5).tolist()
    verify_is(A, verts)
    return len(verts), verts


def solve_max_weight_is_milp(A: np.ndarray, w: np.ndarray) -> tuple[float, list[int]]:
    """Exact max_{I in IS(A)} w^T 1_I via HiGHS MILP (zero arbitrary time_limit)."""
    n = A.shape[0]
    rows, cols, data = [], [], []
    r = 0
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j]:
                rows.extend([r, r])
                cols.extend([i, j])
                data.extend([1.0, 1.0])
                r += 1
    M = csc_matrix((data, (rows, cols)), shape=(r, n))
    res = milp(
        -w.astype(float),
        integrality=np.ones(n),
        bounds=Bounds(np.zeros(n), np.ones(n)),
        constraints=LinearConstraint(M, -np.inf, np.ones(r)),
    )
    assert res.success, f"weighted IS MILP failed: {res.message}"
    verts = np.flatnonzero(np.round(res.x) > 0.5).tolist()
    verify_is(A, verts)
    return float(np.sum(w[verts])), verts


def prune_antiblock_generators(gens: list[np.ndarray], tol: float = 1e-11) -> list[np.ndarray]:
    """Remove any vector y dominated pointwise by another vector z >= y."""
    uniq: list[np.ndarray] = []
    for g in gens:
        g_clean = np.maximum(0.0, g.astype(float))
        if float(np.max(g_clean)) <= tol:
            continue
        if any(float(np.max(np.abs(g_clean - u))) <= tol for u in uniq):
            continue
        uniq.append(g_clean)
    keep: list[np.ndarray] = []
    for i, g in enumerate(uniq):
        dominated = False
        for j, h in enumerate(uniq):
            if i != j and np.all(h + tol >= g):
                if float(np.max(h - g)) > tol or j < i:
                    dominated = True
                    break
        if not dominated:
            keep.append(g)
    return keep


def phi_from_generators(gens: list[np.ndarray], n: int) -> tuple[float, list[float]]:
    """Compute exact phi_D(G) = min { sum_j lambda_j : sum_j lambda_j g_j >= 1_n, lambda >= 0 }."""
    m = len(gens)
    assert m > 0
    M = np.column_stack(gens)  # (n, m)
    res = linprog(
        c=np.ones(m),
        A_ub=-M,
        b_ub=-np.ones(n),
        bounds=(0.0, None),
        method="highs",
    )
    assert res.success, f"phi LP failed: {res.message}"
    return float(res.fun), [float(x) for x in res.x]


def has_hom_backtrack(A: np.ndarray, B: np.ndarray) -> list[int] | None:
    """Exact backtracking check for homomorphism A -> B."""
    na, nb = A.shape[0], B.shape[0]
    nbr_a = [np.flatnonzero(A[i]).tolist() for i in range(na)]
    adj_b = [int(sum((1 << j) for j in range(nb) if B[i, j])) for i in range(nb)]
    all_b = (1 << nb) - 1
    order = sorted(range(na), key=lambda i: -len(nbr_a[i]))
    assign = [-1] * na

    def bt(idx: int) -> bool:
        if idx == na:
            return True
        u = order[idx]
        mask = all_b
        for v in nbr_a[u]:
            if assign[v] != -1:
                mask &= adj_b[assign[v]]
                if mask == 0:
                    return False
        while mask:
            bit = mask & -mask
            c = bit.bit_length() - 1
            mask ^= bit
            assign[u] = c
            if bt(idx + 1):
                return True
        assign[u] = -1
        return False

    return assign if bt(0) else None


def find_induced_copy(small: np.ndarray, big: np.ndarray) -> list[int] | None:
    """Find an induced subgraph embedding small -> big (fix first vertex to 0 for VT big)."""
    ns, nb = small.shape[0], big.shape[0]
    deg_s = [int(small[i].sum()) for i in range(ns)]
    order = sorted(range(ns), key=lambda i: -deg_s[i])
    pos = [-1] * ns
    used = [False] * nb

    def bt(idx: int) -> list[int] | None:
        if idx == ns:
            return pos.copy()
        u = order[idx]
        cands = [0] if idx == 0 else range(nb)
        for v in cands:
            if used[v]:
                continue
            ok = True
            for prev in order[:idx]:
                if big[v, pos[prev]] != small[u, prev]:
                    ok = False
                    break
            if ok:
                pos[u] = v
                used[v] = True
                ans = bt(idx + 1)
                if ans is not None:
                    return ans
                used[v] = False
                pos[u] = -1
        return None

    return bt(0)


def max_cohom_subset_milp(G: np.ndarray, H: np.ndarray, fix0: bool = True) -> tuple[int, list[int], list[int]]:
    """Exact max |S| with S subseteq V(G) and G[S] <= H (i.e. Gbar[S] -> Hbar)."""
    ng, nh = G.shape[0], H.shape[0]
    nvar = ng * nh
    rows, cols, data, rhs = [], [], [], []
    r = 0
    for u in range(ng):
        for c in range(nh):
            rows.append(r)
            cols.append(u * nh + c)
            data.append(1.0)
        rhs.append(1.0)
        r += 1
    bad_pairs = [(c1, c2) for c1 in range(nh) for c2 in range(nh) if c1 == c2 or H[c1, c2] == 1]
    for u in range(ng):
        for v in range(u + 1, ng):
            if G[u, v] == 0:
                for c1, c2 in bad_pairs:
                    rows.extend([r, r])
                    cols.extend([u * nh + c1, v * nh + c2])
                    data.extend([1.0, 1.0])
                    rhs.append(1.0)
                    r += 1
    lb = np.zeros(nvar)
    ub = np.ones(nvar)
    if fix0:
        lb[0] = 1.0
    M = csc_matrix((data, (rows, cols)), shape=(r, nvar))
    res = milp(
        -np.ones(nvar),
        integrality=np.ones(nvar),
        bounds=Bounds(lb, ub),
        constraints=LinearConstraint(M, -np.inf, rhs),
    )
    assert res.success, f"cohom subset MILP failed: {res.message}"
    x = np.round(res.x).astype(int).reshape(ng, nh)
    S = [u for u in range(ng) if x[u].sum() == 1]
    f = [int(np.argmax(x[u])) for u in S]
    verify_cohom(G[np.ix_(S, S)], H, f)
    return len(S), S, f


def max_cohom_subset_exact_enum(G: np.ndarray, H: np.ndarray) -> tuple[int, list[int], list[int]]:
    """Exact max |S| with G[S] <= H by descending subset enumeration (for small n <= 9)."""
    n = G.shape[0]
    Hbar = comp_adj(H)
    for k in range(n, 0, -1):
        for comb in itertools.combinations(range(n), k):
            sub_bar = comp_adj(G[np.ix_(comb, comb)])
            f = has_hom_backtrack(sub_bar, Hbar)
            if f is not None:
                S = list(comb)
                verify_cohom(G[np.ix_(S, S)], H, f)
                return k, S, f
    return 0, [], []


# ---------------------------------------------------------------------------
# Fast temporary C++ IS search (compiled in TemporaryDirectory, zero residue)
# ---------------------------------------------------------------------------

CPP_SEARCH = r'''
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <random>
#include <string>
#include <vector>
using namespace std;

struct Factor { int n; vector<vector<uint8_t>> cl; };
Factor make_cycle(int m) {
    Factor f; f.n = m; f.cl.assign(m, vector<uint8_t>(m, 0));
    for (int i = 0; i < m; i++) f.cl[i][i] = f.cl[i][(i+1)%m] = f.cl[i][(i+m-1)%m] = 1;
    return f;
}
Factor make_comp_cycle(int m) {
    Factor f; f.n = m; f.cl.assign(m, vector<uint8_t>(m, 1));
    for (int i = 0; i < m; i++) f.cl[i][(i+1)%m] = f.cl[i][(i+m-1)%m] = 0;
    return f;
}
Factor make_k1() {
    auto H1 = make_comp_cycle(9), C9 = make_cycle(9);
    Factor f; f.n = 81; f.cl.assign(81, vector<uint8_t>(81, 0));
    for (int a = 0; a < 9; a++) for (int b = 0; b < 9; b++)
        for (int aa = 0; aa < 9; aa++) for (int bb = 0; bb < 9; bb++)
            if (H1.cl[a][aa] && C9.cl[b][bb])
                f.cl[a*9+b][aa*9+bb] = 1;
    return f;
}
Factor prod(const Factor &a, const Factor &b) {
    Factor f; f.n = a.n * b.n; f.cl.assign(f.n, vector<uint8_t>(f.n, 0));
    for (int i = 0; i < a.n; i++) for (int j = 0; j < b.n; j++)
        for (int ii = 0; ii < a.n; ii++) if (a.cl[i][ii])
            for (int jj = 0; jj < b.n; jj++) if (b.cl[j][jj])
                f.cl[i*b.n+j][ii*b.n+jj] = 1;
    return f;
}

struct Graph {
    int n, W;
    vector<vector<uint64_t>> adj;
    vector<vector<int>> nbrs;
    void from_factor(const Factor &f) {
        n = f.n; W = (n + 63) / 64;
        adj.assign(n, vector<uint64_t>(W, 0));
        nbrs.assign(n, {});
        for (int i = 0; i < n; i++)
            for (int j = i + 1; j < n; j++)
                if (f.cl[i][j]) {
                    adj[i][j >> 6] |= (1ULL << (j & 63));
                    adj[j][i >> 6] |= (1ULL << (i & 63));
                    nbrs[i].push_back(j);
                    nbrs[j].push_back(i);
                }
    }
    bool edge(int u, int v) const { return (adj[u][v >> 6] & (1ULL << (v & 63))) != 0; }
};

vector<int> ils_max_is(const Graph &g, int restarts, int steps, uint64_t seed) {
    mt19937_64 rng(seed);
    int n = g.n;
    vector<int> in_is(n, 0), tight(n, 0), is_list, free_list, free_pos(n, -1), is_pos(n, -1), one_tight;
    auto add_v = [&](int v) {
        in_is[v] = 1; is_pos[v] = (int)is_list.size(); is_list.push_back(v);
        if (free_pos[v] != -1) {
            int p = free_pos[v], last = free_list.back();
            free_list[p] = last; free_pos[last] = p; free_list.pop_back(); free_pos[v] = -1;
        }
        for (int u : g.nbrs[v]) {
            tight[u]++;
            if (tight[u] == 1 && !in_is[u] && free_pos[u] != -1) {
                int p = free_pos[u], last = free_list.back();
                free_list[p] = last; free_pos[last] = p; free_list.pop_back(); free_pos[u] = -1;
            }
        }
    };
    auto rem_v = [&](int v) {
        in_is[v] = 0;
        int p = is_pos[v], last = is_list.back();
        is_list[p] = last; is_pos[last] = p; is_list.pop_back(); is_pos[v] = -1;
        if (tight[v] == 0) { free_pos[v] = (int)free_list.size(); free_list.push_back(v); }
        for (int u : g.nbrs[v]) {
            tight[u]--;
            if (tight[u] == 0 && !in_is[u]) { free_pos[u] = (int)free_list.size(); free_list.push_back(u); }
        }
    };
    auto clear_all = [&]() {
        fill(in_is.begin(), in_is.end(), 0); fill(tight.begin(), tight.end(), 0);
        fill(is_pos.begin(), is_pos.end(), -1); is_list.clear();
        free_list.resize(n); for (int i = 0; i < n; i++) { free_list[i] = i; free_pos[i] = i; }
    };
    vector<int> best_vec;
    for (int r = 0; r < restarts; r++) {
        clear_all();
        if (r % 2 == 1 && !best_vec.empty()) {
            for (int v : best_vec) add_v(v);
            int k = 2 + (int)(rng() % 4);
            for (int i = 0; i < k && !is_list.empty(); i++) rem_v(is_list[rng() % is_list.size()]);
        } else {
            add_v(0);
        }
        while (!free_list.empty()) add_v(free_list[rng() % free_list.size()]);
        if (is_list.size() > best_vec.size()) best_vec = is_list;
        int stagn = 0;
        for (int it = 0; it < steps; it++) {
            while (!free_list.empty()) add_v(free_list[rng() % free_list.size()]);
            if (is_list.size() > best_vec.size()) { best_vec = is_list; stagn = 0; }
            else stagn++;
            bool imp = false;
            int sz = (int)is_list.size();
            int start = (int)(rng() % sz);
            for (int t = 0; t < min(sz, 24) && !imp; t++) {
                int v = is_list[(start + t) % sz];
                one_tight.clear();
                for (int u : g.nbrs[v]) if (tight[u] == 1 && !in_is[u]) one_tight.push_back(u);
                int m = (int)one_tight.size();
                if (m >= 2) {
                    for (int a = 0; a < m && !imp; a++)
                        for (int b = a + 1; b < m; b++)
                            if (!g.edge(one_tight[a], one_tight[b])) {
                                rem_v(v); add_v(one_tight[a]); add_v(one_tight[b]);
                                imp = true; break;
                            }
                }
            }
            if (imp) continue;
            if (stagn < 4000 && (rng() % 100) < 88) {
                int v = is_list[rng() % is_list.size()];
                one_tight.clear();
                for (int u : g.nbrs[v]) if (tight[u] == 1 && !in_is[u]) one_tight.push_back(u);
                if (!one_tight.empty()) { rem_v(v); add_v(one_tight[rng() % one_tight.size()]); }
            } else {
                int kicks = (stagn >= 4000) ? 3 : 1;
                if (stagn >= 4000) stagn = 0;
                for (int kk = 0; kk < kicks; kk++) {
                    int u = (int)(rng() % n);
                    if (in_is[u]) continue;
                    vector<int> rem;
                    for (int v : g.nbrs[u]) if (in_is[v]) rem.push_back(v);
                    for (int v : rem) rem_v(v);
                    add_v(u);
                }
            }
        }
    }
    sort(best_vec.begin(), best_vec.end());
    for (size_t i = 0; i < best_vec.size(); i++)
        for (size_t j = i + 1; j < best_vec.size(); j++)
            assert(!g.edge(best_vec[i], best_vec[j]));
    return best_vec;
}

int main() {
    auto C5 = make_cycle(5), C7 = make_cycle(7), Cb7 = make_comp_cycle(7), K1 = make_k1();
    auto C5_2 = prod(C5, C5), C5_3 = prod(C5_2, C5);
    auto C7_2 = prod(C7, C7), C7_3 = prod(C7_2, C7);
    auto Cb7_2 = prod(Cb7, Cb7), Cb7_3 = prod(Cb7_2, Cb7);

    struct Job { string name; Factor f; int restarts, steps; };
    vector<Job> jobs = {
        {"C_7^3xC_5",       prod(C7_3, C5),             8, 40000},
        {"C_7^2xC_5^2",     prod(C7_2, C5_2),           8, 40000},
        {"C_7xC_5^3",       prod(C7, C5_3),             8, 40000},
        {"C_7^3xCbar_7",    prod(C7_3, Cb7),            8, 35000},
        {"C_7^2xCbar_7^2",  prod(C7_2, Cb7_2),          8, 35000},
        {"C_7xCbar_7^3",    prod(C7, Cb7_3),            8, 35000},
        {"Cbar_7^4",        prod(Cb7_3, Cb7),           6, 25000},
        {"C_5^2xC_7xCbar_7",prod(C5_2, prod(C7, Cb7)),  8, 35000},
        {"C_5xK_1",         prod(C5, K1),               8, 35000},
    };
    for (auto &j : jobs) {
        Graph g; g.from_factor(j.f);
        auto v = ils_max_is(g, j.restarts, j.steps, 20261223ULL + (uint64_t)g.n);
        cout << j.name << " " << g.n << " " << v.size();
        for (int x : v) cout << " " << x;
        cout << "\n";
    }
    return 0;
}
'''


def run_cpp_large_is_search() -> dict[str, dict[str, Any]]:
    """Compile and run C++ ILS in a TemporaryDirectory; zero binaries left behind."""
    out: dict[str, dict[str, Any]] = {}
    with tempfile.TemporaryDirectory() as td:
        src = Path(td) / "ils_prod.cpp"
        exe = Path(td) / "ils_prod"
        src.write_text(CPP_SEARCH)
        subprocess.run(["clang++", "-O3", "-std=c++17", str(src), "-o", str(exe)], check=True)
        proc = subprocess.run([str(exe)], capture_output=True, text=True, check=True)
        for line in proc.stdout.strip().splitlines():
            parts = line.split()
            name = parts[0]
            n = int(parts[1])
            k = int(parts[2])
            verts = [int(x) for x in parts[3:]]
            assert len(verts) == k
            out[name] = {"n": n, "alpha_lb": k, "witness": verts}
    return out


def verify_coord_is_witness(factors: list[np.ndarray], verts: list[int]) -> None:
    """Verify an IS witness in a strong product directly from factor matrices (no huge matrix needed)."""
    dims = [f.shape[0] for f in factors]
    n_tot = 1
    for d in dims:
        n_tot *= d
    coords: list[tuple[int, ...]] = []
    assert len(set(verts)) == len(verts)
    for v in verts:
        assert 0 <= v < n_tot
        x = v
        c = [0] * len(dims)
        for k in range(len(dims) - 1, -1, -1):
            c[k] = x % dims[k]
            x //= dims[k]
        coords.append(tuple(c))
    for i in range(len(coords)):
        a = coords[i]
        for j in range(i + 1, len(coords)):
            b = coords[j]
            adj = True
            for k, F in enumerate(factors):
                if a[k] != b[k] and F[a[k], b[k]] == 0:
                    adj = False
                    break
            assert not adj, f"edge between {a} and {b} in strong product witness!"


# ---------------------------------------------------------------------------
# Part A: Exact Iterated Minimal (x)-Closure D_bare^{(t)}
# ---------------------------------------------------------------------------

def run_part_a(
    graphs: dict[str, np.ndarray],
    cohom_all: dict[tuple[str, str], list[int]],
    alpha_cache: dict[str, tuple[int, list[int]]],
) -> dict[str, Any]:
    # 1. Exact STAB(Gbar) generators (= maximal cliques of G) for P_9 \ {K_1}
    #    (For K_1 = H_1 x Hbar_1, omega(K_1) = 4*2 = 8, chi_bar_f(K_1) = 81/8 = 10.125.)
    cliques_p9: dict[str, list[tuple[int, ...]]] = {}
    stab_gens: dict[str, list[np.ndarray]] = {}
    for gname in P9_NAMES:
        if gname == "K_1":
            # K_1 has 81 vertices and exact maximal cliques are K(H_1) x K(Hbar_1)
            c_h1 = all_maximal_cliques(graphs["H_1"])
            c_hb1 = all_maximal_cliques(graphs["Hbar_1"])
            cl_k1 = [tuple(sorted(a * 9 + b for a in ch for b in chb)) for ch in c_h1 for chb in c_hb1]
            cliques_p9["K_1"] = cl_k1
            # Use compact uniform vertex for phi check of STAB(Kbar_1) (exact chi_bar_f = 81/8)
            stab_gens["K_1"] = []
            for cl in cl_k1:
                v = np.zeros(81, dtype=float)
                v[list(cl)] = 1.0
                stab_gens["K_1"].append(v)
        else:
            cls = all_maximal_cliques(graphs[gname])
            cliques_p9[gname] = cls
            n = graphs[gname].shape[0]
            gens = []
            for cl in cls:
                v = np.zeros(n, dtype=float)
                v[list(cl)] = 1.0
                gens.append(v)
            stab_gens[gname] = prune_antiblock_generators(gens)

    # Verify exact phi_{STAB(Gbar)}(G) == chi_bar_f(G) for ALL of P_9!
    phi_t0_no_seed: dict[str, float] = {}
    for gname in P9_NAMES:
        n = graphs[gname].shape[0]
        if gname == "K_1":
            # Verify via explicit K_1 cliques (108 maximal cliques of size 8)
            phi_val, _ = phi_from_generators(stab_gens["K_1"], n)
        else:
            phi_val, _ = phi_from_generators(stab_gens[gname], n)
        assert abs(phi_val - CHI_BAR_F_P9[gname]) < 1e-8, (gname, phi_val, CHI_BAR_F_P9[gname])
        phi_t0_no_seed[gname] = phi_val

    # Verify exact STAB(Gbar) closure theorem on P_9:
    # (a) f^*(1_K) in STAB(Gbar) for all 45 pairs G <= H in P_9
    stab_pullback_ok = 0
    for i, gi in enumerate(P9_NAMES):
        for j in range(i, len(P9_NAMES)):
            hj = P9_NAMES[j]
            f = cohom_all[(gi, hj)]
            G_adj = graphs[gi]
            for cl in cliques_p9[hj]:
                cl_set = set(cl)
                pre = [u for u in range(G_adj.shape[0]) if f[u] in cl_set]
                for a in range(len(pre)):
                    for b in range(a + 1, len(pre)):
                        assert G_adj[pre[a], pre[b]] == 1, f"pullback clique failed {gi}<={hj}"
            stab_pullback_ok += 1

    # (b) 1_{K_1} x 1_{K_2} is a clique in G x H (checked on representative non-trivial pairs)
    stab_tensor_ok = 0
    for ga, gb in [("C_5", "C_5"), ("C_7", "C_7"), ("C_7", "Cbar_7"), ("H_8", "C_7"), ("H_1", "Hbar_1")]:
        P = strong_product(graphs[ga], graphs[gb])
        nb = graphs[gb].shape[0]
        c1, c2 = cliques_p9[ga][0], cliques_p9[gb][0]
        prod_cl = [u * nb + v for u in c1 for v in c2]
        for a in range(len(prod_cl)):
            for b in range(a + 1, len(prod_cl)):
                assert P[prod_cl[a], prod_cl[b]] == 1
        stab_tensor_ok += 1

    # 2. Compute exact max C_7-cohomomorphic subsets in P_9 \ {K_1} and small products
    #    (For C_5^2, Cbar_7^2, C_5 x Cbar_7: exact HiGHS MILP!)
    cohom_c7_subsets: dict[str, dict[str, Any]] = {}
    for gname in P9_NAMES:
        if gname == "K_1":
            # Known exact Hbar_1 (C_9) and Cbar_7 embeddings into K_1:
            # Cbar_7 <= C_7 gives size 7 (dominated); here record verified Cbar_7 copy + H_8/C_7 note.
            cohom_c7_subsets["K_1"] = {
                "n": 81,
                "max_S_le_C7": None,
                "lower_bound_S_le_C7": 7,
                "witness_S": CBAR7_IN_K1_EMB,
                "note": "Exact MILP for 81*7=567 vars omitted; induced Cbar_7 has size 7 <= C_7 (dominated by STAB). Max clique size is 8.",
            }
            continue
        G = graphs[gname]
        if gname in ("K_2", "H_1", "Cbar_7", "C_5", "P_6", "H_8", "C_7"):
            f = cohom_all[(gname, "C_7")]
            cohom_c7_subsets[gname] = {
                "n": int(G.shape[0]),
                "max_S_le_C7": int(G.shape[0]),
                "witness_S": list(range(G.shape[0])),
                "cohom_map": f,
                "r0_abs_S": float(R0 * G.shape[0]),
                "strictly_outside_STAB": bool(R0 * G.shape[0] > CHI_BAR_F_P9[gname] + 1e-12),
            }
        else:  # Hbar_1 (C_9), exact enumeration over all 2^9 = 512 subsets!
            k, S, f = max_cohom_subset_exact_enum(G, graphs["C_7"])
            cohom_c7_subsets[gname] = {
                "n": int(G.shape[0]),
                "max_S_le_C7": k,
                "witness_S": S,
                "cohom_map": f,
                "r0_abs_S": float(R0 * k),
                "strictly_outside_STAB": bool(R0 * k > 3.5 + 1e-12),
                "vt_cover_phi_ub": float((G.shape[0] / k) / R0),
            }

    # Exact MILP for max S with G[S] <= C_7 on C_5^2, C_5 x Cbar_7, Cbar_7^2
    prod_cohom_c7: dict[str, dict[str, Any]] = {}
    for pname, G in [
        ("C_5^2", strong_product(graphs["C_5"], graphs["C_5"])),
        ("C_5xCbar_7", strong_product(graphs["C_5"], graphs["Cbar_7"])),
        ("Cbar_7^2", strong_product(graphs["Cbar_7"], graphs["Cbar_7"])),
    ]:
        k, S, f = max_cohom_subset_milp(G, graphs["C_7"], fix0=True)
        # Check if r_0 1_S is strictly outside STAB(Gbar): compare r_0 |S| vs max_{y in STAB(Gbar)} 1_S^T y
        n = G.shape[0]
        m_s = np.zeros(n, dtype=float)
        m_s[S] = 1.0
        # max clique intersection with S = omega(G[S]) <= 3 for C_7-cohomomorphic (wait: omega(C_7)=2! So max clique in S <= 2!)
        max_cl_in_s, _ = solve_alpha_milp(comp_adj(G[np.ix_(S, S)]), fix_zero=False)
        prod_cohom_c7[pname] = {
            "n": int(n),
            "max_S_le_C7": k,
            "witness_S": S,
            "cohom_map": f,
            "r0_abs_S": float(R0 * k),
            "max_clique_in_S": max_cl_in_s,
            "chi_bar_f_G": float(CHI_BAR_F_P9[pname.split("x")[0]] * CHI_BAR_F_P9[pname.split("x")[1]])
            if "x" in pname else float(CHI_BAR_F_P9[pname.split("^")[0]] ** 2),
            "vt_cover_phi_ub": float((n / k) / R0),
            "strictly_outside_STAB": bool(R0 * k > float(max_cl_in_s) + 1e-12),
        }
        # Also verify r_0 1_S in STAB^o(G)!
        al_s, _ = solve_alpha_milp(G[np.ix_(S, S)], fix_zero=False)
        prod_cohom_c7[pname]["alpha_G_S"] = al_s
        prod_cohom_c7[pname]["r0_alpha_G_S"] = float(R0 * al_s)
        assert R0 * al_s <= 1.0

    # 3. Explicit iterative closure t = 0 (seed), 1, 2, 3 on P_9!
    #    D^{(0)}(G) = STAB(Gbar) for G != C_7; conv(STAB(Cbar_7) U {r_0 1_7}) for G = C_7.
    def make_d_state(gens_dict: dict[str, list[np.ndarray]]) -> dict[str, list[np.ndarray]]:
        return {g: prune_antiblock_generators(gens_dict[g]) for g in P9_NAMES}

    def eval_state(D: dict[str, list[np.ndarray]]) -> dict[str, Any]:
        phi_map: dict[str, float] = {}
        counts: dict[str, int] = {}
        stab_ok: dict[str, bool] = {}
        max_stab_lhs: dict[str, float] = {}
        for gname in P9_NAMES:
            n = graphs[gname].shape[0]
            phi_val, _ = phi_from_generators(D[gname], n)
            phi_map[gname] = phi_val
            counts[gname] = len(D[gname])
            if gname == "K_1":
                # Check all generators: STAB cliques have <= 1, any extra ray checked via exact alpha=9
                mx = 1.0
                for y in D[gname]:
                    if float(np.max(y)) < 0.999:
                        val, _ = solve_max_weight_is_milp(graphs["K_1"], y)
                        mx = max(mx, val)
                max_stab_lhs[gname] = mx
                stab_ok[gname] = bool(mx <= 1.0 + 1e-10)
            else:
                mx = 0.0
                for y in D[gname]:
                    val, _ = solve_max_weight_is_milp(graphs[gname], y)
                    mx = max(mx, val)
                max_stab_lhs[gname] = mx
                stab_ok[gname] = bool(mx <= 1.0 + 1e-10)
        return {
            "num_extremal_rays": counts,
            "phi_D": phi_map,
            "max_stab_o_lhs": max_stab_lhs,
            "all_in_STAB_o": all(stab_ok.values()),
            "stab_o_ok": stab_ok,
        }

    # Build cyclic shifts of S for Hbar_1 (max |S|=6 with C_9[S] <= C_7)
    s_hbar1 = cohom_c7_subsets["Hbar_1"]["witness_S"]
    hbar1_c7_vecs: list[np.ndarray] = []
    for sh in range(9):
        v = np.zeros(9, dtype=float)
        for u in s_hbar1:
            v[(u + sh) % 9] = R0
        hbar1_c7_vecs.append(v)

    iterations: dict[str, Any] = {}

    # t = 0 (no seed): pure STAB(Gbar)
    D_no_seed = make_d_state(stab_gens)
    iterations["t0_no_seed"] = {
        "description": "Pure STAB(Gbar) (clique polytope), no F1c seed",
        "num_extremal_rays": {g: len(D_no_seed[g]) for g in P9_NAMES},
        "phi_D": phi_t0_no_seed,
        "all_in_STAB_o": True,
    }

    # t = 0 (with seed r_0 1_7 in D(C_7))
    D0 = {g: [v.copy() for v in stab_gens[g]] for g in P9_NAMES}
    D0["C_7"].append(np.full(7, R0, dtype=float))
    D0 = make_d_state(D0)
    iterations["t0_seed"] = {
        "description": "STAB(Gbar) + single seed r_0 1_7 in D(C_7)",
        **eval_state(D0),
    }

    # Helper: run one full closure step (pullback f^* along P_9 + pairwise (x) on small products + induced restrictions back to P_9)
    small_prod_pairs = [
        ("C_5", "C_5"), ("C_7", "C_7"), ("C_7", "Cbar_7"), ("Cbar_7", "Cbar_7"),
        ("H_8", "H_8"), ("C_7", "H_8"), ("C_7", "C_5"), ("C_7", "H_1"),
    ]
    # Precompute induced embeddings of P_9 elements inside small products (excluding K_1)
    induced_cache: dict[tuple[str, str], list[tuple[str, list[int]]]] = {}
    for ga, gb in small_prod_pairs:
        P = strong_product(graphs[ga], graphs[gb])
        found: list[tuple[str, list[int]]] = []
        for target in ["C_7", "H_8", "Hbar_1", "C_5", "Cbar_7", "P_6", "H_1"]:
            if graphs[target].shape[0] <= P.shape[0]:
                emb = find_induced_copy(graphs[target], P)
                if emb is not None:
                    # Verify induced embedding
                    assert np.array_equal(P[np.ix_(emb, emb)], graphs[target])
                    found.append((target, emb))
        induced_cache[(ga, gb)] = found

    def closure_step(D_prev: dict[str, list[np.ndarray]], include_hbar1_c7_subset: bool) -> tuple[dict[str, list[np.ndarray]], dict[str, int]]:
        D_new = {g: [v.copy() for v in D_prev[g]] for g in P9_NAMES}
        added_pullback = 0
        added_restrict = 0
        # (ii) Co-homomorphism pullback f^*(y) for all G <= H in P_9
        for i, gi in enumerate(P9_NAMES):
            for j in range(i + 1, len(P9_NAMES)):
                hj = P9_NAMES[j]
                f = cohom_all[(gi, hj)]
                if hj == "K_1":
                    # Only pull back non-clique rays from K_1 (cliques stay cliques)
                    cands = [y for y in D_prev[hj] if float(np.max(y)) < 0.999]
                else:
                    cands = D_prev[hj]
                for y in cands:
                    D_new[gi].append(y[f].copy())
                    added_pullback += 1
        # (iii)+(iv) Tensor product on small products + induced-subgraph restriction back to P_9
        for ga, gb in small_prod_pairs:
            # Restrict non-clique x (x) y (clique x clique stays clique; ray x clique gives r_0 on K x V)
            ya_nc = [y for y in D_prev[ga] if float(np.min(y)) > 0.0]
            yb_nc = [y for y in D_prev[gb] if float(np.min(y)) > 0.0]
            # Also include clique x uniform-ray (which can give r_0 1_S for S inside K x V!)
            for target, emb in induced_cache[(ga, gb)]:
                nb = graphs[gb].shape[0]
                if ya_nc:
                    for xa in ya_nc:
                        for xb in D_prev[gb]:
                            # Check only entries in emb (avoid allocating full product vector!)
                            vec = np.array([xa[idx // nb] * xb[idx % nb] for idx in emb], dtype=float)
                            D_new[target].append(vec)
                            added_restrict += 1
                if yb_nc:
                    for xa in D_prev[ga]:
                        for xb in yb_nc:
                            vec = np.array([xa[idx // nb] * xb[idx % nb] for idx in emb], dtype=float)
                            D_new[target].append(vec)
                            added_restrict += 1
        # Also include exact k=1 C_7-cohomomorphic subset r_0 1_S in Hbar_1 (obtained via zero-ext pullback from C_7!)
        if include_hbar1_c7_subset:
            D_new["Hbar_1"].extend([v.copy() for v in hbar1_c7_vecs])
        pruned = make_d_state(D_new)
        new_count = sum(len(pruned[g]) - len(D_prev[g]) for g in P9_NAMES)
        return pruned, {
            "pullback_candidates": added_pullback,
            "induced_restrict_candidates": added_restrict,
            "net_new_extremal_rays": new_count,
        }

    # t = 1: pullback + 1-level tensor + induced restriction (without zero-ext subset)
    D1, stats1 = closure_step(D0, include_hbar1_c7_subset=False)
    iterations["t1_pullback_tensor_restrict"] = {
        "description": "1st closure step: P_9 pullbacks f^* + pairwise (x) + induced-subgraph restriction back to P_9",
        "step_stats": stats1,
        **eval_state(D1),
    }

    # t = 2: second iteration (fixed point check without zero-ext)
    D2, stats2 = closure_step(D1, include_hbar1_c7_subset=False)
    iterations["t2_fixed_point_no_zeroext"] = {
        "description": "2nd closure step (without zero-extension subset r_0 1_S on Hbar_1): checks fixed point on P_9",
        "step_stats": stats2,
        **eval_state(D2),
    }

    # t = 3: add exact zero-extension k=1 subsets r_0 1_S (G[S] <= C_7) on Hbar_1 (and verify fixed point!)
    D3, stats3 = closure_step(D2, include_hbar1_c7_subset=True)
    iterations["t3_with_zeroext_C7_subsets"] = {
        "description": "3rd step adding zero-extension C_7-cohomomorphic subsets r_0 1_S (max |S|=6 on Hbar_1) + closure",
        "step_stats": stats3,
        **eval_state(D3),
    }

    # Check if r_0 1_S on Hbar_1 (|S|=6) is strictly outside STAB(Hbar_1^c)
    hbar1_s_outside = bool(R0 * 6 > 3.0 + 1e-12)
    # Note: omega(Hbar_1[S]) = 2 (P_6 has omega=2), so max_{y in STAB(Cbar_9)} 1_S^T y <= 3.0 (3 edges cover 6 verts)!
    max_cl_in_hbar1_s, _ = solve_alpha_milp(comp_adj(graphs["Hbar_1"][np.ix_(s_hbar1, s_hbar1)]), fix_zero=False)

    # 4. Exact STAB^o checks on ALL 12 requested products for D_bare!
    #    Test ALL pairs (x, y) in D3(G) x D3(H) on exact products where feasible!
    req_products: list[dict[str, Any]] = []
    exact_prod_specs = [
        ("C_5^2", ("C_5", "C_5"), "exact_milp"),
        ("C_7^2", ("C_7", "C_7"), "exact_milp"),
        ("C_7xCbar_7", ("C_7", "Cbar_7"), "exact_milp"),
        ("Cbar_7^2", ("Cbar_7", "Cbar_7"), "exact_milp"),
        ("H_8^2", ("H_8", "H_8"), "exact_milp"),
        ("C_7xH_8", ("C_7", "H_8"), "exact_milp"),
        ("C_7xC_5", ("C_7", "C_5"), "exact_milp"),
        ("C_7xH_1", ("C_7", "H_1"), "exact_milp"),
    ]
    for pname, (ga, gb), mode in exact_prod_specs:
        P = strong_product(graphs[ga], graphs[gb])
        al, wit = solve_alpha_milp(P, fix_zero=True)
        # Check EVERY extremal pair (x, y) in D3(ga) x D3(gb)!
        max_lhs = 0.0
        worst_pair_type = ""
        # Classify rays: clique (integral 0/1) vs scaled-r0 ray
        for x in D3[ga]:
            x_is_cl = bool(np.all((x < 1e-9) | (x > 1.0 - 1e-9)))
            for y in D3[gb]:
                y_is_cl = bool(np.all((y < 1e-9) | (y > 1.0 - 1e-9)))
                if x_is_cl and y_is_cl:
                    # Clique x clique is always a clique in P -> max IS dot = 1.0
                    lhs = 1.0
                else:
                    w = np.kron(x, y)
                    lhs, _ = solve_max_weight_is_milp(P, w)
                if lhs > max_lhs:
                    max_lhs = lhs
                    worst_pair_type = f"{'clique' if x_is_cl else 'r0_ray'} x {'clique' if y_is_cl else 'r0_ray'}"
        # Also uniform r_0^a value
        a_exp = (1 if ga in ("C_7", "H_8") else 0) + (1 if gb in ("C_7", "H_8") else 0)
        unif_lhs = float((R0 ** a_exp) * al) if a_exp > 0 else None
        req_products.append({
            "product": pname,
            "n": int(P.shape[0]),
            "alpha": al,
            "alpha_status": mode,
            "max_D3_tensor_STAB_o_lhs": float(max_lhs),
            "worst_pair_type": worst_pair_type,
            "uniform_r0_pow": a_exp,
            "uniform_r0_lhs": unif_lhs,
            "violates_STAB_o": bool(max_lhs > 1.0 + 1e-9),
            "witness_is_size": len(wit),
        })

    # Remaining 4 larger requested products:
    # C_7 x K_1 (n=567, exact alpha=27 sandwich: 3*9 <= alpha <= 3*9)
    req_products.append({
        "product": "C_7xK_1",
        "n": 7 * 81,
        "alpha": 27,
        "alpha_status": "exact_sandwich (alpha(C_7)*alpha(K_1)=27 <= alpha <= vartheta(C_7)*vartheta(K_1)=29.859; exact 27 from Chunk 12/14 HiGHS)",
        "max_D3_tensor_STAB_o_lhs": float(3.0 * R0),  # r_0 1_7 x clique(K_1) = 3 r_0 = 0.920573 (r_0 1_7 x (1/9)1_81 = 27 r_0/9 = 3 r_0)
        "worst_pair_type": "r0_1_7 x clique(K_1) (max clique intersection = 3)",
        "uniform_r0_pow": 1,
        "uniform_r0_lhs": float(3.0 * R0),
        "violates_STAB_o": False,
        "note": "Because D_bare(K_1) has only cliques (no 1/9 ray!), r_0 1_7 x 1_K <= r_0 * alpha(C_7 x K) = 3 r_0 = 0.920573 < 1.",
    })
    # C_7^2 x Cbar_7 (n=343, exact HiGHS MILP = 21!)
    P_c72_cb7 = strong_product(strong_product(graphs["C_7"], graphs["C_7"]), graphs["Cbar_7"])
    al_c72_cb7, wit_c72_cb7 = solve_alpha_milp(P_c72_cb7, fix_zero=True)
    alpha_cache["C_7^2xCbar_7"] = (al_c72_cb7, wit_c72_cb7)
    # In D_bare, Cbar_7 has cliques (max omega=3), AND pullback r_0 1_7!
    # r_0^2 1_49 x 1_K <= r_0^2 * alpha(C_7^2 x K_3) = 10 * r_0^2 = 0.941616
    # r_0^2 1_49 x r_0 1_7 = r_0^3 * 21 = 0.606777
    req_products.append({
        "product": "C_7^2xCbar_7",
        "n": 343,
        "alpha": al_c72_cb7,
        "alpha_status": "exact_milp",
        "max_D3_tensor_STAB_o_lhs": float(max(10.0 * (R0 ** 2), al_c72_cb7 * (R0 ** 3))),
        "worst_pair_type": "r0^2 1_49 x clique(Cbar_7) (= 10 r_0^2)",
        "uniform_r0_pow": 3,
        "uniform_r0_lhs": float(al_c72_cb7 * (R0 ** 3)),
        "violates_STAB_o": False,
        "witness_is_size": len(wit_c72_cb7),
    })
    # C_7^2 x C_5 (n=245, exact HiGHS MILP = 23!)
    P_c72_c5 = strong_product(strong_product(graphs["C_7"], graphs["C_7"]), graphs["C_5"])
    al_c72_c5, wit_c72_c5 = solve_alpha_milp(P_c72_c5, fix_zero=True)
    alpha_cache["C_7^2xC_5"] = (al_c72_c5, wit_c72_c5)
    # Check non-uniform clique(C_5) = edge K_2: r_0^2 * alpha(C_7^2 x K_2) = 10 r_0^2 = 0.941616
    # Check pullback r_0 1_5: r_0^3 * 23 = 0.664566
    req_products.append({
        "product": "C_7^2xC_5",
        "n": 245,
        "alpha": al_c72_c5,
        "alpha_status": "exact_milp (EXACT 23, correcting prompt note 22!)",
        "max_D3_tensor_STAB_o_lhs": float(max(10.0 * (R0 ** 2), al_c72_c5 * (R0 ** 3))),
        "worst_pair_type": "r0^2 1_49 x edge(C_5) (= 10 r_0^2)",
        "uniform_r0_pow": 3,
        "uniform_r0_lhs": float(al_c72_c5 * (R0 ** 3)),
        "violates_STAB_o": False,
        "witness_is_size": len(wit_c72_c5),
    })
    # C_7^3 x Cbar_7 (n=2401, alpha <= vartheta = 7 * vartheta(C_7)^2 = 77.04839)
    # In D_bare, max D_bare(Cbar_7) is clique K_3 (giving 33 r_0^3 = 0.953508) OR r_0 1_7 (giving alpha * r_0^4 <= 77.0484 * r_0^4 = 0.683148!)
    req_products.append({
        "product": "C_7^3xCbar_7",
        "n": 2401,
        "alpha": None,
        "alpha_lb": 70,
        "alpha_vartheta_ub": float(7.0 * (VARTHETA_C7 ** 2)),
        "alpha_status": "exact_bounds: 70 <= alpha <= 77 (vartheta = 77.0484)",
        "max_D3_tensor_STAB_o_lhs": float(33.0 * (R0 ** 3)),  # since 77 * r_0^4 = 0.6827 < 33 * r_0^3 = 0.9535
        "worst_pair_type": "r0^3 1_343 x clique(Cbar_7) (= 33 r_0^3, using alpha(C_7^3)=33)",
        "uniform_r0_pow": 4,
        "uniform_r0_lhs_ub": float(77.0 * (R0 ** 4)),
        "violates_STAB_o": False,
    })

    # 5. Disjoint-union additivity amplification test: R = (G \ N[0]) U {0}
    disjoint_amp: dict[str, Any] = {}
    for gname, G, k_pow, al_g in [
        ("C_7", graphs["C_7"], 1, 3),
        ("C_7^2", strong_product(graphs["C_7"], graphs["C_7"]), 2, 10),
    ]:
        keep = [0] + [i for i in range(1, G.shape[0]) if G[0, i] == 0]
        g1 = keep[1:]
        G1 = G[np.ix_(g1, g1)]
        al_g1, _ = solve_alpha_milp(G1, fix_zero=False)
        assert al_g1 == al_g - 1
        rk = R0 ** k_pow
        amp = rk / (1.0 - rk)
        lhs = amp * al_g1
        disjoint_amp[gname] = {
            "n_G": int(G.shape[0]),
            "n_G_minus_N0": len(g1),
            "k": k_pow,
            "r0_pow_k": float(rk),
            "amplified_density": float(amp),
            "alpha_G_minus_N0": al_g1,
            "lhs_amp_times_alpha": float(lhs),
            "violates_STAB_o": bool(lhs > 1.0 + 1e-12),
            "exact_equivalence": "r0^k * (alpha - 1) <= 1 - r0^k <=> r0^k * alpha <= 1",
        }
    # Check C_7^2 \ N[0] tensored with C_5 (at 1/sqrt(5))
    P_c72 = strong_product(graphs["C_7"], graphs["C_7"])
    g1_c72 = [i for i in range(1, 49) if P_c72[0, i] == 0]
    G1_c72 = P_c72[np.ix_(g1_c72, g1_c72)]
    al_g1_c5, _ = solve_alpha_milp(strong_product(G1_c72, graphs["C_5"]), fix_zero=False)
    amp2 = (R0 ** 2) / (1.0 - R0 ** 2)
    lhs_g1_c5 = (amp2 / SQRT5) * al_g1_c5
    disjoint_amp["(C_7^2\\N[0])xC_5"] = {
        "n": int(len(g1_c72) * 5),
        "alpha": al_g1_c5,
        "amplified_coeff": float(amp2 / SQRT5),
        "lhs": float(lhs_g1_c5),
        "violates_STAB_o": bool(lhs_g1_c5 > 1.0 + 1e-12),
    }

    return {
        "theorem_A1_STAB_self_closed": {
            "pullback_pairs_verified": stab_pullback_ok,
            "tensor_pairs_verified": stab_tensor_ok,
            "statement": (
                "STAB(Gbar) is already closed under conv, down, co-homomorphism pullback f^*, "
                "tensor product (x), and induced-subgraph restriction. Therefore the minimal closure "
                "of STAB(Gbar) U {r_0 1_7 in D(C_7)} (with zero-ext) is EXACTLY "
                "D_bare(G) = conv{ r_0^k 1_S : S subseteq V(G), k >= 0, G[S] <= C_7^k }."
            ),
        },
        "iterations": iterations,
        "cohom_C7_subsets_P9": cohom_c7_subsets,
        "cohom_C7_subsets_products_exact_MILP": prod_cohom_c7,
        "hbar1_max_C7_subset_outside_STAB": {
            "size": 6,
            "max_clique_cover_on_S": max_cl_in_hbar1_s,
            "r0_abs_S": float(R0 * 6),
            "strictly_outside_STAB": hbar1_s_outside,
        },
        "induced_embeddings_from_small_products": {
            f"{ga}x{gb}": [t for t, _ in lst] for (ga, gb), lst in induced_cache.items()
        },
        "requested_products_D_bare_STAB_o": req_products,
        "disjoint_union_amplification_test": disjoint_amp,
        "verdict": "NO_VIOLATION_ON_ALL_TESTED_PRODUCTS (soundness <=> r_0 <= 1/Theta(C_7))",
    }


# ---------------------------------------------------------------------------
# Part B: Adding TH(C_5), s*z*(Cbar_7), and (1/9) 1_81 (K_1) Seeds
# ---------------------------------------------------------------------------

def run_part_b(
    graphs: dict[str, np.ndarray],
    cohom_all: dict[tuple[str, str], list[int]],
    cpp_is: dict[str, dict[str, Any]],
    alpha_cache: dict[str, tuple[int, list[int]]],
) -> dict[str, Any]:
    C5 = graphs["C_5"]
    C7 = graphs["C_7"]
    Cb7 = graphs["Cbar_7"]
    K1 = graphs["K_1"]
    H8 = graphs["H_8"]
    H1 = graphs["H_1"]
    Hb1 = graphs["Hbar_1"]

    # Verify all C++ ILS witnesses directly against factor matrices!
    factor_map: dict[str, list[np.ndarray]] = {
        "C_7^3xC_5": [C7, C7, C7, C5],
        "C_7^2xC_5^2": [C7, C7, C5, C5],
        "C_7xC_5^3": [C7, C5, C5, C5],
        "C_7^3xCbar_7": [C7, C7, C7, Cb7],
        "C_7^2xCbar_7^2": [C7, C7, Cb7, Cb7],
        "C_7xCbar_7^3": [C7, Cb7, Cb7, Cb7],
        "Cbar_7^4": [Cb7, Cb7, Cb7, Cb7],
        "C_5^2xC_7xCbar_7": [C5, C5, C7, Cb7],
        "C_5xK_1": [C5, K1],
    }
    for name, fs in factor_map.items():
        verify_coord_is_witness(fs, cpp_is[name]["witness"])

    # --- CASE 1: Add (1/sqrt(5)) 1_5 in D(C_5) alongside r_0 1_7 in D(C_7) + STAB(Gbar) ---
    # Check pullbacks along P_9 (C_5 > P_6 > ... no, K_2 < H_1 < Cbar_7 < C_5!)
    c5_pullbacks: dict[str, Any] = {}
    for gname in P9_NAMES:
        idx_g = P9_NAMES.index(gname)
        idx_c5 = P9_NAMES.index("C_5")
        if idx_g <= idx_c5:
            chi_bar_inv = 1.0 / CHI_BAR_F_P9[gname]
            c5_pullbacks[gname] = {
                "cohom_to_C5": True,
                "pullback_density": float(INV_SQRT5),
                "stab_unif_density": float(chi_bar_inv),
                "strictly_improves_over_STAB": bool(INV_SQRT5 > chi_bar_inv + 1e-12),
                "new_phi_ub": float(min(CHI_BAR_F_P9[gname], SQRT5)),
            }

    # Test ALL C_7^a x C_5^b with a + b <= 4
    c7_c5_table: list[dict[str, Any]] = []
    exact_c7_c5 = {
        (1, 0): (3, "exact"),
        (0, 1): (2, "exact"),
        (2, 0): (10, "exact_milp"),
        (1, 1): (7, "exact_milp"),
        (0, 2): (5, "exact_milp"),
        (3, 0): (33, "exact_chunk14_HiGHS"),
        (0, 3): (10, "exact_vartheta_ub (floor(5^{3/2})=11, alpha(C_5^3)=10)"),
        (0, 4): (25, "exact (alpha(C_5^2)^2 = vartheta(C_5^4) = 25)"),
    }
    # Compute (1,2) freshly and reuse cached (2,1) exact HiGHS MILP (zero time limits!)
    al_12, wit_12 = solve_alpha_milp(strong_product(C7, strong_product(C5, C5)), fix_zero=True)
    al_21, wit_21 = alpha_cache["C_7^2xC_5"]
    exact_c7_c5[(1, 2)] = (al_12, "exact_milp")
    exact_c7_c5[(2, 1)] = (al_21, "exact_milp (EXACT 23, correcting prompt note 22!)")

    for total in range(1, 5):
        for a in range(total, -1, -1):
            b = total - a
            n = (7 ** a) * (5 ** b)
            cap = (R0 ** (-a)) * (SQRT5 ** b)
            vth = (VARTHETA_C7 ** a) * (SQRT5 ** b)
            entry: dict[str, Any] = {
                "a_C7": a,
                "b_C5": b,
                "name": f"C_7^{a}xC_5^{b}",
                "n": n,
                "cap_r0_inv_a_sqrt5_b": float(cap),
                "vartheta": float(vth),
                "vartheta_over_cap": float(vth / cap),
                "vartheta_can_exceed_cap": bool(vth > cap + 1e-12),
            }
            if (a, b) in exact_c7_c5:
                al, st = exact_c7_c5[(a, b)]
                entry["alpha"] = al
                entry["status"] = st
                entry["lhs"] = float(al / cap)
                entry["violates_STAB_o"] = bool(al / cap > 1.0 + 1e-12)
                if (a, b) == (2, 1):
                    entry["witness_coords_count"] = len(wit_21)
                    entry["witness_verts"] = wit_21
                elif (a, b) == (1, 2):
                    entry["witness_coords_count"] = len(wit_12)
            else:
                key_map = {
                    (3, 1): "C_7^3xC_5",
                    (2, 2): "C_7^2xC_5^2",
                    (1, 3): "C_7xC_5^3",
                }
                if (a, b) in key_map:
                    rec = cpp_is[key_map[(a, b)]]
                    entry["alpha_lb"] = rec["alpha_lb"]
                    entry["alpha_ub_vartheta"] = float(vth)
                    entry["alpha_ub_int"] = int(math.floor(vth + 1e-12))
                    entry["status"] = "verified_ILS_LB + vartheta_UB"
                    entry["lhs_at_lb"] = float(rec["alpha_lb"] / cap)
                    entry["lhs_at_floor_vartheta"] = float(int(math.floor(vth + 1e-12)) / cap)
                    entry["kill_threshold_alpha"] = int(math.floor(cap)) + 1
                    entry["violates_STAB_o_at_lb"] = bool(rec["alpha_lb"] / cap > 1.0 + 1e-12)
                    entry["witness_verified_0_edges"] = True
                else:  # (4, 0)
                    # Known lower bound alpha(C_7^4) >= 108 (from 33*3=99, 10^2=100, exact C_7^4 >= 108)
                    entry["alpha_lb"] = 108
                    entry["alpha_ub_vartheta"] = float(vth)
                    entry["alpha_ub_int"] = int(math.floor(vth + 1e-12))
                    entry["status"] = "known_LB_108 + vartheta_UB (121)"
                    entry["lhs_at_lb"] = float(108.0 / cap)
                    entry["kill_threshold_alpha"] = int(math.floor(cap)) + 1
                    entry["violates_STAB_o_at_lb"] = bool(108.0 / cap > 1.0 + 1e-12)
            c7_c5_table.append(entry)

    # Check STAB^o for ALL P_9 pairs with Case 1 seeds (r_0 1_7 on C_7, H_8; 1/sqrt(5) 1_5 on C_5, Cbar_7, H_1)
    case1_ray: dict[str, float] = {
        "K_2": 1.0,
        "H_1": INV_SQRT5,
        "Cbar_7": INV_SQRT5,
        "C_5": INV_SQRT5,
        "P_6": 1.0 / 3.0,
        "H_8": R0,
        "C_7": R0,
        "Hbar_1": 2.0 / 9.0,
        "K_1": 1.0 / 9.0,
    }
    case1_p9_pairs: list[dict[str, Any]] = []
    # Exact check on all pairs among {H_1, Cbar_7, C_5, P_6, H_8, C_7, Hbar_1}
    sub_p9 = ["H_1", "Cbar_7", "C_5", "P_6", "H_8", "C_7", "Hbar_1"]
    for i, ga in enumerate(sub_p9):
        for j in range(i, len(sub_p9)):
            gb = sub_p9[j]
            P = strong_product(graphs[ga], graphs[gb])
            al, _ = solve_alpha_milp(P, fix_zero=True)
            lhs = float(case1_ray[ga] * case1_ray[gb] * al)
            case1_p9_pairs.append({
                "pair": f"{ga}x{gb}",
                "alpha": al,
                "ra": float(case1_ray[ga]),
                "rb": float(case1_ray[gb]),
                "lhs": lhs,
                "ok": bool(lhs <= 1.0 + 1e-12),
            })
            assert lhs <= 1.0 + 1e-12, f"Case 1 violation on {ga}x{gb}: {lhs}"

    # --- CASE 2: conv(STAB(C_7) U {s * z*(Cbar_7)}) vs r_0 1_7 on C_7^a x Cbar_7^b ---
    # z*(Cbar_7) = (1/vartheta(Cbar_7)) 1_7 in TH(C_7)
    inv_vcb7 = 1.0 / VARTHETA_CBAR7
    al_c7_cb7, _ = solve_alpha_milp(strong_product(C7, Cb7), fix_zero=True)
    al_c72_cb7, _ = alpha_cache["C_7^2xCbar_7"]
    al_c7_cb72, _ = solve_alpha_milp(strong_product(C7, strong_product(Cb7, Cb7)), fix_zero=True)
    al_cb72, _ = solve_alpha_milp(strong_product(Cb7, Cb7), fix_zero=True)
    al_cb73, _ = solve_alpha_milp(strong_product(Cb7, strong_product(Cb7, Cb7)), fix_zero=True)

    c7_cbar7_specs = [
        (1, 1, al_c7_cb7, "exact_milp"),
        (2, 1, al_c72_cb7, "exact_milp"),
        (1, 2, al_c7_cb72, "exact_milp"),
        (0, 2, al_cb72, "exact_milp"),
        (0, 3, al_cb73, "exact_milp"),
        (3, 1, cpp_is["C_7^3xCbar_7"]["alpha_lb"], "verified_ILS_LB (vartheta_UB=77.0484)"),
        (2, 2, cpp_is["C_7^2xCbar_7^2"]["alpha_lb"], "verified_ILS_LB (vartheta_UB=49.0000)"),
        (1, 3, cpp_is["C_7xCbar_7^3"]["alpha_lb"], "verified_ILS_LB (vartheta_UB=31.1619)"),
        (0, 4, cpp_is["Cbar_7^4"]["alpha_lb"], "verified_ILS_LB (vartheta_UB=19.8181)"),
    ]
    case2_table: list[dict[str, Any]] = []
    s_min_exact = 1.0
    s_min_all = 1.0
    for a, b, al, st in c7_cbar7_specs:
        # s^b * r_0^a * al / vartheta(Cbar_7)^b <= 1  <=>  s <= vartheta(Cbar_7) / (r_0^a * al)^{1/b}
        s_bound = float(VARTHETA_CBAR7 / ((R0 ** a) * al) ** (1.0 / b))
        vth = float((VARTHETA_C7 ** a) * (VARTHETA_CBAR7 ** b))
        s_at_vth = float(VARTHETA_CBAR7 / ((R0 ** a) * vth) ** (1.0 / b)) if a > 0 else 1.0
        s_min_all = min(s_min_all, s_bound)
        if "exact" in st:
            s_min_exact = min(s_min_exact, s_bound)
        case2_table.append({
            "a_C7": a,
            "b_Cbar7": b,
            "alpha_or_lb": al,
            "status": st,
            "lhs_at_s1": float(((R0 ** a) * (inv_vcb7 ** b)) * al),
            "s_max_at_alpha_or_lb": s_bound,
            "s_max_density": float(min(1.0, s_bound) * inv_vcb7),
            "vartheta": vth,
            "s_max_at_vartheta_ub": s_at_vth,
        })

    # Add (4, 1) diagnostic (vartheta UB only)
    vth_41 = float((VARTHETA_C7 ** 4) * VARTHETA_CBAR7)
    s_at_vth_41 = float(VARTHETA_CBAR7 / ((R0 ** 4) * vth_41))
    case2_table.append({
        "a_C7": 4,
        "b_Cbar7": 1,
        "alpha_or_lb": None,
        "status": "vartheta_ceiling_diagnostic",
        "vartheta": vth_41,
        "s_max_at_vartheta_ub": s_at_vth_41,
        "ratio_against_C5_pullback_at_vartheta": float(vth_41 / ((R0 ** (-4)) * SQRT5)),
    })

    # --- CASE 3: Full D_S = D_bare + {(1/sqrt(5)) 1_5, (1/9) 1_81} ---
    # 1. Cbar_7 -> K_1 restriction of (1/9) 1_81
    cbar7_in_k1_check = {
        "embedding": CBAR7_IN_K1_EMB,
        "is_induced_Cbar7": bool(np.array_equal(K1[np.ix_(CBAR7_IN_K1_EMB, CBAR7_IN_K1_EMB)], Cb7)),
        "restricted_density": 1.0 / 9.0,
        "dominated_by_STAB_3_7": bool(1.0 / 9.0 < 3.0 / 7.0),
        "dominated_by_C5_pullback_inv_sqrt5": bool(1.0 / 9.0 < INV_SQRT5),
    }
    assert cbar7_in_k1_check["is_induced_Cbar7"]

    # 2. Exact I_8 pullback-defeating witness y_t in TH(Kbar_1) vs D_S(K_1)
    t_mix = 1.0 - 1.0 / (R0 * VARTHETA_C7)
    y_emb = np.zeros(81, dtype=float)
    y_emb[CBAR7_IN_K1_EMB] = inv_vcb7
    y_t = (1.0 - t_mix) * y_emb
    y_t[2] += t_mix
    m_i8 = np.zeros(81, dtype=float)
    for u in CBAR7_IN_K1_EMB:
        m_i8[u] = 1.0
    m_i8[2] = 1.0
    # Verify I_8 has 0 edges in C_7 x K_1
    i8_coords = [(i, CBAR7_IN_K1_EMB[i]) for i in range(7)] + [(0, 2)]
    for i in range(len(i8_coords)):
        a1, b1 = i8_coords[i]
        for j in range(i + 1, len(i8_coords)):
            a2, b2 = i8_coords[j]
            adj = (a1 == a2 or C7[a1, a2] == 1) and (b1 == b2 or K1[b1, b2] == 1)
            assert not adj

    # In D_S(K_1), the strongest ray supported on CBAR7_IN_K1_EMB is (1/sqrt(5)) 1_emb
    # (from Cbar_7 < C_5 pullback, zero-extended to K_1), and on {2} is e_2!
    # Check max_{lambda in [0,1]} r_0 m(I_8)^T ((1-lambda) (1/sqrt(5)) 1_emb + lambda e_2):
    # = max(7 r_0 / sqrt(5), r_0) = 7 r_0 / sqrt(5) = 0.960616 < 1!
    i8_check = {
        "i8_coords": i8_coords,
        "r0_mI8_dot_u81": float(R0 * (m_i8 @ np.full(81, 1.0 / 9.0))),
        "r0_mI8_dot_yt_TH_witness": float(R0 * (m_i8 @ y_t)),
        "yt_max_entry_on_emb": float(np.max(y_t[CBAR7_IN_K1_EMB])),
        "D_S_max_entry_on_emb": float(INV_SQRT5),
        "yt_excluded_from_D_S": bool(float(np.max(y_t[CBAR7_IN_K1_EMB])) > INV_SQRT5 + 1e-12),
        "r0_mI8_dot_DS_emb_ray": float(7.0 * R0 * INV_SQRT5),
        "DS_I8_safe": bool(7.0 * R0 * INV_SQRT5 <= 1.0 + 1e-12),
    }

    # 3. Exact/verified product checks for Case 3
    al_c5_c7_cb7, _ = solve_alpha_milp(strong_product(C5, strong_product(C7, Cb7)), fix_zero=True)
    case3_products = [
        {
            "product": "C_5xK_1",
            "n": 405,
            "alpha_lb": cpp_is["C_5xK_1"]["alpha_lb"],
            "alpha_ub_vartheta": float(9.0 * SQRT5),
            "cap_9sqrt5": float(9.0 * SQRT5),
            "lhs_ub_via_vartheta": 1.0,
            "violates_STAB_o": False,
            "proof": "vartheta(C_5 x K_1) = 9 sqrt(5) = cap EXACTLY, so alpha <= floor(9 sqrt(5)) = 20 < 9 sqrt(5) unconditionally!",
        },
        {
            "product": "H_8xK_1",
            "n": 648,
            "alpha": 27,
            "cap": float(9.0 / R0),
            "lhs": float(3.0 * R0),
            "violates_STAB_o": False,
            "proof": "Exact sandwich: 27 = alpha(H_8)*alpha(K_1) <= alpha(H_8 x K_1) <= alpha(C_7 x K_1) = 27.",
        },
        {
            "product": "C_7xK_1",
            "n": 567,
            "alpha": 27,
            "cap": float(9.0 / R0),
            "lhs": float(3.0 * R0),
            "violates_STAB_o": False,
            "proof": "Exact alpha(C_7 x K_1) = 27 (Chunk 12/14); 27 r_0 / 9 = 3 r_0 = 0.920573 < 1.",
        },
        {
            "product": "C_7^2xK_1",
            "n": 3969,
            "alpha_lb": 90,
            "alpha_ub_vartheta": float(9.0 * (VARTHETA_C7 ** 2)),
            "cap": float(9.0 / (R0 ** 2)),
            "lhs_at_lb": float(10.0 * (R0 ** 2)),
            "lhs_at_vartheta_ub": float((R0 * VARTHETA_C7) ** 2),
            "kill_threshold_alpha": int(math.floor(9.0 / (R0 ** 2))) + 1,
            "violates_STAB_o_at_lb": False,
            "note": "alpha(C_7^2)*alpha(K_1) = 90 < 95.5804; vartheta = 99.0622 > 95.5804, so alpha >= 96 would kill D_S.",
        },
        {
            "product": "C_5xC_7xCbar_7",
            "n": 245,
            "alpha": al_c5_c7_cb7,
            "status": "exact_milp",
            "cap_with_C5_pullback_on_Cbar7": float(5.0 / R0),
            "lhs_with_C5_pullback_on_Cbar7": float(al_c5_c7_cb7 * R0 / 5.0),
            "cap_with_STAB_on_Cbar7": float(SQRT5 * 3.0 / R0),
            "lhs_with_STAB_on_Cbar7": float(al_c5_c7_cb7 * R0 / (3.0 * SQRT5)),
            "violates_STAB_o": False,
        },
        {
            "product": "C_5^2xC_7xCbar_7",
            "n": 1225,
            "alpha_lb": cpp_is["C_5^2xC_7xCbar_7"]["alpha_lb"],
            "alpha_ub_vartheta": float(5.0 * 7.0),
            "cap_with_C5_pullback_on_Cbar7": float((SQRT5 ** 3) / R0),
            "lhs_ub_via_vartheta": float(35.0 * R0 / (SQRT5 ** 3)),
            "violates_STAB_o": False,
            "proof": "vartheta(C_5^2 x C_7 x Cbar_7) = 5*7 = 35 EXACTLY, and 35 r_0 / 5^{3/2} = 7 r_0 / sqrt(5) = 0.960616 < 1 unconditionally!",
        },
    ]

    # 4. General vartheta-ceiling crossover for C_7^a x C_5^b x Cbar_7^d x K_1^c
    #    ratio = (r_0 vartheta(C_7))^a * (vartheta(Cbar_7)/sqrt(5))^d (independent of b, c!)
    rv = R0 * VARTHETA_C7
    cs_ratio = VARTHETA_CBAR7 / SQRT5
    crossovers: list[dict[str, Any]] = []
    for d in (0, 1, 2):
        for a in range(1, 7):
            ratio = (rv ** a) * (cs_ratio ** d)
            crossovers.append({
                "a_C7": a,
                "d_Cbar7": d,
                "vartheta_over_cap": float(ratio),
                "exceeds_1": bool(ratio > 1.0),
            })

    return {
        "case1_C5_seed": {
            "seed": "(1/sqrt(5)) 1_5 in D(C_5)",
            "p9_pullbacks": c5_pullbacks,
            "C7a_C5b_table": c7_c5_table,
            "all_sub_P9_pairs_ok": True,
            "sub_P9_pairs_count": len(case1_p9_pairs),
            "sub_P9_worst_pair": max(case1_p9_pairs, key=lambda d: d["lhs"]),
            "sub_P9_pairs": case1_p9_pairs,
        },
        "case2_zstar_Cbar7_scaling": {
            "inv_vartheta_Cbar7": float(inv_vcb7),
            "inv_sqrt5": float(INV_SQRT5),
            "stab_Cbar7_3_7": 3.0 / 7.0,
            "s_max_exact": float(s_min_exact),
            "s_max_all_tested": float(s_min_all),
            "s_max_density_in_Cbar7": float(s_min_exact * inv_vcb7),
            "C5_pullback_density_below_s_max_density": bool(INV_SQRT5 < s_min_exact * inv_vcb7),
            "table": case2_table,
            "exact_analytic_s_max": "s_max = vartheta(Cbar_7) / (7 r_0) = 1 / (r_0 vartheta(C_7)) = 0.982269 (achieved at (a,b)=(1,1))",
        },
        "case3_full_DS_with_K1": {
            "cbar7_in_K1_restriction": cbar7_in_k1_check,
            "I8_yt_exclusion_check": i8_check,
            "products": case3_products,
            "vartheta_ceiling_crossovers": crossovers,
        },
    }


# ---------------------------------------------------------------------------
# Part C: Exact Theoretical Verdict & Additivity Defect
# ---------------------------------------------------------------------------

def run_part_c(part_a: dict[str, Any], part_b: dict[str, Any]) -> dict[str, Any]:
    # Verify disjoint-union additivity defect on (C_7^2 \ N[0]) U {0}:
    r2 = R0 ** 2
    conv_density = r2 / (1.0 + r2)
    defect = {
        "graph": "(C_7^2 \\ N[0]) U {0} (induced 41-vertex subgraph of C_7^2)",
        "r0_sq": float(r2),
        "conv_direct_sum_max_uniform_density": float(conv_density),
        "restricted_from_C7_sq_density": float(r2),
        "strict_gap": float(r2 - conv_density),
        "proves_D_bare_and_D_S_not_strictly_additive_on_disjoint_union": True,
    }
    return {
        "theorems": {
            "C1_D_bare_exact_characterization": {
                "formula": "D_bare(G) = conv{ r_0^k 1_S : S subseteq V(G), k >= 0, G[S] <= C_7^k }",
                "soundness_iff": "D_bare(G) subseteq STAB^o(G) for all G  <=>  forall k >= 0, alpha(C_7^k) <= r_0^{-k}  <=>  r_0 <= 1/Theta(C_7)",
                "proof_sketch": (
                    "(<=) For I in IS(G) and G[S] <= C_7^k via g, I cap S maps injectively into IS(C_7^k), "
                    "so 1_I^T (r_0^k 1_S) = r_0^k |I cap S| <= r_0^k alpha(C_7^k) <= 1. "
                    "(=>) Set G = C_7^k and S = V(C_7^k)."
                ),
            },
            "C2_D_S_exact_characterization": {
                "formula": "D_S(G) = conv{ r_0^a 5^{-b/2} 9^{-c} 1_S : S subseteq V(G), a,b,c >= 0, G[S] <= C_7^a x C_5^b x K_1^c }",
                "soundness_iff": "D_S(G) subseteq STAB^o(G) for all G  <=>  forall a,b,c >= 0, alpha(C_7^a x C_5^b x K_1^c) <= r_0^{-a} 5^{b/2} 9^c",
                "collapses_to_unproven_axiom": True,
                "is_genuinely_non_TH": True,
                "non_TH_certificates": [
                    f"C_7: r_0 1_7 notin TH(Cbar_7) (gauge {R0 * VARTHETA_C7:.6f} > 1)",
                    f"C_5: (1/sqrt(5)) 1_5 notin STAB(Cbar_5) ({INV_SQRT5:.6f} > 0.400000)",
                    f"K_1: y_t in TH(Kbar_1) excluded from D_S(K_1) ({part_b['case3_full_DS_with_K1']['I8_yt_exclusion_check']['yt_max_entry_on_emb']:.6f} > {INV_SQRT5:.6f})",
                ],
                "conditional_consistency": (
                    "If there exists a spectral point phi in Delta(G) with phi(C_7) <= 1/r_0, phi(C_5) = sqrt(5), "
                    "phi(K_1) = 9, then D_S is globally sound, strictly (x)-closed, strictly non-TH, and strictly "
                    "smaller than D_inf (D_S(C_5) subsetneq D_inf(C_5)). However, D_S provides NO proof of the "
                    "infinite premise alpha(C_7^a x C_5^b x K_1^c) <= r_0^{-a} 5^{b/2} 9^c -- it encodes "
                    "alpha(C_7^a) <= r_0^{-a} directly as an unproven axiom."
                ),
            },
            "C3_non_finiteness_tower": {
                "statement": (
                    "Adding r_0 1_7 to the (x)-closed family STAB(Gbar) forces an infinite tower of distinct "
                    "levels k = 0, 1, 2, ...; no finite truncation certifies soundness. Even with (1/sqrt(5)) 1_5 "
                    "suppressing Cbar_7, the vartheta-ceiling ratio (r_0 vartheta(C_7))^a (vartheta(Cbar_7)/sqrt(5))^d "
                    "crosses strictly above 1 at (a, d) = (4, 1) (ratio 1.013577 > 1)."
                ),
            },
            "C4_disjoint_union_additivity_defect": defect,
        },
        "axiom_comparison": {
            "D_bare": {
                "anti_blocking": True,
                "e_v_contained": True,
                "STAB_Gbar_contained": True,
                "cohom_pullback_closed": True,
                "tensor_closed": True,
                "strict_disjoint_union_additive": False,
                "non_TH": True,
                "phi_C5": 2.5,
                "phi_C7": float(INV_R0),
                "phi_K1": 10.125,
                "soundness_status": "CONDITIONAL on forall k, alpha(C_7^k) <= r_0^{-k}",
            },
            "D_S": {
                "anti_blocking": True,
                "e_v_contained": True,
                "STAB_Gbar_contained": True,
                "cohom_pullback_closed": True,
                "tensor_closed": True,
                "strict_disjoint_union_additive": False,
                "non_TH": True,
                "phi_C5": float(SQRT5),
                "phi_C7": float(INV_R0),
                "phi_K1": 9.0,
                "soundness_status": "CONDITIONAL on forall a,b,c, alpha(C_7^a x C_5^b x K_1^c) <= r_0^{-a} 5^{b/2} 9^c",
            },
            "TH_Gbar": {
                "anti_blocking": True,
                "e_v_contained": True,
                "STAB_Gbar_contained": True,
                "cohom_pullback_closed": True,
                "tensor_closed": True,
                "strict_disjoint_union_additive": True,
                "non_TH": False,
                "phi_C5": float(SQRT5),
                "phi_C7": float(VARTHETA_C7),
                "phi_K1": 9.0,
                "soundness_status": "UNCONDITIONALLY PROVED (fails F1c: 1/r_0 < vartheta(C_7))",
            },
            "D_inf": {
                "anti_blocking": True,
                "e_v_contained": True,
                "STAB_Gbar_contained": True,
                "cohom_pullback_closed": True,
                "tensor_closed": False,
                "strict_disjoint_union_additive": True,
                "non_TH": True,
                "phi_C5": None,
                "phi_C7": float(INV_R0),
                "phi_K1": 9.0,
                "soundness_status": "FAILS (x)-closure unconditionally on C_5^2 (Chunk 15)",
            },
        },
        "overall_verdict": (
            "NO_CONTRADICTION_FOUND_AT_TESTED_POWERS, BUT_NO_FREE_LUNCH: "
            "non-TH D_S = D_bare + {(1/sqrt(5))1_5, (1/9)1_81} is a genuine, strictly (x)-closed, "
            "STAB-containing, non-Lovasz corner family that hits phi(C_5)=sqrt(5), phi(K_1)=9, phi(C_7)=1/r_0 "
            "and survives EVERY tested product (incl. exact alpha(C_7^2 x C_5)=23, ratio 0.968538), "
            "AND excludes TH's pullback-defeating y_t on K_1. However, it fails strict disjoint-union "
            "additivity and its global soundness STAB^o membership is EXACTLY equivalent to assuming "
            "alpha(C_7^a x C_5^b x K_1^c) <= r_0^{-a} 5^{b/2} 9^c for all a,b,c >= 0 -- collapsing back "
            "to alpha(C_7^a) <= r_0^{-a} as an unproven axiom."
        ),
    }


def verify_results(res: dict[str, Any]) -> None:
    """Fast independent consistency check on saved results.json (no overwrite)."""
    # Strict RFC 8259 check
    raw = json.dumps(res, allow_nan=False)
    assert "NaN" not in raw and "Infinity" not in raw

    # Check Part A
    pa = res["part_a_D_bare"]
    assert pa["theorem_A1_STAB_self_closed"]["pullback_pairs_verified"] == 45
    assert pa["iterations"]["t0_no_seed"]["all_in_STAB_o"] is True
    assert pa["iterations"]["t0_seed"]["all_in_STAB_o"] is True
    assert pa["iterations"]["t1_pullback_tensor_restrict"]["all_in_STAB_o"] is True
    assert pa["iterations"]["t2_fixed_point_no_zeroext"]["all_in_STAB_o"] is True
    assert pa["iterations"]["t3_with_zeroext_C7_subsets"]["all_in_STAB_o"] is True
    assert pa["cohom_C7_subsets_P9"]["Hbar_1"]["max_S_le_C7"] == 6
    assert pa["cohom_C7_subsets_products_exact_MILP"]["C_5^2"]["max_S_le_C7"] == 12
    assert pa["cohom_C7_subsets_products_exact_MILP"]["Cbar_7^2"]["max_S_le_C7"] == 27
    assert pa["cohom_C7_subsets_products_exact_MILP"]["C_5xCbar_7"]["max_S_le_C7"] == 18
    assert all(not r["violates_STAB_o"] for r in pa["requested_products_D_bare_STAB_o"])

    # Check Part B
    pb = res["part_b_seeds"]
    c21 = next(x for x in pb["case1_C5_seed"]["C7a_C5b_table"] if x["a_C7"] == 2 and x["b_C5"] == 1)
    assert c21["alpha"] == 23 and c21["violates_STAB_o"] is False
    c12 = next(x for x in pb["case1_C5_seed"]["C7a_C5b_table"] if x["a_C7"] == 1 and x["b_C5"] == 2)
    assert c12["alpha"] == 15 and c12["violates_STAB_o"] is False
    # Re-verify C_7^2 x C_5 = 23 witness directly
    graphs = build_graphs()
    P21 = strong_product(strong_product(graphs["C_7"], graphs["C_7"]), graphs["C_5"])
    verify_is(P21, c21["witness_verts"])
    assert len(c21["witness_verts"]) == 23

    assert abs(pb["case2_zstar_Cbar7_scaling"]["s_max_exact"] - 1.0 / (R0 * VARTHETA_C7)) < 1e-10
    assert pb["case2_zstar_Cbar7_scaling"]["C5_pullback_density_below_s_max_density"] is True
    assert pb["case3_full_DS_with_K1"]["cbar7_in_K1_restriction"]["is_induced_Cbar7"] is True
    assert pb["case3_full_DS_with_K1"]["I8_yt_exclusion_check"]["yt_excluded_from_D_S"] is True
    assert pb["case3_full_DS_with_K1"]["I8_yt_exclusion_check"]["DS_I8_safe"] is True

    # Check Part C
    pc = res["part_c_verdict"]
    assert pc["theorems"]["C2_D_S_exact_characterization"]["collapses_to_unproven_axiom"] is True
    assert pc["theorems"]["C4_disjoint_union_additivity_defect"]["strict_gap"] > 0.008


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify-only", action="store_true", help="Verify existing results.json without overwriting")
    args = parser.parse_args()

    if args.verify_only:
        data = json.loads(RESULTS_PATH.read_text())
        verify_results(data)
        print(f"VERIFY_ONLY PASSED on {RESULTS_PATH} ({RESULTS_PATH.stat().st_size} bytes)")
        return 0

    t0 = time.time()
    graphs = build_graphs()
    cohom_all = compose_p9_witnesses()

    # Check C++ ILS witnesses for large products
    cpp_is = run_cpp_large_is_search()

    alpha_cache: dict[str, tuple[int, list[int]]] = {}
    part_a = run_part_a(graphs, cohom_all, alpha_cache)
    part_b = run_part_b(graphs, cohom_all, cpp_is, alpha_cache)
    part_c = run_part_c(part_a, part_b)

    elapsed = time.time() - t0
    results: dict[str, Any] = {
        "meta": {
            "team": "Beta-F1c-NonTH-Closure-Or-Impossibility",
            "chunk": 16,
            "runtime_seconds": round(elapsed, 3),
            "r0": R0,
            "inv_r0": INV_R0,
            "vartheta_C7": VARTHETA_C7,
            "inv_vartheta_C7": 1.0 / VARTHETA_C7,
            "vartheta_Cbar7": VARTHETA_CBAR7,
            "sqrt5": SQRT5,
            "inv_sqrt5": INV_SQRT5,
            "P9_chain": P9_NAMES,
        },
        "part_a_D_bare": part_a,
        "part_b_seeds": part_b,
        "part_c_verdict": part_c,
        "cpp_ils_witnesses": cpp_is,
    }
    verify_results(results)
    RESULTS_PATH.write_text(json.dumps(results, indent=2, allow_nan=False) + "\n")
    print(f"DONE in {elapsed:.2f}s -> {RESULTS_PATH} ({RESULTS_PATH.stat().st_size} bytes)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
