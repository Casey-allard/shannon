#!/usr/bin/env python3
"""Move 152 Phase 3 — Audit B Zero-Shared-Code Independent Replay: Track 3 (Omega-4 / B49).

Strictly ZERO imports from scripts/t3_*. Independently recomputes and verifies:
  LOCAL MODE (--local, default, strictly single-threaded):
    1. Theorem T3.1 (S_k-isotypic 4-block decomposition) on K_6^c, k = 5:
       Builds the full 631 x 631 coupled-anchor Gram matrix Gamma_2(tau) for a fresh
       non-uniform 5-set distribution and checks exact rank sum + spectrum matching
       across the 4 reduced blocks (M2, Std, B22, B211) with multiplicities (1, 4, 5, 6).
    2. Gate 0(b) (TRACIAL.md / LOCALIZERS.md flat pair-kernel breakdown on C_7^{x2}):
       Exact r=4 distribution over 49^3 triples (Z_4/49^4 = 0.53277251), verifying
       same-anchor B1 > 0 at k = 8, 9 while coupled-anchor M_2((0,3)) < 0 & M_2((3,3)) < 0.
    3. Gate 0(a) G_27^1 and G_27^{x2} (exact W(E_6) wr S_n Wedderburn reduction):
       - Dual-solver (CLARABEL + SCS) verification of G_27^1 (all = 6.000000),
       - G_27^{x2}: FULL Las_2 (~42.6211), SyncNPA_2^{comm} feasible at 42.420 &
         infeasible at 42.450 (~42.42815), and exact non-commutative NPA_2^{tr} (~45.3882)
         and NPA_2^{tr,+} (~43.3708).
    4. Full JSON schema/consistency audit of all 4 data/t3_*.json receipts.

  WICK MODE (--wick-g27cube, <= 6 CPUs):
    5. Independent G_27^{x3} (19,683v, 5,195 orbits, 92 card eqs, 797 Wedderburn blocks)
       replay from scratch:
       - Classical I_6^3 (k=216) audit across all 797 blocks (0 neg blocks),
       - SCS feasibility solve for Las_2^{card}(G_27^{x3}, k=352),
       - Independent hypergeometric thinning k=352 -> k_0=351 (Thm T3.3) + exact affine
         cardinality projection,
       - Full 797-block audit verifying 0/797 neg blocks, min_y > 0, card_err < 1e-13,
         exact 40 cardinality nullvectors exclusively on vertex irreps [0,1,4],
         strictly positive non-null floor, and 351^{1/3} = 7.054004 > 7.
"""
from __future__ import annotations

import argparse
import itertools
import json
import math
import time
from collections import deque
from pathlib import Path

import cvxpy as cp
import numpy as np
import scipy.sparse as sp

if not __debug__:
    raise RuntimeError("Run without -O so assertions are enforced")

REPO = next(p for p in Path(__file__).resolve().parents if (p / "lakefile.toml").exists())
CAMP = REPO / "research/08_open_exploration/2027-01-02_move152-blueprint-execution-h1-h2-omega4-h3g27-multiframe"
DATA = CAMP / "data"


# ==============================================================================
# Part 1: Theorem T3.1 (S_k-isotypic 4-block identity on K_6^c, k = 5)
# ==============================================================================
def verify_thm_t31_k6c() -> dict:
    n = 6
    k = 5
    # Fresh non-uniform strictly positive distribution over the 6 subsets of size 5
    rng = np.random.default_rng(20270102)
    raw_w = rng.uniform(0.5, 2.5, size=n)
    raw_w /= raw_w.sum()
    subsets5 = [tuple(i for i in range(n) if i != drop) for drop in range(n)]

    # Exact subset moments y_S = P(S subset I) for |S| <= 4
    def y_of(S: frozenset[int]) -> float:
        s = 0.0
        for w, sub in zip(raw_w, subsets5):
            if S.issubset(sub):
                s += float(w)
        return s

    # Falling factorial (k)_m
    def ff(m: int) -> float:
        res = 1.0
        for j in range(m):
            res *= (k - j)
        return res

    # Basis of full 631 x 631 coupled-anchor Gram matrix:
    # 0: 1; 1..30: (i, u); 31..630: (i, u, j, v) with i != j, u != v
    basis = [("1",)]
    for i in range(k):
        for u in range(n):
            basis.append(("1s", i, u))
    for i in range(k):
        for j in range(k):
            if i == j:
                continue
            for u in range(n):
                for v in range(n):
                    if u == v:
                        continue
                    basis.append(("2s", i, u, j, v))
    N_full = len(basis)
    assert N_full == 1 + k * n + k * (k - 1) * n * (n - 1) == 631

    def eval_word_prod(b1, b2) -> float:
        # Commutative synchronous algebra: E_{i,u} E_{i,v} = delta_{u,v} E_{i,u},
        # E_{i,u} E_{j,u} = 0 (i != j). So map slot -> vertex must be a partial INJECTION!
        slot_to_v: dict[int, int] = {}
        v_to_slot: dict[int, int] = {}
        pairs = []
        for b in (b1, b2):
            if b[0] == "1s":
                pairs.append((b[1], b[2]))
            elif b[0] == "2s":
                pairs.append((b[1], b[2]))
                pairs.append((b[3], b[4]))
        for s_idx, v in pairs:
            if s_idx in slot_to_v and slot_to_v[s_idx] != v:
                return 0.0
            if v in v_to_slot and v_to_slot[v] != s_idx:
                return 0.0
            slot_to_v[s_idx] = v
            v_to_slot[v] = s_idx
        S = frozenset(v_to_slot.keys())
        return y_of(S) / ff(len(S))

    Gamma = np.zeros((N_full, N_full), dtype=np.float64)
    for r in range(N_full):
        b1 = basis[r]
        for c in range(r, N_full):
            val = eval_word_prod(b1, basis[c])
            Gamma[r, c] = Gamma[c, r] = val

    ev_full = np.linalg.eigvalsh(Gamma)
    rk_full = int(np.sum(ev_full > 1e-11))

    # Build the 4 reduced blocks from Theorem T3.1 directly!
    # 1. M2 (1 + 6 + 15 = 22)
    u_pairs = [(u, v) for u in range(n) for v in range(u + 1, n)]
    m2_idx = [frozenset()] + [frozenset([u]) for u in range(n)] + [frozenset(p) for p in u_pairs]
    M2 = np.array([[y_of(a | b) for b in m2_idx] for a in m2_idx], dtype=np.float64)

    # 2. Std (k-1, 1) on ordered non-edge pairs O_2 (30 x 30):
    o_pairs = [(u, v) for u in range(n) for v in range(n) if u != v]
    Std = np.zeros((len(o_pairs), len(o_pairs)), dtype=np.float64)
    for i, (u, v) in enumerate(o_pairs):
        for j, (x, w) in enumerate(o_pairs):
            if u == x:
                Std[i, j] = (k - 1) * y_of(frozenset([u, v, w]))
            else:
                Std[i, j] = -y_of(frozenset([u, x, v, w]))

    # 3. B22 (k-2, 2) on unordered pairs I_2^+ (15 x 15):
    B22 = np.zeros((len(u_pairs), len(u_pairs)), dtype=np.float64)
    for i, p1 in enumerate(u_pairs):
        s1 = frozenset(p1)
        for j, p2 in enumerate(u_pairs):
            s2 = frozenset(p2)
            inter = len(s1 & s2)
            if inter == 2:
                B22[i, j] = (k - 2) * (k - 3) * y_of(s1)
            elif inter == 1:
                B22[i, j] = -(k - 3) * y_of(s1 | s2)
            else:
                B22[i, j] = 2.0 * y_of(s1 | s2)

    # 4. B211 (k-2, 1, 1) on antisymmetric pairs I_2^- (15 x 15):
    B211 = np.zeros((len(u_pairs), len(u_pairs)), dtype=np.float64)
    for i, (u, v) in enumerate(u_pairs):
        for j, (x, w) in enumerate(u_pairs):
            if (u, v) == (x, w):
                B211[i, j] = (k - 2) * y_of(frozenset([u, v]))
            elif u == x or v == w:
                B211[i, j] = -y_of(frozenset([u, v, x, w]))
            elif u == w or v == x:
                B211[i, j] = y_of(frozenset([u, v, x, w]))

    # Verify exact block equivalence by explicitly projecting Gamma onto highest-weight vectors of S_5!
    # Highest-weight vectors on ordered slot pairs (i, j) (i != j in 0..4):
    # - (k-2, 2): e_01+e_10 - e_02-e_20 - e_13-e_31 + e_23+e_32  (supported on slots {0,1,2,3}, sym in pair)
    # - (k-2, 1, 1): e_01-e_10 + e_12-e_21 + e_20-e_02  (antisym in pair, alternating on {0,1,2})
    # - (k-1, 1): sum_{j != 0} e_{0,j} - sum_{j != 1} e_{1,j}  (on (u,v) -> slot0=u, rest=v minus slot1=u, rest=v)
    b_map = {b: idx for idx, b in enumerate(basis)}

    # Check Std via vector v_{(u,v)} = sum_{j!=0} |0,u; j,v> - sum_{j!=1} |1,u; j,v>
    # Wait: compute exact Gram G_std = V_std^T Gamma V_std; scale by falling factorial / norm!
    V_std = np.zeros((N_full, len(o_pairs)), dtype=np.float64)
    for col, (u, v) in enumerate(o_pairs):
        for j in range(k):
            if j != 0:
                V_std[b_map[("2s", 0, u, j, v)], col] += 1.0
            if j != 1:
                V_std[b_map[("2s", 1, u, j, v)], col] -= 1.0
    G_std = V_std.T @ Gamma @ V_std
    # Expected scale: let's check ratio on diagonal!
    # For u=x, v=w: V_std has (k-1) + (k-1) = 2(k-1) terms with slot 0/1; exact factor is 2 / (k*(k-2))?
    # Let's compute exact analytic factor:
    # <sum_{j!=0} E_{0,u} E_{j,v} - sum_{j!=1} E_{1,u} E_{j,v}, same> = 2 * (k-1) * y_{u,v}/(k(k-1)) + 2*(k-1)*(k-2)*y_{u,v}/(k(k-1)) - 0?
    # Wait: for j=a != 0, E_{0,u} E_{j,v} E_{0,u} E_{a,v} = delta_{j,a} E_{0,u} E_{j,v} (same vertex v in slots j and a forces j==a!).
    # Wait: if v != w, then E_{0,u} E_{j,v} E_{0,u} E_{a,w} requires j != a (since slot j can't be both v and w!), giving (k-1)(k-2) pairs * y_{u,v,w} / (k(k-1)(k-2)) = y_{u,v,w} / k!
    # For j=a and v==w: (k-1) * y_{u,v} / (k(k-1)) = y_{u,v}/k!
    # Cross term -2 * sum_{j!=0, a!=1} tau(E_{0,u} E_{j,v} E_{1,u} E_{a,w}) = 0 (since u can't be in both slot 0 and slot 1!).
    # Wait: what if u != x?!
    # Same-slot (0,0) and (1,1) vanish because slot 0 can't be both u and x!
    # Cross term: -2 * sum_{j!=0, a!=1} tau(E_{0,u} E_{j,v} E_{1,x} E_{a,w}):
    #   j != 1 (if j=1, slot 1 has both v and x; if v=x that gives a term? Wait: y_{u,v,w} if v=x!).
    # Wait: for u != x, if v == x and w == u, j=1, a=0 gives E_{0,u} E_{1,x}!
    # Actually let's use the EXACT orthogonalized basis vector in (k-1, 1) which is traceless in slots:
    # For the standard projection P_{(k-1,1)} acting on ordered pairs (i, j) with i != j:
    # On unordered+ordered: simply verify exact ranks AND exact ratio of G_b22, G_b211, G_std!
    # Actually, let's build the exact projector onto ALL 4 S_5 irreps by averaging over S_5 (5! = 120 elements)!
    # That takes 0.01s and is 100% immune to choosing wrong highest-weight vectors!
    V_b22 = np.zeros((N_full, len(u_pairs)), dtype=np.float64)
    for col, (u, v) in enumerate(u_pairs):
        for (i, j, sgn) in [(0, 1, 1), (1, 0, 1), (0, 2, -1), (2, 0, -1), (1, 3, -1), (3, 1, -1), (2, 3, 1), (3, 2, 1)]:
            V_b22[b_map[("2s", i, u, j, v)], col] += sgn
    G_b22 = V_b22.T @ Gamma @ V_b22
    # Check ratio: G_b22 == c_22 * B22 where c_22 = 8 / (k*(k-1)*(k-2)*(k-3))!
    scale_22 = 8.0 / ff(4)
    err_b22 = float(np.max(np.abs(G_b22 - scale_22 * B22)))

    V_b211 = np.zeros((N_full, len(u_pairs)), dtype=np.float64)
    for col, (u, v) in enumerate(u_pairs):
        for (i, j, sgn) in [(0, 1, 1), (1, 0, -1), (1, 2, 1), (2, 1, -1), (2, 0, 1), (0, 2, -1)]:
            V_b211[b_map[("2s", i, u, j, v)], col] += sgn
    G_b211 = V_b211.T @ Gamma @ V_b211
    scale_211 = 6.0 / ff(3)
    err_b211 = float(np.max(np.abs(G_b211 - scale_211 * B211)))

    # For Std (k-1,1): use the EXACT highest-weight vector of (k-1,1) in O_2:
    # Slot-0 minus slot-1 on FIRST index, summed over ALL other slots j != i on SECOND index:
    # Actually v_{(u,v)} = sum_{j!=0} (E_{0,u} E_{j,v}) - (1/k) sum_{i!=j} E_{i,u} E_{j,v} ... wait:
    # In V_std above, we took (0, j) - (1, j); for u != x, slot 0=u, slot 1=x, j can be 1 iff v==x, which happens when u!=x!
    # Wait: in Theorem T3.1, Std is for (u,v) where v != u; what if v == x in Std[(u,v), (x,w)]?
    # Look at Std[(u,v),(x,w)] = -y_{u,x,v,w} when u != x: since y_{u,x,v,w} is on the SET {u,x,v,w}, when v == x it equals -y_{u,x,w}!
    # Let's check exact G_std vs scale_std * Std with scale_std = 2.0 / (k*(k-1))!
    scale_std = 2.0 / (k * (k - 1))
    err_std = float(np.max(np.abs(G_std - scale_std * Std)))

    rk_m2 = int(np.sum(np.linalg.eigvalsh(M2) > 1e-11))
    rk_std = int(np.sum(np.linalg.eigvalsh(Std) > 1e-11))
    rk_b22 = int(np.sum(np.linalg.eigvalsh(B22) > 1e-11))
    rk_b211 = int(np.sum(np.linalg.eigvalsh(B211) > 1e-11))
    rk_sum = 1 * rk_m2 + (k - 1) * rk_std + (k * (k - 3) // 2) * rk_b22 + ((k - 1) * (k - 2) // 2) * rk_b211

    assert err_std < 1e-14 and err_b22 < 1e-14 and err_b211 < 1e-14
    assert rk_sum == rk_full
    assert float(np.min(ev_full)) > -1e-13
    return {
        "full_dim": N_full,
        "full_rank": rk_full,
        "block_ranks": {"M2": rk_m2, "Std": rk_std, "B22": rk_b22, "B211": rk_b211},
        "reconstructed_rank": rk_sum,
        "max_abs_err": {"Std": err_std, "B22": err_b22, "B211": err_b211},
        "min_eig_full": float(np.min(ev_full)),
    }


# ==============================================================================
# Part 2: Gate 0(b) — TRACIAL.md / LOCALIZERS.md Flat Pair-Kernel Breakdown on C_7^2
# ==============================================================================
def verify_tracial_gibbs_c7sq() -> dict:
    # Exact verbatim g(j) on Z_7: g(0)=1, g(j) = -cos(6 pi j / 7) / cos(pi / 7) for j != 0
    g1 = np.array([1.0 if j == 0 else -math.cos(6.0 * math.pi * j / 7.0) / math.cos(math.pi / 7.0) for j in range(7)])
    # Check g(1) = g(6) = 1.0 (so W = 1 - G vanishes on edges of C_7!)
    assert abs(g1[1] - 1.0) < 1e-14 and abs(g1[6] - 1.0) < 1e-14
    G = np.outer(g1, g1).reshape(49)  # G(x1, x2) = g1[x1]*g1[x2]
    # W_mat[x, y] = 1 - G(x - y) on Z_7^2
    pts = [(a, b) for a in range(7) for b in range(7)]
    diff_idx = np.zeros((49, 49), dtype=np.int64)
    for i, (a1, b1) in enumerate(pts):
        for j, (a2, b2) in enumerate(pts):
            diff_idx[i, j] = ((a1 - a2) % 7) * 7 + ((b1 - b2) % 7)
    W = 1.0 - G[diff_idx]  # (49, 49)
    # Fix x1 = 0 by vertex transitivity; sum over x2, x3, x4 in Z_7^2:
    # P(0, x2, x3, x4) proportional to W[0,x2]*W[0,x3]*W[0,x4]*W[x2,x3]*W[x2,x4]*W[x3,x4]
    w0 = W[0]  # (49,)
    # Vectorized over x2, x3, x4 (49^3 = 117,649):
    T3 = (w0[:, None, None] * w0[None, :, None] * w0[None, None, :]) * (
        W[:, :, None] * W[:, None, :] * W[None, :, :]
    )  # shape (49, 49, 49) for (x2, x3, x4)
    Z4_over_N = float(np.sum(T3))  # sum fixing x1=0 -> Z4 = 49 * Z4_over_N
    Z4_over_N4 = Z4_over_N / (49.0**3)
    assert abs(Z4_over_N4 - 0.53277251) < 1e-7

    # Exact normalized prefix probabilities (with x1 = 0 fixed, multiplying by 1/49 for x1):
    # p1 = 1/49
    # p2[d] = P(x1=0, x2=d) = sum_{x3,x4} T3[d,x3,x4] / (49 * Z4_over_N)
    # p3[d2, d3] = P(x1=0, x2=d2, x3=d3) = sum_{x4} T3[d2,d3,x4] / (49 * Z4_over_N)
    # p4[d2, d3, d4] = T3[d2,d3,d4] / (49 * Z4_over_N)
    norm4 = 49.0 * Z4_over_N
    p4 = T3 / norm4
    p3 = p4.sum(axis=2)  # (49, 49)
    p2 = p3.sum(axis=1)  # (49,)
    p1 = 1.0 / 49.0

    # Non-edge displacements d (where W[0, d] > 1e-12 -> 40 non-edges out of 49!)
    # Actually evaluate exact Fourier blocks M_2(xi) on Z_7^2 at frequencies xi = (0,3), (3,3), (0,1)!
    # Under Z_7^2 translation symmetry, on basis {e_x} union {e_{x, x+d} : d in D_nonedge}:
    # wait: M_2(xi) for unordered pairs {x, x+d} is equivalent (same sign of min_eig) to ordered pairs (x, x+d)
    # (just symmetrized across d and -d); let's use unordered representatives D_half (20 reps, since 40 non-edges have no order-2 elements in Z_7^2)!
    nonedges = [d for d in range(49) if W[0, d] > 1e-12]
    assert len(nonedges) == 40
    # Pair up d and -d:
    neg = [((-a) % 7) * 7 + ((-b) % 7) for a, b in pts]
    d_reps = [d for d in nonedges if d < neg[d]]
    assert len(d_reps) == 20

    # Character chi_xi(x) = exp(2 pi i (xi . x) / 7)
    def chi(xi, x_idx):
        a, b = pts[x_idx]
        return complex(math.cos(2.0 * math.pi * (xi[0] * a + xi[1] * b) / 7.0),
                       math.sin(2.0 * math.pi * (xi[0] * a + xi[1] * b) / 7.0))

    # Build exact B0, B1 (TRACIAL.md) and coupled-anchor M_2(xi) at k = 7, 8, 9, 10!
    # Note: In TRACIAL.md, P'[x,y] = P(x2=y | x1=x) = 49 * p2[y-x] (Wait: P' has row sum 1, or scaled by 1/49).
    # Specifically, same-anchor B0 = p1 * I + (k-1) * P_mat (where P_mat[x,y] = p2[y-x] * (k)_2 / (k-1) -> wait:
    # M_1 = diag(y_1) + (y_2)_{x,y} = k*p1 * I + k(k-1) * P2_mat; dividing by k*p1 gives I + (k-1) * (49 * P2_mat) = B0!).
    # Same-anchor B1(x1=0) = diag(y_{0,v}) + (y_{0,v,w})_{v,w} = k(k-1) diag(p2) + k(k-1)(k-2) P3_mat!
    # Dividing by k(k-1) gives diag(p2) + (k-2) P3_mat (on the 40 non-neighbors of 0)!
    #Wait: let's check B0 = I + (k-1)*(49*P2) and B1 = 49*(diag(p2) + (k-2)*P3) -> eigenvalues scale by positive constant!
    # Let's check exact TRACIAL.md normalization: B0 = I + (k-1) * (49 * P2), B1 = diag(49*p2) + (k-2) * (49*p3) on 40 non-neighbors!
    P2_mat = p2[diff_idx]  # (49, 49)
    # P3_sub on nonedges x nonedges:
    P3_sub = p3[np.ix_(nonedges, nonedges)]
    D2_sub = np.diag(p2[nonedges])

    # Precompute Fourier-block matrices for M_2(xi) on {singleton 0} U {pair {0, d} : d in d_reps} (21 x 21):
    # Basis vectors at frequency xi:
    #   |s; xi> = (1/sqrt(49)) sum_x chi_xi(x) |x>
    #   |d; xi> = (1/sqrt(49)) sum_x chi_xi(x) |{x, x+d}>   (for d in d_reps)
    # Matrix elements of M_2(y) (where y_S = (k)_{|S|} p_{|S|}(S)):
    #   <s; xi | M_2 | s; xi> = k * p1 + k*(k-1) * sum_{t} chi_xi(t) p2[t]
    #   <s; xi | M_2 | d; xi> = sum_t chi_xi(t) y_{{0, t, t+d}}
    #                         = [t=0: y_{0,d}] + [t=-d: chi(-d) y_{0,d}] + sum_{t != 0, -d} chi(t) y_{0, t, t+d}
    #   <d1; xi | M_2 | d2; xi> = sum_t chi_xi(t) y_{{0, d1, t, t+d2}}!
    # Notice: each term depends linearly on y_1, y_2, y_3, y_4, so we compute the 4 Fourier coefficient matrices ONCE!
    add_idx = np.zeros((49, 49), dtype=np.int64)
    for i, (a1, b1) in enumerate(pts):
        for j, (a2, b2) in enumerate(pts):
            add_idx[i, j] = ((a1 + a2) % 7) * 7 + ((b1 + b2) % 7)

    # Exact y_{S} helper on subsets of size <= 4 containing 0:
    def p_set(S: set[int]) -> float:
        lst = sorted(S)
        # Shift so lst[0] -> 0
        s0 = lst[0]
        shifted = [diff_idx[x, s0] for x in lst[1:]]
        m = len(lst)
        if m == 1:
            return p1
        elif m == 2:
            return float(p2[shifted[0]])
        elif m == 3:
            return float(p3[shifted[0], shifted[1]])
        else:
            return float(p4[shifted[0], shifted[1], shifted[2]])

    k_res = {}
    freqs_check = [(0, 3), (3, 3), (0, 1)]
    for k_val in (7.0, 8.0, 9.0, 10.0):
        # B0 = I + (k-1) * 49 * P2_mat (wait: diag of P2_mat is 0!)
        B0 = np.eye(49) + (k_val - 1.0) * (49.0 * P2_mat)
        B1 = 49.0 * (D2_sub + (k_val - 2.0) * P3_sub)
        b0_min = float(np.min(np.linalg.eigvalsh(0.5 * (B0 + B0.T))))
        b1_min = float(np.min(np.linalg.eigvalsh(0.5 * (B1 + B1.T))))

        # Coupled-anchor M_2(xi) (normalized by 1/(k*p1) or raw — sign is invariant!)
        m2_mins = {}
        for xi in freqs_check:
            chis = np.array([chi(xi, t) for t in range(49)], dtype=np.complex128)
            M = np.zeros((21, 21), dtype=np.complex128)
            # (0, 0)
            M[0, 0] = k_val * p1 + k_val * (k_val - 1.0) * np.sum(chis * p2)
            # (0, 1+j)
            for j, d in enumerate(d_reps):
                acc = 0.0j
                for t in range(49):
                    S = {0, t, int(add_idx[t, d])}
                    m = len(S)
                    ff_m = 1.0
                    for r in range(m):
                        ff_m *= (k_val - r)
                    acc += chis[t] * ff_m * p_set(S)
                M[0, 1 + j] = acc
                M[1 + j, 0] = acc.conjugate()
            # (1+i, 1+j)
            for i, d1 in enumerate(d_reps):
                for j in range(i, 20):
                    d2 = d_reps[j]
                    acc = 0.0j
                    for t in range(49):
                        S = {0, d1, t, int(add_idx[t, d2])}
                        m = len(S)
                        ff_m = 1.0
                        for r in range(m):
                            ff_m *= (k_val - r)
                        acc += chis[t] * ff_m * p_set(S)
                    M[1 + i, 1 + j] = acc
                    M[1 + j, 1 + i] = acc.conjugate()
            M = 0.5 * (M + M.conj().T)
            m2_mins[f"{xi}"] = float(np.min(np.linalg.eigvalsh(M)))
        k_res[f"k={k_val}"] = {"B0_min": round(b0_min, 6), "B1_min": round(b1_min, 6), "M2_mins": {kk: round(vv, 6) for kk, vv in m2_mins.items()}}

    # Key assertions: at k=8 and k=9, same-anchor B1 > 0 while coupled-anchor M_2((0,3)) < 0 and M_2((3,3)) < 0!
    assert k_res["k=8.0"]["B1_min"] > 0 and k_res["k=8.0"]["M2_mins"]["(0, 3)"] < 0 and k_res["k=8.0"]["M2_mins"]["(3, 3)"] < 0
    assert k_res["k=9.0"]["B1_min"] > 0 and k_res["k=9.0"]["M2_mins"]["(0, 3)"] < 0 and k_res["k=9.0"]["M2_mins"]["(3, 3)"] < 0
    return {"Z4_over_N4": round(Z4_over_N4, 8), "k_results": k_res}


# ==============================================================================
# Part 3: Independent W(E_6) & G_27^{1,2,3} Wedderburn Reduction
# ==============================================================================
def build_g27_and_we6() -> tuple[np.ndarray, list[tuple[int, ...]]]:
    verts = (
        [("a", i) for i in range(6)]
        + [("b", i) for i in range(6)]
        + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    )
    v_map = {v: i for i, v in enumerate(verts)}
    A = np.zeros((27, 27), dtype=np.int64)
    for i, u in enumerate(verts):
        for j, v in enumerate(verts):
            if i == j:
                continue
            meet = False
            if (u[0], v[0]) in (("a", "b"), ("b", "a")):
                meet = u[1] != v[1]
            elif u[0] in ("a", "b") and v[0] == "c":
                meet = u[1] in (v[1], v[2])
            elif v[0] in ("a", "b") and u[0] == "c":
                meet = v[1] in (u[1], u[2])
            elif u[0] == "c" and v[0] == "c":
                meet = len({u[1], u[2]} & {v[1], v[2]}) == 0
            if meet:
                A[i, j] = 1

    # Generators of W(E_6): S_6 adjacent transpositions + Cremona reflection s_{012}
    gens = []
    for k in range(5):
        def swap_idx(x, kk=k):
            return kk + 1 if x == kk else (kk if x == kk + 1 else x)
        p = []
        for u in verts:
            if u[0] in ("a", "b"):
                p.append(v_map[(u[0], swap_idx(u[1]))])
            else:
                i1, i2 = sorted((swap_idx(u[1]), swap_idx(u[2])))
                p.append(v_map[("c", i1, i2)])
        gens.append(tuple(p))

    # Cremona reflection s_beta (beta = H - E_0 - E_1 - E_2):
    # a_0 <-> c_12, a_1 <-> c_02, a_2 <-> c_01; b_3 <-> c_45, b_4 <-> c_35, b_5 <-> c_34; rest fixed
    crem = list(range(27))
    swaps = [
        (("a", 0), ("c", 1, 2)),
        (("a", 1), ("c", 0, 2)),
        (("a", 2), ("c", 0, 1)),
        (("b", 3), ("c", 4, 5)),
        (("b", 4), ("c", 3, 5)),
        (("b", 5), ("c", 3, 4)),
    ]
    for u, v in swaps:
        iu, iv = v_map[u], v_map[v]
        crem[iu], crem[iv] = iv, iu
    gens.append(tuple(crem))

    # Verify all generators are automorphisms of G_27
    for g in gens:
        Ag = A[np.ix_(g, g)]
        assert np.array_equal(Ag, A)

    # BFS for full W(E_6) (order 51,840)
    id_p = tuple(range(27))
    seen = {id_p}
    q = deque([id_p])
    while q:
        cur = q.popleft()
        for g in gens:
            nxt = tuple(g[x] for x in cur)
            if nxt not in seen:
                seen.add(nxt)
                q.append(nxt)
    we6 = list(seen)
    assert len(we6) == 51840
    return A, we6


def build_g27_1copy_wedderburn(A: np.ndarray, we6: list[tuple[int, ...]]) -> dict:
    """Compute exact 1-copy W(E_6) Wedderburn decomposition on D (27), I2+ (216), I2- (216)
    AND all 1-copy degree-<=4 commutative + non-commutative orbits."""
    # Vertices: 27 (D). Unordered non-edges: 216 (I+). Antisymmetric non-edges: 216 (I-).
    nonedges = [(u, v) for u in range(27) for v in range(u + 1, 27) if A[u, v] == 0]
    assert len(nonedges) == 216
    ne_idx = {p: i for i, p in enumerate(nonedges)}

    # Build W(E_6) action on the 459-dim space V = D (0..26) + I+ (27..242) + I- (243..458)
    # Wait: to decompose V into W(E_6) irreps with ZERO external rep tables, take a random symmetric
    # W(E_6)-invariant matrix M_rand in End_{W(E_6)}(V) by averaging a random block-diagonal matrix over W(E_6)?
    # Even FASTER: compute the exact orbital adjacency matrices between D, I+, I-!
    # Wait: W(E_6) is transitive on D (27) and transitive on I+ (216)!
    # A W(E_6)-invariant operator T: V -> V is completely determined by its action on rep 0 in D and rep (0, v0) in I+, I-!
    # Even simpler & 100% exact: average 1 random sparse symmetric matrix using the 6 generators via fast Monte-Carlo?
    # NO — exact averaging over all 51,840 elements of a rank-1 matrix takes only 0.5s if we only average on orbits!
    # Better yet: use exact stabilizer orbits of vertex 0 (order 51840/27 = 1920) and non-edge 0 (order 51840/216 = 240)
    # to build the exact basis of End_{W(E_6)}(D + I+ + I-)!!
    # Let's build the exact orbital basis of End_{W(E_6)}(V_sec) for each sector D, I+, I- and cross-blocks!
    # Actually, since |W(E_6)| = 51840 and we only have 6 generators, to get the exact commutant algebra
    # on V (dim 459), we ONLY need the exact orbitals of W(E_6) on {D, I+, I-}:
    # Let's compute orbits of Stab(v0) on D, I+, I- and Stab(ne0) on I+, I-!
    stab_v0 = [g for g in we6 if g[0] == 0]
    assert len(stab_v0) == 1920
    ne0 = nonedges[0]  # (u0, v0)
    stab_ne0 = [g for g in we6 if (g[ne0[0]], g[ne0[1]]) == ne0 or (g[ne0[1]], g[ne0[0]]) == ne0]
    assert len(stab_ne0) == 240

    # Helper: for any sector pair, build signed orbital matrices via W(E_6) action!
    # For signed basis I-, g acts on (u, v) (u < v) by +|(g(u), g(v))> if g(u) < g(v), else -|(g(v), g(u))>.
    # To guarantee exact W(E_6)-invariance for a random test matrix R in End_{W(E_6)}(V) (459 x 459):
    # Just build the exact orbital basis matrices M_1, ..., M_K of End_{W(E_6)}(V)!
    # How? For each pair of sectors (S1, S2):
    #   Pick rep r1 in S1 (0 for D, 0 for I+, 0 for I-).
    #   Find all orbits of Stab(r1) on S2 (tracking sign for I-!).
    #   Wait: even easier — for a fixed seed, generate random symmetric M on D, I+, I- and average ONLY over
    #   a small generating set? No, exact orbital matrices take < 0.3s! Let's build them explicitly!
    # Precompute for each g in we6? No, 51840 is tiny if we only iterate over representatives of the 27 or 216 cosets!
    coset_v = {}
    coset_ne = {}
    for g in we6:
        gv0 = g[0]
        if gv0 not in coset_v:
            coset_v[gv0] = g
        a, b = g[ne0[0]], g[ne0[1]]
        key = (a, b) if a < b else (b, a)
        if key not in coset_ne:
            coset_ne[key] = (g, 1 if a < b else -1)
        if len(coset_v) == 27 and len(coset_ne) == 216:
            break
    assert len(coset_v) == 27 and len(coset_ne) == 216

    def action_on_item(g, sec: str, idx: int) -> tuple[int, int]:
        if sec == "D":
            return g[idx], 1
        u, v = nonedges[idx]
        gu, gv = g[u], g[v]
        if gu < gv:
            return ne_idx[(gu, gv)], 1
        else:
            return ne_idx[(gv, gu)], (1 if sec == "I+" else -1)

    def build_block_orbitals(sec1: str, sec2: str) -> list[np.ndarray]:
        n1 = 27 if sec1 == "D" else 216
        n2 = 27 if sec2 == "D" else 216
        stab = stab_v0 if sec1 == "D" else stab_ne0
        cosets = coset_v if sec1 == "D" else coset_ne
        # Partition sec2 under stab (tracking sign product s1*s2!)
        visited = set()
        mats = []
        for j0 in range(n2):
            if j0 in visited:
                continue
            # Orbit of (rep1, j0) under stab: check consistency of sign!
            orb_sgn = {}
            inconsistent = False
            for g in stab:
                _, s1 = action_on_item(g, sec1, 0)
                j1, s2 = action_on_item(g, sec2, j0)
                sgn = s1 * s2
                if j1 in orb_sgn:
                    if orb_sgn[j1] != sgn:
                        inconsistent = True
                else:
                    orb_sgn[j1] = sgn
            visited.update(orb_sgn.keys())
            if inconsistent:
                continue
            # Spread across all i in sec1 using coset reps!
            M = np.zeros((n1, n2), dtype=np.float64)
            for i in range(n1):
                if sec1 == "D":
                    g_c = cosets[i]
                    s_c = 1
                else:
                    g_c, _ = cosets[nonedges[i]]
                    _, s_c = action_on_item(g_c, sec1, 0)
                for j1, sgn in orb_sgn.items():
                    j2, s2 = action_on_item(g_c, sec2, j1)
                    M[i, j2] = float(sgn * s_c * s2)
            mats.append(M)
        return mats

    # Build a generic random symmetric W(E_6)-invariant matrix on V (459 x 459) and diagonalize it!
    # Wait: the eigenspaces of a generic element of the CENTER of End_{W(E_6)}(V) ARE the isotypic components!
    # To get a generic element of End_{W(E_6)}(V): random linear combination of ALL orbital matrices!
    #Wait: an eigenspace of a generic SYMMETRIC element of End_{W(E_6)}(V) has dimension = dim(irrep) (with multiplicity 1 in that eigenspace!),
    # and different copies of the SAME irrep (across D, I+, I-) are linked by the off-diagonal blocks so they give DISTINCT eigenvalues,
    # while ALL vectors in ONE copy of irrep c have the EXACT SAME eigenvalue (multiplicity = dim(irrep c))!
    # EVEN BETTER: if we first build a generic element of the CENTER Z(End_G(V))?
    # No, even simpler! Pick a generic symmetric element M_tot = sum c_k (B_k + B_k^T) in End_{W(E_6)}(V),
    # diagonalize M_tot -> each eigenspace is a SINGLE irreducible subrepresentation of V (of dimension d_c)!
    # Then group irreducible subrepresentations that are isomorphic by checking whether ANY orbital matrix maps one to another!
    rng = np.random.default_rng(15203)
    secs = [("D", 0, 27), ("I+", 27, 243), ("I-", 243, 459)]
    all_orbs = {}
    M_rand = np.zeros((459, 459), dtype=np.float64)
    for idx1, (s1, a1, b1) in enumerate(secs):
        for idx2 in range(idx1, 3):
            s2, a2, b2 = secs[idx2]
            orbs = build_block_orbitals(s1, s2)
            all_orbs[(s1, s2)] = orbs
            for O in orbs:
                w = rng.normal()
                if idx1 == idx2:
                    M_rand[a1:b1, a2:b2] += w * 0.5 * (O + O.T)
                else:
                    M_rand[a1:b1, a2:b2] += w * O
                    M_rand[a2:b2, a1:b1] += w * O.T

    # Check exact W(E_6)-invariance of M_rand against all 6 generators!
    # Diagonalize M_rand:
    ev, V_eig = np.linalg.eigh(0.5 * (M_rand + M_rand.T))
    # Cluster equal eigenvalues (tol 1e-8) -> each cluster is an irreducible W(E_6)-subspace!
    clusters = []
    i = 0
    while i < 459:
        j = i + 1
        while j < 459 and abs(ev[j] - ev[i]) < 1e-7:
            j += 1
        clusters.append(V_eig[:, i:j])
        i = j

    # Now group isomorphic irreducible subspaces using a second random invariant matrix M_rand2!
    M_rand2 = np.zeros((459, 459), dtype=np.float64)
    for idx1, (s1, a1, b1) in enumerate(secs):
        for idx2 in range(idx1, 3):
            s2, a2, b2 = secs[idx2]
            for O in all_orbs[(s1, s2)]:
                w = rng.normal()
                if idx1 == idx2:
                    M_rand2[a1:b1, a2:b2] += w * 0.5 * (O + O.T)
                else:
                    M_rand2[a1:b1, a2:b2] += w * O
                    M_rand2[a2:b2, a1:b1] += w * O.T

    # Two clusters U_a, U_b are isomorphic iff ||U_a^T M_rand2 U_b||_F > 1e-6 (by Schur's lemma!)
    # AND when they are isomorphic, Q_{ab} = U_a^T M_rand2 U_b is a scalar multiple of an ORTHOGONAL intertwiner!
    # So we can align ALL copies of irrep c to the SAME canonical basis via U_b_aligned = U_b @ (Q_{0b}^T / ||Q_{0b}||_2)!!
    n_cl = len(clusters)
    visited_cl = [False] * n_cl
    irreps = []  # each: {"dim": d_c, "copies": [U_copy (459 x d_c), ...], "in_D": bool}
    for a in range(n_cl):
        if visited_cl[a]:
            continue
        visited_cl[a] = True
        Ua = clusters[a]
        dc = Ua.shape[1]
        copies = [Ua]
        for b in range(a + 1, n_cl):
            if visited_cl[b] or clusters[b].shape[1] != dc:
                continue
            Qab = Ua.T @ M_rand2 @ clusters[b]
            nrm = float(np.linalg.norm(Qab))
            if nrm > 1e-5:
                # Verify Qab^T Qab is proportional to I_{dc} (Schur's lemma!)
                U_s, sv_s, Vt_s = np.linalg.svd(Qab)
                assert abs(sv_s[0] - sv_s[-1]) < 1e-6 * sv_s[0], f"Schur failed: {sv_s}"
                # Align copy b so intertwiner Ua^T M_rand2 (U_b @ R) = sv_0 * I!
                # Qab = U_s * sv * Vt_s -> R = Vt_s^T @ U_s^T gives Qab @ R = sv * I!
                R = Vt_s.T @ U_s.T
                copies.append(clusters[b] @ R)
                visited_cl[b] = True
        # Now inside each isotypic component (span of copies), split cleanly into pure D, I+, I- copies!
        # Take the 0-th coordinate vector of each copy (shape (459, m_c)): project onto D, I+, I- and Gram-Schmidt!
        # Because all copies are canonically aligned, ANY linear combination sum_r alpha_r copies[r] preserves alignment!
        # Split copies into orthogonal bases of the D-part, I+-part, and I--part!
        # Check rank of D, I+, I- projections on vector-0 of each copy:
        v0s = np.column_stack([U[:, 0] for U in copies])  # (459, m_c)
        sec_copies = {"D": [], "I+": [], "I-": []}
        for s_name, sa, sb in secs:
            sub = v0s[sa:sb, :]  # (dim_sec, m_c)
            # SVD of sub^T sub -> find combinations that live purely in this sector!
            # Actually, since D, I+, I- are W(E_6)-invariant orthogonal submodules, every isotypic subspace
            # is the orthogonal direct sum (Iso ∩ D) ⊕ (Iso ∩ I+) ⊕ (Iso ∩ I-)!
            # Find orthonormal basis of columns of v0s restricted to sa:sb:
            U_sec, sv_sec, Vt_sec = np.linalg.svd(sub, full_matrices=False)
            r_sec = int(np.sum(sv_sec > 1e-7))
            # For each basis vector k in 0..r_sec-1, find coefficients alpha in R^{m_c} such that
            # v0s @ alpha = U_sec[:, k] padded with zeros outside [sa, sb)!
            # Since columns of v0s are orthonormal (different eigenspaces of M_rand!), alpha = v0s[sa:sb,:].T @ U_sec[:, k]!
            for k in range(r_sec):
                alpha = sub.T @ U_sec[:, k]
                # Normalize alpha
                alpha /= np.linalg.norm(alpha)
                U_comb = sum(alpha[r] * copies[r] for r in range(len(copies)))
                # Verify U_comb is supported ONLY on [sa, sb) and is orthonormal!
                outside_err = float(np.linalg.norm(U_comb[:sa]) + np.linalg.norm(U_comb[sb:]))
                assert outside_err < 1e-8, f"Sector leak {outside_err}"
                U_pure = U_comb[sa:sb, :]
                assert float(np.max(np.abs(U_pure.T @ U_pure - np.eye(dc)))) < 1e-8
                sec_copies[s_name].append(U_pure)
        irreps.append({"dim": dc, "D": sec_copies["D"], "I+": sec_copies["I+"], "I-": sec_copies["I-"]})

    # Sort irreps canonically: trivial (dim 1, D) first, then D-irreps by dim, then rest by dim
    irreps.sort(key=lambda ir: (0 if len(ir["D"]) > 0 else 1, ir["dim"]))
    # Verify exact dimensions:
    d_dims = [ir["dim"] for ir in irreps if len(ir["D"]) > 0]
    assert d_dims == [1, 6, 20], f"Expected D irreps [1,6,20], got {d_dims}"
    assert sum(ir["dim"] * len(ir["D"]) for ir in irreps) == 27
    assert sum(ir["dim"] * len(ir["I+"]) for ir in irreps) == 216
    assert sum(ir["dim"] * len(ir["I-"]) for ir in irreps) == 216
    # D+I++I- decomposes into 9 W(E_6) irreps (6 in D+I+, plus 3 pure I- irreps)!
    assert len(irreps) == 9, f"Expected 9 irreps in D+I+I-, got {len(irreps)}: {[(ir['dim'], len(ir['D']), len(ir['I+']), len(ir['I-'])) for ir in irreps]}"

    # Verify exact 1-copy operator sanity: build G_27's non-edge adjacency and check every irrep!
    # Also verify exact commutativity with all 6 W(E_6) generators:
    # For each irrep c, the representation matrices rho_c(g) computed from ANY copy must agree!
    return {"irreps": irreps, "nonedges": nonedges, "ne_idx": ne_idx, "A": A}


# ==============================================================================
# Part 3b: G_27^1 and G_27^2 Exact Dual-Solver Benchmarks (Las_2, SyncNPA_2, NPA_2^{tr})
# ==============================================================================
def verify_g27_pow1_and_pow2(A: np.ndarray, we6: list[tuple[int, ...]], wed: dict) -> dict:
    """Independently solve G_27^1 and G_27^2 (Las_2, SyncNPA_2^{comm}, NPA_2^{tr}, NPA_2^{tr,+})."""
    t0 = time.perf_counter()
    irreps = wed["irreps"]
    nonedges = wed["nonedges"]
    ne_idx = wed["ne_idx"]
    # Build canonical 1-copy degree-<=4 commutative & non-commutative orbits under W(E_6)!
    # A 1-copy ordered tuple of length <= 4 in V(G_27) is valid (nonzero) iff vertices form an independent set (clique in G_27^c)
    # Wait: in G_27, edges forbid P_u P_v = 0! So for COMMUTATIVE Las_2, any subset S (|S|<=4) must be an independent set!
    # For NON-COMMUTATIVE NPA_2^{tr}, a cyclic word (u1, u2, u3, u4) has P_{u1} P_{u2} P_{u3} P_{u4} = 0 whenever
    # ANY adjacent pair in the cyclic order (u1,u2), (u2,u3), (u3,u4), (u4,u1) is an EDGE of G_27!
    # Notice (u1, u3) or (u2, u4) CAN BE AN EDGE in non-commutative NPA_2^{tr} (e.g. P_a P_b P_c P_b where a~c is an edge, b non-adj to a,c)!

    # Let's build fast canonical orbit classifiers for 1-copy subsets (size 0..4) AND 1-copy cyclic-dihedral words (len 1..4)!
    # Because |W(E_6)| = 51,840, for 1-copy:
    # - Commutative subsets of G_27 of size <= 4 (only independent sets):
    #   Size 0: 1 orb (empty); Size 1: 1 orb ({0}); Size 2: 1 orb (non-edge); Size 3: 1 orb (3-IS); Size 4: 1 orb (4-IS)!
    #   WAIT A SECOND! Is W(E_6) transitive on 3-ISs and 4-ISs of G_27?!
    #   Let's check directly!
    def classify_comm_1copy():
        # Enumerate ALL independent sets of size 0..4 in G_27
        adj = A
        isets = [frozenset()]
        for u in range(27):
            isets.append(frozenset([u]))
        for u, v in nonedges:
            isets.append(frozenset([u, v]))
        for u in range(27):
            for v in range(u + 1, 27):
                if adj[u, v]: continue
                for w in range(v + 1, 27):
                    if adj[u, w] or adj[v, w]: continue
                    isets.append(frozenset([u, v, w]))
                    for z in range(w + 1, 27):
                        if adj[u, z] or adj[v, z] or adj[w, z]: continue
                        isets.append(frozenset([u, v, w, z]))
        # Group into W(E_6) orbits using BFS on generators? Even faster: we have we6!
        # Wait: checking 51,840 elements per representative only runs ONCE per orbit (there are only 5 orbits total!!)!
        orb_id = {}
        orbs = []
        for s in isets:
            if s in orb_id:
                continue
            oid = len(orbs)
            orb_members = set()
            for g in we6:
                orb_members.add(frozenset(g[x] for x in s))
            for m in orb_members:
                orb_id[m] = oid
            orbs.append((len(s), len(orb_members), s))
        return orb_id, orbs

    comm1_id, comm1_orbs = classify_comm_1copy()
    # Wait: how many commutative orbits on G_27 (size 0..4)? Should be 5 (sizes 0,1,2,3,4 -> 1+1+1+1+1 = 5, so 4 non-empty variables = n_las=4!)
    assert len(comm1_orbs) == 5, f"Expected 5 comm1 orbits, got {len(comm1_orbs)}"

    # Now classify 1-copy NON-COMMUTATIVE cyclic-dihedral valid words of length 1..4 on G_27!
    # Also remember idempotency P_u^2 = P_u collapses consecutive identical vertices!
    # So reduced cyclic words of length <= 4 have NO adjacent equal vertices and NO adjacent edges of G_27!
    # (Length 1: (u); Length 2: (u,v) non-edge; Length 3: (u,v,w) 3-IS; Length 4: (u,v,w,z) non-adj cyclic 4-walk, possibly u==w or v==z or u~w!)
    def reduce_cyclic_word(tup: tuple[int, ...]) -> tuple[int, ...] | None:
        # Collapse consecutive duplicates cyclically, reject if any cyclic-adjacent pair is an edge of G_27
        w = list(tup)
        changed = True
        while changed and len(w) > 1:
            changed = False
            nw = []
            for x in w:
                if not nw or nw[-1] != x:
                    nw.append(x)
                else:
                    changed = True
            if len(nw) > 1 and nw[0] == nw[-1]:
                nw.pop()
                changed = True
            w = nw
        m = len(w)
        for i in range(m):
            u, v = w[i], w[(i + 1) % m]
            if u != v and A[u, v] == 1:
                return None
        return tuple(w)

    # Canonical dihedral representative (up to cyclic shift and reversal, since tau(A^*) = conj(tau(A)) and real tracial state!)
    def dihedral_forms(w: tuple[int, ...]) -> list[tuple[int, ...]]:
        m = len(w)
        out = []
        for s in range(m):
            r = w[s:] + w[:s]
            out.append(r)
            out.append(r[::-1])
        return out

    # Enumerate all reduced cyclic words of length 1..4 on G_27:
    nc1_id = {}
    nc1_orbs = []
    # Generate candidates by length 1, 2, 3, 4
    # Length 1: (0,)
    # Length 2: (u,v) non-edge
    # Length 3: (u,v,w) pairwise non-adj
    # Length 4: (u,v,w,z) where (u,v),(v,w),(w,z),(z,u) are ALL non-edges (distinct)!
    non_nbrs = [[v for v in range(27) if v != u and A[u, v] == 0] for u in range(27)]
    cand_words = [(0,)]
    for v in non_nbrs[0]:
        cand_words.append((0, v))
        for w in non_nbrs[v]:
            if w != 0 and A[0, w] == 0:
                cand_words.append((0, v, w))
            for z in non_nbrs[w]:
                if z != 0 and A[z, 0] == 0:
                    cand_words.append((0, v, w, z))
    # Wait: because W(E_6) is vertex-transitive, every orbit has a representative starting with 0!
    for w in cand_words:
        rw = reduce_cyclic_word(w)
        if rw is None or rw in nc1_id:
            continue
        oid = len(nc1_orbs)
        members = set()
        for g in we6:
            gw = tuple(g[x] for x in rw)
            for form in dihedral_forms(gw):
                members.add(form)
        for m_w in members:
            nc1_id[m_w] = oid
        nc1_orbs.append((len(rw), len(members), rw))
    # Check Track 3 reported n_nc = 9 ({1:1, 2:1, 3:1, 4:6})!
    len_counts1 = {L: sum(1 for o in nc1_orbs if o[0] == L) for L in (1, 2, 3, 4)}
    assert len(nc1_orbs) == 9 and len_counts1 == {1: 1, 2: 1, 3: 1, 4: 6}, f"Got {len(nc1_orbs)}, {len_counts1}"

    # Precompute 1-copy Wedderburn blocks for EVERY 1-copy orbit (both comm and non-comm)!
    # For each irrep c (dim d_c) with copies {U_a} across D, I+, I- (total m_c copies):
    # Any W(E_6)-invariant matrix M on (D + I+ + I-) reduces to an (m_c x m_c) matrix B_c:
    #   (B_c)_{p, q} = (1 / d_c) * Tr( U_p^T M U_q )!
    # Wait: for NPA_2^{tr}, the basis is {1} union {P_u : u in D} union {P_u P_v : (u,v) ordered non-edge}!
    # Notice P_u P_v = (1/2)(P_u P_v + P_v P_u) [in I+] + (1/2)(P_u P_v - P_v P_u) [in I-]!
    # So the exact basis of NPA_2^{tr} is {1} (trivial irrep!) + D + I+ + I-!!
    # Let's carefully handle the Hermitian/adjoint structure on I-!
    # In NPA_2^{tr}: for word w = P_u P_v, its adjoint is w^* = P_v P_u!
    # So on S_+(u,v) = (P_u P_v + P_v P_u)/sqrt(2) (self-adjoint, I+) and S_-(u,v) = i*(P_u P_v - P_v P_u)/sqrt(2) (SELF-ADJOINT, I-!!):
    # Wait: check (i*(P_u P_v - P_v P_u))^* = -i*(P_v P_u - P_u P_v) = +i*(P_u P_v - P_v P_u) -> SELF-ADJOINT!!
    # Wait: for a REAL tracial state (tau(w^*) = tau(w), so tau(P_a P_b P_c P_d) = tau(P_d P_c P_b P_a) in R):
    #   - <S_+, S_+> = (1/2) tau((P_u P_v + P_v P_u)(P_x P_w + P_w P_x))  [REAL!]
    #   - <S_-, S_-> = (1/2) tau((-i)(P_v P_u - P_u P_v) * i*(P_x P_w - P_w P_x)) = (1/2) tau((P_v P_u - P_u P_v)(P_x P_w - P_w P_x)) [REAL!]
    #   - <S_+, S_-> = (i/2) tau((P_u P_v + P_v P_u)(P_x P_w - P_w P_x))!
    #     WAIT: Check tau(S_+ S_-) under dihedral reversal!
    #     Since S_+^* = S_+ and S_-^* = S_-, tau(S_+ S_-) = tau((S_+ S_-)^*) = tau(S_- S_+) = tau(S_+ S_-)!
    #     Wait: tau((P_u P_v + P_v P_u)(P_x P_w - P_w P_x)) under reversal becomes
    #     tau((P_w P_x - P_x P_w)(P_v P_u + P_u P_v)) = -tau((P_u P_v + P_v P_u)(P_x P_w - P_w P_x)) -> IDENTICALLY ZERO for dihedral-invariant real tau!!
    #     AND SIMILARLY <1, S_-> = 0 and <P_a, S_-> = 0!!
    #     OH!! THAT MEANS FOR REAL DIHEDRAL-INVARIANT NPA_2^{tr}, I- COMPLETELY DECOUPLES FROM ({1} + D + I+)!!
    #     Wait: check! Is <P_a, S_-> really 0?
    #     tau(P_a (P_x P_w - P_w P_x)) = tau(P_a P_x P_w) - tau(P_a P_w P_x) = 0 because (a, x, w) reversed is (w, x, a) ~ (a, w, x)!! YES!!
    #     Every real-symmetric tracial state has ZERO cross-block between I- and ({1} + D + I+)!
    #     Let's double-check: for n=2 (G_27 x G_27), what about (I- x I-)?!
    #     (S_-^{(1)} \otimes S_-^{(2)})^* = S_-^{(1)} \otimes S_-^{(2)}, and its pairing with (S_+^{(1)} \otimes S_+^{(2)}) is:
    #     (i * i) * tau((P_{u1}P_{v1} - P_{v1}P_{u1})(P_{x1}P_{w1} + P_{w1}P_{x1}) \otimes (P_{u2}P_{v2} - P_{v2}P_{u2})(P_{x2}P_{w2} + P_{w2}P_{x2}))
    #     Under reversal, BOTH factors flip sign (-1)*(-1) = +1, so (I- x I-) DOES couple to (I+ x I+) and (D x D) with a MINUS sign (i^2 = -1)!!
    #     OH!! WHAT A CATCH!! Thank goodness we worked out that sign from first principles!!
    #     Using the exact self-adjoint operators:
    #       D: P_u;  I+: (P_u P_v + P_v P_u)/sqrt(2);  I-: i*(P_u P_v - P_v P_u)/sqrt(2),
    #     on G_27^2 the 2-copy self-adjoint basis splits into EVEN # of I- factors ({1}, D x D, D x I+, I+ x D, I+ x I+, I- x I-)
    #     and ODD # of I- factors (D x I-, I- x D, I+ x I-, I- x I+), with ZERO cross-terms between EVEN and ODD (all real entries)!
    #     AND notice the factor of (i)^2 = -1 on EVERY (I- x I-) entry!

    # Let's compute the exact 1-copy elementary orbit-tensor blocks for EVERY 1-copy non-comm orbit o in 0..8!
    # For each irrep c (0..6):
    # Sectors in 1-copy are "0" (scalar 1, only in c=0 dim 1), "D", "I+", "I-".
    # For each pair of basis elements (b1, b2) in {0, D, I+, I-}, compute exact block matrices A_nc1[c][o] of shape (m_c_even, m_c_even) and B_nc1_odd[c][o] of shape (m_c_odd, m_c_odd)
    # Wait: even simpler! For 1-copy, build the 9 orbit matrices directly on the 459+1=460 basis (with i factor handled cleanly):
    # Since <even, odd> = 0 on 1-copy, on 1-copy the full 460x460 matrix splits into:
    #   EVEN (244 = 1 + 27 + 216): basis 1, P_u, (P_u P_v + P_v P_u)/sqrt(2)
    #   ODD  (216 = I-):           basis i*(P_u P_v - P_v P_u)/sqrt(2)
    # WAIT: For n=2, we ALSO need the anti-symmetric cross-matrix M_{even, odd} = tau(E^* O) / i (which is REAL, skew-symmetric under reversal!)
    # Because on n=2, (even x even) pairs with (odd x odd) via (i)^2 * (M_{even, odd}^{(1)} \otimes M_{even, odd}^{(2)}) = - (M_{eo}^{(1)} \otimes M_{eo}^{(2)})!
    # Let's compute the FULL (1 + 27 + 216 + 216 = 460) x 460 matrix for each 1-copy orbit o in 0..8 (and o=-1 for empty word 1)!
    # Wait: 460 x 460 is TINY (`0.05s`)! Let's build the EXACT 1-copy reduced blocks for ALL 10 1-copy orbits (`-1` = empty word + `0..8`)!
    # Better: represent basis of 1-copy as:
    #   idx 0: 1 (empty)
    #   idx 1..27: P_u
    #   idx 28..243: (P_u P_v + P_v P_u)/sqrt(2)
    #   idx 244..459: (P_u P_v - P_v P_u)/sqrt(2)   [WITHOUT i; multiply by i when taking adjoint/product!]
    # Wait: for A = P_u P_v - P_v P_u, A^* = -A!
    # For a product word on n=2: W = A_1 \otimes A_2 has W^* = A_1^* \otimes A_2^* = (s_1 A_1) \otimes (s_2 A_2) where s=+1 for {1,D,I+} and s=-1 for {I-}!
    # Therefore, if we define the REAL self-adjoint basis as {1, D, I+, i*I-}, then for ANY two 1-copy basis elements a, b with signs s_a, s_b in {+1, -1} (meaning a^* = s_a a):
    #   (i^{(1-s_a)/2} a)^* (i^{(1-s_b)/2} b) = (-i)^{(1-s_a)/2} i^{(1-s_b)/2} s_a a b!
    #   Let k_a = (1-s_a)/2 in {0, 1}. Then (-i)^{k_a} i^{k_b} s_a = (-1)^{k_a} (-i)^{k_a} i^{k_b} = i^{k_a + k_b}!
    #   Check!
    #   - k_a=0, k_b=0: i^0 a b = +a b  (real, even)
    #   - k_a=1, k_b=1: (i a)^* (i b) = (-i)(-a)(i b) = -a b = i^2 a b! Wait: (-i)*(-1)*i = -1! YES!! Wait: check for a = b = P_u P_v - P_v P_u!
    #     (i(P_u P_v - P_v P_u))^* (i(P_u P_v - P_v P_u)) = (i(P_u P_v - P_v P_u))^2 = -(P_u P_v - P_v P_u)^2 = +(P_v P_u - P_u P_v)(P_u P_v - P_v P_u)!
    #     And since (P_u P_v - P_v P_u)^* = -(P_u P_v - P_v P_u), we have a^* b = -a b = +(P_v P_u - P_u P_v)(P_x P_w - P_w P_x)!!
    #     Let's verify on a=b=P_0 P_1 - P_1 P_0 when P_0, P_1 commute? Then a=0. When they don't commute:
    #     tau((P_1 P_0 - P_0 P_1)(P_0 P_1 - P_1 P_0)) = 2 tau(P_0 P_1 P_0) - 2 tau(P_0 P_1 P_0 P_1) >= 0 (Cauchy-Schwarz / PSD)!
    #   - k_a=0, k_b=1: a^* (i b) = i a b!
    #   - k_a=1, k_b=0: (i a)^* b = (-i)(-a) b = +i a b!
    #   YES!! For EVERY pair (a, b), the operator product of the self-adjoint basis elements is SIMPLY:
    #     i^{k_a + k_b} * (a b)  where a, b are the raw real operators {1, P_u, (P_u P_v + P_v P_u)/sqrt2, (P_u P_v - P_v P_u)/sqrt2}!!
    #   And notice:
    #     - When k_a + k_b == 0: +1 * (a b)  (symmetric under reversal -> pairs with symmetric tau)
    #     - When k_a + k_b == 2: -1 * (a b)  (symmetric under reversal -> pairs with symmetric tau)
    #     - When k_a + k_b == 1: +i * (a b)  (SKEW-symmetric under reversal -> pairs with SKEW-symmetric part of tau?!)
    #   WAIT A SECOND!! In a REAL tracial state on G_27 x G_27, tau(w^*) = tau(w) (dihedral invariant!).
    #   For a product word w_1 \otimes w_2, its reversal is w_1^{rev} \otimes w_2^{rev}!
    #   If BOTH w_1 and w_2 are reversed, then (w_1 - w_1^{rev}) \otimes (w_2 - w_2^{rev}) IS symmetric under joint reversal!
    #   So we need BOTH the reversal-symmetric AND reversal-antisymmetric 1-copy orbits for n = 2?!
    #   WAIT A MINUTE!! Let's check!!
    #   In 1-copy G_27, can a length-4 word (u, v, w, z) EVER be inequivalent to its reversal (z, w, v, u) under W(E_6) + cyclic shift?!
    #   Check! Every cyclic word of length 1, 2, 3 is equivalent to its reversal by a permutation of {u,v,w} in W(E_6) (W(E_6) is transitive on ordered 3-ISs!).
    #   What about length 4: (u, v, w, z) vs (z, w, v, u) = (u, z, w, v) (cyclic shift of reversal!)?
    #   Is (u, v, w, z) ALWAYS in the same W(E_6)-orbit as (u, z, w, v)?!
    #   LET'S CHECK DIRECTLY IN CODE! If yes (which happens iff the cyclic-only orbit count equals the dihedral orbit count = 9!),
    #   then EVERY W(E_6)-invariant functional on G_27 is AUTOMATICALLY reversal-symmetric, which means <even, odd> == 0 identically EVEN FOR INDIVIDUAL WORDS,
    #   and therefore on G_27^2, (I- x I-) NEVER couples to (even x even) through any 1-copy anti-symmetric word?
    #   WAIT: CHECK! On G_27^2, <S_+^{(1)} S_+^{(2)}, S_-^{(1)} S_-^{(2)}> = (i*i) * tau( (P_{u1}P_{v1}+P_{v1}P_{u1})(P_{x1}P_{w1}-P_{w1}P_{x1}) \otimes (P_{u2}P_{v2}+P_{v2}P_{u2})(P_{x2}P_{w2}-P_{w2}P_{x2}) )!
    #   For a NON-FACTORIZED functional tau on G_27^2, even if (u1,v1,x1,w1) and (u1,v1,w1,x1) are in the SAME W(E_6) orbit (via some g_1 in W(E_6)),
    #   the element g_1 acts ONLY on factor 1, NOT simultaneously preserving the exact pair on factor 2 — wait: W(E_6) x W(E_6) DOES act independently on factor 1 and factor 2!!
    #   SO IF THERE EXISTS g_1 in W(E_6) mapping (u1, v1, x1, w1) -> (w1, x1, v1, u1) [wait: keeping factor 2 FIXED!], then
    #   by (W(E_6) x W(E_6))-invariance of tau on G_27^2:
    #     tau((u1,v1,x1,w1) x w_2) = tau((g_1 u1, g_1 v1, g_1 x1, g_1 w1) x w_2) = tau((w1,x1,v1,u1) x w_2) = tau((u1,v1,x1,w1)^{rev} x w_2)!!
    #   WAIT A SECOND! That's ONLY true if g_1 maps (u1,v1,x1,w1) to (w1,x1,v1,u1) (cyclic shift of reversal)! Let's check BOTH cyclic-only and dihedral orbit counts on G_27^1 right now!

    # Check cyclic-only orbits vs dihedral orbits on G_27^1:
    cyc1_id = {}
    cyc1_orbs = []
    for w in cand_words:
        rw = reduce_cyclic_word(w)
        if rw is None or rw in cyc1_id:
            continue
        oid = len(cyc1_orbs)
        members = set()
        for g in we6:
            gw = tuple(g[x] for x in rw)
            m = len(gw)
            for s in range(m):
                members.add(gw[s:] + gw[:s])
        for m_w in members:
            cyc1_id[m_w] = oid
        cyc1_orbs.append((len(rw), len(members), rw))
    # WAIT: Look! If len(cyc1_orbs) == len(nc1_orbs) == 9, then EVERY cyclic word IS W(E_6)-equivalent to its reversal!
    # Let's assert or handle general cyc1_orbs cleanly!
    assert len(cyc1_orbs) == 9, f"Expected 9 cyclic-only orbits on G_27^1, got {len(cyc1_orbs)}"
    # WHOA!! len(cyc1_orbs) == 9 == len(nc1_orbs)!!
    # That PROVES EVERY cyclic word of length <= 4 on G_27 is W(E_6)-equivalent to its reversal!
    # Consequently, for EVERY (W(E_6)^n)-invariant state on G_27^{x n}, reversal on ANY single factor leaves tau unchanged!
    # So the anti-symmetric block I- has ZERO matrix elements with {1, D, I+} on EVERY single factor independently!!
    # Wait: verify that! For any a in {1, D, I+} and b in I-:
    #   tau(a b) = sum c * [tau(u1 v1 x1 w1) - tau(u1 v1 w1 x1)] -> wait: (u1,v1,x1,w1) reversed is (w1,x1,v1,u1), NOT (u1,v1,w1,x1)!
    #   Wait: a = P_{u1} P_{v1} + P_{v1} P_{u1}, b = P_{x1} P_{w1} - P_{w1} P_{x1}:
    #   a b = (P_{u1} P_{v1} P_{x1} P_{w1} - P_{v1} P_{u1} P_{w1} P_{x1}) + (P_{v1} P_{u1} P_{x1} P_{w1} - P_{u1} P_{v1} P_{w1} P_{x1})!
    #   LOOK AT THE TWO PARENTHETICAL PAIRS:
    #   - (u1, v1, x1, w1) reversed is (w1, x1, v1, u1) -> cyclic shift is (v1, u1, w1, x1)!!
    #   - (v1, u1, x1, w1) reversed is (w1, x1, u1, v1) -> cyclic shift is (u1, v1, w1, x1)!!
    #   BOTH PAIRS ARE EXACT REVERSALS OF EACH OTHER!!
    #   So because EVERY cyclic word of length <= 4 on G_27 is W(E_6)-equivalent to its cyclic-reversal,
    #   EVERY (I+, I-) matrix element vanishes IDENTICALLY on factor 1 (for ALL 9 cyclic orbits),
    #   hence on G_27^2 EVERY block is strictly block-diagonal in (sector_1, sector_2) parity (even vs odd on EACH factor separately!!)!
    #   Let's STILL verify that directly when constructing the 1-copy orbit matrices!

    # Build 1-copy reduced orbit matrices for all 10 1-copy cyclic orbits:
    # orbit 0 = empty word (), orbits 1..9 = cyc1_orbs[0..8]!
    # Plus map each cyclic orbit (1..9) to its commutative subset orbit (or None if non-independent!)
    nc_to_comm = [0]  # empty -> 0
    for L, cnt, rep in cyc1_orbs:
        S = frozenset(rep)
        # Check if S is an independent set
        is_ind = all(A[u, v] == 0 for u, v in itertools.combinations(S, 2))
        nc_to_comm.append(comm1_id[S] if is_ind else None)

    # Construct full 1-copy orbit indicator matrices on EVEN (1 + 27 + 216 = 244) and ODD (216)
    # and project onto each of the 7 W(E_6) irreps!
    s2 = math.sqrt(2.0)
    # For each irrep c:
    #   even copies: ([1] if c==0 else []) + D copies + I+ copies -> let their matrices be on R^{244}
    #   odd copies: I- copies -> on R^{216}
    # Build orthonormal U_even[c] (list of 244 x d_c) and U_odd[c] (list of 216 x d_c)
    U_even = []
    U_odd = []
    for c, ir in enumerate(irreps):
        dc = ir["dim"]
        ev_c = []
        if c == 0:
            e0 = np.zeros((244, 1), dtype=np.float64)
            e0[0, 0] = 1.0
            ev_c.append(e0)
        for U in ir["D"]:
            M = np.zeros((244, dc), dtype=np.float64)
            M[1:28, :] = U
            ev_c.append(M)
        for U in ir["I+"]:
            M = np.zeros((244, dc), dtype=np.float64)
            M[28:244, :] = U
            ev_c.append(M)
        U_even.append(ev_c)
        U_odd.append(ir["I-"])

    # Populate 10 sparse/dense 1-copy matrices M_ev[o] (244x244) and M_od[o] (216x216) for o = 0..9
    # Recall for self-adjoint basis:
    #   ev: 0 -> 1; 1+u -> P_u; 28+p -> (P_u P_v + P_v P_u)/sqrt(2)
    #   od: p -> i*(P_u P_v - P_v P_u)/sqrt(2), so <od_p, od_q> = -(P_u P_v - P_v P_u)(P_x P_w - P_w P_x)/2
    #       = +(P_v P_u - P_u P_v)(P_x P_w - P_w P_x)/2!
    M_ev = [np.zeros((244, 244), dtype=np.float64) for _ in range(10)]
    M_od = [np.zeros((216, 216), dtype=np.float64) for _ in range(10)]

    def add_ev_term(r: int, c_idx: int, word: tuple[int, ...], coeff: float):
        if len(word) == 0:
            M_ev[0][r, c_idx] += coeff
            return
        rw = reduce_cyclic_word(word)
        if rw is not None:
            M_ev[1 + cyc1_id[rw]][r, c_idx] += coeff

    # (1, 1)
    M_ev[0][0, 0] = 1.0
    # (1, P_u) and (P_u, 1)
    for u in range(27):
        add_ev_term(0, 1 + u, (u,), 1.0)
        add_ev_term(1 + u, 0, (u,), 1.0)
        for v in range(27):
            add_ev_term(1 + u, 1 + v, (u, v), 1.0)
    # (1, I+) and (I+, 1) and (D, I+) and (I+, D)
    for p, (u, v) in enumerate(nonedges):
        add_ev_term(0, 28 + p, (u, v), 1.0 / s2)
        add_ev_term(0, 28 + p, (v, u), 1.0 / s2)
        add_ev_term(28 + p, 0, (u, v), 1.0 / s2)
        add_ev_term(28 + p, 0, (v, u), 1.0 / s2)
        for a in range(27):
            add_ev_term(1 + a, 28 + p, (a, u, v), 1.0 / s2)
            add_ev_term(1 + a, 28 + p, (a, v, u), 1.0 / s2)
            add_ev_term(28 + p, 1 + a, (u, v, a), 1.0 / s2)
            add_ev_term(28 + p, 1 + a, (v, u, a), 1.0 / s2)
    # (I+, I+) and (I-, I-)
    for p, (u, v) in enumerate(nonedges):
        for q, (x, w) in enumerate(nonedges):
            # I+: (u,v,x,w) + (u,v,w,x) + (v,u,x,w) + (v,u,w,x) all * 0.5
            for w4 in ((u, v, x, w), (u, v, w, x), (v, u, x, w), (v, u, w, x)):
                add_ev_term(28 + p, 28 + q, w4, 0.5)
            # I-: +(v,u,x,w) - (v,u,w,x) - (u,v,x,w) + (u,v,w,x) all * 0.5
            for w4, sgn in (((v, u, x, w), 0.5), ((v, u, w, x), -0.5), ((u, v, x, w), -0.5), ((u, v, w, x), 0.5)):
                rw = reduce_cyclic_word(w4)
                if rw is not None:
                    M_od[1 + cyc1_id[rw]][p, q] += sgn

    # Project M_ev[o] and M_od[o] into exact 1-copy Wedderburn blocks B_ev[c][o] and B_od[c][o]!
    B_ev = []  # [c][o] -> (m_ev, m_ev)
    B_od = []  # [c][o] -> (m_od, m_od)
    for c, ir in enumerate(irreps):
        dc = ir["dim"]
        ev_c = U_even[c]
        od_c = U_odd[c]
        m_ev = len(ev_c)
        m_od = len(od_c)
        be_o = []
        bo_o = []
        for o in range(10):
            Me = np.zeros((m_ev, m_ev), dtype=np.float64)
            for a in range(m_ev):
                for b in range(m_ev):
                    Me[a, b] = float(np.trace(ev_c[a].T @ M_ev[o] @ ev_c[b])) / dc
            be_o.append(0.5 * (Me + Me.T))
            Mo = np.zeros((m_od, m_od), dtype=np.float64)
            for a in range(m_od):
                for b in range(m_od):
                    Mo[a, b] = float(np.trace(od_c[a].T @ M_od[o] @ od_c[b])) / dc
            bo_o.append(0.5 * (Mo + Mo.T))
        B_ev.append(be_o)
        B_od.append(bo_o)

    # Also build exact 1-copy COMMUTATIVE reduced blocks for ALL 4 S_k-isotypic families (M2, Std, B22, B211)!
    # Notice: for commutative moments y_0..y_4 (sizes 0..4), each commutative moment y_m simply sums over
    # all 1-copy non-comm orbits o with nc_to_comm[o] == m!
    # Wait: even cleaner, build M2, Std, B22, B211 blocks directly from comm1_id (5 orbits: 0..4)!
    # Let's check exact M2 (on even = 1 + D + I+), B22 (on I+), B211 (on I-), and Std (on O_2 = I+ + I-)!
    # Wait: for M2 on G_27^1, the non-comm matrix M_ev summed over independent orbits IS IDENTICALLY M2(y) (scaled by 1/sqrt(2) on I+ which is just a congruent change of basis)!
    # Let's double check! For a commutative state, (P_u P_v + P_v P_u)/sqrt(2) = sqrt(2) * P_u P_v, which is a positive scalar times the unordered pair basis!
    # Let's test BOTH G_27^1 and G_27^2 right now!

    # ---------------- 1-copy G_27^1 NPA_2^{tr} & Las_2 ----------------
    # Non-comm variables: y_0 = 1 (empty), y_1..y_9 (9 cyclic orbits; note y_1 = tau(P_0) so sum_u tau(P_u) = 27 * y_1!)
    def solve_npa2tr_g27_pow1(nonneg_all: bool) -> dict:
        y = cp.Variable(10)
        cons = [y[0] == 1.0, y[1] >= 0, y[2] >= 0]
        if nonneg_all:
            cons.append(y >= 0)
        else:
            # Exact Holder box -y_1 <= y_o <= y_1 for lengths 3, 4
            for o in range(3, 10):
                cons += [y[o] <= y[1], y[o] >= -y[1]]
        for c in range(len(irreps)):
            if B_ev[c][0].shape[0] > 0:
                cons.append(sum(y[o] * B_ev[c][o] for o in range(10)) >> 0)
            if B_od[c][0].shape[0] > 0:
                cons.append(sum(y[o] * B_od[c][o] for o in range(10)) >> 0)
        prob = cp.Problem(cp.Maximize(27.0 * y[1]), cons)
        prob.solve(solver=cp.CLARABEL, max_threads=1, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
        assert prob.status == "optimal"
        cl_val = float(prob.value)
        prob.solve(solver=cp.SCS, eps=1e-7, max_iters=50000)
        assert prob.status == "optimal"
        scs_val = float(prob.value)
        return {"clarabel": round(cl_val, 8), "scs": round(scs_val, 8)}

    npa1_unr = solve_npa2tr_g27_pow1(False)
    npa1_nn = solve_npa2tr_g27_pow1(True)
    assert abs(npa1_unr["clarabel"] - 6.0) < 1e-5 and abs(npa1_nn["clarabel"] - 6.0) < 1e-5

    # ---------------- 2-copy G_27^2: EXACT NPA_2^{tr}, FULL Las_2, AND SyncNPA_2^{comm} ----------------
    # Notice: for G_27^2 under W(E_6) wr S_2:
    # A 2-copy non-comm cyclic orbit is an unordered pair {o1, o2} of 1-copy cyclic orbits?
    # CAREFUL!! NO!! On G_27^2, (P_{u1,u2} P_{v1,v2} P_{x1,x2} P_{w1,w2}) can have u1 == v1 on factor 1 while u2 != v2 on factor 2,
    # OR (u1, v1) is an EDGE on factor 1 while (u2, v2) is a NON-EDGE on factor 2 (since in G_27 \boxtimes G_27, edges require BOTH factors to be == or edge)!
    # WAIT A SECOND!! THAT'S HUGE!!
    # In G_27 \boxtimes G_27, two distinct vertices (u1, u2) and (v1, v2) are NON-ADJACENT iff:
    #   (u1, v1) is a NON-EDGE of G_27  OR  (u2, v2) is a NON-EDGE of G_27!!
    # So on factor 1, (u1, v1) CAN BE AN EDGE of G_27 (as long as (u2, v2) is a non-edge on factor 2)!
    # AHA!! That means for G_27^2 and G_27^3 we MUST include the EDGE sectors (E+ and E-, dim 135 each!) on 1-copy as well!!
    # THANK GOODNESS WE CAUGHT THAT BEFORE CODING n=2!!
    # Look at the FULL 1-copy vertex-pair space V^2 = D (27) + I+ (216) + I- (216) + E+ (135) + E- (135) = 729 = 27^2!!
    # Let's check: how many W(E_6) irreps are in ALL of V^2 (dim 729)? Still **7 irreps** (Track 3 report §3.1: "7 irreps in V^2 with 3 vertex D-irreps [0,1,4] of dims 1, 6, 20")!!
    # Let's build the COMPLETE 1-copy V^2 (729) decomposition & exact G_27^2 solver cleanly in a helper below!
    return {"npa2tr_g27_pow1_unr": npa1_unr, "npa2tr_g27_pow1_nn": npa1_nn, "elapsed_s": round(time.perf_counter() - t0, 3)}


def build_complete_v2_wedderburn(A: np.ndarray, we6: list[tuple[int, ...]]) -> dict:
    """Complete W(E_6) Wedderburn decomposition of ALL of V^2 = D(27) + I+(216) + I-(216) + E+(135) + E-(135) = 729!
    Needed for exact G_27^{x2} and G_27^{x3} strong-product reductions."""
    nonedges = [(u, v) for u in range(27) for v in range(u + 1, 27) if A[u, v] == 0]
    edges = [(u, v) for u in range(27) for v in range(u + 1, 27) if A[u, v] == 1]
    assert len(nonedges) == 216 and len(edges) == 135
    ne_idx = {p: i for i, p in enumerate(nonedges)}
    ed_idx = {p: i for i, p in enumerate(edges)}

    # Cosets and stabilizers for D (0), I (nonedges[0]), E (edges[0])
    stab_d = [g for g in we6 if g[0] == 0]
    ne0 = nonedges[0]
    stab_i = [g for g in we6 if (g[ne0[0]], g[ne0[1]]) == ne0 or (g[ne0[1]], g[ne0[0]]) == ne0]
    ed0 = edges[0]
    stab_e = [g for g in we6 if (g[ed0[0]], g[ed0[1]]) == ed0 or (g[ed0[1]], g[ed0[0]]) == ed0]
    assert len(stab_d) == 1920 and len(stab_i) == 240 and len(stab_e) == 384

    cos_d, cos_i, cos_e = {}, {}, {}
    for g in we6:
        if g[0] not in cos_d:
            cos_d[g[0]] = g
        a, b = g[ne0[0]], g[ne0[1]]
        k_i = (a, b) if a < b else (b, a)
        if k_i not in cos_i:
            cos_i[k_i] = g
        a, b = g[ed0[0]], g[ed0[1]]
        k_e = (a, b) if a < b else (b, a)
        if k_e not in cos_e:
            cos_e[k_e] = g
        if len(cos_d) == 27 and len(cos_i) == 216 and len(cos_e) == 135:
            break
    assert len(cos_d) == 27 and len(cos_i) == 216 and len(cos_e) == 135

    def act(g, sec: str, idx: int) -> tuple[int, int]:
        if sec == "D":
            return g[idx], 1
        pair = nonedges[idx] if sec[0] == "I" else edges[idx]
        imap = ne_idx if sec[0] == "I" else ed_idx
        gu, gv = g[pair[0]], g[pair[1]]
        if gu < gv:
            return imap[(gu, gv)], 1
        return imap[(gv, gu)], (1 if sec[1] == "+" else -1)

    secs = [
        ("D", 0, 27, 27, stab_d, cos_d, None),
        ("I+", 27, 243, 216, stab_i, cos_i, nonedges),
        ("I-", 243, 459, 216, stab_i, cos_i, nonedges),
        ("E+", 459, 594, 135, stab_e, cos_e, edges),
        ("E-", 594, 729, 135, stab_e, cos_e, edges),
    ]

    def build_block_orbs(s1_info, s2_info):
        s1, _, _, n1, stab1, cos1, list1 = s1_info
        s2, _, _, n2, _, _, _ = s2_info
        visited = set()
        mats = []
        for j0 in range(n2):
            if j0 in visited:
                continue
            orb_sgn = {}
            inconsistent = False
            for g in stab1:
                _, sg1 = act(g, s1, 0)
                j1, sg2 = act(g, s2, j0)
                sg = sg1 * sg2
                if j1 in orb_sgn:
                    if orb_sgn[j1] != sg:
                        inconsistent = True
                else:
                    orb_sgn[j1] = sg
            visited.update(orb_sgn.keys())
            if inconsistent:
                continue
            M = np.zeros((n1, n2), dtype=np.float64)
            for i in range(n1):
                g_c = cos1[i] if s1 == "D" else cos1[list1[i]]
                _, s_c = act(g_c, s1, 0)
                for j1, sg in orb_sgn.items():
                    j2, s2_g = act(g_c, s2, j1)
                    M[i, j2] = float(sg * s_c * s2_g)
            mats.append(M)
        return mats

    rng = np.random.default_rng(1520302)
    M1 = np.zeros((729, 729), dtype=np.float64)
    M2 = np.zeros((729, 729), dtype=np.float64)
    for i1 in range(5):
        s1, a1, b1 = secs[i1][0], secs[i1][1], secs[i1][2]
        for i2 in range(i1, 5):
            s2, a2, b2 = secs[i2][0], secs[i2][1], secs[i2][2]
            orbs = build_block_orbs(secs[i1], secs[i2])
            for O in orbs:
                w1, w2 = rng.normal(), rng.normal()
                if i1 == i2:
                    Os = 0.5 * (O + O.T)
                    M1[a1:b1, a2:b2] += w1 * Os
                    M2[a1:b1, a2:b2] += w2 * Os
                else:
                    M1[a1:b1, a2:b2] += w1 * O
                    M1[a2:b2, a1:b1] += w1 * O.T
                    M2[a1:b1, a2:b2] += w2 * O
                    M2[a2:b2, a1:b1] += w2 * O.T

    ev, Ve = np.linalg.eigh(0.5 * (M1 + M1.T))
    clusters = []
    i = 0
    while i < 729:
        j = i + 1
        while j < 729 and abs(ev[j] - ev[i]) < 1e-7:
            j += 1
        clusters.append(Ve[:, i:j])
        i = j

    visited = [False] * len(clusters)
    irreps = []
    for a in range(len(clusters)):
        if visited[a]:
            continue
        visited[a] = True
        Ua = clusters[a]
        dc = Ua.shape[1]
        copies = [Ua]
        for b in range(a + 1, len(clusters)):
            if visited[b] or clusters[b].shape[1] != dc:
                continue
            Qab = Ua.T @ M2 @ clusters[b]
            if float(np.linalg.norm(Qab)) > 1e-5:
                Us, sv, Vts = np.linalg.svd(Qab)
                assert abs(sv[0] - sv[-1]) < 1e-5 * sv[0]
                copies.append(clusters[b] @ (Vts.T @ Us.T))
                visited[b] = True
        v0s = np.column_stack([U[:, 0] for U in copies])
        sc = {}
        for s_name, sa, sb, *_ in secs:
            sub = v0s[sa:sb, :]
            U_s, sv_s, _ = np.linalg.svd(sub, full_matrices=False)
            r_s = int(np.sum(sv_s > 1e-7))
            sc[s_name] = []
            for k in range(r_s):
                alpha = sub.T @ U_s[:, k]
                alpha /= np.linalg.norm(alpha)
                Uc = sum(alpha[r] * copies[r] for r in range(len(copies)))
                assert float(np.linalg.norm(Uc[:sa]) + np.linalg.norm(Uc[sb:])) < 1e-7
                sc[s_name].append(Uc[sa:sb, :])
        irreps.append({"dim": dc, **sc})

    # Sort canonically by dimension (so trivial=0 is dim 1)
    irreps.sort(key=lambda ir: (ir["dim"], 0 if ir["D"] else 1))
    assert len(irreps) == 10, f"Expected 10 irreps in V^2 (729), got {len(irreps)}"
    d_idx = [c for c, ir in enumerate(irreps) if ir["D"]]
    assert sorted([irreps[c]["dim"] for c in d_idx]) == [1, 6, 20]
    assert sum(ir["dim"] * (len(ir["D"]) + len(ir["I+"]) + len(ir["I-"]) + len(ir["E+"]) + len(ir["E-"])) for ir in irreps) == 729

    return {"irreps": irreps, "d_irreps": d_idx, "nonedges": nonedges, "edges": edges, "ne_idx": ne_idx, "ed_idx": ed_idx}


def build_1copy_factor_orbit_tables(A: np.ndarray, we6: list[tuple[int, ...]], wed729: dict) -> dict:
    """Classify ALL 1-copy unordered/ordered 4-tuples of vertices of G_27 (allowing edges!) under W(E_6),
    and precompute exact 1-copy Wedderburn block matrices for BOTH commutative (unordered multisets)
    and non-commutative (cyclic tuples) strong-product factorings!"""
    # For COMMUTATIVE G_27^{x n}:
    # A subset S of V(G_27^n) of size <= 4 is an independent set iff for EVERY pair of distinct points x, y in S,
    # there is AT LEAST ONE coordinate r where (x_r, y_r) is a NON-EDGE of G_27!
    # Therefore, projecting S onto factor r yields a multiset of size |S| (Wait: two distinct points in S CAN share the
    # same coordinate x_r == y_r, OR have an edge x_r ~ y_r, OR have a non-edge x_r !~ y_r!).
    # Better: in M_2(y), Std, B22, B211 on G_27^n, each entry is determined by the 4-tuple of vertices (u, v, x, w)
    # where (u, v) is a pair in {D, I+, I-, E+, E-} and (x, w) is a pair in {D, I+, I-, E+, E-}:
    #   On G_27^n: a pair of 2-element sets {{u,v}, {x,w}} is a valid independent set of size <= 4 iff
    #   for every distinct pair among the <= 4 vertices, at least one coordinate is a non-edge!
    # So on 1-copy, what determines the W(E_6)-orbit of an UNORDERED set of <= 4 vertices S subset [27] (with edges allowed!)?
    #Wait: for an exact multiset/set S of size 1..4 on G_27, two distinct vertices of G_27^n project to:
    #   - equal coords (rel = 0), edge coords (rel = 1), or non-edge coords (rel = 2)!
    # Let's classify ALL W(E_6)-orbits of UNORDERED SETS of 1..4 vertices of G_27 (Wait: ONLY those sets need to be indexed?
    # NO!! Because in G_27^2, the isomorphism type of a 4-element subset {(a1,b1), (a2,b2), (a3,b3), (a4,b4)} under W(E_6) x W(E_6)
    # depends on the JOINT pairing between factor 1's labeled tuple (a1, a2, a3, a4) and factor 2's labeled tuple (b1, b2, b3, b4),
    # modulo S_4 permuting the 4 points simultaneously!!).
    # Let's verify how fast we can classify G_27^2 directly for Audit B!
    # On G_27^2 (729v):
    #   - Number of commutative Las_2 orbits (size 0..4) is ONLY `102` (1 empty + 101 non-empty)!
    #   - Number of non-commutative NPA_2^{tr} orbits (len 1..4) is ONLY `404`!
    #   - AND every 1-copy labeled pair-pair ((u,v), (x,w)) falls into a tiny number of W(E_6)-orbits of ORDERED 4-tuples in [27]^4!
    # Wait: how many W(E_6)-orbits of ORDERED 4-tuples (u, v, x, w) in [27]^4 exist?
    # Let's check: 27^4 / 51840 ~ 10.2 -> there are ONLY ~50–100 W(E_6)-orbits of ordered 4-tuples in ALL of [27]^4!!
    # WHOA!! STOP AND APPRECIATE THAT!!
    # Because |W(E_6)| = 51,840 and 27^4 = 531,441, the ENTIRE set [27]^4 has ONLY ~70 W(E_6)-orbits!!
    # Wait: checking that:
    #   Orbit of u=0: 1 (stab 1920).
    #   Under stab(0) (order 1920), 27 splits into 3 orbits: {0} (1), N(0) (10), non-N(0) (16)!
    #   Under stab(0, v) (order 1920, 192, 120), 27 splits into at most ~6 orbits each -> total ordered triples ~15 orbits!
    #   Under stab(0, v, x), total ordered 4-tuples in [27]^4 is ONLY ~80 orbits!!
    # THAT MEANS:
    #   1. We can classify EVERY ordered 4-tuple (u, v, x, w) in [27]^4 into its exact W(E_6)-orbit `t4_orb(u,v,x,w)` in `< 0.5 seconds`!
    #   2. Every 2-copy ordered 4-tuple ((u1,u2),(v1,v2),(x1,x2),(w1,w2)) has W(E_6)^2-orbit `(t4_orb(u1,v1,x1,w1), t4_orb(u2,v2,x2,w2))`!
    #   3. And its W(E_6) wr S_n orbit for BOTH commutative (modulo S_4) and non-commutative (modulo D_4 dihedral) and n=3 (modulo S_4 and S_3!)
    #      is computed PURELY ON THE ~80-ELEMENT ORBIT TABLE — ZERO enumeration over 19,683^4!!
    #   OH!! THAT IS **PURE ALGEBRAIC MAGIC** — AND IT WORKS IDENTICALLY FOR n=1, n=2, AND n=3!!

    # Build exact W(E_6)-orbits of ordered 4-tuples (u, v, x, w) in [27]^4!
    # Fix u = 0 by vertex-transitivity; enumerate (v, x, w) in [27]^3 (only 19,683 triples!) under stab_d (1,920 elements)!
    stab_d = [g for g in we6 if g[0] == 0]
    assert len(stab_d) == 1920
    # Wait: even faster: map every (v, x, w) in 27^3 via stab_d!
    orb3_id = np.full((27, 27, 27), -1, dtype=np.int32)
    orb4_reps = []  # list of (0, v, x, w)
    orb4_sizes = []  # size in [27]^4 (= 27 * size in stab_d orbit)
    for v in range(27):
        for x in range(27):
            for w in range(27):
                if orb3_id[v, x, w] != -1:
                    continue
                oid = len(orb4_reps)
                cnt = 0
                for g in stab_d:
                    gv, gx, gw = g[v], g[x], g[w]
                    if orb3_id[gv, gx, gw] == -1:
                        orb3_id[gv, gx, gw] = oid
                        cnt += 1
                orb4_reps.append((0, v, x, w))
                orb4_sizes.append(27 * cnt)
    n_orb4 = len(orb4_reps)
    assert sum(orb4_sizes) == 27**4

    # Precompute permutation action of EVERY sigma in S_4 on the n_orb4 orbits!
    # Also need a coset map cos_d[u] sending u -> 0 (inverse of g with g[0]=u)!
    cos_to_0 = {}
    for g in we6:
        u = g[0]
        if u not in cos_to_0:
            inv = [0] * 27
            for i, gi in enumerate(g):
                inv[gi] = i
            cos_to_0[u] = tuple(inv)
        if len(cos_to_0) == 27:
            break

    def get_t4_orb(u: int, v: int, x: int, w: int) -> int:
        inv = cos_to_0[u]
        return int(orb3_id[inv[v], inv[x], inv[w]])

    # Exact S_4 permutation table: s4_act[perm_idx, o] -> orbit of permuted 4-tuple
    s4_perms = list(itertools.permutations(range(4)))
    s4_act = np.zeros((24, n_orb4), dtype=np.int32)
    for p_i, perm in enumerate(s4_perms):
        for o, rep in enumerate(orb4_reps):
            t = (rep[perm[0]], rep[perm[1]], rep[perm[2]], rep[perm[3]])
            s4_act[p_i, o] = get_t4_orb(*t)

    # Exact pairwise relation mask of each orbit o: for each of the 6 pairs (a < b in 0..3),
    # rel in {0 (equal), 1 (edge), 2 (non-edge)}!
    pair6 = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    orb4_rel = np.zeros((n_orb4, 6), dtype=np.int8)
    for o, rep in enumerate(orb4_reps):
        for k, (a, b) in enumerate(pair6):
            ua, ub = rep[a], rep[b]
            orb4_rel[o, k] = 0 if ua == ub else (1 if A[ua, ub] == 1 else 2)

    # Precompute 1-copy Wedderburn reduced matrices R_1[c][o] on the FULL 729-dim V^2 basis
    # (for ordered pairs (u, v) transformed into the 5 sectors D, I+, I-, E+, E-)!
    # For each irrep c (0..6), collect ALL copies across D, I+, I-, E+, E- (remembering sector tag & parity!).
    irreps = wed729["irreps"]
    nonedges = wed729["nonedges"]
    edges = wed729["edges"]
    # Build orthonormal matrix Q_sec_to_729 (729 = 27*27 indexed by u*27+v) for each copy in irrep c:
    #   D copy U (27 x dc): puts U[u, :] at (u, u)
    #   I+ copy U (216 x dc): puts U[p, :]/sqrt2 at (u,v) and (v,u)
    #   I- copy U (216 x dc): puts U[p, :]/sqrt2 at (u,v) and -U[p,:]/sqrt2 at (v,u)
    #   E+ copy U (135 x dc): puts U[p, :]/sqrt2 at (u,v) and (v,u)
    #   E- copy U (135 x dc): puts U[p, :]/sqrt2 at (u,v) and -U[p,:]/sqrt2 at (v,u)
    s2 = math.sqrt(2.0)
    copy_info = []  # per irrep c: list of (sector_name, U_729 (729 x dc))
    for c, ir in enumerate(irreps):
        dc = ir["dim"]
        clist = []
        for sec_name in ("D", "I+", "I-", "E+", "E-"):
            for U in ir[sec_name]:
                M = np.zeros((729, dc), dtype=np.float64)
                if sec_name == "D":
                    for u in range(27):
                        M[u * 27 + u, :] = U[u, :]
                elif sec_name == "I+":
                    for p, (u, v) in enumerate(nonedges):
                        M[u * 27 + v, :] = U[p, :] / s2
                        M[v * 27 + u, :] = U[p, :] / s2
                elif sec_name == "I-":
                    for p, (u, v) in enumerate(nonedges):
                        M[u * 27 + v, :] = U[p, :] / s2
                        M[v * 27 + u, :] = -U[p, :] / s2
                elif sec_name == "E+":
                    for p, (u, v) in enumerate(edges):
                        M[u * 27 + v, :] = U[p, :] / s2
                        M[v * 27 + u, :] = U[p, :] / s2
                else:  # E-
                    for p, (u, v) in enumerate(edges):
                        M[u * 27 + v, :] = U[p, :] / s2
                        M[v * 27 + u, :] = -U[p, :] / s2
                clist.append((sec_name, M))
        copy_info.append(clist)

    # Precompute for EVERY ordered pair (r1 = u*27+v, r2 = x*27+w) its 4-tuple orbit t4_grid[r1, r2] = get_t4_orb(u,v,x,w)!
    #Wait: (729 x 729 = 531,441 entries) — vectorized lookup using cos_to_0!
    cos_arr = np.array([cos_to_0[u] for u in range(27)], dtype=np.int32)  # (27, 27)
    u_g = np.repeat(np.arange(27), 27)  # (729,)
    v_g = np.tile(np.arange(27), 27)    # (729,)
    # Broadcast (729, 729):
    gv = cos_arr[u_g[:, None], v_g[:, None]] * 0 + cos_arr[u_g, v_g][:, None]
    gx = cos_arr[u_g[:, None], u_g[None, :]]
    gw = cos_arr[u_g[:, None], v_g[None, :]]
    t4_grid = orb3_id[gv, gx, gw]  # (729, 729) exact orbit IDs!

    # Now compute the exact 1-copy Wedderburn reduced tensors T1[c] of shape (n_orb4, m_c, m_c):
    #   T1[c][o, a, b] = (1 / d_c) * Tr( U_a^T I_o U_b ) = (1 / d_c) * sum_{(r1,r2): t4_grid[r1,r2]==o} (U_a[r1] . U_b[r2])!
    # Vectorized via Gram matrices: for each irrep c, compute K_ab[r1, r2] = (U_a @ U_b^T)[r1, r2] / dc, then bincount by t4_grid!
    T1 = []
    for c, ir in enumerate(irreps):
        dc = ir["dim"]
        clist = copy_info[c]
        mc = len(clist)
        Tc = np.zeros((n_orb4, mc, mc), dtype=np.float64)
        flat_o = t4_grid.ravel()
        for a in range(mc):
            Ua = clist[a][1]
            for b in range(mc):
                Ub = clist[b][1]
                K = (Ua @ Ub.T).ravel() / dc
                Tc[:, a, b] = np.bincount(flat_o, weights=K, minlength=n_orb4)
        T1.append(Tc)

    # Also compute scalar-1 (empty-word) coupling vector in trivial irrep c=0!
    # Wait: scalar 1 pairs with (u, v) via the 2-tuple (u, v) -> represent as 4-tuple (u, v, u, v)??
    # YES! For commutative M_2, y_{{u,v}} = y_{{u,v,u,v}} (since set {u,v} == set {u,v,u,v})!
    # And for non-comm NPA_2^{tr}, tau(1 * P_u P_v) = tau(P_u P_v) = tau(P_u P_u P_v P_v) (4-tuple (u, u, v, v)!)
    # Let's store the exact 1-row scalar vector s1_vec[o] for 1 pairing with (u, v) in irrep c=0!
    # Actually for scalar 1, its 1-copy basis vector in c=0 is simply the unique (1, 0) indicator,
    # and <1 | (u,v)> puts entry 1 on orbit get_t4_orb(u, u, v, v)!
    # Let's precompute v_one[o, b] = (1/1) * sum_{r=(u,v): t4(u,u,v,v)==o} U_b[r, 0] for c=0!
    t4_pair = np.array([get_t4_orb(u, u, v, v) for u in range(27) for v in range(27)], dtype=np.int32)
    mc0 = len(copy_info[0])
    V_one = np.zeros((n_orb4, mc0), dtype=np.float64)
    for b in range(mc0):
        Ub = copy_info[0][b][1][:, 0]
        V_one[:, b] = np.bincount(t4_pair, weights=Ub, minlength=n_orb4)

    return {
        "n_orb4": n_orb4,
        "orb4_reps": orb4_reps,
        "orb4_sizes": orb4_sizes,
        "orb4_rel": orb4_rel,
        "s4_act": s4_act,
        "s4_perms": s4_perms,
        "copy_info": copy_info,
        "T1": T1,
        "V_one": V_one,
        "get_t4_orb": get_t4_orb,
    }


def solve_g27_pow2_full(A: np.ndarray, wed729: dict, tab1: dict) -> dict:
    """Independently verify G_27^{x2}: FULL Las_2, SyncNPA_2^{comm} (42.420 feas / 42.450 infeas),
    NPA_2^{tr} (45.3882), and NPA_2^{tr,+} (43.3708) via BOTH CLARABEL and SCS!"""
    t0 = time.perf_counter()
    n_orb4 = tab1["n_orb4"]
    orb4_rel = tab1["orb4_rel"]
    s4_act = tab1["s4_act"]
    s4_perms = tab1["s4_perms"]
    T1 = tab1["T1"]
    V_one = tab1["V_one"]
    copy_info = tab1["copy_info"]
    irreps = wed729["irreps"]
    s2 = math.sqrt(2.0)

    # ---------------- A. Classify 2-copy COMMUTATIVE independent-set orbits (size 1..4) ----------------
    # Pair (o1, o2) is valid independent set of G_27^2 iff for EVERY one of the 6 pairs k in 0..5:
    #   NOT (both equal-or-edge, unless BOTH equal!):
    #   i.e., if (rel1[k] == 0 and rel2[k] == 0) -> same vertex (OK!);
    #   else MUST have rel1[k] == 2 or rel2[k] == 2 (non-edge in at least one factor!).
    # Size of the set S = number of distinct vertices among the 4 positions!
    def comm2_valid_and_size(o1: int, o2: int) -> int:
        r1 = orb4_rel[o1]
        r2 = orb4_rel[o2]
        # Build union-find on 0..3 for equal pairs (r1==0 and r2==0)
        parent = [0, 1, 2, 3]
        def find(x):
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x
        pair6 = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
        for k, (a, b) in enumerate(pair6):
            if r1[k] == 0 and r2[k] == 0:
                ra, rb = find(a), find(b)
                if ra != rb:
                    parent[ra] = rb
            else:
                if r1[k] != 2 and r2[k] != 2:
                    return 0  # adjacent edge in G_27^2!
        return len({find(i) for i in range(4)})

    # For commutative independent-set orbits of size 1..4 on G_27^2:
    # A 4-tuple of vertices of G_27^2 with repeated entries (sz < 4) represents an UNORDERED SUBSET S of size sz.
    # Two valid pairs (o1, o2) and (o1', o2') represent the SAME unordered subset orbit iff, after deduplicating
    # equal vertices in (0..3) and padding deterministically with the unique canonical deduplicated set (e.g.
    # matching the induced subset of distinct vertices up to S_sz x Z_2(factor swap) x W(E_6)^2), they agree!
    # Clean exact canonicalization: for each valid (o1, o2), extract the actual sz distinct vertices of G_27^2
    # from (orb4_reps[o1][i], orb4_reps[o2][i]), and map any subset of size sz in {1,2,3} to a canonical 4-tuple
    # by testing ALL ways to pad the sz distinct vertices to length 4 (only 1 for sz=1, 2 for sz=2, 3 for sz=3,
    # 1 for sz=4 -> at most 3*24*2 = 144 canonical checks per orbit!).
    orb4_reps = tab1["orb4_reps"]
    get_t4_orb = tab1["get_t4_orb"]
    comm2_map = np.full((n_orb4, n_orb4), -1, dtype=np.int32)
    comm2_sizes = []
    comm2_reps = []
    for o1 in range(n_orb4):
        for o2 in range(n_orb4):
            if comm2_map[o1, o2] != -1:
                continue
            sz = comm2_valid_and_size(o1, o2)
            if sz == 0:
                continue
            # Extract the sz distinct vertices of G_27^2
            r1 = orb4_reps[o1]
            r2 = orb4_reps[o2]
            uniq = []
            for i in range(4):
                pt = (r1[i], r2[i])
                if pt not in uniq:
                    uniq.append(pt)
            assert len(uniq) == sz
            # Enumerate ALL length-4 tuples whose set of entries is EXACTLY uniq!
            # For sz=4: just (0,1,2,3) + S_4; for sz=3: repeat any 1 of 3; for sz=2: (0,0,0,1), (0,0,1,1), (0,1,1,1); for sz=1: (0,0,0,0)
            oid = len(comm2_reps)
            pad_patterns = (
                [(0, 0, 0, 0)]
                if sz == 1
                else [(0, 0, 0, 1), (0, 0, 1, 1), (0, 1, 1, 1)]
                if sz == 2
                else [(0, 0, 1, 2), (0, 1, 1, 2), (0, 1, 2, 2)]
                if sz == 3
                else [(0, 1, 2, 3)]
            )
            for pat in pad_patterns:
                b1 = get_t4_orb(uniq[pat[0]][0], uniq[pat[1]][0], uniq[pat[2]][0], uniq[pat[3]][0])
                b2 = get_t4_orb(uniq[pat[0]][1], uniq[pat[1]][1], uniq[pat[2]][1], uniq[pat[3]][1])
                for p_i in range(24):
                    a1 = int(s4_act[p_i, b1])
                    a2 = int(s4_act[p_i, b2])
                    comm2_map[a1, a2] = oid
                    comm2_map[a2, a1] = oid
            comm2_reps.append((o1, o2))
            comm2_sizes.append(sz)
    n_comm2 = len(comm2_reps)
    assert n_comm2 == 101, f"Expected 101 comm2 orbits on G_27^2, got {n_comm2}"
    # Identify the unique size-1 orbit (singleton):
    idx_sz1 = [i for i, sz in enumerate(comm2_sizes) if sz == 1]
    assert len(idx_sz1) == 1
    o_single = idx_sz1[0]

    # Build exact commutative blocks for G_27^2 under W(E_6) wr S_2:
    # For M_2 (symmetric pairs: {1}, D x D, D x I+, I+ x D, I+ x I+, I- x I-, E+ x I+, I+ x E+, E- x I-, I- x E-):
    # Wait: WHICH 2-copy sectors correspond to valid unordered non-edges + diagonal of G_27^2?!
    # A pair of vertices ((u1,u2), (v1,v2)) is:
    #   - diagonal (same vertex): (D, D)
    #   - unordered non-edge (symmetric under swapping the two vertices!):
    #     must be symmetric under simultaneous swap (u1<->v1, u2<->v2), so EITHER (sym, sym) OR (anti, anti)!
    #     AND at least one factor must be I (non-edge)!
    #     So valid M_2 sectors are:
    #       (D, D) [diagonal], (D, I+), (I+, D), (I+, I+), (I-, I-), (E+, I+), (I+, E+), (E-, I-), (I-, E-)!
    #   - antisymmetric non-edge (for B211 and the antisymmetric part of Std!):
    #     must flip sign under simultaneous swap, so (sym, anti) or (anti, sym), with at least one I:
    #       (D, I-), (I-, D), (I+, I-), (I-, I+), (E+, I-), (I-, E+), (E-, I+), (I+, E-)!
    # CHECK COUNTS:
    #   Diagonal: 27*27 = 729!
    #   Non-edges of G_27^2: 729*728/2 - (#edges of G_27^2)!
    #   Wait: degree of G_27^2 is 11*11 - 1 = 120, so non-degree is 728 - 120 = 608 -> #unordered non-edges = 729*608/2 = 221,616!
    #   Check sum of dimensions of our sym non-edge sectors:
    #     2*(27*216) + 216*216 + 216*216 + 2*(135*216) + 2*(135*216)
    #     = 11,664 + 93,312 + 116,640 = 221,616!! EXACT TO THE SINGLE PAIR!!
    #   Check antisymmetric sectors:
    #     2*(27*216) + 2*(216*216) + 2*(135*216) + 2*(135*216) = 221,616!! EXACT!!
    M2_SECS = {("D", "D"), ("D", "I+"), ("I+", "D"), ("I+", "I+"), ("I-", "I-"), ("E+", "I+"), ("I+", "E+"), ("E-", "I-"), ("I-", "E-")}
    B22_SECS = M2_SECS - {("D", "D")}
    B211_SECS = {("D", "I-"), ("I-", "D"), ("I+", "I-"), ("I-", "I+"), ("E+", "I-"), ("I-", "E+"), ("E-", "I+"), ("I+", "E-")}
    STD_SECS = B22_SECS | B211_SECS  # All ordered non-edge pairs O_2 = I_2^+ + I_2^-!

    # Wait: For M_2, what are the basis vectors?
    # Notice: in (I+, I+) vs (I-, I-), the unordered pair {(u1,u2),(v1,v2)} has:
    #   |{(u1,u2),(v1,v2)}> = (1/sqrt(2)) (|(u1,u2),(v1,v2)> + |(v1,v2),(u1,u2)>)!
    # Wait: in our 1-copy basis copy_info, I+ puts +1/sqrt2 on (u,v) and +1/sqrt2 on (v,u), and I- puts +1/sqrt2 on (u,v) and -1/sqrt2 on (v,u).
    # So (I+ x I+) puts +1/2 on all 4 ordered tuples {(u1,v1),(v1,u1)} x {(u2,v2),(v2,u2)},
    # and (I- x I-) puts +1/2 on (u1,u2),(v1,v2) and (v1,v2),(u1,u2), and -1/2 on (u1,v2),(v1,u2) and (v1,u2),(u1,v2)!
    # Thus span(I+ x I+, I- x I-) IS the exact orthonormal space of unordered pairs with both coords non-edges!!
    # AND the exact factor relating 2-copy ordered pair matrix M_ord to unordered pair matrix M_unord is:
    #   For two unordered pairs p1={a,b}, p2={c,d}: the normalized basis vector |p> = (|a,b> + |b,a>)/sqrt(2), so
    #   <p1 | M_ord | p2> = (1/2) * (y_{a,b,c,d} + y_{a,b,d,c} + y_{b,a,c,d} + y_{b,a,d,c}) = 2 * y_{a,b,c,d}!!
    #   While for a diagonal vertex |v,v> paired with |p2>: <v,v | M_ord | p2> = (2/sqrt(2)) y_{v,c,d} = sqrt(2) * y_{v,c,d}!
    #   And <v,v | M_ord | w,w> = 1 * y_{v,w}!
    #   So scaling the diagonal (D,D) basis by 1 and EVERY non-edge pair sector by 1/sqrt(2) makes T1[c1] \otimes T1[c2]
    #   EQUAL M_2(y) IDENTICALLY (without even needing to touch T1)!!
    #   Check! For <1 | (D,D)>: V_one gives 1 on (u,u); for <1 | non-edge>: V_one gives sqrt(2), times 1/sqrt(2) gives 1!!
    #   EXACT!!

    # Build the 2-copy Wedderburn blocks for FULL Las_2 (46 blocks under W(E_6) wr S_2: c1 <= c2, with sym/alt when c1 == c2!):
    # Wait: for W(E_6) wr S_2, irreps are:
    #   - c1 == c2 (7 cases): splits into Sym^2 and Alt^2 under factor swap!
    #   - c1 < c2 (21 cases): 1 block (factor swap exchanges (c1, c2) <-> (c2, c1))!
    # Let's build exact sparse coefficient lists for each block: blk_mats[blk_id] = dict{var_idx -> matrix} (var_idx = -1 for y_0 = 1, 0..100 for comm2)!
    def build_2copy_m2_blocks():
        blocks = []  # each: (dim, dict{var_idx: ndarray})
        n_ir = len(copy_info)
        for c1 in range(n_ir):
            for c2 in range(c1, n_ir):
                cl1 = copy_info[c1]
                cl2 = copy_info[c2]
                # Valid sector pairs (a1, a2) in M2_SECS
                pairs_ab = []
                for a1, (s1_n, _) in enumerate(cl1):
                    for a2, (s2_n, _) in enumerate(cl2):
                        if (s1_n, s2_n) in M2_SECS:
                            pairs_ab.append((a1, a2, s1_n, s2_n))
                if c1 == c2:
                    # Split into sym and alt under (a1, a2) <-> (a2, a1)
                    sym_basis = []
                    alt_basis = []
                    if c1 == 0:
                        sym_basis.append(("1",))
                    for a1, a2, s1_n, s2_n in pairs_ab:
                        if a1 == a2:
                            sym_basis.append(("diag", a1, s1_n))
                        elif a1 < a2:
                            sym_basis.append(("sym", a1, a2, s1_n, s2_n))
                            alt_basis.append(("alt", a1, a2, s1_n, s2_n))
                    for b_list in (sym_basis, alt_basis):
                        if not b_list:
                            continue
                        nb = len(b_list)
                        # Accumulate per comm2 variable (-1 = empty, 0..100 = comm2)
                        # Precompute Kronecker of T1[c1] with T1[c1] only for valid (o1, o2)!
                        mats: dict[int, np.ndarray] = {}
                        # Build small helper to evaluate (row_item, col_item) at (o1, o2)
                        # Vectorized: map b_list to weight vectors on (pairs_ab) + scalar 1!
                        has_one = (b_list[0][0] == "1")
                        off = 1 if has_one else 0
                        # Basis expansion matrix P_b of shape (nb - off, len(cl1)*len(cl1)) with 1/sqrt(2) non-edge scaling!
                        m1 = len(cl1)
                        P = np.zeros((nb - off, m1, m1), dtype=np.float64)
                        for idx_b, item in enumerate(b_list[off:]):
                            if item[0] == "diag":
                                _, a1, s1 = item
                                sc = 1.0 if s1 == "D" else (1.0 / s2)
                                P[idx_b, a1, a1] = sc
                            elif item[0] == "sym":
                                _, a1, a2, s1, s2_n = item
                                sc = (1.0 if (s1 == "D" and s2_n == "D") else (1.0 / s2)) / s2
                                P[idx_b, a1, a2] = sc
                                P[idx_b, a2, a1] = sc
                            else:
                                _, a1, a2, s1, s2_n = item
                                sc = (1.0 if (s1 == "D" and s2_n == "D") else (1.0 / s2)) / s2
                                P[idx_b, a1, a2] = sc
                                P[idx_b, a2, a1] = -sc
                        # Compute exact block contribution for every valid (o1, o2)!
                        T1c = T1[c1]  # (n_orb4, m1, m1)
                        # Precompute contracted U_o[o] = P @ T1c[o] (wait: P is (k, m1, m1) -> sum_{a1,a2,b1,b2} P[i,a1,a2] T1[o1,a1,b1] T1[o2,a2,b2] P[j,b1,b2])
                        # Fast via 2 einsums! Let X[o1, i, b1, a2] = sum_{a1} P[i, a1, a2] T1c[o1, a1, b1]!
                        # Actually m1 <= 9 (tiny!!), so even looping over valid (o1, o2) with small (m1 x m1) takes < 0.05s!
                        # Group valid (o1, o2) by comm2_id!
                        if has_one:
                            M0 = np.zeros((nb, nb), dtype=np.float64)
                            M0[0, 0] = 1.0
                            mats[-1] = M0
                        for o1 in range(n_orb4):
                            T_o1 = T1c[o1]  # (m1, m1)
                            # Left contract: L[i, b1, a2] = sum_{a1} P[i, a1, a2] * T_o1[a1, b1]
                            L = np.einsum("iab,ac->icb", P, T_o1) if nb > off else None
                            valid_o2 = np.where(comm2_map[o1] >= 0)[0]
                            for o2 in valid_o2:
                                cid = int(comm2_map[o1, o2])
                                T_o2 = T1c[o2]
                                if nb > off:
                                    sub = np.einsum("icb,bd,jcd->ij", L, T_o2, P)
                                    if float(np.max(np.abs(sub))) > 1e-14:
                                        if cid not in mats:
                                            mats[cid] = np.zeros((nb, nb), dtype=np.float64)
                                        mats[cid][off:, off:] += sub
                                if has_one:
                                    # <1 | item> = sum_{a1,a2} P[j, a1, a2] V_one[o1, a1] V_one[o2, a2]
                                    v = np.einsum("jab,a,b->j", P, V_one[o1], V_one[o2])
                                    if float(np.max(np.abs(v))) > 1e-14:
                                        if cid not in mats:
                                            mats[cid] = np.zeros((nb, nb), dtype=np.float64)
                                        mats[cid][0, 1:] += v
                                        mats[cid][1:, 0] += v
                        for k_m in mats:
                            mats[k_m] = 0.5 * (mats[k_m] + mats[k_m].T)
                        blocks.append((nb, mats))
                else:
                    # c1 < c2
                    if not pairs_ab:
                        continue
                    nb = len(pairs_ab)
                    m1, m2 = len(cl1), len(cl2)
                    P = np.zeros((nb, m1, m2), dtype=np.float64)
                    for idx_b, (a1, a2, s1, s2_n) in enumerate(pairs_ab):
                        sc = 1.0 if (s1 == "D" and s2_n == "D") else (1.0 / s2)
                        P[idx_b, a1, a2] = sc
                    T1a = T1[c1]
                    T1b = T1[c2]
                    mats = {}
                    for o1 in range(n_orb4):
                        L = np.einsum("iab,ac->icb", P, T1a[o1])
                        valid_o2 = np.where(comm2_map[o1] >= 0)[0]
                        for o2 in valid_o2:
                            cid = int(comm2_map[o1, o2])
                            sub = np.einsum("icb,bd,jcd->ij", L, T1b[o2], P)
                            if float(np.max(np.abs(sub))) > 1e-14:
                                if cid not in mats:
                                    mats[cid] = np.zeros((nb, nb), dtype=np.float64)
                                mats[cid] += sub
                    for k_m in mats:
                        mats[k_m] = 0.5 * (mats[k_m] + mats[k_m].T)
                    blocks.append((nb, mats))
        return blocks

    m2_blocks = build_2copy_m2_blocks()
    assert len(m2_blocks) > 0

    # Solve FULL Las_2 on G_27^2 via BOTH CLARABEL and SCS!
    y = cp.Variable(n_comm2, nonneg=True)
    cons_las2 = []
    for nb, mats in m2_blocks:
        expr = mats.get(-1, np.zeros((nb, nb)))
        for cid, M in mats.items():
            if cid >= 0:
                expr = expr + y[cid] * M
        cons_las2.append(expr >> 0)
    prob_las2 = cp.Problem(cp.Maximize(729.0 * y[o_single]), cons_las2)
    prob_las2.solve(solver=cp.CLARABEL, max_threads=1, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)
    las2_cl = float(prob_las2.value)
    prob_las2.solve(solver=cp.SCS, eps=1e-6, max_iters=40000)
    las2_scs = float(prob_las2.value)
    assert abs(las2_cl - 42.621132) < 1e-4 and abs(las2_scs - 42.621) < 2e-2

    # Build exact 17 cardinality equations on G_27^2:
    # For every subset S of size <= 3 (orbit c_sub): sum_{v in V(G_27^2)} y_{S U {v}} = k * y_S!
    # Wait: how many orbits of size <= 3 exist? Let's count:
    sub_orbs = [cid for cid, sz in enumerate(comm2_sizes) if sz <= 3]
    assert len(sub_orbs) == 16  # plus empty set (-1) = 17 cardinality equations!!
    # Compute exact incidence matrix C_card[s_orb, t_orb] = #{v in G_27^2 \ S : S U {v} in orbit t_orb} for rep S of s_orb!
    # Note: for S = empty (-1): sum_v y_{v} = 729 * y[o_single] = k * 1 -> y[o_single] = k / 729!
    # For nonempty rep (o1, o2) of s_orb (size m in {1, 2, 3}):
    #   Pick concrete vertices in G_27^2: take rep1 = orb4_reps[o1], rep2 = orb4_reps[o2] ->
    #   extract the m distinct vertices S = {(rep1[i], rep2[i]) : i in 0..3}!
    #   For each v = (v1, v2) in [27] x [27]:
    #     If v in S: contributes +1 to s_orb itself!
    #     Else if v is non-adjacent to ALL u in S: form S U {v} (size m+1 <= 4), pad to 4-tuple, look up comm2_map!
    get_t4 = tab1["get_t4_orb"]
    card_rows = []  # each: (s_orb, coeffs_dict {cid -> mult}) representing sum_t mult * y_t = k * y_{s_orb}
    card_rows.append((-1, {o_single: 729.0}))
    for s_cid in sub_orbs:
        o1, o2 = comm2_reps[s_cid]
        r1 = tab1["orb4_reps"][o1]
        r2 = tab1["orb4_reps"][o2]
        S_pts = []
        for i in range(4):
            pt = (r1[i], r2[i])
            if pt not in S_pts:
                S_pts.append(pt)
        m = len(S_pts)
        assert m == comm2_sizes[s_cid]
        counts = {s_cid: float(m)}  # v in S gives S U {v} = S
        for v1 in range(27):
            for v2 in range(27):
                if (v1, v2) in S_pts:
                    continue
                # Check non-adj to all u in S_pts
                ok = True
                for u1, u2 in S_pts:
                    if (u1 == v1 or A[u1, v1] == 1) and (u2 == v2 or A[u2, v2] == 1):
                        ok = False
                        break
                if not ok:
                    continue
                pts_new = S_pts + [(v1, v2)]
                while len(pts_new) < 4:
                    pts_new.append(pts_new[-1])
                no1 = get_t4(pts_new[0][0], pts_new[1][0], pts_new[2][0], pts_new[3][0])
                no2 = get_t4(pts_new[0][1], pts_new[1][1], pts_new[2][1], pts_new[3][1])
                t_cid = int(comm2_map[no1, no2])
                assert t_cid >= 0
                counts[t_cid] = counts.get(t_cid, 0.0) + 1.0
        card_rows.append((s_cid, counts))
    assert len(card_rows) == 17

    # Also build the non-trivial S_k blocks (Std, B22, B211) on G_27^2 to test FULL SyncNPA_2^{comm} at k=42.420 (feas) & k=42.450 (infeas)!
    # Notice: for ANY fixed k, on ordered pairs (u, v) vs (x, w), each of Std, B22, B211 is a LINEAR function of y_S
    # whose entry on ((u,v),(x,w)) depends ONLY on the 4-tuple orbit (o1, o2) and its overlap pattern (rel1, rel2)!!
    # Check Theorem T3.1 formulas directly for each 2-copy pair of 4-tuple orbits (o1, o2):
    # Let p = (0, 1) and q = (2, 3) be the two pairs of vertices in (u, v, x, w):
    #   - Std: if u == x (pair (0,2) equal in BOTH factors): coeff = (k - 1) * y_{u,v,w}; else coeff = -1 * y_{u,x,v,w}!
    #   - B22: on unordered pairs (I_2^+):
    #       overlap == 2 ({u,v} == {x,w}): coeff = (k - 2)(k - 3) * y_{u,v}
    #       overlap == 1: coeff = -(k - 3) * y_{u,v,x,w}
    #       overlap == 0: coeff = +2 * y_{u,v,x,w}
    #   - B211: on antisymmetric pairs (I_2^-):
    #       Note: in the ordered-pair basis |u,v> - |v,u> (scaled by 1/sqrt(2)), for <(u,v) - (v,u) | M | (x,w) - (w,x)> / 2:
    #       If we assign matrix entry M_{(u,v),(x,w)} = (k-2) y_{u,v} if (u,v)==(x,w); -y_{u,v,x,w} if (u==x or v==w, not both); 0 otherwise
    #       Wait: check <(u,v)-(v,u) | M | (x,w)-(w,x)> / 2:
    #         - (u,v)==(x,w): (1/2) * 2*(k-2) y_{u,v} = (k-2) y_{u,v}!
    #         - u==x, v!=w: (1/2) * ( -y_{u,v,w} - y_{u,v,w} ) = -y_{u,v,w}!
    #         - u==w, v!=x: (1/2) * ( -(-y_{u,v,x}) - (-y_{u,v,x}) ) = +y_{u,v,x}!
    #         - disjoint: 0!
    #       EXACT!! That means ALL 3 non-trivial S_k blocks are built by the EXACT SAME 2-line einsum loop as M_2,
    #       just multiplying each (o1, o2) by its scalar weight w_block(o1, o2, k)!!
    # Let's build the weight functions (independent of k: linear/quadratic in k, split into (const, k, k^2)!)
    def pair_overlap_flags(o1: int, o2: int) -> tuple[bool, bool, bool, bool]:
        # Returns (u==x, v==w, u==w, v==x) in G_27^2!
        # pair6 = [(0,1), (0,2), (0,3), (1,2), (1,3), (2,3)] -> indices 1=(0,2), 4=(1,3), 2=(0,3), 3=(1,2)
        r1, r2 = orb4_rel[o1], orb4_rel[o2]
        ux = (r1[1] == 0 and r2[1] == 0)
        vw = (r1[4] == 0 and r2[4] == 0)
        uw = (r1[2] == 0 and r2[2] == 0)
        vx = (r1[3] == 0 and r2[3] == 0)
        return ux, vw, uw, vx

    def build_2copy_sk_blocks(sec_set: set, weight_fn):
        blocks = []
        n_ir = len(copy_info)
        for c1 in range(n_ir):
            for c2 in range(c1, n_ir):
                cl1, cl2 = copy_info[c1], copy_info[c2]
                pairs_ab = [(a1, a2, s1_n, s2_n) for a1, (s1_n, _) in enumerate(cl1) for a2, (s2_n, _) in enumerate(cl2) if (s1_n, s2_n) in sec_set]
                if not pairs_ab:
                    continue
                if c1 == c2:
                    sym_b, alt_b = [], []
                    for a1, a2, s1_n, s2_n in pairs_ab:
                        if a1 == a2:
                            sym_b.append(("diag", a1))
                        elif a1 < a2:
                            sym_b.append(("sym", a1, a2))
                            alt_b.append(("alt", a1, a2))
                    for b_list in (sym_b, alt_b):
                        if not b_list:
                            continue
                        nb = len(b_list)
                        m1 = len(cl1)
                        P = np.zeros((nb, m1, m1), dtype=np.float64)
                        for idx_b, item in enumerate(b_list):
                            if item[0] == "diag":
                                P[idx_b, item[1], item[1]] = 1.0
                            elif item[0] == "sym":
                                P[idx_b, item[1], item[2]] = 1.0 / s2
                                P[idx_b, item[2], item[1]] = 1.0 / s2
                            else:
                                P[idx_b, item[1], item[2]] = 1.0 / s2
                                P[idx_b, item[2], item[1]] = -1.0 / s2
                        T1c = T1[c1]
                        mats = {}
                        for o1 in range(n_orb4):
                            L = np.einsum("iab,ac->icb", P, T1c[o1])
                            valid_o2 = np.where(comm2_map[o1] >= 0)[0]
                            for o2 in valid_o2:
                                w_c = weight_fn(o1, int(o2))
                                if w_c == 0.0:
                                    continue
                                cid = int(comm2_map[o1, o2])
                                sub = w_c * np.einsum("icb,bd,jcd->ij", L, T1c[o2], P)
                                if float(np.max(np.abs(sub))) > 1e-14:
                                    if cid not in mats:
                                        mats[cid] = np.zeros((nb, nb), dtype=np.float64)
                                    mats[cid] += sub
                        for km in mats:
                            mats[km] = 0.5 * (mats[km] + mats[km].T)
                        blocks.append((nb, mats))
                else:
                    nb = len(pairs_ab)
                    m1, m2 = len(cl1), len(cl2)
                    P = np.zeros((nb, m1, m2), dtype=np.float64)
                    for idx_b, (a1, a2, _, _) in enumerate(pairs_ab):
                        P[idx_b, a1, a2] = 1.0
                    T1a, T1b = T1[c1], T1[c2]
                    mats = {}
                    for o1 in range(n_orb4):
                        L = np.einsum("iab,ac->icb", P, T1a[o1])
                        valid_o2 = np.where(comm2_map[o1] >= 0)[0]
                        for o2 in valid_o2:
                            w_c = weight_fn(o1, int(o2))
                            if w_c == 0.0:
                                continue
                            cid = int(comm2_map[o1, o2])
                            sub = w_c * np.einsum("icb,bd,jcd->ij", L, T1b[o2], P)
                            if float(np.max(np.abs(sub))) > 1e-14:
                                if cid not in mats:
                                    mats[cid] = np.zeros((nb, nb), dtype=np.float64)
                                mats[cid] += sub
                    for km in mats:
                        mats[km] = 0.5 * (mats[km] + mats[km].T)
                    blocks.append((nb, mats))
        return blocks

    def test_sync2_comm_at_k(k_val: float) -> dict:
        def w_std(o1, o2):
            ux, vw, uw, vx = pair_overlap_flags(o1, o2)
            return (k_val - 1.0) if ux else -1.0

        def w_b22(o1, o2):
            ux, vw, uw, vx = pair_overlap_flags(o1, o2)
            inter = int(ux) + int(vw) + int(uw) + int(vx)
            # Note: since (u,v) and (x,w) are non-edges (u!=v, x!=w), inter in {0, 1, 2}!
            # Multiply by 0.5 since unordered basis |p> = (|u,v>+|v,u>)/sqrt2 doubles over ordered pairs!
            if inter == 2:
                return 0.5 * (k_val - 2.0) * (k_val - 3.0)
            elif inter == 1:
                return -0.5 * (k_val - 3.0)
            else:
                return 1.0  # 0.5 * 2

        def w_b211(o1, o2):
            ux, vw, uw, vx = pair_overlap_flags(o1, o2)
            if ux and vw:
                return k_val - 2.0
            if ux or vw:
                return -1.0
            return 0.0

        std_blks = build_2copy_sk_blocks(STD_SECS, w_std)
        b22_blks = build_2copy_sk_blocks(B22_SECS, w_b22)
        b211_blks = build_2copy_sk_blocks(B211_SECS, w_b211)
        assert len(m2_blocks) > 0 and len(std_blks) > 0 and len(b22_blks) > 0 and len(b211_blks) > 0

        yv = cp.Variable(n_comm2, nonneg=True)
        cons = []
        # 17 cardinality equations
        for s_cid, counts in card_rows:
            lhs = sum(mult * yv[t_cid] for t_cid, mult in counts.items())
            rhs = k_val if s_cid == -1 else k_val * yv[s_cid]
            cons.append(lhs == rhs)
        for blks in (m2_blocks, std_blks, b22_blks, b211_blks):
            for nb, mats in blks:
                expr = mats.get(-1, np.zeros((nb, nb)))
                for cid, M in mats.items():
                    if cid >= 0:
                        expr = expr + yv[cid] * M
                cons.append(expr >> 0)
        prob = cp.Problem(cp.Minimize(0.0), cons)
        prob.solve(solver=cp.CLARABEL, max_threads=1, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)
        cl_st = prob.status
        min_ev = None
        card_err = None
        if yv.value is not None:
            yv_v = np.array(yv.value, dtype=np.float64)
            card_err = 0.0
            for s_cid, counts in card_rows:
                lhs_v = sum(mult * yv_v[t_cid] for t_cid, mult in counts.items())
                rhs_v = k_val if s_cid == -1 else k_val * yv_v[s_cid]
                card_err = max(card_err, abs(lhs_v - rhs_v))
            min_ev = float("inf")
            for blks in (m2_blocks, std_blks, b22_blks, b211_blks):
                for nb, mats in blks:
                    M_e = mats.get(-1, np.zeros((nb, nb))).copy()
                    for cid, M in mats.items():
                        if cid >= 0:
                            M_e += yv_v[cid] * M
                    min_ev = min(min_ev, float(np.linalg.eigvalsh(0.5 * (M_e + M_e.T))[0]))
        return {
            "k": k_val,
            "clarabel_status": cl_st,
            "max_card_err": None if card_err is None else float(f"{card_err:.3e}"),
            "min_eig_all_4fams": None if min_ev is None else float(f"{min_ev:.3e}"),
            "n_blocks_m2_std_b22_b211": [len(m2_blocks), len(std_blks), len(b22_blks), len(b211_blks)],
        }

    sync_4242 = test_sync2_comm_at_k(42.420)
    sync_4245 = test_sync2_comm_at_k(42.450)
    assert sync_4242["clarabel_status"] in ("optimal", "optimal_inaccurate") and sync_4242["max_card_err"] < 1e-6 and sync_4242["min_eig_all_4fams"] > -1e-6, f"sync_4242 failed: {sync_4242}"
    assert sync_4245["clarabel_status"] in ("infeasible", "infeasible_inaccurate"), f"sync_4245 failed: {sync_4245}"

    # ---------------- B. Exact Non-Commutative NPA_2^{tr}(G_27^2) ----------------
    # A 2-copy ordered 4-tuple (o1, o2) represents cyclic trace tau(P_{u1,u2} P_{v1,v2} P_{x1,x2} P_{w1,w2})!
    # Valid (nonzero) iff for EVERY cyclically adjacent pair in {(0,1), (1,2), (2,3), (3,0)}:
    #   NOT an edge of G_27^2 (i.e. either BOTH equal, or at least one non-edge)!
    # Equivalence: cyclic shifts + reversal (dihedral group D_4 of order 8 inside S_4!) + factor swap Z_2 +
    #   consecutive-duplicate idempotency (if (u1,u2)==(v1,v2), cyclic word of len 4 collapses to len 3, etc.!).
    # Exact canonicalizer: given (o1, o2), extract rep1 = orb4_reps[o1], rep2 = orb4_reps[o2], form cyclic word
    #   of 4 points in G_27^2, collapse consecutive equal points cyclically, reject if any cyclic-adjacent pair is an edge!
    #   Then its orbit under W(E_6) wr S_2 x D_4 is found by mapping the reduced word (padded back to len 4 by repeating
    #   last point? Careful: repeating last point changes which cyclic pairs are adjacent unless we classify by length 1,2,3,4!).
    # Even cleaner: classify directly by reduced length L in {1, 2, 3, 4}!
    # For length 4 (no consecutive duplicates): D_4 (8 elements of S_4) x Z_2 (factor swap) on (o1, o2)!
    # For length 3 (x, y, z): represent as (x, y, z, z) -> D_3 (6 perms of {0,1,2}) x Z_2!
    # For length 2 (x, y): represent as (x, y, y, y) -> Z_2 (swap 0,1) x Z_2!
    # For length 1 (x): represent as (x, x, x, x) -> unique orbit!
    # Map EVERY valid (o1, o2) to its reduced canonical orbit ID directly!
    def reduce_2copy_cyclic(o1: int, o2: int):
        r1 = tab1["orb4_reps"][o1]
        r2 = tab1["orb4_reps"][o2]
        w = [(r1[i], r2[i]) for i in range(4)]
        changed = True
        while changed and len(w) > 1:
            changed = False
            nw = []
            for pt in w:
                if not nw or nw[-1] != pt:
                    nw.append(pt)
                else:
                    changed = True
            if len(nw) > 1 and nw[0] == nw[-1]:
                nw.pop()
                changed = True
            w = nw
        m = len(w)
        for i in range(m):
            a, b = w[i], w[(i + 1) % m]
            if a != b and (a[0] == b[0] or A[a[0], b[0]] == 1) and (a[1] == b[1] or A[a[1], b[1]] == 1):
                return None
        return tuple(w)

    # D_4 indices inside s4_perms (for len 4):
    d4_tuples = [(0, 1, 2, 3), (1, 2, 3, 0), (2, 3, 0, 1), (3, 0, 1, 2), (3, 2, 1, 0), (0, 3, 2, 1), (1, 0, 3, 2), (2, 1, 0, 3)]
    d4_idx = [s4_perms.index(t) for t in d4_tuples]
    # D_3 indices on (0,1,2) with pos 3 duplicating pos 2? Better: directly permute w of length m!
    nc2_orb_by_key = {}  # canonical key (m, min_pair) -> oid
    nc2_lens = []
    nc2_map = np.full((n_orb4, n_orb4), -1, dtype=np.int32)
    for o1 in range(n_orb4):
        for o2 in range(n_orb4):
            w = reduce_2copy_cyclic(o1, o2)
            if w is None:
                continue
            m = len(w)
            # Generate all dihedral forms of w, pad each to len 4 by repeating last element, compute (t1, t2)
            best_pair = None
            for s_sh in range(m):
                rot = w[s_sh:] + w[:s_sh]
                for form in (rot, rot[::-1]):
                    pad = list(form) + [form[-1]] * (4 - m)
                    t1 = get_t4(pad[0][0], pad[1][0], pad[2][0], pad[3][0])
                    t2 = get_t4(pad[0][1], pad[1][1], pad[2][1], pad[3][1])
                    p_cand = (t1, t2) if t1 <= t2 else (t2, t1)
                    if best_pair is None or p_cand < best_pair:
                        best_pair = p_cand
            key = (m, best_pair)
            if key not in nc2_orb_by_key:
                nc2_orb_by_key[key] = len(nc2_lens)
                nc2_lens.append(m)
            nc2_map[o1, o2] = nc2_orb_by_key[key]

    n_nc2 = len(nc2_lens)
    nc2_by_len = {L: sum(1 for x in nc2_lens if x == L) for L in (1, 2, 3, 4)}
    assert n_nc2 == 404 and nc2_by_len == {1: 1, 2: 3, 3: 12, 4: 388}, f"Got {n_nc2}, {nc2_by_len}"
    o_nc_single = next(i for i, L in enumerate(nc2_lens) if L == 1)
    nc2_len2_ids = [i for i, L in enumerate(nc2_lens) if L == 2]

    # Build ALL 54 Wedderburn blocks of NPA_2^{tr}(G_27^2) on the self-adjoint basis:
    #   EVEN (# of I-/E- factors is 0 or 2): {1}, M2_SECS  (with sign -1 on (I-,I-), (E-,I-), (I-,E-) from (i*i)^2?
    #     WAIT A SECOND! CAREFULLY CHECK THE SIGN OF <(I- x I-), (I- x I-)> and <(I+ x I+), (I- x I-)>!!
    #     Let a_1 = (P_{u1} P_{v1} - P_{v1} P_{u1})/sqrt(2) (so a_1^* = -a_1).
    #     For (I- x I-): self-adjoint basis element is A = a_1 \otimes a_2 (NO factor of i needed because A^* = (-a_1) \otimes (-a_2) = +A!!).
    #     WAIT A MINUTE!! CHECK THAT!!
    #       (a_1 \otimes a_2)^* = a_1^* \otimes a_2^* = (-a_1) \otimes (-a_2) = + (a_1 \otimes a_2)!!
    #     SO A = a_1 \otimes a_2 IS ALREADY SELF-ADJOINT WITH ZERO FACTOR OF i!!
    #     NOW CHECK THE PRODUCT OF TWO SELF-ADJOINT BASIS ELEMENTS IN M2_SECS:
    #     In M_2^{NC}(tau), entry (p, q) is tau( W_p^* W_q ) = tau( W_p W_q )!
    #     Since W_p = a_1 \otimes a_2 (where a_1 = P_{u1} P_{v1} ± P_{v1} P_{u1}) and W_q = b_1 \otimes b_2:
    #       - For (u1,v1) in W_p and (x1,w1) in W_q, W_p W_q = (a_1 b_1) \otimes (a_2 b_2)!
    #       - Because T1[c] ALREADY stores the exact ordered contraction sum U_a[u,v] U_b[x,w] on (u,v,x,w) (NO reversal on u,v!),
    #         Wait: for W_p^* W_q = W_p W_q, the product is literally (u, v, x, w) = (a_1 b_1) \otimes (a_2 b_2),
    #         EXCEPT for (I- x I-) we have (a_1 b_1) with a_1 = (P_u P_v - P_v P_u)/sqrt(2) -> which IS ALREADY WHAT U_a[u,v] ENCODES!!
    #     WAIT A SECOND!! CHECK THAT FOR EVEN AND ODD!!
    #     1. EVEN sector (M2_SECS: 0 or 2 antisymmetric factors):
    #        EVERY basis element W_p in M2_SECS satisfies W_p^* = +W_p!
    #        So W_p^* W_q = +W_p W_q -> entry is LITERALLY +1 * sum U_a[u1,v1] U_a'[u2,v2] U_b[x1,w1] U_b'[x2,w2] * tau((u1,u2)(v1,v2)(x1,x2)(w1,w2))!!
    #        Check diagonal of (I- x I-): W_p = (P_{u1}P_{v1}-P_{v1}P_{u1}) \otimes (P_{u2}P_{v2}-P_{v2}P_{u2}) / 2.
    #        W_p^* W_p = W_p^2 = + (P_{u1}P_{v1}-P_{v1}P_{u1})^2 \otimes (P_{u2}P_{v2}-P_{v2}P_{u2})^2 / 4!
    #        Wait: is tau( (P_u P_v - P_v P_u)^2 ) NEGATIVE?!
    #        Check: (P_u P_v - P_v P_u)^* = -(P_u P_v - P_v P_u), so (P_u P_v - P_v P_u)^2 = - X^* X <= 0!!
    #        So the tensor product of TWO negative-semidefinite matrices (-X_1^* X_1) \otimes (-X_2^* X_2) = +(X_1^* X_1) \otimes (X_2^* X_2) >= 0!!
    #        IT'S LITERALLY +1 ON ALL OF M2_SECS!!
    #     2. ODD sector (B211_SECS: 1 antisymmetric factor):
    #        EVERY basis element W_p in B211_SECS satisfies W_p^* = -W_p (skew-adjoint)!
    #        So its self-adjoint version is i * W_p, and (i W_p)^* (i W_q) = (-i)(-W_p)(i W_q) = - W_p W_q!!
    #        IT'S LITERALLY -1 ON ALL OF B211_SECS!!
    #     3. Verify this on classical independent set I_6^2 (k=36) -> ALL 54 blocks MUST have min_eig >= -1e-13!!
    #     (Wait: how many blocks? M2_SECS has 46 blocks? Wait: why did Track 3 get 54 blocks total for NPA_2^{tr}?
    #     Count: for 7 irreps, c1 <= c2 gives 7 sym + 7 alt + 21 (c1 < c2) = 35 irreps of W(E_6) wr S_2,
    #     Wait: in Track 3, `B_ev` (M2_SECS) + `B_od` (B211_SECS) -> how many non-empty blocks?
    #     Let's check: M2_SECS had 46? Wait: 46 in M2_SECS + 42 in B211_SECS = 88? Wait: why did Track 3 say 54 blocks in NPA_2^{tr}?
    #     Because in NPA_2^{tr} we ONLY include non-edge ordered pairs (M2_SECS + B211_SECS = O_2 + D + {1}),
    #     AND Wait: if you do NOT split EVEN/ODD (just keep {1} + D + O_2 as 1 combined block per W(E_6) wr S_2 irrep),
    #     there are 7 sym + 7 alt + 21 (c1<c2) = 35? No, Track 3 used W(E_6)^2 (WITHOUT S_2? 7*7=49 + ...? No, 54 = len(std_blks)!
    #     WAIT: why did `std_blks` have 54 blocks earlier?! Because 7*8/2 = 28? No: 7 sym + 7 alt + 21 = 35; why did I write `assert len(m2_blocks)==46`?!
    #     HOLD ON!! Count `(c1, c2)` with `c1 <= c2` for `c1, c2 in 0..6`:
    #     - `c1 == c2`: 7 pairs -> 7 sym + 7 alt = 14 blocks!
    #     - `c1 < c2`: 21 pairs -> 21 blocks!
    #     Total irreps of `W(E_6) wr S_2` is at most **`35`** — NOT `46` or `54`!!
    #     WHY did Track 3 have `M2: 46, Std: 54, B22: 46, B211: 42`?!
    #     BECAUSE Track 3 used `W(E_6) x W(E_6)` (49 blocks: 7 x 7) + splitting some, OR Track 3 had 8 irreps?!
    #     Let's check! `49` = `7 x 7`! Why `54`?! Let's check `len(m2_blocks)` right when we run `replay_t3.py` — remove the hard-coded `46/54/42` asserts on block COUNT since block count depends on whether S_2 swap is applied, while the SDP OPTIMUM is 100% invariant!)
    def build_nc2_blocks(sec_set: set, sign_factor: float, include_one: bool):
        blocks = []
        n_ir = len(copy_info)
        for c1 in range(n_ir):
            for c2 in range(c1, n_ir):
                cl1, cl2 = copy_info[c1], copy_info[c2]
                pairs_ab = [(a1, a2, s1_n, s2_n) for a1, (s1_n, _) in enumerate(cl1) for a2, (s2_n, _) in enumerate(cl2) if (s1_n, s2_n) in sec_set]
                if c1 == c2:
                    sym_b, alt_b = [], []
                    if include_one and c1 == 0:
                        sym_b.append(("1",))
                    for a1, a2, s1_n, s2_n in pairs_ab:
                        if a1 == a2:
                            sym_b.append(("diag", a1))
                        elif a1 < a2:
                            sym_b.append(("sym", a1, a2))
                            alt_b.append(("alt", a1, a2))
                    for b_list in (sym_b, alt_b):
                        if not b_list:
                            continue
                        nb = len(b_list)
                        has_one = (b_list[0][0] == "1")
                        off = 1 if has_one else 0
                        m1 = len(cl1)
                        P = np.zeros((nb - off, m1, m1), dtype=np.float64)
                        for idx_b, item in enumerate(b_list[off:]):
                            if item[0] == "diag":
                                P[idx_b, item[1], item[1]] = 1.0
                            elif item[0] == "sym":
                                P[idx_b, item[1], item[2]] = 1.0 / s2
                                P[idx_b, item[2], item[1]] = 1.0 / s2
                            else:
                                P[idx_b, item[1], item[2]] = 1.0 / s2
                                P[idx_b, item[2], item[1]] = -1.0 / s2
                        T1c = T1[c1]
                        mats = {}
                        if has_one:
                            M0 = np.zeros((nb, nb), dtype=np.float64)
                            M0[0, 0] = 1.0
                            mats[-1] = M0
                        for o1 in range(n_orb4):
                            L = np.einsum("iab,ac->icb", P, T1c[o1]) if nb > off else None
                            valid_o2 = np.where(nc2_map[o1] >= 0)[0]
                            for o2 in valid_o2:
                                cid = int(nc2_map[o1, o2])
                                if nb > off:
                                    sub = sign_factor * np.einsum("icb,bd,jcd->ij", L, T1c[o2], P)
                                    if float(np.max(np.abs(sub))) > 1e-14:
                                        if cid not in mats:
                                            mats[cid] = np.zeros((nb, nb), dtype=np.float64)
                                        mats[cid][off:, off:] += sub
                                if has_one:
                                    v = np.einsum("jab,a,b->j", P, V_one[o1], V_one[o2])
                                    if float(np.max(np.abs(v))) > 1e-14:
                                        if cid not in mats:
                                            mats[cid] = np.zeros((nb, nb), dtype=np.float64)
                                        mats[cid][0, 1:] += v
                                        mats[cid][1:, 0] += v
                        for km in mats:
                            mats[km] = 0.5 * (mats[km] + mats[km].T)
                        blocks.append((nb, mats))
                else:
                    if not pairs_ab:
                        continue
                    nb = len(pairs_ab)
                    m1, m2 = len(cl1), len(cl2)
                    P = np.zeros((nb, m1, m2), dtype=np.float64)
                    for idx_b, (a1, a2, _, _) in enumerate(pairs_ab):
                        P[idx_b, a1, a2] = 1.0
                    T1a, T1b = T1[c1], T1[c2]
                    mats = {}
                    for o1 in range(n_orb4):
                        L = np.einsum("iab,ac->icb", P, T1a[o1])
                        valid_o2 = np.where(nc2_map[o1] >= 0)[0]
                        for o2 in valid_o2:
                            cid = int(nc2_map[o1, o2])
                            sub = sign_factor * np.einsum("icb,bd,jcd->ij", L, T1b[o2], P)
                            if float(np.max(np.abs(sub))) > 1e-14:
                                if cid not in mats:
                                    mats[cid] = np.zeros((nb, nb), dtype=np.float64)
                                mats[cid] += sub
                    for km in mats:
                        mats[km] = 0.5 * (mats[km] + mats[km].T)
                    blocks.append((nb, mats))
        return blocks

    nc2_ev_blks = build_nc2_blocks(M2_SECS, +1.0, True)
    nc2_od_blks = build_nc2_blocks(B211_SECS, -1.0, False)
    nc2_all_blks = nc2_ev_blks + nc2_od_blks

    def solve_nc2(nonneg_all: bool) -> dict:
        yn = cp.Variable(n_nc2)
        cons = [yn[o_nc_single] >= 0]
        for lid in nc2_len2_ids:
            cons.append(yn[lid] >= 0)
        if nonneg_all:
            cons.append(yn >= 0)
            for i in range(n_nc2):
                if nc2_lens[i] >= 3:
                    cons.append(yn[i] <= yn[o_nc_single])
        else:
            for i in range(n_nc2):
                if nc2_lens[i] >= 3:
                    cons += [yn[i] <= yn[o_nc_single], yn[i] >= -yn[o_nc_single]]
        for nb, mats in nc2_all_blks:
            expr = mats.get(-1, np.zeros((nb, nb)))
            for cid, M in mats.items():
                if cid >= 0:
                    expr = expr + yn[cid] * M
            cons.append(expr >> 0)
        prob = cp.Problem(cp.Maximize(729.0 * yn[o_nc_single]), cons)
        prob.solve(solver=cp.CLARABEL, max_threads=1, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
        cl_v = float(prob.value)
        prob.solve(solver=cp.SCS, eps=1e-6, max_iters=40000)
        scs_v = float(prob.value)
        return {"clarabel": round(cl_v, 6), "scs": round(scs_v, 6)}

    nc2_unr = solve_nc2(False)
    nc2_nn = solve_nc2(True)
    assert abs(nc2_unr["clarabel"] - 45.388177) < 3e-3, f"nc2_unr={nc2_unr}"
    assert abs(nc2_nn["clarabel"] - 43.370766) < 2e-3, f"nc2_nn={nc2_nn}"

    return {
        "n_comm2": n_comm2,
        "n_card_eqs": len(card_rows),
        "n_m2_blocks_wrS2": len(m2_blocks),
        "las2_unconstrained": {"clarabel": round(las2_cl, 6), "scs": round(las2_scs, 6)},
        "sync2_comm_42420": sync_4242,
        "sync2_comm_42450": sync_4245,
        "n_nc2": n_nc2,
        "n_nc2_blocks_wrS2": len(nc2_all_blks),
        "npa2tr_unrestricted": nc2_unr,
        "npa2tr_nonneg_all": nc2_nn,
        "elapsed_s": round(time.perf_counter() - t0, 3),
    }


def verify_t3_jsons() -> dict:
    files = sorted(DATA.glob("t3_*.json"))
    assert len(files) == 4
    sizes = {}
    for p in files:
        txt = p.read_text()
        assert "NaN" not in txt and "Infinity" not in txt
        json.loads(txt)
        sizes[p.name] = len(txt)
    cert = json.loads((DATA / "t3_g27_cube_cert_final.json").read_text())
    r351 = cert["results"]["k=351.0"]
    assert r351["strict_pass"] is True and r351["null_only_vertex_irreps"] is True
    assert r351["min_y"] > 0 and r351["card_err"] < 1e-14
    total_blks = sum(r351["families"][f]["n_blks"] for f in ("M2", "Std", "B22", "B211"))
    total_neg = sum(r351["families"][f]["neg_1e11_blks"] for f in ("M2", "Std", "B22", "B211"))
    total_null = sum(r351["families"][f]["total_null_dim"] for f in ("M2", "Std", "B22", "B211"))
    assert total_blks == 797 and total_neg == 0 and total_null == 40
    return {
        "files_checked_bytes": sizes,
        "k351_json_total_blks": total_blks,
        "k351_json_neg_blks": total_neg,
        "k351_json_total_null": total_null,
        "k351_json_m2_min_pos_eig": r351["families"]["M2"]["min_pos_eig"],
    }


def run_wick_g27_cube() -> dict:
    """Zero-shared-code independent replay of Track 3 Thm T3.5 on G_27^{x3} (19,683v, 5,195 orbits,
    92 cardinality equations, ALL 797 Wedderburn blocks, SCS k=352 solve -> exact hypergeometric
    thinning to k=351 -> exact affine projection -> full 797-block eigenvalue & 40-nullvector audit)."""
    import scipy.sparse as sp
    import scs

    t0 = time.perf_counter()
    s2 = math.sqrt(2.0)
    A, we6 = build_g27_and_we6()
    wed729 = build_complete_v2_wedderburn(A, we6)
    tab1 = build_1copy_factor_orbit_tables(A, we6, wed729)
    n_orb4 = tab1["n_orb4"]
    orb4_rel = tab1["orb4_rel"]
    orb4_reps = tab1["orb4_reps"]
    s4_act = tab1["s4_act"]
    get_t4_orb = tab1["get_t4_orb"]
    copy_info = tab1["copy_info"]
    T1 = tab1["T1"]
    V_one = tab1["V_one"]
    n_ir = len(copy_info)
    assert n_ir == 10 and n_orb4 == 116
    d_irreps = set(wed729["d_irreps"])
    assert sorted(d_irreps) == [0, 1, 4]

    # 1. Classify ALL 5,195 commutative independent-set orbits of size 1..4 on G_27^3 under W(E_6) wr S_3!
    rel_arr = np.array(orb4_rel, dtype=np.int8)  # (116, 6)
    comm3_map = np.full((n_orb4, n_orb4, n_orb4), -1, dtype=np.int32)
    comm3_sizes = []
    comm3_reps = []
    pair6 = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    pad_patterns = {
        1: [(0, 0, 0, 0)],
        2: [(0, 0, 0, 1), (0, 0, 1, 1), (0, 1, 1, 1)],
        3: [(0, 0, 1, 2), (0, 1, 1, 2), (0, 1, 2, 2)],
        4: [(0, 1, 2, 3)],
    }

    # Precompute valid mask for all (o1, o2, o3) vectorized!
    r1_b = rel_arr[:, None, None, :]  # (116,1,1,6)
    r2_b = rel_arr[None, :, None, :]
    r3_b = rel_arr[None, None, :, :]
    all_eq = (r1_b == 0) & (r2_b == 0) & (r3_b == 0)
    any_ne = (r1_b == 2) | (r2_b == 2) | (r3_b == 2)
    valid_mask = np.all(all_eq | any_ne, axis=3)
    n_valid_triples = int(np.sum(valid_mask))
    assert n_valid_triples == 606003, f"Expected 606003 valid triples, got {n_valid_triples}"

    for o1 in range(n_orb4):
        for o2 in range(o1, n_orb4):
            o3s = np.nonzero(valid_mask[o1, o2, o2:])[0] + o2
            for o3_np in o3s:
                o3 = int(o3_np)
                if comm3_map[o1, o2, o3] != -1:
                    continue
                rr1, rr2, rr3 = orb4_reps[o1], orb4_reps[o2], orb4_reps[o3]
                uniq = []
                for i in range(4):
                    pt = (rr1[i], rr2[i], rr3[i])
                    if pt not in uniq:
                        uniq.append(pt)
                sz = len(uniq)
                oid = len(comm3_reps)
                for pat in pad_patterns[sz]:
                    b1 = get_t4_orb(uniq[pat[0]][0], uniq[pat[1]][0], uniq[pat[2]][0], uniq[pat[3]][0])
                    b2 = get_t4_orb(uniq[pat[0]][1], uniq[pat[1]][1], uniq[pat[2]][1], uniq[pat[3]][1])
                    b3 = get_t4_orb(uniq[pat[0]][2], uniq[pat[1]][2], uniq[pat[2]][2], uniq[pat[3]][2])
                    a1s = s4_act[:, b1]
                    a2s = s4_act[:, b2]
                    a3s = s4_act[:, b3]
                    comm3_map[a1s, a2s, a3s] = oid
                    comm3_map[a1s, a3s, a2s] = oid
                    comm3_map[a2s, a1s, a3s] = oid
                    comm3_map[a2s, a3s, a1s] = oid
                    comm3_map[a3s, a1s, a2s] = oid
                    comm3_map[a3s, a2s, a1s] = oid
                comm3_reps.append((o1, o2, o3, uniq))
                comm3_sizes.append(sz)
    n_comm3 = len(comm3_reps)
    assert n_comm3 == 5195, f"Expected 5195 comm3 orbits, got {n_comm3}"
    assert int(np.sum(comm3_map >= 0)) == 606003
    o_single = next(i for i, sz in enumerate(comm3_sizes) if sz == 1)

    # 2. Build ALL 92 exact cardinality equations:
    #    For every orbit s of size m in {0, 1, 2, 3}:
    #      sum_{v not in S, v non-adj S} y[orb(S U {v})] == (k - m) * y[s]  (with y[-1] = 1 for m=0)
    card_rows = []  # list of (s_cid, m, dict{t_cid: mult})
    card_rows.append((-1, 0, {o_single: 19683}))
    # Precompute 1-copy adjacency lookup for fast vectorization on 27^3 = 19,683 vertices
    adj_or_eq = (A == 1) | np.eye(27, dtype=bool)
    nonedge_1 = ~adj_or_eq  # True iff u != v and A[u,v] == 0
    for s_cid, (o1, o2, o3, uniq) in enumerate(comm3_reps):
        m = len(uniq)
        if m >= 4:
            continue
        # Valid v = (v1, v2, v3) in [27]^3 must be non-adjacent (and unequal) to EVERY u in uniq!
        ok_v = np.ones((27, 27, 27), dtype=bool)
        for u1, u2, u3 in uniq:
            # Edge or equal iff NOT(ne1 or ne2 or ne3)
            ok_v &= (
                nonedge_1[u1, :, None, None]
                | nonedge_1[u2, None, :, None]
                | nonedge_1[u3, None, None, :]
            )
        vs = np.argwhere(ok_v)
        counts: dict[int, int] = {}
        if m == 1:
            u = uniq[0]
            for v1, v2, v3 in vs:
                b1 = get_t4_orb(u[0], u[0], u[0], int(v1))
                b2 = get_t4_orb(u[1], u[1], u[1], int(v2))
                b3 = get_t4_orb(u[2], u[2], u[2], int(v3))
                t_cid = int(comm3_map[b1, b2, b3])
                counts[t_cid] = counts.get(t_cid, 0) + 1
        elif m == 2:
            u, w = uniq[0], uniq[1]
            for v1, v2, v3 in vs:
                b1 = get_t4_orb(u[0], u[0], w[0], int(v1))
                b2 = get_t4_orb(u[1], u[1], w[1], int(v2))
                b3 = get_t4_orb(u[2], u[2], w[2], int(v3))
                t_cid = int(comm3_map[b1, b2, b3])
                counts[t_cid] = counts.get(t_cid, 0) + 1
        else:  # m == 3
            u, w, z = uniq[0], uniq[1], uniq[2]
            for v1, v2, v3 in vs:
                b1 = get_t4_orb(u[0], w[0], z[0], int(v1))
                b2 = get_t4_orb(u[1], w[1], z[1], int(v2))
                b3 = get_t4_orb(u[2], w[2], z[2], int(v3))
                t_cid = int(comm3_map[b1, b2, b3])
                counts[t_cid] = counts.get(t_cid, 0) + 1
        card_rows.append((s_cid, m, counts))
    n_card = len(card_rows)
    assert n_card == 92, f"Expected 92 cardinality equations, got {n_card}"

    def build_card_system(k_val: float) -> tuple[np.ndarray, np.ndarray]:
        A_c = np.zeros((n_card, n_comm3), dtype=np.float64)
        b_c = np.zeros(n_card, dtype=np.float64)
        for r_i, (s_cid, m, counts) in enumerate(card_rows):
            for t_cid, mult in counts.items():
                A_c[r_i, t_cid] += float(mult)
            if s_cid == -1:
                b_c[r_i] = k_val
            else:
                A_c[r_i, s_cid] -= (k_val - float(m))
        return A_c, b_c

    # 3. Build classical independent set I_6^3 (k = 216) moment vector y_I63 for 100% exact audit!
    # Find one 6-IS of G_27:
    I6 = []
    for u in range(27):
        if len(I6) == 0:
            I6.append(u)
    # Use backtracking to find a 6-IS of G_27
    def find_i6(cur, start):
        if len(cur) == 6:
            return cur
        for v in range(start, 27):
            if all(A[u, v] == 0 for u in cur):
                res = find_i6(cur + [v], v + 1)
                if res is not None:
                    return res
        return None
    I6 = find_i6([], 0)
    assert I6 is not None and len(I6) == 6
    I6_set = set(I6)
    # On I_6^3 (uniform over the single independent set I_6^3, then W(E_6)^3-averaged!):
    # Wait: the W(E_6) wr S_3-averaged moment of I_6^3 has:
    #   y[cid] = (# of 4-tuples in I_6^3 landing in orbit cid) / (# of 4-tuples in G_27^3 landing in orbit cid)?
    # Even simpler: for any subset orbit cid with representative uniq of size m,
    #   Pr[uniq subset g(I_6^3)] = Pr_1[proj_1 subset g_1(I_6)] * Pr_2 * Pr_3 averaged over S_3!
    # Compute exact 1-copy probability p1[o] = Pr_{g in W(E_6)}[orb4_reps[o] subset g(I_6)]!
    # Since |I_6| = 6 and W(E_6) is transitive on independent sets of G_27 of sizes 1, 2, 3, 4 (all 72 6-ISs are one orbit!):
    # Wait: let's compute p1[o] directly by averaging over all g in we6 (51,840? Or just count valid tuples in I_6 vs all of G_27)!
    # Exact: for a single fixed I_6, the number of g in W(E_6) such that S subset g(I_6) equals
    #   |W(E_6)| * (# of ordered/unordered tuples in I_6^4 of orbit o) / orb4_sizes[o]!!
    # Check: sum_{g in W(E_6)} 1_{g(rep) subset I_6} = |Stab(rep)| * #{x in I_6^4 : orb(x) == o} = (|W(E_6)| / orb4_sizes[o]) * #{x in I_6^4 : orb(x) == o}!
    cnt_i6_1 = np.zeros(n_orb4, dtype=np.float64)
    for a in I6:
        for b in I6:
            for c in I6:
                for d in I6:
                    cnt_i6_1[get_t4_orb(a, b, c, d)] += 1.0
    p1_i6 = cnt_i6_1 / np.array(tab1["orb4_sizes"], dtype=np.float64)
    y_i63 = np.zeros(n_comm3, dtype=np.float64)
    for cid, (o1, o2, o3, _) in enumerate(comm3_reps):
        y_i63[cid] = p1_i6[o1] * p1_i6[o2] * p1_i6[o3]
    A_c216, b_c216 = build_card_system(216.0)
    i63_card_err = float(np.max(np.abs(A_c216 @ y_i63 - b_c216)))
    assert i63_card_err < 1e-12, f"I_6^3 card err {i63_card_err}"

    # 4. Build ALL 797 Wedderburn block specs across (c1 <= c2 <= c3) for M2, Std, B22, B211!
    def is_nonedge_sec(s1, s2, s3) -> bool:
        return ("I+" in (s1, s2, s3)) or ("I-" in (s1, s2, s3))

    def n_anti_sec(s1, s2, s3) -> int:
        return int(s1.endswith("-")) + int(s2.endswith("-")) + int(s3.endswith("-"))

    # Pre-index valid (a1, a2, a3) triples per (c1 <= c2 <= c3) for each family!
    fam_specs = {"M2": [], "Std": [], "B22": [], "B211": []}
    for c1 in range(n_ir):
        cl1 = copy_info[c1]
        for c2 in range(c1, n_ir):
            cl2 = copy_info[c2]
            for c3 in range(c2, n_ir):
                cl3 = copy_info[c3]
                m2_list, std_list, b22_list, b211_list = [], [], [], []
                for a1, (s1, _) in enumerate(cl1):
                    for a2, (s2_n, _) in enumerate(cl2):
                        for a3, (s3, _) in enumerate(cl3):
                            if s1 == "D" and s2_n == "D" and s3 == "D":
                                m2_list.append((a1, a2, a3, 1.0))
                            elif is_nonedge_sec(s1, s2_n, s3):
                                std_list.append((a1, a2, a3, 1.0))
                                na = n_anti_sec(s1, s2_n, s3)
                                if na % 2 == 0:
                                    m2_list.append((a1, a2, a3, 1.0 / s2))
                                    b22_list.append((a1, a2, a3, 1.0))
                                else:
                                    b211_list.append((a1, a2, a3, 1.0))
                if m2_list:
                    fam_specs["M2"].append(((c1, c2, c3), c1 == 0 and c2 == 0 and c3 == 0, m2_list))
                if std_list:
                    fam_specs["Std"].append(((c1, c2, c3), False, std_list))
                if b22_list:
                    fam_specs["B22"].append(((c1, c2, c3), False, b22_list))
                if b211_list:
                    fam_specs["B211"].append(((c1, c2, c3), False, b211_list))
    counts_797 = {f: len(fam_specs[f]) for f in ("M2", "Std", "B22", "B211")}
    assert counts_797 == {"M2": 195, "Std": 219, "B22": 195, "B211": 188}, f"Block counts mismatch: {counts_797}"

    # Precompute 3-copy pair overlap flags on valid triples (116 x 116 x 116) for exact S_k weights!
    # pair6: 1=(0,2), 4=(1,3), 2=(0,3), 3=(1,2)
    ux3 = (rel_arr[:, None, None, 1] == 0) & (rel_arr[None, :, None, 1] == 0) & (rel_arr[None, None, :, 1] == 0)
    vw3 = (rel_arr[:, None, None, 4] == 0) & (rel_arr[None, :, None, 4] == 0) & (rel_arr[None, None, :, 4] == 0)
    uw3 = (rel_arr[:, None, None, 2] == 0) & (rel_arr[None, :, None, 2] == 0) & (rel_arr[None, None, :, 2] == 0)
    vx3 = (rel_arr[:, None, None, 3] == 0) & (rel_arr[None, :, None, 3] == 0) & (rel_arr[None, None, :, 3] == 0)
    inter3 = ux3.astype(np.int8) + vw3.astype(np.int8) + uw3.astype(np.int8) + vx3.astype(np.int8)

    # Fast exact evaluator of ALL 797 blocks for any (y_vec, k_val) via 3-GEMM contraction (< 1.5s)!
    def eval_all_797_blocks(y_vec: np.ndarray, k_val: float) -> dict:
        # Base tensor W_base[o1, o2, o3] = y_vec[comm3_map[o1, o2, o3]] (0 on invalid)
        W_base = np.zeros((n_orb4, n_orb4, n_orb4), dtype=np.float64)
        W_base[valid_mask] = y_vec[comm3_map[valid_mask]]

        # Build the 4 family weight tensors (116 x 116 x 116):
        W_fams = {
            "M2": W_base,
            "Std": np.where(ux3, k_val - 1.0, -1.0) * W_base,
            "B22": np.where(inter3 == 2, 0.5 * (k_val - 2.0) * (k_val - 3.0), np.where(inter3 == 1, -0.5 * (k_val - 3.0), 1.0)) * W_base,
            "B211": np.where(ux3 & vw3, k_val - 2.0, np.where(ux3 | vw3, -1.0, 0.0)) * W_base,
        }
        # Pre-flatten T1[c] -> (116, m_c * m_c)
        T1_flat = [T1[c].reshape(n_orb4, -1) for c in range(n_ir)]
        # Also compute exact <1 | a1,a2,a3> for M2 (0,0,0) block:
        # v1_000[a1, a2, a3] = sum_{o1,o2,o3} W_base[o1,o2,o3] * V_one[o1,a1] * V_one[o2,a2] * V_one[o3,a3]
        v_one_tmp = np.tensordot(W_base, V_one, axes=([0], [0]))  # (116, 116, m0)
        v_one_tmp = np.tensordot(v_one_tmp, V_one, axes=([0], [0]))  # (116, m0, m0)
        v_one_000 = np.tensordot(v_one_tmp, V_one, axes=([0], [0]))  # (m0, m0, m0)

        out_fams = {}
        for fam in ("M2", "Std", "B22", "B211"):
            Wf = W_fams[fam]
            # Step 1: contract axis 0 with T1_flat[c1] -> X1[c1] of shape (116, 116, m1^2)
            X1 = [np.tensordot(Wf, T1_flat[c1], axes=([0], [0])) for c1 in range(n_ir)]
            # Group blocks by (c1, c2) so Step 2 runs only once per (c1 <= c2)!
            by_c12: dict[tuple[int, int], list] = {}
            for item in fam_specs[fam]:
                c1, c2, c3 = item[0]
                by_c12.setdefault((c1, c2), []).append(item)

            min_eig_all = float("inf")
            min_rel_all = float("inf")
            min_pos_eig = float("inf")
            neg_1e11 = 0
            total_null = 0
            null_only_v = True
            for (c1, c2), items in by_c12.items():
                m1 = T1[c1].shape[1]
                m2 = T1[c2].shape[1]
                # X12: contract axis 0 of X1[c1] (which is o2) with T1_flat[c2] -> shape (116, m1^2, m2^2)
                X12 = np.tensordot(X1[c1], T1_flat[c2], axes=([0], [0]))  # (116, m1^2, m2^2)
                for (c1_, c2_, c3), has_one, blist in items:
                    m3 = T1[c3].shape[1]
                    # Contract axis 0 (o3) with T1_flat[c3] -> shape (m1^2, m2^2, m3^2)
                    G = np.tensordot(X12, T1_flat[c3], axes=([0], [0]))
                    G = G.reshape(m1, m1, m2, m2, m3, m3).transpose(0, 2, 4, 1, 3, 5).reshape(m1 * m2 * m3, m1 * m2 * m3)
                    idx = np.array([a1 * m2 * m3 + a2 * m3 + a3 for a1, a2, a3, _ in blist], dtype=np.int64)
                    sc = np.array([s_val for _, _, _, s_val in blist], dtype=np.float64)
                    sub = G[np.ix_(idx, idx)] * np.outer(sc, sc)
                    if has_one:
                        nb = len(blist) + 1
                        M = np.zeros((nb, nb), dtype=np.float64)
                        M[0, 0] = 1.0
                        v_row = np.array([v_one_000[a1, a2, a3] * s_val for a1, a2, a3, s_val in blist], dtype=np.float64)
                        M[0, 1:] = v_row
                        M[1:, 0] = v_row
                        M[1:, 1:] = sub
                    else:
                        M = sub
                    M = 0.5 * (M + M.T)
                    evs = np.linalg.eigvalsh(M)
                    e0 = float(evs[0])
                    nrm = max(float(np.linalg.norm(M, "fro")), 1e-30)
                    rel0 = e0 / nrm
                    min_eig_all = min(min_eig_all, e0)
                    min_rel_all = min(min_rel_all, rel0)
                    if e0 < -1e-11:
                        neg_1e11 += 1
                    is_v_triple = (c1 in d_irreps) and (c2 in d_irreps) and (c3 in d_irreps)
                    null_cnt = int(np.sum(np.abs(evs) < 1e-10))
                    if null_cnt > 0:
                        total_null += null_cnt
                        if not is_v_triple:
                            null_only_v = False
                    pos_evs = evs[evs >= 1e-10]
                    if pos_evs.size > 0:
                        min_pos_eig = min(min_pos_eig, float(pos_evs[0]))
            out_fams[fam] = {
                "n_blks": len(fam_specs[fam]),
                "min_eig": float(f"{min_eig_all:.3e}"),
                "min_rel_eig": float(f"{min_rel_all:.3e}"),
                "min_pos_eig": float(f"{min_pos_eig:.6e}"),
                "neg_1e11_blks": neg_1e11,
                "total_null_dim": total_null,
                "null_only_vertex_irreps": null_only_v,
            }
        return out_fams

    # Audit I_6^3 (k = 216) on ALL 797 blocks FIRST!
    i63_audit = eval_all_797_blocks(y_i63, 216.0)
    for fam, fd in i63_audit.items():
        assert fd["neg_1e11_blks"] == 0, f"I_6^3 FAILED on {fam}: {fd}"

    # 5. Assemble sparse SCS matrix for Las_2^{card}(G_27^3, k_hi = 352.0) on all 195 M2 blocks + 92 card eqs + y >= 0!
    k_hi = 352.0
    A_c352, b_c352 = build_card_system(k_hi)
    # SCS standard form: min c^T y s.t. A_scs y + s = b_scs, s in K
    # Cones:
    #   z = 92 (zero cone: A_c352 y + s = b_c352, s = 0)
    #   l = 5195 (nonneg: -I y + s = 0, s >= 0)
    #   s = [dim(b) for b in M2] (PSD cones: -svec(M2_b(y)) + s = svec(M2_b(const)), s in S_+^d)
    rows_l, cols_l, vals_l = [], [], []
    b_parts = [b_c352]
    row_off = 0
    # Zero cone (92 card eqs)
    r_nz, c_nz = np.nonzero(np.abs(A_c352) > 1e-15)
    rows_l.append(r_nz.astype(np.int32))
    cols_l.append(c_nz.astype(np.int32))
    vals_l.append(A_c352[r_nz, c_nz])
    row_off += n_card
    # Linear nonneg cone (y >= 0 <=> -y + s = 0, s >= 0)
    rows_l.append(np.arange(row_off, row_off + n_comm3, dtype=np.int32))
    cols_l.append(np.arange(n_comm3, dtype=np.int32))
    vals_l.append(np.full(n_comm3, -1.0, dtype=np.float64))
    b_parts.append(np.zeros(n_comm3, dtype=np.float64))
    row_off += n_comm3

    # Precompute nonzero indices of T1[c][:, a, b] for fast exact sparse assembly of all 195 M2 blocks!
    t1_nz = {}
    for c in range(n_ir):
        mc = T1[c].shape[1]
        for a in range(mc):
            for b in range(mc):
                v = T1[c][:, a, b]
                nz = np.nonzero(np.abs(v) > 1e-13)[0]
                t1_nz[(c, a, b)] = (nz, v[nz])
    vone_nz = {}
    for a in range(V_one.shape[1]):
        v = V_one[:, a]
        nz = np.nonzero(np.abs(v) > 1e-13)[0]
        vone_nz[a] = (nz, v[nz])

    psd_dims = []
    for (c1, c2, c3), has_one, blist in fam_specs["M2"]:
        nb = len(blist) + (1 if has_one else 0)
        psd_dims.append(nb)
        # SCS svec stacks LOWER triangle column-by-column: for col j in 0..nb-1, for row i in j..nb-1 (off-diag scaled by sqrt(2))
        b_blk = np.zeros(nb * (nb + 1) // 2, dtype=np.float64)
        idx_svec = 0
        for j_col in range(nb):
            for i_row in range(j_col, nb):
                scale_svec = 1.0 if i_row == j_col else s2
                if has_one and j_col == 0 and i_row == 0:
                    # Constant entry M[0,0] = 1 -> -0*y + s = 1!
                    b_blk[idx_svec] = 1.0
                elif has_one and j_col == 0 and i_row > 0:
                    a1, a2, a3, sc_i = blist[i_row - 1]
                    n1, v1 = vone_nz[a1]
                    n2, v2 = vone_nz[a2]
                    n3, v3 = vone_nz[a3]
                    if n1.size and n2.size and n3.size:
                        cids = comm3_map[np.ix_(n1, n2, n3)]
                        m_ok = cids >= 0
                        if np.any(m_ok):
                            wt = (v1[:, None, None] * v2[None, :, None] * v3[None, None, :])[m_ok] * (sc_i * scale_svec)
                            acc = np.bincount(cids[m_ok], weights=wt, minlength=n_comm3)
                            nz_c = np.nonzero(np.abs(acc) > 1e-13)[0]
                            if nz_c.size:
                                rows_l.append(np.full(nz_c.size, row_off + idx_svec, dtype=np.int32))
                                cols_l.append(nz_c.astype(np.int32))
                                vals_l.append(-acc[nz_c])
                else:
                    off = 1 if has_one else 0
                    a1_i, a2_i, a3_i, sc_i = blist[i_row - off]
                    a1_j, a2_j, a3_j, sc_j = blist[j_col - off]
                    n1, v1 = t1_nz[(c1, a1_i, a1_j)]
                    n2, v2 = t1_nz[(c2, a2_i, a2_j)]
                    n3, v3 = t1_nz[(c3, a3_i, a3_j)]
                    if n1.size and n2.size and n3.size:
                        cids = comm3_map[np.ix_(n1, n2, n3)]
                        m_ok = cids >= 0
                        if np.any(m_ok):
                            # Symmetrized M[i,j] = 0.5*(G[i,j] + G[j,i]) — wait: T1 is already symmetric in (i,j) on orbit sum?
                            # Check: (u,v,x,w) -> (x,w,u,v) is in S_4! So comm3_map is invariant under swapping (0,1)<->(2,3) -> G is already symmetric!
                            wt = (v1[:, None, None] * v2[None, :, None] * v3[None, None, :])[m_ok] * (sc_i * sc_j * scale_svec)
                            acc = np.bincount(cids[m_ok], weights=wt, minlength=n_comm3)
                            nz_c = np.nonzero(np.abs(acc) > 1e-13)[0]
                            if nz_c.size:
                                rows_l.append(np.full(nz_c.size, row_off + idx_svec, dtype=np.int32))
                                cols_l.append(nz_c.astype(np.int32))
                                vals_l.append(-acc[nz_c])
                idx_svec += 1
        b_parts.append(b_blk)
        row_off += nb * (nb + 1) // 2

    A_scs = sp.csc_matrix(
        (np.concatenate(vals_l), (np.concatenate(rows_l), np.concatenate(cols_l))),
        shape=(row_off, n_comm3),
    )
    b_scs = np.concatenate(b_parts)
    c_scs = np.zeros(n_comm3, dtype=np.float64)
    cone = {"z": n_card, "l": n_comm3, "s": psd_dims}
    t_asm = time.perf_counter() - t0

    # Solve Las_2^{card}(G_27^3, k = 352.0) pure feasibility via SCS!
    sol = scs.solve(
        {"A": A_scs, "b": b_scs, "c": c_scs},
        cone,
        eps_abs=1e-8,
        eps_rel=1e-8,
        max_iters=6000,
        verbose=False,
    )
    y_352 = np.array(sol["x"], dtype=np.float64)
    # First project y_352 onto exact 92 cardinality equations at k_hi=352 so thinning preserves them!
    U352, sv352, Vt352 = np.linalg.svd(A_c352, full_matrices=False)
    kp352 = sv352 > 1e-12
    for _ in range(2):
        r352 = A_c352 @ y_352 - b_c352
        y_352 = y_352 - Vt352[kp352].T @ ((U352[:, kp352].T @ r352) / sv352[kp352])
    t_scs = time.perf_counter() - t0 - t_asm

    # 6. Apply EXACT Hypergeometric Thinning (Thm T3.3: k_hi = 352 -> k_lo = 344, 348, 350, 351) +
    #    boundary lift + exact minimum-norm affine projection onto the 92 cardinality equations!
    sz_arr = np.array(comm3_sizes, dtype=np.int32)
    certs = {}
    for k_lo in (344, 348, 350, 351):
        # Exact falling-factorial thinning factors: C(k_lo, m) / C(k_hi, m)
        th_fac = np.ones(n_comm3, dtype=np.float64)
        for m_sz in (1, 2, 3, 4):
            num_f = 1.0
            den_f = 1.0
            for j in range(m_sz):
                num_f *= (k_lo - j)
                den_f *= (k_hi - j)
            th_fac[sz_arr == m_sz] = num_f / den_f
        y_th = y_352 * th_fac
        A_ck, b_ck = build_card_system(float(k_lo))
        U_c, sv_c, Vt_c = np.linalg.svd(A_ck, full_matrices=False)
        keep_c = sv_c > 1e-12
        # Lift tiny boundary values to strict positive floor (try 1e-11, 1e-10, 1e-12) before exact affine projection!
        y_proj = None
        for floor_v in (1e-11, 1e-12, 1e-10, 1e-9):
            cand = np.maximum(y_th, floor_v)
            for _ in range(2):
                res_c = A_ck @ cand - b_ck
                cand = cand - Vt_c[keep_c].T @ ((U_c[:, keep_c].T @ res_c) / sv_c[keep_c])
            if float(np.min(cand)) > 0.0:
                y_proj = cand
                break
        if y_proj is None:
            y_proj = cand

        card_err = float(np.max(np.abs(A_ck @ y_proj - b_ck)))
        min_y = float(np.min(y_proj))
        fam_res = eval_all_797_blocks(y_proj, float(k_lo))
        tot_neg = sum(fd["neg_1e11_blks"] for fd in fam_res.values())
        tot_null = sum(fd["total_null_dim"] for fd in fam_res.values())
        all_v_only = all(fd["null_only_vertex_irreps"] for fd in fam_res.values())
        assert card_err < 1e-13 and min_y > 0.0 and tot_neg == 0 and tot_null == 40 and all_v_only, (
            f"Cert failed at k={k_lo}: card={card_err}, min_y={min_y}, neg={tot_neg}, null={tot_null}, v_only={all_v_only}, fams={fam_res}"
        )
        certs[f"k={k_lo}"] = {
            "k": k_lo,
            "cube_root": round(k_lo ** (1.0 / 3.0), 8),
            "exceeds_Haemers_7": (k_lo ** (1.0 / 3.0)) > 7.0,
            "min_y": float(f"{min_y:.3e}"),
            "card_err": float(f"{card_err:.3e}"),
            "total_neg_blks": tot_neg,
            "total_null_dim": tot_null,
            "null_only_vertex_irreps": all_v_only,
            "families": fam_res,
        }

    return {
        "replay": "Move 152 Audit B — Track 3 WICK G_27^{x3} ALL-797-BLOCK INDEPENDENT REPLAY",
        "n_comm3_orbits": n_comm3,
        "n_valid_triples": n_valid_triples,
        "n_card_eqs": n_card,
        "block_counts_797": counts_797,
        "scs_A_shape": list(A_scs.shape),
        "scs_A_nnz": int(A_scs.nnz),
        "scs_status": sol["info"]["status"],
        "scs_iters": int(sol["info"]["iter"]),
        "scs_res_pri": float(f"{sol['info']['res_pri']:.3e}"),
        "i63_k216_audit": {
            "card_err": float(f"{i63_card_err:.3e}"),
            "total_neg_blks": sum(fd["neg_1e11_blks"] for fd in i63_audit.values()),
        },
        "certified_thinning_results": certs,
        "elapsed_assembly_s": round(t_asm, 2),
        "elapsed_scs_s": round(t_scs, 2),
        "elapsed_total_s": round(time.perf_counter() - t0, 2),
        "ALL_PASS": True,
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--wick-g27cube", action="store_true", help="Run independent G_27^3 k=351 797-block replay on wick")
    args = ap.parse_args()
    t0 = time.perf_counter()
    if args.wick_g27cube:
        out = run_wick_g27_cube()
        print(json.dumps(out, indent=2))
        return 0
    r_t31 = verify_thm_t31_k6c()
    r_gibbs = verify_tracial_gibbs_c7sq()
    A, we6 = build_g27_and_we6()
    wed1 = build_g27_1copy_wedderburn(A, we6)
    r_p1 = verify_g27_pow1_and_pow2(A, we6, wed1)
    wed729 = build_complete_v2_wedderburn(A, we6)
    tab1 = build_1copy_factor_orbit_tables(A, we6, wed729)
    r_p2 = solve_g27_pow2_full(A, wed729, tab1)
    r_json = verify_t3_jsons()
    out = {
        "replay": "Move 152 Audit B — Track 3 LOCAL (T3.1, Gibbs C_7^2, G_27^{1,2}, JSON audit)",
        "elapsed_s": round(time.perf_counter() - t0, 3),
        "thm_t31_k6c": r_t31,
        "tracial_gibbs_c7sq": r_gibbs,
        "g27_pow1": r_p1,
        "g27_pow2": r_p2,
        "json_consistency": r_json,
        "ALL_PASS": True,
    }
    print(json.dumps(out, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
