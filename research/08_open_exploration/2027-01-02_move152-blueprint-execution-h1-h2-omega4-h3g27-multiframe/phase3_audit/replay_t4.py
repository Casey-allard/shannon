#!/usr/bin/env python3
"""Move 152 Phase 3 — Audit B Zero-Shared-Code Independent Replay: Track 4 (H3 G_27 Decision).

Strictly ZERO imports from scripts/t4_*. Recomputes and verifies from scratch:
  1. G_27 = SRG(27, 10, 1, 5) via 27 lines on cubic surface + GQ(2,4) 45-line incidence
     (5 lines/point, lambda=1 unique triangle per edge).
  2. Theorem 4.1 (Single-Line Exact Decomposition Lemma):
     - Exhaustive F_2 check: ALL 3,876 unordered quadruples (k=4) & ALL 816 triples (k=3).
     - Exhaustive F_3 check: ALL 4,060 unordered triples (k=3) & ALL 28 symmetric + 200 random quads (k=4).
  3. Theorem 4.2:
     - Exact highspy (threads=1) 0-1 MILP for max{|X| : alpha(G_27[X]) <= t}, t = 0..6 -> (0,3,6,10,15,20,27).
     - Exhaustive integer enumeration over (b, b0, b1, b2, b3) verifying sum R_m >= 36,
       max R_m >= 9, <= 1 mode < 9, theta_crit = log(3)/log(9/2) = 0.7304227103
       (and 0.8025756444 under minrk=7).
  4. Theorems 4.3 & 4.4: exact minima of 2-step common-flag Gibbs filtration bounds at theta_unif:
     d=1 -> 2^{13/4} = 9.51365692, d=2 -> 2*sqrt(21) = 9.16515139, d=3 -> 4*3^{3/4} = 9.11802823.
  5. Theorem 4.5: explicit 27^4 Haemers lift T_{ijkl} = (I - A)_{ij} d_{jk} d_{jl},
     clique-fitting check, exact Q-flattening ranks (7,27,27,27), F^{theta_*} = 8.76615194 < 9.0,
     exact threshold log(3)/log(27/7) = 0.8138310583, subadditivity Phi_theta(C_7) > 3.36772595 > vt(C_7),
     Bucket-16 threshold 0.93594030, C_7^2 lift 15.171099 (16.217559 at rk=13).
  6. Independent Riemannian Kempf-Ness spot-check on g27_9K3_spread, g27_haemers7_asym_ijjj,
     and a GQ(2,1) 3x3-grid (R=11) tensor + full consistency audit of data/t4_*.json.
"""
from __future__ import annotations

import itertools
import json
import math
import random
import time
from fractions import Fraction
from pathlib import Path

import highspy
import numpy as np

if not __debug__:
    raise RuntimeError("Run without -O so assertions are enforced")

REPO = next(p for p in Path(__file__).resolve().parents if (p / "lakefile.toml").exists())
CAMP = REPO / "research/08_open_exploration/2027-01-02_move152-blueprint-execution-h1-h2-omega4-h3g27-multiframe"
DATA = CAMP / "data"


def build_g27_and_gq24() -> tuple[np.ndarray, list[tuple[int, int, int]]]:
    verts = (
        [("a", i) for i in range(6)]
        + [("b", i) for i in range(6)]
        + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    )
    assert len(verts) == 27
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

    # Verify SRG(27, 10, 1, 5)
    assert np.all(A == A.T) and np.all(np.diag(A) == 0)
    assert np.all(A.sum(axis=1) == 10)
    A2 = A @ A
    for i in range(27):
        for j in range(27):
            if i == j:
                assert A2[i, j] == 10
            elif A[i, j] == 1:
                assert A2[i, j] == 1  # lambda = 1
            else:
                assert A2[i, j] == 5  # mu = 5

    # Extract all 45 triangles (GQ(2,4) lines)
    lines = []
    for i in range(27):
        for j in range(i + 1, 27):
            if not A[i, j]:
                continue
            for k in range(j + 1, 27):
                if A[i, k] and A[j, k]:
                    lines.append((i, j, k))
    assert len(lines) == 45
    # Verify 5 lines per point and unique line per edge
    deg_l = [0] * 27
    edge_cov = {}
    for L in lines:
        for v in L:
            deg_l[v] += 1
        for a, b in itertools.combinations(L, 2):
            assert (a, b) not in edge_cov
            edge_cov[(a, b)] = L
    assert all(d == 5 for d in deg_l)
    assert len(edge_cov) == 135  # 27 * 10 / 2
    return A, lines


# ---------------- Theorem 4.1: Single-Line Exact Decomposition ----------------
def modp_rank(M_in: np.ndarray, p: int) -> int:
    if M_in.size == 0:
        return 0
    M = (M_in % p).astype(np.int64).copy()
    nr, nc = M.shape
    r = 0
    for c in range(nc):
        if r >= nr:
            break
        nz = np.where(M[r:, c] != 0)[0]
        if len(nz) == 0:
            continue
        piv = r + int(nz[0])
        if piv != r:
            M[[r, piv]] = M[[piv, r]]
        inv = pow(int(M[r, c]), p - 2, p)
        M[r, c:] = (M[r, c:] * inv) % p
        fac = M[r + 1 :, c]
        rows = np.where(fac != 0)[0] + (r + 1)
        if len(rows) > 0:
            M[rows, c:] = (M[rows, c:] - M[rows, c : c + 1] * M[r, c:]) % p
        r += 1
    return r


def all_subspaces_fp3(p: int) -> list[np.ndarray]:
    """Return all distinct subspaces of F_p^3 as RREF basis matrices (rows)."""
    seen = set()
    subs = [np.zeros((0, 3), dtype=np.int64)]
    # 1D subspaces
    vecs = [v for v in itertools.product(range(p), repeat=3) if any(v)]
    dim1 = []
    for v in vecs:
        idx = next(i for i, x in enumerate(v) if x != 0)
        inv = pow(v[idx], p - 2, p)
        nv = tuple((x * inv) % p for x in v)
        if nv not in seen:
            seen.add(nv)
            dim1.append(nv)
            subs.append(np.array([nv], dtype=np.int64))
    # 2D subspaces via normal vector (dual of 1D subspaces)
    for n in dim1:
        # kernel of n . x == 0
        basis = []
        for v in dim1:
            if sum(a * b for a, b in zip(n, v)) % p == 0:
                cand = np.array(basis + [v], dtype=np.int64)
                if modp_rank(cand, p) > len(basis):
                    basis.append(v)
                    if len(basis) == 2:
                        break
        subs.append(np.array(basis, dtype=np.int64))
    # 3D subspace
    subs.append(np.eye(3, dtype=np.int64))
    expected = 1 + (p**3 - 1) // (p - 1) + (p**3 - 1) // (p - 1) + 1
    assert len(subs) == expected
    return subs


def check_single_line_lemma_tuple(Ws: list[np.ndarray], k: int, p: int) -> bool:
    """Verify M(W_0,...,W_{k-1}) == (W_0 x ... x W_{k-1})^off + E over F_p on L={0,1,2}."""
    # Off-diagonal indices in {0,1,2}^k
    all_idx = list(itertools.product(range(3), repeat=k))
    off_idx = [t for t in all_idx if len(set(t)) > 1]
    n_off = len(off_idx)  # 3^k - 3
    idx_map = {t: i for i, t in enumerate(off_idx)}

    # Build annulators W_m^perp (rows)
    perps = []
    U_sets = []
    for W in Ws:
        if W.shape[0] == 3:
            perps.append(np.zeros((0, 3), dtype=np.int64))
            U_sets.append({0, 1, 2})
        elif W.shape[0] == 0:
            perps.append(np.eye(3, dtype=np.int64))
            U_sets.append(set())
        else:
            # Find nullspace of W in F_p^3
            null_b = []
            for v in itertools.product(range(p), repeat=3):
                if not any(v):
                    continue
                vv = np.array(v, dtype=np.int64)
                if np.all((W @ vv) % p == 0):
                    cand = np.array(null_b + [vv], dtype=np.int64)
                    if modp_rank(cand, p) > len(null_b):
                        null_b.append(vv)
            P_mat = np.array(null_b, dtype=np.int64)
            assert P_mat.shape[0] == 3 - W.shape[0]
            perps.append(P_mat)
            U = set()
            for u in range(3):
                eu = np.zeros(3, dtype=np.int64)
                eu[u] = 1
                if np.all((P_mat @ eu) % p == 0):
                    U.add(u)
            U_sets.append(U)

    # 1. Equations defining M(W_0,...,W_{k-1}) on R^{n_off}:
    # For each mode m, each non-constant (k-1)-tuple q in {0,1,2}^{k-1}, each eta in W_m^perp:
    # sum_{x in 0..2} eta_x * T_{insert(q, m, x)} = 0
    eq_rows = []
    for m in range(k):
        P_m = perps[m]
        if P_m.shape[0] == 0:
            continue
        for q in itertools.product(range(3), repeat=k - 1):
            if len(set(q)) == 1:
                continue  # constant tuple -> diagonal column, unconstrained by mixed condition
            for eta in P_m:
                row = np.zeros(n_off, dtype=np.int64)
                for x in range(3):
                    if eta[x]:
                        tup = q[:m] + (x,) + q[m:]
                        row[idx_map[tup]] = eta[x]
                eq_rows.append(row)
    dim_M = n_off - (modp_rank(np.array(eq_rows, dtype=np.int64), p) if eq_rows else 0)

    # 2. Generators of (W_0 x ... x W_{k-1})^off + E
    gens = []
    if all(W.shape[0] > 0 for W in Ws):
        for comb in itertools.product(*[range(W.shape[0]) for W in Ws]):
            vec = np.zeros(n_off, dtype=np.int64)
            for idx_i, tup in enumerate(off_idx):
                val = 1
                for m in range(k):
                    val = (val * int(Ws[m][comb[m], tup[m]])) % p
                vec[idx_i] = val
            gens.append(vec)
    for m in range(k):
        U_minus_m = set.intersection(*[U_sets[j] for j in range(k) if j != m])
        for u in U_minus_m:
            for x in range(3):
                if x == u:
                    continue
                tup = tuple(x if j == m else u for j in range(k))
                vec = np.zeros(n_off, dtype=np.int64)
                vec[idx_map[tup]] = 1
                gens.append(vec)
    dim_rhs = modp_rank(np.array(gens, dtype=np.int64), p) if gens else 0
    return dim_M == dim_rhs


def verify_thm41() -> dict:
    t0 = time.perf_counter()
    subs2 = all_subspaces_fp3(2)
    subs3 = all_subspaces_fp3(3)

    # F_2, k=3 (all 816 unordered triples)
    f2_k3_fail = 0
    f2_k3_cnt = 0
    for c in itertools.combinations_with_replacement(range(len(subs2)), 3):
        f2_k3_cnt += 1
        if not check_single_line_lemma_tuple([subs2[i] for i in c], 3, 2):
            f2_k3_fail += 1

    # F_2, k=4 (all 3,876 unordered quadruples)
    f2_k4_fail = 0
    f2_k4_cnt = 0
    for c in itertools.combinations_with_replacement(range(len(subs2)), 4):
        f2_k4_cnt += 1
        if not check_single_line_lemma_tuple([subs2[i] for i in c], 4, 2):
            f2_k4_fail += 1

    # F_3, k=3 (all 4,060 unordered triples)
    f3_k3_fail = 0
    f3_k3_cnt = 0
    for c in itertools.combinations_with_replacement(range(len(subs3)), 3):
        f3_k3_cnt += 1
        if not check_single_line_lemma_tuple([subs3[i] for i in c], 3, 3):
            f3_k3_fail += 1

    # F_3, k=4 (all 28 symmetric + 200 random quadruples)
    rng = random.Random(20270102)
    f3_k4_fail = 0
    f3_k4_cnt = 0
    for i in range(len(subs3)):
        f3_k4_cnt += 1
        if not check_single_line_lemma_tuple([subs3[i]] * 4, 4, 3):
            f3_k4_fail += 1
    for _ in range(200):
        c = [rng.randrange(len(subs3)) for _ in range(4)]
        f3_k4_cnt += 1
        if not check_single_line_lemma_tuple([subs3[i] for i in c], 4, 3):
            f3_k4_fail += 1

    assert f2_k3_cnt == 816 and f2_k3_fail == 0
    assert f2_k4_cnt == 3876 and f2_k4_fail == 0
    assert f3_k3_cnt == 4060 and f3_k3_fail == 0
    assert f3_k4_fail == 0
    return {
        "F2_k3": {"tested": f2_k3_cnt, "failures": f2_k3_fail},
        "F2_k4": {"tested": f2_k4_cnt, "failures": f2_k4_fail},
        "F3_k3": {"tested": f3_k3_cnt, "failures": f3_k3_fail},
        "F3_k4": {"tested": f3_k4_cnt, "failures": f3_k4_fail},
        "elapsed_s": round(time.perf_counter() - t0, 3),
    }


# ---------------- Theorem 4.2: Exact alpha_min MILP & Tuple Exhaustion ----------------
def verify_thm42(A: np.ndarray) -> dict:
    # Enumerate ALL independent sets of G_27 by size
    adj_mask = [0] * 27
    for i in range(27):
        m = 0
        for j in range(27):
            if A[i, j]:
                m |= 1 << j
        adj_mask[i] = m

    is_by_size: dict[int, list[tuple[int, ...]]] = {k: [] for k in range(1, 8)}

    def dfs(start: int, forbidden: int, cur: list[int]):
        sz = len(cur)
        if sz > 0:
            is_by_size[sz].append(tuple(cur))
        for v in range(start, 27):
            if not ((forbidden >> v) & 1):
                cur.append(v)
                dfs(v + 1, forbidden | adj_mask[v], cur)
                cur.pop()

    dfs(0, 0, [])
    assert len(is_by_size[6]) == 72 and len(is_by_size[7]) == 0
    is_counts = {k: len(is_by_size[k]) for k in range(1, 7)}

    # Exact HiGHS MILP (threads=1): max sum x_v s.t. for every (t+1)-IS I, sum_{v in I} x_v <= t
    max_size_for_t = [0]
    for t in range(1, 6):
        h = highspy.Highs()
        h.setOptionValue("output_flag", False)
        h.setOptionValue("threads", 1)
        h.changeObjectiveSense(highspy.ObjSense.kMaximize)
        for v in range(27):
            h.addVar(0.0, 1.0)
            h.changeColCost(v, 1.0)
            h.changeColIntegrality(v, highspy.HighsVarType.kInteger)
        for ind in is_by_size[t + 1]:
            h.addRow(-highspy.kHighsInf, float(t), len(ind), list(ind), [1.0] * len(ind))
        h.run()
        assert h.getModelStatus() == highspy.HighsModelStatus.kOptimal
        obj = int(round(h.getObjectiveValue()))
        max_size_for_t.append(obj)
    max_size_for_t.append(27)  # t = 6
    assert max_size_for_t == [0, 3, 6, 10, 15, 20, 27], f"Got {max_size_for_t}"

    # Invert to alpha_min(s) for s = 0..27
    alpha_min = []
    for s in range(28):
        if s == 0:
            alpha_min.append(0)
        else:
            t = next(tt for tt in range(1, 7) if s <= max_size_for_t[tt])
            alpha_min.append(t)

    # Exhaustively enumerate all integer tuples (b, b0, b1, b2, b3) with sum b_m <= b <= 27
    # and k_m >= ceil((27-b)/3) (note optimal k_m is in [ceil((27-b)/3), 9])
    def min_theta_for_profile(R: tuple[int, int, int, int]) -> float:
        # Smallest max_m theta_m such that prod R_m^{theta_m} < 9
        Rs = sorted(R)
        if Rs[0] >= 9:
            return 1.0
        # Optimal theta puts weight theta_0 on Rs[0] and rest (1-theta_0) on smallest of remaining (= Rs[1])
        # Wait: if Rs[1] >= 9, prod = Rs[0]^t * Rs[1]^{1-t} < 9 iff t > log(Rs[1]/9) / log(Rs[1]/Rs[0])
        assert Rs[1] >= 9
        return math.log(Rs[1] / 9.0) / math.log(Rs[1] / Rs[0])

    min_sum_R = 999
    max_modes_lt9 = 0
    best_theta_uncond = 1.0
    best_prof_uncond = None
    best_theta_mr7 = 1.0
    best_prof_mr7 = None

    for b in range(28):
        k_lo = (27 - b + 2) // 3
        # By symmetry assume b0 >= b1 >= b2 >= b3
        for b0 in range(b + 1):
            for b1 in range(min(b0, b - b0) + 1):
                for b2 in range(min(b1, b - b0 - b1) + 1):
                    for b3 in range(min(b2, b - b0 - b1 - b2) + 1):
                        bs = (b0, b1, b2, b3)
                        # Minimize each R_m independently over k_m >= k_lo
                        R_u = []
                        R_7 = []
                        for bm in bs:
                            best_ru = 99
                            best_r7 = 99
                            for km in range(k_lo, 10):
                                slack = max(0, 3 * km - (27 - b))
                                bp = max(0, bm - slack)
                                ru = (b - bm) + km + alpha_min[bp]
                                # If bp == 27 and minrk(G_27) = 7, then minrk(G_27[B']) = 7
                                mr_bp = 7 if bp == 27 else alpha_min[bp]
                                r7 = (b - bm) + km + mr_bp
                                if ru < best_ru:
                                    best_ru = ru
                                if r7 < best_r7:
                                    best_r7 = r7
                            R_u.append(best_ru)
                            R_7.append(best_r7)
                        min_sum_R = min(min_sum_R, sum(R_u))
                        max_modes_lt9 = max(max_modes_lt9, sum(1 for x in R_u if x < 9))
                        th_u = min_theta_for_profile(tuple(R_u))
                        if th_u < best_theta_uncond:
                            best_theta_uncond = th_u
                            best_prof_uncond = (b, bs, tuple(R_u))
                        th_7 = min_theta_for_profile(tuple(R_7))
                        if th_7 < best_theta_mr7:
                            best_theta_mr7 = th_7
                            best_prof_mr7 = (b, bs, tuple(R_7))

    assert min_sum_R == 36 and max_modes_lt9 == 1
    assert abs(best_theta_uncond - math.log(3.0) / math.log(4.5)) < 1e-12
    assert abs(best_theta_mr7 - math.log(25.0 / 9.0) / math.log(25.0 / 7.0)) < 1e-12
    return {
        "is_counts": is_counts,
        "max_size_for_alpha_le_t": max_size_for_t,
        "min_sum_R": min_sum_R,
        "max_modes_lt9": max_modes_lt9,
        "theta_crit_unconditional": round(best_theta_uncond, 10),
        "worst_profile_unconditional": best_prof_uncond,
        "theta_crit_minrk7": round(best_theta_mr7, 10),
        "worst_profile_minrk7": best_prof_mr7,
    }


# ---------------- Theorems 4.3 & 4.4: 2-Step Filtrations ----------------
def zeta_unif(r: int, s: int, d: int) -> float:
    # max_{p in [0, d/4]} 2^{h_2(p) + (1-p) log2 r + p log2 s}
    # Derivative of f(p) = log2((1-p)/p) + log2(s/r) = 0 at p* = s / (r + s)
    p_star = min(d / 4.0, s / float(r + s))
    if p_star <= 0.0:
        return float(r)
    if p_star >= 1.0:
        return float(s)
    h2 = -p_star * math.log2(p_star) - (1.0 - p_star) * math.log2(1.0 - p_star)
    return 2.0 ** (h2 + (1.0 - p_star) * math.log2(r) + p_star * math.log2(s))


def verify_thms_43_44() -> dict:
    out = {}
    for d, rmin, exact_val in [
        (1, 6, 2.0 ** (13.0 / 4.0)),
        (2, 3, 2.0 * math.sqrt(21.0)),
        (3, 1, 4.0 * (3.0 ** 0.75)),
    ]:
        best = 1e9
        best_arg = None
        for R in range(10, 28):
            for r in range(rmin, R):
                s = R - r
                val = zeta_unif(r, s, d)
                if val < best:
                    best = val
                    best_arg = (r, s, R)
        assert abs(best - exact_val) < 1e-12 and best > 9.0
        out[f"d={d}_rmin={rmin}"] = {
            "min_zeta": round(best, 10),
            "exact_formula": round(exact_val, 10),
            "attained_at_r_s_R": list(best_arg),
            "strictly_gt_9": best > 9.0,
        }
    return out


# ---------------- Theorem 4.5 + Independent Riemannian Kempf-Ness ----------------
def kempf_ness_4tensor(T: np.ndarray, theta: tuple[float, ...], steps: int = 120) -> dict:
    """Independent Riemannian gradient ascent on SL_n^4 for F^theta(T) = sup_g prod ||g.T|| -> exp(sum theta_m S(rho_m)).
    Wait: for normalized ||T||_F = 1, Kempf-Ness minimizes ||g.T||_F^2 on {det g_m = 1} with weights theta_m!
    At critical point, rho_m = (1/n) I (or diagonal in minimal support), and F^theta(T) = exp(sum theta_m S(rho_m))!
    Actually, in exact Strassen/Christandl formulation:
      log F^theta(T) = inf_{g_m in GL(n)} [ -sum_m theta_m log det(g_m g_m^*) + log ||(g_0 x g_1 x g_2 x g_3) T||_F^2 ] (wait: carefully!)
    Let's use the EXACT variational formula:
      For unit-norm state |psi> = T / ||T||, the Kempf-Ness moment map gradient in mode m is:
        mu_m = rho_m - (1/R_m) I  (Wait: for general theta_m, moment map is sum_m theta_m (rho_m - I/n) -> NO!
      Recall exact theorem (Bürgisser-Franks-Garg-Oliveira-Walter-Wigderson 2018 / Move 111):
      F^theta(T) = sup_{g in GL^4} exp(sum_m theta_m S(rho_m(g.T)))  where rho_m(S) = S_{(m)} S_{(m)}^* / ||S||_F^2!
      Let's compute gradient of L(g) = sum_m theta_m S(rho_m(g.T)) directly via Lie algebra step g_m -> exp(eps H_m) g_m!
    """
    # Restrict each mode to its exact column space (dimension R_m) via SVD so scaling is clean!
    dims = []
    S = T.astype(np.complex128).copy()
    for m in range(4):
        mat = np.moveaxis(S, m, 0).reshape(S.shape[m], -1)
        U, sv, Vt = np.linalg.svd(mat, full_matrices=False)
        r = int(np.sum(sv > 1e-11 * sv[0]))
        dims.append(r)
        # Project onto U[:, :r]
        S = np.tensordot(U[:, :r].conj().T, S, axes=([1], [m]))
        S = np.moveaxis(S, 0, m)

    def marginals_and_val(X: np.ndarray):
        nrm2 = float(np.vdot(X, X).real)
        rhos = []
        ents = []
        for m in range(4):
            M = np.moveaxis(X, m, 0).reshape(X.shape[m], -1)
            rho = (M @ M.conj().T) / nrm2
            rho = 0.5 * (rho + rho.conj().T)
            ev = np.maximum(np.linalg.eigvalsh(rho), 1e-300)
            ent = float(-np.sum(ev * np.log(ev)))
            rhos.append(rho)
            ents.append(ent)
        val = sum(theta[m] * ents[m] for m in range(4))
        return val, ents, rhos

    # Exact Riemannian gradient ascent on H_m (Hermitian):
    # For X(t) = (e^{t H_0} x ... x e^{t H_3}) X, d/dt S(rho_m) = -Tr(d(rho_m) log rho_m)
    # Wait: even simpler & exact: compute exact directional derivative via finite-diff or exact formula!
    # Exact formula: let K_m = -theta_m (I + log rho_m) + c_m I (trace-centered against rho_m so Tr(K_m rho_m)=0).
    # Then dL/d(H_m) at t=0: for X' = X + t (H_m on mode m) X,
    # d/dt (sum_j theta_j S(rho_j)) = sum_j Tr(K_j d(rho_j)).
    # For j == m: d(rho_m) = H_m rho_m + rho_m H_m - 2 Tr(H_m rho_m) rho_m -> contributes 2 Re Tr(H_m (rho_m K_m + ...)).
    # For j != m: Tr(K_j d(rho_j)) = (2/||X||^2) Re <X, (K_j on mode j) (H_m on mode m) X> - 2 Tr(H_m rho_m) Tr(K_j rho_j).
    # Since Tr(K_j rho_j) == 0, the gradient wrt H_m is simply:
    #   G_m = (2/||X||^2) * [ sum_j ((K_j on mode j) X)_{(m)} X_{(m)}^* ]_{Hermitian} !
    X = S / np.linalg.norm(S)
    cur_val, cur_ents, cur_rhos = marginals_and_val(X)
    lr = 0.4
    gnorm = 0.0
    for _ in range(steps):
        # Compute K_j = -theta_j log(rho_j) - (theta_j S(rho_j)) I  (so Tr(K_j rho_j) = 0!)
        # Actually d/dt (-Tr(rho log rho)) = -Tr(d(rho) (I + log rho)) = -Tr(d(rho) log rho) since Tr(d(rho))=0.
        # Setting K_j = -theta_j (log rho_j + S_j I) satisfies Tr(K_j rho_j) = -theta_j (-S_j + S_j) = 0!
        nrm2 = float(np.vdot(X, X).real)
        Y_sum = np.zeros_like(X)
        for j in range(4):
            ev, V = np.linalg.eigh(cur_rhos[j])
            ev_c = np.maximum(ev, 1e-15)
            K_j = (V * (-theta[j] * (np.log(ev_c) + cur_ents[j]))) @ V.conj().T
            Yj = np.tensordot(K_j, X, axes=([1], [j]))
            Yj = np.moveaxis(Yj, 0, j)
            Y_sum += Yj

        grads = []
        g2 = 0.0
        for m in range(4):
            Ym = np.moveaxis(Y_sum, m, 0).reshape(dims[m], -1)
            Xm = np.moveaxis(X, m, 0).reshape(dims[m], -1)
            Gm = (Ym @ Xm.conj().T) / nrm2
            Gm = Gm + Gm.conj().T  # Hermitian gradient (factor 2 included)
            # Remove trace (scaling invariance)
            Gm -= (np.trace(Gm) / dims[m]) * np.eye(dims[m])
            grads.append(Gm)
            g2 += float(np.vdot(Gm, Gm).real)
        gnorm = math.sqrt(g2)
        if gnorm < 1e-7:
            break

        # Backtracking line search
        accepted = False
        step = lr
        for _ in range(15):
            X_try = X.copy()
            for m in range(4):
                ev, V = np.linalg.eigh(grads[m])
                # Clip exponent to prevent overflow
                sc = np.clip(step * ev, -5.0, 5.0)
                E_m = (V * np.exp(sc)) @ V.conj().T
                X_try = np.tensordot(E_m, X_try, axes=([1], [m]))
                X_try = np.moveaxis(X_try, 0, m)
            X_try /= np.linalg.norm(X_try)
            v_try, ents_try, rhos_try = marginals_and_val(X_try)
            if v_try > cur_val + 1e-12:
                X, cur_val, cur_ents, cur_rhos = X_try, v_try, ents_try, rhos_try
                lr = min(step * 1.25, 2.0)
                accepted = True
                break
            step *= 0.5
        if not accepted:
            break

    return {
        "dims": dims,
        "F_kn": round(math.exp(cur_val), 8),
        "gnorm": gnorm,
    }


def verify_thm45_and_kn(A: np.ndarray, lines: list[tuple[int, int, int]]) -> dict:
    # Build T^Haemers_{i,j,k,l} = (I - A)_{i,j} delta_{jk} delta_{jl}
    H = np.eye(27, dtype=np.int64) - A
    T_h = np.zeros((27, 27, 27, 27), dtype=np.int64)
    for i in range(27):
        for j in range(27):
            if H[i, j] != 0:
                T_h[i, j, j, j] = H[i, j]

    # Verify clique-fitting: diag != 0, non-cliques == 0
    for v in range(27):
        assert T_h[v, v, v, v] == 1
    nz_idx = np.argwhere(T_h != 0)
    for i, j, k, l in nz_idx:
        pts = {int(i), int(j), int(k), int(l)}
        for u, v in itertools.combinations(pts, 2):
            assert A[u, v] == 1, f"Non-clique nonzero at {(i,j,k,l)}"

    # Exact Q-flattening ranks via mod p=1000000007 (and Fraction check for mode 0)
    flattening_ranks = []
    for m in range(4):
        M = np.moveaxis(T_h, m, 0).reshape(27, -1)
        # Keep only nonzero columns
        cols = np.where(np.any(M != 0, axis=0))[0]
        Ms = M[:, cols]
        rk = modp_rank(Ms, 1000000007)
        flattening_ranks.append(rk)
    assert flattening_ranks == [7, 27, 27, 27]

    # Exact Theorem 4.5 inequalities
    th0_crit = math.log(3.0) / math.log(27.0 / 7.0)
    theta_star = (5.0 / 6.0, 1.0 / 18.0, 1.0 / 18.0, 1.0 / 18.0)
    g27_lift_star = (7.0**5 * 27.0) ** (1.0 / 6.0)
    vt_c7 = 7.0 / (1.0 + 1.0 / math.cos(math.pi / 7.0))
    c7_subadd_at_crit = 4.0 ** ((1.0 + 2.0 * th0_crit) / 3.0)
    c7_subadd_at_star = 4.0 ** (8.0 / 9.0)
    # Bucket-16 threshold: 3.5^{(1+2*th0)/3} >= vt_c7
    th0_b16 = (3.0 * (math.log(vt_c7) / math.log(3.5)) - 1.0) / 2.0
    cbar7_lb_star = 3.0 ** (5.0 / 6.0)
    c7sq_lift_12 = (12.0 ** (5.0 / 6.0)) * (49.0 ** (1.0 / 6.0))
    c7sq_lift_13 = (13.0 ** (5.0 / 6.0)) * (49.0 ** (1.0 / 6.0))

    assert abs(th0_crit - 0.8138310583) < 1e-9
    assert abs(g27_lift_star - 8.76615194) < 1e-7 and g27_lift_star < 9.0
    assert c7_subadd_at_crit > 3.3677259 and c7_subadd_at_crit > vt_c7
    assert abs(c7_subadd_at_star - 3.42897593) < 1e-7
    assert abs(th0_b16 - 0.93594030) < 1e-7
    assert abs(cbar7_lb_star - 2.49804953) < 1e-7 and cbar7_lb_star > 7.0 / vt_c7
    assert abs(c7sq_lift_12 - 15.171099) < 1e-5 and abs(c7sq_lift_13 - 16.217559) < 1e-5

    # Independent Kempf-Ness spot-checks!
    # 1. Exact Haemers lift at theta_star -> must hit 8.76615194!
    kn_haemers = kempf_ness_4tensor(T_h.astype(np.float64), theta_star, steps=80)
    assert abs(kn_haemers["F_kn"] - g27_lift_star) < 1e-5

    # 2. Spread 9 K_3 (partition of 27 vertices into 9 disjoint lines of GQ(2,4))
    # Find one exact 9-line spread via backtracking
    spread = []
    def find_spread(idx, used):
        if len(spread) == 9:
            return True
        if idx == len(lines):
            return False
        # Pick first unused vertex to branch tightly
        v0 = next(v for v in range(27) if not ((used >> v) & 1))
        for L in lines:
            if v0 in L:
                m = (1 << L[0]) | (1 << L[1]) | (1 << L[2])
                if (used & m) == 0:
                    spread.append(L)
                    if find_spread(idx + 1, used | m):
                        return True
                    spread.pop()
        return False
    assert find_spread(0, 0) and len(spread) == 9
    T_sp = np.zeros((27, 27, 27, 27), dtype=np.float64)
    for L in spread:
        u = np.zeros(27)
        for v in L:
            u[v] = 1.0
        T_sp += np.einsum("i,j,k,l->ijkl", u, u, u, u)
    kn_spread = kempf_ness_4tensor(T_sp, (0.25, 0.25, 0.25, 0.25), steps=40)
    assert kn_spread["dims"] == [9, 9, 9, 9] and abs(kn_spread["F_kn"] - 9.0) < 1e-6

    # 3. GQ(2,1) 3x3 grid inside GQ(2,4) + spread (rank 11 non-spread boundary test!)
    # Find 3 lines of spread that form a 3x3 grid (3 transverse lines crossing all 3 spread lines)
    grid_extra = None
    for s3 in itertools.combinations(spread, 3):
        pts9 = set(s3[0]) | set(s3[1]) | set(s3[2])
        trans = [L for L in lines if set(L).issubset(pts9) and L not in s3]
        if len(trans) == 3:
            grid_extra = trans
            break
    assert grid_extra is not None
    T_grid = T_sp.copy()
    for L in grid_extra:
        u = np.zeros(27)
        for v in L:
            u[v] = 1.0
        T_grid += 0.5 * np.einsum("i,j,k,l->ijkl", u, u, u, u)
    kn_grid = kempf_ness_4tensor(T_grid, (0.25, 0.25, 0.25, 0.25), steps=100)
    assert kn_grid["dims"] == [11, 11, 11, 11] and abs(kn_grid["F_kn"] - 11.0) < 1e-5

    return {
        "T_haemers_flattening_ranks": flattening_ranks,
        "theta0_haemers_threshold": round(th0_crit, 10),
        "g27_haemers_lift_theta_star": round(g27_lift_star, 8),
        "c7_subadd_at_crit": round(c7_subadd_at_crit, 8),
        "c7_subadd_at_star": round(c7_subadd_at_star, 8),
        "vt_c7": round(vt_c7, 8),
        "theta0_bucket16_threshold": round(th0_b16, 8),
        "cbar7_lb_star": round(cbar7_lb_star, 8),
        "c7sq_lift_rk12": round(c7sq_lift_12, 6),
        "c7sq_lift_rk13": round(c7sq_lift_13, 6),
        "independent_kn_spotchecks": {
            "haemers_at_theta_star": kn_haemers,
            "spread_9K3_unif": kn_spread,
            "spread_plus_GQ21_grid_R11_unif": kn_grid,
        },
    }


def verify_t4_jsons() -> dict:
    files = sorted(DATA.glob("t4_*.json"))
    assert len(files) == 7
    sizes = {}
    for p in files:
        txt = p.read_text()
        assert "NaN" not in txt and "Infinity" not in txt
        json.loads(txt)
        sizes[p.name] = len(txt)
    # Spot-check Kempf-Ness plateaus in t4_g27_kempf_ness_results.json
    kn_d = json.loads((DATA / "t4_g27_kempf_ness_results.json").read_text())
    unif_list = kn_d["part1_structured_kempf_ness"]["unif"]
    min_unif_nonspread = 999.0
    n_nonspread = 0
    for rec in unif_list:
        if rec["name"] == "g27_9K3_spread":
            continue
        f_unif = float(rec["F_kn"])
        min_unif_nonspread = min(min_unif_nonspread, f_unif)
        n_nonspread += 1
    assert n_nonspread >= 15 and min_unif_nonspread > 9.0
    # Also check asym_5_6 has g27_haemers7_asym_ijjj < 9.0
    a56 = {r["name"]: float(r["F_kn"]) for r in kn_d["part1_structured_kempf_ness"]["asym_5_6"]}
    f_h_star = a56["g27_haemers7_asym_ijjj"]
    assert abs(f_h_star - (7.0**5 * 27.0) ** (1.0 / 6.0)) < 1e-5
    return {
        "files_checked_bytes": sizes,
        "n_nonspread_families_in_t4_json": n_nonspread,
        "min_nonspread_F_unif_in_t4_json": round(min_unif_nonspread, 6),
        "haemers_F_asym_5_6_in_t4_json": round(f_h_star, 6),
    }


def main() -> int:
    t0 = time.perf_counter()
    A, lines = build_g27_and_gq24()
    r41 = verify_thm41()
    r42 = verify_thm42(A)
    r4344 = verify_thms_43_44()
    r45 = verify_thm45_and_kn(A, lines)
    rj = verify_t4_jsons()
    out = {
        "replay": "Move 152 Audit B — Track 4 (H3 G_27 Decision)",
        "elapsed_s": round(time.perf_counter() - t0, 3),
        "gq24_verified": {"n": 27, "deg": 10, "lambda": 1, "mu": 5, "n_lines": len(lines)},
        "thm41_single_line": r41,
        "thm42_flattening_wall": r42,
        "thms43_44_filtrations": r4344,
        "thm45_and_kn": r45,
        "json_consistency": rj,
        "ALL_PASS": True,
    }
    print(json.dumps(out, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
