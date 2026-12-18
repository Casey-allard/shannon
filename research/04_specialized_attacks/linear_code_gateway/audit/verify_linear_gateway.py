#!/usr/bin/env python3
"""
Independent Zero-Shared-Code Red-Team Verifier & Workspace Hygiene Auditor
for /home/callard/shannon/research/04_specialized_attacks/linear_code_gateway/

ZERO imports from linear_ub/ or linear_lb/. Reads their JSONs/reports as data only.
Recomputes all mathematical checks from scratch on CPU only.
"""

import json
import math
import os
import subprocess
import time
from collections import Counter, deque
from itertools import combinations, product
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

GATEWAY_DIR = Path("/home/callard/shannon/research/04_specialized_attacks/linear_code_gateway")
UB_DIR = GATEWAY_DIR / "linear_ub"
LB_DIR = GATEWAY_DIR / "linear_lb"
AUDIT_DIR = GATEWAY_DIR / "audit"
SCRATCH_DIR = Path("/home/callard/.gemini/antigravity-cli/brain/61f39c30-c87f-4619-9afd-bc852e0b6c3a/scratch")
REPO_ROOT = Path("/home/callard/shannon")


# =============================================================================
# PART 1: TRACK A (linear_ub/) INDEPENDENT RECOMPUTATION
# =============================================================================

def mod_inv(a: int, p: int) -> int:
    return pow(int(a) % p, p - 2, p)


def gf_rank_mod_p(mat: np.ndarray, p: int) -> int:
    """Exact rank of an integer matrix over F_p via Gaussian elimination."""
    A = (np.array(mat, dtype=np.int64) % p).copy()
    nrows, ncols = A.shape
    rank = 0
    for col in range(ncols):
        piv = None
        for r in range(rank, nrows):
            if A[r, col] != 0:
                piv = r
                break
        if piv is None:
            continue
        if piv != rank:
            A[[rank, piv]] = A[[piv, rank]]
        inv_p = mod_inv(int(A[rank, col]), p)
        A[rank] = (A[rank] * inv_p) % p
        # Eliminate below
        if rank + 1 < nrows:
            factors = A[rank + 1:, col]
            nz = np.nonzero(factors)[0]
            if nz.size > 0:
                rows_to_upd = rank + 1 + nz
                A[rows_to_upd] = (A[rows_to_upd] - factors[nz, None] * A[rank][None, :]) % p
        rank += 1
        if rank == nrows:
            break
    return rank


def is_in_span_mod_p(mat: np.ndarray, target: np.ndarray, p: int) -> bool:
    """Check if target (1D) is in row space of mat over F_p."""
    r0 = gf_rank_mod_p(mat, p)
    aug = np.vstack([mat, target[None, :]])
    r1 = gf_rank_mod_p(aug, p)
    return r0 == r1


def admissible_points_Fp(p: int, d: int) -> np.ndarray:
    """
    All x in F_p^d \\ {0} such that NO nonzero scalar multiple a*x lies in M_d = {0, 1, p-1}^d.
    """
    pts = np.array(list(product(range(p), repeat=d)), dtype=np.int64)
    # Exclude 0
    pts = pts[np.any(pts != 0, axis=1)]
    bad_vals = {0, 1, p - 1}
    keep = np.ones(len(pts), dtype=bool)
    for a in range(1, (p - 1) // 2 + 1):
        scaled = (pts * a) % p
        in_M = np.all((scaled == 0) | (scaled == 1) | (scaled == p - 1), axis=1)
        keep &= ~in_M
    return pts[keep]


def compute_D_min_unreduced(p: int, d: int, max_deg: int) -> int:
    """
    Completely unreduced exact computation of D_min(p, d):
    minimum total degree D of f in F_p[x_1,...,x_d]/(x_j^p - x_j)
    such that f(0) = 1 and f(x) = 0 for all x in A_d.
    """
    A_pts = admissible_points_Fp(p, d)
    # All points: [0] followed by A_pts
    all_pts = np.vstack([np.zeros((1, d), dtype=np.int64), A_pts])
    target = np.zeros(len(all_pts), dtype=np.int64)
    target[0] = 1

    # Generate all monomials grouped by total degree
    exps_by_deg = {deg: [] for deg in range(max_deg + 1)}
    for exp in product(range(p), repeat=d):
        s = sum(exp)
        if s <= max_deg:
            exps_by_deg[s].append(exp)

    # Precompute powers all_pts[:, j]^e mod p
    pows = np.ones((d, p, len(all_pts)), dtype=np.int64)
    for j in range(d):
        for e in range(1, p):
            pows[j, e] = (pows[j, e - 1] * all_pts[:, j]) % p

    rows = []
    for deg in range(max_deg + 1):
        for exp in exps_by_deg[deg]:
            val = np.ones(len(all_pts), dtype=np.int64)
            for j, e in enumerate(exp):
                if e > 0:
                    val = (val * pows[j, e]) % p
            rows.append(val)
        if rows:
            M = np.array(rows, dtype=np.int64)
            if is_in_span_mod_p(M, target, p):
                return deg
    return -1


def compute_D_min_reynolds_F7_d4() -> int:
    """
    Exact Reynolds-averaged computation of D_min(F_7^4).
    By Maschke's theorem, |B_4 x F_7^*| = 2^4 * 4! * 6 = 2304, gcd(2304, 7) = 1,
    so the minimum degree among (B_4 x F_7^*)-invariant polynomials equals the
    unreduced minimum degree identically.
    """
    p, d = 7, 4
    # Orbit representatives of F_7^* x B_4 on A_4 (admissible points):
    # Under B_4, classified by (c0, c1, c2, c3) with c1+c2+c3 <= 4.
    # Under F_7^*/{+-1} = Z_3, (c1, c2, c3) shifts cyclically.
    # Admissible iff at least two of c1, c2, c3 are nonzero.
    orb_reps = []
    seen = set()
    for c1 in range(d + 1):
        for c2 in range(d + 1 - c1):
            for c3 in range(d + 1 - c1 - c2):
                if sum(1 for c in (c1, c2, c3) if c > 0) < 2:
                    continue
                cyc = min((c1, c2, c3), (c2, c3, c1), (c3, c1, c2))
                if cyc not in seen:
                    seen.add(cyc)
                    c0 = d - (c1 + c2 + c3)
                    rep = [0] * c0 + [1] * c1 + [2] * c2 + [3] * c3
                    orb_reps.append(rep)

    # All points: [0,0,0,0] plus orbit reps
    all_pts = np.array([[0, 0, 0, 0]] + orb_reps, dtype=np.int64)
    target = np.zeros(len(all_pts), dtype=np.int64)
    target[0] = 1

    # Invariant monomial basis:
    # Even exponents e_j in {0, 2, 4, 6} (from {+-1}^4),
    # sum(e_j) divisible by 6 (from F_7^*),
    # sorted e_1 <= e_2 <= e_3 <= e_4 (from S_4, symmetrized by summing distinct perms).
    from itertools import permutations

    sym_monoms_by_deg = {}
    for e1 in (0, 2, 4, 6):
        for e2 in (0, 2, 4, 6):
            if e2 < e1:
                continue
            for e3 in (0, 2, 4, 6):
                if e3 < e2:
                    continue
                for e4 in (0, 2, 4, 6):
                    if e4 < e3:
                        continue
                    deg = e1 + e2 + e3 + e4
                    if deg % 6 != 0:
                        continue
                    sym_monoms_by_deg.setdefault(deg, []).append((e1, e2, e3, e4))

    rows = []
    for deg in sorted(sym_monoms_by_deg.keys()):
        for tup in sym_monoms_by_deg[deg]:
            perms = set(permutations(tup))
            val = np.zeros(len(all_pts), dtype=np.int64)
            for perm in perms:
                term = np.ones(len(all_pts), dtype=np.int64)
                for j, e in enumerate(perm):
                    if e > 0:
                        term = (term * np.power(all_pts[:, j], e) % p) % p
                val = (val + term) % p
            rows.append(val)
        M = np.array(rows, dtype=np.int64)
        if is_in_span_mod_p(M, target, p):
            return deg
    return -1


def genus2_lp_exact_d3(p: int) -> dict:
    """
    Completely independent Genus-2 MacWilliams LP at d=3 over F_p (p=5 or 7).
    Enumerates ALL p^(2*3) matrices in F_p^{2x3}, partitions into exact
    GL_2(F_p) x B_3 orbits, builds exact K^(2) directly from character sums,
    checks (K^(2))^2 = p^6 I, and solves both uncoupled and coupled LPs.
    """
    d = 3
    # Build GL_2(F_p)
    gl2 = []
    for a, b, c, e in product(range(p), repeat=4):
        if (a * e - b * c) % p != 0:
            gl2.append(np.array([[a, b], [c, e]], dtype=np.int64))
    gl2_arr = np.array(gl2, dtype=np.int64)  # (|GL2|, 2, 2)

    # Canonicalize a single column mod +-1: map (x, y) to min((x,y), (-x%p, -y%p))
    # For a 2x3 matrix M, its B_3-signature is the sorted tuple of 3 +-canonical columns.
    # Its (GL_2 x B_3)-orbit canonical rep is the minimum B_3-signature over g in GL_2.
    # To make this fast for p=7 (7^6 = 117,649 matrices):
    # First group by B_3-signature! How many B_3-signatures of 3 unordered +-columns in F_p^2?
    # Number of +-columns in F_p^2 is 1 + (p^2 - 1)/2:
    # p=5: 13 -> C(13+2, 3) = 455 B_3-signatures!
    # p=7: 25 -> C(25+2, 3) = 2925 B_3-signatures!
    pm_cols = []
    seen_c = set()
    col_mult = {}
    for x in range(p):
        for y in range(p):
            c = min((x, y), ((-x) % p, (-y) % p))
            if c not in seen_c:
                seen_c.add(c)
                pm_cols.append(c)
            col_mult[c] = col_mult.get(c, 0) + 1
    pm_cols.sort()
    col_to_idx = {c: idx for idx, c in enumerate(pm_cols)}
    n_pm = len(pm_cols)

    # Precompute GL_2 action on pm_cols: action[g_idx, col_idx] = new_col_idx
    pm_mat = np.array(pm_cols, dtype=np.int64).T  # (2, n_pm)
    action = np.zeros((len(gl2), n_pm), dtype=np.int64)
    for gi, g in enumerate(gl2):
        prod_cols = (g @ pm_mat) % p
        for ci in range(n_pm):
            x, y = int(prod_cols[0, ci]), int(prod_cols[1, ci])
            c = min((x, y), ((-x) % p, (-y) % p))
            action[gi, ci] = col_to_idx[c]

    # Enumerate all 3-multisets of pm_cols (i <= j <= k) and find GL_2 orbits
    b3_to_orb = {}
    orbits = []  # list of dicts: rep_cols (3 indices), size, rank, admissible, b3_members
    fact3 = [1, 1, 2, 6]

    def b3_size(triple):
        # Number of ordered 3-tuples of vectors in F_p^2 with this +-multiset
        cnt = Counter(triple)
        perm_cnt = 6
        for v in cnt.values():
            perm_cnt //= fact3[v]
        sign_cnt = 1
        for idx in triple:
            sign_cnt *= col_mult[pm_cols[idx]]
        return perm_cnt * sign_cnt

    for i in range(n_pm):
        for j in range(i, n_pm):
            for k in range(j, n_pm):
                t = (i, j, k)
                if t in b3_to_orb:
                    continue
                # Generate full GL_2 orbit of t
                orb_members = set()
                for gi in range(len(gl2)):
                    nt = tuple(sorted((int(action[gi, i]), int(action[gi, j]), int(action[gi, k]))))
                    orb_members.add(nt)
                orb_idx = len(orbits)
                for m in orb_members:
                    b3_to_orb[m] = orb_idx
                total_sz = sum(b3_size(m) for m in orb_members)
                # Representative matrix X_j (2 x 3)
                X = np.array([pm_cols[i], pm_cols[j], pm_cols[k]], dtype=np.int64).T  # (2, 3)
                rk = gf_rank_mod_p(X, p)
                # Check admissibility: every nonzero (a, b) in F_p^2 has (a*u + b*v) not in {0, 1, p-1}^3
                adm = True
                for a in range(p):
                    for b in range(p):
                        if a == 0 and b == 0:
                            continue
                        w = (a * X[0] + b * X[1]) % p
                        if np.any(w != 0) and np.all((w == 0) | (w == 1) | (w == p - 1)):
                            adm = False
                            break
                    if not adm:
                        break
                orbits.append({
                    "rep": X,
                    "size": total_sz,
                    "rank": rk,
                    "admissible": adm,
                    "b3_members": sorted(orb_members),
                })

    n_orb = len(orbits)
    assert sum(o["size"] for o in orbits) == p ** (2 * d), "Orbit sizes must sum to p^(2d)"

    # Build exact K^(2)_{i, j} = sum_{Y in O_i} cos(2*pi/p * tr(X_j Y^T))
    # Use B_3-sum factorization: for each B_3-member (c1, c2, c3) of O_i,
    # sum over all ordered signed permutations of (c1, c2, c3).
    # Even simpler: precompute for each column pair (col_a, col_b) in pm_cols:
    # S(a, b) = sum_{v in +-a} cos(2*pi/p * (v . rep_b)) -- wait: for each distinct ordered triple of pm_cols,
    # sum_{s1, s2, s3} cos(2*pi/p * (s1 c1.x1 + s2 c2.x2 + s3 c3.x3))
    # = prod_{m=1}^3 (sum_{v in +-c_m} cos(2*pi/p * v . x_m)) because +-c_m is symmetric (sin terms cancel)!
    pm_vecs = np.array(pm_cols, dtype=np.int64)  # (n_pm, 2)
    # dot_table[a, b] = sum_{v in +-pm_cols[a]} cos(2*pi/p * (v . pm_cols[b]))
    dots = (pm_vecs @ pm_vecs.T) % p
    cos_vals = np.cos(2.0 * np.pi * dots / p)
    mult_arr = np.array([col_mult[c] for c in pm_cols], dtype=np.float64)
    # Note: for (0,0), mult=1, cos(0)=1 -> 1. For nonzero c, +-c gives 2*cos(2*pi*(c.b)/p).
    factor_table = mult_arr[:, None] * cos_vals  # (n_pm, n_pm)

    from itertools import permutations
    K = np.zeros((n_orb, n_orb), dtype=np.float64)
    rep_col_indices = []
    for o in orbits:
        X = o["rep"]
        idxs = [col_to_idx[min((int(X[0, m]), int(X[1, m])), ((-int(X[0, m])) % p, (-int(X[1, m])) % p))] for m in range(d)]
        rep_col_indices.append(idxs)

    for oi, o_i in enumerate(orbits):
        for triple in o_i["b3_members"]:
            # Distinct permutations of the 3 pm_col indices
            dperms = set(permutations(triple))
            for oj in range(n_orb):
                xj0, xj1, xj2 = rep_col_indices[oj]
                s_val = 0.0
                for a, b, c in dperms:
                    s_val += factor_table[a, xj0] * factor_table[b, xj1] * factor_table[c, xj2]
                K[oi, oj] += s_val

    # Self-test: K @ K == p^(2d) * I
    KK = K @ K
    scale_2d = float(p ** (2 * d))
    ortho_err = float(np.max(np.abs(KK - scale_2d * np.eye(n_orb))))
    ortho_rel_err = ortho_err / scale_2d

    # Solve uncoupled Genus-2 LP:
    # max sum_{j in adm} A_j
    # s.t. A_0 = 1, A_j >= 0 for j in adm (and 0 for inad), K @ A >= 0
    zero_orb = [idx for idx, o in enumerate(orbits) if o["rank"] == 0][0]
    adm_idxs = [idx for idx, o in enumerate(orbits) if o["admissible"]]
    # Note: zero_orb has rank 0, so it is admissible (no nonzero a*u + b*v exists).
    assert zero_orb in adm_idxs

    c_obj = -np.ones(len(adm_idxs), dtype=np.float64)
    A_ub = -K[:, adm_idxs]
    b_ub = np.zeros(n_orb, dtype=np.float64)
    A_eq = np.zeros((1, len(adm_idxs)), dtype=np.float64)
    A_eq[0, adm_idxs.index(zero_orb)] = 1.0
    b_eq = np.array([1.0], dtype=np.float64)
    res_unc = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=(0, None), method="highs")
    unc_sqrt = math.sqrt(-res_unc.fun) if res_unc.success else None

    # Also check coupled LP at M = p^k:
    # For a linear code of size M:
    #   sum_{adm} A_j = M^2
    #   sum_{rank==1, adm} A_j = (M - 1) * (p + 1)
    rank1_adm = [i for i, idx in enumerate(adm_idxs) if orbits[idx]["rank"] == 1]
    pk_feas = {}
    for k in range(1, d):
        M = p ** k
        A_eq_c = np.zeros((3, len(adm_idxs)), dtype=np.float64)
        A_eq_c[0, adm_idxs.index(zero_orb)] = 1.0
        A_eq_c[1, :] = 1.0
        A_eq_c[2, rank1_adm] = 1.0
        b_eq_c = np.array([1.0, float(M * M), float((M - 1) * (p + 1))], dtype=np.float64)
        rc = linprog(np.zeros(len(adm_idxs)), A_ub=A_ub, b_ub=b_ub, A_eq=A_eq_c, b_eq=b_eq_c, bounds=(0, None), method="highs")
        pk_feas[f"p^{k}={M}"] = bool(rc.success)

    return {
        "p": p,
        "d": d,
        "n_orbits": n_orb,
        "n_adm": len(adm_idxs),
        "KK_err": ortho_err,
        "KK_rel_err": ortho_rel_err,
        "uncoupled_sqrt_opt": unc_sqrt,
        "pk_feasible": pk_feas,
    }


def build_F7_1word_symmetric_K(d: int):
    """
    Build exact symmetric-orthogonal Krawtchouk matrix U for F_7^* x B_d on F_7^d.
    Orbits are Z_3-equivalence classes of (c1, c2, c3) with c1+c2+c3 <= d.
    """
    p = 7
    # Enumerate all B_d types (c0, c1, c2, c3)
    b_types = []
    for c1 in range(d + 1):
        for c2 in range(d + 1 - c1):
            for c3 in range(d + 1 - c1 - c2):
                c0 = d - c1 - c2 - c3
                b_types.append((c0, c1, c2, c3))
    b_to_idx = {t: i for i, t in enumerate(b_types)}

    # Group into Z_3 orbits (cyclic shifts of (c1, c2, c3))
    orbits = []
    orb_map = {}
    for t in b_types:
        c0, c1, c2, c3 = t
        canon = min((c1, c2, c3), (c2, c3, c1), (c3, c1, c2))
        key = (c0, canon)
        if key not in orb_map:
            orb_map[key] = len(orbits)
            orbits.append({"key": key, "members": [], "wt": d - c0})
        orbits[orb_map[key]]["members"].append(t)

    n_orb = len(orbits)
    # Orbit sizes
    fact = [math.factorial(i) for i in range(d + 1)]
    orb_sizes = np.zeros(n_orb, dtype=np.float64)
    for oi, o in enumerate(orbits):
        sz = 0
        for c0, c1, c2, c3 in o["members"]:
            sz += (fact[d] // (fact[c0] * fact[c1] * fact[c2] * fact[c3])) * (2 ** (c1 + c2 + c3))
        orb_sizes[oi] = float(sz)

    # Character table on +-classes {0, {1,6}, {2,5}, {3,4}}
    # phi[s, t] = sum_{y in class t} cos(2*pi*s*y/7)
    phi = np.zeros((4, 4), dtype=np.float64)
    phi[:, 0] = 1.0
    phi[0, 1:] = 2.0
    for s in (1, 2, 3):
        for t in (1, 2, 3):
            phi[s, t] = 2.0 * math.cos(2.0 * math.pi * s * t / 7.0)

    # For each orbit rep x of type (b0, b1, b2, b3), compute the 4-var polynomial
    # prod_{s=0}^3 (sum_{t=0}^3 phi[s, t] z_t)^{b_s}
    # Use fast 1D/3D polynomial convolution (degree <= d in (z1, z2, z3) since z0 = d - deg)
    # Even simpler: multiply sequentially by linear factors in (z1, z2, z3)
    # Store coefficients in array of shape (d+1, d+1, d+1) where poly[c1, c2, c3] is coeff of z0^{d-c1-c2-c3} z1^{c1} z2^{c2} z3^{c3}.
    # Better: precompute powers P_s^m for s=0..3, m=0..d? Still fast enough to multiply step by step for n_orb <= 190!
    K = np.zeros((n_orb, n_orb), dtype=np.float64)
    for oj, o_j in enumerate(orbits):
        b0, b1, b2, b3 = o_j["members"][0]
        # Start with poly = 1
        poly = np.zeros((1, 1, 1), dtype=np.float64)
        poly[0, 0, 0] = 1.0
        for s, cnt in enumerate((b0, b1, b2, b3)):
            if cnt == 0:
                continue
            a0, a1, a2, a3 = phi[s]
            for _ in range(cnt):
                n1, n2, n3 = poly.shape
                nxt = np.zeros((n1 + 1, n2 + 1, n3 + 1), dtype=np.float64)
                nxt[:n1, :n2, :n3] += a0 * poly
                nxt[1:, :n2, :n3] += a1 * poly
                nxt[:n1, 1:, :n3] += a2 * poly
                nxt[:n1, :n2, 1:] += a3 * poly
                poly = nxt
        for oi, o_i in enumerate(orbits):
            val = 0.0
            for c0, c1, c2, c3 in o_i["members"]:
                val += poly[c1, c2, c3]
            K[oi, oj] = val

    # Symmetric-orthogonal U_{i, j} = (K_{i, j} / 7^(d/2)) * sqrt(|O_j| / |O_i|)
    scale = 7.0 ** (d / 2.0)
    U = (K / scale) * np.sqrt(orb_sizes[None, :] / orb_sizes[:, None])
    ortho_err = float(np.max(np.abs(U @ U.T - np.eye(n_orb))))
    return orbits, orb_sizes, K, U, ortho_err


def solve_1word_dual_cut_lp(d: int, min_dual_wt: int) -> dict:
    """Solve base 1-word LP_lin and dual-hyperplane-cut LP_lin using U."""
    orbits, orb_sizes, K, U, ortho_err = build_F7_1word_symmetric_K(d)
    n_orb = len(orbits)

    # Admissible classes: wt == 0 OR at least two of (c1, c2, c3) are nonzero
    adm_idxs = []
    for i, o in enumerate(orbits):
        c0, (c1, c2, c3) = o["key"]
        if o["wt"] == 0 or sum(1 for c in (c1, c2, c3) if c > 0) >= 2:
            adm_idxs.append(i)
    zero_idx = [i for i, o in enumerate(orbits) if o["wt"] == 0][0]
    assert zero_idx in adm_idxs

    # Use scaled variables y_j = A_j / sqrt(|O_j|), so sum A_j = sum sqrt(|O_j|) y_j
    # and (K A)_i >= 0 <=> (U y)_i >= 0!
    sq = np.sqrt(orb_sizes[adm_idxs])
    c_obj = -sq
    A_ub = -U[:, adm_idxs]
    b_ub = np.zeros(n_orb, dtype=np.float64)
    A_eq = np.zeros((1, len(adm_idxs)), dtype=np.float64)
    A_eq[0, adm_idxs.index(zero_idx)] = 1.0
    b_eq = np.array([1.0], dtype=np.float64)  # |O_0| = 1 so y_0 = A_0 = 1

    res_base = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=(0, None), method="highs")
    base_opt = float(-res_base.fun)

    # Dual hyperplane cut: B_i = 0 for all i with 1 <= wt(i) < min_dual_wt
    zero_dual_rows = [i for i, o in enumerate(orbits) if 1 <= o["wt"] < min_dual_wt]
    A_eq_cut = np.vstack([A_eq, U[zero_dual_rows][:, adm_idxs]])
    b_eq_cut = np.concatenate([b_eq, np.zeros(len(zero_dual_rows), dtype=np.float64)])
    keep_ub = [i for i in range(n_orb) if i not in zero_dual_rows]
    res_cut = linprog(c_obj, A_ub=-U[keep_ub][:, adm_idxs], b_ub=np.zeros(len(keep_ub)),
                      A_eq=A_eq_cut, b_eq=b_eq_cut, bounds=(0, None), method="highs")
    cut_opt = float(-res_cut.fun) if res_cut.success else None
    ratio = cut_opt / base_opt if cut_opt is not None else None

    return {
        "d": d,
        "n_classes": n_orb,
        "ortho_err": ortho_err,
        "base_opt": base_opt,
        "min_dual_wt": min_dual_wt,
        "n_zero_dual_rows": len(zero_dual_rows),
        "cut_opt": cut_opt,
        "ratio": ratio,
    }


def verify_H5_probeL1C(l1c_json: dict) -> dict:
    """
    Independently verify H_5 ([5,3]_7) parity-check matrix from probeL1C_out.json:
    - 32 distinct subset sums
    - exact dual and primal spectra
    - exact Pless P1=35, P2=155, primal wt2=0
    - exact Lovasz dual energy E_Lov = 0.17184448542586...
    - also test the typo matrix printed in REPORT_LINEAR_UB.md line 106!
    """
    p = 7
    P5 = np.array(l1c_json["calibration"]["H5_parity_check"], dtype=np.int64)
    r, d = P5.shape
    assert (r, d) == (2, 5)

    # 1. Check 32 subset sums of columns of P5
    subs = set()
    for bits in product((0, 1), repeat=d):
        s = tuple((P5 @ np.array(bits, dtype=np.int64)) % p)
        subs.add(s)
    n_distinct_subs = len(subs)

    # Also test the REPORT_LINEAR_UB.md line 106 matrix [[1,0,1,1,2],[0,1,2,4,1]]
    P5_report_typo = np.array([[1, 0, 1, 1, 2], [0, 1, 2, 4, 1]], dtype=np.int64)
    subs_typo = set()
    for bits in product((0, 1), repeat=d):
        s = tuple((P5_report_typo @ np.array(bits, dtype=np.int64)) % p)
        subs_typo.add(s)
    n_distinct_subs_typo = len(subs_typo)

    # 2. Enumerate dual codewords (rowspace of P5) and primal codewords (kernel of P5)
    dual_words = []
    for u in product(range(p), repeat=r):
        if any(u):
            w = tuple((np.array(u, dtype=np.int64) @ P5) % p)
            dual_words.append(w)

    primal_words = []
    for x in product(range(p), repeat=d):
        if any(x):
            xv = np.array(x, dtype=np.int64)
            if np.all((P5 @ xv) % p == 0):
                primal_words.append(x)

    assert len(dual_words) == p ** r - 1
    assert len(primal_words) == p ** (d - r) - 1

    # Helper: canonical Z_3 +-type (c1, c2, c3)
    def canon_type(vec):
        c1 = sum(1 for v in vec if v in (1, 6))
        c2 = sum(1 for v in vec if v in (2, 5))
        c3 = sum(1 for v in vec if v in (3, 4))
        return min((c1, c2, c3), (c2, c3, c1), (c3, c1, c2))

    # Projective lines: divide counts by (p - 1) = 6
    dual_cnt = Counter(canon_type(w) for w in dual_words)
    dual_lines = {str(k): v // 6 for k, v in sorted(dual_cnt.items())}

    primal_cnt = Counter(canon_type(x) for x in primal_words)
    primal_lines = {str(k): v // 6 for k, v in sorted(primal_cnt.items())}

    # Pless P1, P2 over projective dual lines
    P1 = sum(sum(k) * (v // 6) for k, v in dual_cnt.items())
    P2 = sum((sum(k) ** 2) * (v // 6) for k, v in dual_cnt.items())
    primal_wt2 = sum(v // 6 for k, v in primal_cnt.items() if sum(k) == 2)

    # Exact Lovasz dual energy E_Lov:
    # Optimal Lovasz primal density on C_7:
    #   theta = 7 * cos(pi/7) / (1 + cos(pi/7))
    #   p*(t) = (cos(pi/7) + cos(6*pi*t/7)) / (7 * cos(pi/7)), t in Z_7
    # Wait: p*(0) = 1/theta, p*(+-1) = 0, sum p*(t) = 1.
    # Fourier transform: f_hat(w) = sum_{t=0}^6 p*(t) cos(2*pi*w*t/7),
    # Wait: let's compute the exact Lovasz eigenvalues lambda_t of the dual kernel!
    # By Lovasz (1979): optimal dual weights on Z_7 are
    #   mu(w) = (cos(pi/7) + cos(6*pi*w/7)) / (1 + cos(pi/7))?
    # Let's check: sum_{w=0}^6 mu(w) cos(2*pi*w*x/7) for x in {0, 1, 2, 3}:
    # Actually: cos(6*pi*w/7) = cos(2*pi*3*w/7), so its inverse DFT is supported ONLY on x in {0, +-3}!
    # Wait: for C_7, the adjacency eigenvalues are 2*cos(2*pi*w/7), with minimum at w = +-3 (2*cos(6*pi/7) = -2*cos(pi/7)).
    # So the Lovasz primal-dual kernel is:
    #   g(x) = 1 + c * 1_{x = +-1}  with g_hat(w) = 1 + c * 2*cos(2*pi*w/7) >= 0 and g_hat(+-3) = 0
    #   => c = 1 / (2 * cos(pi/7)), so g_hat(0) = 1 + 1/cos(pi/7) = (1 + cos(pi/7))/cos(pi/7) = 7 / theta!
    # Wait: by Poisson summation on C (edge-free => g(c) = 0 for c != 0 in C? No, g(c) = 0 for c in {+-1}^d? No, g(0)=1, g(+-1)=c, g(+-2,+-3)=0!):
    # Let's check directly:
    #   For C_7, the Lovasz optimal SDP matrix M_{u,v} = 1 + (1/(2 cos(pi/7))) A_{u,v} has eigenvalues
    #   lambda_w = 1 + cos(2*pi*w/7)/cos(pi/7) >= 0, with lambda_{+-3} = 0 and lambda_0 = (1+cos(pi/7))/cos(pi/7) = 7/theta!
    #   Then for any independent set S in C_7^d, M^{\otimes d} restricted to S is I_{|S|}, so
    #   sum_{x, y in S} M^{\otimes d}(x, y) = |S| (only diagonal survives!).
    #   For a linear code C, by Poisson summation:
    #   1 = (1/|C|) sum_{c in C} prod_j M(0, c_j) = (1/7^d) sum_{w in C^perp} prod_j lambda_{w_j}
    #   => sum_{w in C^perp} prod_j (lambda_{w_j} / lambda_0) = 7^d / (|C| * lambda_0^d) = theta^d / |C|!
    #   Subtracting w = 0 (which contributes 1):
    #   E_Lov = sum_{w in C^perp \ {0}} prod_j (lambda_{w_j} / lambda_0) = theta^d / |C| - 1!
    c_pi7 = math.cos(math.pi / 7.0)
    theta_c7 = 7.0 * c_pi7 / (1.0 + c_pi7)
    lam = [1.0 + math.cos(2.0 * math.pi * w / 7.0) / c_pi7 for w in range(7)]
    lam_norm = [v / lam[0] for v in lam]
    e_lov = 0.0
    for w in dual_words:
        prod_v = 1.0
        for coord in w:
            prod_v *= lam_norm[coord]
        e_lov += prod_v
    budget = (theta_c7 ** d) / (p ** (d - r)) - 1.0

    return {
        "n_distinct_subset_sums": n_distinct_subs,
        "report_typo_matrix_distinct_subset_sums": n_distinct_subs_typo,
        "dual_lines_match": dual_lines == l1c_json["calibration"]["H5_dual_n"],
        "primal_lines_match": primal_lines == l1c_json["calibration"]["H5_primal_m"],
        "P1": P1,
        "P2": P2,
        "primal_wt2": primal_wt2,
        "E_Lov": e_lov,
        "budget": budget,
        "E_Lov_diff_from_json": abs(e_lov - l1c_json["calibration"]["H5_e_lov"]),
        "E_Lov_diff_from_budget": abs(e_lov - budget),
    }


# =============================================================================
# PART 2: TRACK B (linear_lb/) 100% EXACT INDEPENDENT VERIFICATION
# =============================================================================

def matroid_components_exact(A: np.ndarray, p: int = 7):
    """
    Exact direct-sum decomposition of C = ker([I_r | A]) via Tutte/Oxley
    fundamental bipartite graph G_B(A).
    """
    r, k = A.shape
    A_mod = A % p
    # Vertices: 0..r-1 are rows, r..r+k-1 are cols
    visited = [False] * (r + k)
    comps = []
    for start in range(r + k):
        if visited[start]:
            continue
        q = deque([start])
        visited[start] = True
        r_cnt = 0
        k_cnt = 0
        while q:
            u = q.popleft()
            if u < r:
                r_cnt += 1
                for j in range(k):
                    if A_mod[u, j] != 0 and not visited[r + j]:
                        visited[r + j] = True
                        q.append(r + j)
            else:
                k_cnt += 1
                j = u - r
                for i in range(r):
                    if A_mod[i, j] != 0 and not visited[i]:
                        visited[i] = True
                        q.append(i)
        comps.append([r_cnt + k_cnt, k_cnt])
    comps.sort(key=lambda x: (-x[0], -x[1]))
    return comps, (len(comps) == 1)


def exact_dual_dmin(P: np.ndarray, p: int = 7) -> int:
    """
    100% exact minimum Hamming weight of nonzero vectors in rowspace(P) over F_p.
    Enumerates all (p^r - 1) / (p - 1) projective coefficient vectors u in F_p^r \\ {0}
    (leading nonzero entry = 1) in vectorized NumPy chunks.
    """
    r, d = P.shape
    P_u8 = (P % p).astype(np.uint8)
    best = d + 1
    chunk_size = 200_000

    # Group by position of leading 1: pos = 0..r-1, remaining (r - 1 - pos) coords in 0..p-1
    for pos in range(r):
        rem = r - 1 - pos
        total = p ** rem
        # Build indices in chunks
        for start in range(0, total, chunk_size):
            end = min(total, start + chunk_size)
            m = end - start
            idx = np.arange(start, end, dtype=np.int64)
            U = np.zeros((m, r), dtype=np.uint8)
            U[:, pos] = 1
            for t in range(rem):
                U[:, pos + 1 + t] = (idx % p).astype(np.uint8)
                idx //= p
            # Multiply U (m, r) @ P_u8 (r, d) mod p using int32 to avoid uint8 overflow
            W = (U.astype(np.int32) @ P_u8.astype(np.int32)) % p
            wts = np.count_nonzero(W, axis=1)
            cur_min = int(wts.min())
            if cur_min < best:
                best = cur_min
    return best


def exact_n_bad_all_projective(A: np.ndarray, p: int = 7) -> dict:
    """
    100% EXACT check across ALL (3^k - 1)/2 projective ternary vectors delta in {-1, 0, 1}^k \\ {0} / {+-1}.
    Canonical projective rep: leading nonzero entry of delta is +1; remaining entries in {0, 1, 6} (mod 7).
    """
    r, k = A.shape
    A_mod = (A % p).astype(np.int32)
    # Map ternary digits {0, 1, 2} -> {0, 1, 6} mod 7
    lut = np.array([0, 1, 6], dtype=np.int32)
    chunk_size = 200_000

    total_checked = 0
    n_bad = 0
    n_g1 = 0
    n_g2 = 0
    min_bad_wt = -1
    min_bad_delta_wt = -1
    bad_examples = []

    for pos in range(k):
        rem = k - 1 - pos
        total = 3 ** rem
        for start in range(0, total, chunk_size):
            end = min(total, start + chunk_size)
            m = end - start
            idx = np.arange(start, end, dtype=np.int64)
            D = np.zeros((m, k), dtype=np.int32)
            D[:, pos] = 1
            for t in range(rem):
                D[:, pos + 1 + t] = lut[idx % 3]
                idx //= 3
            total_checked += m

            # S = D @ A^T mod 7  (shape m x r)
            S = (D @ A_mod.T) % p
            # Good coordinate iff S in {2, 3, 4, 5}
            good = (S >= 2) & (S <= 5)
            good_cnt = np.sum(good, axis=1)

            n_g1 += int(np.sum(good_cnt == 1))
            n_g2 += int(np.sum(good_cnt == 2))

            bad_mask = (good_cnt == 0)
            nb = int(np.sum(bad_mask))
            if nb > 0:
                n_bad += nb
                bad_D = D[bad_mask]
                bad_S = S[bad_mask]
                d_wts = np.count_nonzero(bad_D, axis=1)
                s_wts = np.count_nonzero(bad_S, axis=1)
                tot_wts = d_wts + s_wts
                cur_min_wt = int(tot_wts.min())
                cur_min_dwt = int(d_wts.min())
                if min_bad_wt == -1 or cur_min_wt < min_bad_wt:
                    min_bad_wt = cur_min_wt
                if min_bad_delta_wt == -1 or cur_min_dwt < min_bad_delta_wt:
                    min_bad_delta_wt = cur_min_dwt
                for bi in range(min(nb, 3 - len(bad_examples))):
                    bad_examples.append({
                        "delta": [int(x) for x in bad_D[bi]],
                        "check_part": [int(x) for x in bad_S[bi]],
                        "delta_wt": int(d_wts[bi]),
                        "full_wt": int(tot_wts[bi]),
                    })

    expected_proj = (3 ** k - 1) // 2
    assert total_checked == expected_proj, f"Checked {total_checked} != {expected_proj}"
    return {
        "n_proj_checked": total_checked,
        "n_bad": n_bad,
        "n_g1": n_g1,
        "n_g2": n_g2,
        "soft_energy": 8 * n_g1 + n_g2,
        "min_bad_wt": min_bad_wt,
        "min_bad_delta_wt": min_bad_delta_wt,
        "bad_examples": bad_examples,
    }


def verify_lb_matrix(fname: str) -> dict:
    path = LB_DIR / fname
    data = json.loads(path.read_text())
    d = data["d"]
    k = data["k"]
    r = data["r"]
    A = np.array(data["A"], dtype=np.int64)

    shape_ok = (A.shape == (r, k)) and (r + k == d)
    entries_ok = bool(np.all((A >= 0) & (A < 7)))

    P = np.hstack([np.eye(r, dtype=np.int64), A])
    G = np.hstack([(-A.T) % 7, np.eye(k, dtype=np.int64)])
    rank_P = gf_rank_mod_p(P, 7)
    rank_G = gf_rank_mod_p(G, 7)
    ortho_PG = bool(np.all((P @ G.T) % 7 == 0))

    t0 = time.time()
    dmin = exact_dual_dmin(P, 7)
    t_dmin = time.time() - t0

    t1 = time.time()
    bad_res = exact_n_bad_all_projective(A, 7)
    t_bad = time.time() - t1

    comps, indecomp = matroid_components_exact(A, 7)

    # Compare against claimed values in the JSON
    mismatches = []
    if bad_res["n_bad"] != data["n_bad"]:
        mismatches.append(f"n_bad: got {bad_res['n_bad']} vs json {data['n_bad']}")
    if bad_res["n_proj_checked"] != data["n_proj_deltas"]:
        mismatches.append(f"n_proj_deltas: got {bad_res['n_proj_checked']} vs json {data['n_proj_deltas']}")
    if bad_res["min_bad_wt"] != data["min_bad_wt"]:
        mismatches.append(f"min_bad_wt: got {bad_res['min_bad_wt']} vs json {data['min_bad_wt']}")
    if bad_res["min_bad_delta_wt"] != data["min_bad_delta_wt"]:
        mismatches.append(f"min_bad_delta_wt: got {bad_res['min_bad_delta_wt']} vs json {data['min_bad_delta_wt']}")
    if bad_res["soft_energy"] != data["soft_energy"]:
        mismatches.append(f"soft_energy: got {bad_res['soft_energy']} vs json {data['soft_energy']}")
    if dmin != data["dual_dmin"]:
        mismatches.append(f"dual_dmin: got {dmin} vs json {data['dual_dmin']}")
    if comps != data["matroid_components"]:
        mismatches.append(f"matroid_components: got {comps} vs json {data['matroid_components']}")
    if indecomp != data["is_indecomposable"]:
        mismatches.append(f"is_indecomposable: got {indecomp} vs json {data['is_indecomposable']}")

    # Also check base = 7^(k/d) and E_Lov = (theta_c7^d) / 7^k
    c_pi7 = math.cos(math.pi / 7.0)
    theta_c7 = 7.0 * c_pi7 / (1.0 + c_pi7)
    true_base = 7.0 ** (k / d)
    true_E_Lov = (theta_c7 ** d) / (7.0 ** k)

    return {
        "file": fname,
        "code": f"[{d}, {k}]_7",
        "shape_ok": shape_ok,
        "entries_ok": entries_ok,
        "rank_P": rank_P,
        "rank_G": rank_G,
        "ortho_PG": ortho_PG,
        "dual_dmin": dmin,
        "dual_dmin_time_s": round(t_dmin, 3),
        "n_proj_checked": bad_res["n_proj_checked"],
        "n_bad": bad_res["n_bad"],
        "n_g1": bad_res["n_g1"],
        "n_g2": bad_res["n_g2"],
        "soft_energy": bad_res["soft_energy"],
        "min_bad_wt": bad_res["min_bad_wt"],
        "min_bad_delta_wt": bad_res["min_bad_delta_wt"],
        "bad_examples": bad_res["bad_examples"],
        "exact_bad_time_s": round(t_bad, 3),
        "matroid_components": comps,
        "is_indecomposable": indecomp,
        "true_base": round(true_base, 6),
        "json_base": data["base"],
        "true_E_Lov": round(true_E_Lov, 6),
        "json_E_Lov": data["E_Lov"],
        "mismatches": mismatches,
        "PASS": shape_ok and entries_ok and (rank_P == r) and (rank_G == k) and ortho_PG and (len(mismatches) == 0),
    }


# =============================================================================
# PART 3: STRICT WORKSPACE & READ-ONLY HYGIENE AUDIT
# =============================================================================

def audit_hygiene() -> dict:
    bad_exts = {".pyc", ".pyo", ".bin", ".o", ".so", ".a", ".out"}
    stray_files = []
    pycache_dirs = []
    non_py_execs = []

    for root, dirs, files in os.walk(GATEWAY_DIR):
        for dn in dirs:
            if dn == "__pycache__":
                pycache_dirs.append(str(Path(root) / dn))
        for fn in files:
            fp = Path(root) / fn
            if fp.suffix in bad_exts:
                stray_files.append(str(fp))
            if fp.suffix != ".py" and os.access(fp, os.X_OK):
                non_py_execs.append(str(fp))

    scratch_files = sorted(os.listdir(SCRATCH_DIR)) if SCRATCH_DIR.exists() else []

    git_proc = subprocess.run(
        ["git", "-C", str(REPO_ROOT), "status", "--short", "--untracked-files=no"],
        capture_output=True, text=True, check=True
    )
    modified_tracked = [line for line in git_proc.stdout.splitlines() if line.strip()]

    hygiene_pass = (
        len(pycache_dirs) == 0
        and len(stray_files) == 0
        and len(non_py_execs) == 0
        and len(scratch_files) == 0
        and len(modified_tracked) == 0
    )
    return {
        "pycache_dirs": pycache_dirs,
        "stray_binary_or_pyc_files": stray_files,
        "non_py_executables": non_py_execs,
        "scratch_files": scratch_files,
        "modified_tracked_files": modified_tracked,
        "PASS": hygiene_pass,
    }


def main():
    t_start = time.time()
    print("=" * 72)
    print("INDEPENDENT ZERO-SHARED-CODE AUDIT: linear_code_gateway/")
    print("=" * 72)

    # Load Track A JSONs as data only
    l1a = json.loads((UB_DIR / "probeL1A_out.json").read_text())
    l1b = json.loads((UB_DIR / "probeL1B_out.json").read_text())
    l1c = json.loads((UB_DIR / "probeL1C_out.json").read_text())

    # 1A. Polynomial degree D_min(d)
    print("\n[1A] Recomputing exact polynomial degrees D_min(d) over F_p...")
    dmin_checks = {}
    for p, d, max_deg, expected in [
        (5, 2, 6, 4),
        (5, 3, 6, 4),
        (7, 2, 8, 6),
        (7, 3, 14, 12),
    ]:
        got = compute_D_min_unreduced(p, d, max_deg)
        json_val = l1b["part1_polynomial_degree"][f"F{p}"][f"d={d}"]["D_min_sym"]
        ok = (got == expected == json_val)
        dmin_checks[f"F{p}_d{d}_unreduced"] = {
            "recomputed": got, "expected": expected, "json_val": json_val, "PASS": ok
        }
        print(f"  F_{p}^{d} (unreduced): got={got}, json={json_val}, PASS={ok}")

    got_f7_d4 = compute_D_min_reynolds_F7_d4()
    json_f7_d4 = l1b["part1_polynomial_degree"]["F7"]["d=4"]["D_min_sym"]
    ok_f7_d4 = (got_f7_d4 == 12 == json_f7_d4)
    dmin_checks["F7_d4_reynolds_maschke"] = {
        "recomputed": got_f7_d4, "expected": 12, "json_val": json_f7_d4, "PASS": ok_f7_d4
    }
    print(f"  F_7^4 (Maschke-exact Reynolds): got={got_f7_d4}, json={json_f7_d4}, PASS={ok_f7_d4}")

    # 1B. Independent Genus-2 / 2-word linear closure at F_5^3 and F_7^3
    print("\n[1B] Recomputing exact Genus-2 MacWilliams LP at F_5^3 and F_7^3...")
    g2_f5_d3 = genus2_lp_exact_d3(5)
    g2_f7_d3 = genus2_lp_exact_d3(7)
    g2_f5_ok = (
        g2_f5_d3["KK_rel_err"] < 1e-12
        and abs(g2_f5_d3["uncoupled_sqrt_opt"] - 5.0) < 1e-8
        and g2_f5_d3["pk_feasible"] == {"p^1=5": True, "p^2=25": False}
    )
    g2_f7_ok = (
        g2_f7_d3["KK_rel_err"] < 1e-12
        and abs(g2_f7_d3["uncoupled_sqrt_opt"] - 7.0) < 1e-8
        and g2_f7_d3["pk_feasible"] == {"p^1=7": True, "p^2=49": False}
    )
    g2_f5_d3["PASS"] = g2_f5_ok
    g2_f7_d3["PASS"] = g2_f7_ok
    print(f"  F_5^3: n_orb={g2_f5_d3['n_orbits']}, KK_rel_err={g2_f5_d3['KK_rel_err']:.2e}, sqrt_opt={g2_f5_d3['uncoupled_sqrt_opt']:.8f}, pk={g2_f5_d3['pk_feasible']}, PASS={g2_f5_ok}")
    print(f"  F_7^3: n_orb={g2_f7_d3['n_orbits']}, KK_rel_err={g2_f7_d3['KK_rel_err']:.2e}, sqrt_opt={g2_f7_d3['uncoupled_sqrt_opt']:.8f}, pk={g2_f7_d3['pk_feasible']}, PASS={g2_f7_ok}")

    # Consistency check of probeL1A_out.json across F_5^{2..4} and F_7^{3..6}
    l1a_consistency = {"discrepancies": []}
    for d_key, expected_true in [("d=2", 5.0), ("d=3", 5.0), ("d=4", 25.0)]:
        ent = l1a["calibration_F5"][d_key]["genus2_lp"]
        if abs(ent["genus2_coupled_opt"] - expected_true) > 1e-6:
            l1a_consistency["discrepancies"].append(f"F5 {d_key} coupled_opt={ent['genus2_coupled_opt']} != {expected_true}")
    for d_key, expected_true in [("d=3", 7.0), ("d=4", 49.0), ("d=5", 343.0)]:
        ent = l1a["target_F7"][d_key]["genus2_lp"]
        if abs(ent["genus2_coupled_opt"] - expected_true) > 1e-6:
            l1a_consistency["discrepancies"].append(f"F7 {d_key} coupled_opt={ent['genus2_coupled_opt']} != {expected_true}")
    # Check F7 d=6 internal consistency and report discrepancy
    d6_g2 = l1a["target_F7"]["d=6"]["genus2_lp"]
    d6_rate_recomp = math.log(d6_g2["genus2_coupled_opt"]) / (6.0 * math.log(7.0))
    l1a_consistency["F7_d6_json_status"] = d6_g2["genus2_coupled_status"]
    l1a_consistency["F7_d6_json_rate"] = d6_g2["genus2_coupled_rate"]
    l1a_consistency["F7_d6_recomputed_rate"] = d6_rate_recomp
    l1a_consistency["F7_d6_report_discrepancy"] = (
        "REPORT_LINEAR_UB.md line 50 states '(exact, 343: True)' and 'G2 Coupled Rate = 0.561215', "
        f"whereas probeL1A_out.json records status='{d6_g2['genus2_coupled_status']}', "
        f"pk_feasible={d6_g2['pk_feasible']}, and rate={d6_g2['genus2_coupled_rate']:.6f} "
        f"(recomputed log_7(700.560927)/6 = {d6_rate_recomp:.6f})."
    )
    l1a_consistency["json_self_consistent"] = (
        len(l1a_consistency["discrepancies"]) == 0
        and abs(d6_rate_recomp - d6_g2["genus2_coupled_rate"]) < 1e-9
    )

    # 1C. Symmetric-orthogonal dual-hyperplane LP spot-check at d=5 and d=13
    print("\n[1C] Recomputing symmetric-orthogonal dual-hyperplane LP at d=5 and d=13...")
    lp_d5 = solve_1word_dual_cut_lp(5, min_dual_wt=3)
    lp_d13 = solve_1word_dual_cut_lp(13, min_dual_wt=3)
    j_d5 = l1b["part2_dual_hyperplane_lp_cascade"]["cascade"]["d=5"]
    j_d13 = l1b["part2_dual_hyperplane_lp_cascade"]["cascade"]["d=13"]

    lp_d5["PASS"] = (
        lp_d5["ortho_err"] < 1e-13
        and abs(lp_d5["base_opt"] - 343.0) < 1e-6
        and abs(lp_d5["cut_opt"] - 343.0) < 1e-6
        and abs(lp_d5["ratio"] - 1.0) < 1e-9
        and abs(lp_d5["base_opt"] - j_d5["lp_lin_base"]) < 1e-6
    )
    lp_d13["PASS"] = (
        lp_d13["ortho_err"] < 1e-13
        and abs(lp_d13["base_opt"] - j_d13["lp_lin_base"]) / j_d13["lp_lin_base"] < 1e-9
        and abs(lp_d13["cut_opt"] - j_d13["dual_cut"]["cut_lp_opt"]) / j_d13["dual_cut"]["cut_lp_opt"] < 1e-9
        and abs(lp_d13["ratio"] - 1.0) < 1e-9
    )
    print(f"  d=5:  classes={lp_d5['n_classes']}, ortho_err={lp_d5['ortho_err']:.2e}, base={lp_d5['base_opt']:.6f}, cut={lp_d5['cut_opt']:.6f}, ratio={lp_d5['ratio']:.8f}, PASS={lp_d5['PASS']}")
    print(f"  d=13: classes={lp_d13['n_classes']}, ortho_err={lp_d13['ortho_err']:.2e}, base={lp_d13['base_opt']:.2f}, cut={lp_d13['cut_opt']:.2f}, ratio={lp_d13['ratio']:.8f}, PASS={lp_d13['PASS']}")

    # 1D. H_5 ([5,3]_7) verification in probeL1C_out.json
    print("\n[1D] Recomputing H_5 ([5,3]_7) calibration in probeL1C_out.json...")
    h5_res = verify_H5_probeL1C(l1c)
    h5_res["PASS"] = (
        h5_res["n_distinct_subset_sums"] == 32
        and h5_res["dual_lines_match"]
        and h5_res["primal_lines_match"]
        and h5_res["P1"] == 35
        and h5_res["P2"] == 155
        and h5_res["primal_wt2"] == 0
        and h5_res["E_Lov_diff_from_json"] < 1e-12
        and h5_res["E_Lov_diff_from_budget"] < 1e-12
    )
    print(f"  H5 subset sums={h5_res['n_distinct_subset_sums']}/32 (REPORT typo matrix={h5_res['report_typo_matrix_distinct_subset_sums']}/32)")
    print(f"  P1={h5_res['P1']}, P2={h5_res['P2']}, primal_wt2={h5_res['primal_wt2']}, E_Lov={h5_res['E_Lov']:.12f}, PASS={h5_res['PASS']}")

    # 2. Track B (linear_lb/) 100% exact verification of all 6 saved matrices
    print("\n[2] 100% Exact Verification of all 6 saved JSON matrices in linear_lb/...")
    lb_files = [
        "cal_5_3.json",
        "cal_10_6.json",
        "cal_12_7.json",
        "best_13_8.json",
        "best_18_11.json",
        "best_23_14.json",
    ]
    lb_results = {}
    for fn in lb_files:
        res = verify_lb_matrix(fn)
        lb_results[fn] = res
        print(
            f"  {fn:16s} {res['code']:9s} | rank=({res['rank_P']},{res['rank_G']}) | "
            f"dual_dmin={res['dual_dmin']} ({res['dual_dmin_time_s']}s) | "
            f"n_bad={res['n_bad']}/{res['n_proj_checked']} ({res['exact_bad_time_s']}s) | "
            f"min_wt={res['min_bad_wt']} (dwt={res['min_bad_delta_wt']}) | "
            f"comps={res['matroid_components']} | PASS={res['PASS']}"
        )

    # Check minor report transcription note on best_13_8 in REPORT_LINEAR_LB.md
    lb_report_notes = [
        "REPORT_LINEAR_LB.md line 57 lists [13,8]_7 base=3.311880 and E_Lov=1.0229, "
        f"whereas exact 7^(8/13)={lb_results['best_13_8.json']['true_base']} and "
        f"theta^13/7^8={lb_results['best_13_8.json']['true_E_Lov']} (matching best_13_8.json identically)."
    ]

    # 3. Strict Workspace & Read-Only Hygiene Audit
    print("\n[3] Running Strict Workspace & Read-Only Hygiene Audit...")
    hygiene = audit_hygiene()
    print(f"  pycache_dirs={len(hygiene['pycache_dirs'])}, stray_bins={len(hygiene['stray_binary_or_pyc_files'])}, "
          f"non_py_execs={len(hygiene['non_py_executables'])}, scratch_files={len(hygiene['scratch_files'])}, "
          f"modified_tracked={len(hygiene['modified_tracked_files'])}, PASS={hygiene['PASS']}")

    all_track_a_pass = (
        all(v["PASS"] for v in dmin_checks.values())
        and g2_f5_d3["PASS"]
        and g2_f7_d3["PASS"]
        and l1a_consistency["json_self_consistent"]
        and lp_d5["PASS"]
        and lp_d13["PASS"]
        and h5_res["PASS"]
    )
    all_track_b_pass = all(v["PASS"] for v in lb_results.values())
    overall_pass = all_track_a_pass and all_track_b_pass and hygiene["PASS"]

    out = {
        "overall_PASS": overall_pass,
        "track_A_PASS": all_track_a_pass,
        "track_B_PASS": all_track_b_pass,
        "hygiene_PASS": hygiene["PASS"],
        "track_A": {
            "polynomial_degree": dmin_checks,
            "genus2_F5_d3": g2_f5_d3,
            "genus2_F7_d3": g2_f7_d3,
            "probeL1A_consistency": l1a_consistency,
            "dual_hyperplane_LP_d5": lp_d5,
            "dual_hyperplane_LP_d13": lp_d13,
            "H5_probeL1C": h5_res,
        },
        "track_B": lb_results,
        "report_prose_discrepancies": [
            "REPORT_LINEAR_UB.md line 106 prints H_5 parity-check entry (0,4) as 2 instead of 3 "
            "(the printed matrix [[1,0,1,1,2],[0,1,2,4,1]] has only 30/32 distinct subset sums due to "
            "(1,0)+(1,2)=(0,1)+(2,1)=(2,2), whereas probeL1C_out.json has the valid matrix [[1,0,1,1,3],[0,1,2,4,1]] with 32/32 distinct subset sums).",
            l1a_consistency["F7_d6_report_discrepancy"],
            lb_report_notes[0],
        ],
        "hygiene": hygiene,
        "total_audit_time_s": round(time.time() - t_start, 3),
    }

    out_path = AUDIT_DIR / "audit_out.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nWrote {out_path} in {out['total_audit_time_s']}s | OVERALL_PASS={overall_pass}")


if __name__ == "__main__":
    main()
