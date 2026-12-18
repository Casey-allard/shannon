#!/usr/bin/env python3
"""
Independent, adversarial, zero-shared-code audit of:
  /home/callard/shannon/research/04_specialized_attacks/linear_code_gateway_v2/

STRICT RULES:
- ZERO imports from genus2_asymptotic/ or w2_linear_forge/.
- CPU-only (OMP_NUM_THREADS=8, OPENBLAS_NUM_THREADS=8), ZERO GPU.
- Pure first-principles recomputation using Python/NumPy/SciPy (HiGHS).
"""

import json
import math
import os
import subprocess
import sys
import time
from collections import deque
from itertools import combinations_with_replacement, permutations

import numpy as np
from scipy.optimize import linprog

BASE_DIR = "/home/callard/shannon/research/04_specialized_attacks/linear_code_gateway_v2"
TRACK_A_DIR = os.path.join(BASE_DIR, "genus2_asymptotic")
TRACK_B_DIR = os.path.join(BASE_DIR, "w2_linear_forge")
AUDIT_DIR = os.path.join(BASE_DIR, "audit")
SCRATCH_DIR = "/home/callard/.gemini/antigravity-cli/brain/61f39c30-c87f-4619-9afd-bc852e0b6c3a/scratch"
SHANNON_REPO = "/home/callard/shannon"


# =============================================================================
# PILLAR 1: TRACK A (GENUS-2 ASYMPTOTIC) FROM-SCRATCH RECOMPUTATION
# =============================================================================

def build_col_classes(p: int):
    """
    Build the 1 + (p^2 - 1)/2 sign-classes of F_p^2 / {+-1}.
    Class 0 is (0, 0). Each nonzero class is represented by its lex-smallest
    representative among {v, -v}.
    """
    classes = [(0, 0)]
    vec_to_cls = {(0, 0): 0}
    for x in range(p):
        for y in range(p):
            if x == 0 and y == 0:
                continue
            v = (x, y)
            nv = ((-x) % p, (-y) % p)
            rep = min(v, nv)
            if rep not in vec_to_cls:
                idx = len(classes)
                classes.append(rep)
                vec_to_cls[v] = idx
                vec_to_cls[nv] = idx
    return classes, vec_to_cls


def build_pgl2_actions(p: int, classes, vec_to_cls):
    """
    Build the action of GL_2(F_p) / {+-I} on the column sign-classes.
    Returns:
      actions: list of tuples of length n_cls giving perm[c] = g(c).
      gl2_mats: list of (a, b, c, d) matrices representing GL_2 / {+-I}.
    """
    seen_mats = set()
    actions = []
    gl2_mats = []
    for a in range(p):
        for b in range(p):
            for c in range(p):
                for d in range(p):
                    det = (a * d - b * c) % p
                    if det == 0:
                        continue
                    m = (a, b, c, d)
                    nm = ((-a) % p, (-b) % p, (-c) % p, (-d) % p)
                    rep = min(m, nm)
                    if rep in seen_mats:
                        continue
                    seen_mats.add(rep)
                    gl2_mats.append(rep)
                    perm = tuple(
                        vec_to_cls[((a * vx + b * vy) % p, (c * vx + d * vy) % p)]
                        for (vx, vy) in classes
                    )
                    actions.append(perm)
    return actions, gl2_mats


def is_admissible_cols(cols_tuple, classes, p: int) -> bool:
    """
    Check if a 2 x d matrix with column sign-classes cols_tuple is in Adm_2(d):
    For every line l = (a, b) in P^1(F_p), the 1D vector w = a*u + b*v in F_p^d
    must either be identically 0, or NOT lie in {0, +-s}^d for any s in 1..(p-1)//2.
    """
    lines = [(1, 0)] + [(a, 1) for a in range(p)]
    half = (p - 1) // 2
    vecs = [classes[c] for c in cols_tuple]
    for a, b in lines:
        vals = [(a * vx + b * vy) % p for (vx, vy) in vecs]
        # Distinct nonzero symmetric magnitudes in 1..half
        mags = set()
        for v in vals:
            if v != 0:
                mags.add(min(v, p - v))
        # If len(mags) == 1, then w is nonzero and lies in {0, +-s}^d -> BAD!
        if len(mags) == 1:
            return False
    return True


def matrix_rank_f_p_cols(cols_tuple, classes, p: int) -> int:
    """Rank over F_p of the 2 x d matrix given by column sign-classes."""
    nz = [classes[c] for c in cols_tuple if c != 0]
    if not nz:
        return 0
    x0, y0 = nz[0]
    for x1, y1 in nz[1:]:
        if (x0 * y1 - y0 * x1) % p != 0:
            return 2
    return 1


def bd_orbit_size(cols_tuple, d: int) -> int:
    """Size of the B_d-orbit of a sorted tuple of d column sign-classes."""
    counts = {}
    n_nz = 0
    for c in cols_tuple:
        counts[c] = counts.get(c, 0) + 1
        if c != 0:
            n_nz += 1
    denom = 1
    for cnt in counts.values():
        denom *= math.factorial(cnt)
    return (math.factorial(d) // denom) * (1 << n_nz)


def enumerate_genus2_orbits(p: int, d: int):
    """
    Enumerate all (GL_2(F_p) x B_d)-orbits on F_p^{2 x d} from scratch.
    Uses exact canonicalization via basis pairs for rank-2 (fast even at F_7^5!)
    and exact GL_2 / {+-I} orbit generation for rank-0 and rank-1.
    Returns list of orbit dicts:
      {id, rep, rank, is_adm, size, bd_orbits (list of sorted tuples)}
    """
    classes, vec_to_cls = build_col_classes(p)
    n_cls = len(classes)

    # Precompute inverse mod p
    inv = [0] * p
    for x in range(1, p):
        inv[x] = pow(x, p - 2, p)

    # Precompute fast lookup for canonicalizing rank-2 using any ordered basis pair
    # Map (c1, c2) -> list of up to 2 GL_2 transforms mapping (v1, v2) -> (e1, e2)
    # and (v1, -v2) -> (e1, e2) (note (-v1, -v2) is same in GL_2/{+-I} as (v1, v2)).
    basis_perms = {}
    for c1 in range(1, n_cls):
        x1, y1 = classes[c1]
        for c2 in range(1, n_cls):
            x2, y2 = classes[c2]
            det = (x1 * y2 - y1 * x2) % p
            if det == 0:
                continue
            idet = inv[det]
            # Inverse of [[x1, x2], [y1, y2]] is idet * [[y2, -x2], [-y1, x1]]
            a1, b1 = (idet * y2) % p, (-idet * x2) % p
            c1m, d1m = (-idet * y1) % p, (idet * x1) % p
            p_plus = tuple(
                vec_to_cls[((a1 * vx + b1 * vy) % p, (c1m * vx + d1m * vy) % p)]
                for (vx, vy) in classes
            )
            # For (v1, -v2): negate second row of inverse
            c2m, d2m = (-c1m) % p, (-d1m) % p
            p_minus = tuple(
                vec_to_cls[((a1 * vx + b1 * vy) % p, (c2m * vx + d2m * vy) % p)]
                for (vx, vy) in classes
            )
            basis_perms[(c1, c2)] = (p_plus, p_minus)

    # For rank-1, precompute transforms mapping any nonzero class c1 -> e1=(1,0)
    # Modulo {+-I} and scaling on the second coordinate, the image of any rank-1
    # tuple only depends on which scalar multiples of v1 appear!
    # We just map v1 -> (1, 0) via any g in GL_2 and then apply scalar multiplications
    # on the first coordinate (which are in GL_2 via diag(s, 1)).
    # Actually, since rank-1 orbits are tiny in number, we can map every rank-1 tuple
    # directly by dividing all columns by the first nonzero column's scalar!
    # Wait: if all nonzero columns are multiples of v0, then for each column c = lam * v0,
    # its class is determined by min(lam, p - lam) in {1..(p-1)//2}!
    # Under GL_2, we can scale v0 by any s in 1..(p-1)//2.
    # Let's canonicalize rank-1 by mapping v0 -> (1, 0) (class idx of (1,0)) and
    # taking min over s in 1..(p-1)//2 of sorted scaled classes!
    half = (p - 1) // 2
    e1_cls = vec_to_cls[(1, 0)]
    # Precompute for each nonzero class c: the scalar ratio of every collinear class
    collinear_ratio = {}
    for c1 in range(1, n_cls):
        x1, y1 = classes[c1]
        ratios = {}
        for c2 in range(1, n_cls):
            x2, y2 = classes[c2]
            if (x1 * y2 - y1 * x2) % p == 0:
                if x1 != 0:
                    lam = (x2 * inv[x1]) % p
                else:
                    lam = (y2 * inv[y1]) % p
                ratios[c2] = min(lam, p - lam)
        collinear_ratio[c1] = ratios

    orbit_map = {}  # canonical_rep -> list of bd_orbits

    for tup in combinations_with_replacement(range(n_cls), d):
        # Determine rank and canonical rep
        nz_distinct = sorted(set(c for c in tup if c != 0))
        if not nz_distinct:
            canon = tup
        else:
            # Check if rank 1 or rank 2
            c0 = nz_distinct[0]
            x0, y0 = classes[c0]
            indep = False
            for ck in nz_distinct[1:]:
                xk, yk = classes[ck]
                if (x0 * yk - y0 * xk) % p != 0:
                    indep = True
                    break
            if not indep:
                # Rank 1: map c0 to (1,0) and minimize over scaling s in 1..half
                ratios = collinear_ratio[c0]
                n_zeros = tup.count(0)
                nz_ratios = [ratios[c] for c in tup if c != 0]
                best = None
                for s in range(1, half + 1):
                    scaled = [0] * n_zeros + sorted(
                        vec_to_cls[((s * r) % p, 0)] for r in nz_ratios
                    )
                    cand = tuple(scaled)
                    if best is None or cand < best:
                        best = cand
                canon = best
            else:
                # Rank 2: try all ordered pairs of linearly independent distinct nonzero classes
                best = None
                for i_a in range(len(nz_distinct)):
                    ca = nz_distinct[i_a]
                    for i_b in range(len(nz_distinct)):
                        if i_a == i_b:
                            continue
                        cb = nz_distinct[i_b]
                        pair = (ca, cb)
                        if pair not in basis_perms:
                            continue
                        p_plus, p_minus = basis_perms[pair]
                        cand1 = tuple(sorted(p_plus[c] for c in tup))
                        if best is None or cand1 < best:
                            best = cand1
                        cand2 = tuple(sorted(p_minus[c] for c in tup))
                        if cand2 < best:
                            best = cand2
                canon = best

        if canon not in orbit_map:
            orbit_map[canon] = []
        orbit_map[canon].append(tup)

    # Sort orbits deterministically: zero first, then by (rank, rep)
    sorted_canons = sorted(orbit_map.keys(), key=lambda r: (matrix_rank_f_p_cols(r, classes, p), r))
    orbits = []
    total_size = 0
    for oid, rep in enumerate(sorted_canons):
        bd_list = orbit_map[rep]
        sz = sum(bd_orbit_size(t, d) for t in bd_list)
        total_size += sz
        rk = matrix_rank_f_p_cols(rep, classes, p)
        adm = is_admissible_cols(rep, classes, p)
        orbits.append({
            "id": oid,
            "rep": rep,
            "rank": rk,
            "is_adm": adm,
            "size": sz,
            "bd_orbits": bd_list,
        })

    assert total_size == p ** (2 * d), f"Orbit size sum {total_size} != {p**(2*d)}"
    return orbits, classes


def build_krawtchouk_matrix(p: int, d: int, orbits, classes):
    """
    Build the exact n_orb x n_orb Genus-2 Krawtchouk matrix K[i, j] =
      sum_{Y in O_j} cos(2*pi/p * Tr(X_i^T Y))
    using exact permanent over S_d for each B_d-orbit in O_j (vectorized in NumPy).
    Valid and fast for d <= 4.
    """
    n_orb = len(orbits)
    n_cls = len(classes)

    # Precompute character table C[c1, c2] = sum_{sigma in {+-1}} cos(2pi/p * sigma * <v1, v2>)
    # Note: if c2 == 0, there is only 1 sign (the zero vector has orbit size 1, not 2),
    # so we put factor 1.0 for c2 == 0 and 2.0 * cos(...) for c2 != 0!
    C = np.zeros((n_cls, n_cls), dtype=np.float64)
    for c1 in range(n_cls):
        x1, y1 = classes[c1]
        C[c1, 0] = 1.0
        for c2 in range(1, n_cls):
            x2, y2 = classes[c2]
            dot = (x1 * x2 + y1 * y2) % p
            C[c1, c2] = 2.0 * math.cos(2.0 * math.pi * dot / p)

    # Flatten all B_d-orbits across all GL_2-orbits for vectorized permanent
    all_bd = []
    bd_orb_idx = []
    bd_denom = []
    for o in orbits:
        oid = o["id"]
        for tup in o["bd_orbits"]:
            all_bd.append(tup)
            bd_orb_idx.append(oid)
            counts = {}
            for c in tup:
                counts[c] = counts.get(c, 0) + 1
            den = 1
            for cnt in counts.values():
                den *= math.factorial(cnt)
            bd_denom.append(1.0 / den)

    all_bd_arr = np.array(all_bd, dtype=np.int32)  # (N_bd, d)
    bd_orb_idx = np.array(bd_orb_idx, dtype=np.int32)
    bd_inv_denom = np.array(bd_denom, dtype=np.float64)
    perms = list(permutations(range(d)))

    K = np.zeros((n_orb, n_orb), dtype=np.float64)
    for i, o_i in enumerate(orbits):
        rep_i = o_i["rep"]
        # M[b, r, c] = C[rep_i[r], all_bd_arr[b, c]]
        # Compute permanent of M[b] for all b simultaneously
        perm_sum = np.zeros(len(all_bd), dtype=np.float64)
        for pi in perms:
            prod = np.ones(len(all_bd), dtype=np.float64)
            for r in range(d):
                prod *= C[rep_i[r], all_bd_arr[:, pi[r]]]
            perm_sum += prod
        vals = perm_sum * bd_inv_denom
        np.add.at(K[i], bd_orb_idx, vals)

    return K


def solve_genus2_lps(p: int, d: int, orbits, K):
    """
    Solve G2_unc and G2_coupled from scratch using SciPy HiGHS.
    """
    adm_idx = [o["id"] for o in orbits if o["is_adm"]]
    rk1_adm_pos = [pos for pos, oid in enumerate(adm_idx) if orbits[oid]["rank"] == 1]
    assert adm_idx[0] == 0 and orbits[0]["rank"] == 0

    K_t = K.T  # MacWilliams matrix on count-enumerator A: (K^T A)_i = |O_i| p^{2k} B_i >= 0
    K_adm = K_t[:, adm_idx]  # (n_orb, n_adm)
    # Free variables: A_j for j in adm_idx[1:] (since A_0 = 1)
    n_free = len(adm_idx) - 1
    k0 = K_adm[:, 0]
    K_free = K_adm[:, 1:]

    # 1. G2_unc: maximize 1 + sum(A_free) s.t. K_free @ A_free >= -k0, A_free >= 0
    # Equivalently minimize -sum(A_free) s.t. -K_free @ A_free <= k0
    res_unc = linprog(
        c=-np.ones(n_free),
        A_ub=-K_free,
        b_ub=k0,
        bounds=(0, None),
        method="highs",
    )
    assert res_unc.success, f"G2_unc failed on F_{p}^{d}: {res_unc.message}"
    M_unc = math.sqrt(1.0 - res_unc.fun)

    # 2. G2_coupled: binary search on M in [1, M_unc]
    # Constraints for fixed M:
    #   A_free >= 0
    #   -K_free @ A_free <= k0
    #   sum(A_free) == M^2 - 1
    #   sum(A_free[rk1]) == (p + 1) * (M - 1)
    row_all = np.ones(n_free)
    row_rk1 = np.zeros(n_free)
    for pos in rk1_adm_pos:
        row_rk1[pos - 1] = 1.0
    A_eq = np.vstack([row_all, row_rk1])

    def is_M_feasible(M_val: float) -> bool:
        b_eq = np.array([M_val * M_val - 1.0, (p + 1.0) * (M_val - 1.0)])
        r = linprog(
            c=np.zeros(n_free),
            A_ub=-K_free,
            b_ub=k0,
            A_eq=A_eq,
            b_eq=b_eq,
            bounds=(0, None),
            method="highs",
        )
        return r.success

    if is_M_feasible(M_unc):
        M_cpl = M_unc
    else:
        lo, hi = 1.0, M_unc
        for _ in range(55):
            mid = 0.5 * (lo + hi)
            if is_M_feasible(mid):
                lo = mid
            else:
                hi = mid
        M_cpl = lo

    return M_unc, M_cpl


def audit_track_a():
    print("=== AUDIT PILLAR 1: TRACK A (GENUS-2 ASYMPTOTIC) ===")
    with open(os.path.join(TRACK_A_DIR, "probeA1_out.json")) as f:
        pA1 = json.load(f)
    with open(os.path.join(TRACK_A_DIR, "probeA2_out.json")) as f:
        pA2 = json.load(f)

    out = {
        "recomputed_genus2": {},
        "probeA1_json_audit": {},
        "probeA2_analytic_audit": {},
        "report_a_discrepancies": [],
    }

    # 1. Recompute Genus-2 orbits, n_adm, K, involution, G2_unc, G2_coupled on F_5^{3,4} and F_7^{3,4},
    #    and orbits + n_adm on F_5^5 and F_7^5!
    cases_full = [(5, 3), (5, 4), (7, 3), (7, 4)]
    cases_orb_only = [(5, 5), (7, 5)]

    for p, d in cases_full + cases_orb_only:
        t0 = time.time()
        orbits, classes = enumerate_genus2_orbits(p, d)
        n_orb = len(orbits)
        n_adm = sum(1 for o in orbits if o["is_adm"])

        ref_section = pA1["baseline_F5"] if p == 5 else pA1["target_F7"]
        ref_g2 = ref_section[f"d={d}"]["genus2_lp"]
        orb_match = (n_orb == ref_g2["n_orbits"])
        adm_match = (n_adm == ref_g2["n_adm"])

        rec = {
            "n_orb": n_orb,
            "ref_n_orb": ref_g2["n_orbits"],
            "orb_match": orb_match,
            "n_adm": n_adm,
            "ref_n_adm": ref_g2["n_adm"],
            "adm_match": adm_match,
        }

        if (p, d) in cases_full:
            K = build_krawtchouk_matrix(p, d, orbits, classes)
            p2d = float(p ** (2 * d))
            inv_err = float(np.max(np.abs(K @ K - p2d * np.eye(n_orb))) / p2d)
            M_unc, M_cpl = solve_genus2_lps(p, d, orbits, K)
            ref_unc = ref_g2["genus2_uncoupled_sqrt_opt"]
            ref_cpl = ref_g2["genus2_coupled_opt"]
            unc_diff = abs(M_unc - ref_unc)
            cpl_diff = abs(M_cpl - ref_cpl)
            rec.update({
                "involution_rel_inf_err": inv_err,
                "involution_pass": inv_err < 1e-12,
                "M_unc": M_unc,
                "ref_M_unc": ref_unc,
                "M_unc_abs_diff": unc_diff,
                "M_unc_match": unc_diff < 1e-8,
                "M_cpl": M_cpl,
                "ref_M_cpl": ref_cpl,
                "M_cpl_abs_diff": cpl_diff,
                "M_cpl_match": cpl_diff < 1e-8,
            })
            print(
                f"  F_{p}^{d}: n_orb={n_orb} ({orb_match}), n_adm={n_adm} ({adm_match}), "
                f"inv_err={inv_err:.2e}, M_unc={M_unc:.8f} (diff={unc_diff:.2e}), "
                f"M_cpl={M_cpl:.8f} (diff={cpl_diff:.2e}) [{time.time()-t0:.2f}s]"
            )
        else:
            print(
                f"  F_{p}^{d}: n_orb={n_orb} ({orb_match}), n_adm={n_adm} ({adm_match}) "
                f"[orbits-only, {time.time()-t0:.2f}s]"
            )
        out["recomputed_genus2"][f"F{p}^{d}"] = rec

    # 2. Audit probeA1_out.json across F_5^{2..6} and F_7^{3..7}
    theta_c5 = math.sqrt(5.0)
    theta_c7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    status_4_count = 0
    max_unc_p_viol = 0.0
    max_unc_d_viol = 0.0
    max_unc_gap = 0.0
    max_rate_err = 0.0
    max_ratio_err = 0.0
    all_selftests_pass = True

    for cat in ["involution", "macwilliams"]:
        for k, v in pA1["self_test_gate"][cat].items():
            if not v.get("pass", False):
                all_selftests_pass = False

    for sec_name, p, theta in [("baseline_F5", 5, theta_c5), ("target_F7", 7, theta_c7)]:
        sec = pA1[sec_name]
        for dk, entry in sec.items():
            if not dk.startswith("d=") or not isinstance(entry, dict):
                continue
            d = int(dk.split("=")[1])
            g2 = entry["genus2_lp"]
            # Check for any status_4 anywhere
            if "status_4" in str(g2.get("unc_solver", "")) or "status_4" in str(g2.get("genus2_coupled_status", "")):
                status_4_count += 1
            for pk_k, pk_v in g2.get("pk_details", {}).items():
                if "status_4" in str(pk_v.get("status", "")) or "status_4" in str(pk_v.get("solver", "")):
                    status_4_count += 1

            ur = g2["unc_residuals"]
            max_unc_p_viol = max(max_unc_p_viol, ur["primal_ineq_viol"], ur["primal_neg_viol"])
            max_unc_d_viol = max(max_unc_d_viol, ur["dual_feas_viol"], ur["dual_neg_viol"])
            max_unc_gap = max(max_unc_gap, ur["duality_gap"])

            m_unc = g2["genus2_uncoupled_sqrt_opt"]
            m_cpl = g2["genus2_coupled_opt"]
            r_unc = math.log(m_unc, p) / d
            r_cpl = math.log(m_cpl, p) / d
            max_rate_err = max(
                max_rate_err,
                abs(r_unc - g2["genus2_uncoupled_rate"]),
                abs(r_cpl - g2["genus2_coupled_rate"]),
            )
            max_ratio_err = max(
                max_ratio_err,
                abs(m_unc / (theta ** d) - entry["ratio_g2_unc_to_theta"]),
                abs(m_cpl / (theta ** d) - entry["ratio_g2_cpl_to_theta"]),
            )

    out["probeA1_json_audit"] = {
        "all_selftests_pass": all_selftests_pass,
        "status_4_count": status_4_count,
        "max_unc_p_viol": max_unc_p_viol,
        "max_unc_d_viol": max_unc_d_viol,
        "max_unc_gap": max_unc_gap,
        "max_rate_consistency_err": max_rate_err,
        "max_ratio_consistency_err": max_ratio_err,
        "pass": (
            all_selftests_pass
            and status_4_count == 0
            and max_unc_p_viol < 1e-9
            and max_unc_d_viol < 1e-9
            and max_unc_gap < 1e-9
            and max_rate_err < 1e-12
            and max_ratio_err < 1e-12
        ),
    }
    print(f"  probeA1 JSON audit: status_4={status_4_count}, max_rate_err={max_rate_err:.2e}, max_ratio_err={max_ratio_err:.2e}, pass={out['probeA1_json_audit']['pass']}")

    # 3. Independently recompute probeA2 analytic quantities
    p = 7
    a1 = np.array([
        (math.cos(math.pi / 7.0) + math.cos(6.0 * math.pi * x / 7.0)) / (1.0 + math.cos(math.pi / 7.0))
        for x in range(7)
    ], dtype=np.float64)
    a1_hat = np.real(np.fft.fft(a1))  # sum_x a1(x) exp(-2pi i k x / 7)
    # Check properties
    a1_ref = np.array(pA2["part1_asymptotic_primal_collapse"]["a1_lovasz"])
    a1_hat_ref = np.array(pA2["part1_asymptotic_primal_collapse"]["a1_lovasz_hat"])
    a1_max_err = float(np.max(np.abs(a1 - a1_ref)))
    a1_hat_max_err = float(np.max(np.abs(a1_hat - a1_hat_ref)))
    vanishing_freqs = [k for k in range(7) if abs(a1_hat[k]) < 1e-12]

    # 24 bad slices
    lines = [(1, 0), (0, 1)] + [(a, 1) for a in range(1, 7)]
    P2 = np.outer(a1, a1)  # P2[x, y] = a1(x) a1(y)
    P2_hat = np.real(np.fft.fft2(P2))
    zero_P2hat_mask = np.abs(P2_hat) < 1e-12

    slices_recomp = []
    slice_masks = []
    max_mu = -1.0
    max_mu_key = None
    for (a, b) in lines:
        for s in (1, 2, 3):
            bad_vals = {0, s, (7 - s) % 7}
            mask = np.zeros((7, 7), dtype=bool)
            for x in range(7):
                for y in range(7):
                    if (a * x + b * y) % 7 in bad_vals:
                        mask[x, y] = True
            b_ls = np.where(mask, P2, 0.0)
            mu = float(np.sum(b_ls))
            b_hat = np.real(np.fft.fft2(b_ls))
            max_abs_bhat = float(np.max(np.abs(b_hat)))
            min_bhat = float(np.min(b_hat))
            max_abs_bhat_zero = float(np.max(np.abs(b_hat[zero_P2hat_mask])))
            if mu > max_mu:
                max_mu = mu
                max_mu_key = f"l=({a},{b}),s={s}"
            slices_recomp.append({
                "line": [a, b],
                "s": s,
                "mu": mu,
                "mu_over_theta2": mu / (theta_c7 ** 2),
                "max_abs_hat_b": max_abs_bhat,
                "min_hat_b": min_bhat,
                "max_abs_hat_b_on_zero_P2hat": max_abs_bhat_zero,
            })
            slice_masks.append(((a, b), s, mask))

    # Pairwise intersections (all distinct pairs of slices, AND distinct-line pairs specifically!)
    max_pair_all = 0.0
    max_pair_distinct_lines = 0.0
    max_pair_same_line = 0.0
    for i in range(len(slice_masks)):
        l1, s1, m1 = slice_masks[i]
        for j in range(i + 1, len(slice_masks)):
            l2, s2, m2 = slice_masks[j]
            inter_mu = float(np.sum(P2[m1 & m2]))
            if inter_mu > max_pair_all:
                max_pair_all = inter_mu
            if l1 != l2:
                if inter_mu > max_pair_distinct_lines:
                    max_pair_distinct_lines = inter_mu
            else:
                if inter_mu > max_pair_same_line:
                    max_pair_same_line = inter_mu

    # Compare all 24 slices against probeA2_out.json
    ref_slices = pA2["part1_asymptotic_primal_collapse"]["slices_24"]
    max_slice_mu_err = 0.0
    max_slice_bhat_err = 0.0
    max_slice_min_err = 0.0
    max_slice_z_err = 0.0
    for s_rec, s_ref in zip(slices_recomp, ref_slices):
        assert s_rec["line"] == s_ref["line"] and s_rec["s"] == s_ref["s"]
        max_slice_mu_err = max(max_slice_mu_err, abs(s_rec["mu"] - s_ref["mu"]))
        max_slice_bhat_err = max(max_slice_bhat_err, abs(s_rec["max_abs_hat_b"] - s_ref["max_abs_hat_b"]))
        max_slice_min_err = max(max_slice_min_err, abs(s_rec["min_hat_b"] - s_ref["min_hat_b"]))
        max_slice_z_err = max(max_slice_z_err, abs(s_rec["max_abs_hat_b_on_zero_P2hat"] - s_ref["max_abs_hat_b_on_zero_P2hat"]))

    # b = 1 single-term Kronecker dual LP over maximal compatible support S_max
    # S_max = { (u, v) != (0,0) : u in {0, 1, 6}, and if u == 0 then v in {1, 6} }
    # (16 nonzero elements; h(0,0) is free, h supported on {(0,0)} U S_max,
    #  hat{h}(w) >= 0 for all w in F_7^2, sum_{u,v} h(u,v) = hat{h}(0,0) = 49, minimize h(0,0)).
    # Wait: equivalently, with hat{h}(0,0) = 1, minimize 49 * h(0,0).
    allowed = [(0, 0)]
    for u in (0, 1, 6):
        for v in range(7):
            if u == 0 and v == 0:
                continue
            if u == 0 and v not in (1, 6):
                continue
            allowed.append((u, v))
    assert len(allowed) == 17  # (0,0) + 16 nonzero elements

    # Build real DFT matrix F[w_idx, a_idx] = cos(2*pi*(w1*u + w2*v)/7)
    # Wait: since h is real and we don't even require h(u,v) = h(-u,-v), let's enforce
    # Im(hat{h}(w)) == 0 (which is equivalent to h(u,v) == h(-u,-v)) and Re(hat{h}(w)) >= 0!
    # Actually, for a valid real-valued dual h with real nonnegative Fourier transform hat{h} >= 0,
    # h MUST be even (h(-u,-v) = h(u,v)) automatically!
    F_re = np.zeros((49, len(allowed)), dtype=np.float64)
    F_im = np.zeros((49, len(allowed)), dtype=np.float64)
    for w_idx in range(49):
        w1, w2 = divmod(w_idx, 7)
        for a_idx, (u, v) in enumerate(allowed):
            ang = -2.0 * math.pi * ((w1 * u + w2 * v) % 7) / 7.0
            F_re[w_idx, a_idx] = math.cos(ang)
            F_im[w_idx, a_idx] = math.sin(ang)

    # Normalize: hat{h}(0,0) = 49 (so sum h = 49; Wait: by Parseval sum P*h = (1/49) sum hat{P}*hat{h}
    # >= (1/49)*hat{P}(0)*hat{h}(0) = theta^2 * (hat{h}(0)/49), so hat{h}(0) = 49 gives h(0,0) >= theta^2!)
    c_b1 = np.zeros(len(allowed))
    c_b1[0] = 1.0
    A_eq_b1 = np.vstack([np.ones((1, len(allowed))), F_im])
    b_eq_b1 = np.zeros(1 + 49)
    b_eq_b1[0] = 49.0
    res_b1 = linprog(
        c=c_b1,
        A_ub=-F_re,
        b_ub=np.zeros(49),
        A_eq=A_eq_b1,
        b_eq=b_eq_b1,
        bounds=(None, None),
        method="highs",
    )
    assert res_b1.success, f"b=1 LP failed: {res_b1.message}"
    opt_h1_0 = float(res_b1.fun)
    sqrt_opt_h1_0 = math.sqrt(opt_h1_0)
    b1_gap_to_theta = abs(sqrt_opt_h1_0 - theta_c7)

    out["probeA2_analytic_audit"] = {
        "theta_c7": theta_c7,
        "a1_0": float(a1[0]),
        "a1_pm1": [float(a1[1]), float(a1[6])],
        "sum_a1": float(np.sum(a1)),
        "a1_max_err_vs_json": a1_max_err,
        "a1_hat_max_err_vs_json": a1_hat_max_err,
        "vanishing_freqs": vanishing_freqs,
        "max_bad_slice_mu": max_mu,
        "max_bad_slice_key": max_mu_key,
        "max_bad_slice_ratio_to_theta2": max_mu / (theta_c7 ** 2),
        "max_pairwise_all_ratio_to_theta2": max_pair_all / (theta_c7 ** 2),
        "max_pairwise_distinct_lines_ratio_to_theta2": max_pair_distinct_lines / (theta_c7 ** 2),
        "max_pairwise_same_line_ratio_to_theta2": max_pair_same_line / (theta_c7 ** 2),
        "max_slice_mu_err_vs_json": max_slice_mu_err,
        "max_slice_bhat_err_vs_json": max_slice_bhat_err,
        "max_slice_min_err_vs_json": max_slice_min_err,
        "max_slice_z_err_vs_json": max_slice_z_err,
        "b1_n_allowed_nonzero": len(allowed) - 1,
        "b1_opt_h1_0": opt_h1_0,
        "b1_sqrt_opt_h1_0": sqrt_opt_h1_0,
        "b1_gap_to_theta_c7": b1_gap_to_theta,
        "pass": (
            a1_max_err < 1e-14
            and a1_hat_max_err < 1e-13
            and vanishing_freqs == [1, 2, 5, 6]
            and max_slice_mu_err < 1e-13
            and max_slice_bhat_err < 1e-13
            and max_slice_min_err < 1e-13
            and max_slice_z_err < 1e-13
            and b1_gap_to_theta < 1e-12
        ),
    }
    print(
        f"  probeA2 analytic: vanishing_freqs={vanishing_freqs}, max_mu/theta^2={max_mu/(theta_c7**2):.6f}, "
        f"max_pair_distinct_lines/theta^2={max_pair_distinct_lines/(theta_c7**2):.6f}, "
        f"max_pair_same_line/theta^2={max_pair_same_line/(theta_c7**2):.6f}, "
        f"b1_sqrt_opt={sqrt_opt_h1_0:.12f} (gap={b1_gap_to_theta:.2e})"
    )

    # Exhaustive check of EVERY numerical table/claim in REPORT_GENUS2_ASYMPTOTIC.md vs JSON
    report_a_checks = []
    def check_a(label, reported, actual, tol):
        err = abs(reported - actual)
        ok = err <= tol
        report_a_checks.append({
            "label": label,
            "reported": reported,
            "actual": actual,
            "err": err,
            "tol": tol,
            "pass": ok,
        })
        if not ok:
            out["report_a_discrepancies"].append({
                "location": f"REPORT_GENUS2_ASYMPTOTIC.md ({label})",
                "claimed_in_report": reported,
                "actual_in_json": actual,
                "abs_err": err,
                "tol": tol,
                "severity": "PROSE_TYPO_NON_FATAL",
            })

    # Self-test gate table
    for space, rep_err in [
        ("F5^2", 1.819e-16), ("F5^3", 6.345e-15), ("F5^4", 2.159e-14),
        ("F5^5", 8.880e-14), ("F5^6", 1.874e-13),
        ("F7^3", 5.702e-14), ("F7^4", 2.910e-13), ("F7^5", 4.614e-13), ("F7^6", 7.496e-13),
    ]:
        check_a(f"selftest.inv.{space}", rep_err, pA1["self_test_gate"]["involution"][space]["rel_inf_err"], 1e-3 * rep_err + 1e-18)
    for k_mw, rep_err in [
        ("F5^5_rand_2", 2.049e-12), ("F5^6_rand_3", 3.219e-12), ("F7^6_rand_3", 1.685e-11),
        ("F7^7_edge_free_H5_plus_H2", 6.155e-12), ("F7^7_rand5_k3", 4.077e-11),
    ]:
        check_a(f"selftest.mw.{k_mw}", rep_err, pA1["self_test_gate"]["macwilliams"][k_mw]["max_abs_err"], 1e-3 * rep_err + 1e-18)

    # F5^{2..6} table
    f5_table = [
        (2, 5, 2, 5.000000, 5.000000, 5.000000, 1.000000, 5.000000, 1.000000, 0.500000),
        (3, 11, 3, 11.180340, 10.000000, 5.000000, 0.447214, 5.000000, 0.447214, 0.333333),
        (4, 27, 7, 25.000000, 25.000000, 25.000000, 1.000000, 25.000000, 1.000000, 0.500000),
        (5, 61, 16, 55.901699, 55.000000, 41.464920, 0.741747, 26.444588, 0.473055, 0.406981),
        (6, 146, 50, 125.000000, 125.000000, 125.000000, 1.000000, 125.000000, 1.000000, 0.500000),
    ]
    for d, norb, nadm, thd, lp1, munc, runc, mcpl, rcpl, crate in f5_table:
        e = pA1["baseline_F5"][f"d={d}"]
        g2 = e["genus2_lp"]
        check_a(f"F5^{d}.n_orb", norb, g2["n_orbits"], 0)
        check_a(f"F5^{d}.n_adm", nadm, g2["n_adm"], 0)
        check_a(f"F5^{d}.theta_d", thd, e["theta_pow_d"], 1e-6)
        check_a(f"F5^{d}.lp1", lp1, e["lp_lin_1word"]["lp_lin_opt"], 1e-6)
        check_a(f"F5^{d}.M_unc", munc, g2["genus2_uncoupled_sqrt_opt"], 1e-6)
        check_a(f"F5^{d}.ratio_unc", runc, e["ratio_g2_unc_to_theta"], 1e-6)
        check_a(f"F5^{d}.M_cpl", mcpl, g2["genus2_coupled_opt"], 1e-6)
        check_a(f"F5^{d}.ratio_cpl", rcpl, e["ratio_g2_cpl_to_theta"], 1e-6)
        check_a(f"F5^{d}.cpl_rate", crate, g2["genus2_coupled_rate"], 1e-6)

    # F7^{3..7} table
    f7_table = [
        (3, 15, 5, 36.517283, 24.500000, 7.000000, 0.191690, 0.333333, 7.000000, 0.191690, 0.333333),
        (4, 51, 19, 121.152193, 92.555556, 49.000000, 0.404450, 0.500000, 49.000000, 0.404450, 0.500000),
        (5, 188, 98, 401.942659, 343.000000, 343.000000, 0.853356, 0.600000, 343.000000, 0.853356, 0.600000),
        (6, 765, 530, 1333.511977, 1221.561404, 819.747903, 0.614729, 0.574624, 710.676253, 0.532936, 0.562395),
        (7, 3001, 2446, 4424.148958, 4202.508391, 3291.723176, 0.744035, 0.594593, 2842.651147, 0.642531, 0.583825),
    ]
    for d, norb, nadm, thd, lp1, munc, runc, urate, mcpl, rcpl, crate in f7_table:
        e = pA1["target_F7"][f"d={d}"]
        g2 = e["genus2_lp"]
        check_a(f"F7^{d}.n_orb", norb, g2["n_orbits"], 0)
        check_a(f"F7^{d}.n_adm", nadm, g2["n_adm"], 0)
        check_a(f"F7^{d}.theta_d", thd, e["theta_pow_d"], 1e-6)
        check_a(f"F7^{d}.lp1", lp1, e["lp_lin_1word"]["lp_lin_opt"], 1e-6)
        check_a(f"F7^{d}.M_unc", munc, g2["genus2_uncoupled_sqrt_opt"], 1e-6)
        check_a(f"F7^{d}.ratio_unc", runc, e["ratio_g2_unc_to_theta"], 1e-6)
        check_a(f"F7^{d}.unc_rate", urate, g2["genus2_uncoupled_rate"], 1e-6)
        check_a(f"F7^{d}.M_cpl", mcpl, g2["genus2_coupled_opt"], 1e-6)
        check_a(f"F7^{d}.ratio_cpl", rcpl, e["ratio_g2_cpl_to_theta"], 1e-6)
        check_a(f"F7^{d}.cpl_rate", crate, g2["genus2_coupled_rate"], 1e-6)

    # Probe A2 Section 3.1 & 3.2 & 4.1 & 4.2 numbers
    p1_j = pA2["part1_asymptotic_primal_collapse"]
    check_a("A2.a1_pm2", 0.801938, p1_j["a1_lovasz"][2], 1e-6)
    check_a("A2.a1_pm3", 0.356896, p1_j["a1_lovasz"][3], 1e-6)
    check_a("A2.a1_hat_pm3", 1.841166, p1_j["a1_lovasz_hat"][3], 1e-6)
    check_a("A2.max_bad_slice_mu", 8.638792, p1_j["max_bad_slice_mu"], 1e-6)
    check_a("A2.max_bad_slice_ratio", 0.784851, p1_j["max_bad_slice_ratio_to_theta2"], 1e-6)
    # Line 92 prose check: distinct lines pairwise ratio!
    check_a("A2.line92_max_pairwise_distinct_lines_ratio", 0.236569, max_pair_distinct_lines / (theta_c7 ** 2), 1e-5)

    # Direct K tests table (d=5,6,7)
    sec32_table = [
        (5, 0.32858, -1.0501e7, 72, 0.428193, 32.0444, 0.07972, 0.356350),
        (6, 0.48110, -5.1723e8, 380, 0.539531, 41.8477, 0.03138, 0.319819),
        (7, 0.60131, -1.7944e10, 1541, 0.624422, 45.8611, 0.01037, 0.280854),
    ]
    for d, admf, minb, nneg, emin, sqrtm, rth, frate in sec32_table:
        e0 = p1_j["direct_K_tests"][f"d={d}"][0]
        em = p1_j["min_feas_eps_exact_K"][f"d={d}"]
        check_a(f"A2.sec32.d{d}.adm_frac", admf, e0["adm_mass_fraction"], 1e-5)
        check_a(f"A2.sec32.d{d}.min_B", minb, e0["min_B"], 1e-3 * abs(minb))
        check_a(f"A2.sec32.d{d}.n_neg", nneg, e0["n_neg_B"], 0)
        check_a(f"A2.sec32.d{d}.eps_min", emin, em["eps_min"], 1e-6)
        check_a(f"A2.sec32.d{d}.sqrt_M", sqrtm, em["sqrt_adm_mass"], 1e-4)
        check_a(f"A2.sec32.d{d}.ratio_theta", rth, em["ratio_sqrt_adm_to_theta_d"], 1e-5)
        check_a(f"A2.sec32.d{d}.feas_rate", frate, math.log(em["sqrt_adm_mass"], 7) / d, 1e-6)

    # Geom means table
    gm_map = {round(row["eps"], 4): row for row in p1_j["geom_means_vs_eps"]}
    gm_table = [
        (0.001, 0.99930, 0.00061, 0.93969, 1542.88, 0.7849),
        (0.010, 0.99301, 0.00890, 0.93429, 104.93, 0.7855),
        (0.050, 0.96507, 0.05718, 0.90439, 15.82, 0.7882),
        (0.100, 0.93014, 0.12545, 0.85432, 6.81, 0.7918),
        (0.200, 0.86028, 0.26839, 0.77296, 2.88, 0.7999),
        (0.500, 0.65071, 0.66266, 0.95270, 1.44, 0.8347),
    ]
    for eps, rth, gmain, gslice, grat, rmu in gm_table:
        row = gm_map[eps]
        check_a(f"A2.gm.eps{eps}.rth", rth, row["ratio_theta_eps_to_theta"], 1e-5)
        check_a(f"A2.gm.eps{eps}.gmain", gmain, row["geom_mean_P2hat_nz"], 1e-5)
        check_a(f"A2.gm.eps{eps}.gslice", gslice, row["max_geom_mean_abs_bhat_nz"], 1e-5)
        check_a(f"A2.gm.eps{eps}.grat", grat, row["geom_ratio_slice_over_main"], 1e-2)
        check_a(f"A2.gm.eps{eps}.rmu", rmu, row["max_mu_over_theta_eps2"], 1e-4)

    # Dual anatomy table (Section 4.1)
    p2a_j = pA2["part2a_optimal_dual_anatomy"]
    dual_table = [
        ("F5^4", 25.0000, 0.0000, 0.0947, 0.9053, 0.0000, 6, 0, 0.000, 5.43e-17),
        ("F5^5", 41.4649, 0.0000, 0.0279, 0.9721, 0.0000, 15, 0, 0.000, 3.62e-16),
        ("F5^6", 125.0000, 0.0000, 0.0069, 0.9931, 0.0143, 49, 0, 0.000, 8.43e-16),
        ("F7^5", 343.0000, 0.0000, 0.0035, 0.9965, 0.4503, 91, 6, -18.359, 0.2373),
        ("F7^6", 819.7479, 0.0000, 0.0009, 0.9991, 0.6615, 521, 8, -12.170, 0.0118),
        ("F7^7", 3291.7232, 0.0000, 0.0002, 0.9998, 0.7660, 2422, 23, -603.275, None),
    ]
    for sp, munc, r0, r1, r2, admf, ntight, nneg, minh, rat in dual_table:
        row = p2a_j[sp]
        check_a(f"A2.dual.{sp}.M_unc", munc, row["M_unc"], 1e-4)
        check_a(f"A2.dual.{sp}.r0", r0, row["by_rank"]["rank_0"]["frac"], 1e-4)
        check_a(f"A2.dual.{sp}.r1", r1, row["by_rank"]["rank_1"]["frac"], 1e-4)
        check_a(f"A2.dual.{sp}.r2", r2, row["by_rank"]["rank_2"]["frac"], 1e-4)
        check_a(f"A2.dual.{sp}.adm_frac", admf, row["by_adm"]["adm_dual_frac"], 1e-4)
        check_a(f"A2.dual.{sp}.n_tight", ntight, row["h_on_adm_free"]["n_tight_zero"], 0)
        check_a(f"A2.dual.{sp}.n_neg", nneg, row["h_on_adm_free"]["n_strictly_neg"], 0)
        check_a(f"A2.dual.{sp}.min_h", minh, row["h_on_adm_free"]["min_h"], 1e-3)
        if rat is not None:
            check_a(f"A2.dual.{sp}.ratio", rat, row["h_on_nonadm"]["ratio_neg_adm_to_pos_nonadm"], 1e-4 + 1e-2 * rat)

    # Section 4.2 numbers
    p2b_j = pA2["part2b_block_kronecker_test"]
    check_a("A2.b1.n_S_max", 16, p2b_j["b1_exact_lp_check"]["n_allowed_S_max"], 0)
    check_a("A2.b1.sqrt_h1_0", 3.31766721, p2b_j["b1_exact_lp_check"]["sqrt_opt_h1_0"], 1e-8)
    check_a("A2.kron.b3_viol", 266.7778, p2b_j["optimal_dual_kronecker_violations"]["b=3"]["max_H2b_violation_on_U_2U"], 1e-4)
    check_a("A2.kron.b5_viol", 18840217.4160, p2b_j["optimal_dual_kronecker_violations"]["b=5"]["max_H2b_violation_on_U_2U"], 1e-4)

    out["report_a_checks_total"] = len(report_a_checks)
    out["report_a_checks_passed"] = sum(1 for c in report_a_checks if c["pass"])
    out["report_a_checks_failed"] = sum(1 for c in report_a_checks if not c["pass"])

    return out


# =============================================================================
# PILLAR 2: TRACK B (W2 LINEAR FORGE) 100% ZERO-SAMPLING EXACT MATRIX AUDIT
# =============================================================================

def rank_mod7(M_in):
    """Exact rank of a matrix over F_7 via Gaussian elimination."""
    M = [[int(x) % 7 for x in row] for row in M_in]
    rows = len(M)
    cols = len(M[0]) if rows > 0 else 0
    inv7 = {1: 1, 2: 4, 3: 5, 4: 2, 5: 3, 6: 6}
    rk = 0
    for c in range(cols):
        piv = None
        for r in range(rk, rows):
            if M[r][c] != 0:
                piv = r
                break
        if piv is None:
            continue
        M[rk], M[piv] = M[piv], M[rk]
        inv_v = inv7[M[rk][c]]
        M[rk] = [(x * inv_v) % 7 for x in M[rk]]
        for r in range(rows):
            if r != rk and M[r][c] != 0:
                f = M[r][c]
                M[r] = [(M[r][j] - f * M[rk][j]) % 7 for j in range(cols)]
        rk += 1
    return rk


def matroid_components_from_A(A_np: np.ndarray):
    """
    Exact Tutte/Oxley matroid connectivity components via connected components
    of the fundamental bipartite graph G_B(A).
    Returns sorted list of [d_c, k_c] (descending by d_c, then k_c) and is_indecomposable.
    """
    r, k = A_np.shape
    visited_r = [False] * r
    visited_c = [False] * k
    comps = []

    for i in range(r):
        if visited_r[i]:
            continue
        q = deque([("r", i)])
        visited_r[i] = True
        rc, kc = 0, 0
        while q:
            typ, idx = q.popleft()
            if typ == "r":
                rc += 1
                for j in range(k):
                    if not visited_c[j] and A_np[idx, j] % 7 != 0:
                        visited_c[j] = True
                        q.append(("c", j))
            else:
                kc += 1
                for i2 in range(r):
                    if not visited_r[i2] and A_np[i2, idx] % 7 != 0:
                        visited_r[i2] = True
                        q.append(("r", i2))
        comps.append([rc + kc, kc])

    for j in range(k):
        if not visited_c[j]:
            comps.append([1, 1])

    comps.sort(key=lambda x: (-x[0], -x[1]))
    return comps, (len(comps) == 1)


def exhaustive_ternary_audit(A_np: np.ndarray):
    """
    100% zero-sampling exhaustive evaluation over ALL (3^k - 1)/2 projective
    ternary vectors delta in {-1, 0, 1}^k \\ {0} (first nonzero entry = +1).
    Computes exact:
      - n_proj_checked == (3^k - 1)/2
      - w1_violations, w2_violations
      - n_bad, min_bad_wt, min_bad_delta_wt, bad_delta_wt_hist
    """
    r, k = A_np.shape
    A = (A_np % 7).astype(np.int16)

    # Exact w1 and w2 checks
    w1_viol = 0
    for j in range(k):
        col = A[:, j]
        if not np.any((col >= 2) & (col <= 5)):
            w1_viol += 1

    w2_viol = 0
    for j1 in range(k):
        for j2 in range(j1 + 1, k):
            s_plus = (A[:, j1] + A[:, j2]) % 7
            s_minus = (A[:, j1] - A[:, j2]) % 7
            if not np.any((s_plus >= 2) & (s_plus <= 5)):
                w2_viol += 1
            if not np.any((s_minus >= 2) & (s_minus <= 5)):
                w2_viol += 1

    # Exhaustive projective ternary enumeration
    # Split by position p0 of the first nonzero entry (which is +1).
    # For remaining m = k - 1 - p0 positions, iterate over all 3^m ternary vectors in {-1, 0, 1}^m.
    # For large m (e.g. m > 7), split m into m_hi + m_lo (m_lo = 7 -> 2187 vectors) and loop over m_hi.
    n_proj = 0
    n_bad = 0
    min_bad_wt = None
    min_bad_delta_wt = None
    hist = {str(w): 0 for w in range(1, k + 1)}

    def gen_ternary_table(m: int):
        """Return array of shape (3^m, m) with entries in {-1, 0, 1} (int8) and Hamming weights."""
        if m == 0:
            return np.zeros((1, 0), dtype=np.int8), np.zeros(1, dtype=np.int16)
        n = 3 ** m
        idx = np.arange(n, dtype=np.int64)
        T = np.empty((n, m), dtype=np.int8)
        for col_i in range(m - 1, -1, -1):
            rem = idx % 3
            # 0 -> 0, 1 -> 1, 2 -> -1
            T[:, col_i] = np.where(rem == 2, -1, rem).astype(np.int8)
            idx //= 3
        wts = np.sum(T != 0, axis=1).astype(np.int16)
        return T, wts

    for p0 in range(k):
        m = k - 1 - p0
        base_col = A[:, p0]  # (r,)
        if m <= 8:
            T_lo, w_lo = gen_ternary_table(m)
            A_sub = A[:, p0 + 1:]  # (r, m)
            # S[n, r] = (base_col + T_lo @ A_sub.T) % 7
            S = (base_col[None, :] + T_lo.astype(np.int16) @ A_sub.T) % 7
            # Bad iff NO coordinate in {2, 3, 4, 5}
            is_bad = ~np.any((S >= 2) & (S <= 5), axis=1)
            n_proj += len(T_lo)
            if np.any(is_bad):
                bad_idx = np.nonzero(is_bad)[0]
                n_bad += len(bad_idx)
                bad_dw = w_lo[bad_idx] + 1
                bad_sw = np.sum(S[bad_idx] != 0, axis=1)
                bad_cw = bad_dw + bad_sw
                for dw in bad_dw:
                    hist[str(int(dw))] += 1
                cur_min_dw = int(np.min(bad_dw))
                cur_min_cw = int(np.min(bad_cw))
                if min_bad_delta_wt is None or cur_min_dw < min_bad_delta_wt:
                    min_bad_delta_wt = cur_min_dw
                if min_bad_wt is None or cur_min_cw < min_bad_wt:
                    min_bad_wt = cur_min_cw
        else:
            m_lo = 8
            m_hi = m - m_lo
            T_lo, w_lo = gen_ternary_table(m_lo)
            T_hi, w_hi = gen_ternary_table(m_hi)
            A_hi = A[:, p0 + 1: p0 + 1 + m_hi]
            A_lo = A[:, p0 + 1 + m_hi:]
            S_lo = (T_lo.astype(np.int16) @ A_lo.T) % 7  # (3^8, r)
            S_hi = (base_col[None, :] + T_hi.astype(np.int16) @ A_hi.T) % 7  # (3^m_hi, r)
            for h_i in range(len(T_hi)):
                S = (S_hi[h_i][None, :] + S_lo) % 7
                is_bad = ~np.any((S >= 2) & (S <= 5), axis=1)
                n_proj += len(T_lo)
                if np.any(is_bad):
                    bad_idx = np.nonzero(is_bad)[0]
                    n_bad += len(bad_idx)
                    bad_dw = w_lo[bad_idx] + int(w_hi[h_i]) + 1
                    bad_sw = np.sum(S[bad_idx] != 0, axis=1)
                    bad_cw = bad_dw + bad_sw
                    for dw in bad_dw:
                        hist[str(int(dw))] += 1
                    cur_min_dw = int(np.min(bad_dw))
                    cur_min_cw = int(np.min(bad_cw))
                    if min_bad_delta_wt is None or cur_min_dw < min_bad_delta_wt:
                        min_bad_delta_wt = cur_min_dw
                    if min_bad_wt is None or cur_min_cw < min_bad_wt:
                        min_bad_wt = cur_min_cw

    expected_proj = (3 ** k - 1) // 2
    assert n_proj == expected_proj, f"Checked {n_proj} != {expected_proj}"
    return {
        "n_proj_checked": n_proj,
        "w1_violations": w1_viol,
        "w2_violations": w2_viol,
        "n_bad": n_bad,
        "min_bad_wt": -1 if min_bad_wt is None else min_bad_wt,
        "min_bad_delta_wt": -1 if min_bad_delta_wt is None else min_bad_delta_wt,
        "bad_delta_wt_hist": hist,
    }


def exhaustive_dual_dmin(A_np: np.ndarray):
    """
    100% zero-sampling exact dual_dmin over ALL (7^r - 1)/6 projective dual
    vectors u P = (u, u A) mod 7 (first nonzero entry of u is 1).
    """
    r, k = A_np.shape
    A = (A_np % 7).astype(np.int16)
    dmin = r + k
    n_proj = 0

    def gen_f7_table(m: int):
        if m == 0:
            return np.zeros((1, 0), dtype=np.int8), np.zeros(1, dtype=np.int16)
        n = 7 ** m
        idx = np.arange(n, dtype=np.int64)
        T = np.empty((n, m), dtype=np.int8)
        for col_i in range(m - 1, -1, -1):
            T[:, col_i] = (idx % 7).astype(np.int8)
            idx //= 7
        wts = np.sum(T != 0, axis=1).astype(np.int16)
        return T, wts

    for p0 in range(r):
        m = r - 1 - p0
        base_row = A[p0, :]  # (k,)
        if m <= 4:
            T_lo, w_lo = gen_f7_table(m)
            A_sub = A[p0 + 1:, :]  # (m, k)
            V = (base_row[None, :] + T_lo.astype(np.int16) @ A_sub) % 7
            wts = w_lo + 1 + np.sum(V != 0, axis=1)
            n_proj += len(T_lo)
            cur = int(np.min(wts))
            if cur < dmin:
                dmin = cur
        else:
            m_lo = 4  # 7^4 = 2401
            m_hi = m - m_lo
            T_lo, w_lo = gen_f7_table(m_lo)
            T_hi, w_hi = gen_f7_table(m_hi)
            A_hi = A[p0 + 1: p0 + 1 + m_hi, :]
            A_lo = A[p0 + 1 + m_hi:, :]
            V_lo = (T_lo.astype(np.int16) @ A_lo) % 7  # (2401, k)
            V_hi = (base_row[None, :] + T_hi.astype(np.int16) @ A_hi) % 7  # (7^m_hi, k)
            for h_i in range(len(T_hi)):
                V = (V_hi[h_i][None, :] + V_lo) % 7
                wts = w_lo + int(w_hi[h_i]) + 1 + np.sum(V != 0, axis=1)
                n_proj += len(T_lo)
                cur = int(np.min(wts))
                if cur < dmin:
                    dmin = cur

    expected_proj = (7 ** r - 1) // 6
    assert n_proj == expected_proj, f"Dual checked {n_proj} != {expected_proj}"
    return dmin, n_proj


def audit_track_b():
    print("\n=== AUDIT PILLAR 2: TRACK B (W2 LINEAR FORGE) ===")
    matrix_files = [
        "cal_w2_5_3.json",
        "cal_w2_10_6.json",
        "cal_w2_12_7.json",
        "cal_w2_15_9.json",
        "best_w2_13_8.json",
        "best_w2_18_11.json",
        "best_w2_23_14.json",
    ]
    with open(os.path.join(TRACK_B_DIR, "w2_forge_out.json")) as f:
        forge_summary = json.load(f)

    out = {
        "matrices": {},
        "summary_consistency": {},
        "report_b_discrepancies": [],
    }

    theta_c7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))

    for fname in matrix_files:
        t0 = time.time()
        fpath = os.path.join(TRACK_B_DIR, fname)
        with open(fpath) as f:
            data = json.load(f)
        d, k, r = data["d"], data["k"], data["r"]
        A = np.array(data["A"], dtype=np.int64)
        assert A.shape == (r, k) and r + k == d

        # 1. Exact F_7 ranks of P = [I_r | A] and G = [-A^T | I_k] and P @ G^T == 0 (mod 7)
        P = np.hstack([np.eye(r, dtype=np.int64), A % 7]) % 7
        G = np.hstack([(-A.T) % 7, np.eye(k, dtype=np.int64)]) % 7
        rk_P = rank_mod7(P.tolist())
        rk_G = rank_mod7(G.tolist())
        pgt_zero = bool(np.all((P @ G.T) % 7 == 0))

        # 2 & 3. Exact W1, W2, and 100% exhaustive ternary audit
        tern = exhaustive_ternary_audit(A)

        # 4. Exact dual_dmin
        dmin, n_dual_proj = exhaustive_dual_dmin(A)

        # 5. Exact matroid connectivity
        comps, indecomp = matroid_components_from_A(A)

        # Compare against individual JSON
        mismatches = []
        if rk_P != r:
            mismatches.append(f"rank(P)={rk_P} != {r}")
        if rk_G != k:
            mismatches.append(f"rank(G)={rk_G} != {k}")
        if not pgt_zero:
            mismatches.append("P @ G^T != 0 mod 7")
        for key in ["w1_violations", "w2_violations", "n_bad", "min_bad_wt", "min_bad_delta_wt", "bad_delta_wt_hist"]:
            if tern[key] != data[key]:
                mismatches.append(f"{key}: recomputed={tern[key]} != json={data[key]}")
        if dmin != data["dual_dmin"]:
            mismatches.append(f"dual_dmin: recomputed={dmin} != json={data['dual_dmin']}")
        if comps != data["matroid_components"]:
            mismatches.append(f"matroid_components: recomputed={comps} != json={data['matroid_components']}")
        if indecomp != data["is_indecomposable"]:
            mismatches.append(f"is_indecomposable: recomputed={indecomp} != json={data['is_indecomposable']}")

        # Check base and E_Lov
        base_recomp = 7.0 ** (k / d)
        e_lov_recomp = (theta_c7 ** d) / (7.0 ** k)
        if abs(base_recomp - data["base"]) > 1e-5:
            mismatches.append(f"base: {base_recomp:.6f} != {data['base']}")
        if abs(e_lov_recomp - data["E_Lov"]) > 1e-5:
            mismatches.append(f"E_Lov: {e_lov_recomp:.6f} != {data['E_Lov']}")

        rec = {
            "d": d,
            "k": k,
            "r": r,
            "rank_P": rk_P,
            "rank_G": rk_G,
            "PGt_zero_mod7": pgt_zero,
            "n_proj_checked": tern["n_proj_checked"],
            "w1_violations": tern["w1_violations"],
            "w2_violations": tern["w2_violations"],
            "n_bad": tern["n_bad"],
            "min_bad_wt": tern["min_bad_wt"],
            "min_bad_delta_wt": tern["min_bad_delta_wt"],
            "bad_delta_wt_hist": tern["bad_delta_wt_hist"],
            "dual_dmin": dmin,
            "n_dual_proj_checked": n_dual_proj,
            "matroid_components": comps,
            "is_indecomposable": indecomp,
            "base": base_recomp,
            "E_Lov": e_lov_recomp,
            "mismatches": mismatches,
            "pass": len(mismatches) == 0,
            "elapsed_s": round(time.time() - t0, 3),
        }
        out["matrices"][fname] = rec
        print(
            f"  {fname} [{d},{k}]_7: rkP={rk_P}, rkG={rk_G}, PGt=0:{pgt_zero}, "
            f"w1={tern['w1_violations']}, w2={tern['w2_violations']}, "
            f"n_bad={tern['n_bad']}/{tern['n_proj_checked']}, dual_dmin={dmin} ({n_dual_proj} proj), "
            f"comps={comps}, pass={rec['pass']} [{rec['elapsed_s']:.2f}s]"
        )

    # Cross-check w2_forge_out.json against individual matrix JSONs
    summary_map = [
        ("cal_w2_5_3.json", forge_summary["calibrations"]["5_3"]),
        ("cal_w2_10_6.json", forge_summary["calibrations"]["10_6"]),
        ("cal_w2_12_7.json", forge_summary["calibrations"]["12_7"]),
        ("cal_w2_15_9.json", forge_summary["calibrations"]["15_9"]),
        ("best_w2_13_8.json", forge_summary["sanity_13_8"]),
        ("best_w2_18_11.json", forge_summary["frontier_18_11"]),
        ("best_w2_23_14.json", forge_summary["frontier_23_14"]),
    ]
    summary_mismatches = []
    for fname, s_entry in summary_map:
        with open(os.path.join(TRACK_B_DIR, fname)) as f:
            ind = json.load(f)
        for key in ["n_bad", "w1_violations", "w2_violations", "dual_dmin", "matroid_components", "is_indecomposable", "total_evals", "move_stats"]:
            if key in s_entry and s_entry[key] != ind[key]:
                summary_mismatches.append(f"{fname}.{key}: summary={s_entry[key]} != ind={ind[key]}")
        if "bad_delta_wt_hist" in s_entry and s_entry["bad_delta_wt_hist"] != ind["bad_delta_wt_hist"]:
            summary_mismatches.append(f"{fname}.bad_delta_wt_hist mismatch")
        if "n_proj_checked" in s_entry and s_entry["n_proj_checked"] != ind["n_proj_deltas"]:
            summary_mismatches.append(f"{fname}.n_proj_checked mismatch")
    out["summary_consistency"] = {
        "mismatches": summary_mismatches,
        "pass": len(summary_mismatches) == 0,
    }

    # Exhaustive check of EVERY numerical table/claim in REPORT_W2_FORGE.md vs w2_forge_out.json
    report_b_checks = []
    def check_b(label, reported, actual, tol=0):
        if isinstance(reported, (int, float)) and isinstance(actual, (int, float)):
            err = abs(reported - actual)
            ok = err <= tol
        else:
            err = 0 if reported == actual else 1
            ok = (reported == actual)
        report_b_checks.append({"label": label, "reported": reported, "actual": actual, "pass": ok})
        if not ok:
            out["report_b_discrepancies"].append({
                "location": f"REPORT_W2_FORGE.md ({label})",
                "claimed_in_report": reported,
                "actual_in_json": actual,
                "severity": "PROSE_TYPO_NON_FATAL",
            })

    # Calibration table
    cal_rows = [
        ("5_3", 0, 0, 0, 13, 0.000612, 0, 0.000, 4, True, [[5, 3]]),
        ("10_6", 0, 0, 0, 364, 0.000423, 2043, 4.835, 4, True, [[10, 6]]),
        ("12_7", 0, 0, 0, 1093, 0.000733, 16258, 22.180, 5, True, [[12, 7]]),
        ("15_9", 0, 0, 0, 9841, 0.003418, 61374, 17.955, 4, True, [[15, 9]]),
    ]
    for ck, nbad, w1, w2, nproj, elap, teval, spd_m, dmin, indec, comps in cal_rows:
        e = forge_summary["calibrations"][ck]
        check_b(f"cal.{ck}.n_bad", nbad, e["n_bad"])
        check_b(f"cal.{ck}.w1", w1, e["w1_violations"])
        check_b(f"cal.{ck}.w2", w2, e["w2_violations"])
        check_b(f"cal.{ck}.n_proj", nproj, e["n_proj_checked"])
        check_b(f"cal.{ck}.elapsed", elap, e["elapsed_sec"], 1e-6)
        check_b(f"cal.{ck}.total_evals", teval, e["total_evals"])
        check_b(f"cal.{ck}.speed_M", spd_m, e["evals_per_sec"] / 1e6, 1e-3)
        check_b(f"cal.{ck}.dual_dmin", dmin, e["dual_dmin"])
        check_b(f"cal.{ck}.indecomp", indec, e["is_indecomposable"])
        check_b(f"cal.{ck}.comps", comps, e["matroid_components"])

    # Sanity & Frontier table
    strike_rows = [
        ("sanity_13_8", 3.311771, 1.023393, 1, 0, 0, 3, 3, 4, False, [[8, 5], [5, 3]], 0, [1, 1, 1, 1], 60.003, 2976729057, 49.61e6, 3280,
         {"single_evals": 531187385, "double_evals": 326630279, "walksat_evals": 2118911393, "resample_cols": 1466}),
        ("frontier_18_11", 3.284345, 1.199257, 1, 0, 0, 3, 3, 4, False, [[8, 5], [5, 3], [5, 3]], 0, [1, 1, 1, 1], 300.029, 965626706, 3.22e6, 88573,
         {"single_evals": 182768793, "double_evals": 89487186, "walksat_evals": 693370727, "resample_cols": 1178}),
        ("frontier_23_14", 3.268944, 1.405343, 7, 0, 0, 3, 3, 4, True, [[23, 14]], 1, [34, 7, 29, 27], 240.045, 7556106, 31.48e3, 2391484,
         {"single_evals": 3702348, "double_evals": 3677742, "walksat_evals": 176016, "resample_cols": 972}),
    ]
    for sk, base, elov, nbad, w1, w2, mbw, mbdw, dmin, indec, comps, bfam, fbb, elap, teval, spd, nproj, mstats in strike_rows:
        e = forge_summary[sk]
        check_b(f"{sk}.base", base, e["base"], 1e-6)
        check_b(f"{sk}.E_Lov", elov, e["E_Lov"], 1e-6)
        check_b(f"{sk}.n_bad", nbad, e["n_bad"])
        check_b(f"{sk}.w1", w1, e["w1_violations"])
        check_b(f"{sk}.w2", w2, e["w2_violations"])
        check_b(f"{sk}.min_bad_wt", mbw, e["min_bad_wt"])
        check_b(f"{sk}.min_bad_delta_wt", mbdw, e["min_bad_delta_wt"])
        check_b(f"{sk}.dual_dmin", dmin, e["dual_dmin"])
        check_b(f"{sk}.indecomp", indec, e["is_indecomposable"])
        check_b(f"{sk}.comps", comps, e["matroid_components"])
        check_b(f"{sk}.best_fam", bfam, e["best_family"])
        check_b(f"{sk}.family_best_bad", fbb, e["family_best_bad"])
        check_b(f"{sk}.elapsed", elap, e["elapsed_sec"], 1e-3)
        check_b(f"{sk}.total_evals", teval, e["total_evals"])
        check_b(f"{sk}.speed", spd, e["evals_per_sec"], 1e-2 * spd)
        check_b(f"{sk}.n_proj", nproj, e["n_proj_checked"])
        check_b(f"{sk}.move_stats", mstats, e["move_stats"])

    # Edge-free percentage at [23, 14]_7: 99.999707%
    ef_pct = 100.0 * (1.0 - 7.0 / 2391484.0)
    check_b("frontier_23_14.edge_free_pct", 99.999707, ef_pct, 1e-6)

    out["report_b_checks_total"] = len(report_b_checks)
    out["report_b_checks_passed"] = sum(1 for c in report_b_checks if c["pass"])
    out["report_b_checks_failed"] = sum(1 for c in report_b_checks if not c["pass"])
    return out


# =============================================================================
# PILLAR 3: WORKSPACE & READ-ONLY HYGIENE AUDIT
# =============================================================================

def audit_hygiene():
    print("\n=== AUDIT PILLAR 3: WORKSPACE & READ-ONLY HYGIENE ===")
    pycache_dirs = []
    bad_files = []
    bad_exts = {".pyc", ".pyo", ".bin", ".o", ".so", ".a", ".out"}

    for root, dirs, files in os.walk(BASE_DIR):
        for dname in dirs:
            if dname == "__pycache__":
                pycache_dirs.append(os.path.join(root, dname))
        for fname in files:
            fpath = os.path.join(root, fname)
            _, ext = os.path.splitext(fname)
            if ext in bad_exts:
                bad_files.append(fpath)
            elif ext != ".py" and os.access(fpath, os.X_OK):
                bad_files.append(f"EXECUTABLE_NON_PY:{fpath}")

    scratch_leftovers = []
    if os.path.isdir(SCRATCH_DIR):
        for entry in os.listdir(SCRATCH_DIR):
            scratch_leftovers.append(os.path.join(SCRATCH_DIR, entry))

    git_res = subprocess.run(
        ["git", "-C", SHANNON_REPO, "status", "--short", "--untracked-files=no"],
        capture_output=True,
        text=True,
        check=True,
    )
    modified_tracked = [ln for ln in git_res.stdout.splitlines() if ln.strip()]

    hygiene_pass = (
        len(pycache_dirs) == 0
        and len(bad_files) == 0
        and len(scratch_leftovers) == 0
        and len(modified_tracked) == 0
    )
    print(
        f"  pycache={len(pycache_dirs)}, bad_files={len(bad_files)}, "
        f"scratch_leftovers={len(scratch_leftovers)}, modified_tracked={len(modified_tracked)}, "
        f"pass={hygiene_pass}"
    )
    return {
        "pycache_dirs": pycache_dirs,
        "bad_files": bad_files,
        "scratch_leftovers": scratch_leftovers,
        "modified_tracked": modified_tracked,
        "pass": hygiene_pass,
    }


def main():
    t_start = time.time()
    p1 = audit_track_a()
    p2 = audit_track_b()
    p3 = audit_hygiene()

    all_p1_recomp_pass = all(
        v["orb_match"]
        and v["adm_match"]
        and v.get("involution_pass", True)
        and v.get("M_unc_match", True)
        and v.get("M_cpl_match", True)
        for v in p1["recomputed_genus2"].values()
    )
    p1_math_pass = all_p1_recomp_pass and p1["probeA1_json_audit"]["pass"] and p1["probeA2_analytic_audit"]["pass"]
    p2_math_pass = all(v["pass"] for v in p2["matrices"].values()) and p2["summary_consistency"]["pass"]
    p3_pass = p3["pass"]

    summary = {
        "pillar1_track_a": p1,
        "pillar2_track_b": p2,
        "pillar3_hygiene": p3,
        "verdict": {
            "pillar1_math_pass": p1_math_pass,
            "pillar1_report_prose_discrepancies": len(p1["report_a_discrepancies"]),
            "pillar2_math_pass": p2_math_pass,
            "pillar2_report_prose_discrepancies": len(p2["report_b_discrepancies"]),
            "pillar3_hygiene_pass": p3_pass,
            "overall_math_and_hygiene_pass": p1_math_pass and p2_math_pass and p3_pass,
            "elapsed_total_s": round(time.time() - t_start, 3),
        },
    }

    out_path = os.path.join(AUDIT_DIR, "audit_v2_out.json")
    with open(out_path, "w") as f:
        json.dump(summary, f, indent=2)
    print(f"\nWrote {out_path} in {summary['verdict']['elapsed_total_s']}s")
    print("VERDICT:", json.dumps(summary["verdict"], indent=2))


if __name__ == "__main__":
    main()
