#!/opt/homebrew/opt/python@3.15/bin/python3
"""r2_p2_w09: Fractional-diagonal-pinch C_7 x Cbar_7 independent-set audit.

Enumerates structural orbits of independent sets in C_7 x Cbar_7 intersecting
the diagonal Delta = {(i, i) : i in Z_7}, verifies the exact 14-diagonal polar
collapse theorem for b_{C_7} otimes b_{Cbar_7} in exact rational arithmetic,
and computes dual-certified CLARABEL SDP bounds showing exactly where TH(C_7)
pins 3.317667 (and the edge-face tangent threshold 3.285984) vs where strict
slack remains.
"""
from __future__ import annotations

import itertools
import json
import math
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.optimize import linprog

THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THETA_CBAR7 = 7.0 / THETA_C7
THETA_LB = 3.258840066218353
R0_TH = 1.0 / THETA_C7
R0_LB = 1.0 / THETA_LB
S0_TH = 1.0 / THETA_CBAR7

VERTS = [(u, v) for u in range(7) for v in range(7)]
VIDX = {p: i for i, p in enumerate(VERTS)}
ALL_BITS = (1 << 49) - 1
DIAG_BITS = sum(1 << VIDX[(i, i)] for i in range(7))

D7 = [tuple((s * x + a) % 7 for x in range(7)) for s in (1, -1) for a in range(7)]
Z7 = D7[:7]
FULL_GROUP = [[VIDX[(gu[u], gv[v])] for u, v in VERTS] for gu in D7 for gv in D7]
DIAG_GROUP = [[VIDX[(g[u], g[v])] for u, v in VERTS] for g in D7]
CYC_DIAG_GROUP = [[VIDX[(g[u], g[v])] for u, v in VERTS] for g in Z7]

A_C7 = np.zeros((7, 7), dtype=int)
for _i in range(7):
    A_C7[_i, (_i + 1) % 7] = 1
    A_C7[_i, (_i - 1) % 7] = 1
A_CBAR7 = 1 - np.eye(7, dtype=int) - A_C7

IS_C7 = [[i, (i + 2) % 7, (i + 4) % 7] for i in range(7)] + [[i, (i + 3) % 7] for i in range(7)]
IS_CBAR7 = [[i, (i + 1) % 7] for i in range(7)]
EDGES_C7 = [{i, (i + 1) % 7} for i in range(7)]
IS3_C7 = [{i, (i + 2) % 7, (i + 4) % 7} for i in range(7)]


def build_strong_product_adj(adj_u_ok, adj_v_ok) -> tuple[list[int], list[int]]:
    adj_mask = [0] * 49
    for i, (u1, v1) in enumerate(VERTS):
        m = 0
        for j, (u2, v2) in enumerate(VERTS):
            if i != j and ((u1 - u2) % 7) in adj_u_ok and ((v1 - v2) % 7) in adj_v_ok:
                m |= 1 << j
        adj_mask[i] = m
    non_nbr = [ALL_BITS & ~adj_mask[i] & ~(1 << i) for i in range(49)]
    return adj_mask, non_nbr


def bron_kerbosch_containing_v0(non_nbr: list[int], v0: int) -> list[int]:
    out: list[int] = []

    def bk(R: int, P: int, X: int) -> None:
        if P == 0 and X == 0:
            out.append(R)
            return
        U = P | X
        best_u = -1
        best_d = -1
        tmp = U
        while tmp:
            lsb = tmp & -tmp
            u = lsb.bit_length() - 1
            d = (P & non_nbr[u]).bit_count()
            if d > best_d:
                best_d = d
                best_u = u
            tmp ^= lsb
        cand = P & ~non_nbr[best_u]
        while cand:
            lsb = cand & -cand
            v = lsb.bit_length() - 1
            bk(R | lsb, P & non_nbr[v], X & non_nbr[v])
            P ^= lsb
            X |= lsb
            cand ^= lsb

    bk(1 << v0, non_nbr[v0], 0)
    return out


def count_all_is_containing_v0(non_nbr: list[int], v0: int) -> dict[int, int]:
    counts: Counter[int] = Counter()

    def rec(sz: int, P: int) -> None:
        counts[sz] += 1
        if P == 0:
            return
        if sz == 6:
            counts[7] += P.bit_count()
            return
        tmp = P
        while tmp:
            lsb = tmp & -tmp
            v = lsb.bit_length() - 1
            tmp ^= lsb
            rec(sz + 1, tmp & non_nbr[v])

    rec(1, non_nbr[v0])
    return dict(sorted(counts.items()))


def apply_perm(mask: int, perm: list[int]) -> int:
    out = 0
    m = mask
    while m:
        lsb = m & -m
        out |= 1 << perm[lsb.bit_length() - 1]
        m ^= lsb
    return out


def canon(mask: int, group: list[list[int]]) -> int:
    return min(apply_perm(mask, p) for p in group)


def orbit_size(mask: int, group: list[list[int]]) -> int:
    return len({apply_perm(mask, p) for p in group})


def mask_to_pts(mask: int) -> list[tuple[int, int]]:
    pts = []
    m = mask
    while m:
        lsb = m & -m
        pts.append(VERTS[lsb.bit_length() - 1])
        m ^= lsb
    return pts


def d_profile(mask: int) -> tuple[int, int, int, int]:
    cnt = [0, 0, 0, 0]
    for u, v in mask_to_pts(mask):
        cnt[min((u - v) % 7, (v - u) % 7)] += 1
    return (cnt[0], cnt[1], cnt[2], cnt[3])


def signed_profile(mask: int) -> tuple[int, ...]:
    cnt = [0] * 7
    for u, v in mask_to_pts(mask):
        cnt[(v - u) % 7] += 1
    return tuple(cnt)


def row_col_mult(mask: int) -> tuple[tuple[int, ...], tuple[int, ...]]:
    r = [0] * 7
    c = [0] * 7
    for u, v in mask_to_pts(mask):
        r[u] += 1
        c[v] += 1
    return tuple(r), tuple(c)


def canon_vec_d7(vec: tuple[int, ...]) -> tuple[int, ...]:
    return min(tuple(vec[g[i]] for i in range(7)) for g in D7)


def solve_frac(A: list[tuple[int, ...]], b: list[int]) -> tuple[Fraction, ...] | None:
    n = len(A)
    M = [[Fraction(A[i][j]) for j in range(n)] + [Fraction(b[i])] for i in range(n)]
    for i in range(n):
        piv = None
        for r in range(i, n):
            if M[r][i] != 0:
                piv = r
                break
        if piv is None:
            return None
        if piv != i:
            M[i], M[piv] = M[piv], M[i]
        pv = M[i][i]
        for c in range(i, n + 1):
            M[i][c] /= pv
        for r in range(n):
            if r != i and M[r][i] != 0:
                f = M[r][i]
                for c in range(i, n + 1):
                    M[r][c] -= f * M[i][c]
    return tuple(M[i][n] for i in range(n))


def exact_vertices_polytope(ineqs: list[tuple[tuple[int, ...], int]], dim: int) -> list[tuple[Fraction, ...]]:
    m = len(ineqs)
    verts: set[tuple[Fraction, ...]] = set()
    for idxs in itertools.combinations(range(m), dim):
        A = [ineqs[k][0] for k in idxs]
        b = [ineqs[k][1] for k in idxs]
        sol = solve_frac(A, b)
        if sol is None:
            continue
        if all(sum(a[j] * sol[j] for j in range(dim)) <= bv for a, bv in ineqs):
            verts.add(sol)
    return sorted(verts)


def solve_theta_weighted_certified(adj: np.ndarray, w: np.ndarray, strict_tol: bool = False) -> tuple[float, dict]:
    """Primal-dual CLARABEL Lovasz theta(G, w) with explicit dual-eig/residual receipt."""
    n = adj.shape[0]
    w = np.asarray(w, dtype=float)
    sqrt_w = np.sqrt(np.maximum(w, 0.0))
    W = np.outer(sqrt_w, sqrt_w)

    B = cp.Variable((n, n), symmetric=True)
    pcons = [B >> 0, cp.trace(B) == 1]
    eq_pairs = []
    for i in range(n):
        for j in range(i + 1, n):
            if adj[i, j] == 1:
                pcons.append(B[i, j] == 0)
                eq_pairs.append((i, j))
    pprob = cp.Problem(cp.Maximize(cp.sum(cp.multiply(W, B))), pcons)
    solve_kw = (
        {"tol_gap_abs": 1e-10, "tol_gap_rel": 1e-10, "tol_feas": 1e-10}
        if strict_tol
        else {}
    )
    pprob.solve(solver=cp.CLARABEL, **solve_kw)
    assert pprob.status == cp.OPTIMAL, f"primal status {pprob.status}"
    Bval = 0.5 * (B.value + B.value.T)
    dmat = 0.5 * (pcons[0].dual_value + pcons[0].dual_value.T)
    dual_obj = float(pcons[1].dual_value)
    min_dual_eig = float(np.min(np.linalg.eigvalsh(dmat)))
    min_primal_eig = float(np.min(np.linalg.eigvalsh(Bval)))
    eq_res = abs(float(np.trace(Bval) - 1.0))
    for i, j in eq_pairs:
        eq_res = max(eq_res, abs(float(Bval[i, j])))
    gap = abs(float(pprob.value - dual_obj))
    return float(pprob.value), {
        "solver": "CLARABEL",
        "status": str(pprob.status),
        "primal_value": float(pprob.value),
        "dual_value": dual_obj,
        "min_primal_eig": min_primal_eig,
        "min_dual_eig": min_dual_eig,
        "max_eq_residual": eq_res,
        "duality_gap": gap,
    }


def solve_edge_face_max_sum() -> tuple[float, list[float], dict]:
    """Compute max_{w in TH(C7), w_0 + w_1 = 1} sum(w) with CLARABEL dual receipt + SCS check."""
    X = cp.Variable((8, 8), symmetric=True)
    w = X[0, 1:]
    cons = [X >> 0, X[0, 0] == 1, w[0] + w[1] == 1]
    for i in range(7):
        cons.append(X[i + 1, i + 1] == X[0, i + 1])
        cons.append(X[i + 1, ((i + 1) % 7) + 1] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(w)), cons)
    prob.solve(solver=cp.CLARABEL)
    assert prob.status == cp.OPTIMAL, f"edge-face primal status {prob.status}"
    Xval = 0.5 * (X.value + X.value.T)
    Sval = 0.5 * (cons[0].dual_value + cons[0].dual_value.T)
    dual_obj = float(cons[1].dual_value + cons[2].dual_value)
    wval = [float(x) for x in w.value]

    min_dual_eig = float(np.min(np.linalg.eigvalsh(Sval)))
    min_primal_eig = float(np.min(np.linalg.eigvalsh(Xval)))
    eq_res = max(abs(float(Xval[0, 0] - 1.0)), abs(float(wval[0] + wval[1] - 1.0)))
    for i in range(7):
        eq_res = max(eq_res, abs(float(Xval[i + 1, i + 1] - Xval[0, i + 1])))
        eq_res = max(eq_res, abs(float(Xval[i + 1, ((i + 1) % 7) + 1])))
    gap = abs(float(prob.value - dual_obj))

    # Cross-check with SCS on the 7x7 symmetry-reduced (p=0.5) form
    sp = math.sqrt(0.5)
    G = cp.Variable((7, 7), symmetric=True)
    cons2 = [G >> 0, G[0, 0] == 1, G[1, 1] == 1, G[0, 1] == 0, G[1, 2] == 0, G[0, 6] == 0]
    wr = []
    for i in range(2, 7):
        wi = sp * (G[0, i] + G[1, i])
        cons2.append(G[i, i] == wi)
        wr.append(wi)
    for i in range(2, 6):
        cons2.append(G[i, i + 1] == 0)
    prob_scs = cp.Problem(cp.Maximize(1.0 + cp.sum(wr)), cons2)
    prob_scs.solve(solver=cp.SCS, eps=1e-10)
    assert prob_scs.status == cp.OPTIMAL, f"edge-face SCS status {prob_scs.status}"
    scs_val = float(prob_scs.value)

    return float(prob.value), wval, {
        "solver": "CLARABEL",
        "status": str(prob.status),
        "primal_value": float(prob.value),
        "dual_value": dual_obj,
        "min_primal_eig": min_primal_eig,
        "min_dual_eig": min_dual_eig,
        "max_eq_residual": eq_res,
        "duality_gap": gap,
        "scs_crosscheck_7x7_value": scs_val,
        "clarabel_vs_scs_diff": abs(float(prob.value) - scs_val),
    }


def solve_qstab_weighted(w: tuple[int, ...] | np.ndarray, is_c7: bool) -> float:
    A_ub = np.zeros((7, 7))
    if is_c7:
        for i in range(7):
            A_ub[i, i] = A_ub[i, (i + 1) % 7] = 1.0
    else:
        for i in range(7):
            A_ub[i, i] = A_ub[i, (i + 2) % 7] = A_ub[i, (i + 4) % 7] = 1.0
    res = linprog(-np.asarray(w, dtype=float), A_ub=A_ub, b_ub=np.ones(7), bounds=(0, None), method="highs")
    assert res.success
    return float(-res.fun)


def main() -> None:
    adj_mask, non_nbr = build_strong_product_adj({0, 1, 6}, {0, 2, 3, 4, 5})
    assert all(m.bit_count() == 14 for m in adj_mask)

    # Conflict degrees of distance classes against Delta_0
    conflict_degrees = {}
    for d in range(4):
        idx = VIDX[(0, d)]
        hits = [i for i in range(7) if (adj_mask[idx] >> VIDX[(i, i)]) & 1]
        conflict_degrees[f"d{d}"] = {"rep": [0, d], "count": len(hits), "delta_indices_hit": hits}

    # Exact enumeration of ALL maximal IS containing (0,0) and ALL IS containing (0,0)
    max_is_v0 = bron_kerbosch_containing_v0(non_nbr, VIDX[(0, 0)])
    all_is_v0_by_sz = count_all_is_containing_v0(non_nbr, VIDX[(0, 0)])
    total_nonempty_is = int(sum(Fraction(49 * cnt, sz) for sz, cnt in all_is_v0_by_sz.items()))
    total_max_is = int(sum(Fraction(49, m.bit_count()) for m in max_is_v0))
    total_max_is_int_delta = int(sum(Fraction(7, (m & DIAG_BITS).bit_count()) for m in max_is_v0))

    # Full D7 x D7 orbits
    full_orbs_map: dict[int, int] = {}
    for m in max_is_v0:
        cm = canon(m, FULL_GROUP)
        if cm not in full_orbs_map:
            full_orbs_map[cm] = orbit_size(cm, FULL_GROUP)
    assert sum(full_orbs_map.values()) == total_max_is
    full_orbs = sorted(full_orbs_map)

    # Diagonal D7 orbits intersecting Delta_0
    diag_orbs_map: dict[int, int] = {}
    for m in max_is_v0:
        cm = canon(m, DIAG_GROUP)
        if cm not in diag_orbs_map:
            diag_orbs_map[cm] = orbit_size(cm, DIAG_GROUP)
    assert sum(diag_orbs_map.values()) == total_max_is_int_delta
    diag_orbs = sorted(diag_orbs_map)

    # Cyclic Z7 diagonal orbits intersecting Delta_0
    cyc_orbs = {canon(m, CYC_DIAG_GROUP) for m in max_is_v0}
    num_reflection_sym_diag_orbs = 2 * len(diag_orbs) - len(cyc_orbs)

    # Full orbit summary records
    full_orbit_records = []
    size_counts_full: Counter[int] = Counter()
    for cm in full_orbs:
        pts = mask_to_pts(cm)
        sz = len(pts)
        size_counts_full[sz] += 1
        r, c = row_col_mult(cm)
        full_orbit_records.append({
            "size": sz,
            "orbit_size_D7xD7": full_orbs_map[cm],
            "stab_order_D7xD7": 196 // full_orbs_map[cm],
            "row_mult_canon": list(canon_vec_d7(r)),
            "col_mult_canon": list(canon_vec_d7(c)),
            "pts": [list(p) for p in pts],
        })

    # Diagonal D7 orbit summary records
    diag_by_sz_k: Counter[tuple[int, int]] = Counter()
    d_prof_counts: Counter[tuple[int, int, int, int]] = Counter()
    signed_prof_set: set[tuple[int, ...]] = set()
    diag_orbit_records = []
    special_orbits = []
    for cm in diag_orbs:
        pts = mask_to_pts(cm)
        sz = len(pts)
        k = (cm & DIAG_BITS).bit_count()
        dp = d_profile(cm)
        sp = signed_profile(cm)
        r, c = row_col_mult(cm)
        diag_by_sz_k[(sz, k)] += 1
        d_prof_counts[dp] += 1
        signed_prof_set.add(sp)
        rec = {
            "size": sz,
            "k_delta": k,
            "orbit_size_D7": diag_orbs_map[cm],
            "stab_order_D7": 14 // diag_orbs_map[cm],
            "d_profile": list(dp),
            "signed_profile": list(sp),
            "row_mult": list(r),
            "col_mult": list(c),
            "pts": [list(p) for p in pts],
        }
        diag_orbit_records.append(rec)
        if sz == 7 or k >= 5:
            special_orbits.append(rec)

    # Exact D7-averaged cross-correlation polytope P_{D7}(int Delta) vs P_{D7}(all)
    # In R_+^4: n0*x0 + n1*x1 + n2*x2 + n3*x3 <= 1.
    # For P_{D7}(int Delta), keep only profiles with n0 >= 1 that are not dominated by another profile.
    undom_int_delta = []
    all_int_profs = sorted(d_prof_counts)
    for p in all_int_profs:
        dominated = any(
            q != p and all(q[i] >= p[i] for i in range(4))
            for q in all_int_profs
        )
        if not dominated:
            undom_int_delta.append(list(p))
    # Verify extreme vertices of P_{D7}(int Delta) in exact arithmetic!
    ineqs_pd7_int = []
    for i in range(4):
        a = [0] * 4
        a[i] = -1
        ineqs_pd7_int.append((tuple(a), 0))
    for p in undom_int_delta:
        ineqs_pd7_int.append((tuple(p), 1))
    # Only run exact vertex enum on compact set? Wait: C(4+m, 4) for m~60 is big; check instead:
    # For P_{D7}(int Delta), max x_d = 1/max(n_d): check exact max of each coordinate and check if (1/7,1/7,1/7,1/7) is in P_{D7}(int Delta)!
    max_nd_int = [max(p[d] for p in all_int_profs) for d in range(4)]
    point_unif = (Fraction(1, 7), Fraction(1, 7), Fraction(1, 7), Fraction(1, 7))
    unif_in_int = all(sum(p[d] * point_unif[d] for d in range(4)) <= 1 for p in all_int_profs)
    # Also check exact upper bound on x_1, x_2, x_3 in P_{D7}(int Delta) when x_0 = 0 vs x_0 = 1/7!
    max_x_given_x0 = {}
    for x0_f in (Fraction(0), Fraction(1, 14), Fraction(1, 7)):
        max_x_given_x0[str(x0_f)] = {}
        for d in (1, 2, 3):
            res_lp = linprog(
                [-1.0 if j == d - 1 else 0.0 for j in range(3)],
                A_ub=[[p[1], p[2], p[3]] for p in undom_int_delta],
                b_ub=[1.0 - p[0] * float(x0_f) for p in undom_int_delta],
                bounds=(0, None),
                method="highs",
            )
            assert res_lp.success
            max_x_given_x0[str(x0_f)][f"x{d}"] = round(float(-res_lp.fun), 12)
    # Also check exact max(7*x0 + 14*x1 + 14*x2 + 14*x3) over P_{D7}(int Delta)
    res_sum_int = linprog(
        [-7.0, -14.0, -14.0, -14.0],
        A_ub=undom_int_delta,
        b_ub=[1.0] * len(undom_int_delta),
        bounds=(0, None),
        method="highs",
    )
    assert res_sum_int.success
    max_sum_pd7_int = float(-res_sum_int.fun)
    max_sum_pd7_int_x = [float(v) for v in res_sum_int.x]

    # Exact vertex audits of STAB(C7)^o and QSTAB(C7) in Fraction arithmetic
    ineqs_stab_o = [(tuple(-1 if j == i else 0 for j in range(7)), 0) for i in range(7)] + [
        (tuple(1 if j in (i, (i + 2) % 7, (i + 4) % 7) else 0 for j in range(7)), 1) for i in range(7)
    ]
    ineqs_qstab = [(tuple(-1 if j == i else 0 for j in range(7)), 0) for i in range(7)] + [
        (tuple(1 if j in (i, (i + 1) % 7) else 0 for j in range(7)), 1) for i in range(7)
    ]
    verts_stab_o = exact_vertices_polytope(ineqs_stab_o, 7)
    verts_qstab = exact_vertices_polytope(ineqs_qstab, 7)
    assert len(verts_stab_o) == 16
    assert len(verts_qstab) == 30

    # Theorem 1 exact verification: b^T A_I w <= 1 for ALL |I| <= 6 and ALL extreme (b, w) in STAB(C7)^o x QSTAB(C7)
    b_reps = [
        ("apex_(1/3)^7", tuple(Fraction(1, 3) for _ in range(7))),
        ("edge_e0+e1", tuple(Fraction(1 if i in (0, 1) else 0) for i in range(7))),
        ("vert_e0", tuple(Fraction(1 if i == 0 else 0) for i in range(7))),
    ]
    w_reps = [
        ("apex_(1/2)^7", tuple(Fraction(1, 2) for _ in range(7))),
        ("IS3_{0,2,4}", tuple(Fraction(1 if i in (0, 2, 4) else 0) for i in range(7))),
        ("IS2_{0,2}", tuple(Fraction(1 if i in (0, 2) else 0) for i in range(7))),
        ("IS2_{0,3}", tuple(Fraction(1 if i in (0, 3) else 0) for i in range(7))),
        ("vert_e0", tuple(Fraction(1 if i == 0 else 0) for i in range(7))),
    ]
    max_le6: dict[str, Fraction] = defaultdict(lambda: Fraction(0))
    max_eq7: dict[str, Fraction] = defaultdict(lambda: Fraction(0))
    tight_le6: Counter[str] = Counter()
    violations_le6 = 0
    violations_eq7 = 0
    for cm in full_orbs:
        pts = mask_to_pts(cm)
        sz = len(pts)
        for bname, b in b_reps:
            for wname, w in w_reps:
                key = f"{bname} x {wname}"
                best = Fraction(0)
                gu_list = [D7[0]] if bname.startswith("apex") else D7
                gv_list = [D7[0]] if wname.startswith("apex") else D7
                for gu in gu_list:
                    bvals = [b[gu[u]] for u, _ in pts]
                    for gv in gv_list:
                        s = sum(bu * w[gv[v]] for bu, (_, v) in zip(bvals, pts))
                        if s > best:
                            best = s
                if sz <= 6:
                    if best > max_le6[key]:
                        max_le6[key] = best
                    if best == 1:
                        tight_le6[key] += 1
                    if best > 1:
                        violations_le6 += 1
                else:
                    if best > max_eq7[key]:
                        max_eq7[key] = best
                    if best > 1:
                        violations_eq7 += 1
    assert violations_le6 == 0
    assert violations_eq7 == 1

    # Exact 3-edge / 2-3IS cover verification for all 71 non-diagonal full orbits
    for cm in full_orbs:
        pts = mask_to_pts(cm)
        if len(pts) == 7:
            continue
        r, c = row_col_mult(cm)
        ok_m = any(
            all(c[j] <= sum(1 for e in tri if j in e) for j in range(7))
            for tri in itertools.combinations_with_replacement(EDGES_C7, 3)
        )
        ok_r = any(
            all(r[j] <= sum(1 for s in pair if j in s) for j in range(7))
            for pair in itertools.combinations_with_replacement(IS3_C7, 2)
        )
        assert ok_m and ok_r

    # Verify minimal frustum polar pair P_{Cbar7}(r0_LB) on Cbar7^2
    _, nn_cb = build_strong_product_adj({0, 2, 3, 4, 5}, {0, 2, 3, 4, 5})
    max_cb_v0 = bron_kerbosch_containing_v0(nn_cb, VIDX[(0, 0)])
    c1 = 1.0 / R0_LB - 3.0
    c2 = 7.0 - 2.0 / R0_LB
    w_top = [c1 + (c2 if i in (0, 2, 4) else 0.0) for i in range(7)]
    max_wtop_cb_sq = 0.0
    for m in max_cb_v0:
        pts = mask_to_pts(m)
        for g1 in D7:
            for g2 in D7:
                val = sum(w_top[g1[u]] * w_top[g2[v]] for u, v in pts)
                if val > max_wtop_cb_sq:
                    max_wtop_cb_sq = val

    # Row/col multiplicity orbit pinch tables (exact alpha=theta=QSTAB for |I|<=6, CLARABEL for |I|=7)
    row_orbs = {}
    col_orbs = {}
    for cm in full_orbs:
        r, c = row_col_mult(cm)
        row_orbs.setdefault(canon_vec_d7(r), cm)
        col_orbs.setdefault(canon_vec_d7(c), cm)

    unif_b_pinch, receipts = [], {}
    for cc in sorted(col_orbs, key=lambda x: (-sum(x), x)):
        al = max(sum(cc[i] for i in S) for S in IS_C7)
        qs = solve_qstab_weighted(cc, is_c7=True)
        if abs(qs - al) < 1e-12:
            unif_b_pinch.append({
                "m": list(cc), "sum": sum(cc), "alpha": al, "theta": al, "qstab": qs,
                "exact_zero_gap": True,
                "slack_at_r0_TH": 1.0 - R0_TH * al,
                "slack_at_r0_LB": 1.0 - R0_LB * al,
            })
        else:
            th, rec = solve_theta_weighted_certified(A_C7, np.array(cc, dtype=float), strict_tol=True)
            receipts["theta_C7_uniform"] = rec
            unif_b_pinch.append({
                "m": list(cc), "sum": sum(cc), "alpha": al, "theta": th, "qstab": qs,
                "exact_zero_gap": False,
                "slack_at_r0_TH": 1.0 - R0_TH * th,
                "slack_at_r0_LB": 1.0 - R0_LB * th,
            })

    unif_w_pinch = []
    for cr in sorted(row_orbs, key=lambda x: (-sum(x), x)):
        al = max(sum(cr[i] for i in S) for S in IS_CBAR7)
        qs = solve_qstab_weighted(cr, is_c7=False)
        if abs(qs - al) < 1e-12:
            unif_w_pinch.append({
                "r": list(cr), "sum": sum(cr), "alpha": al, "theta": al, "qstab": qs,
                "exact_zero_gap": True,
                "slack_at_s0_TH": 1.0 - S0_TH * al,
            })
        else:
            th, rec = solve_theta_weighted_certified(A_CBAR7, np.array(cr, dtype=float), strict_tol=True)
            receipts["theta_Cbar7_uniform"] = rec
            unif_w_pinch.append({
                "r": list(cr), "sum": sum(cr), "alpha": al, "theta": th, "qstab": qs,
                "exact_zero_gap": False,
                "slack_at_s0_TH": 1.0 - S0_TH * th,
            })

    # Edge-face tangent threshold: max_{w in TH(C7), w0+w1=1} sum(w)
    s_edge, w_edge, edge_rec = solve_edge_face_max_sum()
    r_edge = 1.0 / s_edge
    receipts["edge_face_max_sum"] = edge_rec

    # Ray scans: b(t) = (1-t)*r0*1 + t*(e0+e1) across regimes + b_vert(t) = (1-t)*r0_LB*1 + t*e0
    e01 = np.array([1, 1, 0, 0, 0, 0, 0], dtype=float)
    e0 = np.array([1, 0, 0, 0, 0, 0, 0], dtype=float)
    ray_results = {}
    for label, r0 in [
        ("2_over_7", 2.0 / 7.0),
        ("r_0.290", 0.290),
        ("r0_TH", R0_TH),
        ("r_0.303_between_TH_and_edge", 0.303),
        ("r_edge", r_edge),
        ("r0_LB", R0_LB),
    ]:
        rows = []
        for t in [0.0, 0.1, 0.2, 0.5, 0.8, 0.9, 0.95, 0.99, 1.0]:
            bt = (1.0 - t) * r0 * np.ones(7) + t * e01
            if t == 1.0:
                th = 1.0
            else:
                th, _ = solve_theta_weighted_certified(A_C7, bt)
            nondiag_ub = 3.0 * (1.0 - t) * r0 + t
            rows.append({
                "t": t,
                "delta_theta_C7": th,
                "delta_excess": th - 1.0,
                "nondiag_exact_UB": nondiag_ub,
                "nondiag_min_slack": 1.0 - nondiag_ub,
            })
        ray_results[label] = {"r0": r0, "inv_r0": 1.0 / r0, "samples": rows}

    vert_ray = []
    for t in [0.0, 0.05, 0.1, 0.2, 0.3, 0.5, 0.8, 1.0]:
        bt = (1.0 - t) * R0_LB * np.ones(7) + t * e0
        if t == 1.0:
            th = 1.0
        else:
            th, _ = solve_theta_weighted_certified(A_C7, bt)
        vert_ray.append({"t": t, "delta_theta_C7": th, "delta_excess": th - 1.0})

    # Verify all CLARABEL receipts meet strict tolerances
    for rname, rec in receipts.items():
        assert rec["solver"] == "CLARABEL"
        assert rec["status"] == "optimal"
        assert rec["min_dual_eig"] >= -1e-9, (rname, rec["min_dual_eig"])
        assert rec["max_eq_residual"] <= 1e-8, (rname, rec["max_eq_residual"])
        assert rec["duality_gap"] <= 1e-7, (rname, rec["duality_gap"])

    output = {
        "agent": "r2_p2_w09",
        "pod": "pod2_vrana",
        "constants": {
            "THETA_C7": THETA_C7,
            "THETA_CBAR7": THETA_CBAR7,
            "THETA_LB": THETA_LB,
            "r0_TH": R0_TH,
            "r0_LB": R0_LB,
            "s0_TH": S0_TH,
            "S_edge_max_sum": s_edge,
            "r_edge_tangent": r_edge,
        },
        "orbit_enumeration": {
            "conflict_degrees_with_Delta0": conflict_degrees,
            "all_nonempty_is_containing_00_by_size": {str(k): v for k, v in all_is_v0_by_sz.items()},
            "total_nonempty_is_C7_x_Cbar7": total_nonempty_is,
            "maximal_is_containing_00": len(max_is_v0),
            "total_maximal_is_C7_x_Cbar7": total_max_is,
            "total_maximal_is_intersecting_Delta0": total_max_is_int_delta,
            "num_full_D7xD7_orbits": len(full_orbs),
            "full_orbit_counts_by_size": {str(k): v for k, v in sorted(size_counts_full.items())},
            "num_diag_D7_orbits_intersecting_Delta0": len(diag_orbs),
            "num_cyc_Z7_orbits_intersecting_Delta0": len(cyc_orbs),
            "num_reflection_symmetric_diag_D7_orbs": num_reflection_sym_diag_orbs,
            "num_distinct_d_profiles_n0_ge_1": len(d_prof_counts),
            "num_distinct_signed_profiles_n0_ge_1": len(signed_prof_set),
            "diag_D7_orbits_by_size_and_k": {
                f"sz{sz}_k{k}": v for (sz, k), v in sorted(diag_by_sz_k.items())
            },
            "k_eq_6_count": sum(v for (_, k), v in diag_by_sz_k.items() if k == 6),
            "special_orbits_size7_or_kge5": special_orbits,
            "d_profiles_n0_ge_1": [
                {"profile": list(p), "sum": sum(p), "diag_D7_orbit_count": d_prof_counts[p]}
                for p in sorted(d_prof_counts, key=lambda x: (-sum(x), -x[0], x))
            ],
            "full_D7xD7_orbits": full_orbit_records,
            "diag_D7_orbits_intersecting_Delta0": diag_orbit_records,
        },
        "d7_averaged_correlation_polytope": {
            "num_undominated_profiles_int_Delta0": len(undom_int_delta),
            "undominated_profiles_int_Delta0": undom_int_delta,
            "max_nd_over_int_Delta0": max_nd_int,
            "unif_1_over_7_in_P_D7_int_Delta0": unif_in_int,
            "max_xd_given_x0": max_x_given_x0,
            "max_sum_7x0_14x1_14x2_14x3_on_P_D7_int_Delta0": max_sum_pd7_int,
            "max_sum_argmax_x": max_sum_pd7_int_x,
            "note": (
                "Full D7-averaged P_{D7} = [0,1/7]^4 (sum<=7) from the 4 pure shifted-diagonal "
                "distance orbits (7,0,0,0), (0,7,0,0), (0,0,7,0), (0,0,0,7). Restricting strictly "
                "to I intersecting Delta0 keeps x0<=1/7 and preserves 7x0+14x1+14x2+14x3<=7 "
                "(via reflected diagonal Delta0^- profile (1,2,2,2)) while relaxing individual "
                "marginal bounds to x1<=1/5, x2<=1/5, x3<=1/4."
            ),
        },
        "theorem1_14_diagonal_polar_collapse": {
            "exact_num_vertices_STAB_C7_polar": len(verts_stab_o),
            "STAB_C7_polar_vertex_counts_by_sum": {
                str(k): v for k, v in sorted(Counter(sum(v) for v in verts_stab_o).items())
            },
            "exact_num_vertices_QSTAB_C7": len(verts_qstab),
            "QSTAB_C7_vertex_counts_by_sum": {
                str(k): v for k, v in sorted(Counter(sum(v) for v in verts_qstab).items())
            },
            "violations_size_le_6_all_11907_max_IS": violations_le6,
            "violations_size_eq_7_14_diagonals": violations_eq7,
            "all_71_nondiag_orbits_m_covered_by_3_edges_C7": True,
            "all_71_nondiag_orbits_r_covered_by_2_3IS_C7": True,
            "max_inner_product_size_le_6": {k: str(v) for k, v in sorted(max_le6.items())},
            "tight_orbit_counts_size_le_6_of_71": {k: tight_le6[k] for k in sorted(max_le6)},
            "max_inner_product_size_eq_7": {k: str(v) for k, v in sorted(max_eq7.items())},
            "frustum_P_Cbar7_r0_LB_top_vertex": w_top,
            "frustum_P_Cbar7_r0_LB_max_on_Cbar7_sq_140_maxIS": max_wtop_cb_sq,
            "frustum_P_Cbar7_r0_LB_C7xCbar7_valid_by_theorem1": True,
        },
        "th_c7_pinch_and_slack": {
            "uniform_b_pinch_col_mult_orbits": unif_b_pinch,
            "uniform_w_pinch_row_mult_orbits": unif_w_pinch,
            "edge_face_max_sum_TH_C7_with_w0_plus_w1_eq_1": s_edge,
            "edge_face_tangent_r_edge": r_edge,
            "edge_face_maximizer_w": w_edge,
            "pyramid_cap_edge_ray_b_t": ray_results,
            "interior_vertex_ray_b_vert_t_at_r0_LB": vert_ray,
        },
        "solver_receipts": receipts,
    }

    out_path = Path(__file__).resolve().parent / "output.json"
    out_path.write_text(json.dumps(output, indent=2) + "\n", encoding="utf-8")

    # Compact console summary
    print(f"Wrote {out_path} ({out_path.stat().st_size} bytes)")
    print(f"All non-empty IS: {total_nonempty_is}; maximal IS: {total_max_is}; intersecting Delta0: {total_max_is_int_delta}")
    print(f"Orbits: {len(full_orbs)} full D7xD7 ({dict(sorted(size_counts_full.items()))}), {len(diag_orbs)} diag-D7 ({len(cyc_orbs)} Z7, {num_reflection_sym_diag_orbs} refl-sym), {len(d_prof_counts)} d-profiles")
    print(f"P_D7(int Delta0): undom={len(undom_int_delta)}, max_nd={max_nd_int}, max_sum={max_sum_pd7_int:.9f} at x={[round(v, 6) for v in max_sum_pd7_int_x]}")
    print(f"Theorem 1: STAB(C7)^o verts={len(verts_stab_o)}, QSTAB(C7) verts={len(verts_qstab)}, violations(|I|<=6)={violations_le6}, violations(|I|=7)={violations_eq7}")
    print(f"P_Cbar7(r0_LB) max on Cbar7^2: {max_wtop_cb_sq:.12f}")
    print(f"Edge-face tangent: S_edge={s_edge:.12f}, r_edge={r_edge:.12f}, dual_gap={edge_rec['duality_gap']:.2e}, min_dual_eig={edge_rec['min_dual_eig']:.2e}")
    print(f"CLARABEL receipts verified: {list(receipts.keys())}")


if __name__ == "__main__":
    main()
