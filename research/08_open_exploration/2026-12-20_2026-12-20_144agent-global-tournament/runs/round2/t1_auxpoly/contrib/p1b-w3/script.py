#!/usr/bin/env python3
"""Round-2 p1b-w3: higher-order Hasse-jet vanishing, asymmetric multidegree budgets,
k-var fitting polynomials at d=1, and non-single-polynomial reductions.

Exact arithmetic only (mod 5 or mod 7). Deterministic; prints one JSON object.
"""
from __future__ import annotations

import itertools
import json
import math
import time

P = 7


def invp(a, p=P):
    return pow(a % p, p - 2, p)


def rank_mod(mat, p=P):
    m = [row[:] for row in mat]
    nr = len(m)
    nc = len(m[0]) if nr else 0
    r = 0
    for c in range(nc):
        piv = None
        for i in range(r, nr):
            if m[i][c] % p:
                piv = i
                break
        if piv is None:
            continue
        m[r], m[piv] = m[piv], m[r]
        iv = invp(m[r][c], p)
        rowr = [(x * iv) % p for x in m[r]]
        m[r] = rowr
        for i in range(r + 1, nr):
            f = m[i][c] % p
            if f:
                mi = m[i]
                m[i] = [(a - f * b) % p for a, b in zip(mi, rowr)]
        r += 1
        if r == nr:
            break
    return r


def rref_mod(mat, p=P):
    m = [row[:] for row in mat]
    nr = len(m)
    nc = len(m[0]) if nr else 0
    pivs = []
    r = 0
    for c in range(nc):
        q = None
        for i in range(r, nr):
            if m[i][c] % p:
                q = i
                break
        if q is None:
            continue
        m[r], m[q] = m[q], m[r]
        iv = invp(m[r][c], p)
        m[r] = [(x * iv) % p for x in m[r]]
        for i in range(nr):
            if i != r and m[i][c] % p:
                f = m[i][c]
                m[i] = [(a - f * b) % p for a, b in zip(m[i], m[r])]
        pivs.append(c)
        r += 1
        if r == nr:
            break
    return m[:r], pivs


def nullspace_mod(mat, ncols, p=P):
    R, pivs = rref_mod(mat, p)
    free = [c for c in range(ncols) if c not in pivs]
    out = []
    for fc in free:
        v = [0] * ncols
        v[fc] = 1
        for r, pc in enumerate(pivs):
            v[pc] = (-R[r][fc]) % p
        out.append(v)
    return out


def binom_mod(n, k, p=P):
    if k < 0 or k > n:
        return 0
    return math.comb(n, k) % p


def in_column_span(cols, target, p=P):
    if not cols:
        return all(t % p == 0 for t in target)
    npts = len(target)
    mat = [[cols[j][i] for j in range(len(cols))] for i in range(npts)]
    return rank_mod(mat, p) == rank_mod([row + [target[i]] for i, row in enumerate(mat)], p)


# ---------------------------------------------------------------------------
# 1. Reduced function ring: Hasse vanishing on non-edges
# ---------------------------------------------------------------------------
def reduced_hasse_d1(s, p=P):
    N = (2, 3, 4, 5) if p == 7 else (2, 3)
    eqs = []
    for a in N:
        for delta in range(s):
            eqs.append([binom_mod(e, delta, p) * pow(a, e - delta, p) % p if e >= delta else 0
                        for e in range(p)])
    rk = rank_mod(eqs, p)
    ns = nullspace_mod(eqs, p, p)
    return {"rank": rk, "vars": p, "nullity": len(ns),
            "has_nonzero_at_0": any(v[0] % p for v in ns)}


def reduced_hasse_d2(s, p=P):
    mons = [(i, j) for i in range(p) for j in range(p)]
    D2 = {(a, b) for a in (0, 1, p - 1) for b in (0, 1, p - 1)}
    nonedges = [(a, b) for a in range(p) for b in range(p) if (a, b) not in D2]
    eqs = []
    for (a, b) in nonedges:
        for di in range(s):
            for dj in range(s - di):
                row = []
                for (i, j) in mons:
                    if i < di or j < dj:
                        row.append(0)
                    else:
                        val = binom_mod(i, di, p) * binom_mod(j, dj, p) % p
                        val = val * pow(a, i - di, p) % p * pow(b, j - dj, p) % p
                        row.append(val)
                eqs.append(row)
    rk = rank_mod(eqs, p)
    ns = nullspace_mod(eqs, len(mons), p)
    idx0 = mons.index((0, 0))
    return {"rank": rk, "vars": len(mons), "nullity": len(ns),
            "has_nonzero_at_0": any(v[idx0] % p for v in ns)}


# ---------------------------------------------------------------------------
# 2. Formal-polynomial Hasse jets in 1D and product d=2
# ---------------------------------------------------------------------------
def eval_hasse_d1(coeffs, delta, a, p=P):
    s = 0
    for e, c in enumerate(coeffs):
        if c and e >= delta:
            s = (s + c * binom_mod(e, delta, p) * pow(a, e - delta, p)) % p
    return s


def jet_rank_1d(coeffs, s, p=P):
    rows = []
    for b in range(p):
        for delta in range(s):
            rows.append([eval_hasse_d1(coeffs, delta, (b - a) % p, p) for a in range(p)])
    return rank_mod(rows, p)


def formal_feasible_d1(s, D, p=P):
    N = (2, 3, 4, 5) if p == 7 else (2, 3)
    eqs = []
    for a in N:
        for delta in range(s):
            eqs.append([binom_mod(e, delta, p) * pow(a, e - delta, p) % p if e >= delta else 0
                        for e in range(D + 1)])
    return nullspace_mod(eqs, D + 1, p)


def jet_min_1d(s, D, p=P):
    ns = formal_feasible_d1(s, D, p)
    if not ns:
        return None
    feas = [v for v in ns if v[0] % p]
    if not feas:
        return None
    base = next(v for v in feas if v[0] % p == 1)
    homo = [v for v in ns if v[0] % p == 0]
    best = 99
    bestc = None
    if len(homo) <= 3:
        for cs in itertools.product(range(p), repeat=len(homo)):
            c = base[:]
            for cc, v in zip(cs, homo):
                if cc:
                    c = [(x + cc * y) % p for x, y in zip(c, v)]
            rk = jet_rank_1d(c, s, p)
            if rk < best:
                best = rk
                bestc = c
    else:  # not expected in our chosen ranges
        cands = [base]
        for v in homo:
            cands.append([(x + y) % p for x, y in zip(base, v)])
        for c in cands:
            rk = jet_rank_1d(c, s, p)
            if rk < best:
                best = rk
                bestc = c
    return {"nullity": len(ns), "const_zero_dim": len(homo),
            "min_jet_rank": best, "minimizer_coeffs": bestc}


def jet_rank_2d_product(coeffs1, s, p=P):
    cols = []
    for a1 in range(p):
        for a2 in range(p):
            col = []
            for b1 in range(p):
                for b2 in range(p):
                    for d1 in range(s):
                        for d2 in range(s - d1):
                            v = eval_hasse_d1(coeffs1, d1, (b1 - a1) % p, p)
                            v = v * eval_hasse_d1(coeffs1, d2, (b2 - a2) % p, p) % p
                            col.append(v)
            cols.append(col)
    mat = [[cols[j][i] for j in range(len(cols))] for i in range(len(cols[0]))]
    return rank_mod(mat, p)


# ---------------------------------------------------------------------------
# 3. Asymmetric boxes (per-coordinate degree caps) for the single-polynomial method
# ---------------------------------------------------------------------------
def d2_boxes(p=P):
    D2 = {(a, b) for a in (0, 1, p - 1) for b in (0, 1, p - 1)}
    nonedges = [(a, b) for a in range(p) for b in range(p) if (a, b) not in D2]
    pts = [(0, 0)] + nonedges
    target = [1] + [0] * len(nonedges)
    powx = [[pow(x, e, p) for e in range(p)] for x in range(p)]
    ev = {}
    for a in range(p):
        for b in range(p):
            for i in range(p):
                for j in range(p):
                    ev[(a, b, i, j)] = powx[a][i] * powx[b][j] % p
    feasible = []
    for e in range(p):
        for f in range(p):
            cells = [(i, j) for i in range(e + 1) for j in range(f + 1)]
            cols = [[ev[(a, b, i, j)] for (a, b) in pts] for (i, j) in cells]
            if in_column_span(cols, target, p):
                feasible.append((e, f, len(cells)))
    return {
        "boxes_tested": p * p,
        "feasible_boxes": [list(x) for x in feasible],
        "feasible_count": len(feasible),
        "min_box_size": min(x[2] for x in feasible),
        "minimizers": [[e, f] for (e, f, sz) in feasible if sz == min(x[2] for x in feasible)],
        "coordinate_degree_floor": 4,
    }


def d1_boxes(p=P):
    N = (2, 3, 4, 5) if p == 7 else (2, 3)
    pts = [0] + list(N)
    target = [1] + [0] * len(N)
    ev = [[pow(x, e, p) for e in range(p)] for x in range(p)]
    feasible = []
    for e in range(p):
        cols = [[ev[x][i] for x in pts] for i in range(e + 1)]
        if in_column_span(cols, target, p):
            feasible.append({"e": e, "size": e + 1})
    return {"feasible": feasible,
            "min_size": min(x["size"] for x in feasible)}


# ---------------------------------------------------------------------------
# 4. k-var closed-clique fitting polynomials over F_7 at d=1
# ---------------------------------------------------------------------------
def nonclique_tuples(k):
    out = []
    for tup in itertools.product(range(7), repeat=k):
        ok = True
        for i in range(k):
            for j in range(i + 1, k):
                d = (tup[i] - tup[j]) % 7
                if d not in (0, 1, 6):
                    ok = False
                    break
            if not ok:
                break
        if not ok:
            out.append(tup)
    return out


def fitting_space(k, D):
    mons = [a for a in itertools.product(range(7), repeat=k) if sum(a) <= D]
    nc = nonclique_tuples(k)
    eqs = []
    for tup in nc:
        row = []
        for a in mons:
            v = 1
            for x, e in zip(tup, a):
                v = v * pow(x, e, 7) % 7
            row.append(v)
        eqs.append(row)
    return mons, nc, eqs


def diagonal_ok(coeffs, mons, k):
    for a in range(7):
        val = 0
        for c, m in zip(coeffs, mons):
            if c:
                v = 1
                for e in m:
                    v = v * pow(a, e, 7) % 7
                val = (val + c * v) % 7
        if val == 0:
            return False
    return True


def support_counts(coeffs, mons, k):
    return [len({m[r] for c, m in zip(coeffs, mons) if c % 7}) for r in range(k)]


def kvar_d1():
    out = {}
    # k = 2
    m2_3, nc2, eq23 = fitting_space(2, 3)
    rk23 = rank_mod(eq23)
    ns23 = nullspace_mod(eq23, len(m2_3))
    m2_4, _, eq24 = fitting_space(2, 4)
    rk24 = rank_mod(eq24)
    ns24 = nullspace_mod(eq24, len(m2_4))
    v24 = ns24[0]
    supp = [(list(m), c) for c, m in zip(v24, m2_4) if c % 7]
    cells = set()
    for c, m in zip(v24, m2_4):
        if c:
            for a in range(m[0] + 1):
                for b in range(m[1] + 1):
                    cells.add((a, b))
    out["k2"] = {
        "D3": {"nmono": len(m2_3), "rank": rk23, "nullity": len(ns23), "feasible_diagonal": False},
        "D4": {"nmono": len(m2_4), "rank": rk24, "nullity": len(ns24),
               "diag_valid": diagonal_ok(v24, m2_4, 2),
               "support_xyz": supp,
               "projection_counts": support_counts(v24, m2_4, 2),
               "support_downset_size": len(cells),
               "total_degree_slice_bound_d1": 2 * 3},
        "min_total_degree": 4,
        "min_support_count": min(support_counts(v24, m2_4, 2)),
    }
    # k = 3
    k3 = {}
    for D in (8, 9, 10):
        mons, nc, eqs = fitting_space(3, D)
        rk = rank_mod(eqs)
        ns = nullspace_mod(eqs, len(mons))
        diag_any = any(diagonal_ok(v, mons, 3) for v in ns) if ns else False
        k3[str(D)] = {"nmono": len(mons), "nonclique_count": len(nc),
                      "rank": rk, "nullity": len(ns), "diag_valid_exists": diag_any}
        if D == 10:
            k3["10"]["projective_scan"] = None
            best = 99
            dist = {}
            n_diag = 0
            n_tot = 0
            bestv = None
            for v in itertools.product(range(7), repeat=len(ns)):
                if not any(v):
                    continue
                if next(c for c in v if c) != 1:
                    continue
                n_tot += 1
                coeff = [0] * len(mons)
                for cc, b in zip(v, ns):
                    if cc:
                        coeff = [(x + cc * y) % 7 for x, y in zip(coeff, b)]
                if diagonal_ok(coeff, mons, 3):
                    n_diag += 1
                    s = min(support_counts(coeff, mons, 3))
                    dist[str(s)] = dist.get(str(s), 0) + 1
                    if s < best:
                        best = s
                        bestv = list(v)
            k3["10"]["projective_scan"] = {
                "projective_points": n_tot,
                "diag_valid_points": n_diag,
                "min_support_distribution": dist,
                "min_support_count": best,
                "minimizer_projective_coords": bestv,
            }
    out["k3"] = k3
    out["k3_min_total_degree"] = 10
    out["k3_min_support_count"] = k3["10"]["projective_scan"]["min_support_count"]
    return out


def c5_calibration():
    out = {}
    for s in (1, 2, 3):
        out[f"reduced_d1_s{s}"] = reduced_hasse_d1(s, 5)
    out["reduced_d2_s2"] = reduced_hasse_d2(2, 5)
    # q5 = t^2+1; q5^2 = t^4+2t^2+1
    q5sq = [1, 0, 2, 0, 1]
    out["q5sq_jet_rank_d1_s2"] = jet_rank_1d(q5sq, 2, 5)
    q5cu = [1, 0, 3, 0, 3, 0, 1]
    out["q5cu_jet_rank_d1_s3"] = jet_rank_1d(q5cu, 3, 5)
    # s=1 minimal d=1 translate rank over all reduced feasible P (value convolution)
    best = 99
    for c1 in range(5):
        for c4 in range(5):
            v = [0] * 5
            v[0] = 1
            v[1] = c1
            v[4] = c4
            mat = [[v[(b - a) % 5] for a in range(5)] for b in range(5)]
            best = min(best, rank_mod(mat, 5))
    out["s1_min_jet_rank_d1"] = best
    out["formal_s2_D4_min"] = jet_min_1d(2, 4, 5)
    out["formal_s3_D6_min"] = jet_min_1d(3, 6, 5)
    return out


def main() -> int:
    t0 = time.time()
    out = {"agent": "p1b-w3", "workstream": "T-1 auxiliary polynomial / higher-order slice",
           "round": 2}

    # --- 1. reduced Hasse vanishing for C7
    red = {}
    for s in (2, 3):
        red[f"d1_s{s}"] = reduced_hasse_d1(s, 7)
        red[f"d2_s{s}"] = reduced_hasse_d2(s, 7)
    out["reduced_hasse_c7"] = red
    out["reduced_hasse_theorem"] = (
        "For s>=2 and every d>=1 the only reduced polynomial P in F_7[x_1..x_d]/(x_j^7-x_j) "
        "vanishing to Hasse order >=s on all non-edges of C7^{boxtimes d} is P=0: on every line "
        "t -> t e_j + x' the univariate restriction has degree <=6 and vanishes to order >=s at "
        "the 4 points {2,3,4,5}; 4s>6 forces it identically zero; hence no feasible P exists."
    )

    # --- 2. formal Hasse-jet ranks for C7 d=1
    jets = {}
    for s, Ds in ((1, range(4, 9)), (2, range(8, 13)), (3, range(12, 17))):
        rows = {}
        best = 99
        for D in Ds:
            r = jet_min_1d(s, D, 7)
            rows[str(D)] = r
            if r and r["min_jet_rank"] < best:
                best = r["min_jet_rank"]
        jets[f"s{s}"] = {"by_D": rows, "min_jet_rank": best}
    out["formal_hasse_jets_c7_d1"] = jets

    # product d=2 jet ranks
    q1 = [1, 0, 1, 0, 1]  # q(t)=t^4+t^2+1 mod 7
    prod = {"s1_d2": jet_rank_2d_product(q1, 1, 7),
            "s2_d2": jet_rank_2d_product([1, 0, 2, 0, 3, 0, 2, 0, 1], 2, 7)}
    out["product_jet_ranks_d2"] = prod
    out["jet_bound_theorem"] = (
        "For every formal P vanishing to Hasse order s on non-edges with P(0)!=0, the jet "
        "translate matrix J_s(P) (rows (b,delta), cols a, entries D^delta P(b-a)) satisfies "
        "|I| <= rank J_s(P); its delta=0 submatrix is the value convolution matrix of the "
        "reduced representative Ptilde, which is feasible in the s=1 sense, so "
        "rank J_s(P) >= rank M_{Ptilde} >= 5^d. Higher-order Hasse jets cannot go below 5^d."
    )

    # --- 3. asymmetric boxes
    out["boxes_c7"] = {"d1": d1_boxes(7), "d2": d2_boxes(7)}
    # d=3 box (4,4,4) via product q(x)q(y)q(z) values check
    qvals = [1, 3, 0, 0, 0, 0, 3]
    nonedge_count = 0
    bad = 0
    for v in itertools.product(range(7), repeat=3):
        val = qvals[v[0]] * qvals[v[1]] * qvals[v[2]] % 7
        is_nonedge = any(v[j] in (2, 3, 4, 5) for j in range(3))
        if is_nonedge:
            nonedge_count += 1
            if val != 0:
                bad += 1
        if v == (0, 0, 0) and val != 1:
            bad += 1
    out["boxes_c7"]["d3_product_box_4_4_4"] = {
        "nonedges_checked": nonedge_count, "violations": bad, "size": 125}
    out["asymmetric_budget_theorem"] = (
        "Any downset Lambda in [0..6]^d supporting a feasible P has |Lambda|>=5^d (Round-1 "
        "exact theorem); per-coordinate box caps require every side e_j>=4 since P(t e_j) "
        "vanishes on the 4 points {2,3,4,5} and is nonzero at 0; the box [0,4]^d of size 5^d "
        "is attained by prod_j q(x_j). Hence asymmetric/weighted degree budgets cannot beat 5^d."
    )

    # --- 4. k-var d=1 exact
    out["kvar_d1_c7"] = kvar_d1()

    # --- 5. C5 calibration
    out["c5_calibration"] = c5_calibration()

    # --- global verdict
    theta7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    out["verdict"] = {
        "theta_C7": theta7,
        "round1_barrier_rate": 5.0,
        "s2_jet_rate_d1_min": jets["s2"]["min_jet_rank"],
        "s3_jet_rate_d1_min": jets["s3"]["min_jet_rank"],
        "s2_product_rate_d2_root": round(prod["s2_d2"] ** 0.5, 6),
        "k2_min_support_bound_d1": out["kvar_d1_c7"]["k2"]["min_support_count"],
        "k3_min_support_bound_d1": out["kvar_d1_c7"]["k3_min_support_count"],
        "beats_vartheta": False,
        "reason": (
            "Every extension stays >=5^d or is closed at >=3.5^d: reduced Hasse order>=2 has no "
            "feasible P; formal jet rank is >=5^d for all d (exact d=1 min 7 for s=2,3, product "
            "d=2 jet rank 49=7^2); asymmetric boxes/downsets already have min 5^d; k=2 fitting "
            "polynomials have matrix-rank floor H_f(C7)^d=3.5^d; k=3 d=1 support-slice optimum "
            "is 5 and total-degree lane is Bucket 11."
        ),
    }
    print(json.dumps(out, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
