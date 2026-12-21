#!/usr/bin/env python3
"""Rigorous/rational dual certificate for rho_2(Paley13) <= 3 + small.

The Paley13-invariant level-2 Lasserre SDP has 3 variables and a 53x53 moment matrix.
Dual:  min <Y,M0> s.t. <Y,M_i> = -c_i (i=0..2), Y >= 0.
By Aut(Paley13) averaging an optimal dual can be taken invariant; its commutant has
only 27 orbit variables.  We build the exact integer orbit-constraint matrix A, solve the
dual SDP numerically, round the orbit values to rationals, and correct a few variables
EXACTLY (over Q via fractions) so that A y = -c holds exactly.  We then add a rational
multiple delta*I if needed to make Y positive definite, certify positive definiteness
by exact rational LDL^T, and obtain the rigorous upper bound
    rho2(P13) <= <Y,M0> + delta*(1 + sum_i tr(M_i))
using |mu_U|<=1 for all variables and <Y+delta I, M(x)> >= 0.

Outputs: outputs/02_rho2_cert.json (plus certificate details).
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
from fractions import Fraction
from pathlib import Path

import cvxpy as cp
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[3] / "phase1/pod_s_spectral/w2_h3_submultiplicativity/scripts"))
import rho2_lib as R

OUT = HERE.parent / "outputs"


def build_paley13():
    q = 13
    residues = sorted({x * x % q for x in range(1, q)})
    A = np.zeros((q, q), dtype=int)
    for i in range(q):
        for j in range(i + 1, q):
            if (j - i) % q in residues:
                A[i, j] = A[j, i] = 1
    return A, residues


def get_sdp_data():
    P, residues = build_paley13()
    r = sorted(residues)
    target = 6
    a = None
    for rr in r:
        if rr == 1:
            continue
        x, k = 1, 0
        while True:
            x = x * rr % 13
            k += 1
            if x == 1:
                break
        if k == target:
            a = rr
            break
    gens = [[(i + 1) % 13 for i in range(13)], [(a * i) % 13 for i in range(13)]]
    out = R.invariant_sdp(P, gens, solver="SCS", solver_opts={"eps_abs": 1e-9, "eps_rel": 1e-9, "max_iters": 200000}, return_matrices=True)
    mats = out["_sparse_mats"]
    const = out["_const"]
    ids = out["_ids"]
    col = out["_col"]
    basis = out["_basis"]
    nv = len(mats)
    b = len(basis)
    Mi = [m.toarray().astype(int) for m in mats]
    M0 = const.toarray().astype(int)
    c = [0] * nv
    for v in range(13):
        c[col[ids[1 << v]]] += 1
    return P, residues, gens, basis, Mi, M0, c, out["value"]


def orbit_data(gens, basis):
    q = 13
    b = len(basis)

    def compose(g, h):
        return [g[h[i]] for i in range(q)]

    G = [list(range(q))]
    seen = {tuple(range(q))}
    queue = [list(range(q))]
    while queue:
        g = queue.pop()
        for h in gens:
            gh = compose(h, g)
            t = tuple(gh)
            if t not in seen:
                seen.add(t)
                G.append(gh)
                queue.append(gh)

    def apply_mask(mask, gp):
        out = 0
        m = mask
        while m:
            lsb = m & -m
            i = lsb.bit_length() - 1
            out |= 1 << gp[i]
            m ^= lsb
        return out

    bi = {m: i for i, m in enumerate(basis)}
    action = [[bi[apply_mask(m, g)] for m in basis] for g in G]
    seen_pairs = set()
    orbits = []
    for p in range(b):
        for qq in range(b):
            if (p, qq) in seen_pairs:
                continue
            orb = set()
            for perm in action:
                orb.add((perm[p], perm[qq]))
            changed = True
            while changed:
                changed = False
                for (u, v) in list(orb):
                    if (v, u) not in orb:
                        orb.add((v, u))
                        changed = True
            for x in orb:
                seen_pairs.add(x)
            orbits.append(sorted(orb))
    return orbits


def ldl_psd_fraction(A):
    """Exact rational LDL^T without pivoting; returns min pivot>0 and number of pivots.
    A must be a list of lists of Fraction, symmetric positive definite expected."""
    n = len(A)
    L = [[Fraction(0)] * n for _ in range(n)]
    D = [Fraction(0)] * n
    for j in range(n):
        s = A[j][j]
        for k in range(j):
            s -= L[j][k] * L[j][k] * D[k]
        D[j] = s
        if s <= 0:
            return False, j, s
        for i in range(j + 1, n):
            t = A[i][j]
            for k in range(j):
                t -= L[i][k] * L[j][k] * D[k]
            L[i][j] = t / D[j]
    return True, n, D


def main():
    t0 = time.time()
    P, residues, gens, basis, Mi, M0, c, primal_scs = get_sdp_data()
    nv = len(Mi)
    b = len(basis)
    res = {"definition": {"q": 13, "residues": residues, "alpha_P13": 3, "theta_P13": math.sqrt(13)},
           "primal_value_SCS": primal_scs, "nv": nv, "basis_size": b, "c": c}
    # ---------------- alpha(P13)=3 witness and alpha(P13^2)=13 witness ----------------
    wit_file = OUT / "00_p13sq_witness.json"
    if wit_file.exists():
        wd = json.load(open(wit_file))
        wit = wd["witness"]
        # verify independent in P13^2
        A2 = ((np.kron(P + np.eye(13, dtype=int), P + np.eye(13, dtype=int))) > 0).astype(int) - np.eye(169, dtype=int)
        conflicts = 0
        for a_i in range(len(wit)):
            for b_i in range(a_i + 1, len(wit)):
                if A2[wit[a_i], wit[b_i]]:
                    conflicts += 1
        res["alpha_P13_sq_witness"] = {"witness": wit, "size": len(wit), "conflicts": conflicts,
                                       "verified_independent": conflicts == 0,
                                       "milp_status": wd["status"], "milp_alpha": wd["alpha"],
                                       "milp_seconds": wd["seconds"]}
    # alpha(P13)=3: MILP/witness (exact brute force small or known; verify find 3-clique? independent set size3)
    # find independent triple
    triple = None
    for S in itertools.combinations(range(13), 3):
        if all(P[i, j] == 0 for i, j in itertools.combinations(S, 2)):
            triple = list(S)
            break
    # upper alpha<=3 via: enumerate all 4-subsets no independent
    no4 = all(any(P[i, j] for i, j in itertools.combinations(S, 2)) for S in itertools.combinations(range(13), 4))
    res["alpha_P13"] = {"independent_triple": triple, "no_independent_4set": bool(no4), "alpha": 3}

    # ---------------- dual SDP on the invariant orbit algebra -----------------
    orbits = orbit_data(gens, basis)
    d = len(orbits)
    A = np.zeros((nv, d), dtype=int)
    for oi, orb in enumerate(orbits):
        for u, v in orb:
            for i in range(nv):
                A[i, oi] += Mi[i][u, v]
    # solve full dual SDP via CVXPY to obtain approximate invariant Y
    Y = cp.Variable((b, b), symmetric=True)
    cons = [Y >> 0] + [cp.sum(cp.multiply(Mi[i].astype(float), Y)) == -c[i] for i in range(nv)]
    prob = cp.Problem(cp.Minimize(cp.sum(cp.multiply(M0.astype(float), Y))), cons)
    dval = prob.solve(solver="CLARABEL")
    Yv = np.array(Y.value)
    res["dual_SDP"] = {"value": float(dval), "status": str(prob.status), "seconds": round(time.time() - t0, 2)}
    # orbit values from Yv (average over orbit)
    y0 = np.array([np.mean([Yv[u, v] for u, v in orb]) for orb in orbits])
    res["orbit_count"] = d

    # which orbit is the objective entry (0,0)? locate it
    obj_orbit = next(oi for oi, orb in enumerate(orbits) if (0, 0) in orb)
    res["obj_orbit"] = obj_orbit
    res["y0_obj"] = float(y0[obj_orbit])

    # ---------------- exact rational correction ----------------
    # Choose 4 variables (including objective orbit fixed to a rational target) and
    # solve the 4x4 linear system exactly; other d-4 vars rounded to 1/D.
    # First try target objective = 3 exactly (if feasible), else optimum rounded.
    def make_rational(D, target_obj, solve_indices):
        # variables solved exactly: solve_indices (4 indices); objective index must be in it
        yr = [Fraction(round(float(yy) * D), D) for yy in y0]
        # find 4 independent - 1 constraints rows: A rows (3) + indicator of obj orbit
        # Build M_sys (4 x 4) and rhs with other variables moved.
        rowsA = [list(map(Fraction, A[i].tolist())) for i in range(nv)]
        # add objective row: y[obj]=target_obj
        rowsA.append([Fraction(1) if j == obj_orbit else Fraction(0) for j in range(d)])
        rhs = [Fraction(-c[i]) for i in range(nv)] + [Fraction(target_obj)]
        # subtract contributions of non-solved variables
        idxsolve = solve_indices
        other = [j for j in range(d) if j not in idxsolve]
        Mmat = [[rowsA[r][j] for j in idxsolve] for r in range(nv + 1)]
        bvec = [rhs[r] - sum(rowsA[r][j] * yr[j] for j in other) for r in range(nv + 1)]
        # solve exactly via Gaussian elimination Fractions 4x4
        n = nv + 1
        aug = [Mmat[r][:] + [bvec[r]] for r in range(n)]
        # Gaussian elim
        for col in range(n):
            piv = None
            for r in range(col, n):
                if aug[r][col] != 0:
                    piv = r
                    break
            if piv is None:
                return None
            aug[col], aug[piv] = aug[piv], aug[col]
            pv = aug[col][col]
            aug[col] = [x / pv for x in aug[col]]
            for r in range(n):
                if r != col and aug[r][col] != 0:
                    fac = aug[r][col]
                    aug[r] = [aug[r][t] - fac * aug[col][t] for t in range(n + 1)]
        sol = [aug[r][n] for r in range(n)]
        yq = yr[:]
        for j, val in zip(idxsolve, sol):
            yq[j] = val
        return yq

    # find 4 columns where augmented 4xd matrix has rank4; choose by trying combos greedily
    rowfull = np.vstack([A.astype(float), np.zeros((1, d))])
    rowfull[-1, obj_orbit] = 1.0
    solve_idx = None
    for comb in itertools.combinations(range(d), 4):
        sub = rowfull[:, comb]
        if abs(np.linalg.det(sub)) > 1e-9:
            solve_idx = list(comb)
            break
    res["solve_idx"] = solve_idx
    # Note: if obj_orbit must be in solve_idx to fix objective; if not, include it by search
    if obj_orbit not in solve_idx:
        for comb in itertools.combinations(range(d), 4):
            if obj_orbit not in comb:
                continue
            sub = rowfull[:, list(comb)]
            if abs(np.linalg.det(sub)) > 1e-9:
                solve_idx = list(comb)
                break

    def reconstruct_Y(yq):
        Yq = np.zeros((b, b), dtype=object)
        for i in range(b):
            for j in range(b):
                Yq[i, j] = Fraction(0)
        # need mapping pair -> orbit index
        orbidx = {}
        for oi, orb in enumerate(orbits):
            for uv in orb:
                orbidx[uv] = oi
        for i in range(b):
            for j in range(b):
                Yq[i, j] = yq[orbidx[(i, j)]]
        return Yq

    # scan D and delta for the best PD certificate (minimum U)
    best = None
    trs = [int(np.trace(M.astype(np.int64))) for M in Mi]
    res["trace_Mi"] = trs
    deltas = [Fraction(0), Fraction(1, 10**9), Fraction(3, 10**9), Fraction(1, 10**8), Fraction(1, 10**7),
              Fraction(1, 10**6), Fraction(1, 10**5), Fraction(1, 10**4), Fraction(1, 1000)]
    for D in [10**4, 10**5, 10**6, 10**7]:
        for target in [Fraction(3), Fraction(round(y0[obj_orbit] * D), D)]:
            yq = make_rational(D, target, solve_idx)
            if yq is None:
                continue
            Yq = reconstruct_Y(yq)
            Yf = np.array([[float(Yq[i, j]) for j in range(b)] for i in range(b)])
            evmin = float(np.linalg.eigvalsh((Yf + Yf.T) / 2).min())
            for dl in deltas:
                if evmin + float(dl) <= 1e-12:
                    continue
                Aq = [[Yq[i][j] + (dl if i == j else Fraction(0)) for j in range(b)] for i in range(b)]
                tldl = time.time()
                ok, info, piv = ldl_psd_fraction(Aq)
                if not ok:
                    continue
                obj = Yq[0][0] + dl
                resid_sum = sum(abs(dl * Fraction(tr)) for tr in trs)
                U = obj + resid_sum
                cand = {"D": D, "target_obj": str(target), "delta": str(dl),
                        "Y00_plus_delta": float(obj), "U_rational": str(U), "U_float": float(U),
                        "C_lower_from_U": float(Fraction(13) / (U * U)),
                        "exact_LDL_ok": ok, "ldl_seconds": round(time.time() - tldl, 2),
                        "min_eig_float": evmin}
                print("candidate", cand, flush=True)
                if best is None or Fraction(cand["U_rational"]) < Fraction(best["U_rational"]):
                    best = cand
                break  # smallest delta passing for this D/target
    res["rigorous_certificate"] = best
    if best:
        res["C_lower_certified"] = float(Fraction(13) / (Fraction(best["U_rational"]) ** 2))
    res["seconds_total"] = round(time.time() - t0, 2)
    (OUT / "02_rho2_cert.json").write_text(json.dumps(res, indent=2))
    print(json.dumps(res, indent=2))


if __name__ == "__main__":
    main()
