#!/usr/bin/env python3
"""Phase 6 / w4: independent verification of the rational rho2(Q) dual certificate,
Q^2 21-set, H3 C<=5/4 impossibility, and C5/G27 calibration.

This script does not import the solver/builder from 01; it rebuilds Q, translation
orbits and Fourier blocks from scratch, performs exact Fraction LDL^T PSD checks,
and exact interval arithmetic with certified cos/sin intervals.
"""
from __future__ import annotations

import itertools
import json
import math
import pathlib
import time
from fractions import Fraction

import numpy as np

import rigorous_trig

ROOT = pathlib.Path(__file__).resolve().parent.parent
CERT = ROOT / "outputs" / "rho2_dual_certificate.json"
OUT = ROOT / "outputs" / "verification.json"
OUT2 = ROOT / "outputs" / "theorem_and_calibration.json"
P = 7


def make_Q():
    S = set()
    for x1 in (-1, 0, 1):
        for x2 in (-1, 0, 1):
            for x3 in (-1, 0, 1):
                if (x1, x2, x3) != (0, 0, 0):
                    S.add(((x2 - 2 * x1) % 7, (x3 - 3 * x1) % 7))
    S = sorted(S)
    adj = [[0] * 49 for _ in range(49)]
    for a in range(7):
        for b in range(7):
            u = a * 7 + b
            for da, db in S:
                v = ((a + da) % 7) * 7 + ((b + db) % 7)
                if v != u:
                    adj[u][v] = 1
    return adj, S


def rebuild_blocks(adj):
    # all translations
    ts = [(x, y) for x in range(7) for y in range(7)]
    coords = [(x, y) for x in range(7) for y in range(7)]

    def tr(v, t):
        x, y = coords[v]
        return ((x + t[0]) % 7) * 7 + ((y + t[1]) % 7)

    # independent check
    def independent(S):
        S = tuple(S)
        for i in range(len(S)):
            for j in range(i + 1, len(S)):
                if adj[S[i]][S[j]]:
                    return False
        return True

    def canon(S):
        return min(tuple(sorted(tr(v, t) for v in S)) for t in ts)

    # orbits by k, inserting on the fly (different enumeration style from 01)
    orbit_by_k = {1: {}, 2: {}, 3: {}, 4: {}}
    for k in (1, 2, 3, 4):
        for c in itertools.combinations(range(49), k):
            if independent(c):
                cc = canon(c)
                orbit_by_k[k].setdefault(cc, None)
    counts = {k: len(orbit_by_k[k]) for k in (1, 2, 3, 4)}
    assert counts == {1: 1, 2: 11, 3: 28, 4: 15}, counts
    allkeys = sum((sorted(orbit_by_k[k]) for k in (1, 2, 3, 4)), [])
    var_id = {key: i for i, key in enumerate(allkeys)}
    single_key = sorted(orbit_by_k[1])[0]
    single_vid = var_id[single_key]
    reg_keys = [single_key] + sorted(orbit_by_k[2])
    basis_reps = [sorted(k) for k in reg_keys]
    trans_sets = [[tuple(sorted(tr(v, t) for v in rep)) for t in ts] for rep in basis_reps]

    # character pair reps
    pair_reps = []
    seen = set()
    for t in ts:
        if t == (0, 0) or t in seen:
            continue
        neg = ((-t[0]) % 7, (-t[1]) % 7)
        seen.add(t); seen.add(neg); pair_reps.append(t)
    assert len(pair_reps) == 24
    tlist = ts

    blocks = []

    def build_char(a, empty):
        d = 13 if empty else 12
        off = 1 if empty else 0
        # complex Fourier block coefficients stored via cos/sin exponent decomposition
        Ucos = np.zeros((d, d, 7), dtype=np.int32)
        Vsin = np.zeros((d, d, 7), dtype=np.int32)
        per_var = {}

        def vstore(v):
            if v not in per_var:
                per_var[v] = [np.zeros((d, d, 7), dtype=np.int32), np.zeros((d, d, 7), dtype=np.int32)]
            return per_var[v]

        for j in range(12):
            for k in range(12):
                for tid in range(49):
                    U = tuple(sorted(set(basis_reps[j]) | set(trans_sets[k][tid])))
                    if not U or not independent(U):
                        continue
                    m = (a[0] * tlist[tid][0] + a[1] * tlist[tid][1]) % 7
                    key = canon(U)
                    v = var_id[key]
                    jj, kk = j + off, k + off
                    pv = vstore(v)
                    pv[0][jj, kk, m] += 1
        if empty:
            # constant empty-empty and singleton-variable 7 entries
            Ucos[0, 0, 0] += 1
            # remove accidental empty in per_var? none; add singleton links
            # note: loop above only added real entries for nonempty unions
            for j in range(12):
                v = var_id[reg_keys[j]]
                pv = vstore(v)
                pv[0][0, j + 1, 0] += 7
                pv[0][j + 1, 0, 0] += 7
            R = (Ucos, Vsin)
            Cmap = {v: (pv[0], pv[1]) for v, pv in per_var.items()}
            return {"dim": d, "Rcos": R[0], "Rsin": R[1], "C": Cmap, "char": list(a)}
        Rcos = np.zeros((2 * d, 2 * d, 7), dtype=np.int32)
        Rsin = np.zeros_like(Rcos)
        Rcos[:d, :d] = Ucos; Rcos[d:, d:] = Ucos
        Rsin[:d, d:] = -Vsin; Rsin[d:, :d] = Vsin
        Cmap = {}
        for v, pv in per_var.items():
            uc, vs = pv
            cc = np.zeros((2 * d, 2 * d, 7), dtype=np.int32)
            ss = np.zeros_like(cc)
            cc[:d, :d] = uc; cc[d:, d:] = uc
            ss[:d, d:] = -vs; ss[d:, :d] = vs
            Cmap[v] = (cc, ss)
        return {"dim": 2 * d, "Rcos": Rcos, "Rsin": Rsin, "C": Cmap, "char": list(a)}

    blocks.append(build_char((0, 0), True))
    for a in pair_reps:
        blocks.append(build_char(a, False))
    return blocks, {"nvar": len(allkeys), "single_vid": single_vid, "pair_reps": pair_reps,
                    "orbit_counts": counts, "var_count": len(allkeys)}


def exact_ldl(num, shift, D):
    n = len(num)
    # exact rational LDL^T; returns min pivot and pass
    A = [[Fraction(int(num[i][j]) + (shift if i == j else 0), D) for j in range(n)] for i in range(n)]
    L = [[Fraction(0)] * n for _ in range(n)]
    piv = []
    for j in range(n):
        s = A[j][j] - sum(L[j][k] * L[j][k] * piv[k] for k in range(j))
        if s <= 0:
            return False, piv + [s]
        piv.append(s)
        L[j][j] = Fraction(1)
        for i in range(j + 1, n):
            t = A[i][j] - sum(L[i][k] * L[j][k] * piv[k] for k in range(j))
            L[i][j] = t / s
    return True, piv


def interval_trace(num, shift, alg, D, trig):
    dim = len(num)
    cosc = [Fraction(0)] * 7
    sinc = [Fraction(0)] * 7
    cosarr, sinarr = alg
    for k in range(7):
        c = 0
        s = 0
        for i in range(dim):
            for j in range(dim):
                zz = int(num[i][j]) + (shift if i == j else 0)
                if zz:
                    c += zz * int(cosarr[i, j, k])
                    s += zz * int(sinarr[i, j, k])
        cosc[k] = Fraction(c, D); sinc[k] = Fraction(s, D)
    lo = Fraction(0); hi = Fraction(0)
    for k in range(7):
        if cosc[k]:
            a, b = trig[k][0]
            if cosc[k] > 0:
                lo += cosc[k] * a; hi += cosc[k] * b
            else:
                lo += cosc[k] * b; hi += cosc[k] * a
        if sinc[k]:
            a, b = trig[k][1]
            if sinc[k] > 0:
                lo += sinc[k] * a; hi += sinc[k] * b
            else:
                lo += sinc[k] * b; hi += sinc[k] * a
    return lo, hi


def verify_21set(adj):
    path = (ROOT.parents[3] / "runs/phase3/pod_l_lower/members/c7-l-w1/outputs/q2_21set.json")
    with open(path) as f:
        d = json.load(f)
    pts = d["points"]
    enc = []
    for p in pts:
        u = p[0][0] * 7 + p[0][1]
        v = p[1][0] * 7 + p[1][1]
        enc.append(u * 49 + v)
    assert sorted(enc) == sorted(d["indices_Q2"])
    assert len(set(enc)) == 21
    conf = 0
    for i in range(21):
        for j in range(i + 1, 21):
            u, v = divmod(enc[i], 49); u2, v2 = divmod(enc[j], 49)
            e1 = (u == u2) or adj[u][u2] == 1
            e2 = (v == v2) or adj[v][v2] == 1
            if e1 and e2:
                conf += 1
    assert conf == 0
    return {"size": 21, "pairs_checked": 210, "conflicts": 0, "independent": True}


def calibration():
    # C5 alpha via simple MILP; G27 graph + alpha MILP
    from scipy.optimize import milp, LinearConstraint, Bounds
    from scipy.sparse import lil_matrix

    def alpha_milp(A):
        n = A.shape[0]
        rows = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j]]
        M = lil_matrix((len(rows), n), dtype=float)
        for r, (i, j) in enumerate(rows):
            M[r, i] = 1; M[r, j] = 1
        res = milp(c=-np.ones(n), integrality=np.ones(n), bounds=Bounds(0, 1),
                   constraints=LinearConstraint(M.tocsc(), -np.inf, np.ones(len(rows))))
        return int(round(-res.fun)), int(res.status)

    C5 = np.zeros((5, 5), dtype=int)
    for i in range(5):
        C5[i, (i + 1) % 5] = C5[(i + 1) % 5, i] = 1
    aC5, sC5 = alpha_milp(C5)
    # G27 = Haemers srg(27,10,1,5) complement Schlafli
    verts = [("a", i) for i in range(6)] + [("b", i) for i in range(6)] + [("c", (i, j)) for i in range(6) for j in range(i + 1, 6)]
    G = np.zeros((27, 27), dtype=int)
    for x, (t1, v1) in enumerate(verts):
        for y in range(x + 1, 27):
            t2, v2 = verts[y]
            adj = False
            if t1 == "a" and t2 == "b": adj = (v1 != v2)
            elif t1 in ("a", "b") and t2 == "c": adj = (v1 in v2)
            elif t1 == "c" and t2 == "c": adj = len(set(v1) & set(v2)) == 0
            if adj: G[x, y] = G[y, x] = 1
    aG, sG = alpha_milp(G)
    # theta G27 via SDP quickly (optional, numerical)
    import cvxpy as cp
    n = 27
    X = cp.Variable((n, n), PSD=True)
    cons = [cp.trace(X) == 1] + [X[i, j] == 0 for i in range(n) for j in range(i + 1, n) if G[i, j]]
    pr = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    try:
        pr.solve(solver="CLARABEL", verbose=False)
        thG = float(pr.value)
    except Exception:
        thG = None
    # H_f <=7 witness I-A rank over Q via float/numpy rank
    rk_IA = int(np.linalg.matrix_rank((np.eye(27) - G).astype(float)))
    return {"C5": {"alpha": aC5, "status": sC5, "rho2_exact_prior": 2, "alpha_C5_sq": 5,
                   "forced_C_lower": "5/4"},
            "G27": {"alpha": aG, "status": sG, "theta_sdp": thG,
                    "I_minus_A_rank_over_Q_numeric": rk_IA, "H_f_upper": 7}}


def main():
    t0 = time.time()
    with open(CERT) as f:
        cert = json.load(f)
    D = int(cert["denominator_D"]); shift = int(cert["diagonal_shift_integer"])
    Zs = cert["Z_numerators"]
    adj, S = make_Q()
    assert all(sum(adj[i]) == 26 for i in range(49))
    assert sum(sum(r) for r in adj) // 2 == 637
    blocks, meta = rebuild_blocks(adj)
    assert cert["block_dims"] == [b["dim"] for b in blocks]
    assert [b["char"] for b in blocks] == cert["block_chars"]
    print("blocks rebuilt; dims match; nvar", meta["nvar"], flush=True)

    # symmetry and exact PSD
    psd = []
    min_pivots = []
    for b, (num, blk) in enumerate(zip(Zs, blocks)):
        n = blk["dim"]
        assert len(num) == n and all(len(row) == n for row in num)
        for i in range(n):
            for j in range(n):
                assert num[i][j] == num[j][i], ("not symmetric", b, i, j)
        ok, piv = exact_ldl(num, shift, D)
        assert ok, ("exact LDL failed", b)
        psd.append({"block": b, "dim": n, "psd": True, "min_pivot": str(min(piv)),
                    "min_pivot_float": float(min(piv)),
                    "ldl_pivots": [str(x) for x in piv]})
        min_pivots.append(float(min(piv)))
    print("exact LDL PSD verified for", len(psd), "blocks", flush=True)

    trig = rigorous_trig.trig_intervals_7(den_round=10 ** 15)
    nvar = meta["nvar"]; single_vid = meta["single_vid"]
    cvec = [Fraction(49) if v == single_vid else Fraction(0) for v in range(nvar)]
    res_intervals = []
    for v in range(nvar):
        lo = cvec[v]; hi = cvec[v]
        for b, blk in enumerate(blocks):
            if v in blk["C"]:
                cc, ss = blk["C"][v]
                l, h = interval_trace(Zs[b], shift, (cc, ss), D, trig)
                lo += l; hi += h
        res_intervals.append((lo, hi))
    res_sum = sum(max(abs(lo), abs(hi)) for lo, hi in res_intervals)
    obj_lo = Fraction(0); obj_hi = Fraction(0)
    for b, blk in enumerate(blocks):
        l, h = interval_trace(Zs[b], shift, (blk["Rcos"], blk["Rsin"]), D, trig)
        obj_lo += l; obj_hi += h
    U_hi = obj_hi + res_sum
    print("verified dual obj interval", float(obj_lo), float(obj_hi), flush=True)
    print("residual bound", float(res_sum), "U_hi", float(U_hi), flush=True)
    assert float(U_hi) < 4.0987803
    # compare with certificate stored values
    cert_U = Fraction(cert["rho2_upper_interval_hi"])
    assert abs(float(cert_U - U_hi)) < 1e-9

    indep21 = verify_21set(adj)
    print("21-set verified", indep21, flush=True)
    cal = calibration()
    print("calibration", cal, flush=True)

    U_frac = U_hi
    fivefour_U2 = Fraction(5, 4) * U_frac * U_frac
    theorem = {
        "certificate": {"denominator_D": D, "diagonal_shift_integer": shift,
                        "blocks": len(blocks), "exact_psd_all_blocks": True,
                        "min_pivot_float": min(min_pivots),
                        "dual_objective_interval": [str(obj_lo), str(obj_hi)],
                        "residual_abs_sum_upper": str(res_sum),
                        "rho2_Q_upper": str(U_hi), "rho2_Q_upper_float": float(U_hi)},
        "bound_verification": {"target_threshold": 4.0987803,
                               "U_lt_threshold": bool(float(U_hi) < 4.0987803),
                               "margin_to_threshold": 4.0987803 - float(U_hi)},
        "H3_C_le_5_4_contradiction": {
            "chain": "21 <= alpha(Q^2) <= rho2(Q^2) <= C rho2(Q)^2 <= (5/4) U^2",
            "five_fourths_U_squared": str(fivefour_U2),
            "five_fourths_U_squared_float": float(fivefour_U2),
            "less_than_21": bool(fivefour_U2 < 21),
            "margin": str(Fraction(21) - fivefour_U2),
        },
        "Q2_21set": indep21,
        "calibration": cal,
        "note": "No finite-only Theta(C7) claim. H3 remains open; only C<=5/4 contradicted."
    }
    OUT.write_text(json.dumps({"certificate_check": psd, "trig_interval_check": {str(k): [[str(x) for x in trig[k][0]], [str(x) for x in trig[k][1]]] for k in range(7)},
                               "verified": True, "rho2_Q_upper": str(U_hi)}, indent=2) + "\n")
    OUT2.write_text(json.dumps(theorem, indent=2) + "\n")
    print("5/4 U^2 =", float(fivefour_U2), "<21?", fivefour_U2 < 21)
    print("wrote", OUT, OUT2, "sec", time.time() - t0)


if __name__ == "__main__":
    main()
