#!/usr/bin/env python3
"""Phase 6 / w4: independent Fourier-block Lasserre-2 SDP for Q, solve, extract
a rational dual certificate, and compute a certified upper bound on rho2(Q).

Writes outputs/rho2_dual_certificate.json containing denominator D and integer
numerator matrices Z_b (Z_b/D is the dual PSD matrix for each block).
"""
from __future__ import annotations

import itertools
import json
import math
import pathlib
import time
import warnings
from fractions import Fraction

import cvxpy as cp
import numpy as np

import rigorous_trig

ROOT = pathlib.Path(__file__).resolve().parent.parent
OUT = ROOT / "outputs" / "rho2_dual_certificate.json"
P = 7
D = 100000  # rational denominator


def build_Q():
    S = set()
    for x1 in (-1, 0, 1):
        for x2 in (-1, 0, 1):
            for x3 in (-1, 0, 1):
                if (x1, x2, x3) == (0, 0, 0):
                    continue
                S.add(((x2 - 2 * x1) % 7, (x3 - 3 * x1) % 7))
    S = sorted(S)
    A = np.zeros((49, 49), dtype=np.int8)
    for a in range(7):
        for b in range(7):
            u = a * 7 + b
            for da, db in S:
                v = ((a + da) % 7) * 7 + ((b + db) % 7)
                if v != u:
                    A[u, v] = 1
    return A, S


def build_alg_blocks(A):
    # translation maps
    tlist = list(itertools.product(range(P), repeat=2))
    vcoords = [(a, b) for a in range(P) for b in range(P)]
    trans_maps = []
    for t0, t1 in tlist:
        mp = []
        for a, b in vcoords:
            mp.append(((a + t0) % P) * P + ((b + t1) % P))
        trans_maps.append(mp)
    adjbits = [sum((1 << j) for j in range(49) if A[i, j]) for i in range(49)]

    def indep(tup):
        k = len(tup)
        for i in range(k):
            bi = adjbits[tup[i]]
            for j in range(i + 1, k):
                if (bi >> tup[j]) & 1:
                    return False
        return True

    def canon(S):
        best = None
        for mp in trans_maps:
            tt = tuple(sorted(mp[u] for u in S))
            if best is None or tt < best:
                best = tt
        return best

    orbits = {}
    counts = {}
    for k in range(1, 5):
        cnt = 0
        for comb in itertools.combinations(range(49), k):
            if not indep(comb):
                continue
            c = canon(comb)
            if c not in orbits:
                orbits[c] = tuple(comb)
                cnt += 1
        counts[k] = cnt
    assert counts == {1: 1, 2: 11, 3: 28, 4: 15}, counts
    var_keys = sorted(orbits, key=lambda x: (len(x), x))
    vid = {k: i for i, k in enumerate(var_keys)}
    nvar = len(var_keys)
    single_key = [k for k in var_keys if len(k) == 1][0]
    pair_keys = sorted([k for k in var_keys if len(k) == 2])
    regular_keys = [single_key] + pair_keys
    single_vid = vid[single_key]
    # representative bases: canonical keys themselves
    rep_basis = [list(k) for k in regular_keys]
    # translated representative sets per orbit k and tid
    trans_sets = []
    for rep in rep_basis:
        row = []
        for mp in trans_maps:
            row.append(tuple(sorted(mp[u] for u in rep)))
        trans_sets.append(row)

    # union lookup: val_reg[j][k][tid] -> None / ('const',) / ('var', vid)
    val_reg = [[[None for _ in range(49)] for _ in range(12)] for _ in range(12)]
    for j in range(12):
        rj = set(rep_basis[j])
        for k in range(12):
            for tid in range(49):
                U = tuple(sorted(rj | set(trans_sets[k][tid])))
                if len(U) == 0:
                    val_reg[j][k][tid] = ("const",)
                elif indep(U):
                    val_reg[j][k][tid] = ("var", vid[canon(U)])
                else:
                    val_reg[j][k][tid] = None

    pair_reps = []
    seen = set()
    for a in tlist:
        if a == (0, 0) or a in seen:
            continue
        neg = ((-a[0]) % P, (-a[1]) % P)
        seen.add(a); seen.add(neg); pair_reps.append(a)
    assert len(pair_reps) == 24
    ckeys = [(a, t) for a in tlist for t in tlist]  # not needed

    blocks = []

    def add_block(a_vec, use_empty):
        d = 13 if use_empty else 12
        off = 1 if use_empty else 0
        Ucos = np.zeros((d, d, 7), dtype=np.int32)
        Vsin = np.zeros((d, d, 7), dtype=np.int32)
        # variable-coefficient complex blocks: Ucos_v, Vsin_v
        Ucosv = {}
        Vsinv = {}

        def get_alg(v):
            if v not in Ucosv:
                Ucosv[v] = np.zeros((d, d, 7), dtype=np.int32)
                Vsinv[v] = np.zeros((d, d, 7), dtype=np.int32)
            return Ucosv[v], Vsinv[v]

        for j in range(12):
            for k in range(12):
                for tid in range(49):
                    val = val_reg[j][k][tid]
                    if val is None:
                        continue
                    t = tlist[tid]
                    m = (a_vec[0] * t[0] + a_vec[1] * t[1]) % P
                    jj = j + off; kk = k + off
                    if val[0] == "const":
                        Ucos[jj, kk, m] += 1
                    else:
                        v = val[1]
                        uc, vs = get_alg(v)
                        uc[jj, kk, m] += 1
        if use_empty:
            Ucos[0, 0, 0] += 1
            for j in range(12):
                v = vid[regular_keys[j]]
                uc, vs = get_alg(v)
                uc[0, j + 1, 0] += 7
                uc[j + 1, 0, 0] += 7
        # realify
        if use_empty:
            Rcos, Rsin = Ucos, Vsin
            Cmap = {v: (Ucosv[v], Vsinv[v]) for v in Ucosv}
            return {"dim": d, "Rcos": Rcos, "Rsin": Rsin, "C": Cmap, "char": a_vec}
        Rcos = np.zeros((2 * d, 2 * d, 7), dtype=np.int32)
        Rsin = np.zeros_like(Rcos)
        Rcos[:d, :d] = Ucos; Rcos[d:, d:] = Ucos
        Rsin[:d, d:] = -Vsin; Rsin[d:, :d] = Vsin
        Cmap = {}
        for v in Ucosv:
            uc = Ucosv[v]; vs = Vsinv[v]
            cc = np.zeros((2 * d, 2 * d, 7), dtype=np.int32)
            ss = np.zeros_like(cc)
            cc[:d, :d] = uc; cc[d:, d:] = uc
            ss[:d, d:] = -vs; ss[d:, :d] = vs
            Cmap[v] = (cc, ss)
        return {"dim": 2 * d, "Rcos": Rcos, "Rsin": Rsin, "C": Cmap, "char": a_vec}

    blocks.append(add_block((0, 0), True))
    for a in pair_reps:
        blocks.append(add_block(a, False))
    meta = {"var_keys": [list(k) for k in var_keys], "nvar": nvar, "single_vid": single_vid,
            "single_key": list(single_key), "pair_reps": [list(x) for x in pair_reps],
            "orbit_counts": counts, "block_dims": [b["dim"] for b in blocks]}
    return blocks, meta


def eval_real(cosarr, sinarr, cosf, sinf):
    return cosarr.astype(float).dot(cosf) + sinarr.astype(float).dot(sinf)


def interval_trace(num, alg, D, trig):
    """Exact interval enclosure of (1/D) * Tr(num * alg_matrix), where num int symmetric."""
    dim = num.shape[0]
    cos_coef = [Fraction(0) for _ in range(7)]
    sin_coef = [Fraction(0) for _ in range(7)]
    cosarr, sinarr = alg
    for k in range(7):
        # sum_{i,j} num[i,j] * coeff[i,j,k]
        cos_coef[k] = Fraction(int(np.sum(num * cosarr[:, :, k].astype(np.int64))), D)
        sin_coef[k] = Fraction(int(np.sum(num * sinarr[:, :, k].astype(np.int64))), D)
    lo = Fraction(0); hi = Fraction(0)
    for k in range(7):
        c = cos_coef[k]
        if c != 0:
            a, b = trig[k][0]
            if c > 0:
                lo += c * a; hi += c * b
            else:
                lo += c * b; hi += c * a
        s = sin_coef[k]
        if s != 0:
            a, b = trig[k][1]
            if s > 0:
                lo += s * a; hi += s * b
            else:
                lo += s * b; hi += s * a
    return lo, hi


def main():
    t0 = time.time()
    A, S = build_Q()
    print("building orbits/blocks...", flush=True)
    blocks, meta = build_alg_blocks(A)
    nvar = meta["nvar"]; single_vid = meta["single_vid"]
    trig = rigorous_trig.trig_intervals_7(den_round=10 ** 15)
    cosf = np.array([math.cos(2 * math.pi * k / 7) for k in range(7)])
    sinf = np.array([math.sin(2 * math.pi * k / 7) for k in range(7)])
    x = cp.Variable(nvar)
    cons = []
    for blk in blocks:
        R = eval_real(blk["Rcos"], blk["Rsin"], cosf, sinf)
        expr = cp.Constant(R)
        for v, (cc, ss) in blk["C"].items():
            expr = expr + cp.Constant(eval_real(cc, ss, cosf, sinf)) * x[v]
        cons.append(expr >> 0)
    objective = cp.Maximize(49 * x[single_vid])
    prob = cp.Problem(objective, cons)
    print("solving SDP...", flush=True)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        prob.solve(solver="CLARABEL", tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    print("solved", prob.value, prob.status, "sec", time.time() - t0, flush=True)
    Zs = [np.asarray(c.dual_value, dtype=float) for c in cons]
    assert all(Z is not None for Z in Zs)
    # sign and residual float
    cvec = np.zeros(nvar); cvec[single_vid] = 49.0
    def floats_eval(blk, arr):
        return eval_real(arr[0], arr[1], cosf, sinf)

    best_sign = None; best_info = None
    for sign in (1, -1):
        resid = cvec.copy()
        for b, blk in enumerate(blocks):
            Z = sign * ((Zs[b] + Zs[b].T) / 2.0)
            for v, (cc, ss) in blk["C"].items():
                resid[v] += float(np.sum(Z * floats_eval(blk, (cc, ss))))
        rsum = float(np.sum(np.abs(resid)))
        if best_info is None or rsum < best_info[0]:
            best_info = (rsum, sign, float(np.max(np.abs(resid))))
            best_sign = sign
    print("chosen dual sign", best_sign, "float rsum", best_info[0], "rmax", best_info[2], flush=True)
    # round and shift to rational positive definite
    nums = []
    for b, blk in enumerate(blocks):
        Z = best_sign * ((Zs[b] + Zs[b].T) / 2.0)
        num = np.rint(Z * D).astype(np.int64)
        num = np.triu(num) + np.triu(num, 1).T
        nums.append(num)
    # numeric eigenvalue shift
    shift = 0
    while True:
        mineig = 1e9
        for num in nums:
            M = (num + shift * np.eye(num.shape[0])) / D
            mineig = min(mineig, float(np.linalg.eigvalsh(M)[0]))
        if mineig > 1e-6:
            break
        shift += 1
    print("chosen integer diagonal shift", shift, "numeric min eig", mineig, flush=True)
    # exact rational LDL PSD verification
    from fractions import Fraction as F
    def exact_psd(num, shift):
        n = num.shape[0]
        A = [[F(int(num[i, j]) + (shift if i == j else 0), D) for j in range(n)] for i in range(n)]
        L = [[F(0) for _ in range(n)] for _ in range(n)]
        Dv = [F(0) for _ in range(n)]
        for j in range(n):
            s = A[j][j] - sum(L[j][k] * L[j][k] * Dv[k] for k in range(j))
            if s <= 0:
                return False, j, s
            Dv[j] = s
            L[j][j] = F(1)
            for i in range(j + 1, n):
                t = A[i][j] - sum(L[i][k] * L[j][k] * Dv[k] for k in range(j))
                L[i][j] = t / s
        return True, None, min(Dv)
    for b, num in enumerate(nums):
        ok, j, val = exact_psd(num, shift)
        print("exact LDL block", b, ok, j, float(val) if val is not None else None, flush=True)
        assert ok, ("not PSD", b, j)

    # rigorous interval residuals and objective
    cos_lo = []; etc = None
    resid_intervals = []
    cvecF = [Fraction(49) if v == single_vid else Fraction(0) for v in range(nvar)]
    for v in range(nvar):
        lo = cvecF[v]; hi = cvecF[v]
        for b, blk in enumerate(blocks):
            if v in blk["C"]:
                cc, ss = blk["C"][v]
                l, h = interval_trace(nums[b] + shift * np.eye(nums[b].shape[0]), (cc, ss), D, trig)
                lo += l; hi += h
        resid_intervals.append((lo, hi))
    res_abs_sum = sum(max(abs(lo), abs(hi)) for lo, hi in resid_intervals)
    # dual objective
    obj_lo = Fraction(0); obj_hi = Fraction(0)
    for b, blk in enumerate(blocks):
        l, h = interval_trace(nums[b] + shift * np.eye(nums[b].shape[0]), (blk["Rcos"], blk["Rsin"]), D, trig)
        obj_lo += l; obj_hi += h
    U_lo = obj_lo; U_hi = obj_hi + res_abs_sum
    print("dual obj interval", float(obj_lo), float(obj_hi), flush=True)
    print("residual abs sum upper", float(res_abs_sum), flush=True)
    print("UPPER BOUND rho2(Q) <=", float(U_hi), flush=True)
    assert float(U_hi) < 4.0987803, float(U_hi)
    # save certificate
    cert = {
        "description": "Rational dual certificate for Fourier-reduced Lasserre-2 SDP on Q",
        "denominator_D": D,
        "diagonal_shift_integer": shift,
        "block_order": ["trivial_13"] + [f"pair_{a[0]}_{a[1]}" for a in meta["pair_reps"]],
        "block_dims": meta["block_dims"],
        "block_chars": [list(b["char"]) for b in blocks],
        "Z_numerators": [num.tolist() for num in nums],
        "meta": {"var_keys": meta["var_keys"], "single_vid": single_vid,
                 "pair_reps": meta["pair_reps"], "orbit_counts": meta["orbit_counts"]},
        "numeric_primal": float(prob.value), "numeric_status": prob.status,
        "dual_objective_interval": [str(obj_lo), str(obj_hi)],
        "residual_abs_sum_upper": str(res_abs_sum),
        "residual_intervals": [[str(lo), str(hi)] for lo, hi in resid_intervals],
        "rho2_upper_interval_hi": str(U_hi),
        "rho2_upper_float": float(U_hi),
        "trig_interval_denominator": 10 ** 15,
    }
    OUT.write_text(json.dumps(cert, separators=(",", ":")) + "\n")
    print("wrote", OUT, "size", OUT.stat().st_size)


if __name__ == "__main__":
    main()
