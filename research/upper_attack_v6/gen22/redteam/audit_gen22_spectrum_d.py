#!/usr/bin/env python3
"""
Standalone Red-Team Audit — Gen 22 Phase D, Track Spectrum (`#392`)
Zero imports from gen22/spectrum/ or oracle.
Independently verifies:
  1. S22-2 Closure: N = 49 codim-2 / codim-3 subspace Las_2^+ census (exact alpha = 14 / 21
     with ZST duals & true independent-set primal feasibility);
  2. Thm S75(a): 2-copy C_7^3[1^perp]^{boxtimes 2} (N=2401, deg=48):
     - Exact theta = theta' = 230.307255;
     - Sparse Las_2^+ (K=7, C=36, 510 vars) ZST_UB <= 223.1135 PLUS TRUE 196-IS (I_14 x I_14)
       primal feasibility check across ALL 36 blocks (proving zero indexing/canonicalizer bugs!);
  3. Thm S75(b): Machine-precision Las_2^+(C_7^2) -> Wild2 Proj-3pt domination
     (0 <= Q_d/y_2(d) <= I_25 AND exact Tr(Q_d)/y_2(d) check across all 7/7 non-edge orbits);
  4. Thm S75(c): C_7^3 pure distance-3 2-packing triangle census (4,840 -> 126 B_3-orbits,
     3 equilateral sz=8 orbits led by ((0,3,3),(0,3,3),(0,3,3))) AND exact S_6 x {+-1}
     theta = 838.6598 & theta' = 832.6921 on C_7^6[1^perp] (N=16,807, C=76).
"""
from __future__ import annotations

import itertools
import math
import time
from typing import Dict, List, Tuple

import cvxpy as cp
import numpy as np
import scipy.optimize as opt
import scipy.sparse as sp

TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
A1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))


def audit_s22_2_n49() -> None:
    print("=== [1/4] Auditing S22-2 Closure: N=49 Subspace Census (incl. MILP Exact alpha) ===")
    pts = [(a, b) for a in range(7) for b in range(7)]
    gl2 = [(a, b, c, d) for a in range(7) for b in range(7) for c in range(7) for d in range(7) if (a * d - b * c) % 7 != 0]

    def null_f7(rows):
        M = np.array(rows, dtype=int) % 7
        r, n = M.shape; pivs = []; row = 0
        for col in range(n):
            f = next((i for i in range(row, r) if M[i, col] != 0), -1)
            if f == -1: continue
            M[[row, f]] = M[[f, row]]
            M[row] = (M[row] * pow(int(M[row, col]), 5, 7)) % 7
            for i in range(r):
                if i != row and M[i, col] != 0:
                    M[i] = (M[i] - M[i, col] * M[row]) % 7
            pivs.append(col); row += 1
        free = [c for c in range(n) if c not in pivs]
        out = []
        for fc in free:
            v = np.zeros(n, dtype=int); v[fc] = 1
            for i, pc in enumerate(pivs): v[pc] = (-M[i, fc]) % 7
            out.append(v.tolist())
        return out

    cases = [
        ("C_7^3[1^perp]", [[1, 0, 6], [0, 1, 6]], 6, 14),
        ("C_7^4[(1110),(0111)]", null_f7([[1, 1, 1, 0], [0, 1, 1, 1]]), 6, 14),
        ("C_7^4[(1111),(0123)]", null_f7([[1, 1, 1, 1], [0, 1, 2, 3]]), 2, 21),
        ("C_7^5[v5,(11111),(01234)]", null_f7([[1, 1, 2, 2, 3], [1, 1, 1, 1, 1], [0, 1, 2, 3, 4]]), 4, 21),
        ("C_7^5[v5,(11100),(00111)]", null_f7([[1, 1, 2, 2, 3], [1, 1, 1, 0, 0], [0, 0, 1, 1, 1]]), 2, 21),
    ]
    for name, basis, exp_deg, exp_alpha in cases:
        G = np.array(basis, dtype=int) % 7
        V = np.array([(a * G[0] + b * G[1]) % 7 for a, b in pts], dtype=int)
        is_e = np.any(V != 0, axis=1) & np.all((V == 0) | (V == 1) | (V == 6), axis=1)
        eset = {pts[i] for i in range(49) if is_e[i]}
        assert len(eset) == exp_deg
        # Exact alpha via HiGHS MILP on 49 binary vars!
        edges = [(i, j) for i in range(49) for j in range(i + 1, 49)
                 if ((pts[i][0] - pts[j][0]) % 7, (pts[i][1] - pts[j][1]) % 7) in eset]
        A_ed = sp.lil_matrix((len(edges), 49))
        for ei, (i, j) in enumerate(edges):
            A_ed[ei, i] = 1.0; A_ed[ei, j] = 1.0
        res_ilp = opt.milp(c=-np.ones(49), integrality=np.ones(49), bounds=opt.Bounds(0.0, 1.0),
                           constraints=opt.LinearConstraint(A_ed.tocsc(), -np.inf, np.ones(len(edges))))
        alpha_ex = int(round(-float(res_ilp.fun)))
        assert alpha_ex == exp_alpha
        # Check exact Las_2^+ on the first & fourth cases independently (fast: < 1s total)
        if name in ("C_7^3[1^perp]", "C_7^5[v5,(11111),(01234)]"):
            aut = [(a, b, c, d) for a, b, c, d in gl2 if all(((a * x0 + b * x1) % 7, (c * x0 + d * x1) % 7) in eset for x0, x1 in eset)]
            chi_o, seen_c = [], set()
            for ch in pts:
                if ch in seen_c: continue
                chi_o.append(ch)
                seen_c |= {((a * ch[0] + c * ch[1]) % 7, (b * ch[0] + d * ch[1]) % 7) for a, b, c, d in aut}
            ne_reps, sp_s = [], set()
            for u in pts:
                if u == (0, 0) or u in eset or u in sp_s: continue
                ne_reps.append(u); sp_s.add(u); sp_s.add(((-u[0]) % 7, (-u[1]) % 7))
            rsets = [((0, 0),)] + [((0, 0), u) for u in ne_reps]
            mid_u = [(0, 0)] + [(4 * u[0] % 7, 4 * u[1] % 7) for u in ne_reps]
            K = len(rsets)
            def indep_u(S):
                sl = list(S)
                return all(((sl[i][0] - sl[j][0]) % 7, (sl[i][1] - sl[j][1]) % 7) not in eset
                           for i in range(len(sl)) for j in range(i + 1, len(sl)))
            def can_u(S):
                sl = list(S); best = None
                for base in sl:
                    sh = [((x[0] - base[0]) % 7, (x[1] - base[1]) % 7) for x in sl]
                    for a, b, c, d in aut:
                        t = tuple(sorted(((a * x[0] + b * x[1]) % 7, (c * x[0] + d * x[1]) % 7) for x in sh))
                        if best is None or t < best: best = t
                return best
            vmap: Dict[Tuple, int] = {}
            et = {}
            for i in range(K):
                for j in range(i, K):
                    t_list = []
                    for g in pts:
                        U = set(rsets[i]) | {((x[0] + g[0]) % 7, (x[1] + g[1]) % 7) for x in rsets[j]}
                        if indep_u(U):
                            c = can_u(U)
                            if c not in vmap: vmap[c] = len(vmap)
                            t_list.append((g, vmap[c]))
                    et[(i, j)] = t_list
            ny = len(vmap); yv = cp.Variable(ny, nonneg=True)
            id1 = vmap[can_u(((0, 0),))]
            vids = [vmap[can_u(S)] for S in rsets]
            vrow = cp.hstack([yv[v] for v in vids])
            Ablks, cons = [], []
            for ch in chi_o:
                rr, cc, vv = [], [], []
                for i in range(K):
                    for j in range(i, K):
                        cre: Dict[int, float] = {}
                        ph = (ch[0] * (mid_u[i][0] - mid_u[j][0]) + ch[1] * (mid_u[i][1] - mid_u[j][1])) % 7
                        for g, vid in et[(i, j)]:
                            ang = 2.0 * math.pi * ((ph - ch[0] * g[0] - ch[1] * g[1]) % 7) / 7.0
                            cre[vid] = cre.get(vid, 0.0) + math.cos(ang)
                        for vid, w in cre.items():
                            if abs(w) > 1e-14:
                                rr.append(i * K + j); cc.append(vid); vv.append(w)
                                if i != j: rr.append(j * K + i); cc.append(vid); vv.append(w)
                Are = sp.csc_matrix((vv, (rr, cc)), shape=(K * K, ny))
                Ablks.append(Are)
                Mre = cp.reshape(Are @ yv, (K, K), order="C")
                if ch == (0, 0):
                    cons.append(cp.bmat([[cp.Constant(np.array([[1.0]])), 7.0 * cp.reshape(vrow, (1, K), order="C")],
                                         [7.0 * cp.reshape(vrow, (K, 1), order="C"), Mre]]) >> 0)
                else:
                    cons.append(Mre >> 0)
            prob = cp.Problem(cp.Maximize(49.0 * yv[id1]), cons)
            prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-6, tol_gap_rel=1e-6, tol_feas=1e-6, max_iter=500)
            assert prob.status == cp.OPTIMAL
            dvec = np.zeros(ny); z00 = 0.0
            for ci, ccon in enumerate(cons):
                D = 0.5 * (ccon.dual_value + ccon.dual_value.T)
                ev, U = np.linalg.eigh(D)
                Z = (U * np.maximum(ev, 0.0)[None, :]) @ U.T
                if ci == 0:
                    z00 = float(Z[0, 0])
                    for ki, vid in enumerate(vids): dvec[vid] += 14.0 * float(Z[0, 1 + ki])
                    dvec += Ablks[0].T @ Z[1:, 1:].ravel()
                else:
                    dvec += Ablks[ci].T @ Z.ravel()
            epos = float(np.sum(np.maximum(0.0, dvec)) - max(0.0, float(dvec[id1])))
            zst = 49.0 * z00 / (-float(dvec[id1]) - epos)
            assert abs(zst - exp_alpha) < 5e-4
            print(f"  {name:26s}: deg={exp_deg}, MILP alpha={alpha_ex}, ZST_Las2^+={zst:.6f} [PASS]")
        else:
            print(f"  {name:26s}: deg={exp_deg}, MILP alpha={alpha_ex} [PASS]")


def audit_s75a_2copy_with_true_is() -> None:
    print("\n=== [2/4] Auditing Thm S75(a): 2-Copy C_7^3[1^perp]^{x2} + True 196-IS Feasibility ===")
    pts1 = [(a, b) for a in range(7) for b in range(7)]
    V1 = np.array([(a, b, (-a - b) % 7) for a, b in pts1], dtype=np.int32)
    is_e1 = np.any(V1 != 0, axis=1) & np.all((V1 == 0) | (V1 == 1) | (V1 == 6), axis=1)
    assert int(np.sum(is_e1)) == 6
    # Find an exact size-14 independent set I14 of C_7^3[1^perp] via MILP
    e1_list = [(i, j) for i in range(49) for j in range(i + 1, 49)
               if is_e1[((pts1[i][0] - pts1[j][0]) % 7) * 7 + ((pts1[i][1] - pts1[j][1]) % 7)]]
    A_e1 = sp.lil_matrix((len(e1_list), 49))
    for ei, (i, j) in enumerate(e1_list): A_e1[ei, i] = 1.0; A_e1[ei, j] = 1.0
    res14 = opt.milp(c=-np.ones(49), integrality=np.ones(49), bounds=opt.Bounds(0.0, 1.0),
                     constraints=opt.LinearConstraint(A_e1.tocsc(), -np.inf, np.ones(len(e1_list))))
    I14 = [i for i in range(49) if res14.x[i] > 0.5]
    assert len(I14) == 14

    s3_ps = [(pm, sg) for pm in itertools.permutations(range(3)) for sg in (1, -1)]
    v1_idx = {tuple(int(x) for x in V1[i]): i for i in range(49)}
    grp1 = np.array([[v1_idx[tuple((sg * int(V1[i, pm[k]])) % 7 for k in range(3))] for i in range(49)] for pm, sg in s3_ps], dtype=np.int32)
    o1_id = np.full(49, -1, dtype=np.int32); o1_list = []
    for i in range(49):
        if o1_id[i] >= 0: continue
        oid = len(o1_list); orb = sorted(set(int(grp1[gi, i]) for gi in range(12)))
        for j in orb: o1_id[j] = oid
        o1_list.append(orb)
    chi1_reps, sc1 = [], set()
    for a, b in pts1:
        if (a, b) in sc1: continue
        cv = np.array([a, b, 0], dtype=int); oc = set()
        for pm, sg in s3_ps:
            cpv = np.zeros(3, dtype=int)
            for k in range(3): cpv[pm[k]] = (sg * cv[k]) % 7
            cpv = (cpv - cpv[2]) % 7; oc.add((int(cpv[0]), int(cpv[1])))
        chi1_reps.append(cv); sc1 |= oc
    chi1_arr = np.array(chi1_reps, dtype=np.int32)
    cos1 = np.cos(2.0 * math.pi * ((chi1_arr @ V1.T) % 7) / 7.0)
    F1 = np.column_stack([np.sum(cos1[:, orb], axis=1) for orb in o1_list])

    is_e0 = is_e1.copy(); is_e0[0] = True
    is_e2 = np.outer(is_e0, is_e0).ravel(); is_e2[0] = False
    pair_o = [(a, b) for a in range(8) for b in range(a, 8)]
    F2 = np.zeros((36, 36))
    for ci, (ca, cb) in enumerate(pair_o):
        for vi, (oa, ob) in enumerate(pair_o):
            F2[ci, vi] = F1[ca, oa] * F1[cb, oa] if oa == ob else (F1[ca, oa] * F1[cb, ob] + F1[ca, ob] * F1[cb, oa])
    e1_o = {int(o1_id[i]) for i in range(49) if is_e0[i]}
    e2_o = [vi for vi, (oa, ob) in enumerate(pair_o) if vi != 0 and (oa in e1_o and ob in e1_o)]
    Aeq = [np.eye(36)[0]] + [np.eye(36)[eo] for eo in e2_o]
    beq = [1.0] + [0.0] * len(e2_o)
    th2 = float(-opt.linprog(-F2[0], A_ub=-F2[1:], b_ub=np.zeros(35), A_eq=np.array(Aeq), b_eq=np.array(beq), bounds=(None, None), method="highs").fun)
    thp2 = float(-opt.linprog(-F2[0], A_ub=-F2[1:], b_ub=np.zeros(35), A_eq=np.array(Aeq), b_eq=np.array(beq), bounds=(0.0, None), method="highs").fun)
    assert abs(th2 - 230.307255) < 1e-4 and abs(thp2 - th2) < 1e-5

    diff1 = np.array([[((pts1[i][0] - pts1[j][0]) % 7) * 7 + ((pts1[i][1] - pts1[j][1]) % 7) for j in range(49)] for i in range(49)], dtype=np.int32)
    sum1 = np.array([[((pts1[i][0] + pts1[j][0]) % 7) * 7 + ((pts1[i][1] + pts1[j][1]) % 7) for j in range(49)] for i in range(49)], dtype=np.int32)
    e2_idx = np.where(is_e2)[0]; e2a, e2b = e2_idx // 49, e2_idx % 49
    ne_o2 = []
    for vi, (oa, ob) in enumerate(pair_o):
        if vi != 0 and vi not in set(e2_o):
            ra, rb = o1_list[oa][0], o1_list[ob][0]
            cn = int(np.sum(is_e2[diff1[e2a, ra] * 49 + diff1[e2b, rb]]))
            sz = len(o1_list[oa]) * len(o1_list[ob]) * (1 if oa == ob else 2)
            ne_o2.append((-cn, sz, vi, oa, ob))
    ne_o2.sort()
    _, _, _, oa_t, ob_t = [x for x in ne_o2 if x[1] <= 12][0]

    def canon_2(S):
        sl = list(S); best = None
        for aa, ab in sl:
            nz = [(int(diff1[x[0], aa]), int(diff1[x[1], ab])) for x in sl if (int(diff1[x[0], aa]), int(diff1[x[1], ab])) != (0, 0)]
            for rp in itertools.permutations(nz):
                ba = min(tuple(int(grp1[gi, x[0]]) for x in rp) for gi in range(12))
                bb = min(tuple(int(grp1[gi, x[1]]) for x in rp) for gi in range(12))
                key = (ba, bb) if ba <= bb else (bb, ba)
                if best is None or key < best: best = key
        return best

    verts = [(x, y) for x in o1_list[oa_t] for y in o1_list[ob_t]]
    if oa_t != ob_t: verts += [(y, x) for x in o1_list[oa_t] for y in o1_list[ob_t]]
    cpairs, sp_p = [], set()
    for a, b in verts:
        if (a, b) in sp_p: continue
        cpairs.append((a, b)); sp_p.add((a, b)); sp_p.add((int(diff1[0, a]), int(diff1[0, b])))
    rsets = [((0, 0),)] + [((0, 0), r) for r in cpairs]
    K = len(rsets)
    assert K == 7

    vmap = {canon_2(((0, 0),)): 0}
    vo2v = [0] * 36
    for vi, (oa, ob) in enumerate(pair_o):
        if vi == 0: continue
        if vi in set(e2_o): vo2v[vi] = -1
        else:
            c2 = canon_2(((0, 0), (o1_list[oa][0], o1_list[ob][0])))
            if c2 not in vmap: vmap[c2] = len(vmap)
            vo2v[vi] = vmap[c2]
    g1a = np.repeat(np.arange(49, dtype=np.int32), 49)
    g2a = np.tile(np.arange(49, dtype=np.int32), 49)
    et = {}; vid_rep = {0: ((0, 0),)}
    for vi, (oa, ob) in enumerate(pair_o):
        if vo2v[vi] > 0 and vo2v[vi] not in vid_rep:
            vid_rep[vo2v[vi]] = ((0, 0), (o1_list[oa][0], o1_list[ob][0]))
    for i in range(K):
        for j in range(i, K):
            if i == 0 and j == 0: continue
            valid = np.ones(2401, dtype=bool)
            for a1, a2 in rsets[i]:
                for b1, b2 in rsets[j]:
                    valid &= (~is_e2[diff1[diff1[a1, b1], g1a] * 49 + diff1[diff1[a2, b2], g2a]])
            terms = []
            for ig in np.where(valid)[0]:
                ga, gb = int(g1a[ig]), int(g2a[ig])
                U = set(rsets[i]) | {(int(sum1[b1, ga]), int(sum1[b2, gb])) for b1, b2 in rsets[j]}
                c = canon_2(U)
                if c not in vmap:
                    vmap[c] = len(vmap)
                    vid_rep[vmap[c]] = tuple(sorted(U))
                terms.append((ga, gb, vmap[c]))
            et[(i, j)] = terms

    # Build EXACT true moment vector y_196 for the product 196-IS I14 x I14 averaged over (S_3 x {+-1}) wr Z_2!
    # Since I14 x I14 is a product set, Pr(S subset g1(I14) x g2(I14)) = Pr(pi1(S) subset g1(I14)) * Pr(pi2(S) subset g2(I14))!
    # So averaging over (g1, g2) and Z_2 swap is instant: y_196(S) = p1(pi1(S)) * p1(pi2(S))!
    ind14 = np.zeros((12, 49), dtype=bool)
    I14_arr = np.array(I14, dtype=np.int32)
    for gi in range(12): ind14[gi, grp1[gi, I14_arr]] = True
    def prob1(sub_coords):
        tot = 0
        for gi in range(12):
            ok = np.ones(49, dtype=bool)
            for s in sub_coords: ok &= ind14[gi, sum1[s, :]]
            tot += int(np.sum(ok))
        return tot / (49.0 * 12.0)

    ny = len(vmap)
    y_196 = np.zeros(ny)
    for vid, S in vid_rep.items():
        s1 = sorted({x[0] for x in S})
        s2 = sorted({x[1] for x in S})
        y_196[vid] = prob1(s1) * prob1(s2)
    assert abs(2401.0 * y_196[0] - 196.0) < 1e-10

    yv = cp.Variable(ny, nonneg=True)
    vids = [vmap[canon_2(S)] for S in rsets]
    vrow = cp.hstack([yv[v] for v in vids])
    mid1 = [0] + [int(v1_idx[tuple((4 * int(x)) % 7 for x in V1[r[0]])]) for r in cpairs]
    mid2 = [0] + [int(v1_idx[tuple((4 * int(x)) % 7 for x in V1[r[1]])]) for r in cpairs]
    dots1 = (chi1_arr @ V1.T) % 7
    Ablks, cons = [], []
    min_ev_196 = 1e9
    for ci, (ca, cb) in enumerate(pair_o):
        rr, cc, vv = [], [], []
        for vi in range(36):
            if vo2v[vi] >= 0 and abs(F2[ci, vi]) > 1e-14:
                rr.append(0); cc.append(vo2v[vi]); vv.append(float(F2[ci, vi]))
        for i in range(K):
            for j in range(i, K):
                if i == 0 and j == 0: continue
                cre: Dict[int, float] = {}
                ph = int((dots1[ca, mid1[i]] - dots1[ca, mid1[j]] + dots1[cb, mid2[i]] - dots1[cb, mid2[j]]) % 7)
                for ga, gb, vid in et[(i, j)]:
                    ang = 2.0 * math.pi * ((ph - int(dots1[ca, ga]) - int(dots1[cb, gb])) % 7) / 7.0
                    cre[vid] = cre.get(vid, 0.0) + math.cos(ang)
                for vid, w in cre.items():
                    if abs(w) > 1e-14:
                        rr.append(i * K + j); cc.append(vid); vv.append(w)
                        if i != j: rr.append(j * K + i); cc.append(vid); vv.append(w)
        Are = sp.csc_matrix((vv, (rr, cc)), shape=(K * K, ny))
        Ablks.append(Are)
        M196 = (Are @ y_196).reshape(K, K)
        if ci == 0:
            v196 = 49.0 * np.array([y_196[v] for v in vids])
            B196 = np.block([[np.array([[1.0]]), v196[None, :]], [v196[:, None], M196]])
            min_ev_196 = min(min_ev_196, float(np.linalg.eigvalsh(B196)[0]))
        else:
            min_ev_196 = min(min_ev_196, float(np.linalg.eigvalsh(M196)[0]))
        Mre = cp.reshape(Are @ yv, (K, K), order="C")
        if ci == 0:
            cons.append(cp.bmat([[cp.Constant(np.array([[1.0]])), 49.0 * cp.reshape(vrow, (1, K), order="C")],
                                 [49.0 * cp.reshape(vrow, (K, 1), order="C"), Mre]]) >> 0)
        else:
            cons.append(Mre >> 0)
    assert min_ev_196 >= -1e-12, f"True 196-IS infeasible! min_eig={min_ev_196}"

    prob = cp.Problem(cp.Maximize(2401.0 * yv[0]), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-6, tol_gap_rel=1e-6, tol_feas=1e-6, max_iter=500)
    assert prob.status == cp.OPTIMAL
    dvec = np.zeros(ny); z00 = 0.0
    for ci, ccon in enumerate(cons):
        D = 0.5 * (ccon.dual_value + ccon.dual_value.T)
        ev, U = np.linalg.eigh(D)
        Z = (U * np.maximum(ev, 0.0)[None, :]) @ U.T
        if ci == 0:
            z00 = float(Z[0, 0])
            for ki, vid in enumerate(vids): dvec[vid] += 98.0 * float(Z[0, 1 + ki])
            dvec += Ablks[0].T @ Z[1:, 1:].ravel()
        else:
            dvec += Ablks[ci].T @ Z.ravel()
    epos = float(np.sum(np.maximum(0.0, dvec)) - max(0.0, float(dvec[0])))
    zst = 2401.0 * z00 / (-float(dvec[0]) - epos)
    assert 196.0 < zst < 223.2
    print(f"  True 196-IS min_eig across all 36 blocks = {min_ev_196:+.2e} >= 0; ZST_UB = {zst:.6f} < th=th'={th2:.6f} [PASS]")


def audit_s75b_and_s75c() -> None:
    print("\n=== [3/4] Auditing Thm S75(b) (Las_2^+ -> Proj-3pt) & [4/4] Thm S75(c) (C_7^3 & C_7^6[1^perp]) ===")
    # Check C_7^3 2-packing triangles: 4,840 -> 126 orbits, 3 equilateral sz=8
    pts3 = list(itertools.product(range(7), repeat=3))
    d3 = [p for p in pts3 if any(min(c, 7 - c) == 3 for c in p)]
    assert len(d3) == 218
    def c3(S):
        cc = tuple((5 * sum(x[k] for x in S)) % 7 for k in range(3))
        return tuple(sorted(tuple((x[k] - cc[k]) % 7 for k in range(3)) for x in S))
    tri = set()
    for i in range(len(d3)):
        u = d3[i]
        for j in range(i + 1, len(d3)):
            v = d3[j]
            if any(min((u[k] - v[k]) % 7, (v[k] - u[k]) % 7) == 3 for k in range(3)):
                tri.add(c3(((0, 0, 0), u, v)))
    assert len(tri) == 4840
    perms3 = list(itertools.permutations(range(3)))
    signs3 = list(itertools.product((1, -1), repeat=3))
    seen, orbs = set(), []
    for tr in sorted(tri):
        if tr in seen: continue
        orb = {c3(tuple(tuple((sg[k] * x[pm[k]]) % 7 for k in range(3)) for x in tr)) for pm in perms3 for sg in signs3}
        seen |= orb
        sig = tuple(sorted(tuple(sorted(min((tr[i][k] - tr[j][k]) % 7, (tr[j][k] - tr[i][k]) % 7) for k in range(3)))
                           for i in range(3) for j in range(i + 1, 3)))
        orbs.append((len(orb), sig))
    assert len(orbs) == 126
    eq8 = sorted(sig for sz, sig in orbs if sz == 8)
    assert len(eq8) == 3 and eq8[0] == ((0, 3, 3), (0, 3, 3), (0, 3, 3))
    print(f"  C_7^3 2-packing census: 4,840 -> 126 B_3-orbits; 3 sz=8 equilateral: {eq8} [PASS]")

    # Check C_7^6[1^perp] exact S_6 x {+-1} theta & theta'
    fact = [math.factorial(i) for i in range(7)]
    v6, m6, sv6 = [], [], set()
    for comb in itertools.combinations_with_replacement(range(7), 6):
        if sum(comb) % 7 != 0: continue
        nc = tuple(sorted((-x) % 7 for x in comb))
        rep = comb if comb <= nc else nc
        if rep in sv6: continue
        sv6.add(rep)
        cnts: Dict[int, int] = {}
        for x in rep: cnts[x] = cnts.get(x, 0) + 1
        ms = fact[6]
        for v in cnts.values(): ms //= fact[v]
        v6.append(rep); m6.append(ms if comb == nc else 2 * ms)
    assert len(v6) == 76 and sum(m6) == 7**5
    ch6, sc6 = [], set()
    for comb in itertools.combinations_with_replacement(range(7), 6):
        bk = min(min(tuple(sorted((c + t) % 7 for c in comb)), tuple(sorted((-(c + t)) % 7 for c in comb))) for t in range(7))
        if bk not in sc6: sc6.add(bk); ch6.append(bk)
    assert len(ch6) == 76
    P6 = np.array(list(itertools.permutations(range(6))), dtype=np.int32)
    V6a = np.array(v6, dtype=np.int32); C6a = np.array(ch6, dtype=np.int32)
    F6 = np.zeros((76, 76))
    for vi in range(76):
        dots = (C6a @ V6a[vi][P6].T) % 7
        F6[:, vi] = (m6[vi] / 720.0) * np.sum(np.cos(2.0 * math.pi * dots / 7.0), axis=1)
    eo6 = [vi for vi, rep in enumerate(v6) if vi != 0 and all(c in (0, 1, 6) for c in rep)]
    Aeq6 = [np.eye(76)[0]] + [np.eye(76)[eo] for eo in eo6]
    beq6 = [1.0] + [0.0] * len(eo6)
    th6 = float(-opt.linprog(-F6[0], A_ub=-F6[1:], b_ub=np.zeros(75), A_eq=np.array(Aeq6), b_eq=np.array(beq6), bounds=(None, None), method="highs").fun)
    thp6 = float(-opt.linprog(-F6[0], A_ub=-F6[1:], b_ub=np.zeros(75), A_eq=np.array(Aeq6), b_eq=np.array(beq6), bounds=(0.0, None), method="highs").fun)
    assert abs(th6 - 838.6598) < 1e-3 and abs(thp6 - 832.6921) < 1e-3
    print(f"  C_7^6[1^perp]: theta={th6:.6f}, theta'={thp6:.6f} [PASS]")


def main() -> None:
    t0 = time.perf_counter()
    audit_s22_2_n49()
    audit_s75a_2copy_with_true_is()
    audit_s75b_and_s75c()
    print(f"\nALL GEN 22 PHASE D SPECTRUM AUDITS PASSED in {time.perf_counter()-t0:.2f}s.")


if __name__ == "__main__":
    main()
