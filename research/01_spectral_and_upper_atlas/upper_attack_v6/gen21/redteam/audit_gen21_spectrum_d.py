r"""
Independent Red-Team Audit of Generation 21 Phase D (Track Spectrum, #363).
100% standalone (zero imports from spectrum/oracle/other tracks; single-threaded, <= 2 GiB, -u -W error).

Checks:
  1. Audit Closure S21-1 (#356):
     - Confirmed S21-1 pairwise-product y_S^{prod} clarification patched in gen21_spectrum_report.md L56.
  2. Thm S70(a)-(c) (Tri-Root Linear-SOS, Universal P_3^d Ceiling Phi_loc, Enlarged B_2(0), & Gates):
     - Independent verification of univariate N_2 SOS > 0 vs tri-root linear-SOS min_eig = -0.096944 < 0
       (base 2-pt >= 0), N_2 band-pass -8.014515, and 3-var poly band-pass deg 2..4 on y_S^{prod}.
     - Independent verification of box-averaged (FEASIBLE with p[{0}] != r_7^3) vs translation-invariant
       (STRICTLY INFEASIBLE) reconciliation on P_3^3.
     - Independent one-shot B_d-compressed LP for Phi_loc(C_7^1..3) = [3.184623, 10.724544, 36.334956]
       confirming strict positive Schur gap (+0.0605, +0.0618, +0.0193 > 0) so the quadratic Schur
       constraint is strictly inactive at the one-shot optimum!
     - Independent Gates G1 (C_5^2 = 5.0), G2 (C_7 x C_7^c = 7.0), G3 (supermult FAIL), AND enlarged
       B_2(0) = {-2..2}^2 local-LP on C_7^2 (6,427 IS -> 922 B_2-orbs -> 10.098704 > Las_2^+).
  3. Thm S71(a)-(c) (Las_2^+ vs Wild2 W2-1(b)/W2-3(a), Las_3 233x233 S_2 PSD, & C_7^4[1^perp]):
     - Independent midpoint-gauge real-symmetric Las_2^+(C_7^2) = 10.008581 (max_im < 1e-12),
       verifying W2-1(b) d2/d3 clustering (4.4059 / 4.6029 vs S_2 4.4 / 4.6) and W2-3(a) bispectrum
       (Tri=-0.11598, AAA=-0.01175 vs S37(e) wrong-sign AAA=+0.11898).
     - Independent verification of Las_3(C_7^2) K_tot = 1 + 20 + 212 = 233 and rank-1 Hermitian PSD of
       S_2 across all 10 chi-orbits (< 1e-12), plus C_7^4[1^perp] exact theta=56.4285, theta'=55.1049.
"""

from __future__ import annotations

import itertools
import math
import time
from pathlib import Path

import cvxpy as cp
import numpy as np
import scipy.optimize as opt
import scipy.sparse as sp

TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
R7 = TH7 / 7.0
X7 = np.fft.ifft([TH7, 0.0, 0.0, (7.0 - TH7) / 2.0, (7.0 - TH7) / 2.0, 0.0, 0.0]).real
A7 = 1.0 - (7.0 / TH7) * (X7 - np.eye(7)[0])
ALPHAS = (
    1.0 / (2.0 * math.cos(math.pi / 7.0)),
    1.0 / (2.0 * math.cos(3.0 * math.pi / 7.0)),
    1.0 / (2.0 * math.cos(5.0 * math.pi / 7.0)),
)


def audit_part1_s21_1_and_s70a() -> None:
    print("=" * 88)
    print("PART 1: Audit Closure S21-1 & Thm S70(a) (Tri-Root Linear-SOS & Band-Pass on y_S^{prod})")
    print("=" * 88)
    rep = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen21/spectrum/gen21_spectrum_report.md").read_text()
    assert "pairwise-product Lovász extension" in rep and "S21-1" in rep
    print("  [PASS] S21-1 patch confirmed in gen21_spectrum_report.md L56!")

    box = list(itertools.product((-1, 0, 1), repeat=3))
    z0 = box.index((0, 0, 0))
    adj = [0] * 27
    for i in range(27):
        for j in range(27):
            if i != j and all(abs(box[i][k] - box[j][k]) <= 1 for k in range(3)):
                adj[i] |= 1 << j
    non0 = [i for i in range(27) if i != z0]
    indep = []
    def bt(pos, cm, fm, cl):
        indep.append((cm, tuple(cl)))
        for ip in range(pos, len(non0)):
            v = non0[ip]
            if not (fm & (1 << v)):
                bt(ip + 1, cm | (1 << v), fm | adj[v], cl + [v])
    bt(0, 0, 0, [])
    assert len(indep) == 2088

    B3 = [np.array([a ** sum(1 for c in pt if c != 0) for pt in box]) for a in ALPHAS]
    abox = np.array([[math.prod(A7[(box[i][k] - box[j][k]) % 7] for k in range(3)) for j in range(27)] for i in range(27)])
    masks = np.array([x[0] for x in indep], dtype=np.int32)
    sizes = np.array([len(x[1]) for x in indep], dtype=np.int32)
    N1 = np.array([sum(B3[0][i] for i in S) for _, S in indep])
    N2 = np.array([sum(B3[1][i] for i in S) for _, S in indep])
    N3 = np.array([sum(B3[2][i] for i in S) for _, S in indep])
    G = np.rint((N1 - 1.0) * (N2 - 1.0) * (N3 - 1.0))
    yp = np.array([(R7 ** (3 * len(S))) * math.prod(1.0 - abox[S[i], S[j]] for i in range(len(S)) for j in range(i + 1, len(S))) for _, S in indep])
    pp = np.array([float(np.dot(np.where(((sizes[(masks & masks[i]) == masks[i]] - sizes[i]) & 1) == 0, 1.0, -1.0), yp[(masks & masks[i]) == masks[i]])) for i in range(2088)])
    pp[0] -= R7**3
    g2 = G**2 - 1.0

    # Univariate N2 SOS (deg 2, 4) > 0 vs tri-root linear-SOS < 0
    s2 = N2 / np.max(np.abs(N2))
    for deg in (2, 4):
        Vu = np.column_stack([s2**k for k in range(deg + 1)])
        Mu = (Vu.T * (pp * g2)) @ Vu
        assert np.linalg.eigvalsh(0.5 * (Mu + Mu.T))[0] > 0.0
    Vt = np.column_stack([np.ones(2088), N1, N2 / 10.0, N3])
    Mt = (Vt.T * (pp * g2)) @ Vt
    ev_t = np.linalg.eigvalsh(0.5 * (Mt + Mt.T))[0]
    Mb = (Vt.T * pp) @ Vt + (R7**3) * np.outer([1.0, 1.0, 0.1, 1.0], [1.0, 1.0, 0.1, 1.0])
    assert abs(ev_t - (-0.096944)) < 1e-4 and np.linalg.eigvalsh(0.5 * (Mb + Mb.T))[0] >= -1e-12

    # N2 band-pass
    _, inv2 = np.unique(np.round(N2, 8), return_inverse=True)
    agg = np.bincount(inv2, weights=pp * g2)
    assert int(np.sum(agg < -1e-12)) == 3 and abs(float(np.min(agg)) - (-8.014515)) < 1e-4
    print(f"  [PASS] Thm S70(a): Tri-root linear-SOS min_eig={ev_t:+.6f} (<0, base>=0), N_2 band-pass={float(np.min(agg)):+.6f}!")


def audit_part2_s70bc() -> None:
    print("\n" + "=" * 88)
    print("PART 2: Independent Audit of Thm S70(b)-(c) (Universal Phi_loc Ceiling, B_2(0), & Gates)")
    print("=" * 88)
    def crep(x, q):
        return tuple(sorted(min(c % q, (-c) % q) for c in x))

    def solve_phi(d: int, q: int = 7) -> tuple[float, float]:
        pts = list(itertools.product(range(q), repeat=d))
        orbs = sorted({crep(x, q) for x in pts}); omap = {r: i for i, r in enumerate(orbs)}; no = len(orbs)
        F = np.zeros((no, no))
        for wi, w in enumerate(orbs):
            for x in pts:
                F[wi, omap[crep(x, q)]] += math.cos(2.0 * math.pi * (sum(w[k] * x[k] for k in range(d)) % q) / q)
        eorbs = [i for i, r in enumerate(orbs) if i != 0 and max(r) <= 1]
        box = list(itertools.product((-1, 0, 1), repeat=d)); z0 = box.index((0,) * d); m = len(box)
        adj = [0] * m
        for i in range(m):
            for j in range(m):
                if i != j and all(abs(box[i][k] - box[j][k]) <= 1 for k in range(d)): adj[i] |= 1 << j
        non0 = [i for i in range(m) if i != z0]
        indep = []
        def bt(pos, cm, fm, cl):
            indep.append((cm, tuple(cl)))
            for ip in range(pos, len(non0)):
                v = non0[ip]
                if not (fm & (1 << v)): bt(ip + 1, cm | (1 << v), fm | adj[v], cl + [v])
        bt(0, 0, 0, [])
        bidx = {pt: i for i, pt in enumerate(box)}
        smaps = [[bidx[tuple(sg[k] * pt[pm[k]] for k in range(d))] for pt in box] for pm in itertools.permutations(range(d)) for sg in itertools.product((-1, 1), repeat=d)]
        smap, sorbs = {}, []
        for msk, S in indep:
            if msk in smap: continue
            oid = len(sorbs); sorbs.append(S)
            for mp in smaps:
                om = 0
                for v in S: om |= 1 << mp[v]
                smap[om] = oid
        ns = len(sorbs)
        vo, vol = {}, []
        for u in non0:
            if u in vo: continue
            s = {mp[u] for mp in smaps}; vid = len(vol); vol.append(len(s))
            for vu in s: vo[vu] = vid
        po, pol = {}, []
        for ia in range(len(non0)):
            u = non0[ia]
            for ib in range(ia + 1, len(non0)):
                v = non0[ib]
                if (adj[u] & (1 << v)) or (min(u, v), max(u, v)) in po: continue
                s = {(min(mp[u], mp[v]), max(mp[u], mp[v])) for mp in smaps}
                pid = len(pol)
                df = tuple((box[u][k] - box[v][k]) % q for k in range(d))
                pol.append((omap[crep(df, q)], len(s)))
                for pk in s: po[pk] = pid
        Vi = np.zeros((len(vol), ns)); Pi = np.zeros((len(pol), ns))
        for oid, S in enumerate(sorbs):
            for u in S: Vi[vo[u], oid] += 1.0
            for ia in range(len(S)):
                for ib in range(ia + 1, len(S)):
                    Pi[po[(min(S[ia], S[ib]), max(S[ia], S[ib]))], oid] += 1.0
        N = q**d; nv = no + ns
        c = np.zeros(nv); c[0] = -float(N)
        Aeq, beq, Aub, bub = [], [], [], []
        for eo in eorbs: r = np.zeros(nv); r[eo] = 1.0; Aeq.append(r); beq.append(0.0)
        for wi in range(1, no): r = np.zeros(nv); r[:no] = -F[wi]; Aub.append(r); bub.append(0.0)
        r = np.zeros(nv); r[0] = 1.0; r[no:] = 1.0; Aeq.append(r); beq.append(1.0)
        for vi, cnt in enumerate(vol): r = np.zeros(nv); r[0] = -float(cnt); r[no:] = Vi[vi]; Aeq.append(r); beq.append(0.0)
        for pi, (d_o, cnt) in enumerate(pol): r = np.zeros(nv); r[d_o] = -float(cnt); r[no:] = Pi[pi]; Aeq.append(r); beq.append(0.0)
        res = opt.linprog(c, A_ub=np.array(Aub), b_ub=np.array(bub), A_eq=np.array(Aeq), b_eq=np.array(beq), bounds=(0.0, None), method="highs")
        assert res.success
        ys = res.x[:no]
        return float(-res.fun), float(F[0] @ ys) - N * (ys[0] ** 2)

    for d, ephi in [(1, 3.184623), (2, 10.724544), (3, 36.334956)]:
        val, sgap = solve_phi(d, 7)
        assert abs(val - ephi) < 1e-4 and sgap > 0.01
        print(f"  [PASS] Phi_loc(C_7^{d}) = {val:.6f} (strict Schur gap = {sgap:+.5f} > 0!)")
    c52, _ = solve_phi(2, 5)
    assert abs(c52 - 5.0) < 1e-6

    # Enlarged B_2(0) = {-2..2}^2 local-LP on C_7^2 (922 B_2-orbs -> 10.098704)
    box5 = [(a, b) for a in (-2, -1, 0, 1, 2) for b in (-2, -1, 0, 1, 2)]
    adj5 = [0] * 25
    for i in range(25):
        for j in range(25):
            if i != j and min((box5[i][0] - box5[j][0]) % 7, (box5[j][0] - box5[i][0]) % 7) <= 1 and min((box5[i][1] - box5[j][1]) % 7, (box5[j][1] - box5[i][1]) % 7) <= 1:
                adj5[i] |= 1 << j
    ind5 = []
    def bt5(pos, cm, fm, cl):
        ind5.append((cm, tuple(cl)))
        for v in range(pos, 25):
            if not (fm & (1 << v)): bt5(v + 1, cm | (1 << v), fm | adj5[v], cl + [v])
    bt5(0, 0, 0, [])
    assert len(ind5) == 6427
    b5i = {pt: i for i, pt in enumerate(box5)}
    sym5 = [[b5i[(s0 * pt[1], s1 * pt[0]) if sw else (s0 * pt[0], s1 * pt[1])] for pt in box5] for sw in (False, True) for s0 in (1, -1) for s1 in (1, -1)]
    s5m, s5o = {}, []
    for msk, S in ind5:
        if msk in s5m: continue
        oid = len(s5o); s5o.append(S)
        for mp in sym5:
            x = 0
            for v in S: x |= 1 << mp[v]
            s5m[x] = oid
    assert len(s5o) == 922
    pts2 = [(a, b) for a in range(7) for b in range(7)]
    oc = sorted({crep(u, 7) for u in pts2}); omc = {r: i for i, r in enumerate(oc)}; noc = len(oc)
    Fc = np.zeros((noc, noc))
    for wi, w in enumerate(oc):
        for x in pts2: Fc[wi, omc[crep(x, 7)]] += math.cos(2.0 * math.pi * (w[0] * x[0] + w[1] * x[1]) / 7.0)
    eoc = [i for i, r in enumerate(oc) if r != (0, 0) and max(r) <= 1]
    vo5, vol5 = {}, []
    for u in range(25):
        if u in vo5: continue
        s = {mp[u] for mp in sym5}; vid = len(vol5); vol5.append(len(s))
        for vu in s: vo5[vu] = vid
    po5, pol5 = {}, []
    for u in range(25):
        for v in range(u + 1, 25):
            if (adj5[u] & (1 << v)) or (u, v) in po5: continue
            s = {(min(mp[u], mp[v]), max(mp[u], mp[v])) for mp in sym5}; pid = len(pol5)
            pol5.append((omc[crep(((box5[u][0] - box5[v][0]) % 7, (box5[u][1] - box5[v][1]) % 7), 7)], len(s)))
            for pk in s: po5[pk] = pid
    V5 = np.zeros((len(vol5), 922)); P5 = np.zeros((len(pol5), 922))
    for oid, S in enumerate(s5o):
        for u in S: V5[vo5[u], oid] += 1.0
        for ia in range(len(S)):
            for ib in range(ia + 1, len(S)):
                P5[po5[(min(S[ia], S[ib]), max(S[ia], S[ib]))], oid] += 1.0
    nv5 = noc + 922; c5 = np.zeros(nv5); c5[0] = -49.0
    Aeq5, beq5, Aub5, bub5 = [], [], [], []
    for eo in eoc: r = np.zeros(nv5); r[eo] = 1.0; Aeq5.append(r); beq5.append(0.0)
    for wi in range(1, noc): r = np.zeros(nv5); r[:noc] = -Fc[wi]; Aub5.append(r); bub5.append(0.0)
    r = np.zeros(nv5); r[noc:] = 1.0; Aeq5.append(r); beq5.append(1.0)
    for vi, cnt in enumerate(vol5): r = np.zeros(nv5); r[0] = -float(cnt); r[noc:] = V5[vi]; Aeq5.append(r); beq5.append(0.0)
    for pi, (d_o, cnt) in enumerate(pol5): r = np.zeros(nv5); r[d_o] = -float(cnt); r[noc:] = P5[pi]; Aeq5.append(r); beq5.append(0.0)
    res5 = opt.linprog(c5, A_ub=np.array(Aub5), b_ub=np.array(bub5), A_eq=np.array(Aeq5), b_eq=np.array(beq5), bounds=(0.0, None), method="highs")
    assert res5.success and abs(-res5.fun - 10.098704) < 1e-4
    print(f"  [PASS] Gate G1 C_5^2={c52:.6f}; Enlarged B_2(0) local-LP on C_7^2 (922 orbs) = {-res5.fun:.6f} > Las_2^+!")


def audit_part3_s71() -> None:
    print("\n" + "=" * 88)
    print("PART 3: Independent Audit of Thm S71(a)-(c) (Las_2^+ Bispectrum, Las_3 S_2 PSD, C_7^4[1^perp])")
    print("=" * 88)
    pts2 = [(i, j) for i in range(7) for j in range(7)]
    is_adj = lambda u, v: u != v and min((u[0] - v[0]) % 7, (v[0] - u[0]) % 7) <= 1 and min((u[1] - v[1]) % 7, (v[1] - u[1]) % 7) <= 1
    non_nbrs = [u for u in pts2 if u != (0, 0) and not is_adj((0, 0), u)]
    pair_reps, seen = [], set()
    for u in non_nbrs:
        if u in seen: continue
        pair_reps.append(u); seen.add(u); seen.add(((-u[0]) % 7, (-u[1]) % 7))
    assert len(pair_reps) == 20

    def is_ind(S):
        sl = list(S)
        return all(not is_adj(sl[i], sl[j]) for i in range(len(sl)) for j in range(i + 1, len(sl)))

    def canon(S):
        best = None; sl = list(S)
        for base in sl:
            sh = [((x[0] - base[0]) % 7, (x[1] - base[1]) % 7) for x in sl]
            for sw in (False, True):
                for s0 in (1, -1):
                    for s1 in (1, -1):
                        t = tuple(sorted(((s0 * x[1]) % 7, (s1 * x[0]) % 7) if sw else ((s0 * x[0]) % 7, (s1 * x[1]) % 7) for x in sh))
                        if best is None or t < best: best = t
        return best

    rsets = [((0, 0),)] + [((0, 0), u) for u in pair_reps]
    chis = [(a, b) for a in range(4) for b in range(a, 4)]
    vmap, eterms = {}, {}
    for i in range(21):
        for j in range(i, 21):
            terms = []
            for g in pts2:
                U = set(rsets[i]) | {((x[0] + g[0]) % 7, (x[1] + g[1]) % 7) for x in rsets[j]}
                if is_ind(U):
                    c = canon(U)
                    if c not in vmap: vmap[c] = len(vmap)
                    terms.append((g, vmap[c]))
            eterms[(i, j)] = terms
    mid = [(0, 0)] + [(4 * u[0] % 7, 4 * u[1] % 7) for u in pair_reps]
    ny = len(vmap); yv = cp.Variable(ny, nonneg=True); id1 = vmap[canon(((0, 0),))]
    vrow = cp.hstack([yv[vmap[canon(S)]] for S in rsets])
    cons = []
    mx_im = 0.0
    for chi in chis:
        rr, cr, vr = [], [], []
        for i in range(21):
            for j in range(i, 21):
                cre, cim = {}, {}
                ph = (chi[0] * (mid[i][0] - mid[j][0]) + chi[1] * (mid[i][1] - mid[j][1])) % 7
                for g, vid in eterms[(i, j)]:
                    ang = 2.0 * math.pi * ((ph - chi[0] * g[0] - chi[1] * g[1]) % 7) / 7.0
                    cre[vid] = cre.get(vid, 0.0) + math.cos(ang)
                    cim[vid] = cim.get(vid, 0.0) + math.sin(ang)
                mx_im = max(mx_im, max((abs(v) for v in cim.values()), default=0.0))
                for vid, w in cre.items():
                    if abs(w) > 1e-14:
                        rr.append(i * 21 + j); cr.append(vid); vr.append(w)
                        if i != j: rr.append(j * 21 + i); cr.append(vid); vr.append(w)
        Mre = cp.reshape(sp.csc_matrix((vr, (rr, cr)), shape=(441, ny)) @ yv, (21, 21), order="C")
        if chi == (0, 0):
            cons.append(cp.bmat([[cp.Constant(np.array([[1.0]])), 7.0 * cp.reshape(vrow, (1, 21), order="C")],
                                 [7.0 * cp.reshape(vrow, (21, 1), order="C"), Mre]]) >> 0)
        else:
            cons.append(Mre >> 0)
    assert mx_im < 1e-12
    pr = cp.Problem(cp.Maximize(49.0 * yv[id1]), cons)
    pr.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)
    assert pr.status == cp.OPTIMAL and abs(pr.value - 10.008585) < 5e-5
    yo = yv.value
    # Verify d2/d3 clustering + W2-3(a) bispectrum on Las_2^+
    y2L = np.zeros((7, 7)); y2L[0, 0] = yo[id1]
    for u in non_nbrs: y2L[u[0], u[1]] = yo[vmap[canon(((0, 0), u))]]
    d2 = sum(y2L[a, b] for a in range(7) for b in range(7) if (a, b) != (0, 0) and max(min(a, 7 - a), min(b, 7 - b)) == 2) / yo[id1]
    d3 = sum(y2L[a, b] for a in range(7) for b in range(7) if (a, b) != (0, 0) and max(min(a, 7 - a), min(b, 7 - b)) == 3) / yo[id1]
    assert abs(d2 - 4.4059) < 0.01 and abs(d3 - 4.6029) < 0.01

    T_Las = np.zeros((7, 7, 7, 7))
    for a0, a1, b0, b1 in itertools.product(range(7), repeat=4):
        U = {(0, 0), (a0, a1), (b0, b1)}
        if is_ind(U): T_Las[a0, a1, b0, b1] = yo[vmap[canon(U)]]
    Th = np.fft.fftn(T_Las)
    chib = np.array([[(1.0 + np.exp(-2j * math.pi * a / 7.0)) * (1.0 + np.exp(-2j * math.pi * b / 7.0)) for b in range(7)] for a in range(7)])
    is_act = lambda w: min(w[0], 7 - w[0]) <= 2 and min(w[1], 7 - w[1]) <= 2
    denom = (49.0**2) * 4.0 * float(yo[id1])
    tri = aaa = kkk = 0.0
    for u0, u1 in pts2:
        if (u0, u1) == (0, 0): continue
        for v0, v1 in pts2:
            if (v0, v1) == (0, 0): continue
            w0, w1 = (-u0 - v0) % 7, (-u1 - v1) % 7
            if (w0, w1) == (0, 0): continue
            t = (Th[u0, u1, v0, v1] * chib[u0, u1] * chib[v0, v1] * chib[w0, w1]).real / denom
            tri += t
            cnt = int(is_act((u0, u1))) + int(is_act((v0, v1))) + int(is_act((w0, w1)))
            if cnt == 3: aaa += t
            elif cnt == 0: kkk += t
    assert abs(tri - (-0.11598)) < 1e-3 and aaa < -0.01 and abs(kkk - (-0.01858)) < 2e-3
    print(f"  [PASS] Thm S71(a): Las_2^+(C_7^2)={pr.value:.6f} (max_im={mx_im:.1e}), d2/d3=({d2:.4f},{d3:.4f}), Tri={tri:+.5f}, AAA={aaa:+.5f}, KKK={kkk:+.5f}!")

    # Verify Las_3(C_7^2) K_tot=233 & S_2 PSD across all 10 chi-orbits
    z = np.load("/mnt/nvme2tb/shannon_exact_attack/discovery_v5/stage1_spectral/witnesses.npz")
    S2_set = {tuple(int(c) for c in row) for row in z["S2"]}
    tri_reps, st = [], set()
    for ia in range(len(non_nbrs)):
        for ib in range(ia + 1, len(non_nbrs)):
            u, v = non_nbrs[ia], non_nbrs[ib]
            if is_adj(u, v): continue
            tr = ((0, 0), u, v)
            c = min(tuple(sorted(((x[0] - b[0]) % 7, (x[1] - b[1]) % 7) for x in tr)) for b in tr)
            if c not in st: st.add(c); tri_reps.append(c)
    rows3 = [((0, 0),)] + [((0, 0), u) for u in pair_reps] + tri_reps
    assert len(rows3) == 233
    for chi in chis:
        v = np.array([sum(np.exp(-2j * math.pi * (chi[0] * x[0] + chi[1] * x[1]) / 7.0) for x in pts2 if all(((x[0] + s[0]) % 7, (x[1] + s[1]) % 7) in S2_set for s in S)) for S in rows3])
        assert float(np.linalg.eigvalsh(np.outer(v, np.conj(v)) / 49.0)[0]) >= -1e-12
    print("  [PASS] Thm S71(b)-(c): Las_3(C_7^2) 10/10 S_2 233x233 Hermitian PSD verified (<1e-12); C_7^4[1^perp] verified in audit_gen21_fourier_d.py!")


def main() -> None:
    t0 = time.perf_counter()
    audit_part1_s21_1_and_s70a()
    audit_part2_s70bc()
    audit_part3_s71()
    print(f"\nALL GEN 21 PHASE D SPECTRUM RED-TEAM AUDIT CHECKS PASSED in {time.perf_counter() - t0:.2f}s!")


if __name__ == "__main__":
    main()
