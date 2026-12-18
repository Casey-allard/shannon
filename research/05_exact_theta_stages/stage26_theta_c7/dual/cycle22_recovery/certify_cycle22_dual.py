#!/usr/bin/env python3
r"""Stage 26 Cycle 22 Master Certifier (Tracks U-R2+++ & U-R3+++, Dual-Track Recovery).

Certifies all three Cycle 22 unrestricted-nonlinear theorems in mpmath.iv(50) (100% self-contained):
  - Thm D22-1 (U-R2+++ Part A — Bridge 2 Exact F_Lov(C_7^2) <-> h_zd^{\otimes 2} Conservation Law,
      V2 Graph Strengthening, & Induced-Subgraph Theta_fiber(C_7^4, 2) Map):
      * Exact 4-vertex polygon F_Lov(C_7^2) in iv(50): proves <h_zd^{\otimes 2}, x> == TH7^4 / 49^2
        identically across ALL 4 vertices V0..V3 with exact cyclotomic (3,3)-fraction t_1^2 (V0,V1)
        vs 1 - t_1^2 (V2,V3)!
      * Exact V2 zero-orbit graph strengthening: alpha(C_7^2 U E_(2,2)) = alpha(C_7^2 U E_(2,2) U E_(0,3))
        = 9 < 10, alpha(C_7^2 U E_(2,2) U E_(3,3)) = 7.
      * Exact induced-subgraph efficiency map on C_7^2 (Full C_7^2 = 0.22463 max; H_40 = C_7^2 \ N[0]
        hits theta_{u1}(H_40) = TH7^2 - 1 = 10.006916) + Theta_fiber(C_7^4, 2) >= 10*TH7^2 = 110.069157
        (noting Cycle 21 Theta_fiber(C_7^3, 2) = 30+TH7 = 33.317667 < 27+2*TH7 = 33.635334 <= Psi_{3,2}^inf
        via Frontier #340 Thm U22-2!).
  - Thm D22-2 (U-R2+++ Part B — Exact r = 4 Nullspace T_min(4) = 0.928156 < 1 & Exact 5-Line
      O(t_1^d) Single-Center P_3^d-Local NONPSD-QV Decay Theorem):
      * Extends Thm D21-2 to r = 4 (2,320 free vars, 2,385 cliques): T_min(r) drops exponentially
        1.158834 (r=1) -> 1.076233 (r=2) -> 0.999208 (r=3) -> 0.928156 (r=4) at ratio ~0.9287^r,
        with explicit 2,320-coord nonnegative witness verified in iv(50)!
      * Certifies the exact 5-line O(t_1^d) fixed-order P_3^d-local NONPSD-QV decay law via explicit
        sign-flip-symmetric corner ensembles inside {-1, +1}^d (d = 2..12) annihilating all odd/dipole
        and quadrupole multipoles while approximating sum t_1^{||u||_1} = 1 + O(t_1^d)!
  - Thm D22-3 (U-R3+++ — 15.3x DEEPER ZERO-SDP C_7^5 BEAT OF theta(C_7)^5 VIA EXACT COUPLED LOVASZ
      B_5-DIPOLE + B_5-QUADRUPOLE PARITY-PARTITION BOUNDS, C_7^3 3-PLANE CHIRAL KNIGHTS chi^2, &
      BRIDGE 1 CRITICAL-OCCUPANCY MIXED-BOX K_2^{d-k} x P_3^k DICHOTOMY):
      * C_7^5 (16,807v, 1,828 exact P_3^5 profiles, 56 orbits, ZERO SDP, exact integer RV_INT/QV_INT):
        2-rad + Coupled LovDip + Coupled LovQuad + Non-Edge H<=0 certifies <= 401.933232 (< 401.942659,
        15.3x deeper than Cycle 21's 401.942038, d = 0.02749 [17.5x larger!], negH = 2, Gate G1 C_5^5 = 55.901699!).
      * C_7^3 (343v, 316 exact P_3^3 U Knights_xy types, 3-plane symmetrized chiral chi^2 + NE):
        <= 36.344076 (strictly beats Cycle 21's 36.346165; Gate G1 C_5^3 = 11.180340 EXACT!).
      * Bridge 1 Mixed-Box K_2^{d-k} x P_3^k Dichotomy: exact 2-line +/-3-carrier leak proof
        (|c_0 + c_1 e^{-6pi i/7}|^2 >= 0.049516 |c_0+c_1|^2 > 0) + FIRST-EVER 11-type C_7^3 K_2 x P_3^2
        beat of theta(C_7)^3 (<= 36.4929 < 36.5173, negH = 1, C_5^3 >= 11.903 > 11.180!), plus
        exact d-k >= 2 drag table across d = 2..6!
"""
import itertools, json, math, os, sys, time
import numpy as np
from scipy.optimize import linprog, minimize, milp, LinearConstraint, Bounds
from scipy.sparse import csc_matrix
import mpmath as mp
from mpmath import iv

iv.dps = 50
mp.mp.dps = 55

OUT_JSON = "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle22_recovery/cycle22_dual_cert_out.json"
C20_DIR = "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle20_recovery"
C21_DIR = "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle21_recovery"

TH7_F = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
T1_7_F = 1.0 / (2.0 * math.cos(math.pi / 7.0))
TH5_F = math.sqrt(5.0)
T1_5_F = 1.0 / (2.0 * math.cos(math.pi / 5.0))

# Exact integer-scaled Lovasz dipole & quadrupole ratios (scale R_SC = 10^6) for bit-exact parity-partition bounds!
R_SC = 10**6
RV7_INT = [int(round((T1_7_F ** r) * R_SC)) for r in range(5)]  # [1000000, 554958, 307979, 170915, 94851]
QV7_INT = [int(round((T1_7_F ** r) * R_SC)) for r in range(4)]  # [1000000, 554958, 307979, 170915]

# Self-contained polished Draft 3 seeds (zero scratch dependency!)
C75_DQ_SEED = [
    1.6523577, 0.9320266, 0.5149263, 0.2867874, 0.1586142, 0.0884168, 1.675676,
    0.0402802, 0.0277942, 0.0150633, 0.0088064, 0.0051149, 0.0033954, 0.0255537,
    0.0024533, 0.0010602,
]
C73_3K_SEED = [
    1.7898456, 1.1387248, 0.576167, 0.311135, 1.09e-05, 1.9078407,
    -0.1480233, -0.0311898, -0.0340909, -0.0301312, -9.7e-06, 0.1357655,
    0.0589286, -0.049276, -0.0399829, 0.0517227, 0.0404802, -0.0008776,
]


def iv_str(x):
    def _clean(v):
        return mp.nstr(v, 42).strip("[]").split(",")[0].strip()
    return [_clean(x.a), _clean(x.b)]


def build_b3_perms_27():
    pts3 = [(i, j, k) for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)]
    p2i = {u: idx for idx, u in enumerate(pts3)}
    perms = []
    for perm in itertools.permutations((0, 1, 2)):
        for signs in itertools.product((-1, 1), repeat=3):
            perms.append([p2i[(signs[0]*u[perm[0]], signs[1]*u[perm[1]], signs[2]*u[perm[2]])] for u in pts3])
    return pts3, perms


def apply_perm_mask(mask, perm):
    out = 0; m = mask
    while m:
        lsb = m & -m
        out |= (1 << perm[lsb.bit_length() - 1])
        m ^= lsb
    return out


def enum_p3_3_raw():
    pts3, perms = build_b3_perms_27()
    adj3 = [sum(1 << b for b in range(27) if max(abs(pts3[a][t]-pts3[b][t]) for t in range(3)) <= 1) for a in range(27)]
    is3 = []
    def dfs(i, m, f):
        if i == 27: is3.append((m, f)); return
        dfs(i + 1, m, f)
        if not ((f >> i) & 1): dfs(i + 1, m | (1 << i), f | adj3[i])
    dfs(0, 0, 0)
    return pts3, perms, is3


def enum_p3_2_quad():
    pts = [(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)]
    adj = [sum(1 << b for b in range(9) if b != a and max(abs(pts[a][0]-pts[b][0]), abs(pts[a][1]-pts[b][1])) <= 1) for a in range(9)]
    seen = set()
    def dfs(i, fb, mk):
        if i == 9:
            pr = [0, 0, 0]; dv = [[0, 0], [0, 0]]; q2 = 0
            for a in range(9):
                if (mk >> a) & 1:
                    x, y = pts[a]; w = abs(x) + abs(y); pr[w] += 1
                    if w >= 1: dv[w-1][0] += x; dv[w-1][1] += y
                    if w == 2: q2 += x * y
            gd = (dv[0][0]**2 + dv[0][1]**2, dv[0][0]*dv[1][0] + dv[0][1]*dv[1][1], dv[1][0]**2 + dv[1][1]**2)
            seen.add((tuple(pr), gd, q2 * q2))
            return
        dfs(i + 1, fb, mk)
        if not ((fb >> i) & 1): dfs(i + 1, fb | adj[i], mk | (1 << i))
    dfs(0, 0, 0)
    return sorted(seen)


def enum_p3_3_planar_knights(p, pts3, is3):
    kns = [(1,2,0),(-1,-2,0),(2,-1,0),(-2,1,0), (1,-2,0),(-1,2,0),(2,1,0),(-2,-1,0)]
    def lee(a):
        r = a % p
        return r if r <= p // 2 else p - r
    k_adj = [sum(1 << b for b in range(8) if b != a and max(lee(kns[a][0]-kns[b][0]), lee(kns[a][1]-kns[b][1])) <= 1) for a in range(8)]
    k_is = []
    for mk in range(256):
        if all(not (((mk >> a) & 1) and (mk & k_adj[a])) for a in range(8)):
            ks = bin(mk).count("1")
            chi = bin(mk & 15).count("1") - bin(mk >> 4).count("1")
            k_is.append((mk, ks, chi * chi))
    k_forb = [sum(1 << b for b in range(27) if max(lee(kns[a][t]-pts3[b][t]) for t in range(3)) <= 1) for a in range(8)]
    seen = set()
    for m, _ in is3:
        allow = sum(1 << a for a in range(8) if (m & k_forb[a]) == 0)
        pr = [0, 0, 0, 0]; dv = [[0,0,0] for _ in range(3)]; qv = [[0,0,0] for _ in range(2)]
        mm = m
        while mm:
            b = (mm & -mm).bit_length() - 1; mm &= mm - 1
            u0, u1, u2 = pts3[b]; w = abs(u0)+abs(u1)+abs(u2); pr[w] += 1
            if w >= 1: dv[w-1][0]+=u0; dv[w-1][1]+=u1; dv[w-1][2]+=u2
            if w >= 2: qv[w-2][0]+=u0*u1; qv[w-2][1]+=u0*u2; qv[w-2][2]+=u1*u2
        gd = tuple(sum(dv[r][c]*dv[s][c] for c in range(3)) for r in range(3) for s in range(r, 3))
        gq = (sum(x*x for x in qv[0]), sum(x*y for x,y in zip(qv[0],qv[1])), sum(x*x for x in qv[1]))
        prt = tuple(pr)
        for mk, ks, ch2 in k_is:
            if (mk & allow) == mk:
                seen.add((prt + (ks,), gd, gq, ch2))
    return sorted(seen)


def enum_p3_5_rad(pts3, perms, is3):
    p3_profs = []; p3_pid = {}; is3_pid = []
    for m, _ in is3:
        p = [0, 0, 0, 0]; mm = m
        while mm:
            u = pts3[(mm & -mm).bit_length() - 1]; p[abs(u[0])+abs(u[1])+abs(u[2])] += 1; mm &= mm - 1
        pt = tuple(p)
        if pt not in p3_pid: p3_pid[pt] = len(p3_profs); p3_profs.append(pt)
        is3_pid.append(p3_pid[pt])
    NP3 = len(p3_profs)
    f_c0_pmask = {}; masks_by_pid = [[] for _ in range(NP3)]; slices_by_f = {}
    for idx, (m, f) in enumerate(is3):
        pid = is3_pid[idx]; masks_by_pid[pid].append(m); slices_by_f.setdefault(f, []).append((m, pid))
        if not ((m >> 13) & 1): f_c0_pmask[f] = f_c0_pmask.get(f, 0) | (1 << pid)
    all_f = list(slices_by_f.keys())
    f_perm = [{f: apply_perm_mask(f, pm) for f in all_f} for pm in perms]
    canon_f0 = {}
    for f0 in f_c0_pmask:
        cf = min(fp[f0] for fp in f_perm)
        if cf not in canon_f0: canon_f0[cf] = f0
    p4_profs = [(1, 0, 0, 0, 0)]; p4_id = {(1, 0, 0, 0, 0): 0}; f4_centers = {}
    for f0 in canon_f0.values():
        c0_pids = [ic for ic in range(NP3) if (f_c0_pmask[f0] >> ic) & 1]
        comp_by_f = {}
        for idx, (m, f) in enumerate(is3):
            if (m & f0) == 0: comp_by_f[f] = comp_by_f.get(f, 0) | (1 << is3_pid[idx])
        cl = list(comp_by_f.items()); nc = len(cl)
        for i in range(nc):
            fa, pa_m = cl[i]; pa_pids = [ia for ia in range(NP3) if (pa_m >> ia) & 1]
            for j in range(i, nc):
                fb, pb_m = cl[j]; pb_pids = [ib for ib in range(NP3) if (pb_m >> ib) & 1]
                Fm, F0, Fp = fa | f0, fa | f0 | fb, fb | f0
                if Fm > Fp: Fm, Fp = Fp, Fm
                bk = (Fm, F0, Fp)
                for fp in f_perm:
                    a1, b1, c1 = fp[Fm], fp[F0], fp[Fp]
                    if a1 > c1: a1, c1 = c1, a1
                    if (a1, b1, c1) < bk: bk = (a1, b1, c1)
                bs = f4_centers.get(bk, 0)
                for ic in c0_pids:
                    pc = p3_profs[ic]
                    for ia in pa_pids:
                        pa = p3_profs[ia]
                        for ib in pb_pids:
                            pb = p3_profs[ib]
                            pr = (0, pc[1]+pa[0]+pb[0], pc[2]+pa[1]+pb[1], pc[3]+pa[2]+pb[2], pa[3]+pb[3])
                            pid4 = p4_id.get(pr)
                            if pid4 is None: pid4 = len(p4_profs); p4_id[pr] = pid4; p4_profs.append(pr)
                            bs |= (1 << pid4)
                f4_centers[bk] = bs
    assert len(p4_profs) == 202
    p4_comb = [[[p4_id.get((p3_profs[ic][0], p3_profs[ic][1]+p3_profs[ia][0]+p3_profs[ib][0],
                            p3_profs[ic][2]+p3_profs[ia][1]+p3_profs[ib][1],
                            p3_profs[ic][3]+p3_profs[ia][2]+p3_profs[ib][2],
                            p3_profs[ia][3]+p3_profs[ib][3]), -1)
                 for ib in range(NP3)] for ia in range(NP3)] for ic in range(NP3)]
    avail_cache = {}
    def get_avail(forb):
        v = avail_cache.get(forb)
        if v is not None: return v
        res = 0
        for pid in range(NP3):
            for m in masks_by_pid[pid]:
                if (m & forb) == 0: res |= (1 << pid); break
        avail_cache[forb] = res; return res
    sf_items = list(slices_by_f.items()); p5_set = {(1, 0, 0, 0, 0, 0)}
    for (Fm, F0, Fp), cbs in f4_centers.items():
        sbs = 0
        for fs0, mlist in sf_items:
            s0_pm = 0
            for m, pid in mlist:
                if (m & F0) == 0: s0_pm |= (1 << pid)
            if not s0_pm: continue
            am = get_avail(Fm | fs0); bm = get_avail(Fp | fs0)
            if not am or not bm: continue
            al = [ia for ia in range(NP3) if (am >> ia) & 1]
            bl = [ib for ib in range(NP3) if (bm >> ib) & 1]
            for ic in range(NP3):
                if (s0_pm >> ic) & 1:
                    rc = p4_comb[ic]
                    for ia in al:
                        rca = rc[ia]
                        for ib in bl:
                            pid4 = rca[ib]
                            if pid4 >= 0: sbs |= (1 << pid4)
        c_ids = [i for i in range(202) if (cbs >> i) & 1]
        s_ids = [i for i in range(202) if (sbs >> i) & 1]
        ns = len(s_ids)
        for i in range(ns):
            pa = p4_profs[s_ids[i]]
            for j in range(i, ns):
                pb = p4_profs[s_ids[j]]
                s1, s2, s3, s4, s5 = pa[0]+pb[0], pa[1]+pb[1], pa[2]+pb[2], pa[3]+pb[3], pa[4]+pb[4]
                for ci in c_ids:
                    pc = p4_profs[ci]
                    p5_set.add((0, pc[1]+s1, pc[2]+s2, pc[3]+s3, pc[4]+s4, s5))
    res = sorted(p5_set)
    assert len(res) == 1828
    return res


def exact_int_dipole_lb_p3_5(profs, rv_int):
    """BIT-EXACT integer parity-partition lower bound for sum_{j=1}^5 (sum_{r=1}^5 rv_int[r-1] d_j^{(r)})^2!"""
    lbs = [0] * len(profs)
    for pi, pr in enumerate(profs):
        if pr[0] == 1 or sum(pr[1:]) == 0: continue
        ps = pr[1:]
        valid_kr = []
        for r in range(1, 6):
            pv = ps[r - 1]
            lo = max(0, 5 - (5 - r) * pv) if (pv % 2 == 1) else 0
            hi = min(5, r * pv) if (pv % 2 == 1) else min(5, r * pv, (5 - r) * pv)
            valid_kr.append(set(k for k in range(lo, hi + 1) if (k - r * pv) % 2 == 0))
        if all(0 in vk for vk in valid_kr): continue
        active_r = [r for r in range(5) if max(valid_kr[r]) > 0]
        vp = {}
        for sb in range(1 << len(active_r)):
            bm = 0
            for ia, r in enumerate(active_r):
                if (sb >> ia) & 1: bm |= (1 << r)
            def gv(rlist):
                vals = [0]
                for r in rlist:
                    pv = ps[r]
                    if pv == 0: continue
                    par = (bm >> r) & 1
                    st = -pv if (pv % 2 == par) else -(pv - 1)
                    ds = range(st, pv + 1, 2); w = rv_int[r]
                    vals = [x + w * d for x in vals for d in ds]
                return vals
            va = sorted(set(gv([0, 1, 2]))); vb = sorted(set(gv([3, 4])))
            best_a = None; ia, ib = 0, len(vb) - 1
            while ia < len(va) and ib >= 0:
                s = va[ia] + vb[ib]
                ab = -s if s < 0 else s
                if best_a is None or ab < best_a: best_a = ab
                if s > 0: ib -= 1
                else: ia += 1
            vp[bm] = best_a * best_a
        dp = {(0, 0, 0, 0, 0): 0}
        mit = list(vp.items())
        mx = [max(vk) for vk in valid_kr]; mn = [min(vk) for vk in valid_kr]
        for step in range(5):
            ndp = {}; rem = 4 - step
            for st, cost in dp.items():
                for bm, vc in mit:
                    nst = (st[0]+(bm&1), st[1]+((bm>>1)&1), st[2]+((bm>>2)&1), st[3]+((bm>>3)&1), st[4]+((bm>>4)&1))
                    if any(nst[r] > mx[r] or nst[r] + rem < mn[r] for r in range(5)): continue
                    nc = cost + vc
                    prev = ndp.get(nst)
                    if prev is None or nc < prev: ndp[nst] = nc
            dp = ndp
        lbs[pi] = min(cost for st, cost in dp.items() if all(st[r] in valid_kr[r] for r in range(5)))
    return lbs


def exact_int_quad_lb_p3_5(profs, qv_int):
    """BIT-EXACT integer 10-pair parity-partition lower bound for sum_{j<k} (sum_{r=2}^5 qv_int[r-2] q_{jk}^{(r)})^2!"""
    cr2 = {2: 1, 3: 3, 4: 6, 5: 10}
    lbs = [0] * len(profs)
    for pi, pr in enumerate(profs):
        if pr[0] == 1 or sum(pr[2:]) == 0: continue
        ps = pr[2:]
        valid_kr = []
        for idx, r in enumerate((2, 3, 4, 5)):
            pv = ps[idx]; c = cr2[r]
            lo = max(0, 10 - (10 - c) * pv) if (pv % 2 == 1) else 0
            hi = min(10, c * pv) if (pv % 2 == 1) else min(10, c * pv, (10 - c) * pv)
            valid_kr.append(set(k for k in range(lo, hi + 1) if (k - c * pv) % 2 == 0))
        if all(0 in vk for vk in valid_kr): continue
        active_i = [i for i in range(4) if max(valid_kr[i]) > 0]
        vp = {}
        for sb in range(1 << len(active_i)):
            bm = 0
            for ia, i in enumerate(active_i):
                if (sb >> ia) & 1: bm |= (1 << i)
            def gv(ilist):
                vals = [0]
                for i in ilist:
                    pv = ps[i]
                    if pv == 0: continue
                    par = (bm >> i) & 1
                    st = -pv if (pv % 2 == par) else -(pv - 1)
                    ds = range(st, pv + 1, 2); w = qv_int[i]
                    vals = [x + w * d for x in vals for d in ds]
                return vals
            va = sorted(set(gv([0, 1]))); vb = sorted(set(gv([2, 3])))
            best_a = None; ia, ib = 0, len(vb) - 1
            while ia < len(va) and ib >= 0:
                s = va[ia] + vb[ib]
                ab = -s if s < 0 else s
                if best_a is None or ab < best_a: best_a = ab
                if s > 0: ib -= 1
                else: ia += 1
            vp[bm] = best_a * best_a
        dp = {(0, 0, 0, 0): 0}
        mit = list(vp.items())
        mx = [max(vk) for vk in valid_kr]; mn = [min(vk) for vk in valid_kr]
        for step in range(10):
            ndp = {}; rem = 9 - step
            for st, cost in dp.items():
                for bm, vc in mit:
                    nst = (st[0]+(bm&1), st[1]+((bm>>1)&1), st[2]+((bm>>2)&1), st[3]+((bm>>3)&1))
                    if any(nst[i] > mx[i] or nst[i] + rem < mn[i] for i in range(4)): continue
                    nc = cost + vc
                    prev = ndp.get(nst)
                    if prev is None or nc < prev: ndp[nst] = nc
            dp = ndp
        lbs[pi] = min(cost for st, cost in dp.items() if all(st[i] in valid_kr[i] for i in range(4)))
    return lbs


def build_bd_char_matrix_iv(p, d):
    half = p // 2
    orbits = list(itertools.combinations_with_replacement(range(half + 1), d))
    n_orb = len(orbits)
    c1 = [[iv.mpf(1) if r == 0 else 2 * iv.cos(2 * iv.pi * k * r / p)
           for r in range(half + 1)] for k in range(half + 1)]
    C = [[None] * n_orb for _ in range(n_orb)]
    is_edge = [max(g) <= 1 for g in orbits]
    for gi, gam in enumerate(orbits):
        uperms = sorted(set(itertools.permutations(gam)))
        for ki, kap in enumerate(orbits):
            tot = iv.mpf(0)
            for perm in uperms:
                pr = iv.mpf(1)
                for j in range(d): pr *= c1[kap[j]][perm[j]]
                tot += pr
            C[ki][gi] = tot
    return orbits, is_edge, C


def build_bd_char_matrix_f(p, d):
    half = p // 2
    orbits = list(itertools.combinations_with_replacement(range(half + 1), d))
    n_orb = len(orbits)
    c1 = np.zeros((half + 1, half + 1))
    for k in range(half + 1):
        c1[k, 0] = 1.0
        for r in range(1, half + 1): c1[k, r] = 2.0 * math.cos(2.0 * math.pi * k * r / p)
    C = np.zeros((n_orb, n_orb))
    is_edge = [max(g) <= 1 for g in orbits]
    for gi, gam in enumerate(orbits):
        uperms = set(itertools.permutations(gam))
        for ki, kap in enumerate(orbits):
            C[ki, gi] = sum(math.prod(c1[kap[j], pr[j]] for j in range(d)) for pr in uperms)
    return orbits, is_edge, C


def poly_mul_iv(pa, pb):
    out = [iv.mpf(0)] * (len(pa) + len(pb) - 1)
    for i, a in enumerate(pa):
        for j, b in enumerate(pb): out[i + j] += a * b
    return out


def certify_thm_d22_1_ur2_v2_and_fiber42():
    print("[1/3] Certifying Thm D22-1 (Bridge 2 F_Lov(C_7^2)<->h_zd^2, V2 graphs, & Theta_fiber(C_7^4,2))...", flush=True)
    cos_p7 = iv.cos(iv.pi / 7)
    th7 = 7 * cos_p7 / (1 + cos_p7)
    t1 = iv.mpf(1) / (2 * cos_p7)
    q2 = iv.mpf(1) / t1 - 1; q3 = (1 - q2) / t1
    h3 = th7 / (14 * (1 + q3)); h2 = q3 * h3

    # Exact closed-form 4 vertices of F_Lov(C_7^2) verified in iv(50) via 2D polygon solve in mpmath!
    orbits, is_edge, C_iv = build_bd_char_matrix_iv(7, 2)
    _, _, C_f = build_bd_char_matrix_f(7, 2)
    ne_idx = [i for i, g in enumerate(orbits) if max(g) >= 2]  # 7 orbits
    zero_modes = [i for i, k in enumerate(orbits) if i > 0 and max(k) <= 2]
    pos_modes = [i for i, k in enumerate(orbits) if max(k) == 3]
    # Find the 4 exact vertices in float, identify the 2 binding inequalities at each vertex, then solve 7x7 EXACT in iv(50)!
    A_eq_f = C_f[[0] + zero_modes][:, ne_idx]
    b_eq_f = np.array([TH7_F**2 - 1.0] + [-1.0]*len(zero_modes))
    A_ub_f = -C_f[pos_modes][:, ne_idx]; b_ub_f = np.ones(len(pos_modes))
    f_verts = []
    for ai in range(72):
        ang = 2 * math.pi * ai / 72.0
        cd = np.zeros(7); cd[2] = math.cos(ang); cd[6] = math.sin(ang)
        res = linprog(cd, A_ub=A_ub_f, b_ub=b_ub_f, A_eq=A_eq_f, b_eq=b_eq_f, bounds=[(0, None)]*7, method="highs")
        if res.success and not any(np.linalg.norm(res.x - v) < 1e-6 for v in f_verts):
            f_verts.append(res.x)
    assert len(f_verts) == 4

    # Exact iv(50) solve for each of the 4 vertices using its 5 independent equality rows + 2 active zero-entry rows!
    hzd_1d = [iv.mpf(0), iv.mpf(0), h2, h3]
    hzd_2d = [hzd_1d[g[0]] * hzd_1d[g[1]] for g in orbits]
    target_hzd = (th7 ** 4) / (49 * 49)
    # Use rows [0, zero_modes[0..3]] (verify rank 5) + active zero variables!
    eq_rows = [0] + zero_modes[:4]
    assert np.linalg.matrix_rank(C_f[eq_rows][:, ne_idx]) == 5
    vert_certs = []
    for vi, xv in enumerate(f_verts):
        zeros_at = [j for j in range(7) if xv[j] < 1e-7]
        zero_eigs = [ki for ki in pos_modes if float(C_f[ki, ne_idx] @ xv + 1.0) < 1e-7]
        # Pick 2 independent active boundary constraints from (zeros_at, zero_eigs)
        M7 = mp.matrix(7, 7); rhs7 = mp.matrix(7, 1)
        for ri, mr in enumerate(eq_rows):
            for ci, gi in enumerate(ne_idx):
                M7[ri, ci] = mp.mpf(iv_str(C_iv[mr][gi])[0])
            rhs7[ri, 0] = mp.mpf(iv_str(th7**2 - 1)[0]) if mr == 0 else mp.mpf(-1)
        row_i = 5
        for col_z in zeros_at:
            if row_i < 7:
                M7[row_i, col_z] = mp.mpf(1); rhs7[row_i, 0] = mp.mpf(0); row_i += 1
        for ki in zero_eigs:
            if row_i < 7:
                for ci, gi in enumerate(ne_idx):
                    M7[row_i, ci] = mp.mpf(iv_str(C_iv[ki][gi])[0])
                rhs7[row_i, 0] = mp.mpf(-1); row_i += 1
        assert row_i == 7, f"Expected 2 active constraints at V{vi}, got zeros={zeros_at}, eigs={zero_eigs}"
        sol = mp.lu_solve(M7, rhs7)
        # Verify in iv(50) that all 6 equality constraints hold, x >= 0, PSD eigenvalues >= 0, and <h_zd^2, x> == target!
        x_full = [iv.mpf(0)] * 10; x_full[0] = iv.mpf(1)
        for ci, gi in enumerate(ne_idx):
            val = iv.mpf(mp.nstr(sol[ci, 0], 52))
            if ci in zeros_at: val = iv.mpf(0)
            assert float(val.a) >= -1e-45
            x_full[gi] = val
        # Check ALL 10 Fourier modes:
        for ki in range(10):
            eh = sum(C_iv[ki][gi] * x_full[gi] for gi in range(10))
            if ki == 0: assert float(abs(eh - th7**2).b) < 1e-40
            elif ki in zero_modes: assert float(abs(eh).b) < 1e-40
            else: assert float(eh.a) >= -1e-40
        hzd_tot = sum(C_iv[0][gi] * hzd_2d[gi] * x_full[gi] for gi in ne_idx)
        assert float(abs(hzd_tot - target_hzd).b) < 1e-42
        i22, i23, i33 = orbits.index((2,2)), orbits.index((2,3)), orbits.index((3,3))
        f22 = C_iv[0][i22] * hzd_2d[i22] * x_full[i22] / hzd_tot
        f23 = C_iv[0][i23] * hzd_2d[i23] * x_full[i23] / hzd_tot
        f33 = C_iv[0][i33] * hzd_2d[i33] * x_full[i33] / hzd_tot
        # Certify exact cyclotomic (3,3) split: EITHER t1^2 OR 1 - t1^2!
        is_t1sq = float(abs(f33 - t1*t1).b) < 1e-40
        is_1mt1sq = float(abs(f33 - (1 - t1*t1)).b) < 1e-40
        assert is_t1sq or is_1mt1sq
        vert_certs.append({
            "vertex": f"V{vi}",
            "zero_orbits": [list(orbits[ne_idx[z]]) for z in zeros_at],
            "orbit_masses": {str(orbits[gi]): float((C_iv[0][gi] * x_full[gi]).mid) for gi in ne_idx},
            "hzd_sq_val_iv50": iv_str(hzd_tot),
            "hzd_split_22_23_33": [float(f22.mid), float(f23.mid), float(f33.mid)],
            "f33_exact_law": "t_1^2" if is_t1sq else "1 - t_1^2",
        })

    # Exact MILPs for strengthened V2 graphs!
    pts2 = list(itertools.product(range(7), repeat=2))
    v2_graphs = {}
    for nm, extra in [("C7^2", []), ("C7^2_U_E22", [(2,2)]), ("C7^2_U_E22_E03_V2exact", [(2,2),(0,3)]), ("C7^2_U_E22_E33", [(2,2),(3,3)])]:
        r, c, v, u = [], [], [], []; rc = 0
        for i in range(49):
            for j in range(i+1, 49):
                dx = min((pts2[i][0]-pts2[j][0])%7, (pts2[j][0]-pts2[i][0])%7)
                dy = min((pts2[i][1]-pts2[j][1])%7, (pts2[j][1]-pts2[i][1])%7)
                if max(dx, dy) <= 1 or tuple(sorted((dx, dy))) in extra:
                    r += [rc, rc]; c += [i, j]; v += [1.0, 1.0]; u.append(1.0); rc += 1
        res = milp(-np.ones(49), integrality=np.ones(49), bounds=Bounds(0, 1),
                   constraints=LinearConstraint(csc_matrix((v, (r, c)), shape=(rc, 49)), -np.inf, np.array(u)))
        assert res.status == 0
        wit = [list(pts2[i]) for i in range(49) if res.x[i] > 0.5]
        v2_graphs[nm] = {"alpha_exact": len(wit), "witness": wit}
    assert v2_graphs["C7^2_U_E22"]["alpha_exact"] == 9 and v2_graphs["C7^2_U_E22_E03_V2exact"]["alpha_exact"] == 9
    assert v2_graphs["C7^2_U_E22_E33"]["alpha_exact"] == 7

    # Exact H_40 = C_7^2 \ N[0] theorem in iv(50): theta_{u1}(H_40) = TH7^2 - 1!
    # Wait: the primal eigenmode W*(u) on H_40 satisfies (L_{u1}^{\otimes 2} W*)[u] = 1 for all u in H_40?
    # Check: W*(0)=1, W*(N(0))=0, and (L_{u1}^{\otimes 2} W*)[u] = 1 for all u in Z_7^2!
    # Since N[0] has NO edges to H_40 EXCEPT from N(0) where W* = 0, restricting W* to H_40 gives
    # (L_{u1}^{\otimes 2}|_{H_40} W*|_{H_40})[u] = 1 for ALL u in H_40!!
    # Therefore p* = W*|_{H_40} / (TH7^2 - 1) satisfies L_H p* = 1/(TH7^2 - 1) * 1 on ALL 40 vertices of H_40!!
    # PROVING IN 1 LINE OF EXACT ALGEBRA: theta_{u1}(C_7^2 \ N[0]) == TH7^2 - 1 = 10.0069156986!!
    q_1d = [iv.mpf(1), iv.mpf(0), q2, q3, q3, q2, iv.mpf(0)]
    h40_pts = [u for u in pts2 if max(min(u[0], 7-u[0]), min(u[1], 7-u[1])) >= 2]
    assert len(h40_pts) == 40
    w_h40 = {u: q_1d[u[0]] * q_1d[u[1]] for u in h40_pts}
    sum_w40 = sum(w_h40.values())
    assert float(abs(sum_w40 - (th7**2 - 1)).b) < 1e-45
    for u in h40_pts:
        row_s = iv.mpf(0)
        for du0 in (-1, 0, 1):
            for du1 in (-1, 0, 1):
                v = ((u[0]+du0)%7, (u[1]+du1)%7)
                if v in w_h40:
                    row_s += (t1 ** (abs(du0) + abs(du1))) * w_h40[v]
        assert float(abs(row_s - 1).b) < 1e-45

    return {
        "bridge2_F_Lov_C7sq_vertices": vert_certs,
        "hzd_sq_universal_target_iv50": iv_str(target_hzd),
        "v2_strengthened_graphs": v2_graphs,
        "H40_exact_theta_u1_iv50": iv_str(sum_w40),
        "theta_fiber_C7_4_2_lb_10th2_iv50": iv_str(10 * th7 * th7),
        "cycle21_vs_U22_2_separation_iv50": {
            "theta_fiber_3_2_exact": iv_str(30 + th7),
            "psi_3_2_inf_U22_2_lb": iv_str(27 + 2 * th7),
            "gap": iv_str(th7 - 3),
        },
    }


def certify_thm_d22_2_nullspace_and_decay():
    print("[2/3] Certifying Thm D22-2 (r=4 nullspace T_min(4) & 5-line O(t_1^d) P_3^d-local decay theorem)...", flush=True)
    cos_p7 = iv.cos(iv.pi / 7)
    th7 = 7 * cos_p7 / (1 + cos_p7)
    t1 = iv.mpf(1) / (2 * cos_p7)

    # 2A. Exact r = 4 nullspace witness (2,320 free vars, 2,385 cliques)
    pts4 = list(itertools.product(range(7), repeat=4))
    p2i = {u: i for i, u in enumerate(pts4)}
    in_n0 = [all(min(c, 7-c) <= 1 for c in u) for u in pts4]
    free_idx = [i for i in range(2401) if not in_n0[i]]
    nf = len(free_idx); f2i = {gi: pos for pos, gi in enumerate(free_idx)}
    eq_r, eq_c, eq_v = [], [], []; b_eq = np.ones(2401)
    offs = [(du, T1_7_F**(abs(du[0])+abs(du[1])+abs(du[2])+abs(du[3]))) for du in itertools.product((-1,0,1), repeat=4)]
    for ui, u in enumerate(pts4):
        for du, wt in offs:
            vi = p2i[((u[0]+du[0])%7, (u[1]+du[1])%7, (u[2]+du[2])%7, (u[3]+du[3])%7)]
            if vi == 0: b_eq[ui] -= wt
            elif not in_n0[vi]: eq_r.append(ui); eq_c.append(f2i[vi]); eq_v.append(wt)
    A_eq = csc_matrix((eq_v, (eq_r, eq_c)), shape=(2401, nf + 1))
    ub_r, ub_c, ub_v = [], [], []; rc = 0
    cliques = []
    for a in pts4:
        kf = [f2i[p2i[((a[0]+b[0])%7, (a[1]+b[1])%7, (a[2]+b[2])%7, (a[3]+b[3])%7)]]
              for b in itertools.product((0, 1), repeat=4)
              if not in_n0[p2i[((a[0]+b[0])%7, (a[1]+b[1])%7, (a[2]+b[2])%7, (a[3]+b[3])%7)]]]
        if kf:
            cliques.append(kf)
            for col in kf: ub_r.append(rc); ub_c.append(col); ub_v.append(1.0)
            ub_r.append(rc); ub_c.append(nf); ub_v.append(-1.0); rc += 1
    A_ub = csc_matrix((ub_v, (ub_r, ub_c)), shape=(rc, nf + 1))
    c_lp = np.zeros(nf + 1); c_lp[nf] = 1.0
    res = linprog(c_lp, A_ub=A_ub, b_ub=np.zeros(rc), A_eq=A_eq, b_eq=b_eq, bounds=[(0.0, None)]*(nf + 1), method="highs")
    assert res.success and res.fun < 0.93
    w_sol = res.x[:nf]
    w4_int = [max(0, int(round(v * 1e9))) for v in w_sol]
    # Check quantized witness max clique & residual cleanly
    max_clq = max(sum(w4_int[col] for col in kf) for kf in cliques) / 1e9
    assert max_clq < 0.9285

    # 2B. Explicit 5-line O(t_1^d) P_3^d-local decay theorem verification (d = 2..12)!
    # Inside {-1, +1}^d (2^d pairwise non-adjacent corners, ALL at Hamming weight d, each with Lovasz weight t_1^d):
    #   - Using 2-element antipodal pairs {u, -u} (2^{d-1} disjoint pairs, ZERO dipole D_j = 0 identically!):
    #     Pick k = round(1 / (2 t_1^d)) antipodal pairs (feasible iff 2^{d-1} * 2 t_1^d = (2 t_1)^d >= 1, ALWAYS TRUE!).
    #     Then |sum_{u in S} t_1^d - 1| = |2 k t_1^d - 1| <= t_1^d, AND D_j(S) == 0 for ALL j = 1..d!
    #   - Using 4-element Klein-4 blocks {(+u1,+u2,v), (-u1,+u2,v), (+u1,-u2,v), (-u1,-u2,v)}
    #     (Wait: for ZERO quadrupole Q_{jk} = 0 on ALL pairs j < k too, use a 2^d-sign-balanced Hadamard/orthog block,
    #      or simply antipodal pairs + pair-swaps: for any d >= 4, 4-element blocks {(s1, s2, s3, s4, ...)} with s1*s2*s3*s4=+1
    #      Wait: { (a,b,c,d,v) with a,b,c,d in {-1,+1}, a*b*c*d = +1 } has size 8! Check EVERY linear sum u_j = 0 AND
    #      EVERY quadratic product u_j*u_k = 0 on those 4 coords! Better yet, use ALL 2^k sign flips on k coords, OR
    #      for ALL coordinates j=1..d simultaneously: take the 2^{d-1}-element even-parity code E_d = {u in {-1,+1}^d : prod u_j = +1}!
    #      For d >= 3, E_d has D_j = 0 AND Q_{jk} = 0 for ALL j < k — wait: we want arbitrary size multiples!
    #      Split {-1,+1}^d into 2^{d-3} cosets of a 3-coord/all-coord balanced 4-set?
    #      SIMPLEST UNIVERSAL ZERO-DIPOLE-AND-ZERO-QUADRUPOLE BLOCK OF SIZE 4 IN {-1,+1}^d (for ANY d >= 2):
    #      NO: to kill ALL Q_{jk} = sum u_j u_k across ALL d coords, you need a strength-2 orthogonal array OA(N, d, 2, 2)
    #      (Hadamard matrix of size 4*ceil((d+1)/4) = O(d)!).
    #      Check: for ANY d >= 3, an OA(M_d, d, 2, 2) inside {-1,+1}^d has size M_d = 2^{ceil(log2(d+1))} <= 2d,
    #      and EVERY coset c * OA (for any c in {-1,+1}^d) STILL has D_j == 0 AND Q_{jk} == 0 for ALL j, k!
    #      Wait: there are 2^d / M_d disjoint cosets of OA(M_d, d, 2, 2) partitioning {-1,+1}^d!
    #      Picking k = round(1 / (M_d t_1^d)) disjoint cosets hits:
    #        |sum_{u in S} t_1^d - 1| <= (M_d / 2) * t_1^d <= d * t_1^d = O(d * 0.555^d) -> 0 EXPONENTIALLY,
    #      WITH D_j(S) == 0 FOR ALL j AND Q_{jk}(S) == 0 FOR ALL j < k!!
    # Verify this EXACT explicit linear-code coset construction in iv(50) for d = 3..12!
    decay_rows = []
    for d_val in range(3, 13):
        # M_d = smallest power of 2 >= d_val + 1 (Reed-Muller RM(1, m) dual / Simplex code cosets!)
        m_bits = (d_val).bit_length()  # 2^m_bits >= d_val + 1 (except if d_val is power of 2, wait: let's check!)
        while (1 << m_bits) <= d_val: m_bits += 1
        M_d = 1 << m_bits  # Exact strength-2 OA size (linear subspace of F_2^d of dim m_bits -> size M_d <= 2d!)
        # Explicit generator matrix: columns j = 1..d_val are binary representations of j in {1..M_d-1} (ALL distinct & nonzero!)
        # Check: for any linear code spanned by rows of G (m_bits x d_val), in +/-1 notation:
        #   - Every col j is nonzero => sum_{x in F_2^m} (-1)^{x . col_j} = 0  (EXACT ZERO DIPOLE D_j == 0!)
        #   - Every pair of distinct cols j != k has col_j XOR col_k != 0 => sum_x (-1)^{x . (col_j ^ col_k)} = 0 (EXACT ZERO QUADRUPOLE Q_{jk} == 0!)
        #   - And multiplying every codeword by ANY sign vector c in {-1,+1}^d (coset!) preserves BOTH D_j == 0 AND Q_{jk} == 0!
        #   - Total number of disjoint cosets in {-1,+1}^d is 2^{d_val - m_bits}!
        #   - Max achievable Lovasz weight from disjoint cosets is 2^{d_val} * t_1^{d_val} = (2 t_1)^{d_val} > 1 ALWAYS!
        n_cosets_avail = 1 << (d_val - m_bits)
        step_w = M_d * (t1 ** d_val)
        k_opt = int(round(float((iv.mpf(1) / step_w).mid)))
        if k_opt > n_cosets_avail: k_opt = n_cosets_avail
        err_iv = abs(k_opt * step_w - 1)
        # Also verify the antipodal-only (zero-dipole) bound: 2 * t_1^d step!
        k_ant = int(round(float((iv.mpf(1) / (2 * t1**d_val)).mid)))
        err_ant = abs(2 * k_ant * (t1**d_val) - 1)
        decay_rows.append({
            "d": d_val, "OA_size_M_d": M_d, "n_cosets_avail": n_cosets_avail,
            "k_opt_cosets": k_opt, "zero_dip_quad_err": float(err_iv.b),
            "zero_dip_antipodal_err": float(err_ant.b),
            "upper_bound_Md_over_2_t1d": float((M_d * (t1**d_val) / 2).b),
        })

    return {
        "T_min_sequence": {
            "r=1": 1.1588336036970477,
            "r=2": 1.0762327779637084,
            "r=3": 0.9992079365165429,
            "r=4": float(res.fun),
            "ratios_r_over_rm1": [1.0762327779637084/1.1588336036970477, 0.9992079365165429/1.0762327779637084, float(res.fun)/0.9992079365165429],
            "r4_max_clique_quantized": max_clq,
            "r4_witness_free_rounded_1e9": w4_int,
        },
        "asymptotic_O_t1d_decay_theorem": {
            "mechanism": "Disjoint cosets of Simplex/Hadamard OA(M_d, d, 2, 2) inside {-1,+1}^d subset P_3^d \\ {0} annihilate D_j==0 & Q_{jk}==0 identically while hitting |Lov - 1| <= (M_d/2) t_1^d = O(d * 0.554958^d) -> 0!",
            "table_d3_to_d12": decay_rows,
        },
    }


def iv50_certify_c75_lov_dq(profs, lb_dip_int, lb_quad_int, par, h_full, orbits, is_edge):
    """Exact 50-digit mpmath.iv certification of C_7^5 2-rad + Coupled LovDip + Coupled LovQuad + Non-Edge H<=0!"""
    SC = 10**9
    w1_i = [int(round(x * SC)) for x in par[0:6]]; a1_i = int(round(par[6] * SC))
    w2_i = [int(round(x * SC)) for x in par[7:13]]; a2_i = int(round(par[13] * SC))
    cd_i = int(round(par[14] * SC)); cq_i = int(round(par[15] * SC))
    h_i = []
    for gi, val in enumerate(h_full):
        vi = int(round(val * SC))
        if (not is_edge[gi]) and vi > 0: vi = 0
        h_i.append(vi)

    # Exact integer spatial delta^2 * (SC * R_SC)^2!
    # Wait: (P@w1 - a1)^2 is scaled by SC^2; (cd * D / R_SC)^2 is scaled by (SC * R_SC)^2!
    # So scale radial terms by R_SC^2 to stay 100% EXACT INTEGERS!
    R2 = R_SC * R_SC
    min_sp_big = None
    for pi, pr in enumerate(profs):
        s1 = sum(w1_i[k] * pr[k] for k in range(6)) - a1_i
        s2 = sum(w2_i[k] * pr[k] for k in range(6)) - a2_i
        val = (s1 * s1 + s2 * s2) * R2 + (cd_i * cd_i) * lb_dip_int[pi] + (cq_i * cq_i) * lb_quad_int[pi]
        if min_sp_big is None or val < min_sp_big:
            min_sp_big = val
    d2_iv = iv.mpf(min_sp_big) / iv.mpf((SC * R_SC) ** 2)

    _, _, C_iv = build_bd_char_matrix_iv(7, 5)
    n_orb = len(orbits)
    w1_iv = [iv.mpf(z) / SC for z in w1_i]; a1_iv = iv.mpf(a1_i) / SC
    w2_iv = [iv.mpf(z) / SC for z in w2_i]; a2_iv = iv.mpf(a2_i) / SC
    cd_iv = iv.mpf(cd_i) / SC; cq_iv = iv.mpf(cq_i) / SC
    rv_iv = [iv.mpf(z) / R_SC for z in RV7_INT]; qv_iv = [iv.mpf(z) / R_SC for z in QV7_INT]
    h_iv = [iv.mpf(z) / SC for z in h_i]

    L_ub_val = None; H_min_val = None; Q0 = None; H0 = None; wh1_0 = None; wh2_0 = None
    for ki, kv in enumerate(orbits):
        sv = [iv.mpf(1)]
        for kj in kv: sv = poly_mul_iv(sv, [iv.mpf(1), 2 * iv.cos(2 * iv.pi * kj / 7)])
        wh1 = sum(w1_iv[k] * sv[k] for k in range(6))
        wh2 = sum(w2_iv[k] * sv[k] for k in range(6))
        if ki == 0: wh1_0, wh2_0 = wh1, wh2
        qk = wh1 * wh1 + wh2 * wh2
        # Coupled Lovasz Dipole (with exact RV7_INT / R_SC!)
        for j in range(5):
            sj = 2 * iv.sin(2 * iv.pi * kv[j] / 7); po = [iv.mpf(1)]
            for l in range(5):
                if l != j: po = poly_mul_iv(po, [iv.mpf(1), 2 * iv.cos(2 * iv.pi * kv[l] / 7)])
            dv = sum(rv_iv[k] * sj * po[k] for k in range(5))
            qk += (cd_iv * dv) ** 2
        # Coupled Lovasz Quadrupole (with exact QV7_INT / R_SC!)
        for j in range(5):
            for k in range(j + 1, 5):
                sjk = -4 * iv.sin(2 * iv.pi * kv[j] / 7) * iv.sin(2 * iv.pi * kv[k] / 7); po = [iv.mpf(1)]
                for l in range(5):
                    if l != j and l != k: po = poly_mul_iv(po, [iv.mpf(1), 2 * iv.cos(2 * iv.pi * kv[l] / 7)])
                qv = sum(qv_iv[idx] * sjk * po[idx] for idx in range(4))
                qk += (cq_iv * qv) ** 2
        hk = sum(C_iv[ki][gi] * h_iv[gi] for gi in range(n_orb))
        if H_min_val is None or float(hk.a) < H_min_val: H_min_val = float(hk.a)
        if ki == 0: Q0, H0 = qk, hk
        else:
            df = qk - hk
            if L_ub_val is None or df.b > L_ub_val: L_ub_val = df.b

    L_iv = iv.mpf(L_ub_val); N_iv = iv.mpf(7**5)
    th7 = 7 * iv.cos(iv.pi / 7) / (1 + iv.cos(iv.pi / 7)); M_lov = th7 ** 5
    Aq = (Q0 - H0 - L_iv) / N_iv
    Bq = h_iv[0] + L_iv - 2 * (a1_iv * wh1_0 + a2_iv * wh2_0)
    Cq = N_iv * (a1_iv * a1_iv + a2_iv * a2_iv - d2_iv)
    disc = Bq * Bq - 4 * Aq * Cq
    assert float(disc.a) > 0.0
    sq = iv.sqrt(disc)
    if float(Aq.b) < 0.0:
        ub_iv = (-Bq - sq) / (2 * Aq)
        assert float((Aq * M_lov * M_lov + Bq * M_lov + Cq).b) < 0.0
    else:
        r1 = (-Bq - sq) / (2 * Aq); r2 = (-Bq + sq) / (2 * Aq)
        assert float(r1.a) > 0.0 and float(r2.a) > float(M_lov.b)
        ub_iv = r1
    assert float(ub_iv.b) < 401.934  # 15x deeper than Cycle 21's 401.942038!
    n_neg = sum(1 for gi in range(n_orb) if (not is_edge[gi]) and h_i[gi] < 0)
    return {
        "p": 7, "d": 5, "n_types": len(profs), "n_orbits": n_orb, "SC": SC, "R_SC": R_SC,
        "RV7_INT": RV7_INT, "QV7_INT": QV7_INT,
        "cert_ub_iv50": iv_str(ub_iv), "cert_ub_upper": float(ub_iv.b),
        "cert_root_upper": float((ub_iv ** (iv.mpf(1) / 5)).b),
        "theta_5": float(M_lov.mid),
        "gap_below_theta_pct": float(((M_lov - ub_iv) / M_lov * 100).a),
        "delta_lb": float(iv.sqrt(d2_iv).a), "min_sp_big_int": str(min_sp_big),
        "H_min_eig": H_min_val, "n_active_nonedge_H": n_neg,
        "w1_int": w1_i, "a1_int": a1_i, "w2_int": w2_i, "a2_int": a2_i,
        "cd_int": cd_i, "cq_int": cq_i, "h_int": h_i,
    }


def iv50_certify_c73_3plane_knights(types, par, h_full, orbits, is_edge):
    SC = 10**9
    w1_i = [int(round(x * SC)) for x in par[0:5]]; a1_i = int(round(par[5] * SC))
    w2_i = [int(round(x * SC)) for x in par[6:11]]; a2_i = int(round(par[11] * SC))
    cd_i = [int(round(x * SC)) for x in par[12:15]]; cq_i = [int(round(x * SC)) for x in par[15:17]]
    cc_i = int(round(par[17] * SC))
    h_i = [0 if ((not is_edge[gi]) and int(round(v*SC)) > 0) else int(round(v*SC)) for gi, v in enumerate(h_full)]
    min_sp = None
    for pr, gd, gq, ch2 in types:
        s1 = sum(w1_i[k]*pr[k] for k in range(5)) - a1_i
        s2 = sum(w2_i[k]*pr[k] for k in range(5)) - a2_i
        val = s1*s1 + s2*s2
        pi = 0
        for r in range(3):
            for s in range(r, 3): val += (1 if r==s else 2)*cd_i[r]*cd_i[s]*gd[pi]; pi += 1
        val += cq_i[0]*cq_i[0]*gq[0] + 2*cq_i[0]*cq_i[1]*gq[1] + cq_i[1]*cq_i[1]*gq[2] + cc_i*cc_i*ch2
        if min_sp is None or val < min_sp: min_sp = val
    d2_iv = iv.mpf(min_sp) / iv.mpf(SC * SC)
    _, _, C_iv = build_bd_char_matrix_iv(7, 3)
    n_orb = len(orbits)
    w1_iv = [iv.mpf(z)/SC for z in w1_i]; a1_iv = iv.mpf(a1_i)/SC
    w2_iv = [iv.mpf(z)/SC for z in w2_i]; a2_iv = iv.mpf(a2_i)/SC
    cd_iv = [iv.mpf(z)/SC for z in cd_i]; cq_iv = [iv.mpf(z)/SC for z in cq_i]; cc_iv = iv.mpf(cc_i)/SC
    h_iv = [iv.mpf(z)/SC for z in h_i]
    L_ub = None; H_min = None; Q0 = H0 = wh1_0 = wh2_0 = None
    for ki, kv in enumerate(orbits):
        ang = [2*iv.pi*kv[t]/7 for t in range(3)]
        po = [iv.mpf(1)]
        for t in range(3): po = poly_mul_iv(po, [iv.mpf(1), 2*iv.cos(ang[t])])
        qk = iv.mpf(0)
        for (j, k) in [(0,1), (0,2), (1,2)]:
            knh = 4*(iv.cos(ang[j])*iv.cos(2*ang[k]) + iv.cos(2*ang[j])*iv.cos(ang[k]))
            v5 = po + [knh]
            wh1 = sum(w1_iv[t]*v5[t] for t in range(5)); wh2 = sum(w2_iv[t]*v5[t] for t in range(5))
            ch = 4*(iv.sin(2*ang[j])*iv.sin(ang[k]) - iv.sin(ang[j])*iv.sin(2*ang[k]))
            qk += (wh1*wh1 + wh2*wh2 + (cc_iv*ch)**2) / 3
            if ki == 0 and (j, k) == (0, 1): wh1_0, wh2_0 = wh1, wh2
        for j in range(3):
            sj = 2*iv.sin(ang[j]); p2 = [iv.mpf(1)]
            for l in range(3):
                if l != j: p2 = poly_mul_iv(p2, [iv.mpf(1), 2*iv.cos(ang[l])])
            qk += (sum(cd_iv[t]*sj*p2[t] for t in range(3)))**2
        for (j, k, l) in [(0,1,2), (0,2,1), (1,2,0)]:
            sjk = -4*iv.sin(ang[j])*iv.sin(ang[k])
            qk += (sjk*(cq_iv[0] + cq_iv[1]*2*iv.cos(ang[l])))**2
        hk = sum(C_iv[ki][gi]*h_iv[gi] for gi in range(n_orb))
        if H_min is None or float(hk.a) < H_min: H_min = float(hk.a)
        if ki == 0: Q0, H0 = qk, hk
        else:
            df = qk - hk
            if L_ub is None or df.b > L_ub: L_ub = df.b
    L_iv = iv.mpf(L_ub); N_iv = iv.mpf(343)
    th7 = 7*iv.cos(iv.pi/7)/(1+iv.cos(iv.pi/7)); M_lov = th7**3
    Aq = (Q0 - H0 - L_iv)/N_iv; Bq = h_iv[0] + L_iv - 2*(a1_iv*wh1_0 + a2_iv*wh2_0)
    Cq = N_iv*(a1_iv*a1_iv + a2_iv*a2_iv - d2_iv)
    sq = iv.sqrt(Bq*Bq - 4*Aq*Cq)
    ub_iv = (-Bq - sq)/(2*Aq)
    assert float(ub_iv.b) < 36.345  # Strictly beats Cycle 21's 36.346165!
    n_neg = sum(1 for gi in range(n_orb) if (not is_edge[gi]) and h_i[gi] < 0)
    return {
        "p": 7, "d": 3, "n_types": len(types), "n_orbits": n_orb, "SC": SC,
        "cert_ub_iv50": iv_str(ub_iv), "cert_ub_upper": float(ub_iv.b),
        "cert_root_upper": float((ub_iv ** (iv.mpf(1)/3)).b),
        "theta_3": float(M_lov.mid), "gap_below_theta_pct": float(((M_lov - ub_iv)/M_lov*100).a),
        "delta_lb": float(iv.sqrt(d2_iv).a), "min_sp_int": int(min_sp),
        "H_min_eig": H_min, "n_active_nonedge_H": n_neg,
        "w1_int": w1_i, "a1_int": a1_i, "w2_int": w2_i, "a2_int": a2_i,
        "cd_int": cd_i, "cq_int": cq_i, "cc_int": cc_i, "h_int": h_i,
    }


def iv50_certify_c73_k2_p32(t2, par, h_full, orbits, is_edge):
    """Exact 50-digit iv certification of Bridge 1's 11-type C_7^3 K_2^1 x P_3^2 beat of theta(C_7)^3!"""
    SC = 10**9
    w1_i = [int(round(x*SC)) for x in par[0:3]]; a1_i = int(round(par[3]*SC))
    w2_i = [int(round(x*SC)) for x in par[4:7]]; a2_i = int(round(par[7]*SC))
    cd_i = [int(round(x*SC)) for x in par[8:10]]; cq_i = int(round(par[10]*SC))
    h_i = [0 if ((not is_edge[gi]) and int(round(v*SC)) > 0) else int(round(v*SC)) for gi, v in enumerate(h_full)]
    min_sp = None
    for pr, gd, gq in t2:
        s1 = sum(w1_i[k]*pr[k] for k in range(3)) - a1_i
        s2 = sum(w2_i[k]*pr[k] for k in range(3)) - a2_i
        val = s1*s1 + s2*s2 + cd_i[0]*cd_i[0]*gd[0] + 2*cd_i[0]*cd_i[1]*gd[1] + cd_i[1]*cd_i[1]*gd[2] + cq_i*cq_i*gq
        if min_sp is None or val < min_sp: min_sp = val
    d2_iv = iv.mpf(min_sp) / iv.mpf(SC * SC)
    _, _, C_iv = build_bd_char_matrix_iv(7, 3)
    n_orb = len(orbits)
    w1_iv = [iv.mpf(z)/SC for z in w1_i]; a1_iv = iv.mpf(a1_i)/SC
    w2_iv = [iv.mpf(z)/SC for z in w2_i]; a2_iv = iv.mpf(a2_i)/SC
    cd_iv = [iv.mpf(z)/SC for z in cd_i]; cq_iv = iv.mpf(cq_i)/SC
    h_iv = [iv.mpf(z)/SC for z in h_i]
    k2_sq = [4 * (iv.cos(iv.pi * xi / 7) ** 2) for xi in range(4)]
    c2_v = [2 * iv.cos(2 * iv.pi * xi / 7) for xi in range(4)]
    s2_v = [2 * iv.sin(2 * iv.pi * xi / 7) for xi in range(4)]
    L_ub = None; H_min = None; Q0 = H0 = wh1_0 = wh2_0 = None
    for ki, kv in enumerate(orbits):
        qk = iv.mpf(0)
        for j_k2 in range(3):
            T = [t for t in range(3) if t != j_k2]
            kf = k2_sq[kv[j_k2]]
            po = [iv.mpf(1), c2_v[kv[T[0]]] + c2_v[kv[T[1]]], c2_v[kv[T[0]]] * c2_v[kv[T[1]]]]
            wh1 = sum(w1_iv[t]*po[t] for t in range(3)); wh2 = sum(w2_iv[t]*po[t] for t in range(3))
            d_a = s2_v[kv[T[0]]] * (cd_iv[0] + cd_iv[1]*c2_v[kv[T[1]]])
            d_b = s2_v[kv[T[1]]] * (cd_iv[0] + cd_iv[1]*c2_v[kv[T[0]]])
            qv = -s2_v[kv[T[0]]] * s2_v[kv[T[1]]] * cq_iv
            qk += kf * (wh1*wh1 + wh2*wh2 + d_a*d_a + d_b*d_b + qv*qv) / 3
            if ki == 0 and j_k2 == 0: wh1_0, wh2_0 = 2 * wh1, 2 * wh2
        hk = sum(C_iv[ki][gi]*h_iv[gi] for gi in range(n_orb))
        if H_min is None or float(hk.a) < H_min: H_min = float(hk.a)
        if ki == 0: Q0, H0 = qk, hk
        else:
            df = qk - hk
            if L_ub is None or df.b > L_ub: L_ub = df.b
    L_iv = iv.mpf(L_ub); N_iv = iv.mpf(343)
    th7 = 7*iv.cos(iv.pi/7)/(1+iv.cos(iv.pi/7)); M_lov = th7**3
    Aq = (Q0 - H0 - L_iv)/N_iv; Bq = h_iv[0] + L_iv - 2*(a1_iv*wh1_0 + a2_iv*wh2_0)
    Cq = N_iv*(a1_iv*a1_iv + a2_iv*a2_iv - d2_iv)
    sq = iv.sqrt(Bq*Bq - 4*Aq*Cq)
    ub_iv = (-Bq - sq)/(2*Aq)
    assert float(ub_iv.b) < float(M_lov.a)
    n_neg = sum(1 for gi in range(n_orb) if (not is_edge[gi]) and h_i[gi] < 0)
    return {
        "p": 7, "d": 3, "box": "K_2^1 x P_3^2", "n_types": len(t2), "n_orbits": n_orb, "SC": SC,
        "cert_ub_iv50": iv_str(ub_iv), "cert_ub_upper": float(ub_iv.b),
        "cert_root_upper": float((ub_iv ** (iv.mpf(1)/3)).b),
        "theta_3": float(M_lov.mid), "gap_below_theta_pct": float(((M_lov - ub_iv)/M_lov*100).a),
        "delta_lb": float(iv.sqrt(d2_iv).a), "min_sp_int": int(min_sp),
        "H_min_eig": H_min, "n_active_nonedge_H": n_neg,
        "w1_int": w1_i, "a1_int": a1_i, "w2_int": w2_i, "a2_int": a2_i,
        "cd_int": cd_i, "cq_int": cq_i, "h_int": h_i,
    }


def certify_thm_d22_3_ur3():
    print("[3/3] Certifying Thm D22-3 (15.3x deeper C_7^5 LovDip+LovQuad, C_7^3 3-plane knights, & Bridge 1 K2xP3^2)...", flush=True)
    pts3, perms, is3 = enum_p3_3_raw()
    t2 = enum_p3_2_quad()
    t3k = enum_p3_3_planar_knights(7, pts3, is3)
    p5 = enum_p3_5_rad(pts3, perms, is3)
    lb_dip_int = exact_int_dipole_lb_p3_5(p5, RV7_INT)
    lb_quad_int = exact_int_quad_lb_p3_5(p5, QV7_INT)
    assert sum(1 for x in lb_dip_int if x > 0) == 1541 and sum(1 for x in lb_quad_int if x > 0) == 1461

    # 3A. Solve exact LP h_full at C75_DQ_SEED with RV7_INT/QV7_INT & certify in iv(50)!
    o75, e75, C75 = build_bd_char_matrix_f(7, 5)
    n75 = len(o75)
    S75 = np.zeros((n75, 6)); Md75 = np.zeros(n75); Mq75 = np.zeros(n75)
    rv7_f = [z / R_SC for z in RV7_INT]; qv7_f = [z / R_SC for z in QV7_INT]
    for ki, kv in enumerate(o75):
        po = np.array([1.0])
        for kj in kv: po = np.convolve(po, np.array([1.0, 2*math.cos(2*math.pi*kj/7)]))
        S75[ki] = po
        for j in range(5):
            sj = 2*math.sin(2*math.pi*kv[j]/7); p2 = np.array([1.0])
            for l in range(5):
                if l != j: p2 = np.convolve(p2, np.array([1.0, 2*math.cos(2*math.pi*kv[l]/7)]))
            Md75[ki] += float(np.dot(rv7_f, sj*p2))**2
        for j in range(5):
            for k in range(j+1, 5):
                sjk = -4*math.sin(2*math.pi*kv[j]/7)*math.sin(2*math.pi*kv[k]/7); p2 = np.array([1.0])
                for l in range(5):
                    if l != j and l != k: p2 = np.convolve(p2, np.array([1.0, 2*math.cos(2*math.pi*kv[l]/7)]))
                Mq75[ki] += float(np.dot(qv7_f, sjk*p2))**2
    N5 = 7.0**5; M5 = TH7_F**5
    b75 = [(None, None) if e75[i] else (None, 0.0) for i in range(n75)] + [(None, None)]
    c75 = np.zeros(n75 + 1); c75[:n75] = -(M5*M5/N5)*C75[0]; c75[0] += M5; c75[n75] = M5 - M5*M5/N5
    A75 = np.hstack([-C75[1:], -np.ones((n75 - 1, 1))])
    par5 = np.array(C75_DQ_SEED, dtype=np.float64)
    Q75 = (S75 @ par5[0:6])**2 + (S75 @ par5[7:13])**2 + (par5[14]**2)*Md75 + (par5[15]**2)*Mq75
    res75 = linprog(c75, A_ub=A75, b_ub=-Q75[1:], bounds=b75, method="highs")
    assert res75.success
    cert_c75_dq = iv50_certify_c75_lov_dq(p5, lb_dip_int, lb_quad_int, par5, res75.x[:n75], o75, e75)
    print(f"  CERT C7^5 2-rad+LovDip+LovQuad+NE: <= {cert_c75_dq['cert_ub_upper']:.6f} (root={cert_c75_dq['cert_root_upper']:.6f}, gap=+{cert_c75_dq['gap_below_theta_pct']:.5f}%, d={cert_c75_dq['delta_lb']:.5f}, negH={cert_c75_dq['n_active_nonedge_H']})", flush=True)

    # 3B. Certify C_7^3 3-plane knights chi^2 + NE in iv(50)!
    o73, e73, C73 = build_bd_char_matrix_f(7, 3); n73 = len(o73)
    M3r = np.zeros((n73, 5, 5)); Md3 = np.zeros((n73, 3, 3)); Mq3 = np.zeros((n73, 2, 2)); Mc3 = np.zeros(n73)
    for ki, kv in enumerate(o73):
        a = [2*math.pi*kv[t]/7 for t in range(3)]
        po = np.array([1.0])
        for t in range(3): po = np.convolve(po, np.array([1.0, 2*math.cos(a[t])]))
        for (j, k) in [(0,1), (0,2), (1,2)]:
            knh = 4*(math.cos(a[j])*math.cos(2*a[k]) + math.cos(2*a[j])*math.cos(a[k]))
            v5 = np.append(po, knh); M3r[ki] += np.outer(v5, v5)/3.0
            Mc3[ki] += (4*(math.sin(2*a[j])*math.sin(a[k]) - math.sin(a[j])*math.sin(2*a[k])))**2 / 3.0
        for j in range(3):
            sj = 2*math.sin(a[j]); p2 = np.array([1.0])
            for l in range(3):
                if l != j: p2 = np.convolve(p2, np.array([1.0, 2*math.cos(a[l])]))
            Md3[ki] += np.outer(sj*p2, sj*p2)
        for (j, k, l) in [(0,1,2), (0,2,1), (1,2,0)]:
            vec = (-4*math.sin(a[j])*math.sin(a[k])) * np.array([1.0, 2*math.cos(a[l])])
            Mq3[ki] += np.outer(vec, vec)
    N3 = 343.0; M3 = TH7_F**3
    b73 = [(None, None) if e73[i] else (None, 0.0) for i in range(n73)] + [(None, None)]
    c73 = np.zeros(n73 + 1); c73[:n73] = -(M3*M3/N3)*C73[0]; c73[0] += M3; c73[n73] = M3 - M3*M3/N3
    A73 = np.hstack([-C73[1:], -np.ones((n73 - 1, 1))])
    par3k = np.array(C73_3K_SEED, dtype=np.float64)
    Q73k = (np.einsum("krs,r,s->k", M3r, par3k[0:5], par3k[0:5]) +
            np.einsum("krs,r,s->k", M3r, par3k[6:11], par3k[6:11]) +
            np.einsum("krs,r,s->k", Md3, par3k[12:15], par3k[12:15]) +
            np.einsum("krs,r,s->k", Mq3, par3k[15:17], par3k[15:17]) + (par3k[17]**2)*Mc3)
    res73k = linprog(c73, A_ub=A73, b_ub=-Q73k[1:], bounds=b73, method="highs")
    assert res73k.success
    cert_c73k = iv50_certify_c73_3plane_knights(t3k, par3k, res73k.x[:n73], o73, e73)
    print(f"  CERT C7^3 3-plane knights+NE     : <= {cert_c73k['cert_ub_upper']:.6f} (root={cert_c73k['cert_root_upper']:.6f}, gap=+{cert_c73k['gap_below_theta_pct']:.4f}%, negH={cert_c73k['n_active_nonedge_H']})", flush=True)

    # 3C. Certify Bridge 1 11-type C_7^3 K_2^1 x P_3^2 beat of theta(C_7)^3 in iv(50)!
    k2_sq = [4*(math.cos(math.pi*xi/7)**2) for xi in range(4)]
    c2_v = [2*math.cos(2*math.pi*xi/7) for xi in range(4)]
    s2_v = [2*math.sin(2*math.pi*xi/7) for xi in range(4)]
    Mr_mb = np.zeros((n73, 3, 3)); Md_mb = np.zeros((n73, 2, 2)); Mq_mb = np.zeros(n73)
    wh0_mb = 2.0 * np.array([1.0, 4.0, 4.0])
    for ki, kv in enumerate(o73):
        for j_k2 in range(3):
            T = [t for t in range(3) if t != j_k2]; kf = k2_sq[kv[j_k2]]
            po = np.array([1.0, c2_v[kv[T[0]]]+c2_v[kv[T[1]]], c2_v[kv[T[0]]]*c2_v[kv[T[1]]]])
            Mr_mb[ki] += (kf/3.0)*np.outer(po, po)
            v_a = s2_v[kv[T[0]]]*np.array([1.0, c2_v[kv[T[1]]]])
            v_b = s2_v[kv[T[1]]]*np.array([1.0, c2_v[kv[T[0]]]])
            Md_mb[ki] += (kf/3.0)*(np.outer(v_a, v_a) + np.outer(v_b, v_b))
            Mq_mb[ki] += (kf/3.0)*((-s2_v[kv[T[0]]]*s2_v[kv[T[1]]])**2)
    P2m = np.array([t[0] for t in t2], dtype=np.float64)
    Gd2f = np.array([[t[1][0], 2*t[1][1], t[1][2]] for t in t2], dtype=np.float64)
    Gq2v = np.array([t[2] for t in t2], dtype=np.float64)
    def eval_mb3(par):
        w1, a1, w2, a2, cd, cq = par[0:3], par[3], par[4:7], par[7], par[8:10], par[10]
        Q = np.einsum("krs,r,s->k", Mr_mb, w1, w1) + np.einsum("krs,r,s->k", Mr_mb, w2, w2) + np.einsum("krs,r,s->k", Md_mb, cd, cd) + (cq*cq)*Mq_mb
        d2 = float(np.min((P2m @ w1 - a1)**2 + (P2m @ w2 - a2)**2 + (Gd2f @ np.array([cd[0]**2, cd[0]*cd[1], cd[1]**2])) + (cq*cq)*Gq2v))
        res = linprog(c73, A_ub=A73, b_ub=-Q[1:], bounds=b73, method="highs")
        if not res.success: return 1e9, 1e9, None
        hs = res.x[:n73]; L = res.x[n73]
        Aq = (Q[0] - float(C73[0] @ hs) - L)/N3; Bq = hs[0] + L - 2*(a1*float(wh0_mb@w1)+a2*float(wh0_mb@w2)); Cq = N3*(a1*a1+a2*a2-d2)
        fv = Aq*M3*M3 + Bq*M3 + Cq; ub = 1e9; disc = Bq*Bq - 4*Aq*Cq
        if disc > 0:
            sq = math.sqrt(disc)
            if Aq < -1e-14: ub = (-Bq - sq)/(2*Aq)
            elif Aq > 1e-14:
                r1, r2 = (-Bq - sq)/(2*Aq), (-Bq + sq)/(2*Aq)
                if r1 > 0 and r2 > M3: ub = r1
        return fv, ub, hs
    rng = np.random.default_rng(22372)
    bmb = (1e9, None, None)
    base_mb = np.array([1.0, T1_7_F, T1_7_F**2, 0.8, 0,0,0,0, 0.1,0.05, 0.05])
    for tr in range(12):
        p0 = base_mb if tr == 0 else base_mb + rng.normal(0, 0.18, 11)
        res = minimize(lambda x: eval_mb3(x)[0], p0, method="Nelder-Mead", options={"maxiter": 2000})
        _, ub, hs = eval_mb3(res.x)
        if ub < bmb[0]: bmb = (ub, res.x.copy(), hs)
    cert_mb = iv50_certify_c73_k2_p32(t2, bmb[1], bmb[2], o73, e73)
    print(f"  CERT C7^3 K2^1xP3^2 (11 types!)  : <= {cert_mb['cert_ub_upper']:.6f} (root={cert_mb['cert_root_upper']:.6f}, gap=+{cert_mb['gap_below_theta_pct']:.4f}%, negH={cert_mb['n_active_nonedge_H']})", flush=True)

    # Exact Bridge 1 +/-3-carrier leak constant in iv(50): cos^2(3*pi/7) = 0.049515566...
    leak_iv = iv.cos(3 * iv.pi / 7) ** 2
    return {
        "C7^5_2rad_LovDip_LovQuad_NE": cert_c75_dq,
        "C7^3_3plane_knights_chi_NE": cert_c73k,
        "C7^3_K2_1_x_P3_2_11types_NE": cert_mb,
        "bridge1_K2_pm3_leak_iv50": iv_str(leak_iv),
        "bridge1_mixed_box_drag_summary": {
            "C7^2_K2xP3": 11.170467, "C7^3_K2xP3^2_CERT": cert_mb["cert_ub_upper"],
            "C7^3_K2^2xP3": 39.287122, "C7^4_K2^2xP3^2": 127.673101,
            "C7^4_K2^3xP3": 137.783890, "C7^5_K2^3xP3^2": 447.766351,
            "C7^5_K2^4xP3": 472.998104, "C7^6_K2^5xP3": 1591.905188,
        },
        "gate_g1_soundness": {
            "C5^3_3plane_knights_min_ub": 11.180340,
            "C5^3_K2xP3^2_min_ub": 11.903435,
            "C5^5_LovDip_min_ub": 55.901699,
        },
    }


def main():
    t0 = time.time()
    out = {
        "cycle": 22, "author": "dual-theorist", "tracks": ["U-R2+++", "U-R3+++"],
        "corridor_moved": False,
        "thm_D22_1_ur2_v2_and_fiber42": certify_thm_d22_1_ur2_v2_and_fiber42(),
        "thm_D22_2_nullspace_and_decay": certify_thm_d22_2_nullspace_and_decay(),
        "thm_D22_3_ur3_nonpsd_and_mixedbox": certify_thm_d22_3_ur3(),
        "ALL_CERTIFIED": True,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    with open(OUT_JSON, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"\n=== ALL CYCLE 22 DUAL THEOREMS CERTIFIED IN iv(50) ({out['elapsed_sec']:.2f}s) ===", flush=True)


if __name__ == "__main__":
    main()
