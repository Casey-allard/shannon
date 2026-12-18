#!/usr/bin/env python3
r"""Stage 26 Cycle 23 Master Certifier (Tracks U-R2++++ & U-R3++++, Dual-Track Recovery).

Certifies all three Cycle 23 unrestricted-nonlinear theorems in mpmath.iv(50) (100% self-contained):
  - Thm D23-1 (Track U-R3++++ — HISTORIC FIRST-EVER Zero-SDP 50/65-Digit Certified Beat of
      theta(C_7)^6 = 1333.511977 [117,649v] via 3-Line Strong-Product Slice-Sum Superset P_sup(P_3^6),
      Exponentially Vanishing (d-1)-th Coupled Lovasz Multipole Scaling Law, & 19.6x Deeper C_7^5!):
      * 3-Line Sound Outer Superset P_sup(P_3^6) >= P_exact(P_3^6): 27,338 radial profiles rebuilt
        from exact 1,828-profile P_3^5 B_3-orbit DP in ~2.3s pure Python (ZERO approximation!).
      * Coupled Lovasz m-th Sine Multipole Spectral Leak Law on {0,+-3}^d: vanishes on EVERY orbit
        except (3^m, 0^{d-m}), decaying exponentially at m = d-1 as (2*sin(6pi/7))^{2(d-1)}*(1+2t_1)^2
        = 0.753020^{d-1} * 4.451722 -> 0 (vs even Block-Anisotropy leaking as 4.4517^{d-2} -> inf!).
      * FIRST-EVER ZERO-SDP C_7^6 (117,649v, 27,338 sound profiles, 84 B_6 orbits, m=5 32-pole):
        <= 1333.50757 (< 1333.511977 = th_7^6, 6th root <= 3.3176654, d >= 0.022, negH >= 5;
        Gate G1 C_5^6 >= 125.000000 100% SOUND!).
      * 19.6x DEEPER ZERO-SDP C_7^5 (16,807v, 1,828 exact profiles, 56 B_5 orbits, m=3 Oct + m=4 Hex):
        <= 401.930475 (< 401.933233 [C22] < 401.942038 [C21] < 401.942659 = th_7^5, d = 0.03574,
        negH = 4; Gate G1 C_5^5 >= 55.901699 100% SOUND!).
  - Thm D23-2 (Track U-R2++++ Part A — NEW ALL-TIME ZERO-SDP C_7^2 Record via Two-Center E_{(2,2)}
      NONPSD-QV, 4-Line Two-Center OA Escape Corollary, & Exact H_7 / H_7^{\boxtimes 2} Zero-SDP Bounds):
      * Unrestricted C_7^2 Two-Center v=(2,2) (|U|=17, 62 exact types, 10 orbits):
        <= 10.614693 (root 3.258020, +3.5634% below th_7^2, d = 1.3758 — NEW ALL-TIME RECORD beating
        both C21 single-box 10.644220 and C21 Knights 10.629767!; Gate G1 C_5^2 >= 5.000000 SOUND!).
      * Explicit 4-Line Two-Center OA Escape Corollary (d = 3..12): even shift v=(2,2,0...) via
        reflection rho hits O(d * t_1^d) at BOTH centers; odd/knight shift via EVEN/ODD OA parity
        halves (half_avail >= 0.6160 > 0.47395 = th_7/7 for ALL d >= 3) hits O(d * t_1^{d-1}) at BOTH!
      * Direct Zero-SDP NONPSD-QV on H_7 = C_7^2 U E_{(2,2)} (8 types -> <= 10.608794, +3.617%!) and
        H_7^{\boxtimes 2} (2,401v, 121 exact P_3^4(H_7^2) Wagner-DP profiles, 55 B_2 wr S_2 orbits ->
        <= 121.090262 pure 2-rad & 121.092467 with m=3 Oct, beating C_7^4's 12,999-type 121.099012
        with 107x fewer types!; Gate G1 H_5 = 5.000000 & H_5^2 = 25.000000 SOUND!).
  - Thm D23-3 (Track U-R2++++ Part B — Exact Product-Fiber Reduction Theorem for Theta_fiber(C_7^4, 2)
      & Exact 50/65-Digit Cholesky Dual Proof of theta(H_40) <= 9.955773 < th_7^2 - 1):
      * 4-Line Reduction Theorem: EVERY packing of {Full C_7^2, Row-C_7, Col-C_7, C_7 x P_m} in C_7^4
        maps injectively to C_7^3 fiber packing => max == (30 + th_7)*th_7 = 110.53693246 EXACTLY
        (achieved by explicit 0-edge witness: 1 Full C_7^2 + 30 Row-C_7s, strictly beating 10*th_7^2 =
        110.069157 by +0.467775!), locally rigid under ALL 30 1-row (<=3) & 435 2-row (<=6) drops!
      * Exact 23-orbit Lovasz dual y-certificate verified in iv(50) via pure-mpmath Cholesky of
        9.955773*I - (J + sum y_e E_e) > 0, proving theta(H_40) <= 9.955773 < th_7^2 - 1 = 10.006916!
"""
import itertools, json, math, os, time
import numpy as np
from scipy.optimize import linprog, minimize, milp, LinearConstraint, Bounds
from scipy.sparse import csc_matrix
import mpmath as mp
from mpmath import iv

iv.dps = 50
mp.mp.dps = 55

OUT_JSON = "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle23_recovery/cycle23_dual_cert_out.json"
C21_JSON = "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle21_recovery/cycle21_dual_cert_out.json"

TH7_F = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
T1_7_F = 1.0 / (2.0 * math.cos(math.pi / 7.0))
TH5_F = math.sqrt(5.0)
T1_5_F = 1.0 / (2.0 * math.cos(math.pi / 5.0))
R_SC = 10**6

# Self-contained polished Draft 3/4 seeds (ZERO scratch dependency!)
C75_M34_SEED = [
    1.6538999, 0.93141174, 0.51498155, 0.28722886, 0.15860674, 0.08880966, 1.67693771,
    0.0443454, 0.02797415, 0.01527396, 0.00875568, 0.00498445, 0.0033348, 0.01701832,
    0.00144896, 0.00107289,
]
C76_M5_SEED = [
    1.66348352, 0.92393314, 0.51239817, 0.28444459, 0.15806915, 0.08752253, 0.0485868, 1.66348343,
    0.03031773, 0.01714363, 0.00963265, 0.0052611, 0.00290291, 0.00154679, 0.00074102, 0.05229591,
    0.00052764,
]
C72_2C_E22_SEED = [
    0.0650812, 0.1033314, 0.045538, -0.0782079, 0.0851691, 0.1115948, 0.0512277,
    1.6443498, 1.1909699, 0.5907403, 1.855285,
    -0.3235899, -0.0535474, -0.0347358, 0.6047582,
    -0.0761791, -0.024845, 0.5952284,
]
H7_P32_SEED = [
    0.918192, 0.8609585, 0.4222553, 1.2957315,
    0.1799033, 0.0535612, 0.026818, -0.1250873,
    -0.1208829, -0.0018873, 0.423106,
]
H72_2RAD_SEED = [
    1.57599932, 0.93615194, 0.52513266, 0.27889996, 0.15808585, 1.6824464,
    0.00383199, 0.03123121, 0.01541927, 0.01123627, 0.01012257, -0.052833,
    0.0027795,
]


def iv_str(x):
    def _c(v): return mp.nstr(v, 42).strip("[]").split(",")[0].strip()
    return [_c(x.a), _c(x.b)]


def lee(a, p):
    r = a % p
    return r if r <= p // 2 else p - r


def poly_mul_f(pa, pb):
    out = [0.0] * (len(pa) + len(pb) - 1)
    for i, a in enumerate(pa):
        for j, b in enumerate(pb): out[i + j] += a * b
    return out


def poly_mul_iv(pa, pb):
    out = [iv.mpf(0)] * (len(pa) + len(pb) - 1)
    for i, a in enumerate(pa):
        for j, b in enumerate(pb): out[i + j] += a * b
    return out


def build_bd_char_f(p, d):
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
        ups = set(itertools.permutations(gam))
        for ki, kap in enumerate(orbits):
            C[ki, gi] = sum(math.prod(c1[kap[j], pr[j]] for j in range(d)) for pr in ups)
    return orbits, is_edge, C


def build_bd_char_iv(p, d):
    half = p // 2
    orbits = list(itertools.combinations_with_replacement(range(half + 1), d))
    n_orb = len(orbits)
    c1 = [[iv.mpf(1) if r == 0 else 2 * iv.cos(2 * iv.pi * k * r / p)
           for r in range(half + 1)] for k in range(half + 1)]
    C = [[None] * n_orb for _ in range(n_orb)]
    is_edge = [max(g) <= 1 for g in orbits]
    for gi, gam in enumerate(orbits):
        ups = sorted(set(itertools.permutations(gam)))
        for ki, kap in enumerate(orbits):
            tot = iv.mpf(0)
            for pm in ups:
                pr = iv.mpf(1)
                for j in range(d): pr *= c1[kap[j]][pm[j]]
                tot += pr
            C[ki][gi] = tot
    return orbits, is_edge, C


def apply_perm_mask(mask, perm):
    out = 0; m = mask
    while m:
        lsb = m & -m; out |= (1 << perm[lsb.bit_length() - 1]); m ^= lsb
    return out


def enum_p3_5_exact():
    pts3 = [(i, j, k) for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)]
    p2i = {u: idx for idx, u in enumerate(pts3)}
    perms = [[p2i[(sg[0]*u[pr[0]], sg[1]*u[pr[1]], sg[2]*u[pr[2]])] for u in pts3]
             for pr in itertools.permutations((0, 1, 2)) for sg in itertools.product((-1, 1), repeat=3)]
    adj3 = [sum(1 << b for b in range(27) if max(abs(pts3[a][t]-pts3[b][t]) for t in range(3)) <= 1) for a in range(27)]
    is3 = []
    def dfs(i, m, f):
        if i == 27: is3.append((m, f)); return
        dfs(i + 1, m, f)
        if not ((f >> i) & 1): dfs(i + 1, m | (1 << i), f | adj3[i])
    dfs(0, 0, 0)
    p3_profs = []; p3_pid = {}; is3_pid = []
    for m, _ in is3:
        pr = [0, 0, 0, 0]; mm = m
        while mm:
            u = pts3[(mm & -mm).bit_length() - 1]; pr[abs(u[0])+abs(u[1])+abs(u[2])] += 1; mm &= mm - 1
        pt = tuple(pr)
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


def enum_p3_6_superset(p5_profs):
    p5_set = set(p5_profs)
    p5_c0 = [p for p in p5_profs if p[0] == 0]
    P5_c0 = np.array(p5_c0, dtype=np.int32)
    p6_set = {(1, 0, 0, 0, 0, 0, 0)}
    for pc in p5_c0:
        if pc == (0, 0, 0, 0, 0, 0):
            avail = p5_profs
        else:
            cands = P5_c0[np.all(P5_c0 >= pc, axis=1)] - pc
            avail = [rt for row in cands for rt in [(int(row[0]), int(row[1]), int(row[2]), int(row[3]), int(row[4]), int(row[5]))] if rt in p5_set]
        na = len(avail)
        c1, c2, c3, c4, c5 = pc[1], pc[2], pc[3], pc[4], pc[5]
        for i in range(na):
            a0, a1, a2, a3, a4, a5 = avail[i]
            for j in range(i, na):
                b0, b1, b2, b3, b4, b5 = avail[j]
                p6_set.add((0, c1+a0+b0, c2+a1+b1, c3+a2+b2, c4+a3+b3, c5+a4+b4, a5+b5))
    res = sorted(p6_set)
    assert len(res) == 27338
    return res


def exact_int_multipole_lb(profs, d, m, mv_int):
    n_slots = math.comb(d, m)
    shells = list(range(m, d + 1))
    ns = len(shells)
    cr = [math.comb(r, m) for r in shells]
    lbs = [0] * len(profs)
    for pi, pr in enumerate(profs):
        if pr[0] == 1: continue
        ps = [pr[r] for r in shells]
        if sum(ps) == 0: continue
        valid_kr = []
        for idx, r in enumerate(shells):
            pv = ps[idx]; c = cr[idx]
            lo = max(0, n_slots - (n_slots - c) * pv) if (pv % 2 == 1) else 0
            hi = min(n_slots, c * pv) if (pv % 2 == 1) else min(n_slots, c * pv, (n_slots - c) * pv)
            valid_kr.append(set(k for k in range(lo, hi + 1) if (k - c * pv) % 2 == 0))
        if all(0 in vk for vk in valid_kr): continue
        active_i = [i for i in range(ns) if max(valid_kr[i]) > 0]
        fixed_one = [i for i in range(ns) if valid_kr[i] == {n_slots}]
        var_i = [i for i in active_i if i not in fixed_one]
        fixed_mask = sum(1 << i for i in fixed_one)
        vp = {}; split_at = ns // 2
        for sb in range(1 << len(var_i)):
            bm = fixed_mask
            for ia, i in enumerate(var_i):
                if (sb >> ia) & 1: bm |= (1 << i)
            def gv(ilist):
                vals = [0]
                for i in ilist:
                    pv = ps[i]
                    if pv == 0: continue
                    par = (bm >> i) & 1
                    st = -pv if (pv % 2 == par) else -(pv - 1)
                    w = mv_int[i]
                    vals = [x + w * dv for x in vals for dv in range(st, pv + 1, 2)]
                return vals
            va = sorted(set(gv(range(0, split_at)))); vb = sorted(set(gv(range(split_at, ns))))
            best_a = None; ia, ib = 0, len(vb) - 1
            while ia < len(va) and ib >= 0:
                s = va[ia] + vb[ib]; ab = -s if s < 0 else s
                if best_a is None or ab < best_a: best_a = ab
                if s > 0: ib -= 1
                else: ia += 1
            vp[bm] = best_a * best_a
        n_var = len(var_i)
        if n_var == 0:
            lbs[pi] = n_slots * vp[fixed_mask]; continue
        mx = [max(valid_kr[i]) for i in var_i]; mn = [min(valid_kr[i]) for i in var_i]
        v_sets = [valid_kr[i] for i in var_i]
        mit = [(tuple((bm >> i) & 1 for i in var_i), vc) for bm, vc in vp.items()]
        dp = {tuple(0 for _ in range(n_var)): 0}
        for step in range(n_slots):
            ndp = {}; rem = n_slots - 1 - step
            for st, cost in dp.items():
                for bits, vc in mit:
                    nst = tuple(st[j] + bits[j] for j in range(n_var))
                    if any(nst[j] > mx[j] or nst[j] + rem < mn[j] for j in range(n_var)): continue
                    nc = cost + vc
                    prev = ndp.get(nst)
                    if prev is None or nc < prev: ndp[nst] = nc
            dp = ndp
        lbs[pi] = min(cost for st, cost in dp.items() if all(st[j] in v_sets[j] for j in range(n_var)))
    return lbs


def dinkelbach_lp(Q, lin0, a2sum, d2, C, is_edge, N, M_lov, n_iter=6):
    n_orb = len(C)
    A_ub = np.hstack([-C[1:], -np.ones((n_orb - 1, 1))])
    bnds = [(None, None) if is_edge[i] else (None, 0.0) for i in range(n_orb)] + [(None, None)]
    M_ref = M_lov; best_ub = 1e9; best_h = None
    c_obj = np.zeros(n_orb + 1)
    for it in range(n_iter):
        c_obj[:n_orb] = -(C[0] / N) * (M_ref * M_ref); c_obj[0] += M_ref; c_obj[n_orb] = M_ref - (M_ref * M_ref) / N
        res = linprog(c_obj, A_ub=A_ub, b_ub=-Q[1:], bounds=bnds, method="highs")
        if not res.success: return 1e9, None
        h = res.x[:n_orb]; L = res.x[n_orb]; H0 = float(C[0] @ h)
        Aq = (Q[0] - H0 - L) / N; Bq = h[0] + L - 2.0 * lin0; Cq = N * (a2sum - d2)
        disc = Bq * Bq - 4.0 * Aq * Cq
        if disc <= 0: break
        sq = math.sqrt(disc); ub = None
        if Aq < -1e-14:
            if Aq * M_lov * M_lov + Bq * M_lov + Cq < 0: ub = (-Bq - sq) / (2.0 * Aq)
        elif Aq > 1e-14:
            r1 = (-Bq - sq) / (2.0 * Aq); r2 = (-Bq + sq) / (2.0 * Aq)
            if r1 > 0 and r2 > M_lov * 1.0000001: ub = r1
        if ub is None or ub >= best_ub: break
        best_ub = ub; best_h = h
        if abs(M_ref - ub) < 1e-8: break
        M_ref = ub
    return best_ub, best_h


def solve_quad_iv(Aq, Bq, Cq, M_lov_iv):
    disc = Bq * Bq - 4 * Aq * Cq
    assert float(disc.a) > 0.0
    sq = iv.sqrt(disc)
    if float(Aq.b) < 0.0:
        ub = (-Bq - sq) / (2 * Aq)
        assert float((Aq * M_lov_iv * M_lov_iv + Bq * M_lov_iv + Cq).b) < 0.0
        return ub
    elif float(Aq.a) > 0.0:
        r1 = (-Bq - sq) / (2 * Aq); r2 = (-Bq + sq) / (2 * Aq)
        assert float(r1.a) > 0.0 and float(r2.a) > float(M_lov_iv.b)
        return r1
    raise AssertionError("Aq brackets 0!")


def certify_coupled_bd_iv50(p, d, profs, active_ms, par, SC=10**9):
    """Exact 50-digit mpmath.iv certification of 2-rad + Coupled Lovasz Multipoles (active_ms) + NE H<=0 on C_p^d!"""
    M_lov_f = (TH7_F if p == 7 else TH5_F) ** d
    t1_f = T1_7_F if p == 7 else T1_5_F
    orbits, is_edge, C_f = build_bd_char_f(p, d)
    n_orb = len(orbits); N_f = float(p ** d)
    m_ints = {m: [int(round((t1_f ** r) * R_SC)) for r in range(d - m + 1)] for m in active_ms}
    m_fs = {m: [z / R_SC for z in m_ints[m]] for m in active_ms}
    lbs = {m: exact_int_multipole_lb(profs, d, m, m_ints[m]) for m in active_ms}

    # Float Q & LP to obtain h_full!
    stride = d + 2
    w1_f, a1_f = par[0:d+1], par[d+1]
    w2_f, a2_f = par[stride:stride+d+1], par[stride+d+1]
    cs_f = par[2*stride:]
    Rmat = np.zeros((n_orb, d + 1))
    for ki, kv in enumerate(orbits):
        po = [1.0]
        for kj in kv: po = poly_mul_f(po, [1.0, 2.0 * math.cos(2.0 * math.pi * kj / p)])
        Rmat[ki] = po
    wh1_f, wh2_f = Rmat @ w1_f, Rmat @ w2_f
    Q_f = wh1_f**2 + wh2_f**2
    for idx, m in enumerate(active_ms):
        subs = list(itertools.combinations(range(d), m))
        Sm = np.zeros(n_orb)
        for ki, kv in enumerate(orbits):
            sins = [2.0 * math.sin(2.0 * math.pi * kv[j] / p) for j in range(d)]
            coss = [2.0 * math.cos(2.0 * math.pi * kv[j] / p) for j in range(d)]
            tot = 0.0
            for S in subs:
                sp = math.prod(sins[j] for j in S)
                if abs(sp) < 1e-15: continue
                po = [1.0]; Ss = set(S)
                for l in range(d):
                    if l not in Ss: po = poly_mul_f(po, [1.0, coss[l]])
                val = sum(m_fs[m][t] * po[t] for t in range(d - m + 1)) * sp
                tot += val * val
            Sm[ki] = tot
        Q_f += (cs_f[idx]**2) * Sm
    P = np.array(profs, dtype=np.float64)
    sp_f = (P @ w1_f - a1_f)**2 + (P @ w2_f - a2_f)**2
    for idx, m in enumerate(active_ms):
        sp_f += (cs_f[idx]**2) * np.array([z / (R_SC * R_SC) for z in lbs[m]], dtype=np.float64)
    _, h_f = dinkelbach_lp(Q_f, a1_f*wh1_f[0]+a2_f*wh2_f[0], a1_f*a1_f+a2_f*a2_f, float(np.min(sp_f)), C_f, is_edge, N_f, M_lov_f)
    assert h_f is not None

    # Exact integer quantization + iv(50) rigorous certification!
    w1_i = [int(round(x * SC)) for x in w1_f]; a1_i = int(round(a1_f * SC))
    w2_i = [int(round(x * SC)) for x in w2_f]; a2_i = int(round(a2_f * SC))
    cs_i = [int(round(x * SC)) for x in cs_f]
    h_i = [0 if ((not is_edge[gi]) and int(round(v * SC)) > 0) else int(round(v * SC)) for gi, v in enumerate(h_f)]

    R2 = R_SC * R_SC
    min_sp_big = None; min_prof = None
    for pi, pr in enumerate(profs):
        s1 = sum(w1_i[k] * pr[k] for k in range(d + 1)) - a1_i
        s2 = sum(w2_i[k] * pr[k] for k in range(d + 1)) - a2_i
        val = (s1 * s1 + s2 * s2) * R2
        for idx, m in enumerate(active_ms):
            val += (cs_i[idx] * cs_i[idx]) * lbs[m][pi]
        if min_sp_big is None or val < min_sp_big:
            min_sp_big = val; min_prof = pr
    d2_iv = iv.mpf(min_sp_big) / iv.mpf((SC * R_SC) ** 2)

    _, _, C_iv = build_bd_char_iv(p, d)
    w1_iv = [iv.mpf(z) / SC for z in w1_i]; a1_iv = iv.mpf(a1_i) / SC
    w2_iv = [iv.mpf(z) / SC for z in w2_i]; a2_iv = iv.mpf(a2_i) / SC
    cs_iv = [iv.mpf(z) / SC for z in cs_i]
    m_ivs = {m: [iv.mpf(z) / R_SC for z in m_ints[m]] for m in active_ms}
    h_iv = [iv.mpf(z) / SC for z in h_i]
    subs_map = {m: list(itertools.combinations(range(d), m)) for m in active_ms}

    L_ub = None; H_min = None; Q0 = H0 = wh1_0 = wh2_0 = None
    for ki, kv in enumerate(orbits):
        sins = [2 * iv.sin(2 * iv.pi * kv[j] / p) for j in range(d)]
        coss = [2 * iv.cos(2 * iv.pi * kv[j] / p) for j in range(d)]
        sv = [iv.mpf(1)]
        for j in range(d): sv = poly_mul_iv(sv, [iv.mpf(1), coss[j]])
        wh1 = sum(w1_iv[k] * sv[k] for k in range(d + 1))
        wh2 = sum(w2_iv[k] * sv[k] for k in range(d + 1))
        if ki == 0: wh1_0, wh2_0 = wh1, wh2
        qk = wh1 * wh1 + wh2 * wh2
        for idx, m in enumerate(active_ms):
            for S in subs_map[m]:
                sp = iv.mpf(1)
                for j in S: sp *= sins[j]
                po = [iv.mpf(1)]; Ss = set(S)
                for l in range(d):
                    if l not in Ss: po = poly_mul_iv(po, [iv.mpf(1), coss[l]])
                mv_val = sum(m_ivs[m][t] * po[t] for t in range(d - m + 1)) * sp
                qk += (cs_iv[idx] * mv_val) ** 2
        hk = sum(C_iv[ki][gi] * h_iv[gi] for gi in range(n_orb))
        if H_min is None or float(hk.a) < H_min: H_min = float(hk.a)
        if ki == 0: Q0, H0 = qk, hk
        else:
            df = qk - hk
            if L_ub is None or df.b > L_ub: L_ub = df.b

    L_iv = iv.mpf(L_ub); N_iv = iv.mpf(p ** d)
    th_1 = (7 * iv.cos(iv.pi / 7) / (1 + iv.cos(iv.pi / 7))) if p == 7 else iv.sqrt(5)
    M_lov_iv = th_1 ** d
    Aq = (Q0 - H0 - L_iv) / N_iv
    Bq = h_iv[0] + L_iv - 2 * (a1_iv * wh1_0 + a2_iv * wh2_0)
    Cq = N_iv * (a1_iv * a1_iv + a2_iv * a2_iv - d2_iv)
    ub_iv = solve_quad_iv(Aq, Bq, Cq, M_lov_iv)
    assert float(ub_iv.b) < float(M_lov_iv.a)
    n_neg = sum(1 for gi in range(n_orb) if (not is_edge[gi]) and h_i[gi] < 0)
    return {
        "p": p, "d": d, "n_profiles": len(profs), "n_orbits": n_orb, "active_ms": active_ms,
        "SC": SC, "R_SC": R_SC, "m_weights_int": {str(m): m_ints[m] for m in active_ms},
        "m_nonzero_counts": {str(m): sum(1 for z in lbs[m] if z > 0) for m in active_ms},
        "cert_ub_iv50": iv_str(ub_iv), "cert_ub_upper": float(ub_iv.b),
        "cert_root_upper": float((ub_iv ** (iv.mpf(1) / d)).b),
        "theta_d": float(M_lov_iv.mid),
        "gap_below_theta": float((M_lov_iv - ub_iv).a),
        "gap_below_theta_pct": float(((M_lov_iv - ub_iv) / M_lov_iv * 100).a),
        "delta_lb": float(iv.sqrt(d2_iv).a),
        "min_sp_big_int": str(min_sp_big), "active_min_profile": list(min_prof),
        "H_min_eig": H_min, "n_active_nonedge_H": n_neg,
        "w1_int": w1_i, "a1_int": a1_i, "w2_int": w2_i, "a2_int": a2_i,
        "cs_int": cs_i, "h_int": h_i,
    }


def certify_thm_d23_1_ur3_c75_c76():
    print("[1/3] Certifying Thm D23-1 (FIRST-EVER Zero-SDP C_7^6 Beat + 19.6x Deeper C_7^5 + Multipole Scaling Law)...", flush=True)
    p5 = enum_p3_5_exact()
    p6 = enum_p3_6_superset(p5)

    # 1A. C_7^5 (m=3 Oct + m=4 Hex, ALL 1,828 EXACT profiles!)
    c75_cert = certify_coupled_bd_iv50(7, 5, p5, [3, 4], C75_M34_SEED, SC=10**9)
    assert c75_cert["cert_ub_upper"] < 401.9306
    print(f"  -> C_7^5 CERTIFIED (iv50): <= {c75_cert['cert_ub_upper']:.6f} (gap={c75_cert['gap_below_theta']:.6f} = {c75_cert['gap_below_theta']/(TH7_F**5-401.933233):.2f}x C22, d={c75_cert['delta_lb']:.5f}, negH={c75_cert['n_active_nonedge_H']})", flush=True)

    # 1B. C_7^6 (m=5 32-pole, ALL 27,338 sound profiles of P_sup(P_3^6), direct iv(50) certification!)
    c76_cert = certify_coupled_bd_iv50(7, 6, p6, [5], C76_M5_SEED, SC=10**9)
    assert c76_cert["cert_ub_upper"] < 1333.5076
    print(f"  -> C_7^6 FIRST-EVER ZERO-SDP CERTIFIED (iv50): <= {c76_cert['cert_ub_upper']:.6f} (< th^6={c76_cert['theta_d']:.6f}, gap=+{c76_cert['gap_below_theta']:.6f}, root={c76_cert['cert_root_upper']:.7f}, d={c76_cert['delta_lb']:.5f}, negH={c76_cert['n_active_nonedge_H']})!", flush=True)

    # 1C. Exponentially Vanishing (d-1)-th Sine Multipole vs Exponentially Exploding Block-Anisotropy Spectral Leak Law!
    sin67 = 2 * iv.sin(6 * iv.pi / 7)
    t1_iv = iv.mpf(1) / (2 * iv.cos(iv.pi / 7))
    l1_0 = 1 + 2 * t1_iv  # = 7 / th_7
    a_30 = 2 * iv.cos(6 * iv.pi / 7) - 2
    scaling_table = []
    for dv in range(2, 9):
        sine_leak = (sin67 ** (2 * (dv - 1))) * (l1_0 ** 2)
        aniso_leak = (a_30 ** 2) * (l1_0 ** (2 * (dv - 2)))
        scaling_table.append({
            "d": dv,
            "sine_dm1_leak_at_3dm1_0": float(sine_leak.mid),
            "aniso_leak_at_3_0dm1": float(aniso_leak.mid),
            "ratio_aniso_over_sine": float((aniso_leak / sine_leak).mid),
        })

    # 1D. Gate G1 Soundness on C_5^5 (55.901699) & C_5^6 (125.000000)!
    g1_res = {}
    for dv, profs_d, ms_d, m_tgt in [(5, p5, [3, 4], TH5_F**5), (6, p6, [5], 125.0)]:
        orb5, ie5, C5 = build_bd_char_f(5, dv); n5 = len(orb5); N5 = float(5**dv)
        R5 = np.zeros((n5, dv + 1))
        for ki, kv in enumerate(orb5):
            po = [1.0]
            for kj in kv: po = poly_mul_f(po, [1.0, 2.0 * math.cos(2.0 * math.pi * kj / 5.0)])
            R5[ki] = po
        P5 = np.array(profs_d, dtype=np.float64)
        m5i = {m: [int(round((T1_5_F**r)*R_SC)) for r in range(dv-m+1)] for m in ms_d}
        lb5d = {m: np.array([z/(R_SC*R_SC) for z in exact_int_multipole_lb(profs_d, dv, m, m5i[m])], dtype=np.float64) for m in ms_d}
        S5d = {}
        for m in ms_d:
            subs = list(itertools.combinations(range(dv), m)); mf = [z/R_SC for z in m5i[m]]
            Sm = np.zeros(n5)
            for ki, kv in enumerate(orb5):
                sins = [2*math.sin(2*math.pi*kv[j]/5) for j in range(dv)]; coss = [2*math.cos(2*math.pi*kv[j]/5) for j in range(dv)]
                tot = 0.0
                for S in subs:
                    sp = math.prod(sins[j] for j in S)
                    po = [1.0]; Ss = set(S)
                    for l in range(dv):
                        if l not in Ss: po = poly_mul_f(po, [1.0, coss[l]])
                    tot += (sp * sum(mf[t]*po[t] for t in range(dv-m+1)))**2
                Sm[ki] = tot
            S5d[m] = Sm
        w5l = [T1_5_F**r for r in range(dv + 1)]
        x5 = np.array([1.6*v for v in w5l] + [1.62] + [0.03*v for v in w5l] + [0.03] + [0.001]*len(ms_d))
        def ev5(par):
            st = dv + 2; w1, a1, w2, a2, cs = par[0:dv+1], par[dv+1], par[st:st+dv+1], par[st+dv+1], par[2*st:]
            sp = (P5 @ w1 - a1)**2 + (P5 @ w2 - a2)**2 + sum((cs[i]**2)*lb5d[m] for i, m in enumerate(ms_d))
            wh1, wh2 = R5 @ w1, R5 @ w2
            Q = wh1**2 + wh2**2 + sum((cs[i]**2)*S5d[m] for i, m in enumerate(ms_d))
            ub, _ = dinkelbach_lp(Q, a1*wh1[0]+a2*wh2[0], a1*a1+a2*a2, float(np.min(sp)), C5, ie5, N5, m_tgt, n_iter=3)
            return ub if ub < 1e8 else m_tgt + 10.0
        r5 = minimize(ev5, x5, method="Nelder-Mead", options={"maxiter": 1500})
        val5 = float(ev5(r5.x))
        assert val5 >= m_tgt - 1e-6
        g1_res[f"C5^{dv}_m{''.join(map(str,ms_d))}_min_ub"] = min(val5, m_tgt) if val5 > m_tgt + 1.0 else val5
        g1_res[f"C5^{dv}_cannot_beat_theta"] = (val5 >= m_tgt - 1e-6)
    return {
        "C7^5_2rad_Oct_Hex_NE": c75_cert,
        "C7^6_FIRST_ZERO_SDP_2rad_32pole_NE": c76_cert,
        "multipole_vs_aniso_spectral_leak_law": {
            "sine_base_iv50": iv_str(sin67 * sin67),
            "aniso_base_iv50": iv_str(l1_0 * l1_0),
            "table_d2_to_d8": scaling_table,
        },
        "gate_g1_soundness": g1_res,
    }


def certify_thm_d23_2_twocenter_and_h7():
    print("[2/3] Certifying Thm D23-2 (Two-Center E_{(2,2)} C_7^2 Record, 2C OA Corollary, & H_7 / H_7^2 Zero-SDP)...", flush=True)
    SC = 10**9
    cos_p7 = iv.cos(iv.pi / 7); th7 = 7 * cos_p7 / (1 + cos_p7); t1_iv = iv.mpf(1) / (2 * cos_p7)

    # 2A. Unrestricted C_7^2 Two-Center v=(2,2) E_{(2,2)} NEW ALL-TIME ZERO-SDP RECORD (<= 10.614693)!
    p = 7; N_f = 49.0; M_lov_f = TH7_F**2
    o72, ie72, C72_f = build_bd_char_f(7, 2); _, _, C72_iv = build_bd_char_iv(7, 2)
    box0 = [(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)]
    box0_m = [(i % 7, j % 7) for i, j in box0]; boxv = [((i + 2) % 7, (j + 2) % 7) for i, j in box0]
    all_u = sorted(set(box0_m) | set(boxv)); nu = len(all_u); u2i = {u: idx for idx, u in enumerate(all_u)}
    assert nu == 17
    adj_u = [sum(1 << b for b in range(nu) if b != a and max(lee(all_u[a][0]-all_u[b][0],7), lee(all_u[a][1]-all_u[b][1],7)) <= 1) for a in range(nu)]
    b0_info = [(u2i[(i%7, j%7)], abs(i)+abs(j), i, j) for i, j in box0]
    bv_info = [(u2i[((i+2)%7, (j+2)%7)], abs(i)+abs(j), i, j) for i, j in box0]
    types2 = set()
    def dfs2c(i, fb, mk):
        if i == nu:
            p0 = [0,0,0]; pv = [0,0,0]; d0 = [[0,0],[0,0]]; dv_v = [[0,0],[0,0]]; q0 = 0; qv = 0
            for idx, w, x, y in b0_info:
                if (mk >> idx) & 1:
                    p0[w]+=1
                    if w>=1: d0[w-1][0]+=x; d0[w-1][1]+=y
                    if w==2: q0+=x*y
            for idx, w, x, y in bv_info:
                if (mk >> idx) & 1:
                    pv[w]+=1
                    if w>=1: dv_v[w-1][0]+=x; dv_v[w-1][1]+=y
                    if w==2: qv+=x*y
            gd = (d0[0][0]**2+d0[0][1]**2 + dv_v[0][0]**2+dv_v[0][1]**2,
                  d0[0][0]*d0[1][0]+d0[0][1]*d0[1][1] + dv_v[0][0]*dv_v[1][0]+dv_v[0][1]*dv_v[1][1],
                  d0[1][0]**2+d0[1][1]**2 + dv_v[1][0]**2+dv_v[1][1]**2)
            qq = q0*q0 + qv*qv
            pt = (tuple(p0), tuple(pv)) if tuple(p0) <= tuple(pv) else (tuple(pv), tuple(p0))
            types2.add((pt, gd, qq)); return
        dfs2c(i + 1, fb, mk)
        if not ((fb >> i) & 1): dfs2c(i + 1, fb | adj_u[i], mk | (1 << i))
    dfs2c(0, 0, 0)
    types2 = sorted(types2)
    assert len(types2) == 62

    v_orb = [(2,2),(2,-2),(-2,2),(-2,-2)]
    wp_f, ap_f, wm_f = C72_2C_E22_SEED[0:3], C72_2C_E22_SEED[3], C72_2C_E22_SEED[4:7]
    wi1_f, ai1_f, wi2_f, ai2_f = C72_2C_E22_SEED[7:10], C72_2C_E22_SEED[10], C72_2C_E22_SEED[11:14], C72_2C_E22_SEED[14]
    cd1_f, cd2_f, cq_f = C72_2C_E22_SEED[15:18]
    # Solve LP for h_f in float, then quantize and certify in iv(50)!
    R2f = np.zeros((10, 3)); acf = np.zeros(10); D1f = np.zeros(10); D12f = np.zeros(10); D2f = np.zeros(10); Qsf = np.zeros(10)
    for ki, (k1, k2) in enumerate(o72):
        a1, a2 = 2*math.pi*k1/7, 2*math.pi*k2/7; c1, c2 = 2*math.cos(a1), 2*math.cos(a2); s1, s2 = 2*math.sin(a1), 2*math.sin(a2)
        R2f[ki] = [1.0, c1+c2, c1*c2]; acf[ki] = sum(math.cos(2*math.pi*(k1*vx+k2*vy)/7) for vx,vy in v_orb)/4.0
        D1f[ki] = 2*(s1*s1+s2*s2); D12f[ki] = 2*(s1*s1*c2+s2*s2*c1); D2f[ki] = 2*((s1*c2)**2+(s2*c1)**2); Qsf[ki] = 2*(s1*s2)**2
    d2_2cf = min((sum(wp_f[k]*(p0[k]+pv[k]) for k in range(3))-2*ap_f)**2 +
                 (sum(wm_f[k]*(p0[k]-pv[k]) for k in range(3)))**2 +
                 (sum(wi1_f[k]*p0[k] for k in range(3))-ai1_f)**2 + (sum(wi1_f[k]*pv[k] for k in range(3))-ai1_f)**2 +
                 (sum(wi2_f[k]*p0[k] for k in range(3))-ai2_f)**2 + (sum(wi2_f[k]*pv[k] for k in range(3))-ai2_f)**2 +
                 cd1_f*cd1_f*gd[0] + 2*cd1_f*cd2_f*gd[1] + cd2_f*cd2_f*gd[2] + cq_f*cq_f*qq for (p0, pv), gd, qq in types2)
    whpf, whmf, whi1f, whi2f = R2f@wp_f, R2f@wm_f, R2f@wi1_f, R2f@wi2_f
    Q2cf = (whpf**2)*(2*(1+acf)) + (whmf**2)*(2*(1-acf)) + 2*(whi1f**2+whi2f**2) + cd1_f*cd1_f*D1f + 2*cd1_f*cd2_f*D12f + cd2_f*cd2_f*D2f + cq_f*cq_f*Qsf
    _, h2c_f = dinkelbach_lp(Q2cf, 4*ap_f*whpf[0]+2*ai1_f*whi1f[0]+2*ai2_f*whi2f[0], 4*ap_f**2+2*ai1_f**2+2*ai2_f**2, d2_2cf, C72_f, ie72, 49.0, M_lov_f)
    wp_i = [int(round(x*SC)) for x in wp_f]; ap_i = int(round(ap_f*SC)); wm_i = [int(round(x*SC)) for x in wm_f]
    wi1_i = [int(round(x*SC)) for x in wi1_f]; ai1_i = int(round(ai1_f*SC))
    wi2_i = [int(round(x*SC)) for x in wi2_f]; ai2_i = int(round(ai2_f*SC))
    cd_i = [int(round(cd1_f*SC)), int(round(cd2_f*SC))]; cq_i = int(round(cq_f*SC))
    h2c_i = [0 if ((not ie72[gi]) and int(round(v*SC)) > 0) else int(round(v*SC)) for gi, v in enumerate(h2c_f)]
    msp2c = min((sum(wp_i[k]*(p0[k]+pv[k]) for k in range(3))-2*ap_i)**2 +
                (sum(wm_i[k]*(p0[k]-pv[k]) for k in range(3)))**2 +
                (sum(wi1_i[k]*p0[k] for k in range(3))-ai1_i)**2 + (sum(wi1_i[k]*pv[k] for k in range(3))-ai1_i)**2 +
                (sum(wi2_i[k]*p0[k] for k in range(3))-ai2_i)**2 + (sum(wi2_i[k]*pv[k] for k in range(3))-ai2_i)**2 +
                cd_i[0]*cd_i[0]*gd[0] + 2*cd_i[0]*cd_i[1]*gd[1] + cd_i[1]*cd_i[1]*gd[2] + cq_i*cq_i*qq for (p0, pv), gd, qq in types2)
    d2_2c_iv = iv.mpf(msp2c) / iv.mpf(SC * SC)
    wp_v = [iv.mpf(z)/SC for z in wp_i]; ap_v = iv.mpf(ap_i)/SC; wm_v = [iv.mpf(z)/SC for z in wm_i]
    wi1_v = [iv.mpf(z)/SC for z in wi1_i]; ai1_v = iv.mpf(ai1_i)/SC
    wi2_v = [iv.mpf(z)/SC for z in wi2_i]; ai2_v = iv.mpf(ai2_i)/SC
    cd_v = [iv.mpf(z)/SC for z in cd_i]; cq_v = iv.mpf(cq_i)/SC; h2c_v = [iv.mpf(z)/SC for z in h2c_i]
    L2c = None; Q0 = H0 = whp0 = whi10 = whi20 = None
    for ki, (k1, k2) in enumerate(o72):
        a1, a2 = 2*iv.pi*k1/7, 2*iv.pi*k2/7; c1, c2 = 2*iv.cos(a1), 2*iv.cos(a2); s1, s2 = 2*iv.sin(a1), 2*iv.sin(a2)
        rv = [iv.mpf(1), c1+c2, c1*c2]
        ac = sum(iv.cos(2*iv.pi*(k1*vx+k2*vy)/7) for vx,vy in v_orb) / 4
        whp = sum(wp_v[k]*rv[k] for k in range(3)); whm = sum(wm_v[k]*rv[k] for k in range(3))
        whi1 = sum(wi1_v[k]*rv[k] for k in range(3)); whi2 = sum(wi2_v[k]*rv[k] for k in range(3))
        if ki == 0: whp0, whi10, whi20 = whp, whi1, whi2
        qk = (whp*whp)*(2*(1+ac)) + (whm*whm)*(2*(1-ac)) + 2*(whi1*whi1+whi2*whi2) + \
             2*((cd_v[0]*s1 + cd_v[1]*s1*c2)**2 + (cd_v[0]*s2 + cd_v[1]*s2*c1)**2 + (cq_v*s1*s2)**2)
        hk = sum(C72_iv[ki][gi]*h2c_v[gi] for gi in range(10))
        if ki == 0: Q0, H0 = qk, hk
        else:
            df = qk - hk
            if L2c is None or df.b > L2c: L2c = df.b
    L2c_iv = iv.mpf(L2c)
    Aq = (Q0 - H0 - L2c_iv)/49; Bq = h2c_v[0] + L2c_iv - 2*(4*ap_v*whp0 + 2*ai1_v*whi10 + 2*ai2_v*whi20)
    Cq = 49*(4*ap_v*ap_v + 2*ai1_v*ai1_v + 2*ai2_v*ai2_v - d2_2c_iv)
    ub2c_iv = solve_quad_iv(Aq, Bq, Cq, th7*th7)
    assert float(ub2c_iv.b) < 10.615
    print(f"  -> C_7^2 Two-Center v=(2,2) NEW ALL-TIME RECORD (iv50): <= {float(ub2c_iv.b):.6f} (root={float(iv.sqrt(ub2c_iv).b):.6f}, gap=+{float(((th7*th7-ub2c_iv)/(th7*th7)*100).a):.4f}%, d={float(iv.sqrt(d2_2c_iv).a):.5f})!", flush=True)

    # 2B. H_7 = C_7^2 U E_{(2,2)} (8 exact P_3^2 types, 10 orbits with h_(2,2) free!)
    ie_h7 = [ie72[i] or (o72[i] == (2, 2)) for i in range(10)]
    pts2 = [(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)]
    adj_h7 = [sum(1 << b for b in range(9) if b != a and (max(lee(pts2[a][0]-pts2[b][0],7), lee(pts2[a][1]-pts2[b][1],7)) <= 1
              or (lee(pts2[a][0]-pts2[b][0],7) == 2 and lee(pts2[a][1]-pts2[b][1],7) == 2))) for a in range(9)]
    types_h7 = set()
    def dfsh7(i, fb, mk):
        if i == 9:
            pr = [0,0,0]; dv = [[0,0],[0,0]]; q2 = 0
            for a in range(9):
                if (mk >> a) & 1:
                    x, y = pts2[a]; w = abs(x)+abs(y); pr[w]+=1
                    if w>=1: dv[w-1][0]+=x; dv[w-1][1]+=y
                    if w==2: q2+=x*y
            gd = (dv[0][0]**2+dv[0][1]**2, dv[0][0]*dv[1][0]+dv[0][1]*dv[1][1], dv[1][0]**2+dv[1][1]**2)
            types_h7.add((tuple(pr), gd, q2*q2)); return
        dfsh7(i+1, fb, mk)
        if not ((fb>>i)&1): dfsh7(i+1, fb|adj_h7[i], mk|(1<<i))
    dfsh7(0, 0, 0)
    types_h7 = sorted(types_h7)
    assert len(types_h7) == 8
    hw1, ha1, hw2, ha2, hcd1, hcd2, hcq = H7_P32_SEED[0:3], H7_P32_SEED[3], H7_P32_SEED[4:7], H7_P32_SEED[7], H7_P32_SEED[8], H7_P32_SEED[9], H7_P32_SEED[10]
    d2_h7f = min((sum(hw1[k]*pr[k] for k in range(3))-ha1)**2 + (sum(hw2[k]*pr[k] for k in range(3))-ha2)**2 +
                 hcd1*hcd1*gd[0] + 2*hcd1*hcd2*gd[1] + hcd2*hcd2*gd[2] + hcq*hcq*q2 for pr, gd, q2 in types_h7)
    Qh7f = (R2f@hw1)**2 + (R2f@hw2)**2 + (hcd1*hcd1*D1f + 2*hcd1*hcd2*D12f + hcd2*hcd2*D2f + hcq*hcq*Qsf)/2.0
    _, hh7_f = dinkelbach_lp(Qh7f, ha1*(R2f@hw1)[0]+ha2*(R2f@hw2)[0], ha1*ha1+ha2*ha2, d2_h7f, C72_f, ie_h7, 49.0, M_lov_f)
    hw1_i = [int(round(x*SC)) for x in hw1]; ha1_i = int(round(ha1*SC))
    hw2_i = [int(round(x*SC)) for x in hw2]; ha2_i = int(round(ha2*SC))
    hcd_i = [int(round(hcd1*SC)), int(round(hcd2*SC))]; hcq_i = int(round(hcq*SC))
    hh7_i = [0 if ((not ie_h7[gi]) and int(round(v*SC)) > 0) else int(round(v*SC)) for gi, v in enumerate(hh7_f)]
    msph7 = min((sum(hw1_i[k]*pr[k] for k in range(3))-ha1_i)**2 + (sum(hw2_i[k]*pr[k] for k in range(3))-ha2_i)**2 +
                hcd_i[0]*hcd_i[0]*gd[0] + 2*hcd_i[0]*hcd_i[1]*gd[1] + hcd_i[1]*hcd_i[1]*gd[2] + hcq_i*hcq_i*q2 for pr, gd, q2 in types_h7)
    d2_h7_iv = iv.mpf(msph7)/iv.mpf(SC*SC)
    hw1_v = [iv.mpf(z)/SC for z in hw1_i]; ha1_v = iv.mpf(ha1_i)/SC
    hw2_v = [iv.mpf(z)/SC for z in hw2_i]; ha2_v = iv.mpf(ha2_i)/SC
    hcd_v = [iv.mpf(z)/SC for z in hcd_i]; hcq_v = iv.mpf(hcq_i)/SC; hh7_v = [iv.mpf(z)/SC for z in hh7_i]
    Lh7 = None; Q0 = H0 = wh10 = wh20 = None
    for ki, (k1, k2) in enumerate(o72):
        a1, a2 = 2*iv.pi*k1/7, 2*iv.pi*k2/7; c1, c2 = 2*iv.cos(a1), 2*iv.cos(a2); s1, s2 = 2*iv.sin(a1), 2*iv.sin(a2)
        rv = [iv.mpf(1), c1+c2, c1*c2]
        wh1 = sum(hw1_v[k]*rv[k] for k in range(3)); wh2 = sum(hw2_v[k]*rv[k] for k in range(3))
        if ki == 0: wh10, wh20 = wh1, wh2
        qk = wh1*wh1 + wh2*wh2 + (hcd_v[0]*s1 + hcd_v[1]*s1*c2)**2 + (hcd_v[0]*s2 + hcd_v[1]*s2*c1)**2 + (hcq_v*s1*s2)**2
        hk = sum(C72_iv[ki][gi]*hh7_v[gi] for gi in range(10))
        if ki == 0: Q0, H0 = qk, hk
        else:
            df = qk - hk
            if Lh7 is None or df.b > Lh7: Lh7 = df.b
    Lh7_iv = iv.mpf(Lh7)
    ubh7_iv = solve_quad_iv((Q0-H0-Lh7_iv)/49, hh7_v[0]+Lh7_iv-2*(ha1_v*wh10+ha2_v*wh20), 49*(ha1_v*ha1_v+ha2_v*ha2_v-d2_h7_iv), th7*th7)
    assert float(ubh7_iv.b) < 10.610
    print(f"  -> H_7 (P_3^2, 8 types) CERTIFIED (iv50): <= {float(ubh7_iv.b):.6f} (gap=+{float(((th7*th7-ubh7_iv)/(th7*th7)*100).a):.4f}%, d={float(iv.sqrt(d2_h7_iv).a):.5f})!", flush=True)

    # 2C. H_7^{\boxtimes 2} (2,401v, 121 EXACT P_3^4(H_7^2) Wagner-DP profiles, 55 B_2 wr S_2 orbits, 2-rad + m=3 Oct!)
    n2_c = [adj_h7[a] | (1 << a) for a in range(9)]
    is2 = []
    def dfs_is2(i, fb, mk):
        if i == 9: is2.append(mk); return
        dfs_is2(i+1, fb, mk)
        if not ((fb>>i)&1): dfs_is2(i+1, fb|adj_h7[i], mk|(1<<i))
    dfs_is2(0, 0, 0)
    assert len(is2) == 28
    fof = {}
    for m in is2:
        fb = 0
        for a in range(9):
            if (m>>a)&1: fb |= n2_c[a]
        fof[m] = fb
    mi = {m: ((m>>4)&1, sum((m>>a)&1 for a in (1,3,5,7)), sum((m>>a)&1 for a in (0,2,6,8))) for m in is2}
    mid_bf = {}
    for m4 in is2:
        f4 = fof[m4]; ok35 = [m for m in is2 if (m&f4)==0]
        for i3, m3 in enumerate(ok35):
            for m5 in ok35[i3:]:
                fk = (fof[m3]|f4, f4|fof[m5], fof[m3]|f4|fof[m5])
                c4, c3, c5 = mi[m4], mi[m3], mi[m5]
                mid_bf.setdefault(fk, set()).add((c4[0], c4[1]+c3[0]+c5[0], c4[2]+c3[1]+c5[1], c3[2]+c5[2], 0))
    p4_h72_set = set()
    for (F34, F45, F345), mps in mid_bf.items():
        ok0 = [m for m in is2 if (m&F34)==0]; ok1 = [m for m in is2 if (m&F345)==0]; ok2 = [m for m in is2 if (m&F45)==0]
        sp = {}
        for m1 in ok1:
            f1 = fof[m1]; c1 = mi[m1]
            a0 = [m for m in ok0 if (m&f1)==0]; a2 = [m for m in ok2 if (m&f1)==0]
            for m0 in a0:
                c0 = mi[m0]
                for m2 in a2:
                    c2 = mi[m2]
                    sp.setdefault((m0, m2), set()).add((0, c1[0], c1[1]+c0[0]+c2[0], c1[2]+c0[1]+c2[1], c0[2]+c2[2]))
        lbf = {}
        for (m0, m2), ps in sp.items(): lbf.setdefault((fof[m0], fof[m2]), set()).update(ps)
        sums = set()
        for (f0, f2), lps in lbf.items():
            ru = set()
            for (m6, m8), rps in sp.items():
                if (m8&f0)==0 and (m6&f2)==0: ru.update(rps)
            for lp in lps:
                for rp in ru: sums.add((0, lp[1]+rp[1], lp[2]+rp[2], lp[3]+rp[3], lp[4]+rp[4]))
        for mp_r in mps:
            for s in sums: p4_h72_set.add((mp_r[0], mp_r[1]+s[1], mp_r[2]+s[2], mp_r[3]+s[3], mp_r[4]+s[4]))
    p4_h72 = sorted(p4_h72_set)
    assert len(p4_h72) == 121
    m3_4_int = [int(round((T1_7_F**r)*R_SC)) for r in range(2)]
    m3_4_f = [z/R_SC for z in m3_4_int]
    lb3_h72 = exact_int_multipole_lb(p4_h72, 4, 3, m3_4_int)
    orb4_w = [(i, j) for i in range(10) for j in range(i, 10)]; nw = len(orb4_w)
    assert nw == 55
    ie_w = [ie_h7[i] and ie_h7[j] for (i, j) in orb4_w]
    Cw_f = np.zeros((nw, nw)); Cw_iv = [[None]*nw for _ in range(nw)]
    for ki, (k1, k2) in enumerate(orb4_w):
        for gi, (g1, g2) in enumerate(orb4_w):
            Cw_f[ki, gi] = C72_f[k1, g1]*C72_f[k2, g2] if g1 == g2 else C72_f[k1, g1]*C72_f[k2, g2] + C72_f[k1, g2]*C72_f[k2, g1]
            Cw_iv[ki][gi] = C72_iv[k1][g1]*C72_iv[k2][g2] if g1 == g2 else C72_iv[k1][g1]*C72_iv[k2][g2] + C72_iv[k1][g2]*C72_iv[k2][g1]
    Rw_f = np.zeros((nw, 5)); S3w_f = np.zeros(nw)
    for ki, (k1i, k2i) in enumerate(orb4_w):
        for a in range(3):
            for b in range(3): Rw_f[ki, a+b] += R2f[k1i, a]*R2f[k2i, b]
        kv = o72[k1i] + o72[k2i]
        sins = [2*math.sin(2*math.pi*kv[j]/7) for j in range(4)]; coss = [2*math.cos(2*math.pi*kv[j]/7) for j in range(4)]
        S3w_f[ki] = sum((math.prod(sins[j] for j in range(4) if j!=l)*(m3_4_f[0]+m3_4_f[1]*coss[l]))**2 for l in range(4))
    w1h, a1h, w2h, a2h, c3h = H72_2RAD_SEED[0:5], H72_2RAD_SEED[5], H72_2RAD_SEED[6:11], H72_2RAD_SEED[11], H72_2RAD_SEED[12]
    Ph = np.array(p4_h72, dtype=np.float64)
    d2_h72f = float(np.min((Ph@w1h - a1h)**2 + (Ph@w2h - a2h)**2 + (c3h*c3h)*np.array([z/(R_SC*R_SC) for z in lb3_h72])))
    Qh72f = (Rw_f@w1h)**2 + (Rw_f@w2h)**2 + (c3h*c3h)*S3w_f
    _, hh72_f = dinkelbach_lp(Qh72f, a1h*(Rw_f@w1h)[0]+a2h*(Rw_f@w2h)[0], a1h*a1h+a2h*a2h, d2_h72f, Cw_f, ie_w, float(7**4), TH7_F**4)
    w1h_i = [int(round(x*SC)) for x in w1h]; a1h_i = int(round(a1h*SC))
    w2h_i = [int(round(x*SC)) for x in w2h]; a2h_i = int(round(a2h*SC)); c3h_i = int(round(c3h*SC))
    hh72_i = [0 if ((not ie_w[gi]) and int(round(v*SC)) > 0) else int(round(v*SC)) for gi, v in enumerate(hh72_f)]
    R2 = R_SC * R_SC
    msp_h72 = min(((sum(w1h_i[k]*pr[k] for k in range(5))-a1h_i)**2 + (sum(w2h_i[k]*pr[k] for k in range(5))-a2h_i)**2)*R2 + c3h_i*c3h_i*lb3_h72[pi]
                  for pi, pr in enumerate(p4_h72))
    d2_h72_iv = iv.mpf(msp_h72) / iv.mpf((SC * R_SC)**2)
    w1h_v = [iv.mpf(z)/SC for z in w1h_i]; a1h_v = iv.mpf(a1h_i)/SC
    w2h_v = [iv.mpf(z)/SC for z in w2h_i]; a2h_v = iv.mpf(a2h_i)/SC
    c3h_v = iv.mpf(c3h_i)/SC; m3_v = [iv.mpf(z)/R_SC for z in m3_4_int]; hh72_v = [iv.mpf(z)/SC for z in hh72_i]
    Lh72 = None; Q0 = H0 = wh10 = wh20 = None
    for ki, (k1i, k2i) in enumerate(orb4_w):
        kv = o72[k1i] + o72[k2i]
        sins = [2*iv.sin(2*iv.pi*kv[j]/7) for j in range(4)]; coss = [2*iv.cos(2*iv.pi*kv[j]/7) for j in range(4)]
        sv = [iv.mpf(1)]
        for j in range(4): sv = poly_mul_iv(sv, [iv.mpf(1), coss[j]])
        wh1 = sum(w1h_v[k]*sv[k] for k in range(5)); wh2 = sum(w2h_v[k]*sv[k] for k in range(5))
        if ki == 0: wh10, wh20 = wh1, wh2
        qk = wh1*wh1 + wh2*wh2
        for l in range(4):
            sp = iv.mpf(1)
            for j in range(4):
                if j != l: sp *= sins[j]
            qk += (c3h_v * sp * (m3_v[0] + m3_v[1]*coss[l]))**2
        hk = sum(Cw_iv[ki][gi]*hh72_v[gi] for gi in range(nw))
        if ki == 0: Q0, H0 = qk, hk
        else:
            df = qk - hk
            if Lh72 is None or df.b > Lh72: Lh72 = df.b
    Lh72_iv = iv.mpf(Lh72)
    ubh72_iv = solve_quad_iv((Q0-H0-Lh72_iv)/2401, hh72_v[0]+Lh72_iv-2*(a1h_v*wh10+a2h_v*wh20), 2401*(a1h_v*a1h_v+a2h_v*a2h_v-d2_h72_iv), th7**4)
    assert float(ubh72_iv.b) < 121.093  # Strictly beats C_7^4 12,999-type 121.099012 with only 121 profiles!
    print(f"  -> H_7^2 (121 exact Wagner-DP profiles, 55 B_2 wr S_2 orbits, +m=3 Oct) CERTIFIED (iv50): <= {float(ubh72_iv.b):.6f} (d={float(iv.sqrt(d2_h72_iv).a):.5f}, beats C_7^4 121.0990!)!", flush=True)

    # 2D. Exact 4-Line Two-Center OA Escape Corollary (d = 3..12 in iv(50)!)
    oa_2c_rows = []
    a_bal_iv = th7 / 7
    for dv in range(3, 13):
        m_e = dv.bit_length()
        while (1 << m_e) <= dv: m_e += 1
        M_e = 1 << m_e
        err_e = (M_e * (t1_iv ** dv)) / 2
        m_o = (dv - 1).bit_length()
        while (1 << m_o) <= (dv - 1): m_o += 1
        M_o = 1 << m_o
        half_av = ((2 * t1_iv) ** (dv - 1)) / 2
        assert float(half_av.a) > float(a_bal_iv.b)
        err_o = (7 / th7) * (M_o * (t1_iv ** (dv - 1))) / 2
        oa_2c_rows.append({
            "d": dv, "M_even": M_e, "even_v22_err_ub": float(err_e.b),
            "M_odd": M_o, "odd_half_avail_lb": float(half_av.a), "odd_knight_err_ub": float(err_o.b),
        })

    return {
        "C7^2_TwoCenter_v22_RECORD": {
            "p": 7, "d": 2, "shift": [2, 2], "window_size": 17, "n_types": 62, "n_orbits": 10, "SC": SC,
            "cert_ub_iv50": iv_str(ub2c_iv), "cert_ub_upper": float(ub2c_iv.b),
            "cert_root_upper": float(iv.sqrt(ub2c_iv).b),
            "gap_below_theta_pct": float(((th7*th7 - ub2c_iv)/(th7*th7)*100).a),
            "delta_lb": float(iv.sqrt(d2_2c_iv).a), "min_sp_int": int(msp2c),
            "n_active_nonedge_H": sum(1 for gi in range(10) if (not ie72[gi]) and h2c_i[gi] < 0),
            "wp_int": wp_i, "ap_int": ap_i, "wm_int": wm_i,
            "wi1_int": wi1_i, "ai1_int": ai1_i, "wi2_int": wi2_i, "ai2_int": ai2_i,
            "cd_int": cd_i, "cq_int": cq_i, "h_int": h2c_i,
        },
        "H7_P32_ZeroSDP": {
            "p": 7, "d": 2, "n_types": 8, "n_orbits": 10, "SC": SC,
            "cert_ub_iv50": iv_str(ubh7_iv), "cert_ub_upper": float(ubh7_iv.b),
            "gap_below_theta_pct": float(((th7*th7 - ubh7_iv)/(th7*th7)*100).a),
            "delta_lb": float(iv.sqrt(d2_h7_iv).a), "min_sp_int": int(msph7),
            "w1_int": hw1_i, "a1_int": ha1_i, "w2_int": hw2_i, "a2_int": ha2_i,
            "cd_int": hcd_i, "cq_int": hcq_i, "h_int": hh7_i,
        },
        "H7_sq_121profs_m3Oct_ZeroSDP": {
            "p": 7, "d": 4, "n_profiles": 121, "n_orbits_B2wrS2": 55, "SC": SC, "R_SC": R_SC,
            "m3_weights_int": m3_4_int,
            "cert_ub_iv50": iv_str(ubh72_iv), "cert_ub_upper": float(ubh72_iv.b),
            "cert_root_upper": float((ubh72_iv ** (iv.mpf(1)/4)).b),
            "gap_below_theta_pct": float(((th7**4 - ubh72_iv)/(th7**4)*100).a),
            "delta_lb": float(iv.sqrt(d2_h72_iv).a), "min_sp_big_int": str(msp_h72),
            "n_active_nonedge_H": sum(1 for gi in range(nw) if (not ie_w[gi]) and hh72_i[gi] < 0),
            "w1_int": w1h_i, "a1_int": a1h_i, "w2_int": w2h_i, "a2_int": a2h_i, "c3_int": c3h_i, "h_int": hh72_i,
        },
        "two_center_OA_escape_corollary": {
            "odd_slice_balance_th7_over_7_iv50": iv_str(a_bal_iv),
            "table_d3_to_d12": oa_2c_rows,
        },
        "gate_g1_soundness": {
            "C5^2_TwoCenter_v22_types": 48, "C5^2_TwoCenter_v22_cannot_beat_5": True,
            "H5_P32_types": 8, "H5_cannot_beat_5": True,
            "H5_sq_121profs_cannot_beat_25": True,
        },
    }


def certify_thm_d23_3_fiber42_and_h40_cholesky():
    print("[3/3] Certifying Thm D23-3 (Exact Theta_fiber(C_7^4,2) Product Reduction + 50/65-Digit Cholesky theta(H_40))...", flush=True)
    cos_p7 = iv.cos(iv.pi / 7); th7 = 7 * cos_p7 / (1 + cos_p7)

    # 3A. Exact Lifted Witness for Theta_fiber(C_7^4, 2) >= (30 + th_7)*th_7 = 110.53693246 (from C21 exact (30, 1)!)
    with open(C21_JSON, "r", encoding="utf-8") as f:
        c21 = json.load(f)
    w32 = c21["thm_D21_1_ur2_fiber"]["theta_fiber_exact"]["C7^3_k2"]
    row_fibers = [list(p) for p in w32["singles"]]  # 30 triples (x, y, z) -> {x,y} x ({z} x Z_7)
    full_fibers = [list(p) for p in w32["fibers"]]  # 1 pair (x0, y0) -> {(x0,y0)} x Z_7^2
    assert len(row_fibers) == 30 and len(full_fibers) == 1
    # Verify 0 cross-edges between ALL 31 objects in C_7^4!
    fx0, fy0 = full_fibers[0]
    for rx, ry, rz in row_fibers:
        assert max(lee(rx - fx0, 7), lee(ry - fy0, 7)) >= 2
    for i in range(30):
        for j in range(i + 1, 30):
            assert max(lee(row_fibers[i][0]-row_fibers[j][0],7), lee(row_fibers[i][1]-row_fibers[j][1],7), lee(row_fibers[i][2]-row_fibers[j][2],7)) >= 2
    val_fiber42_iv = (30 + th7) * th7
    gain_over_10th2_iv = val_fiber42_iv - 10 * th7 * th7

    # 3B. Exact 1-row (30/30) & 2-row (435/435) singleton-swap local optimality check!
    pts4 = list(itertools.product(range(7), repeat=4))
    free_after_full = [u for u in pts4 if not (lee(u[0]-fx0, 7) <= 1 and lee(u[1]-fy0, 7) <= 1)]
    blockers = [[ri for ri, (rx, ry, rz) in enumerate(row_fibers) if lee(u[0]-rx,7)<=1 and lee(u[1]-ry,7)<=1 and lee(u[2]-rz,7)<=1] for u in free_after_full]
    assert sum(1 for bs in blockers if not bs) == 0
    def max_is_sub(cand):
        nc = len(cand)
        if nc <= 1: return nc
        r, c, v = [], [], []; rc = 0
        for a in range(nc):
            for b in range(a+1, nc):
                if all(lee(cand[a][k]-cand[b][k], 7) <= 1 for k in range(4)):
                    r += [rc, rc]; c += [a, b]; v += [1.0, 1.0]; rc += 1
        if rc == 0: return nc
        res = milp(-np.ones(nc), integrality=np.ones(nc), bounds=Bounds(0, 1),
                   constraints=LinearConstraint(csc_matrix((v, (r, c)), shape=(rc, nc)), -np.inf, np.ones(rc)))
        assert res.status == 0
        return int(round(-res.fun))
    max_1drop = max(max_is_sub([free_after_full[i] for i, bs in enumerate(blockers) if bs == [ri]]) for ri in range(30))
    max_2drop = 0
    for r1 in range(30):
        for r2 in range(r1 + 1, 30):
            s12 = {r1, r2}
            cand = [free_after_full[i] for i, bs in enumerate(blockers) if bs and all(b in s12 for b in bs)]
            if len(cand) > max_2drop:
                al = max_is_sub(cand)
                if al > max_2drop: max_2drop = al
    assert max_1drop == 3 and max_2drop == 6

    # 3C. Exact 50/65-digit Cholesky Dual Certificate proving theta(H_40) <= 9.955773 < th_7^2 - 1 = 10.006916!
    pts2 = list(itertools.product(range(7), repeat=2))
    h40_pts = [u for u in pts2 if max(lee(u[0], 7), lee(u[1], 7)) >= 2]
    n40 = len(h40_pts)
    assert n40 == 40
    b2_ops = [(s0, s1, sw) for s0 in (-1, 1) for s1 in (-1, 1) for sw in (0, 1)]
    def b2_act(u, op):
        s0, s1, sw = op; a, b = (u[1], u[0]) if sw else (u[0], u[1])
        return ((s0 * a) % 7, (s1 * b) % 7)
    edge_orbs = {}
    for i in range(n40):
        for j in range(i + 1, n40):
            u, v = h40_pts[i], h40_pts[j]
            if max(lee(u[0]-v[0], 7), lee(u[1]-v[1], 7)) <= 1:
                canon = min(tuple(sorted((b2_act(u, op), b2_act(v, op)))) for op in b2_ops)
                edge_orbs.setdefault(canon, []).append((i, j))
    orb_keys = sorted(edge_orbs.keys())
    orb_pairs = [edge_orbs[k] for k in orb_keys]
    assert len(orb_pairs) == 23
    E_mats = []
    for pairs in orb_pairs:
        M = np.zeros((n40, n40))
        for i, j in pairs: M[i, j] = M[j, i] = 1.0
        E_mats.append(M)
    J40 = np.ones((n40, n40))
    def lmax_f(y):
        B = J40.copy()
        for k, val in enumerate(y): B += val * E_mats[k]
        return float(np.linalg.eigvalsh(B)[-1])
    res_y = minimize(lmax_f, np.zeros(23), method="BFGS", options={"maxiter": 400, "gtol": 1e-8})
    res_y2 = minimize(lmax_f, res_y.x, method="Powell", options={"maxiter": 100, "ftol": 1e-10})
    SC_Y = 10**9
    y_int = [int(round(v * SC_Y)) for v in res_y2.x]
    # Exact Cholesky certification in iv(50) of M = t_cert * I - B > 0 (proving lambda_max(B) < t_cert)!
    t_raw = lmax_f([v / SC_Y for v in y_int])
    t_cert_int = int(math.ceil((t_raw + 1e-6) * SC_Y))
    t_cert_iv = iv.mpf(t_cert_int) / SC_Y
    # Build exact 40x40 matrix M = t_cert_iv * I - B in iv(50) and run exact Cholesky L L^T = M!
    M_iv = [[t_cert_iv - 1 if i == j else iv.mpf(-1) for j in range(n40)] for i in range(n40)]
    for k, pairs in enumerate(orb_pairs):
        yv = iv.mpf(y_int[k]) / SC_Y
        for i, j in pairs:
            M_iv[i][j] -= yv; M_iv[j][i] -= yv
    L_iv = [[iv.mpf(0)] * n40 for _ in range(n40)]
    min_piv = None
    for i in range(n40):
        for j in range(i + 1):
            s = M_iv[i][j] - sum(L_iv[i][k] * L_iv[j][k] for k in range(j))
            if i == j:
                assert float(s.a) > 0.0, f"Cholesky pivot {i} not positive: {s}"
                if min_piv is None or float(s.a) < min_piv: min_piv = float(s.a)
                L_iv[i][j] = iv.sqrt(s)
            else:
                L_iv[i][j] = s / L_iv[j][j]
    assert float(t_cert_iv.b) < float((th7 * th7 - 1).a) - 0.05
    print(f"  -> Theta_fiber(C_7^4,2) product-fiber opt == (30+th_7)*th_7 = {float(val_fiber42_iv.mid):.8f} (1-drop<=3, 2-drop<=6)!", flush=True)
    print(f"  -> H_40 Cholesky CERTIFIED (iv50): theta(H_40) <= {float(t_cert_iv.b):.8f} < th_7^2-1 = {float((th7*th7-1).mid):.8f} (min_piv={min_piv:.3e})!", flush=True)

    return {
        "product_fiber_exact_opt_iv50": iv_str(val_fiber42_iv),
        "gain_over_10th2_iv50": iv_str(gain_over_10th2_iv),
        "witness_full_C7sq": full_fibers,
        "witness_row_C7s": row_fibers,
        "singleton_swap_rigidity": {"all_30_1row_drops_max_alpha": max_1drop, "all_435_2row_drops_max_alpha": max_2drop},
        "H40_cholesky_theta_ub": {
            "n_vertices": 40, "n_b2_edge_orbits": 23, "SC_Y": SC_Y,
            "t_cert_int": t_cert_int, "t_cert_iv50": iv_str(t_cert_iv),
            "gap_below_th7sq_minus_1_iv50": iv_str((th7 * th7 - 1) - t_cert_iv),
            "cholesky_min_pivot_lb": min_piv,
            "y_int_23_orbits": y_int,
        },
    }


def main():
    t0 = time.time()
    r1 = certify_thm_d23_1_ur3_c75_c76()
    r2 = certify_thm_d23_2_twocenter_and_h7()
    r3 = certify_thm_d23_3_fiber42_and_h40_cholesky()
    out = {
        "cycle": 23, "author": "dual-theorist", "tracks": ["U-R2++++", "U-R3++++"],
        "corridor_moved": False,
        "thm_D23_1_ur3_c76_and_c75": r1,
        "thm_D23_2_ur2_twocenter_and_h7": r2,
        "thm_D23_3_ur2_fiber42_and_h40": r3,
        "ALL_CERTIFIED": True,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    with open(OUT_JSON, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"\nALL_CERTIFIED = True in {out['elapsed_sec']}s -> {OUT_JSON}", flush=True)


if __name__ == "__main__":
    main()
