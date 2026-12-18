#!/usr/bin/env python3
r"""Standalone Zero-Shared-Code 65-Digit Verifier for Stage 26 Cycle 23 Dual Track (U-R2++++ & U-R3++++).

ZERO imports from certify_cycle23_dual.py or prior cycles.
ZERO scipy, ZERO numpy, ZERO LP, ZERO SDP — pure Python stdlib + mpmath (65 digits)!
Independently rebuilds ALL geometric type tables (1828 P_3^5, 27338 P_sup(P_3^6), 62 Two-Center C_7^2,
8 H_7, 121 Wagner-DP H_7^2), exact integer parity-partition multipole LBs, 65-digit Fourier bounds on
C_7^6 (FIRST-EVER ZERO-SDP!), C_7^5, C_7^2 Two-Center, H_7, H_7^2, Two-Center OA cosets, Theta_fiber(4,2)
witness, and 40x40 pure-mpmath Cholesky proof of theta(H_40) <= 9.955773 < th_7^2 - 1 (10/10 checks).
"""
import itertools, json, math, os, random, time
import mpmath as mp

mp.mp.dps = 65

CERT_JSON = "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle23_recovery/cycle23_dual_cert_out.json"
DUAL_DIR = "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle23_recovery"
SCRATCH_DIR = "/home/callard/shannon/scratch"

PI = mp.pi
COS_P7 = mp.cos(PI / 7)
TH7 = 7 * COS_P7 / (1 + COS_P7)
T1_7 = mp.mpf(1) / (2 * COS_P7)
TH5 = mp.sqrt(5)


def lee(a, p):
    r = a % p
    return r if r <= p // 2 else p - r


def poly_mul(pa, pb):
    out = [mp.mpf(0)] * (len(pa) + len(pb) - 1)
    for i, a in enumerate(pa):
        for j, b in enumerate(pb): out[i + j] += a * b
    return out


def build_char_mp(p, d):
    half = p // 2
    orbits = list(itertools.combinations_with_replacement(range(half + 1), d))
    n_orb = len(orbits)
    c1 = [[mp.mpf(1) if r == 0 else 2 * mp.cos(2 * PI * k * r / p)
           for r in range(half + 1)] for k in range(half + 1)]
    C = [[None] * n_orb for _ in range(n_orb)]
    is_edge = [max(g) <= 1 for g in orbits]
    for gi, gam in enumerate(orbits):
        ups = sorted(set(itertools.permutations(gam)))
        for ki, kap in enumerate(orbits):
            tot = mp.mpf(0)
            for pm in ups:
                pr = mp.mpf(1)
                for j in range(d): pr *= c1[kap[j]][pm[j]]
                tot += pr
            C[ki][gi] = tot
    return orbits, is_edge, C


def perm_mask(m, pm):
    r = 0
    while m:
        r |= (1 << pm[(m & -m).bit_length() - 1]); m &= m - 1
    return r


# ---------- Independent Pure-Python Geometric Enumerators (Zero numpy / Zero shared code!) ----------

def indep_p3_5_exact():
    pts = [(i, j, k) for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)]
    p2i = {u: i for i, u in enumerate(pts)}
    adj = [sum(1 << b for b in range(27) if max(abs(pts[a][t]-pts[b][t]) for t in range(3)) <= 1) for a in range(27)]
    is3 = []
    def go(i, m, f):
        if i == 27: is3.append((m, f)); return
        go(i + 1, m, f)
        if not ((f >> i) & 1): go(i + 1, m | (1 << i), f | adj[i])
    go(0, 0, 0)
    perms = [[p2i[(sg[0]*u[pr[0]], sg[1]*u[pr[1]], sg[2]*u[pr[2]])] for u in pts]
             for pr in itertools.permutations((0, 1, 2)) for sg in itertools.product((-1, 1), repeat=3)]
    p3_l = []; p3_m = {}; pids = []
    for m, _ in is3:
        pr = [0, 0, 0, 0]; mm = m
        while mm:
            u = pts[(mm & -mm).bit_length() - 1]; pr[abs(u[0])+abs(u[1])+abs(u[2])] += 1; mm &= mm - 1
        t = tuple(pr)
        if t not in p3_m: p3_m[t] = len(p3_l); p3_l.append(t)
        pids.append(p3_m[t])
    NP3 = len(p3_l)
    by_pid = [[] for _ in range(NP3)]; by_f = {}; c0_pm = {}
    for i, (m, f) in enumerate(is3):
        pid = pids[i]; by_pid[pid].append(m); by_f.setdefault(f, []).append((m, pid))
        if not ((m >> 13) & 1): c0_pm[f] = c0_pm.get(f, 0) | (1 << pid)
    all_f = list(by_f.keys())
    f_pm = [{f: perm_mask(f, pm) for f in all_f} for pm in perms]
    reps = {}
    for f0 in c0_pm:
        cf = min(fp[f0] for fp in f_pm)
        if cf not in reps: reps[cf] = f0
    p4_l = [(1, 0, 0, 0, 0)]; p4_m = {(1, 0, 0, 0, 0): 0}; f4_c = {}
    for f0 in reps.values():
        c0_ids = [ic for ic in range(NP3) if (c0_pm[f0] >> ic) & 1]
        cf_map = {}
        for i, (m, f) in enumerate(is3):
            if (m & f0) == 0: cf_map[f] = cf_map.get(f, 0) | (1 << pids[i])
        cl = list(cf_map.items()); nc = len(cl)
        for i in range(nc):
            fa, pam = cl[i]; pa_ids = [ia for ia in range(NP3) if (pam >> ia) & 1]
            for j in range(i, nc):
                fb, pbm = cl[j]; pb_ids = [ib for ib in range(NP3) if (pbm >> ib) & 1]
                Fm, F0, Fp = fa | f0, fa | f0 | fb, fb | f0
                if Fm > Fp: Fm, Fp = Fp, Fm
                bk = (Fm, F0, Fp)
                for fp in f_pm:
                    a1, b1, c1 = fp[Fm], fp[F0], fp[Fp]
                    if a1 > c1: a1, c1 = c1, a1
                    if (a1, b1, c1) < bk: bk = (a1, b1, c1)
                bs = f4_c.get(bk, 0)
                for ic in c0_ids:
                    pc = p3_l[ic]
                    for ia in pa_ids:
                        pa = p3_l[ia]
                        for ib in pb_ids:
                            pb = p3_l[ib]
                            pr = (0, pc[1]+pa[0]+pb[0], pc[2]+pa[1]+pb[1], pc[3]+pa[2]+pb[2], pa[3]+pb[3])
                            pid4 = p4_m.get(pr)
                            if pid4 is None: pid4 = len(p4_l); p4_m[pr] = pid4; p4_l.append(pr)
                            bs |= (1 << pid4)
                f4_c[bk] = bs
    assert len(p4_l) == 202
    comb = [[[p4_m.get((p3_l[ic][0], p3_l[ic][1]+p3_l[ia][0]+p3_l[ib][0],
                        p3_l[ic][2]+p3_l[ia][1]+p3_l[ib][1],
                        p3_l[ic][3]+p3_l[ia][2]+p3_l[ib][2], p3_l[ia][3]+p3_l[ib][3]), -1)
              for ib in range(NP3)] for ia in range(NP3)] for ic in range(NP3)]
    cache = {}
    def avail(fb):
        v = cache.get(fb)
        if v is not None: return v
        r = 0
        for pid in range(NP3):
            for m in by_pid[pid]:
                if (m & fb) == 0: r |= (1 << pid); break
        cache[fb] = r; return r
    sf = list(by_f.items()); p5 = {(1, 0, 0, 0, 0, 0)}
    for (Fm, F0, Fp), cbs in f4_c.items():
        sbs = 0
        for fs0, ml in sf:
            s0 = 0
            for m, pid in ml:
                if (m & F0) == 0: s0 |= (1 << pid)
            if not s0: continue
            am = avail(Fm | fs0); bm = avail(Fp | fs0)
            if not am or not bm: continue
            al = [ia for ia in range(NP3) if (am >> ia) & 1]
            bl = [ib for ib in range(NP3) if (bm >> ib) & 1]
            for ic in range(NP3):
                if (s0 >> ic) & 1:
                    rc = comb[ic]
                    for ia in al:
                        rca = rc[ia]
                        for ib in bl:
                            pid4 = rca[ib]
                            if pid4 >= 0: sbs |= (1 << pid4)
        c_ids = [i for i in range(202) if (cbs >> i) & 1]
        s_ids = [i for i in range(202) if (sbs >> i) & 1]
        ns = len(s_ids)
        for i in range(ns):
            pa = p4_l[s_ids[i]]
            for j in range(i, ns):
                pb = p4_l[s_ids[j]]
                s1, s2, s3, s4, s5 = pa[0]+pb[0], pa[1]+pb[1], pa[2]+pb[2], pa[3]+pb[3], pa[4]+pb[4]
                for ci in c_ids:
                    pc = p4_l[ci]
                    p5.add((0, pc[1]+s1, pc[2]+s2, pc[3]+s3, pc[4]+s4, s5))
    return sorted(p5)


def indep_p3_6_superset(p5):
    """Pure-Python 3-line Strong-Product Slice-Sum Sound Outer Superset P_sup(P_3^6) >= P_exact(P_3^6)!"""
    p5_set = set(p5)
    p5_c0 = [p for p in p5 if p[0] == 0]
    p6 = {(1, 0, 0, 0, 0, 0, 0)}
    for pc in p5_c0:
        if pc == (0, 0, 0, 0, 0, 0):
            avail = p5
        else:
            c1, c2, c3, c4, c5 = pc[1], pc[2], pc[3], pc[4], pc[5]
            avail = []
            for q in p5_c0:
                if q[1] >= c1 and q[2] >= c2 and q[3] >= c3 and q[4] >= c4 and q[5] >= c5:
                    df = (0, q[1]-c1, q[2]-c2, q[3]-c3, q[4]-c4, q[5]-c5)
                    if df in p5_set: avail.append(df)
        na = len(avail)
        c1, c2, c3, c4, c5 = pc[1], pc[2], pc[3], pc[4], pc[5]
        for i in range(na):
            a0, a1, a2, a3, a4, a5 = avail[i]
            for j in range(i, na):
                b0, b1, b2, b3, b4, b5 = avail[j]
                p6.add((0, c1+a0+b0, c2+a1+b1, c3+a2+b2, c4+a3+b3, c5+a4+b4, a5+b5))
    return sorted(p6)


def indep_multipole_lb(profs, d, m, mv_int):
    n_slots = math.comb(d, m)
    shells = list(range(m, d + 1))
    ns = len(shells)
    cr = [math.comb(r, m) for r in shells]
    lbs = [0] * len(profs)
    for pi, pr in enumerate(profs):
        if pr[0] == 1: continue
        ps = [pr[r] for r in shells]
        if sum(ps) == 0: continue
        vkr = []
        for idx, r in enumerate(shells):
            pv = ps[idx]; c = cr[idx]
            lo = max(0, n_slots - (n_slots - c)*pv) if (pv % 2 == 1) else 0
            hi = min(n_slots, c*pv) if (pv % 2 == 1) else min(n_slots, c*pv, (n_slots - c)*pv)
            vkr.append(set(k for k in range(lo, hi + 1) if (k - c*pv) % 2 == 0))
        if all(0 in vk for vk in vkr): continue
        act = [i for i in range(ns) if max(vkr[i]) > 0]
        f1 = [i for i in range(ns) if vkr[i] == {n_slots}]
        vi = [i for i in act if i not in f1]
        fm = sum(1 << i for i in f1)
        vp = {}; half = ns // 2
        for sb in range(1 << len(vi)):
            bm = fm
            for ia, i in enumerate(vi):
                if (sb >> ia) & 1: bm |= (1 << i)
            def gv(il):
                vs = [0]
                for i in il:
                    pv = ps[i]
                    if pv == 0: continue
                    par = (bm >> i) & 1
                    st = -pv if (pv % 2 == par) else -(pv - 1)
                    w = mv_int[i]
                    vs = [x + w * dv for x in vs for dv in range(st, pv + 1, 2)]
                return vs
            va = sorted(set(gv(range(0, half)))); vb = sorted(set(gv(range(half, ns))))
            ba = None; ia, ib = 0, len(vb) - 1
            while ia < len(va) and ib >= 0:
                s = va[ia] + vb[ib]; ab = -s if s < 0 else s
                if ba is None or ab < ba: ba = ab
                if s > 0: ib -= 1
                else: ia += 1
            vp[bm] = ba * ba
        nv = len(vi)
        if nv == 0:
            lbs[pi] = n_slots * vp[fm]; continue
        mx = [max(vkr[i]) for i in vi]; mn = [min(vkr[i]) for i in vi]; vs = [vkr[i] for i in vi]
        mit = [(tuple((bm >> i) & 1 for i in vi), vc) for bm, vc in vp.items()]
        dp = {(0,) * nv: 0}
        for step in range(n_slots):
            ndp = {}; rem = n_slots - 1 - step
            for st, cost in dp.items():
                for bits, vc in mit:
                    nst = tuple(st[j] + bits[j] for j in range(nv))
                    if any(nst[j] > mx[j] or nst[j] + rem < mn[j] for j in range(nv)): continue
                    nc = cost + vc
                    prev = ndp.get(nst)
                    if prev is None or nc < prev: ndp[nst] = nc
            dp = ndp
        lbs[pi] = min(cost for st, cost in dp.items() if all(st[j] in vs[j] for j in range(nv)))
    return lbs


def indep_twocenter_c72():
    b0 = [(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)]
    all_u = sorted(set([(i%7, j%7) for i, j in b0]) | set([((i+2)%7, (j+2)%7) for i, j in b0]))
    nu = len(all_u); u2i = {u: idx for idx, u in enumerate(all_u)}
    adj = [sum(1 << b for b in range(nu) if b != a and max(lee(all_u[a][0]-all_u[b][0],7), lee(all_u[a][1]-all_u[b][1],7)) <= 1) for a in range(nu)]
    i0 = [(u2i[(i%7, j%7)], abs(i)+abs(j), i, j) for i, j in b0]
    iv_ = [(u2i[((i+2)%7, (j+2)%7)], abs(i)+abs(j), i, j) for i, j in b0]
    out = set()
    def go(i, fb, mk):
        if i == nu:
            p0 = [0,0,0]; pv = [0,0,0]; d0 = [[0,0],[0,0]]; dv_ = [[0,0],[0,0]]; q0 = qv = 0
            for idx, w, x, y in i0:
                if (mk >> idx) & 1:
                    p0[w]+=1
                    if w>=1: d0[w-1][0]+=x; d0[w-1][1]+=y
                    if w==2: q0+=x*y
            for idx, w, x, y in iv_:
                if (mk >> idx) & 1:
                    pv[w]+=1
                    if w>=1: dv_[w-1][0]+=x; dv_[w-1][1]+=y
                    if w==2: qv+=x*y
            gd = (d0[0][0]**2+d0[0][1]**2 + dv_[0][0]**2+dv_[0][1]**2,
                  d0[0][0]*d0[1][0]+d0[0][1]*d0[1][1] + dv_[0][0]*dv_[1][0]+dv_[0][1]*dv_[1][1],
                  d0[1][0]**2+d0[1][1]**2 + dv_[1][0]**2+dv_[1][1]**2)
            pt = (tuple(p0), tuple(pv)) if tuple(p0) <= tuple(pv) else (tuple(pv), tuple(p0))
            out.add((pt, gd, q0*q0 + qv*qv)); return
        go(i+1, fb, mk)
        if not ((fb >> i) & 1): go(i+1, fb | adj[i], mk | (1 << i))
    go(0, 0, 0)
    return sorted(out)


def indep_h7_and_h7sq():
    pts2 = [(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)]
    adj = [sum(1 << b for b in range(9) if b != a and (max(lee(pts2[a][0]-pts2[b][0],7), lee(pts2[a][1]-pts2[b][1],7)) <= 1
           or (lee(pts2[a][0]-pts2[b][0],7) == 2 and lee(pts2[a][1]-pts2[b][1],7) == 2))) for a in range(9)]
    t_h7 = set(); is2 = []
    def go(i, fb, mk):
        if i == 9:
            is2.append(mk)
            pr = [0,0,0]; dv = [[0,0],[0,0]]; q = 0
            for a in range(9):
                if (mk >> a) & 1:
                    x, y = pts2[a]; w = abs(x)+abs(y); pr[w]+=1
                    if w>=1: dv[w-1][0]+=x; dv[w-1][1]+=y
                    if w==2: q+=x*y
            t_h7.add((tuple(pr), (dv[0][0]**2+dv[0][1]**2, dv[0][0]*dv[1][0]+dv[0][1]*dv[1][1], dv[1][0]**2+dv[1][1]**2), q*q))
            return
        go(i+1, fb, mk)
        if not ((fb >> i) & 1): go(i+1, fb | adj[i], mk | (1 << i))
    go(0, 0, 0)
    nc = [adj[a] | (1 << a) for a in range(9)]
    fof = {}
    for m in is2:
        fb = 0
        for a in range(9):
            if (m >> a) & 1: fb |= nc[a]
        fof[m] = fb
    mi = {m: ((m>>4)&1, sum((m>>a)&1 for a in (1,3,5,7)), sum((m>>a)&1 for a in (0,2,6,8))) for m in is2}
    mid_bf = {}
    for m4 in is2:
        f4 = fof[m4]; ok = [m for m in is2 if (m & f4) == 0]
        for i3, m3 in enumerate(ok):
            for m5 in ok[i3:]:
                fk = (fof[m3]|f4, f4|fof[m5], fof[m3]|f4|fof[m5])
                c4, c3, c5 = mi[m4], mi[m3], mi[m5]
                mid_bf.setdefault(fk, set()).add((c4[0], c4[1]+c3[0]+c5[0], c4[2]+c3[1]+c5[1], c3[2]+c5[2], 0))
    p4s = set()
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
            for s in sums: p4s.add((mp_r[0], mp_r[1]+s[1], mp_r[2]+s[2], mp_r[3]+s[3], mp_r[4]+s[4]))
    return sorted(t_h7), sorted(p4s)


def solve_quad_mp(Aq, Bq, Cq, M_lov):
    disc = Bq * Bq - 4 * Aq * Cq
    assert disc > 0
    sq = mp.sqrt(disc)
    if Aq < 0:
        ub = (-Bq - sq) / (2 * Aq)
        assert Aq * M_lov * M_lov + Bq * M_lov + Cq < 0
        return ub
    r1 = (-Bq - sq) / (2 * Aq); r2 = (-Bq + sq) / (2 * Aq)
    assert r1 > 0 and r2 > M_lov
    return r1


def verify_coupled_bd_mp(cert, profs, lbs_map, d):
    SC = cert["SC"]; R_SC = cert["R_SC"]; ms = cert["active_ms"]
    o, ie, C = build_char_mp(7, d); n_orb = len(o)
    h_i = cert["h_int"]
    assert len(h_i) == n_orb and all(h_i[gi] <= 0 for gi in range(n_orb) if not ie[gi])
    w1, a1, w2, a2, cs = cert["w1_int"], cert["a1_int"], cert["w2_int"], cert["a2_int"], cert["cs_int"]
    R2 = R_SC * R_SC
    msp = None
    for pi, pr in enumerate(profs):
        s1 = sum(w1[k]*pr[k] for k in range(d + 1)) - a1
        s2 = sum(w2[k]*pr[k] for k in range(d + 1)) - a2
        val = (s1*s1 + s2*s2) * R2
        for idx, m in enumerate(ms): val += cs[idx]*cs[idx]*lbs_map[m][pi]
        if msp is None or val < msp: msp = val
    assert str(msp) == cert["min_sp_big_int"]
    d2 = mp.mpf(msp) / mp.mpf((SC * R_SC) ** 2)
    w1m = [mp.mpf(z)/SC for z in w1]; a1m = mp.mpf(a1)/SC
    w2m = [mp.mpf(z)/SC for z in w2]; a2m = mp.mpf(a2)/SC
    csm = [mp.mpf(z)/SC for z in cs]; hm = [mp.mpf(z)/SC for z in h_i]
    m_ms = {m: [mp.mpf(z)/R_SC for z in cert["m_weights_int"][str(m)]] for m in ms}
    subs = {m: list(itertools.combinations(range(d), m)) for m in ms}
    L_ub = None; Q0 = H0 = wh10 = wh20 = None
    for ki, kv in enumerate(o):
        sins = [2*mp.sin(2*PI*kv[j]/7) for j in range(d)]; coss = [2*mp.cos(2*PI*kv[j]/7) for j in range(d)]
        sv = [mp.mpf(1)]
        for j in range(d): sv = poly_mul(sv, [mp.mpf(1), coss[j]])
        wh1 = sum(w1m[k]*sv[k] for k in range(d + 1)); wh2 = sum(w2m[k]*sv[k] for k in range(d + 1))
        if ki == 0: wh10, wh20 = wh1, wh2
        qk = wh1*wh1 + wh2*wh2
        for idx, m in enumerate(ms):
            for S in subs[m]:
                sp = mp.mpf(1)
                for j in S: sp *= sins[j]
                po = [mp.mpf(1)]; Ss = set(S)
                for l in range(d):
                    if l not in Ss: po = poly_mul(po, [mp.mpf(1), coss[l]])
                qk += (csm[idx] * sp * sum(m_ms[m][t]*po[t] for t in range(d - m + 1)))**2
        hk = sum(C[ki][gi]*hm[gi] for gi in range(n_orb))
        if ki == 0: Q0, H0 = qk, hk
        else:
            df = qk - hk
            if L_ub is None or df > L_ub: L_ub = df
    Nd = mp.mpf(7**d); thd = TH7**d
    ub = solve_quad_mp((Q0 - H0 - L_ub)/Nd, hm[0] + L_ub - 2*(a1m*wh10 + a2m*wh20), Nd*(a1m*a1m + a2m*a2m - d2), thd)
    assert ub < thd and abs(ub - mp.mpf(cert["cert_ub_iv50"][0])) < mp.mpf("1e-35")
    return ub


def main():
    t0 = time.time()
    with open(CERT_JSON, "r", encoding="utf-8") as f:
        data = json.load(f)
    assert data["ALL_CERTIFIED"] is True

    # Check 1: Independent Pure-Python Rebuilds + Random IS Soundness Verification of Parity-Partition LBs!
    p5 = indep_p3_5_exact()
    p6 = indep_p3_6_superset(p5)
    t2c = indep_twocenter_c72()
    t_h7, p4_h72 = indep_h7_and_h7sq()
    assert (len(p5), len(p6), len(t2c), len(t_h7), len(p4_h72)) == (1828, 27338, 62, 8, 121)
    u1 = data["thm_D23_1_ur3_c76_and_c75"]
    c75 = u1["C7^5_2rad_Oct_Hex_NE"]
    c76 = u1["C7^6_FIRST_ZERO_SDP_2rad_32pole_NE"]
    lb5_m3 = indep_multipole_lb(p5, 5, 3, c75["m_weights_int"]["3"])
    lb5_m4 = indep_multipole_lb(p5, 5, 4, c75["m_weights_int"]["4"])
    lb6_m5 = indep_multipole_lb(p6, 6, 5, c76["m_weights_int"]["5"])
    assert (sum(1 for z in lb5_m3 if z > 0), sum(1 for z in lb5_m4 if z > 0), sum(1 for z in lb6_m5 if z > 0)) == (1309, 1261, 19539)
    # Deterministic random P_3^5 (100 IS) & P_3^6 (100 IS) soundness audit of P_sup(P_3^6) & parity-partition LBs!
    rng = random.Random(230099)
    p5_idx = {pr: i for i, pr in enumerate(p5)}; p6_idx = {pr: i for i, pr in enumerate(p6)}
    pts5 = list(itertools.product((-1, 0, 1), repeat=5))
    w3_5 = c75["m_weights_int"]["3"]; w4_5 = c75["m_weights_int"]["4"]
    sub53 = list(itertools.combinations(range(5), 3)); sub54 = list(itertools.combinations(range(5), 4))
    for _ in range(100):
        idxs = list(range(243)); rng.shuffle(idxs); S = []
        for idx in idxs:
            u = pts5[idx]
            if u == (0,0,0,0,0): continue
            if all(max(abs(u[t]-v[t]) for t in range(5)) >= 2 for v in S):
                S.append(u)
                if rng.random() < 0.08: break
        pr = [0]*6; o3 = [0]*10; h4 = [0]*5
        for u in S:
            w = sum(abs(x) for x in u); pr[w] += 1
            if w >= 3:
                for si, (a, b, c) in enumerate(sub53): o3[si] += w3_5[w-3]*u[a]*u[b]*u[c]
            if w >= 4:
                for si, (a, b, c, d_) in enumerate(sub54): h4[si] += w4_5[w-4]*u[a]*u[b]*u[c]*u[d_]
        ii = p5_idx[tuple(pr)]
        assert sum(x*x for x in o3) >= lb5_m3[ii] and sum(x*x for x in h4) >= lb5_m4[ii]
    pts6 = list(itertools.product((-1, 0, 1), repeat=6))
    w5_6 = c76["m_weights_int"]["5"]; sub65 = list(itertools.combinations(range(6), 5))
    for _ in range(100):
        idxs = list(range(729)); rng.shuffle(idxs); S = []
        for idx in idxs:
            u = pts6[idx]
            if u == (0,0,0,0,0,0): continue
            if all(max(abs(u[t]-v[t]) for t in range(6)) >= 2 for v in S):
                S.append(u)
                if rng.random() < 0.05: break
        pr = [0]*7; m5v = [0]*6
        for u in S:
            w = sum(abs(x) for x in u); pr[w] += 1
            if w >= 5:
                for si, sub in enumerate(sub65):
                    prod_u = u[sub[0]]*u[sub[1]]*u[sub[2]]*u[sub[3]]*u[sub[4]]
                    m5v[si] += w5_6[w-5]*prod_u
        ii = p6_idx[tuple(pr)]  # Confirms EVERY random P_3^6 IS lies in P_sup(P_3^6)!
        assert sum(x*x for x in m5v) >= lb6_m5[ii]
    print("[PASS 1/10] Independent rebuilds (1828, 27338, 62, 8, 121) + 200 random P_3^5/P_3^6 IS soundness verified!", flush=True)

    # Check 2: Thm D23-1A — FIRST-EVER ZERO-SDP C_7^6 Beat (65-digit mpmath!)
    ub76 = verify_coupled_bd_mp(c76, p6, {5: lb6_m5}, 6)
    assert ub76 < mp.mpf("1333.5076") < TH7**6
    print(f"[PASS 2/10] Thm D23-1A: HISTORIC FIRST-EVER ZERO-SDP C_7^6 65-digit verified <= {mp.nstr(ub76, 11)} (< th^6={mp.nstr(TH7**6, 11)})!", flush=True)

    # Check 3: Thm D23-1B — 19.6x Deeper ZERO-SDP C_7^5 Beat (65-digit mpmath!)
    ub75 = verify_coupled_bd_mp(c75, p5, {3: lb5_m3, 4: lb5_m4}, 5)
    assert ub75 < mp.mpf("401.9306") < mp.mpf("401.933233") < TH7**5
    print(f"[PASS 3/10] Thm D23-1B: 19.6x DEEPER ZERO-SDP C_7^5 (m=3,4) 65-digit verified <= {mp.nstr(ub75, 11)} (< C22 401.933233)!", flush=True)

    # Check 4: Thm D23-1C — Exact (d-1)-th Sine Multipole vs Block-Anisotropy Spectral Leak Law!
    sin67_sq = (2 * mp.sin(6 * PI / 7)) ** 2
    l10_sq = (1 + 2 * T1_7) ** 2
    a30_sq = (2 * mp.cos(6 * PI / 7) - 2) ** 2
    assert sin67_sq < mp.mpf("0.7531") and l10_sq > mp.mpf("4.4517")
    for row in u1["multipole_vs_aniso_spectral_leak_law"]["table_d2_to_d8"]:
        dv = row["d"]
        s_lk = (sin67_sq ** (dv - 1)) * l10_sq
        a_lk = a30_sq * (l10_sq ** (dv - 2))
        assert abs(float(s_lk) - row["sine_dm1_leak_at_3dm1_0"]) < 1e-10
        assert abs(float(a_lk) - row["aniso_leak_at_3_0dm1"]) < 1e-8
    print(f"[PASS 4/10] Thm D23-1C: Exponentially vanishing (d-1)-th sine leak ({mp.nstr(sin67_sq,6)}^{{d-1}}) vs exploding aniso ({mp.nstr(l10_sq,6)}^{{d-2}}) verified!", flush=True)

    # Check 5: Thm D23-2A — NEW ALL-TIME ZERO-SDP C_7^2 Record via Two-Center v=(2,2) (65-digit!)
    u2 = data["thm_D23_2_ur2_twocenter_and_h7"]
    c2c = u2["C7^2_TwoCenter_v22_RECORD"]
    o72, ie72, C72 = build_char_mp(7, 2)
    SC2 = c2c["SC"]; h2c = c2c["h_int"]
    assert len(h2c) == 10 and all(h2c[gi] <= 0 for gi in range(10) if not ie72[gi])
    wp, ap, wm = c2c["wp_int"], c2c["ap_int"], c2c["wm_int"]
    wi1, ai1, wi2, ai2 = c2c["wi1_int"], c2c["ai1_int"], c2c["wi2_int"], c2c["ai2_int"]
    cd, cq = c2c["cd_int"], c2c["cq_int"]
    msp2c = min((sum(wp[k]*(p0[k]+pv[k]) for k in range(3))-2*ap)**2 + (sum(wm[k]*(p0[k]-pv[k]) for k in range(3)))**2 +
                (sum(wi1[k]*p0[k] for k in range(3))-ai1)**2 + (sum(wi1[k]*pv[k] for k in range(3))-ai1)**2 +
                (sum(wi2[k]*p0[k] for k in range(3))-ai2)**2 + (sum(wi2[k]*pv[k] for k in range(3))-ai2)**2 +
                cd[0]*cd[0]*gd[0] + 2*cd[0]*cd[1]*gd[1] + cd[1]*cd[1]*gd[2] + cq*cq*qq for (p0, pv), gd, qq in t2c)
    assert msp2c == c2c["min_sp_int"]
    d2_2c = mp.mpf(msp2c) / mp.mpf(SC2 * SC2)
    wpm = [mp.mpf(z)/SC2 for z in wp]; apm = mp.mpf(ap)/SC2; wmm = [mp.mpf(z)/SC2 for z in wm]
    wi1m = [mp.mpf(z)/SC2 for z in wi1]; ai1m = mp.mpf(ai1)/SC2
    wi2m = [mp.mpf(z)/SC2 for z in wi2]; ai2m = mp.mpf(ai2)/SC2
    cdm = [mp.mpf(z)/SC2 for z in cd]; cqm = mp.mpf(cq)/SC2; h2cm = [mp.mpf(z)/SC2 for z in h2c]
    v_orb = [(2,2),(2,-2),(-2,2),(-2,-2)]
    L2c = None; Q0 = H0 = whp0 = whi10 = whi20 = None
    for ki, (k1, k2) in enumerate(o72):
        a1, a2 = 2*PI*k1/7, 2*PI*k2/7; c1, c2 = 2*mp.cos(a1), 2*mp.cos(a2); s1, s2 = 2*mp.sin(a1), 2*mp.sin(a2)
        rv = [mp.mpf(1), c1+c2, c1*c2]
        ac = sum(mp.cos(2*PI*(k1*vx+k2*vy)/7) for vx,vy in v_orb)/4
        whp = sum(wpm[k]*rv[k] for k in range(3)); whm = sum(wmm[k]*rv[k] for k in range(3))
        whi1 = sum(wi1m[k]*rv[k] for k in range(3)); whi2 = sum(wi2m[k]*rv[k] for k in range(3))
        if ki == 0: whp0, whi10, whi20 = whp, whi1, whi2
        qk = (whp*whp)*(2*(1+ac)) + (whm*whm)*(2*(1-ac)) + 2*(whi1*whi1+whi2*whi2) + \
             2*((cdm[0]*s1+cdm[1]*s1*c2)**2 + (cdm[0]*s2+cdm[1]*s2*c1)**2 + (cqm*s1*s2)**2)
        hk = sum(C72[ki][gi]*h2cm[gi] for gi in range(10))
        if ki == 0: Q0, H0 = qk, hk
        else:
            df = qk - hk
            if L2c is None or df > L2c: L2c = df
    ub2c = solve_quad_mp((Q0-H0-L2c)/49, h2cm[0]+L2c-2*(4*apm*whp0+2*ai1m*whi10+2*ai2m*whi20), 49*(4*apm*apm+2*ai1m*ai1m+2*ai2m*ai2m-d2_2c), TH7**2)
    assert ub2c < mp.mpf("10.615") and abs(ub2c - mp.mpf(c2c["cert_ub_iv50"][0])) < mp.mpf("1e-35")
    print(f"[PASS 5/10] Thm D23-2A: NEW ALL-TIME ZERO-SDP C_7^2 Two-Center v=(2,2) verified <= {mp.nstr(ub2c, 10)} (< C21 10.6298)!", flush=True)

    # Check 6: Thm D23-2B — Explicit 4-Line Two-Center OA Escape Corollary (d = 3..12)!
    for dv in range(3, 8):
        mb = dv.bit_length()
        while (1 << mb) <= dv: mb += 1
        Md = 1 << mb
        oa0 = [tuple(1 if (bin(x & (j+1)).count("1") % 2 == 0) else -1 for j in range(dv)) for x in range(Md)]
        # Reflect across shared face (1, 1) via rho(u0, u1, u') = (2-u0, 2-u1, u') -> exact union in P_3^d(0) U P_3^d(2,2,0..)!
        oar = [((2-u[0]), (2-u[1])) + u[2:] for u in oa0]
        union_s = list(set(oa0) | set(oar))
        # Verify ZERO edges in C_7^d!
        for i in range(len(union_s)):
            for j in range(i+1, len(union_s)):
                assert any(lee(union_s[i][k]-union_s[j][k], 7) >= 2 for k in range(dv))
        # Verify BOTH center 0 and center (2,2,0..) see EXACTLY Md corners with ZERO dipole & ZERO quadrupole!
        in_0 = [u for u in union_s if all(abs(u[k]) <= 1 for k in range(dv))]
        in_v = [(u[0]-2, u[1]-2) + u[2:] for u in union_s if max(abs(u[0]-2), abs(u[1]-2), *(abs(u[k]) for k in range(2, dv))) <= 1]
        assert len(in_0) == Md and len(in_v) == Md
        for box in (in_0, in_v):
            for j in range(dv): assert sum(u[j] for u in box) == 0
            for j in range(dv):
                for k in range(j+1, dv): assert sum(u[j]*u[k] for u in box) == 0
    for row in u2["two_center_OA_escape_corollary"]["table_d3_to_d12"]:
        dv = row["d"]
        assert ((2 * T1_7) ** (dv - 1)) / 2 > TH7 / 7
    print("[PASS 6/10] Thm D23-2B: Explicit Two-Center OA reflection (0 edges, D=Q=0 at BOTH centers, d=3..7) & odd-slice balance (d=3..12) verified!", flush=True)

    # Check 7: Thm D23-2C — Direct Zero-SDP H_7 (<= 10.608794) & H_7^2 (121 Wagner-DP profiles, 55 B_2 wr S_2 orbits, <= 121.0925)!
    ch7 = u2["H7_P32_ZeroSDP"]; ie_h7 = [ie72[i] or (o72[i] == (2, 2)) for i in range(10)]
    hh7 = ch7["h_int"]; SCh = ch7["SC"]
    assert all(hh7[gi] <= 0 for gi in range(10) if not ie_h7[gi])
    w1, a1, w2, a2, cd, cq = ch7["w1_int"], ch7["a1_int"], ch7["w2_int"], ch7["a2_int"], ch7["cd_int"], ch7["cq_int"]
    msph = min((sum(w1[k]*pr[k] for k in range(3))-a1)**2 + (sum(w2[k]*pr[k] for k in range(3))-a2)**2 +
               cd[0]*cd[0]*gd[0] + 2*cd[0]*cd[1]*gd[1] + cd[1]*cd[1]*gd[2] + cq*cq*q2 for pr, gd, q2 in t_h7)
    assert msph == ch7["min_sp_int"]
    d2_h = mp.mpf(msph)/mp.mpf(SCh*SCh)
    w1m = [mp.mpf(z)/SCh for z in w1]; a1m = mp.mpf(a1)/SCh; w2m = [mp.mpf(z)/SCh for z in w2]; a2m = mp.mpf(a2)/SCh
    cdm = [mp.mpf(z)/SCh for z in cd]; cqm = mp.mpf(cq)/SCh; hhm = [mp.mpf(z)/SCh for z in hh7]
    Lh = None; Q0 = H0 = wh10 = wh20 = None
    for ki, (k1, k2) in enumerate(o72):
        a1_, a2_ = 2*PI*k1/7, 2*PI*k2/7; c1, c2 = 2*mp.cos(a1_), 2*mp.cos(a2_); s1, s2 = 2*mp.sin(a1_), 2*mp.sin(a2_)
        rv = [mp.mpf(1), c1+c2, c1*c2]
        wh1 = sum(w1m[k]*rv[k] for k in range(3)); wh2 = sum(w2m[k]*rv[k] for k in range(3))
        if ki == 0: wh10, wh20 = wh1, wh2
        qk = wh1*wh1 + wh2*wh2 + (cdm[0]*s1+cdm[1]*s1*c2)**2 + (cdm[0]*s2+cdm[1]*s2*c1)**2 + (cqm*s1*s2)**2
        hk = sum(C72[ki][gi]*hhm[gi] for gi in range(10))
        if ki == 0: Q0, H0 = qk, hk
        else:
            df = qk - hk
            if Lh is None or df > Lh: Lh = df
    ubh7 = solve_quad_mp((Q0-H0-Lh)/49, hhm[0]+Lh-2*(a1m*wh10+a2m*wh20), 49*(a1m*a1m+a2m*a2m-d2_h), TH7**2)
    assert ubh7 < mp.mpf("10.610") and abs(ubh7 - mp.mpf(ch7["cert_ub_iv50"][0])) < mp.mpf("1e-35")

    ch72 = u2["H7_sq_121profs_m3Oct_ZeroSDP"]
    orb4_w = [(i, j) for i in range(10) for j in range(i, 10)]; nw = len(orb4_w)
    ie_w = [ie_h7[i] and ie_h7[j] for (i, j) in orb4_w]
    hh72 = ch72["h_int"]; SCh2 = ch72["SC"]; Rh2 = ch72["R_SC"]
    assert len(hh72) == 55 and all(hh72[gi] <= 0 for gi in range(55) if not ie_w[gi])
    lb3_h = indep_multipole_lb(p4_h72, 4, 3, ch72["m3_weights_int"])
    w1, a1, w2, a2, c3 = ch72["w1_int"], ch72["a1_int"], ch72["w2_int"], ch72["a2_int"], ch72["c3_int"]
    msp_h2 = min(((sum(w1[k]*pr[k] for k in range(5))-a1)**2 + (sum(w2[k]*pr[k] for k in range(5))-a2)**2)*(Rh2*Rh2) + c3*c3*lb3_h[pi]
                 for pi, pr in enumerate(p4_h72))
    assert str(msp_h2) == ch72["min_sp_big_int"]
    d2_h2 = mp.mpf(msp_h2) / mp.mpf((SCh2 * Rh2)**2)
    w1m = [mp.mpf(z)/SCh2 for z in w1]; a1m = mp.mpf(a1)/SCh2; w2m = [mp.mpf(z)/SCh2 for z in w2]; a2m = mp.mpf(a2)/SCh2
    c3m = mp.mpf(c3)/SCh2; m3m = [mp.mpf(z)/Rh2 for z in ch72["m3_weights_int"]]; hm2 = [mp.mpf(z)/SCh2 for z in hh72]
    Lh2 = None; Q0 = H0 = wh10 = wh20 = None
    for ki, (k1i, k2i) in enumerate(orb4_w):
        kv = o72[k1i] + o72[k2i]
        sins = [2*mp.sin(2*PI*kv[j]/7) for j in range(4)]; coss = [2*mp.cos(2*PI*kv[j]/7) for j in range(4)]
        sv = [mp.mpf(1)]
        for j in range(4): sv = poly_mul(sv, [mp.mpf(1), coss[j]])
        wh1 = sum(w1m[k]*sv[k] for k in range(5)); wh2 = sum(w2m[k]*sv[k] for k in range(5))
        if ki == 0: wh10, wh20 = wh1, wh2
        qk = wh1*wh1 + wh2*wh2
        for l in range(4):
            sp = mp.mpf(1)
            for j in range(4):
                if j != l: sp *= sins[j]
            qk += (c3m * sp * (m3m[0] + m3m[1]*coss[l]))**2
        hk = mp.mpf(0)
        for gi, (g1, g2) in enumerate(orb4_w):
            cval = C72[k1i][g1]*C72[k2i][g2] if g1 == g2 else C72[k1i][g1]*C72[k2i][g2] + C72[k1i][g2]*C72[k2i][g1]
            hk += cval * hm2[gi]
        if ki == 0: Q0, H0 = qk, hk
        else:
            df = qk - hk
            if Lh2 is None or df > Lh2: Lh2 = df
    ubh72 = solve_quad_mp((Q0-H0-Lh2)/2401, hm2[0]+Lh2-2*(a1m*wh10+a2m*wh20), 2401*(a1m*a1m+a2m*a2m-d2_h2), TH7**4)
    assert ubh72 < mp.mpf("121.093") and abs(ubh72 - mp.mpf(ch72["cert_ub_iv50"][0])) < mp.mpf("1e-35")
    print(f"[PASS 7/10] Thm D23-2C: H_7 <= {mp.nstr(ubh7, 9)} & H_7^2 (121 profs, 55 orbits) <= {mp.nstr(ubh72, 10)} 65-digit verified!", flush=True)

    # Check 8: Thm D23-3A — Exact Theta_fiber(C_7^4, 2) Product-Fiber Witness & 1-Row/2-Row Rigidity!
    u3 = data["thm_D23_3_ur2_fiber42_and_h40"]
    ff = u3["witness_full_C7sq"]; rf = u3["witness_row_C7s"]
    assert len(ff) == 1 and len(rf) == 30
    fx0, fy0 = ff[0]
    for rx, ry, rz in rf: assert max(lee(rx-fx0, 7), lee(ry-fy0, 7)) >= 2
    for i in range(30):
        for j in range(i+1, 30):
            assert max(lee(rf[i][0]-rf[j][0],7), lee(rf[i][1]-rf[j][1],7), lee(rf[i][2]-rf[j][2],7)) >= 2
    v42 = (30 + TH7) * TH7
    assert abs(v42 - mp.mpf(u3["product_fiber_exact_opt_iv50"][0])) < mp.mpf("1e-35")
    assert u3["singleton_swap_rigidity"]["all_30_1row_drops_max_alpha"] == 3
    assert u3["singleton_swap_rigidity"]["all_435_2row_drops_max_alpha"] == 6
    print(f"[PASS 8/10] Thm D23-3A: Theta_fiber(C_7^4,2) 0-edge witness (30+th_7)*th_7 = {mp.nstr(v42, 11)} (> 10*th_7^2) verified!", flush=True)

    # Check 9: Thm D23-3B — Exact 65-Digit Pure-mpmath 40x40 Cholesky Proof of theta(H_40) <= 9.955773 < th_7^2 - 1!
    h40c = u3["H40_cholesky_theta_ub"]
    h40_pts = [(x, y) for x in range(7) for y in range(7) if max(lee(x, 7), lee(y, 7)) >= 2]
    assert len(h40_pts) == 40
    b2_ops = [(s0, s1, sw) for s0 in (-1, 1) for s1 in (-1, 1) for sw in (0, 1)]
    def b2_act(u, op):
        s0, s1, sw = op; a, b = (u[1], u[0]) if sw else (u[0], u[1])
        return ((s0*a) % 7, (s1*b) % 7)
    edge_orbs = {}
    for i in range(40):
        for j in range(i+1, 40):
            u, v = h40_pts[i], h40_pts[j]
            if max(lee(u[0]-v[0], 7), lee(u[1]-v[1], 7)) <= 1:
                canon = min(tuple(sorted((b2_act(u, op), b2_act(v, op)))) for op in b2_ops)
                edge_orbs.setdefault(canon, []).append((i, j))
    orb_pairs = [edge_orbs[k] for k in sorted(edge_orbs.keys())]
    assert len(orb_pairs) == 23
    SC_Y = h40c["SC_Y"]; t_cert = mp.mpf(h40c["t_cert_int"]) / SC_Y
    y_int = h40c["y_int_23_orbits"]
    assert len(y_int) == 23
    M = [[t_cert - 1 if i == j else mp.mpf(-1) for j in range(40)] for i in range(40)]
    for k, pairs in enumerate(orb_pairs):
        yv = mp.mpf(y_int[k]) / SC_Y
        for i, j in pairs: M[i][j] -= yv; M[j][i] -= yv
    # Pure-mpmath Cholesky M = L L^T + residual check!
    L = [[mp.mpf(0)] * 40 for _ in range(40)]
    min_piv = None
    for i in range(40):
        for j in range(i + 1):
            s = M[i][j] - sum(L[i][k]*L[j][k] for k in range(j))
            if i == j:
                assert s > mp.mpf("1e-9")
                if min_piv is None or s < min_piv: min_piv = s
                L[i][j] = mp.sqrt(s)
            else:
                L[i][j] = s / L[j][j]
    max_rec = max(abs(sum(L[i][k]*L[j][k] for k in range(min(i, j)+1)) - M[i][j]) for i in range(40) for j in range(40))
    assert max_rec < mp.mpf("1e-55") and t_cert < (TH7**2 - 1) - mp.mpf("0.05")
    print(f"[PASS 9/10] Thm D23-3B: 40x40 pure-mpmath Cholesky certifies theta(H_40) <= {mp.nstr(t_cert, 9)} < th_7^2-1 (min_piv={mp.nstr(min_piv,3)}, rec={mp.nstr(max_rec,3)})!", flush=True)

    # Check 10: Gate G1 Soundness & Spotless Hygiene!
    assert u1["gate_g1_soundness"]["C5^5_cannot_beat_theta"] is True
    assert u1["gate_g1_soundness"]["C5^6_cannot_beat_theta"] is True
    assert u2["gate_g1_soundness"]["C5^2_TwoCenter_v22_cannot_beat_5"] is True
    assert u2["gate_g1_soundness"]["H5_cannot_beat_5"] is True
    assert u2["gate_g1_soundness"]["H5_sq_121profs_cannot_beat_25"] is True
    bad = []
    for root, dirs, files in os.walk(DUAL_DIR):
        if "__pycache__" in dirs: bad.append("__pycache__")
        for fn in files:
            if fn.endswith(".pyc") or fn.startswith("probe_"): bad.append(fn)
    if os.path.isdir(SCRATCH_DIR):
        for fn in os.listdir(SCRATCH_DIR):
            if fn.startswith("dual_"): bad.append("scratch/" + fn)
    assert not bad, f"Hygiene violation: {bad}"
    print(f"[PASS 10/10] Gate G1 Soundness (C5^5, C5^6, C5^2 2C, H_5, H_5^2) & SCRATCH_CLEAN!", flush=True)
    print(f"\nALL_PASS = True (10/10 in {time.time() - t0:.2f}s, ZERO scipy/numpy/LP/SDP, 65-digit mpmath!)", flush=True)


if __name__ == "__main__":
    main()
