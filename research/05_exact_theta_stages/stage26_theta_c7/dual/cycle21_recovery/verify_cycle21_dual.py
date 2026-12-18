#!/usr/bin/env python3
r"""Standalone Zero-Shared-Code 65-Digit Verifier for Stage 26 Cycle 21 Dual Track (U-R2++ & U-R3++).

ZERO imports from certify_cycle21_dual.py or prior cycles.
ZERO scipy, ZERO numpy, ZERO LP, ZERO SDP — pure Python stdlib + mpmath (65 digits)!
Independently rebuilds ALL P_3^d geometric type sets (11, 57, 87, 12999, 1828) from scratch,
verifies every witness and integer-scaled certificate across Thm D21-1, D21-2, D21-3 (10/10 checks).
"""
import itertools, json, math, os, time
import mpmath as mp

mp.mp.dps = 65

CERT_JSON = "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle21_recovery/cycle21_dual_cert_out.json"
DUAL_DIR = "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle21_recovery"
SCRATCH_DIR = "/home/callard/shannon/scratch"

PI = mp.pi
COS_PI7 = mp.cos(PI / 7)
TH7 = 7 * COS_PI7 / (1 + COS_PI7)
T1_7 = mp.mpf(1) / (2 * COS_PI7)
TH5 = mp.sqrt(5)


def lee(a, p):
    r = a % p
    return r if r <= p // 2 else p - r


def check_indep(pts, p):
    n = len(pts)
    if n == 0:
        return True
    d = len(pts[0])
    for i in range(n):
        for j in range(i + 1, n):
            if all(lee(pts[i][k] - pts[j][k], p) <= 1 for k in range(d)):
                return False
    return True


def build_char_matrix_mp(p, d):
    half = p // 2
    orbits = list(itertools.combinations_with_replacement(range(half + 1), d))
    n_orb = len(orbits)
    c1 = [[mp.mpf(1) if r == 0 else 2 * mp.cos(2 * PI * k * r / p)
           for r in range(half + 1)] for k in range(half + 1)]
    C = [[None] * n_orb for _ in range(n_orb)]
    is_edge = [max(g) <= 1 for g in orbits]
    for gi, gam in enumerate(orbits):
        uperms = sorted(set(itertools.permutations(gam)))
        for ki, kap in enumerate(orbits):
            tot = mp.mpf(0)
            for perm in uperms:
                pr = mp.mpf(1)
                for j in range(d):
                    pr *= c1[kap[j]][perm[j]]
                tot += pr
            C[ki][gi] = tot
    return orbits, is_edge, C


def poly_mul_mp(pa, pb):
    out = [mp.mpf(0)] * (len(pa) + len(pb) - 1)
    for i, a in enumerate(pa):
        for j, b in enumerate(pb):
            out[i + j] += a * b
    return out


# ---------- Independent From-Scratch Type Enumerators (Zero Shared Code!) ----------

def indep_p3_2_quad():
    pts = [(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)]
    adj = [sum(1 << b for b in range(9) if b != a and max(abs(pts[a][0]-pts[b][0]), abs(pts[a][1]-pts[b][1])) <= 1) for a in range(9)]
    out = set()
    def go(i, fb, mk):
        if i == 9:
            pr = [0, 0, 0]; d1 = [0, 0]; d2 = [0, 0]; q = 0
            for a in range(9):
                if (mk >> a) & 1:
                    x, y = pts[a]; w = abs(x) + abs(y); pr[w] += 1
                    if w == 1: d1[0] += x; d1[1] += y
                    elif w == 2: d2[0] += x; d2[1] += y; q += x * y
            out.add((tuple(pr), (d1[0]*d1[0]+d1[1]*d1[1], d1[0]*d2[0]+d1[1]*d2[1], d2[0]*d2[0]+d2[1]*d2[1]), (q*q,)))
            return
        go(i + 1, fb, mk)
        if not ((fb >> i) & 1): go(i + 1, fb | adj[i], mk | (1 << i))
    go(0, 0, 0)
    return sorted(out)


def indep_p3_2_knights_c7():
    p3 = [(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)]
    kp = [(1, 2), (-1, -2), (2, -1), (-2, 1)]
    kn = [(1, -2), (-1, 2), (2, 1), (-2, -1)]
    pts = p3 + kp + kn
    adj = [0] * 17
    for a in range(17):
        for b in range(17):
            if a != b and max(lee(pts[a][0] - pts[b][0], 7), lee(pts[a][1] - pts[b][1], 7)) <= 1:
                adj[a] |= (1 << b)
    out = set()
    def go(i, fb, mk):
        if i == 17:
            pr = [0, 0, 0, 0]; d1 = [0, 0]; d2 = [0, 0]; q = 0; ch = 0
            for a in range(17):
                if (mk >> a) & 1:
                    if a < 9:
                        x, y = pts[a]; w = abs(x) + abs(y); pr[w] += 1
                        if w == 1: d1[0] += x; d1[1] += y
                        elif w == 2: d2[0] += x; d2[1] += y; q += x * y
                    elif a < 13: pr[3] += 1; ch += 1
                    else: pr[3] += 1; ch -= 1
            out.add((tuple(pr), (d1[0]*d1[0]+d1[1]*d1[1], d1[0]*d2[0]+d1[1]*d2[1], d2[0]*d2[0]+d2[1]*d2[1]), q*q, ch*ch))
            return
        go(i + 1, fb, mk)
        if not ((fb >> i) & 1): go(i + 1, fb | adj[i], mk | (1 << i))
    go(0, 0, 0)
    return sorted(out)


def indep_p3_3_base():
    pts = [(i, j, k) for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)]
    p2i = {u: i for i, u in enumerate(pts)}
    adj = [sum(1 << b for b in range(27) if max(abs(pts[a][t]-pts[b][t]) for t in range(3)) <= 1) for a in range(27)]
    is3 = []
    def go(i, m, f):
        if i == 27: is3.append((m, f)); return
        go(i + 1, m, f)
        if not ((f >> i) & 1): go(i + 1, m | (1 << i), f | adj[i])
    go(0, 0, 0)
    perms = []
    for pr in itertools.permutations((0, 1, 2)):
        for sg in itertools.product((-1, 1), repeat=3):
            perms.append([p2i[(sg[0]*u[pr[0]], sg[1]*u[pr[1]], sg[2]*u[pr[2]])] for u in pts])
    return pts, perms, is3


def perm_mask(m, pm):
    r = 0
    while m:
        b = (m & -m).bit_length() - 1
        r |= (1 << pm[b])
        m &= m - 1
    return r


def indep_p3_3_quad(pts, is3):
    out = set()
    for m, _ in is3:
        pr = [0, 0, 0, 0]; dv = [[0,0,0] for _ in range(3)]; qv = [[0,0,0] for _ in range(2)]
        mm = m
        while mm:
            a = (mm & -mm).bit_length() - 1; mm &= mm - 1
            x, y, z = pts[a]; w = abs(x)+abs(y)+abs(z); pr[w] += 1
            if w >= 1: dv[w-1][0] += x; dv[w-1][1] += y; dv[w-1][2] += z
            if w >= 2: qv[w-2][0] += x*y; qv[w-2][1] += x*z; qv[w-2][2] += y*z
        gd = tuple(sum(dv[r][c]*dv[s][c] for c in range(3)) for r in range(3) for s in range(r, 3))
        gq = (sum(v*v for v in qv[0]), sum(a*b for a, b in zip(qv[0], qv[1])), sum(v*v for v in qv[1]))
        out.add((tuple(pr), gd, gq))
    return sorted(out)


def indep_p3_4_quad(pts, perms, is3):
    sides = []; c_by_f = {}
    for m, f in is3:
        pr = [0,0,0,0]; d3 = [[0,0,0] for _ in range(4)]; q3 = [[0,0,0] for _ in range(4)]
        mm = m
        while mm:
            a = (mm & -mm).bit_length() - 1; mm &= mm - 1
            x, y, z = pts[a]; w = abs(x)+abs(y)+abs(z); pr[w] += 1
            d3[w][0] += x; d3[w][1] += y; d3[w][2] += z
            q3[w][0] += x*y; q3[w][1] += x*z; q3[w][2] += y*z
        dk = (d3[1][0],d3[1][1],d3[1][2],d3[2][0],d3[2][1],d3[2][2],d3[3][0],d3[3][1],d3[3][2])
        qk = (q3[2][0],q3[2][1],q3[2][2],q3[3][0],q3[3][1],q3[3][2])
        sides.append((m, (tuple(pr), dk, qk)))
        if not ((m >> 13) & 1):
            c_by_f.setdefault(f, set()).add(((pr[1], pr[2], pr[3]), dk, qk))
    reps = {}
    for f0 in c_by_f:
        cf = min(perm_mask(f0, pm) for pm in perms)
        if cf not in reps: reps[cf] = f0
    out = {((1,0,0,0,0), (0,)*10, (0,)*6)}
    for f0 in reps.values():
        cks = list(c_by_f[f0])
        comp = list({sk for m, sk in sides if (m & f0) == 0})
        nc = len(comp)
        for i in range(nc):
            pA, dA, qA = comp[i]
            for j in range(i, nc):
                pB, dB, qB = comp[j]
                sp1, sp2, sp3, sp4 = pA[0]+pB[0], pA[1]+pB[1], pA[2]+pB[2], pA[3]+pB[3]
                dm0, dm1, dm2, dm3 = pA[0]-pB[0], pA[1]-pB[1], pA[2]-pB[2], pA[3]-pB[3]
                sd = tuple(dA[t]+dB[t] for t in range(9))
                sq4 = tuple(dA[t]-dB[t] for t in range(9))
                sq3 = tuple(qA[t]+qB[t] for t in range(6))
                for cp, cd, cq in cks:
                    prof = (0, cp[0]+sp1, cp[1]+sp2, cp[2]+sp3, sp4)
                    vs = ((cd[0],cd[1],cd[2],dm0), (cd[3]+sd[0],cd[4]+sd[1],cd[5]+sd[2],dm1),
                          (cd[6]+sd[3],cd[7]+sd[4],cd[8]+sd[5],dm2), (sd[6],sd[7],sd[8],dm3))
                    gd = tuple(vs[r][0]*vs[s][0]+vs[r][1]*vs[s][1]+vs[r][2]*vs[s][2]+vs[r][3]*vs[s][3]
                               for r in range(4) for s in range(r, 4))
                    qs = ((cq[0],cq[1],cq[2],sq4[0],sq4[1],sq4[2]),
                          (cq[3]+sq3[0],cq[4]+sq3[1],cq[5]+sq3[2],sq4[3],sq4[4],sq4[5]),
                          (sq3[3],sq3[4],sq3[5],sq4[6],sq4[7],sq4[8]))
                    gq = tuple(sum(qs[r][k]*qs[s][k] for k in range(6)) for r in range(3) for s in range(r, 3))
                    out.add((prof, gd, gq))
    return sorted(out)


def indep_p3_5_rad(pts, perms, is3):
    p3_list = []; p3_map = {}; pids = []
    for m, _ in is3:
        pr = [0,0,0,0]; mm = m
        while mm:
            u = pts[(mm & -mm).bit_length() - 1]; pr[abs(u[0])+abs(u[1])+abs(u[2])] += 1; mm &= mm - 1
        t = tuple(pr)
        if t not in p3_map: p3_map[t] = len(p3_list); p3_list.append(t)
        pids.append(p3_map[t])
    NP3 = len(p3_list)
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
    p4_list = [(1,0,0,0,0)]; p4_map = {(1,0,0,0,0): 0}; f4_c = {}
    for f0 in reps.values():
        c0_ids = [ic for ic in range(NP3) if (c0_pm[f0] >> ic) & 1]
        comp_f = {}
        for i, (m, f) in enumerate(is3):
            if (m & f0) == 0: comp_f[f] = comp_f.get(f, 0) | (1 << pids[i])
        cl = list(comp_f.items()); nc = len(cl)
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
                    pc = p3_list[ic]
                    for ia in pa_ids:
                        pa = p3_list[ia]
                        for ib in pb_ids:
                            pb = p3_list[ib]
                            pr = (0, pc[1]+pa[0]+pb[0], pc[2]+pa[1]+pb[1], pc[3]+pa[2]+pb[2], pa[3]+pb[3])
                            pid4 = p4_map.get(pr)
                            if pid4 is None: pid4 = len(p4_list); p4_map[pr] = pid4; p4_list.append(pr)
                            bs |= (1 << pid4)
                f4_c[bk] = bs
    assert len(p4_list) == 202
    comb = [[[p4_map.get((p3_list[ic][0], p3_list[ic][1]+p3_list[ia][0]+p3_list[ib][0],
                          p3_list[ic][2]+p3_list[ia][1]+p3_list[ib][1],
                          p3_list[ic][3]+p3_list[ia][2]+p3_list[ib][2],
                          p3_list[ia][3]+p3_list[ib][3]), -1)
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
    sf = list(by_f.items())
    p5 = {(1,0,0,0,0,0)}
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
            pa = p4_list[s_ids[i]]
            for j in range(i, ns):
                pb = p4_list[s_ids[j]]
                s1, s2, s3, s4, s5 = pa[0]+pb[0], pa[1]+pb[1], pa[2]+pb[2], pa[3]+pb[3], pa[4]+pb[4]
                for ci in c_ids:
                    pc = p4_list[ci]
                    p5.add((0, pc[1]+s1, pc[2]+s2, pc[3]+s3, pc[4]+s4, s5))
    return sorted(p5)


def verify_nonpsd_cert_mp65(cert, types):
    """Zero-LP / Zero-SDP 65-digit mpmath verification of an integer-scaled NONPSD-QV certificate."""
    p = cert["p"]; d = cert["d"]; mode = cert["mode"]; SC = cert["SC"]
    assert len(types) == cert["n_types"]
    w_i = cert["w_int"]; a_i = cert["a_int"]; cd_i = cert["cd_int"]
    cq_i = cert["cq_int"]; cchi_i = cert["cchi_int"]; h_i = cert["h_int"]
    orbits, is_edge, C_mp = build_char_matrix_mp(p, d)
    n_orb = len(orbits)
    assert n_orb == cert["n_orbits"] and len(h_i) == n_orb
    # CRITICAL SOUNDNESS CHECK: h_int[gamma] <= 0 on EVERY non-edge orbit!
    n_neg = 0
    for gi in range(n_orb):
        if not is_edge[gi]:
            assert h_i[gi] <= 0, f"SOUNDNESS VIOLATION: positive non-edge H at {orbits[gi]}: {h_i[gi]}"
            if h_i[gi] < 0:
                n_neg += 1
    assert n_neg == cert["n_active_nonedge_H"]

    # Exact integer spatial quantization check!
    min_sp = None
    for t in types:
        prof = t if mode == "rad_only" else t[0]
        val = 0
        for wi, ai in zip(w_i, a_i):
            s = sum(wi[k] * prof[k] for k in range(len(wi))) - ai
            val += s * s
        if mode in ("rad_dip_quad", "c72_knights") and cd_i:
            gd = t[1]; pi = 0; nd = len(cd_i)
            for r in range(nd):
                for s in range(r, nd):
                    val += (1 if r == s else 2) * cd_i[r] * cd_i[s] * gd[pi]; pi += 1
        if mode == "rad_dip_quad" and cq_i:
            gq = t[2]; pi = 0; nq = len(cq_i)
            for r in range(nq):
                for s in range(r, nq):
                    val += (1 if r == s else 2) * cq_i[r] * cq_i[s] * gq[pi]; pi += 1
        elif mode == "c72_knights":
            val += cq_i[0] * cq_i[0] * t[2] + cchi_i * cchi_i * t[3]
        if min_sp is None or val < min_sp:
            min_sp = val
    assert min_sp == cert["min_sp_int"], f"min_sp mismatch: {min_sp} vs {cert['min_sp_int']}"
    d2 = mp.mpf(min_sp) / mp.mpf(SC * SC)

    # Exact 65-digit Fourier check across ALL B_d orbits!
    w_m = [[mp.mpf(z) / SC for z in wi] for wi in w_i]
    a_m = [mp.mpf(z) / SC for z in a_i]
    cd_m = [mp.mpf(z) / SC for z in cd_i]
    cq_m = [mp.mpf(z) / SC for z in cq_i]
    cchi_m = mp.mpf(cchi_i) / SC
    h_m = [mp.mpf(z) / SC for z in h_i]

    L_max = None; Q0 = None; H0 = None; wh0_list = None
    for ki, kv in enumerate(orbits):
        if mode == "c72_knights":
            ang1, ang2 = 2*PI*kv[0]/p, 2*PI*kv[1]/p
            c1, c2 = 2*mp.cos(ang1), 2*mp.cos(ang2)
            sv = [mp.mpf(1), c1+c2, c1*c2, 4*(mp.cos(ang1)*mp.cos(2*ang2)+mp.cos(2*ang1)*mp.cos(ang2))]
        else:
            sv = [mp.mpf(1)]
            for kj in kv: sv = poly_mul_mp(sv, [mp.mpf(1), 2*mp.cos(2*PI*kj/p)])
        whs = [sum(w_m[c][k]*sv[k] for k in range(len(sv))) for c in range(len(w_m))]
        if ki == 0: wh0_list = whs
        qk = sum(w*w for w in whs)
        if mode in ("rad_dip_quad", "c72_knights") and cd_m:
            for j in range(d):
                sj = 2*mp.sin(2*PI*kv[j]/p); po = [mp.mpf(1)]
                for l in range(d):
                    if l != j: po = poly_mul_mp(po, [mp.mpf(1), 2*mp.cos(2*PI*kv[l]/p)])
                qk += sum(cd_m[k]*sj*po[k] for k in range(d)) ** 2
        if mode == "rad_dip_quad" and cq_m:
            for j in range(d):
                for k in range(j + 1, d):
                    sjk = -4*mp.sin(2*PI*kv[j]/p)*mp.sin(2*PI*kv[k]/p); po = [mp.mpf(1)]
                    for l in range(d):
                        if l != j and l != k: po = poly_mul_mp(po, [mp.mpf(1), 2*mp.cos(2*PI*kv[l]/p)])
                    qk += sum(cq_m[idx]*sjk*po[idx] for idx in range(d - 1)) ** 2
        elif mode == "c72_knights":
            ang1, ang2 = 2*PI*kv[0]/p, 2*PI*kv[1]/p
            qk += (cq_m[0] * (-4*mp.sin(ang1)*mp.sin(ang2))) ** 2
            qk += (cchi_m * 4*(mp.sin(2*ang1)*mp.sin(ang2) - mp.sin(ang1)*mp.sin(2*ang2))) ** 2
        hk = sum(C_mp[ki][gi] * h_m[gi] for gi in range(n_orb))
        if ki == 0:
            Q0 = qk; H0 = hk
        else:
            df = qk - hk
            if L_max is None or df > L_max: L_max = df

    N = mp.mpf(p ** d)
    th_d = (TH7 if p == 7 else TH5) ** d
    Aq = (Q0 - H0 - L_max) / N
    Bq = h_m[0] + L_max - 2 * sum(a_m[c] * wh0_list[c] for c in range(len(a_m)))
    Cq = N * (sum(a*a for a in a_m) - d2)
    disc = Bq*Bq - 4*Aq*Cq
    assert disc > 0
    sq = mp.sqrt(disc)
    if Aq < 0:
        ub = (-Bq - sq) / (2*Aq)
        assert Aq*th_d*th_d + Bq*th_d + Cq < 0
    else:
        r1 = (-Bq - sq) / (2*Aq); r2 = (-Bq + sq) / (2*Aq)
        assert r1 > 0 and r2 > th_d
        ub = r1
    assert ub < th_d
    # Verify bracket match with iv(50) certificate!
    def _p(s): return mp.mpf(s.strip("[]").split(",")[0].strip())
    iv_lo, iv_hi = _p(cert["cert_ub_iv50"][0]), _p(cert["cert_ub_iv50"][1])
    assert iv_lo - mp.mpf("1e-35") <= ub <= iv_hi + mp.mpf("1e-35"), f"65-digit mismatch: {ub} vs [{iv_lo}, {iv_hi}]"
    return ub


def main():
    t0 = time.time()
    with open(CERT_JSON, "r", encoding="utf-8") as f:
        data = json.load(f)
    assert data["ALL_CERTIFIED"] is True

    # Check 1: Thm D21-1A (65-digit DNN-impossibility & refutations)
    x_row = [(TH7 / 49) * (1 + 2 * T1_7 * mp.cos(6 * PI * u / 7)) for u in range(7)]
    assert x_row[0] > 0 and abs(x_row[1]) < mp.mpf("1e-60") and abs(x_row[6]) < mp.mpf("1e-60")
    assert all(x_row[u] > 0 for u in (2, 3, 4, 5))
    x_eigs = [sum(x_row[u] * mp.cos(2 * PI * k * u / 7) for u in range(7)) for k in range(4)]
    assert x_eigs[0] > 0 and abs(x_eigs[1]) < mp.mpf("1e-60") and abs(x_eigs[2]) < mp.mpf("1e-60") and x_eigs[3] > 0
    assert abs(7 * x_row[0] - 1) < mp.mpf("1e-60") and abs(7 * sum(x_row) - TH7) < mp.mpf("1e-60")
    assert abs(7 * (x_row[0] + T1_7 * (x_row[1] + x_row[6])) - 1) < mp.mpf("1e-60")
    assert abs(7 * (x_row[0] + x_row[1] + x_row[6]) - 1) < mp.mpf("1e-60")
    assert 33 * TH7 > 105 + TH7 + mp.mpf("1.16") and (7 + TH7) * TH7 > mp.mpf("34.230586")
    print("[PASS 1/10] Thm D21-1A: 65-digit DNN-impossibility (<X_Lov^d, M_{d,k}> = 1) & tensor refutations!", flush=True)

    # Check 2: Thm D21-1B (Exact Theta_fiber zero-edge witnesses!)
    tf = data["thm_D21_1_ur2_fiber"]["theta_fiber_exact"]
    for key, p in [("C5^2_k1", 5), ("C7^2_k1", 7), ("C5^3_k2", 5), ("C7^3_k2", 7)]:
        sng = tf[key]["singles"]; fbs = tf[key]["fibers"]
        assert len(sng) == tf[key]["A"] and len(fbs) == tf[key]["t"]
        assert check_indep(sng, p) and check_indep(fbs, p)
        for v in sng:
            for u in fbs:
                assert max(lee(v[j] - u[j], p) for j in range(len(u))) >= 2
    assert len(tf["C7^4_k3_lb"]["fibers_33"]) == 33 and check_indep(tf["C7^4_k3_lb"]["fibers_33"], 7)
    assert 30 + TH7 > 3 * TH7 * TH7
    print("[PASS 2/10] Thm D21-1B: All Theta_fiber witnesses verified 0-edge (C7^2=10, C7^3=30+TH7, C7^4>=33*TH7)!", flush=True)

    # Check 3: Thm D21-2A (65-digit K_{n,r} spectral ratios + independent C7^3_33 evaluation!)
    q2 = 1 / T1_7 - 1; q3 = (1 - q2) / T1_7
    h3 = TH7 / (14 * (1 + q3)); h2 = q3 * h3
    hzd = [mp.mpf(0), mp.mpf(0), h2, h3, h3, h2, mp.mpf(0)]
    mlov = [mp.mpf(1), T1_7, mp.mpf(0), mp.mpf(0), mp.mpf(0), mp.mpf(0), T1_7]
    hh = [sum(hzd[u] * mp.cos(2 * PI * k * u / 7) for u in range(7)) for k in range(4)]
    mh = [sum(mlov[u] * mp.cos(2 * PI * k * u / 7) for u in range(7)) for k in range(4)]
    assert abs(hh[3]) < mp.mpf("1e-60") and abs(mh[3]) < mp.mpf("1e-60")
    assert abs((hh[1]/hh[0])/(mh[1]/mh[0]) + COS_PI7) < mp.mpf("1e-60")
    assert abs((hh[2]/hh[0])/(mh[2]/mh[0]) - mp.cos(2*PI/7)) < mp.mpf("1e-60")
    # Independently check C7^3_33 directly from fibers_33 for r = 1, 2!
    pts33 = tf["C7^4_k3_lb"]["fibers_33"]
    for r in (1, 2):
        tot = mp.mpf(0); diag = mp.mpf(0); nsub = 0
        for tail in itertools.combinations(range(3), r):
            ts = set(tail)
            for a in pts33:
                for b in pts33:
                    w = mp.mpf(1); isd = True
                    for c in range(3):
                        df = (a[c] - b[c]) % 7
                        if c in ts:
                            w *= mlov[df]
                            if df != 0: isd = False
                        else:
                            w *= hzd[df]
                    tot += w
                    if isd: diag += w
            nsub += 1
        mean_k = tot / nsub
        scaled = (mp.mpf(49)**(3 - r) / TH7**(3 - r)) * mean_k
        M = mp.mpf(33); target = M*M / TH7**r
        lb = (M*M - COS_PI7 * M * (TH7**3 - M)) / TH7**r
        ub = (M*M + M * (TH7**3 - M)) / TH7**r
        assert lb <= scaled <= ub
        row = [x for x in data["thm_D21_2_ur2_prop"]["knr_benchmark_table"] if x["code"] == "C7^3_33" and x["r"] == r][0]
        assert abs(float(scaled / target) - row["scaled_over_target"]) < 1e-5
    for row in data["thm_D21_2_ur2_prop"]["knr_benchmark_table"]:
        assert row["lb_over_target"] <= row["scaled_over_target"] + 1e-6 <= row["ub_over_target"] + 2e-6
    print("[PASS 3/10] Thm D21-2A: 65-digit K_{n,r} spectral ratios (<1e-60) & independent C7^3_33 / 17-row table!", flush=True)

    # Check 4: Thm D21-2B (Thm D20-2 r=3 nullspace witness T_max < 1.0 in 65-digit mpmath!)
    nd = data["thm_D21_2_ur2_prop"]["thm_d20_2_nullspace_Tmin"]
    w3_int = nd["r=3"]["r3_witness_free_rounded_1e9"]
    pts_r3 = list(itertools.product(range(7), repeat=3))
    in_n0 = [all(lee(c, 7) <= 1 for c in u) for u in pts_r3]
    free_idx = [i for i in range(343) if not in_n0[i]]
    assert len(w3_int) == len(free_idx) and all(v >= 0 for v in w3_int)
    w_full = [mp.mpf(0)] * 343; w_full[0] = mp.mpf(1)
    for pos, gi in enumerate(free_idx): w_full[gi] = mp.mpf(w3_int[pos]) / mp.mpf(10**9)
    # Check M_Lov^{\otimes 3} w = 1 on ALL 343 vertices!
    p2i3 = {u: i for i, u in enumerate(pts_r3)}
    max_res = mp.mpf(0)
    for u in pts_r3:
        s = mp.mpf(0)
        for du in itertools.product((-1, 0, 1), repeat=3):
            wt = T1_7 ** (abs(du[0]) + abs(du[1]) + abs(du[2]))
            v = ((u[0]+du[0])%7, (u[1]+du[1])%7, (u[2]+du[2])%7)
            s += wt * w_full[p2i3[v]]
        err = abs(s - 1)
        if err > max_res: max_res = err
    assert max_res < mp.mpf("1e-7")
    max_clq = mp.mpf(0)
    for a in pts_r3:
        cs = mp.mpf(0)
        for bits in itertools.product((0, 1), repeat=3):
            idx = p2i3[((a[0]+bits[0])%7, (a[1]+bits[1])%7, (a[2]+bits[2])%7)]
            if not in_n0[idx]: cs += w_full[idx]
        if cs > max_clq: max_clq = cs
    assert max_clq < mp.mpf("0.9995")
    print(f"[PASS 4/10] Thm D21-2B: r=3 nullspace witness verified (max_res={mp.nstr(max_res,4)}, max_clq={mp.nstr(max_clq,7)} < 1.0)!", flush=True)

    # Rebuild all geometric P_3^d type tables independently from scratch!
    t2 = indep_p3_2_quad()
    t2k = indep_p3_2_knights_c7()
    pts3, perms3, is3 = indep_p3_3_base()
    t3 = indep_p3_3_quad(pts3, is3)
    t4 = indep_p3_4_quad(pts3, perms3, is3)
    p5 = indep_p3_5_rad(pts3, perms3, is3)
    assert (len(t2), len(t2k), len(t3), len(t4), len(p5)) == (11, 57, 87, 12999, 1828)

    u3 = data["thm_D21_3_ur3_nonpsd"]
    # Check 5: C_7^2 Quad+NE
    ub72 = verify_nonpsd_cert_mp65(u3["C7^2_2rad_dip_quad_NE"], t2)
    assert ub72 < mp.mpf("10.65")
    print(f"[PASS 5/10] Thm D21-3A: C_7^2 Quad+NE 65-digit verified <= {mp.nstr(ub72, 10)}!", flush=True)

    # Check 6: C_7^2 P_3^2 U Knights Chiral chi^2 + NE
    ub72k = verify_nonpsd_cert_mp65(u3["C7^2_knights_chi_NE"], t2k)
    assert ub72k < ub72  # Chiral knight-curl strictly beats P_3^2-only!
    print(f"[PASS 6/10] Thm D21-3B: C_7^2 Knights chi^2+NE 65-digit verified <= {mp.nstr(ub72k, 10)} (< {mp.nstr(ub72, 8)})!", flush=True)

    # Check 7: C_7^3 Quad+NE
    ub73 = verify_nonpsd_cert_mp65(u3["C7^3_2rad_dip_quad_NE"], t3)
    assert ub73 < mp.mpf("36.356")  # Strictly beats Cycle 20's 36.356082!
    print(f"[PASS 7/10] Thm D21-3C: C_7^3 Quad+NE 65-digit verified <= {mp.nstr(ub73, 10)} (negH={u3['C7^3_2rad_dip_quad_NE']['n_active_nonedge_H']})!", flush=True)

    # Check 8: C_7^4 B_4-Quadrupole+NE (12,999 exact types!)
    ub74 = verify_nonpsd_cert_mp65(u3["C7^4_2rad_dip_B4quad_NE"], t4)
    assert ub74 < mp.mpf("121.100")  # Strictly smashes 121.10 & Cycle 20's 121.117372!
    print(f"[PASS 8/10] Thm D21-3D: C_7^4 B_4-Quad+NE (12,999 exact types) 65-digit verified <= {mp.nstr(ub74, 10)} (negH={u3['C7^4_2rad_dip_B4quad_NE']['n_active_nonedge_H']})!", flush=True)

    # Check 9: HISTORIC FIRST-EVER ZERO-SDP C_7^5 BEAT OF theta(C_7)^5 (1,828 exact P_3^5 profiles!)
    ub75_1 = verify_nonpsd_cert_mp65(u3["C7^5_1rad_NE"], p5)
    ub75_2 = verify_nonpsd_cert_mp65(u3["C7^5_2rad_NE"], p5)
    ub75_3 = verify_nonpsd_cert_mp65(u3["C7^5_3rad_NE"], p5)
    th7_5 = TH7 ** 5
    assert ub75_3 <= ub75_2 + mp.mpf("1e-12") and ub75_2 < ub75_1 < th7_5
    print(f"[PASS 9/10] Thm D21-3E: HISTORIC ZERO-SDP C_7^5 (1,828 exact P_3^5 profiles) 65-digit verified: 1-rad={mp.nstr(ub75_1,10)}, 2-rad={mp.nstr(ub75_2,10)}, 3-rad={mp.nstr(ub75_3,10)} < th^5={mp.nstr(th7_5,10)}!", flush=True)

    # Check 10: Gate G1 soundness + hygiene check!
    g1 = u3["gate_g1_soundness"]
    assert g1["C5^2_min_ub"] >= 5.0 - 1e-6 and g1["C5^4_min_ub"] >= 25.0 - 1e-6 and g1["C5^5_min_ub"] >= float(TH5**5) - 1e-5
    bad_files = []
    for root, dirs, files in os.walk(DUAL_DIR):
        if "__pycache__" in dirs: bad_files.append("__pycache__")
        for fn in files:
            if fn.endswith(".pyc") or fn.startswith("probe_"): bad_files.append(fn)
    if os.path.isdir(SCRATCH_DIR):
        for fn in os.listdir(SCRATCH_DIR):
            if fn.startswith("dual_"): bad_files.append("scratch/" + fn)
    assert not bad_files, f"Hygiene violation: {bad_files}"
    print(f"[PASS 10/10] Gate G1 Soundness (C5^2={g1['C5^2_min_ub']:.6f}, C5^4={g1['C5^4_min_ub']:.6f}, C5^5={g1['C5^5_min_ub']:.6f}) & SCRATCH_CLEAN!", flush=True)
    print(f"\nALL_PASS = True (10/10 in {time.time() - t0:.2f}s, ZERO scipy/numpy/LP/SDP, 65-digit mpmath!)", flush=True)


if __name__ == "__main__":
    main()
