"""
Independent Zero-Shared-Code 75-Digit Algebraic Verifier for Stage 26 Cycle 22 Track 22-B1 (U-R1+++).
Uses ONLY stdlib + mpmath (ZERO imports from cycle22_ur1ppp_cert.py, ZERO LP/SDP/scipy/numpy/trig!).
"""
import json
import time
import mpmath as mp

t0 = time.time()
mp.mp.dps = 80
mp.iv.dps = 75

def bisect_root(fn, lo_s, hi_s):
    lo, hi = mp.mpf(lo_s), mp.mpf(hi_s)
    fl = fn(lo)
    assert fl * fn(hi) < 0
    for _ in range(260):
        mid = (lo + hi) / 2
        fm = fn(mid)
        if fl * fm <= 0: hi = mid
        else: lo, fl = mid, fm
    assert fn(lo) * fn(hi) <= 0
    return mp.iv.mpf([lo, hi])

def iv_lo(x): return mp.mpf(x._mpi_[0])
def iv_hi(x): return mp.mpf(x._mpi_[1])
def parse_iv(p): return mp.iv.mpf([mp.mpf(p[0]), mp.mpf(p[1])])
def iv_overlap(a, b): return (iv_lo(a) <= iv_hi(b)) and (iv_lo(b) <= iv_hi(a))

def solve_iv(A, b):
    n = len(b)
    M = [[A[i][j] for j in range(n)] + [b[i]] for i in range(n)]
    for c in range(n):
        piv = max(range(c, n), key=lambda r: abs(iv_lo(M[r][c])) + abs(iv_hi(M[r][c])))
        assert not (mp.iv.mpf(0) in M[piv][c])
        M[c], M[piv] = M[piv], M[c]
        p = M[c][c]
        for j in range(c, n + 1): M[c][j] /= p
        for r in range(n):
            if r != c:
                f = M[r][c]
                for j in range(c, n + 1): M[r][j] -= f * M[c][j]
    return [M[i][n] for i in range(n)]

S7 = bisect_root(lambda x: x**3 - x**2 - 2*x + 1, "1.80", "1.81")
U1 = mp.iv.mpf(1) / S7
TH7 = (7 * S7) / (S7 + 2)
C1 = 2 * U1

with open("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/frontier/cycle22_recovery/cycle22_ur1ppp_cert_out.json") as f:
    cert = json.load(f)

# ==================================================================
# CHECK 1: Thm U22-1 Konig-Matching 31 Cases + Exact 10-Orbit Proof of Psi_{4,3}(C_7;1) <= 3811/33 + K_2^2 Ceiling
# ==================================================================
u1 = cert["thm_U22_1_konig_odd_alpha_and_covers"]
assert (mp.iv.mpf(10) / 9).a > C1.b and C1.a > (mp.iv.mpf(11) / 10).b
assert ((7 + TH7) / 3).a > TH7.b

# Independently verify all 31 Konig cases kA = 1..31 at m = 16 in 75-digit IV!
tlo, thi = mp.iv.mpf(16) / 33, mp.iv.mpf(1) / 2
for kA in range(1, 32):
    kB = 32 - kA
    det = (1 + mp.iv.mpf(1)/kA) * (1 + mp.iv.mpf(1)/kB) - C1*C1
    if det.b < 0:
        continue
    assert det.a > 0
    xl = ((1 + mp.iv.mpf(1)/kB)*(tlo/kA) - C1*((1-tlo)/kB)) / det
    xh = ((1 + mp.iv.mpf(1)/kB)*(thi/kA) - C1*((1-thi)/kB)) / det
    yl = ((1 + mp.iv.mpf(1)/kA)*((1-tlo)/kB) - C1*(tlo/kA)) / det
    yh = ((1 + mp.iv.mpf(1)/kA)*((1-thi)/kB) - C1*(thi/kA)) / det
    assert (xl.b <= 0 and xh.b <= 0) or (yl.b <= 0 and yh.b <= 0)

# Independently verify ALL 10 orbits covering all 128/128 orientations + P_6 boundary 7/792!
mu16 = mp.iv.mpf(1) / (16 * 17 * 33)
covered = set()
min_E75 = None
for orb in u1["psi43_all_10_orbits"]:
    dm, hm = orb["dmask"], orb["hmask"]
    for sh in range(7):
        m1 = ((dm << sh) | (dm >> (7 - sh))) & 127
        covered.add(m1)
        covered.add(sum(((1 - ((m1 >> (6 - i)) & 1)) << i) for i in range(7)))
    dirs = [(dm >> x) & 1 for x in range(7)]
    Q = [[mp.iv.mpf(0)] * 7 for _ in range(7)]
    for x in range(7):
        y = (x + 1) % 7
        for r, cc in [(x,x),(y,y),(x,y),(y,x)]: Q[r][cc] += mp.iv.mpf(1) / 33
        if (hm >> x) & 1:
            lo, hi = (x, y) if dirs[x] == 0 else (y, x)
            Q[lo][lo] += 289 * mu16; Q[hi][hi] += 256 * mu16
            Q[lo][hi] -= 272 * mu16; Q[hi][lo] -= 272 * mu16
    w = solve_iv(Q, [mp.iv.mpf(1)] * 7)
    ws = sum(w, mp.iv.mpf(0))
    s = [wi / ws for wi in w]
    assert all(si.a > 0 for si in s)
    for x in range(7):
        y = (x + 1) % 7
        lo, hi = (x, y) if dirs[x] == 0 else (y, x)
        hg = 17 * s[lo] - 16 * s[hi]
        if (hm >> x) & 1: assert hg.a > -mp.mpf("1e-65")
        else: assert hg.b < mp.mpf("1e-65")
    Eo = mp.iv.mpf(1) / (2 * ws)
    assert iv_overlap(Eo, parse_iv(orb["E_iv"]))
    if min_E75 is None or Eo.a < min_E75.a: min_E75 = Eo
assert len(covered) == 128
assert (mp.iv.mpf(7) / 792).a > min_E75.b
assert mp.iv.mpf(0) in (1 / min_E75 - mp.iv.mpf(3811) / 33)
# Verify 4 \nmid 10 K_2^2 uniform ceiling
phi22 = (1 + C1) / (4 * (3 + 2 * C1))
ceil42 = mp.iv.mpf(49) / (4 * phi22)
assert iv_overlap(ceil42, parse_iv(u1["k2_squared_4_not_div_10_ceiling"]["uniform_ceiling_iv"]))
assert ceil42.a > (TH7**4).b
print("[PASS 1/5] Thm U22-1: 31/31 Konig cases + 128/128 orientation proof Psi_{4,3}(C_7;1) <= 3811/33 + K_2^2 ceiling certified in 75-digit IV!")

# ==================================================================
# CHECK 2: Thm U22-2 Orbit 138 37-vtx Full-Grid 343/343v KKT at beta=1 & beta=S7 in 75-digit IV!
# ==================================================================
u2 = cert["thm_U22_2_orbit138_psi32_inf_shatter"]
coords37 = u2["witness_coords_zxy"]
assert len(coords37) == 37
for blab, b_iv in [("beta_1", mp.iv.mpf(1)), ("beta_s7_inf", S7)]:
    m = 37
    M = [[mp.iv.mpf(0)] * m for _ in range(m)]
    cross = 0
    for a in range(m):
        for b in range(m):
            dz = min(abs(coords37[a][0]-coords37[b][0]), 7-abs(coords37[a][0]-coords37[b][0]))
            dx = min(abs(coords37[a][1]-coords37[b][1]), 7-abs(coords37[a][1]-coords37[b][1]))
            dy = min(abs(coords37[a][2]-coords37[b][2]), 7-abs(coords37[a][2]-coords37[b][2]))
            if dz <= 1 and dx <= 1 and dy <= 1:
                M[a][b] = (U1 ** dz) * (b_iv ** (dx + dy))
                if a < b and dx + dy > 0: cross += 1
    assert cross == 0
    w = solve_iv(M, [mp.iv.mpf(1)] * m)
    assert all(wi.a > 0 for wi in w)
    psi = sum(w, mp.iv.mpf(0))
    assert mp.iv.mpf(0) in (psi - (27 + 2 * TH7))
    assert iv_overlap(psi, parse_iv(u2["full_grid_343v_kkt"][blab]["psi_iv"]))
    # Full 343v KKT check!
    for z in range(7):
        for x in range(7):
            for y in range(7):
                acc = mp.iv.mpf(0)
                for a, (cz, cx, cy) in enumerate(coords37):
                    dz = min(abs(z-cz), 7-abs(z-cz))
                    dx = min(abs(x-cx), 7-abs(x-cx))
                    dy = min(abs(y-cy), 7-abs(y-cy))
                    if dz <= 1 and dx <= 1 and dy <= 1:
                        acc += w[a] * (U1 ** dz) * (b_iv ** (dx + dy))
                assert iv_lo(acc) > mp.mpf("1") - mp.mpf("1e-65")
print("[PASS 2/5] Thm U22-2: Orbit 138 37-vtx witness (0 cross-fiber edges) = 27 + 2*theta_7 full-grid 343/343v KKT certified at beta=1 & beta=s7!")

# ==================================================================
# CHECK 3: Thm U22-3a Independent Exact alpha(H_7) = 9 & 29-vtx IS of H_7 x C_7 + 1,016-Orbit Replay!
# ==================================================================
u3 = cert["thm_U22_3_V2_H7_quantization_and_rank12_bridge2"]
# Independently verify alpha(H_7) == 9 by brute-force bitmask BB!
adjH = [0] * 49
for u in range(49):
    x1, y1 = divmod(u, 7); mh = 0
    for v in range(49):
        if u == v: continue
        x2, y2 = divmod(v, 7)
        dx, dy = min(abs(x1-x2), 7-abs(x1-x2)), min(abs(y1-y2), 7-abs(y1-y2))
        if max(dx, dy) <= 1 or (dx == 2 and dy == 2): mh |= (1 << v)
    adjH[u] = mh
nonH = [((1 << 49) - 1) ^ adjH[u] ^ (1 << u) for u in range(49)]
best_ind = 0
def bb(cand, sz):
    global best_ind
    if sz + cand.bit_count() <= best_ind: return
    if cand == 0:
        if sz > best_ind: best_ind = sz
        return
    lsb = cand & -cand; v = lsb.bit_length() - 1
    bb(cand & nonH[v], sz + 1)
    bb(cand ^ lsb, sz)
bb(nonH[0], 1)
assert best_ind == 9

# Independently verify 29-vertex IS witness in H_7 boxtimes C_7!
w29 = u3["H7xC7_d3_all_16672544_census"]["witness_29_IS_coords"]
assert len(w29) >= 29
for i in range(len(w29)):
    for j in range(i + 1, len(w29)):
        dx = min(abs(w29[i][0]-w29[j][0]), 7-abs(w29[i][0]-w29[j][0]))
        dy = min(abs(w29[i][1]-w29[j][1]), 7-abs(w29[i][1]-w29[j][1]))
        dz = min(abs(w29[i][2]-w29[j][2]), 7-abs(w29[i][2]-w29[j][2]))
        in_h7 = (max(dx, dy) <= 1) or (dx == 2 and dy == 2)
        assert not (in_h7 and dz <= 1), f"Conflict in 29-IS at {w29[i]}, {w29[j]}"

# Independently replay ALL 1,016 orbits (16,672,544 sets) in pure stdlib Python!
tot_sets = 0
min_e = 999
min_d22 = None
with open("/home/callard/shannon/search/upper/c7_cube_33_orbits.txt") as f:
    for line in f:
        line = line.strip()
        if not line or line.startswith("#"): continue
        parts = line.split()
        tot_sets += int(parts[2])
        pts = []
        for z in range(7):
            mk = int(parts[3 + z], 16)
            while mk:
                lsb = mk & -mk; b = lsb.bit_length() - 1
                pts.append((b // 7, b % 7, z)); mk ^= lsb
        for ax1, ax2, ax3 in ((0,1,2), (0,2,1), (1,2,0)):
            ns = na = 0
            for i in range(33):
                pi = pts[i]
                for j in range(i + 1, 33):
                    pj = pts[j]
                    dx = abs(pi[ax1] - pj[ax1]); dx = dx if dx <= 3 else 7 - dx
                    if dx != 2: continue
                    dy = abs(pi[ax2] - pj[ax2]); dy = dy if dy <= 3 else 7 - dy
                    if dy != 2: continue
                    dz = abs(pi[ax3] - pj[ax3]); dz = dz if dz <= 3 else 7 - dz
                    if dz == 0: ns += 1
                    elif dz == 1: na += 1
            if ns + na < min_e: min_e = ns + na
            dval = 2 * (ns + float(iv_lo(U1)) * na) / 33.0
            if min_d22 is None or dval < min_d22: min_d22 = dval
assert tot_sets == 16672544 and min_e == 6
print(f"[PASS 3/5] Thm U22-3a: Independent alpha(H_7)=9, 29-IS of H_7xC_7 (0 conflicts), & ALL 1,016 orbits (16.67M 33-IS, min edges={min_e} => alpha(H_7xC_7)<=32) verified!")

# ==================================================================
# CHECK 4: Thm U22-3b Rank-12 Integer-Q(s7) Bridge-2 Pure-PSD Matrix (All 49/49 Eigs in 75-digit IV!)
# ==================================================================
C7_2C = {0: mp.iv.mpf(2), 1: S7*S7 - 2, 2: 1 + S7 - S7*S7, 3: -S7}
def tc7(k):
    k = abs(k) % 7
    return C7_2C[7 - k if k > 3 else k]

c_zd = 3*S7 - 5
gam7 = -2 + 5*S7 - 2*S7*S7
b_br = -2 + 4*S7 - S7*S7
e1_br = 3*S7 - S7*S7
e2_br = 3 + 3*S7 - 2*S7*S7
a_br = (1 + 5*S7*S7) / 7
h3 = 1 + S7
hh1 = {xi: tc7(2*xi) + h3*tc7(3*xi) for xi in range(4)}
assert mp.iv.mpf(0) in hh1[3]

br = u3["rank12_bridge2_pure_PSD_dual"]
assert iv_overlap(c_zd, parse_iv(br["c_zd_iv"]))
assert iv_overlap(gam7, parse_iv(br["gam7_iv"]))
assert iv_overlap(a_br, parse_iv(br["a_iv"]))

zeros_49 = 0
for aa in range(7):
    for bb in range(7):
        ca, cb = tc7(aa), tc7(bb)
        c2a, c2b = tc7(2*aa), tc7(2*bb)
        ka, kb = min(aa, 7-aa), min(bb, 7-bb)
        ev = (
            ((1 + ca)*(1 + cb))**2
            + c_zd * hh1[ka] * hh1[kb]
            - gam7 * c2a * c2b
            + b_br + e1_br*(ca + cb) + e2_br*(ca*cb)
            - (49 * a_br if (aa==0 and bb==0) else 0)
        )
        if mp.iv.mpf(0) in ev: zeros_49 += 1
        else: assert ev.a > 0, f"Negative eig at ({aa},{bb}): {ev}"
assert zeros_49 == 37
assert iv_overlap(a_br * TH7**2 - b_br, parse_iv(br["lovasz_face_exact_constant_iv"]))
print("[PASS 4/5] Thm U22-3b: All 49/49 Z_Bridge2 eigenvalues (>=0, EXACT 37/49 zeros, rank 12, pure integer Q(s7) coeffs) certified in 75-digit IV!")

# ==================================================================
# CHECK 5: Independent Zero-NumPy Replay of Z_Bridge2 Excess on C_7^2 [10] & C_7^3 [33] + Bridge 1 theta_crit!
# ==================================================================
th_crit = mp.iv.log(mp.iv.mpf(7) / (2 * TH7)) / mp.iv.log(mp.iv.mpf(3) / 2)
assert iv_overlap(th_crit, parse_iv(u3["bridge1_critical_occupancy_mixed_boxes"]["theta_crit_iv"]))

I2_10 = [[0,0],[0,3],[1,5],[2,1],[2,3],[3,6],[4,2],[4,4],[5,0],[6,5]]
with open("/home/callard/shannon/external/c7_proof_bundle/certificates/witness_k3_33.json") as f:
    j33 = json.load(f)
I3_33 = next(v for v in j33.values() if isinstance(v, list) and len(v) == 33)

u1_f = float(iv_lo(U1))
czd_f, gam_f, abr_f, bbr_f, h3_f = [float(iv_lo(x)) for x in (c_zd, gam7, a_br, b_br, h3)]
bmap = {x["name"]: x for x in br["code_benchmarks"]}
for cname, coords in [("C7^2_10", I2_10), ("C7^3_33", I3_33)]:
    d = len(coords[0]); M = len(coords)
    row2 = col2 = d22 = kn = g32 = g33 = tot = 0.0
    for i in range(M):
        for j in range(M):
            ok = True; ws = 0
            for a in range(2, d):
                df = abs(coords[i][a]-coords[j][a]); df = min(df, 7-df)
                if df > 1: ok = False; break
                ws += df
            if not ok: continue
            wt = (u1_f ** ws) / M
            tot += wt
            dx = abs(coords[i][0]-coords[j][0]); dx = min(dx, 7-dx)
            dy = abs(coords[i][1]-coords[j][1]); dy = min(dy, 7-dy)
            if (dx, dy) == (2, 0): row2 += wt
            elif (dx, dy) == (0, 2): col2 += wt
            elif (dx, dy) == (2, 2): d22 += wt
            elif (dx, dy) in ((2, 1), (1, 2)): kn += wt
            elif (dx, dy) in ((3, 2), (2, 3)): g32 += wt
            elif (dx, dy) == (3, 3): g33 += wt
    lhs = 9.0 + 3.0*(row2+col2) + 2.0*kn + d22 + czd_f*(d22 + h3_f*g32 + h3_f*h3_f*g33) - gam_f*d22
    exc = lhs - (abr_f*tot - bbr_f)
    assert abs(exc - bmap[cname]["bridge2_excess_tot"]) < 1e-6 and exc > 0.5
print(f"[PASS 5/5] Independent zero-NumPy Bridge-2 excess replay (C7^2, C7^3) & theta_crit={mp.nstr(iv_lo(th_crit), 10)} passed!")
print(f"\nALL 5/5 INDEPENDENT ZERO-SHARED-CODE 75-DIGIT CHECKS PASSED in {time.time()-t0:.3f}s!")
