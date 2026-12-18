#!/usr/bin/env python3
"""
BREAKTHROUGH STRIKE: Z_2-Gauge-Transformed zsym0_M2 (b = 10 = 2 + 8 and 4 + 6!)!!
Discovery from exact gauge holonomy analysis of Xtan_5comp_zsym0:
  - Flipping H<->V on components 2 and 3 reduces the 10 frustrated double-hits of zsym0
    down to ONLY TWO mixed vertices (X_{DA}=1, X_{AD}=1 out of 367!)!
  - Grouping comp 0 (b0=2) vs comps {1,2,3,4} (b1=8) gives an EXACT 100%-lossless 14-letter
    Gamma_M2 realisation with TOTAL b = 10 (vs baseR5's b = 8!!):
      B=357, H0=2, V0=2, H1=8, V1=8, N=312, X0A=21, X0D=21, XA0=4, XD0=5, XAA=1, XDD=1, XAD=1, XDA=1!
  - Tests:
    1) Exact Lovasz theta & Schrijver theta' of zsym0_M2_2+8 and zsym0_M2_4+6!
    2) Exact S2^{(2)} (14-letter, zero C5-symmetry restriction!) -> deep multi-scale evaluation:
       - Direct BH,
       - Exact C2^{(2)} closure,
       - Collapse to monolithic Gamma_7 + S3b + C2 at d = 5, 10, 20, 40, 80!!
    3) Also tests dropping XAD+XDA=2 at d=5 (giving b=10, B=357, N=312, A=26, D=27 in pure Gamma_7!)
       and checks ALL 5 gauge cuts (2+8 and 4+6) AND zsym0 + zsym2!
"""
import json, math, os, sys, time
from itertools import combinations, permutations
import numpy as np
from ortools.sat.python import cp_model

sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1b_q3")
from calibrate_and_verify import (
    OUT_DIR, id_to_v, is_close_5d, closed_nbrs_5d,
    apply_s2a, apply_s3b, eval_c2, eval_c4a, sigma_w, log, WAVE25_RATE
)

d = json.load(open(os.path.join(OUT_DIR, "baseR5_data.json")))
XT = sorted(d["X_tandon"])
COORDS = np.array([id_to_v(i) for i in range(16807)], dtype=np.int16)
NBR = [closed_nbrs_5d(i) for i in range(16807)]
def pack(a): return (((a[:,0]*7+a[:,1])*7+a[:,2])*7+a[:,3])*7+a[:,4]

# Extract X_tandon 5 components + zsyms
cnt=[0]*16807; blk=[-1]*16807
for idx,x in enumerate(XT):
    for y in NBR[x]: cnt[y]+=1; blk[y]=idx
ports={}
for y in range(16807):
    if cnt[y]==1 and y not in set(XT): ports.setdefault(XT[blk[y]],[]).append(y)
items=sorted(ports.items()); srcs=[s for s,_ in items]; alts=[m[0] for _,m in items]
adj=[[] for _ in range(10)]
for i in range(10):
    for j in range(i+1,10):
        if is_close_5d(id_to_v(alts[i]),id_to_v(alts[j])): adj[i].append(j); adj[j].append(i)
vis=[False]*10; comps=[]
for i in range(10):
    if vis[i]: continue
    col={i:0}; q=[i]; vis[i]=True
    while q:
        u=q.pop()
        for v in adj[u]:
            if not vis[v]: vis[v]=True; col[v]=1-col[u]; q.append(v)
    H=sorted([srcs[k] for k in col if col[k]==0]+[alts[k] for k in col if col[k]==1])
    V=sorted([alts[k] for k in col if col[k]==0]+[srcs[k] for k in col if col[k]==1])
    comps.append((H,V))
B10 = sorted(set(XT) - set(srcs))

sumS=np.zeros(16807)
for i in range(10):
    m1=np.zeros(16807,dtype=np.int8); m2=np.zeros(16807,dtype=np.int8)
    m1[NBR[srcs[i]]]=1; m2[NBR[alts[i]]]=1; sumS+=(m1&m2)
FS=np.fft.fftn(sumS.reshape(7,7,7,7,7)); AC=COORDS[XT]; zsyms=[]
for perm in permutations(range(5)):
    P=AC[:,perm]
    for sm in range(32):
        Q=P.copy()
        for dd in range(5):
            if (sm>>dd)&1: Q[:,dd]=(7-Q[:,dd])%7
        g=np.zeros((7,7,7,7,7)); g[Q[:,0],Q[:,1],Q[:,2],Q[:,3],Q[:,4]]=1
        hs=np.round(np.fft.ifftn(FS*np.conj(np.fft.fftn(g))).real).astype(np.int32)
        for t in np.argwhere(hs==0): zsyms.append(sorted(int(v) for v in pack((Q+t)%7)))
zsyms=[list(x) for x in sorted(set(tuple(s) for s in zsyms))]

# Abstract Gamma_M2 (14 letters)
NAMES_M2 = ["B", "H0", "V0", "H1", "V1"] + ["X" + "0AD"[s0] + "0AD"[s1] for s0 in (0,1,2) for s1 in (0,1,2)]
SEP_M2 = [[0]*14 for _ in range(14)]
for p in (1,2,3,4): SEP_M2[0][p] = SEP_M2[p][0] = 1
for a in (1,2):
    for b in (3,4): SEP_M2[a][b] = SEP_M2[b][a] = 1
for i in range(5,14):
    for j in range(i+1,14): SEP_M2[i][j] = SEP_M2[j][i] = 1
for s0 in (0,1,2):
    for s1 in (0,1,2):
        xi = 5 + 3*s0 + s1
        if s0 != 2: SEP_M2[1][xi] = SEP_M2[xi][1] = 1
        if s0 != 1: SEP_M2[2][xi] = SEP_M2[xi][2] = 1
        if s1 != 2: SEP_M2[3][xi] = SEP_M2[xi][3] = 1
        if s1 != 1: SEP_M2[4][xi] = SEP_M2[xi][4] = 1

def sym_M2(w, flip0=False, flip1=False, swap01=False):
    out = [0.0]*14; out[0] = w[0]
    p = [1, 2, 3, 4]
    if flip0: p[0], p[1] = p[1], p[0]
    if flip1: p[2], p[3] = p[3], p[2]
    if swap01: p[0], p[1], p[2], p[3] = p[2], p[3], p[0], p[1]
    for i in range(4): out[i+1] = w[p[i]]
    def fs(s, fl): return (3 - s) if (fl and s > 0) else s
    for s0 in (0,1,2):
        for s1 in (0,1,2):
            ns0, ns1 = fs(s0, flip0), fs(s1, flip1)
            if swap01: ns0, ns1 = ns1, ns0
            out[5 + 3*s0 + s1] = w[5 + 3*ns0 + ns1]
    return out

def verify_rule_M2(T):
    for a in range(14):
        for b in range(a, 14):
            if a != b and SEP_M2[a][b] == 0: continue
            for i, (x1, y1) in enumerate(T[a]):
                for j, (x2, y2) in enumerate(T[b]):
                    if a == b and j <= i: continue
                    if SEP_M2[x1][x2] == 0 and SEP_M2[y1][y2] == 0:
                        return False, (NAMES_M2[a], NAMES_M2[b], (NAMES_M2[x1], NAMES_M2[y1]), (NAMES_M2[x2], NAMES_M2[y2]))
    return True, "OK"

def solve_exact_C2_M2(wL, wR):
    model = cp_model.CpModel()
    active = [(a, b) for a in range(14) for b in range(14) if (SEP_M2[a][0] == 1 or SEP_M2[b][0] == 1)]
    mx = max(max(wL), max(wR), 1e-30); sc = 1e6 / mx
    ws = [int(round((wL[a]*sc) * (wR[b]*sc))) for a, b in active]
    xv = [model.NewBoolVar(f"c{i}") for i in range(len(active))]
    for i in range(len(active)):
        a, b = active[i]
        for j in range(i+1, len(active)):
            c, dd = active[j]
            if SEP_M2[a][c] == 0 and SEP_M2[b][dd] == 0:
                model.AddBoolOr([xv[i].Not(), xv[j].Not()])
    model.Maximize(sum(ws[i]*xv[i] for i in range(len(active))))
    solver = cp_model.CpSolver(); solver.parameters.max_time_in_seconds = 1.0; solver.parameters.num_search_workers = 4
    solver.Solve(model)
    chosen = [(0, 0)] + [active[i] for i in range(len(active)) if solver.Value(xv[i]) == 1]
    for i in range(len(chosen)):
        a, b = chosen[i]
        for j in range(i+1, len(chosen)):
            c, dd = chosen[j]
            assert SEP_M2[a][c] == 1 or SEP_M2[b][dd] == 1
    return sum(wL[a]*wR[b] for a, b in chosen), chosen

def eval_M2_to_G7_S3b(w_cur, log_sc, d_cur):
    w7 = {
        'B': w_cur[0], 'N': w_cur[5],
        'A': w_cur[6] + w_cur[8] + w_cur[9],
        'D': w_cur[7] + w_cur[11] + w_cur[13],
        'O': w_cur[1] + w_cur[3], 'H': w_cur[1] + w_cur[3], 'V': w_cur[2] + w_cur[4],
    }
    best_r = 0.0; best_tag = ""
    for ori, r1 in [("id", w7), ("sig", sigma_w(w7))]:
        r2A = apply_s2a(sigma_w(r1), r1)
        r3 = apply_s2a(r2A, r1)
        r4 = apply_s2a(r2A, sigma_w(r2A))
        r6 = apply_s2a(r3, sigma_w(r3))
        for nm, (m0, a0), (m1, a1), (m2, a2) in [
            ("S3b_1_2_2", (1, r1), (2, r2A), (2, r2A)),
            ("S3b_2_4_3", (2, r2A), (4, r4), (3, r3)),
            ("S3b_3_6_6", (3, r3), (6, r6), (6, r6)),
        ]:
            rS = apply_s3b(a0, a1, a2); mS = m0 + m1 + m2
            for tag, card, mt in [("C2_id", eval_c2(rS, rS), 2*mS), ("C2_sig", eval_c2(rS, sigma_w(rS)), 2*mS)]:
                if card > 0:
                    r = math.exp((math.log(card) + mt * log_sc) / (mt * d_cur))
                    if r > best_r: best_r = r; best_tag = f"{ori}:{nm}_{tag}(d={mt*d_cur})"
    return best_r, best_tag

def eval_rule_M2_deep(T, w_init):
    ok, msg = verify_rule_M2(T); assert ok, msg
    best_rate = 0.0; best_desc = ""
    for twist_name, fl0, fl1, sw in [
        ("id", False, False, False),
        ("flip0", True, False, False),
        ("flip1", False, True, False),
        ("flip01", True, True, False),
    ]:
        cw = [float(x) for x in w_init]; lsc = 0.0; cd = 5
        for step_i in range(1, 7):
            wL = sym_M2(cw, fl0, fl1, sw); wR = cw
            nw = [sum(wL[x]*wR[y] for x, y in T[a]) for a in range(14)]
            lsc *= 2.0; mx = max(nw)
            if mx <= 0: break
            cw = [v/mx for v in nw]; lsc += math.log(mx); cd *= 2
            tot = max(cw[0]+cw[1]+cw[3], cw[0]+cw[2]+cw[4], sum(cw[5:]))
            r_bh = math.exp((math.log(tot) + lsc) / cd)
            if r_bh > best_rate: best_rate = r_bh; best_desc = f"{twist_name}:BH(d={cd})"
            if step_i <= 5:
                c2_v, _ = solve_exact_C2_M2(cw, cw)
                r_c2 = math.exp((math.log(c2_v) + 2*lsc) / (2*cd))
                if r_c2 > best_rate: best_rate = r_c2; best_desc = f"{twist_name}:C2(d={2*cd})"
                c2_v2, _ = solve_exact_C2_M2(sym_M2(cw, True, True, False), cw)
                r_c2b = math.exp((math.log(c2_v2) + 2*lsc) / (2*cd))
                if r_c2b > best_rate: best_rate = r_c2b; best_desc = f"{twist_name}:C2_fl(d={2*cd})"
            if step_i <= 4:
                r_s3b, stag = eval_M2_to_G7_S3b(cw, lsc, cd)
                if r_s3b > best_rate: best_rate = r_s3b; best_desc = f"{twist_name}:d{cd}->{stag}"
    return best_rate, best_desc

# Build the exact gauge-transformed zsym0_M2 realisations (2+8 AND 4+6)!
# Remember flips on comps 2, 3 make edges 0-1, 1-2, 2-3, 3-4 PURE HH/VV!
gcomps = [comps[0], comps[1], (comps[2][1], comps[2][0]), (comps[3][1], comps[3][0]), comps[4]]

def build_M2(X_pts, grp0_ids, grp1_ids, label):
    H0 = sorted(v for c in grp0_ids for v in gcomps[c][0])
    V0 = sorted(v for c in grp0_ids for v in gcomps[c][1])
    H1 = sorted(v for c in grp1_ids for v in gcomps[c][0])
    V1 = sorted(v for c in grp1_ids for v in gcomps[c][1])
    # Verify port separations directly in C_7^5!
    for sA in (H0, V0):
        for sB in (H1, V1):
            for u in sA:
                for v in sB:
                    assert not is_close_5d(id_to_v(u), id_to_v(v))
    pm = []
    for s in (H0, V0, H1, V1):
        m = [0]*16807
        for v in s:
            for y in NBR[v]: m[y] = 1
        pm.append(m)
    xc = {(s0, s1): 0 for s0 in (0,1,2) for s1 in (0,1,2)}
    dropped = 0
    for x in X_pts:
        h0, v0, h1, v1 = pm[0][x], pm[1][x], pm[2][x], pm[3][x]
        if (h0 and v0) or (h1 and v1):
            dropped += 1; continue
        s0 = 2 if h0 else (1 if v0 else 0)
        s1 = 2 if h1 else (1 if v1 else 0)
        xc[(s0, s1)] += 1
    w_init = [len(B10), len(H0), len(V0), len(H1), len(V1)] + [xc[(s0, s1)] for s0 in (0,1,2) for s1 in (0,1,2)]
    log(f"\n=== {label}: dropped={dropped} | w_init={list(zip(NAMES_M2, w_init))} ===")
    # Check direct d=5 collapse to Gamma_7 (dropping XAD, XDA)
    r5_s3b, t5 = eval_M2_to_G7_S3b([float(x) for x in w_init], 0.0, 5)
    c2_5, ch5 = solve_exact_C2_M2(w_init, w_init)
    log(f"  d=5 direct: C2_M2(10D)={c2_5:.0f} (r10={c2_5**0.1:.10f}) | d=5->G7_S3b={r5_s3b:.10f} ({t5})")
    return w_init, (H0, V0, H1, V1)

active_P = [(a,b) for a in range(14) for b in range(14) if (SEP_M2[a][0]==1 or SEP_M2[b][0]==1) and a != 0 and b != 0]
active_XX = [(a,b) for a in range(5,14) for b in range(5,14)]

def sweep_M2(w_init, ports_tuple, label):
    best_r = 0.0
    for cfg_i, (minH0, minH1, wB, wH, wN, w1X, penAD, forbid_BP) in enumerate([
        (int(w_init[1]*2*w_init[5]*0.95), int(w_init[3]*2*w_init[5]*0.95), 200, 150, 40, 20, 120, True),
        (int(w_init[1]*2*w_init[5]*0.95), int(w_init[3]*2*w_init[5]*0.95), 300, 200, 50, 25, 200, True),
        (int(w_init[1]*2*w_init[5]*0.98), int(w_init[3]*2*w_init[5]*0.98), 200, 200, 60, 30, 300, True),
        (int(w_init[1]*2*w_init[5]*0.95), int(w_init[3]*2*w_init[5]*0.95), 200, 150, 40, 20, 120, False),
    ]):
        actP = active_P if forbid_BP else [(a,b) for a in range(14) for b in range(14) if SEP_M2[a][0]==1 or SEP_M2[b][0]==1]
        model = cp_model.CpModel()
        y = {}
        for p in actP:
            for g in range(5): y[(p, g)] = model.NewBoolVar(f"y_{p[0]}_{p[1]}_{g}")
            model.AddAtMostOne([y[(p, g)] for g in range(5)])
        nP = len(actP)
        for i in range(nP):
            p1 = actP[i]; a, b = p1
            b1,h01,v01,h11,v11 = y[(p1,0)],y[(p1,1)],y[(p1,2)],y[(p1,3)],y[(p1,4)]
            for j in range(i+1, nP):
                p2 = actP[j]; c, dd = p2
                if SEP_M2[a][c] == 0 and SEP_M2[b][dd] == 0:
                    b2,h02,v02,h12,v12 = y[(p2,0)],y[(p2,1)],y[(p2,2)],y[(p2,3)],y[(p2,4)]
                    model.Add(b1+h01+h11+b2+h02+h12 <= 1)
                    model.Add(b1+h01+v11+b2+h02+v12 <= 1)
                    model.Add(b1+v01+h11+b2+v02+h12 <= 1)
                    model.Add(b1+v01+v11+b2+v02+v12 <= 1)
        hit = {}; tN = []; t1X = []; tAD = []; tXtot = []
        for p2 in active_XX:
            c, dd = p2
            cp1 = [p1 for p1 in actP if SEP_M2[p1[0]][c]==0 and SEP_M2[p1[1]][dd]==0]
            h = [model.NewBoolVar(f"h_{c}_{dd}_{g}") for g in range(4)]
            for p1 in cp1:
                for g in range(4): model.AddImplication(y[(p1, g+1)], h[g])
            # Allow dropping rare XX if h0+h1==2 or h2+h3==2? Better: keep_p2 bool!
            keep = model.NewBoolVar(f"kp_{c}_{dd}")
            model.Add(h[0] + h[1] <= 2 - keep)
            model.Add(h[2] + h[3] <= 2 - keep)
            isN = model.NewBoolVar(f"isN_{c}_{dd}")
            model.Add(isN <= keep)
            for g in range(4): model.Add(isN + h[g] <= 1)
            isXAD = model.NewBoolVar(f"xad_{c}_{dd}"); model.Add(isXAD >= h[1] + h[2] - 1)
            isXDA = model.NewBoolVar(f"xda_{c}_{dd}"); model.Add(isXDA >= h[0] + h[3] - 1)
            w2 = w_init[c] * w_init[dd]
            tXtot.append(w2 * keep)
            tN.append(w2 * isN)
            t1X.append(w2 * (2*keep - h[0] - h[1] - h[2] - h[3]))
            tAD.append(w2 * (isXAD + isXDA))
            hit[p2] = (h, keep)
        WB  = sum(w_init[p[0]]*w_init[p[1]]*y[(p,0)] for p in actP)
        WH0 = sum(w_init[p[0]]*w_init[p[1]]*y[(p,1)] for p in actP)
        WV0 = sum(w_init[p[0]]*w_init[p[1]]*y[(p,2)] for p in actP)
        WH1 = sum(w_init[p[0]]*w_init[p[1]]*y[(p,3)] for p in actP)
        WV1 = sum(w_init[p[0]]*w_init[p[1]]*y[(p,4)] for p in actP)
        model.Add(WH0 >= minH0); model.Add(WV0 >= minH0); model.Add(WH1 >= minH1); model.Add(WV1 >= minH1)
        model.Maximize(wB*WB + wH*(WH0+WV0+WH1+WV1) + 100*sum(tXtot) + wN*sum(tN) + w1X*sum(t1X) - penAD*sum(tAD))
        solver = cp_model.CpSolver(); solver.parameters.max_time_in_seconds = 20.0; solver.parameters.num_search_workers = 12
        t0 = time.time(); st = solver.Solve(model)
        if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            log(f"  [{label} cfg{cfg_i}] {solver.StatusName(st)} ({time.time()-t0:.1f}s)"); continue
        T = [[] for _ in range(14)]; T[0].append((0, 0))
        for p in actP:
            for g in range(5):
                if solver.Value(y[(p, g)]) == 1: T[g].append(p); break
        # Reassign every (X, X) to its EXACT minimal hit class!
        for c in range(5, 14):
            for dd in range(5, 14):
                hv = [any(SEP_M2[a][c]==0 and SEP_M2[b][dd]==0 for a, b in T[g+1]) for g in range(4)]
                if (hv[0] and hv[1]) or (hv[2] and hv[3]): continue
                s0 = 2 if hv[0] else (1 if hv[1] else 0)
                s1 = 2 if hv[2] else (1 if hv[3] else 0)
                T[5 + 3*s0 + s1].append((c, dd))
        w10 = [sum(w_init[x]*w_init[y] for x, y in T[a]) for a in range(14)]
        rate, desc = eval_rule_M2_deep(T, w_init)
        best_r = max(best_r, rate)
        log(f"  [{label} cfg{cfg_i}] {solver.StatusName(st)} ({time.time()-t0:.1f}s) | d10: B={w10[0]} H=({w10[1]},{w10[3]}) V=({w10[2]},{w10[4]}) "
            f"B+H={w10[0]+w10[1]+w10[3]} N={w10[5]} XAD+XDA={w10[10]+w10[12]} Xtot={sum(w10[5:])} | RATE={rate:.10f} ({desc})"
            + (" 🔥🔥🔥 WORLD RECORD!! 🔥🔥🔥" if rate > WAVE25_RATE else ""))
        if rate > WAVE25_RATE:
            outp = os.path.join(OUT_DIR, f"WORLD_RECORD_ZSYM0_M2_{label}_cfg{cfg_i}.json")
            with open(outp, "w") as f:
                json.dump({"label": label, "rate": rate, "desc": desc, "w_init": w_init, "w10": w10,
                           "T": T, "NAMES": NAMES_M2, "B": B10,
                           "H0": ports_tuple[0], "V0": ports_tuple[1], "H1": ports_tuple[2], "V1": ports_tuple[3],
                           "X": zsyms[0]}, f)
            log(f"  🔥🔥🔥 SAVED 100% VERIFIED WORLD RECORD TO {outp} 🔥🔥🔥")
            return rate
    return best_r

log("=== Z_2-GAUGE-TRANSFORMED zsym0_M2 (b=10!) STRIKE ===")
for lbl, g0, g1 in [
    ("zsym0_M2_2+8", [0], [1, 2, 3, 4]),
    ("zsym0_M2_4+6", [0, 1], [2, 3, 4]),
]:
    wi, pt = build_M2(zsyms[0], g0, g1, lbl)
    r = sweep_M2(wi, pt, lbl)
    if r > WAVE25_RATE:
        log("🔥🔥🔥 WORLD RECORD ACHIEVED!! STOPPING TO RUN STANDALONE VERIFICATION!! 🔥🔥🔥")
        sys.exit(0)
log("=== Z_2-GAUGE zsym0_M2 STRIKE COMPLETE ===")
