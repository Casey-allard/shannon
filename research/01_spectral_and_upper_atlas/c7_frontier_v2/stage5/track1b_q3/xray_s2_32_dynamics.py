#!/usr/bin/env python3
"""
X-RAY OF S2a_noBP_hiB ON Xtan_5comp_zsym2 & Xtan_5comp_zsym0:
1. Prints the EXACT rule T[B], T[H0], T[V0], T[N], T[X_single], T[X_triple] found by S2a_noBP_hiB!
2. Traces exact weight vector evolution across d = 5, 10, 20, 40, 80, 160, 320 — showing EXACTLY
   why rate peaked at d=20 (e.g. did X_single leak into X_triple, or did B_extra vanish at d=20?)!
3. Tests explicit S2a-faithful objective (maximizing X_single weight too, AND trying direct analytic
   generalization of T2A + T3B to Gamma_32!).
"""
import json, math, os, sys, time
from itertools import permutations
import numpy as np
from ortools.sat.python import cp_model

sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1b_q3")
from calibrate_and_verify import OUT_DIR, id_to_v, is_close_5d, closed_nbrs_5d, log, WAVE25_RATE

d = json.load(open(os.path.join(OUT_DIR, "baseR5_data.json")))
XT = sorted(d["X_tandon"])
COORDS = np.array([id_to_v(i) for i in range(16807)], dtype=np.int16)
NBR = [closed_nbrs_5d(i) for i in range(16807)]
def pack(a): return (((a[:,0]*7+a[:,1])*7+a[:,2])*7+a[:,3])*7+a[:,4]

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

def build_gadget(X_pts):
    port_sets = [s for pair in comps for s in pair]
    port_names = [f"{hv}{ci}" for ci in range(5) for hv in ("H", "V")]
    pm = []
    for s in port_sets:
        m = np.zeros(16807, dtype=np.int8)
        for v in s: m[NBR[v]] = 1
        pm.append(m)
    xc = {}
    for x in X_pts:
        m = 0
        for pi in range(10):
            if pm[pi][x]: m |= (1 << pi)
        xc.setdefault(m, []).append(x)
    letters = [("B", B10)] + list(zip(port_names, port_sets)) + [(f"X_{k}", xc[k]) for k in sorted(xc.keys())]
    L = len(letters); w = [len(s) for _, s in letters]
    ms = []
    for _, s in letters:
        m = np.zeros(16807, dtype=np.int8)
        for v in s: m[NBR[v]] = 1
        ms.append(m)
    sep = [[0]*L for _ in range(L)]
    for i in range(L):
        for j in range(i+1, L):
            if all(ms[i][v]==0 for v in letters[j][1]): sep[i][j]=sep[j][i]=1
    return letters, w, sep

def mask_str(m):
    pnames = [f"{hv}{c}" for c in range(5) for hv in ("H","V")]
    if m == 0: return "N"
    return "+".join(pnames[pi] for pi in range(10) if (m>>pi)&1)

for si in (2, 0):
    letters, w, sep = build_gadget(zsyms[si])
    L = len(w)
    print(f"\n=== ANATOMY OF Xtan_5comp_zsym{si} (L={L}) ===", flush=True)
    for idx in range(11, L):
        m = sum((1<<pi) for pi in range(10) if sep[1+pi][idx] == 0)
        pop = bin(m).count("1")
        print(f"  idx={idx:2d} w={w[idx]:3d} deg={pop} hits=[{mask_str(m)}]", flush=True)

def find_graph_automorphisms(sep, w):
    L = len(w); mask_to_idx = {}
    for idx in range(11, L):
        m = sum((1<<pi) for pi in range(10) if sep[1+pi][idx]==0)
        mask_to_idx[m] = idx
    auts = []
    for perm in permutations(range(5)):
        for fl in range(32):
            pmap = [0]*10
            for c in range(5):
                f = (fl >> c) & 1
                pmap[2*c] = 2*perm[c] + f; pmap[2*c+1] = 2*perm[c] + (1 - f)
            ok = True; full_map = [0]*L
            for pi in range(10): full_map[1+pi] = 1 + pmap[pi]
            for m, idx in mask_to_idx.items():
                nm = sum((1<<pmap[pi]) for pi in range(10) if (m>>pi)&1)
                if nm not in mask_to_idx or w[mask_to_idx[nm]] != w[idx]: ok = False; break
                full_map[idx] = mask_to_idx[nm]
            if ok: auts.append(full_map)
    return auts

def find_order5_subgroup(auts, L):
    for g in auts:
        cur = list(range(L)); cyc = []
        for _ in range(5): cyc.append(cur); cur = [g[cur[i]] for i in range(L)]
        if cur == list(range(L)) and len({(h[1]-1)//2 for h in cyc}) == 5: return cyc
    return None

def verify_T32(T, sep):
    L = len(sep)
    for a in range(L):
        for b in range(a, L):
            if a != b and sep[a][b] == 0: continue
            La, Lb = T[a], T[b]
            for i, (x1, y1) in enumerate(La):
                for j, (x2, y2) in enumerate(Lb):
                    if a == b and j <= i: continue
                    if sep[x1][x2] == 0 and sep[y1][y2] == 0: return False, (a, b, (x1, y1), (x2, y2))
    return True, "OK"

def xray_rule(si, w_single_bonus=0):
    letters, w, sep = build_gadget(zsyms[si])
    L = len(w)
    auts = find_graph_automorphisms(sep, w)
    G = find_order5_subgroup(auts, L)
    g_list = G
    ginv_list = []
    port_of = {}; ks_of_port = {}
    for k, g in enumerate(g_list):
        inv = [0]*L
        for i in range(L): inv[g[i]] = i
        ginv_list.append(inv)
        pH, pV = g[1], g[2]
        port_of[(k, 0)] = pH; port_of[(k, 1)] = pV
        ks_of_port[pH] = (k, 0); ks_of_port[pV] = (k, 1)
    valid_x_masks = set(); mask_to_xidx = {}
    for idx in range(11, L):
        m = sum((1<<pi) for pi in range(10) if sep[1+pi][idx]==0)
        valid_x_masks.add(m); mask_to_xidx[m] = idx

    active_P = [(a, b) for a in range(L) for b in range(L) if (sep[a][0]==1 or sep[b][0]==1) and a != 0 and b != 0]
    active_XX = [(a, b) for a in range(11, L) for b in range(11, L)]
    seen_p = set(); orbits_P = []; pair_to_orb = {}
    for p in active_P:
        if p in seen_p: continue
        orb = []
        for g in g_list:
            gp = (g[p[0]], g[p[1]])
            if gp not in seen_p: seen_p.add(gp); orb.append(gp)
        oid = len(orbits_P); orbits_P.append(orb)
        for gp in orb: pair_to_orb[gp] = oid
    seen_x = set(); orbits_XX = []
    for p in active_XX:
        if p in seen_x: continue
        orb = []
        for g in g_list:
            gp = (g[p[0]], g[p[1]])
            if gp not in seen_x: seen_x.add(gp); orb.append(gp)
        orbits_XX.append(orb)

    model = cp_model.CpModel()
    b_orb = [model.NewBoolVar(f"bo{i}") for i in range(len(orbits_P))]
    h0 = {p: model.NewBoolVar(f"h0_{p[0]}_{p[1]}") for p in active_P}
    v0 = {p: model.NewBoolVar(f"v0_{p[0]}_{p[1]}") for p in active_P}
    def p_in_port(p, q):
        k, side = ks_of_port[q]; gi = ginv_list[k]; pre = (gi[p[0]], gi[p[1]])
        return h0[pre] if side == 0 else v0[pre]
    for o1 in range(len(orbits_P)):
        orb1 = orbits_P[o1]
        if any(sep[orb1[i][0]][orb1[j][0]]==0 and sep[orb1[i][1]][orb1[j][1]]==0
               for i in range(len(orb1)) for j in range(i+1, len(orb1))):
            model.Add(b_orb[o1] == 0)
    for o1 in range(len(orbits_P)):
        for o2 in range(o1+1, len(orbits_P)):
            if any(sep[a][c]==0 and sep[b][dd]==0 for a,b in orbits_P[o1] for c,dd in orbits_P[o2]):
                model.AddBoolOr([b_orb[o1].Not(), b_orb[o2].Not()])
    other_ports = [q for q in range(1, 11) if ks_of_port[q][0] != 0]
    for p1 in active_P:
        a, b = p1; hit_orbs = set()
        for p2 in active_P:
            c, dd = p2
            if sep[a][c] == 0 and sep[b][dd] == 0:
                hit_orbs.add(pair_to_orb[p2])
                if p2 > p1:
                    model.AddBoolOr([h0[p1].Not(), h0[p2].Not()])
                    model.AddBoolOr([v0[p1].Not(), v0[p2].Not()])
                for q in other_ports:
                    vq = p_in_port(p2, q)
                    if vq is h0[p1]: model.Add(h0[p1] == 0)
                    else: model.AddBoolOr([h0[p1].Not(), vq.Not()])
                    if vq is v0[p1]: model.Add(v0[p1] == 0)
                    else: model.AddBoolOr([v0[p1].Not(), vq.Not()])
        for o in hit_orbs:
            model.AddBoolOr([h0[p1].Not(), b_orb[o].Not()])
            model.AddBoolOr([v0[p1].Not(), b_orb[o].Not()])
    xx_assign = {}; w_N_expr = []; w_Xtot_expr = []; w_X1_expr = []
    for ox, orb in enumerate(orbits_XX):
        rep = orb[0]; c, dd = rep; orb_sz = len(orb); w_rep = w[c]*w[dd]
        conf_p1 = [p1 for p1 in active_P if sep[p1[0]][c]==0 and sep[p1[1]][dd]==0]
        hit_q = [model.NewBoolVar(f"hx_{ox}_{pi}") for pi in range(10)]
        for p1 in conf_p1:
            for pi in range(10): model.AddImplication(p_in_port(p1, pi+1), hit_q[pi])
        stab = [g for g in g_list if (g[c], g[dd]) == (c, dd)]
        m_vars = []
        for m in sorted(valid_x_masks):
            xidx = mask_to_xidx[m]
            if any(g[xidx] != xidx for g in stab): continue
            mv = model.NewBoolVar(f"xm_{ox}_{m}")
            for pi in range(10):
                if ((m >> pi) & 1) == 0: model.AddImplication(mv, hit_q[pi].Not())
            xx_assign[(ox, m)] = mv; m_vars.append(mv)
            w_Xtot_expr.append((orb_sz * w_rep) * mv)
            if m == 0: w_N_expr.append((orb_sz * w_rep) * mv)
            elif bin(m).count("1") == 1: w_X1_expr.append((orb_sz * w_rep) * mv)
        if m_vars: model.AddAtMostOne(m_vars)
    W_B_extra = sum(sum(w[a]*w[b] for a, b in orbits_P[o]) * b_orb[o] for o in range(len(orbits_P)))
    W_H0 = sum(w[a]*w[b] * h0[p] for p in active_P for a, b in [p])
    W_V0 = sum(w[a]*w[b] * v0[p] for p in active_P for a, b in [p])
    model.Add(W_H0 >= 1200); model.Add(W_V0 >= 1200)
    model.Maximize(400 * W_B_extra + 500 * (W_H0 + W_V0) + 40 * sum(w_Xtot_expr) + 30 * sum(w_N_expr) + w_single_bonus * sum(w_X1_expr))
    solver = cp_model.CpSolver(); solver.parameters.max_time_in_seconds = 15.0; solver.parameters.num_search_workers = 12
    st = solver.Solve(model)
    T = [[] for _ in range(L)]; T[0].append((0, 0))
    for o in range(len(orbits_P)):
        if solver.Value(b_orb[o]) == 1: T[0].extend(orbits_P[o])
    for p in active_P:
        if solver.Value(h0[p]) == 1:
            for k, g in enumerate(g_list): T[port_of[(k, 0)]].append((g[p[0]], g[p[1]]))
        if solver.Value(v0[p]) == 1:
            for k, g in enumerate(g_list): T[port_of[(k, 1)]].append((g[p[0]], g[p[1]]))
    for ox, orb in enumerate(orbits_XX):
        rep = orb[0]
        for m in sorted(valid_x_masks):
            if (ox, m) in xx_assign and solver.Value(xx_assign[(ox, m)]) == 1:
                xidx = mask_to_xidx[m]; seen_pairs = set()
                for g in g_list:
                    gp = (g[rep[0]], g[rep[1]]); gx = g[xidx]
                    if (gx, gp) not in seen_pairs: seen_pairs.add((gx, gp)); T[gx].append(gp)
                break
    ok, msg = verify_T32(T, sep); assert ok, msg
    lnames = [letters[i][0] if i < 11 else mask_str(sum((1<<pi) for pi in range(10) if sep[1+pi][i]==0)) for i in range(L)]
    print(f"\n=== X-RAY RULE zsym{si} (w_single_bonus={w_single_bonus}, status={solver.StatusName(st)}) ===", flush=True)
    print(f"  T[B] ({len(T[0])} pairs): {[(lnames[a], lnames[b]) for a, b in T[0][:16]]} ...", flush=True)
    print(f"  T[H0] ({len(T[1])} pairs): {[(lnames[a], lnames[b]) for a, b in T[1]]}", flush=True)
    print(f"  T[V0] ({len(T[2])} pairs): {[(lnames[a], lnames[b]) for a, b in T[2]]}", flush=True)
    # Show X-class weights at d=5, 10, 20, 40, 80, 160!
    cw = [float(v) for v in w]; lsc = 0.0; cd = 5
    for step_i in range(1, 7):
        nw = [sum(cw[x]*cw[y] for x, y in T[a]) for a in range(L)]
        lsc *= 2.0; mx = max(nw); cw = [v/mx for v in nw]; lsc += math.log(mx); cd *= 2
        b_v = cw[0]; h_sum = sum(cw[1+2*c] for c in range(5)); n_v = cw[11]
        x1_sum = sum(cw[i] for i in range(12, L) if sum(1 for pi in range(10) if sep[1+pi][i]==0)==1)
        xhi_sum = sum(cw[i] for i in range(12, L) if sum(1 for pi in range(10) if sep[1+pi][i]==0)>1)
        xtot = n_v + x1_sum + xhi_sum
        r_bh = math.exp((math.log(max(b_v+h_sum, xtot)) + lsc)/cd)
        print(f"  d={cd:3d}: rate_BH={r_bh:.10f} | B={b_v:.4f} 5H={h_sum:.4f} | N={n_v:.4f} X1={x1_sum:.4f} Xhi={xhi_sum:.4f} (Xtot/B+5H={xtot/(b_v+h_sum):.5f})", flush=True)

xray_rule(2, w_single_bonus=0)
xray_rule(2, w_single_bonus=40)
xray_rule(0, w_single_bonus=0)
xray_rule(0, w_single_bonus=40)
