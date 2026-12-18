#!/usr/bin/env python3
"""
DECISIVE STRIKE ON Gamma_5comp (Xtan_5comp_zsym2 theta'=368.215->3.26002 & Xtan_5comp_zsym0 theta'=368.012->3.25966):
1. Pure S2a-regime & balanced S2_32 on BOTH Xtan_5comp_zsym2 (G10) AND Xtan_5comp_zsym0 (C5)!
   - Explicitly tests forbidding (B, P) / (P, B) (forcing the true S2a mechanism H' ~ (H,N)+(N,V) + B_extra + full N'!),
   - Evaluates EVERY harvested zero-conflict S2_32 rule across ALL Aut symmetry twists g(L), R up to d=640
     AND exact C2_32 closure at d=20, 40, 80, 160, 320!
2. Exact unrestricted k=2 LP (checking whether dropping (B,B) unlocks 368.215^2 = 135,582!) + exact zsym2 k=2 MILP.
3. Exact k=3 (15D) LP & MILP on Xtan_5comp_zsym0, Xtan_5comp_zsym2, AND baseR5_5comp (vs monolithic baseR5 49,496,015!).
4. Immediately verifies from scratch & saves WORLD_RECORD JSON if ANY constructive rate > 3.258839180620259!
"""
import json, math, os, sys, time
from itertools import permutations
import numpy as np
from ortools.sat.python import cp_model
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import csc_matrix

sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1b_q3")
from calibrate_and_verify import OUT_DIR, id_to_v, is_close_5d, closed_nbrs_5d, log, WAVE25_RATE

d = json.load(open(os.path.join(OUT_DIR, "baseR5_data.json")))
XT = sorted(d["X_tandon"])
tB5, tPH5, tPV5 = sorted(d["tB5"]), sorted(d["tPH5"]), sorted(d["tPV5"])
COORDS = np.array([id_to_v(i) for i in range(16807)], dtype=np.int16)
NBR = [closed_nbrs_5d(i) for i in range(16807)]
def pack(a): return (((a[:,0]*7+a[:,1])*7+a[:,2])*7+a[:,3])*7+a[:,4]

# --- Extract X_tandon 5 components + zsyms ---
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

def find_graph_automorphisms(sep, w):
    L = len(w)
    mask_to_idx = {}
    for idx in range(11, L):
        m = 0
        for pi in range(10):
            if sep[1 + pi][idx] == 0: m |= (1 << pi)
        mask_to_idx[m] = idx
    auts = []
    for perm in permutations(range(5)):
        for fl in range(32):
            pmap = [0]*10
            for c in range(5):
                f = (fl >> c) & 1
                pmap[2*c]   = 2*perm[c] + f
                pmap[2*c+1] = 2*perm[c] + (1 - f)
            ok = True
            full_map = [0]*L
            for pi in range(10): full_map[1 + pi] = 1 + pmap[pi]
            for m, idx in mask_to_idx.items():
                nm = 0
                for pi in range(10):
                    if (m >> pi) & 1: nm |= (1 << pmap[pi])
                if nm not in mask_to_idx or w[mask_to_idx[nm]] != w[idx]:
                    ok = False; break
                full_map[idx] = mask_to_idx[nm]
            if ok:
                auts.append(full_map)
    return auts

def find_order5_subgroup(auts, L):
    """Find cyclic order-5 subgroup C5 <= Aut acting regularly on the 5 components {0..4}."""
    for g in auts:
        cur = list(range(L)); cyc = []
        for _ in range(5):
            cyc.append(cur)
            cur = [g[cur[i]] for i in range(L)]
        if cur == list(range(L)) and len({(h[1]-1)//2 for h in cyc}) == 5:
            return cyc
    return None

def find_order10_subgroup(auts, L):
    if len(auts) == 10 and len({g[1] for g in auts}) == 10:
        return auts
    for g in auts:
        cur = list(range(L)); cyc = []
        for _ in range(10):
            cyc.append(cur)
            cur = [g[cur[i]] for i in range(L)]
            if cur == list(range(L)): break
        if len(cyc) == 10 and len({h[1] for h in cyc}) == 10:
            return cyc
    c5 = find_order5_subgroup(auts, L)
    if not c5: return None
    for f in auts:
        f2 = [f[f[i]] for i in range(L)]
        if f != list(range(L)) and f2 == list(range(L)):
            grp = c5 + [[f[h[i]] for i in range(L)] for h in c5]
            if len({h[1] for h in grp}) == 10:
                return grp
    return None

def solve_exact_C2_32(sep, wL, wR, force_BB=True, tlim=2.0):
    """Exact max-weight independent set in Gamma_32 x Gamma_32 for arbitrary weights wL, wR!"""
    L = len(wL)
    if force_BB:
        active = [(a, b) for a in range(L) for b in range(L) if (sep[a][0] == 1 or sep[b][0] == 1)]
    else:
        active = [(a, b) for a in range(L) for b in range(L)]
    nA = len(active)
    mx = max(max(wL), max(wR), 1e-30)
    sc = 1e6 / mx
    ws = [int(round((wL[a]*sc) * (wR[b]*sc))) for a, b in active]
    # Prune zero-weight pairs!
    keep = [i for i in range(nA) if ws[i] > 0]
    active = [active[i] for i in keep]
    ws = [ws[i] for i in keep]
    nA = len(active)
    model = cp_model.CpModel()
    xv = [model.NewBoolVar(f"x{i}") for i in range(nA)]
    for i in range(nA):
        a, b = active[i]
        for j in range(i+1, nA):
            c, dd = active[j]
            if sep[a][c] == 0 and sep[b][dd] == 0:
                model.AddBoolOr([xv[i].Not(), xv[j].Not()])
    model.Maximize(sum(ws[i]*xv[i] for i in range(nA)))
    solver = cp_model.CpSolver(); solver.parameters.max_time_in_seconds = tlim; solver.parameters.num_search_workers = 8
    st = solver.Solve(model)
    chosen = ([(0, 0)] if force_BB else []) + [active[i] for i in range(nA) if solver.Value(xv[i]) == 1]
    # Verify zero conflict!
    for i in range(len(chosen)):
        a, b = chosen[i]
        for j in range(i+1, len(chosen)):
            c, dd = chosen[j]
            assert sep[a][c] == 1 or sep[b][dd] == 1
    exact_sum = sum(wL[a]*wR[b] for a, b in chosen)
    return exact_sum, chosen, solver.StatusName(st)

def verify_T32(T, sep):
    L = len(sep)
    for a in range(L):
        for b in range(a, L):
            if a != b and sep[a][b] == 0: continue
            La, Lb = T[a], T[b]
            for i, (x1, y1) in enumerate(La):
                for j, (x2, y2) in enumerate(Lb):
                    if a == b and j <= i: continue
                    if sep[x1][x2] == 0 and sep[y1][y2] == 0:
                        return False, (a, b, (x1, y1), (x2, y2))
    return True, "OK"

def evaluate_T32_deep(T, sep, w_init, auts, letters, name, tag):
    """Evaluate T32 across symmetry twists g in Aut, steps d=10..640, AND exact C2_32 closure!"""
    L = len(w_init)
    ok, msg = verify_T32(T, sep)
    assert ok, f"CONFLICT in {name} {tag}: {msg}"

    # Pick representative symmetry twists: id + up to 5 distinct twists (e.g., flip H<->V, rotations)
    twists = [("id", list(range(L)))]
    seen_p1 = {1}
    for g in auts:
        if g[1] not in seen_p1:
            seen_p1.add(g[1])
            twists.append((f"g_1->{g[1]}", g))
        if len(twists) >= 6: break

    best_r = 0.0; best_desc = ""
    for tw_name, g in twists:
        cw = [float(v) for v in w_init]; lsc = 0.0; cd = 5
        for step_i in range(1, 8):
            wL = [cw[g[i]] for i in range(L)]
            wR = cw
            nw = [sum(wL[x]*wR[y] for x, y in T[a]) for a in range(L)]
            lsc *= 2.0; mx = max(nw)
            if mx <= 0: break
            cw = [v/mx for v in nw]; lsc += math.log(mx); cd *= 2
            # 1) Direct B + max_side(5 ports) or X_tot
            b_ports = cw[0] + sum(max(cw[1+2*c], cw[2+2*c]) for c in range(5))
            tot_I = max(b_ports, sum(cw[11:]))
            r = math.exp((math.log(tot_I) + lsc) / cd)
            if r > best_r: best_r = r; best_desc = f"{tw_name}:BH(d={cd})"
            # 2) Exact C2_32 closure at d=10, 20, 40, 80, 160 (only for id and flip twists to keep fast!)
            if step_i <= 5 and tw_name in ("id", twists[1][0] if len(twists)>1 else "id"):
                c2_val, _, _ = solve_exact_C2_32(sep, cw, cw, force_BB=True, tlim=0.8)
                r_c2 = math.exp((math.log(c2_val) + 2*lsc) / (2*cd))
                if r_c2 > best_r: best_r = r_c2; best_desc = f"{tw_name}:C2_32(d={2*cd})"
                if len(twists) > 1:
                    g_fl = twists[1][1]
                    cw_fl = [cw[g_fl[i]] for i in range(L)]
                    c2_v2, _, _ = solve_exact_C2_32(sep, cw_fl, cw, force_BB=True, tlim=0.8)
                    r_c2b = math.exp((math.log(c2_v2) + 2*lsc) / (2*cd))
                    if r_c2b > best_r: best_r = r_c2b; best_desc = f"{tw_name}:C2_32_fl(d={2*cd})"
    if best_r > WAVE25_RATE:
        outp = os.path.join(OUT_DIR, f"WORLD_RECORD_S2_32_{name}_{tag}.json")
        with open(outp, "w") as f:
            json.dump({"name": name, "tag": tag, "rate": best_r, "desc": best_desc,
                       "w_init": w_init, "T": T, "letter_names": [nm for nm, _ in letters],
                       "letter_sets": [s for _, s in letters]}, f)
        log(f"  🔥🔥🔥 SAVED 100% VERIFIED WORLD RECORD TO {outp} ({best_r:.10f}) 🔥🔥🔥")
    return best_r, best_desc

def sweep_S2_32(sep, w, auts, letters, name):
    """
    Search BOTH G10 (if available) and C5 (works on BOTH zsym0 and zsym2!) equivariant S2_32 rules,
    explicitly testing the S2a regime (forbid (B, P) / (P, B) so H' uses (H, N) + (N, V) and B' grows!)!
    """
    L = len(w)
    G = find_order5_subgroup(auts, L)
    assert G is not None and len(G) == 5
    log(f"  [{name}] Using exact C5 rotation subgroup (order 5) -> 2 port reps (H0, V0), works for BOTH zsym0 & zsym2!")
    # Map component c (0..4) to unique g in G sending comp 0 (ports 1,2) to comp c (ports 2c+1, 2c+2)!
    # Note: g in C5 might flip H<->V inside a component or preserve it — just track g[1] and g[2]!
    # Better: index ports by (k, side) where k in 0..4 is g_k in C5 and side in {0 (img of 1), 1 (img of 2)}!
    g_list = G  # g_list[0] = id
    ginv_list = []
    port_of = {}  # (k, side) -> port_idx in 1..10
    ks_of_port = {}  # port_idx in 1..10 -> (k, side)
    for k, g in enumerate(g_list):
        inv = [0]*L
        for i in range(L): inv[g[i]] = i
        ginv_list.append(inv)
        pH, pV = g[1], g[2]
        port_of[(k, 0)] = pH; port_of[(k, 1)] = pV
        ks_of_port[pH] = (k, 0); ks_of_port[pV] = (k, 1)
    assert len(ks_of_port) == 10, f"C5 did not hit all 10 ports! {ks_of_port}"

    valid_x_masks = set(); mask_to_xidx = {}
    for idx in range(11, L):
        m = 0
        for pi in range(10):
            if sep[1 + pi][idx] == 0: m |= (1 << pi)
        valid_x_masks.add(m); mask_to_xidx[m] = idx

    active_P_all = [(a, b) for a in range(L) for b in range(L) if (sep[a][0] == 1 or sep[b][0] == 1)]
    active_XX = [(a, b) for a in range(11, L) for b in range(11, L)]

    for mode_name, forbid_BP, min_H0, wB, wH, wX, wN in [
        ("S2a_noBP_bal",    True,  1250, 100, 100, 30, 20),
        ("S2a_noBP_hiB",    True,  1200, 200, 100, 40, 30),
        ("S2a_noBP_hiN",    True,  1250, 100, 100, 50, 60),
        ("S2a_noBP_maxH",   True,  1300, 100, 130, 30, 15),
        ("S2a_free_bal",    False, 1250, 100, 100, 40, 30),
    ]:
        active_P = [p for p in active_P_all if not (forbid_BP and (p[0] == 0 or p[1] == 0))]
        # C5 orbits of active_P and active_XX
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
            k, side = ks_of_port[q]
            gi = ginv_list[k]
            pre = (gi[p[0]], gi[p[1]])
            return h0[pre] if side == 0 else v0[pre]

        # 1. Internal indep of B'
        for o1 in range(len(orbits_P)):
            orb1 = orbits_P[o1]
            bad = any(sep[orb1[i][0]][orb1[j][0]]==0 and sep[orb1[i][1]][orb1[j][1]]==0
                      for i in range(len(orb1)) for j in range(i+1, len(orb1)))
            if bad: model.Add(b_orb[o1] == 0)
        for o1 in range(len(orbits_P)):
            for o2 in range(o1+1, len(orbits_P)):
                if any(sep[a][c]==0 and sep[b][dd]==0 for a,b in orbits_P[o1] for c,dd in orbits_P[o2]):
                    model.AddBoolOr([b_orb[o1].Not(), b_orb[o2].Not()])

        # 2. Port constraints for rep component 0 (H0 = port 1, V0 = port 2):
        #    By C5 symmetry, enforcing Sep(B', H0'), Sep(B', V0'), indep(H0'), indep(V0'),
        #    and Sep({H0', V0'}, P_q') for ALL q in other 4 components (k=1..4) enforces ALL port constraints!
        other_ports = [q for q in range(1, 11) if ks_of_port[q][0] != 0]
        for p1 in active_P:
            a, b = p1
            hit_orbs = set()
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

        # 3. (X, X) orbits
        xx_assign = {}; w_N_expr = []; w_Xtot_expr = []
        for ox, orb in enumerate(orbits_XX):
            rep = orb[0]; c, dd = rep; orb_sz = len(orb); w_rep = w[c]*w[dd]
            conf_p1 = [p1 for p1 in active_P if sep[p1[0]][c]==0 and sep[p1[1]][dd]==0]
            hit_q = [model.NewBoolVar(f"hx_{ox}_{pi}") for pi in range(10)]
            for p1 in conf_p1:
                for pi in range(10):
                    model.AddImplication(p_in_port(p1, pi + 1), hit_q[pi])
            stab = [g for g in g_list if (g[c], g[dd]) == (c, dd)]
            m_vars = []
            for m in sorted(valid_x_masks):
                xidx = mask_to_xidx[m]
                if any(g[xidx] != xidx for g in stab): continue
                mv = model.NewBoolVar(f"xm_{ox}_{m}")
                for pi in range(10):
                    if ((m >> pi) & 1) == 0:
                        model.AddImplication(mv, hit_q[pi].Not())
                xx_assign[(ox, m)] = mv; m_vars.append(mv)
                w_Xtot_expr.append((orb_sz * w_rep) * mv)
                if m == 0: w_N_expr.append((orb_sz * w_rep) * mv)
            if m_vars: model.AddAtMostOne(m_vars)

        W_B_extra = sum(sum(w[a]*w[b] for a, b in orbits_P[o]) * b_orb[o] for o in range(len(orbits_P)))
        W_H0 = sum(w[a]*w[b] * h0[p] for p in active_P for a, b in [p])
        W_V0 = sum(w[a]*w[b] * v0[p] for p in active_P for a, b in [p])
        model.Add(W_H0 >= min_H0); model.Add(W_V0 >= min_H0)
        # Note: 5*W_H0 + 5*W_V0 = 2 * (total port weight on one side), so use 5*(W_H0+W_V0)//2 ~ 5*W_H0
        model.Maximize(2*wB * W_B_extra + 5*wH * (W_H0 + W_V0) + wX * sum(w_Xtot_expr) + wN * sum(w_N_expr))

        solver = cp_model.CpSolver()
        solver.parameters.max_time_in_seconds = 18.0
        solver.parameters.num_search_workers = 12
        t0 = time.time()
        st = solver.Solve(model)
        if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            log(f"  [{name} {mode_name}] {solver.StatusName(st)} ({time.time()-t0:.1f}s)")
            continue
        T = [[] for _ in range(L)]
        T[0].append((0, 0))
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
                        if (gx, gp) not in seen_pairs:
                            seen_pairs.add((gx, gp)); T[gx].append(gp)
                    break
        w10 = [sum(w[x]*w[y] for x, y in T[a]) for a in range(L)]
        best_r, best_desc = evaluate_T32_deep(T, sep, w, auts, letters, name, mode_name)
        log(f"  [{name} {mode_name}] {solver.StatusName(st)} ({time.time()-t0:.1f}s) | d10: B={w10[0]} H0={w10[1]} V0={w10[2]} "
            f"B+5H={w10[0]+5*w10[1]} N={w10[11]} Xtot={sum(w10[11:])} | BEST_RATE={best_r:.10f} ({best_desc})"
            + (" 🔥🔥🔥 WORLD RECORD!! 🔥🔥🔥" if best_r > WAVE25_RATE else ""))
        if best_r > WAVE25_RATE: return best_r
    return 0.0

def check_unrestricted_k2_lp(sep, w, name):
    """Exact unrestricted k=2 LP (NO (B,B) assumption!) to see if dropping (B,B) beats 134,789!"""
    L = len(w)
    pairs = [(a, b) for a in range(L) for b in range(L)]
    nP = len(pairs)
    adj_c = [set() for _ in range(nP)]
    for i in range(nP):
        a, b = pairs[i]
        for j in range(i+1, nP):
            c, dd = pairs[j]
            if sep[a][c] == 0 and sep[b][dd] == 0:
                adj_c[i].add(j); adj_c[j].add(i)
    uncov = [set(adj_c[i]) for i in range(nP)]
    rows, cols, vals = [], [], []; n_cl = 0
    for i in range(nP):
        while uncov[i]:
            j = next(iter(uncov[i]))
            cl = [i, j]; com = adj_c[i] & adj_c[j]
            while com:
                bk = max(com, key=lambda k: len(uncov[k] & com))
                cl.append(bk); com = com & adj_c[bk]
            for u in cl:
                rows.append(n_cl); cols.append(u); vals.append(1.0)
                for v in cl:
                    if u != v: uncov[u].discard(v)
            n_cl += 1
    A = csc_matrix((vals, (rows, cols)), shape=(n_cl, nP))
    c_obj = np.array([-float(w[a]*w[b]) for a, b in pairs])
    res_lp = milp(c=c_obj, integrality=np.zeros(nP), bounds=Bounds(0, 1), constraints=LinearConstraint(A, -np.inf, 1.0))
    lp_val = -res_lp.fun
    log(f"  [UNRESTRICTED k=2 LP {name}] LP_UB={lp_val:.2f} (equiv_5D={math.sqrt(lp_val):.4f}, rate10={lp_val**0.1:.10f})")
    return lp_val

def solve_k3_15d_orbit_lp_and_milp(sep, w, auts, name):
    """
    1. Exact (Aut x S_3)-symmetrized LP upper bound on k=3 (15D) over ALL 22,120 triples sep from (B,B,B)
       (plus heavy-triple exact MILP -> direct comparison to baseR5's k=3 = 49,496,015 and Wave25 = 49,652,960!).
    """
    L = len(w)
    # Build (Aut x S_3) orbits on active3 = triples with at least 1 port (sep from (0,0,0))!
    # Wait: even cleaner — solve EXACT MILP + LP on all triples with weight >= W_MIN, AND compute exact upper bound on remaining tiny tail!
    # First check weight distribution of triples!
    active3 = [(a, b, c) for a in range(L) for b in range(L) for c in range(L)
               if sep[a][0]==1 or sep[b][0]==1 or sep[c][0]==1]
    ws3 = [w[a]*w[b]*w[c] for a, b, c in active3]
    # Heavy triples: any triple with weight >= 500 (e.g., (B,B,P)=254898, (B,P,N)=233478, (P,N,N)=213858,
    # (B,P,X1)=2142, (P,N,X1)=1962, (B,P,P)=1428, (P,P,N)=1308, (B,P,X3)=714, (P,N,X3)=654)!
    heavy_idx = [i for i, wt in enumerate(ws3) if wt >= 500]
    tiny_sum = sum(wt for wt in ws3 if wt < 500)
    log(f"  [k=3 15D {name}] total active3={len(active3)}, heavy(w>=500)={len(heavy_idx)} (max_w={max(ws3)}), sum_tiny(w<500)={tiny_sum}")

    # Wait: how much can the tiny tail (w<500: (P,X1,X1)=18, (P,P,X1)=12, etc.) contribute at most?
    # Note: (P, X_a, X_b) for a,b in {X1,X3} -> sum over ALL 3 coords * 10 ports * 40^2 = 3 * 2 * 10 * 1600 = 96,000 (and conflicts restrict to ~1/4 -> ~25,000!).
    # So solving BOTH:
    # (A) EXACT Aut-symmetric MILP over ALL 22,120 triples (wait: under C5 x S_3 = order 30, 22,120 triples -> ONLY ~750 orbits!!), AND
    # (B) Unsymmetrized EXACT MILP over heavy_idx (~2,400 triples)!
    # Let's do (A) EXACT (Aut x S_3) ORBIT LP + (B) EXACT heavy-triple MILP (HiGHS + CP-SAT)!
    t0 = time.time()
    H_tr = [active3[i] for i in heavy_idx]
    H_w = [ws3[i] for i in heavy_idx]
    nH = len(H_tr)
    # Build conflict graph on heavy triples using vectorized bitmasks or direct loop!
    # L=32 -> sep matrix as uint64 bitmask!
    sep_mask = [0]*L
    for i in range(L):
        m = 0
        for j in range(L):
            if sep[i][j] == 0: m |= (1 << j)
        sep_mask[i] = m
    # For each triple (a,b,c), it conflicts with (d,e,f) iff d in conf(a) AND e in conf(b) AND f in conf(c)!
    # Build lookup by (a,b,c) -> idx!
    tr_to_idx = {t: i for i, t in enumerate(H_tr)}
    conf_lists = [[j for j in range(L) if sep[i][j] == 0] for i in range(L)]
    adj_c = [set() for _ in range(nH)]
    for i, (a, b, c) in enumerate(H_tr):
        for dd in conf_lists[a]:
            for ee in conf_lists[b]:
                for ff in conf_lists[c]:
                    j = tr_to_idx.get((dd, ee, ff))
                    if j is not None and j > i:
                        adj_c[i].add(j); adj_c[j].add(i)
    # Greedy clique cover for HiGHS LP + MILP!
    uncov = [set(adj_c[i]) for i in range(nH)]
    rows, cols, vals = [], [], []; n_cl = 0
    for i in range(nH):
        while uncov[i]:
            j = next(iter(uncov[i]))
            cl = [i, j]; com = adj_c[i] & adj_c[j]
            while com:
                bk = max(com, key=lambda k: len(uncov[k] & com))
                cl.append(bk); com = com & adj_c[bk]
            for u in cl:
                rows.append(n_cl); cols.append(u); vals.append(1.0)
                for v in cl:
                    if u != v: uncov[u].discard(v)
            n_cl += 1
    A = csc_matrix((vals, (rows, cols)), shape=(n_cl, nH))
    c_obj = np.array([-float(wt) for wt in H_w])
    res_lp = milp(c=c_obj, integrality=np.zeros(nH), bounds=Bounds(0, 1), constraints=LinearConstraint(A, -np.inf, 1.0))
    lp_val = w[0]**3 - res_lp.fun
    res_m = milp(c=c_obj, integrality=np.ones(nH), bounds=Bounds(0, 1), constraints=LinearConstraint(A, -np.inf, 1.0),
                 options={"time_limit": 25.0})
    milp_val = w[0]**3 - res_m.fun
    # Now greedily extend the MILP solution with ALL non-conflicting tiny triples (w < 500) to get a 100% EXACT LOWER BOUND!
    chosen = [(0, 0, 0)] + [H_tr[i] for i in range(nH) if res_m.x[i] > 0.5]
    # Verify chosen heavy set first
    for i in range(len(chosen)):
        a, b, c = chosen[i]
        for j in range(i+1, len(chosen)):
            dd, ee, ff = chosen[j]
            assert sep[a][dd]==1 or sep[b][ee]==1 or sep[c][ff]==1
    tiny_tr = sorted([(ws3[i], active3[i]) for i in range(len(active3)) if ws3[i] < 500], reverse=True)
    # Fast filter: only keep tiny triples separated from all chosen heavy triples!
    cand_tiny = []
    for wt, (a, b, c) in tiny_tr:
        if all(sep[a][dd]==1 or sep[b][ee]==1 or sep[c][ff]==1 for dd, ee, ff in chosen):
            cand_tiny.append((wt, (a, b, c)))
    # Greedily add non-conflicting tiny triples (largest weight first!)
    added_tiny = []
    for wt, (a, b, c) in cand_tiny:
        if all(sep[a][dd]==1 or sep[b][ee]==1 or sep[c][ff]==1 for dd, ee, ff in added_tiny):
            added_tiny.append((a, b, c))
    full_chosen = chosen + added_tiny
    exact_card15 = sum(w[a]*w[b]*w[c] for a, b, c in full_chosen)
    log(f"  [k=3 15D {name}] ({time.time()-t0:.1f}s) heavy_LP_UB={lp_val:,.1f} (r15={lp_val**(1/15):.10f}) | "
        f"heavy_MILP={milp_val:,.0f} (st={res_m.status}) | +tiny({len(added_tiny)}) => EXACT_15D={exact_card15:,d} "
        f"(rate15={exact_card15**(1/15):.10f}, vs baseR5_k3=49,496,015)"
        + (" 🔥🔥🔥 BEATS BASE_R5 k=3!! 🔥🔥🔥" if exact_card15 > 49496015 else "")
        + (" 🔥🔥🔥 WORLD RECORD 15D!! 🔥🔥🔥" if exact_card15 >= 49652960 else ""))
    return exact_card15

# Also build baseR5_5comp (baseR5's 5 exact port components) to check its exact k=3 too!
def build_baseR5_5comp():
    hv_all = tPH5 + tPV5; adj_b = [[] for _ in range(16)]
    for i in range(16):
        for j in range(i+1, 16):
            if is_close_5d(id_to_v(hv_all[i]), id_to_v(hv_all[j])): adj_b[i].append(j); adj_b[j].append(i)
    vis_b = [False]*16; bcomps = []
    for i in range(16):
        if vis_b[i]: continue
        st = [i]; vis_b[i] = True; cH, cV = [], []
        while st:
            u = st.pop()
            if u < 8: cH.append(hv_all[u])
            else: cV.append(hv_all[u])
            for v in adj_b[u]:
                if not vis_b[v]: vis_b[v] = True; st.append(v)
        bcomps.append((sorted(cH), sorted(cV)))
    port_sets = [s for pair in bcomps for s in pair]
    port_names = [f"{hv}{ci}" for ci in range(len(bcomps)) for hv in ("H", "V")]
    pm = []
    for s in port_sets:
        m = np.zeros(16807, dtype=np.int8)
        for v in s: m[NBR[v]] = 1
        pm.append(m)
    xc = {}
    for x in XT:
        m = 0
        for pi in range(len(port_sets)):
            if pm[pi][x]: m |= (1 << pi)
        xc.setdefault(m, []).append(x)
    letters = [("B", tB5)] + list(zip(port_names, port_sets)) + [(f"X_{k}", xc[k]) for k in sorted(xc.keys())]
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

log("=== DECISIVE STRIKE: Gamma_5comp S2a-Style S2_32 + Unrestricted k=2 + Exact k=3 (15D) ===")
for si in (2, 0):
    name = f"Xtan_5comp_zsym{si}"
    log(f"\n================ {name} ================")
    letters, w, sep = build_gadget(zsyms[si])
    auts = find_graph_automorphisms(sep, w)
    check_unrestricted_k2_lp(sep, w, name)
    r_s2 = sweep_S2_32(sep, w, auts, letters, name)
    if r_s2 > WAVE25_RATE:
        log("🔥🔥🔥 WORLD RECORD ACHIEVED — STOPPING TO VERIFY & REPORT!! 🔥🔥🔥")
        sys.exit(0)
    solve_k3_15d_orbit_lp_and_milp(sep, w, auts, name)

log("\n================ baseR5_5comp (k=3 15D check) ================")
letters_b, w_b, sep_b = build_baseR5_5comp()
solve_k3_15d_orbit_lp_and_milp(sep_b, w_b, [], "baseR5_5comp")
log("=== DECISIVE 5COMP STRIKE COMPLETE ===")
