#!/usr/bin/env python3
"""
BREAKTHROUGH THEORY TEST: Component-Factorized Multi-Port Separation Graph Gamma_comp!
Key First-Principles Insight:
  In baseR5, Tandon lumped all 4 disjoint conflict components of ref367 into ONE monolithic pair (H, V)
  and threw away 2 of X_tandon's 10 ports (Component C_4) because monolithic (H, V) had 2 cross-port drops!
  WAIT A SECOND:
  In X_tandon (10 ports = 5 disjoint conflict components C_0..C_4, each |H_c|=|V_c|=2, |B|=357):
    - Sep(B, H_c) = Sep(B, V_c) = TRUE for all c!
    - Sep(H_c, H_{c'}) = Sep(H_c, V_{c'}) = Sep(V_c, V_{c'}) = TRUE for ALL c != c'!!
    - Sep(H_c, x) = (x not in N[H_c]), Sep(V_c, x) = (x not in N[V_c])!
    - Sep(x, y) = TRUE for all distinct x, y in X_0 (since X_0 is an independent set!)!
  WAIT: We don't even have to lump X_0 into monolithic classes — we can test the EXACT weighted
  alpha(Gamma_comp^{box 2}) (10D!) for BOTH:
    1. ref367 (4 disjoint components of size 2 + B=359 + X_tandon=367) — DOES FACTORIZING baseR5's OWN
       4 COMPONENTS ALREADY BEAT 134,753 IN 10D?!
    2. X_tandon (5 disjoint components of size 2 + B=357 + zsym[0]=367) — DOES KEEPING ALL 5 COMPONENTS
       BEAT 134,753 (AND EVEN 135,092?!) IN 10D, AND WHAT ABOUT k=3 (15D) AND MULTI-SCALE SUBSTITUTION?!
    3. ALSO test @algebra-complexity's CRYSTAL367_tid6_s1_15_s2_228.txt (|S1|=15)!
"""
import json, math, os, sys
from itertools import permutations
import numpy as np
from ortools.sat.python import cp_model

sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1b_q3")
from calibrate_and_verify import (
    OUT_DIR, id_to_v, is_close_5d, closed_nbrs_5d, verify_indep_5d, verify_sep_5d, WAVE25_RATE, TARGET_D10
)

d = json.load(open(os.path.join(OUT_DIR, "baseR5_data.json")))
REF = sorted(d["I_tandon"])
XT  = sorted(d["X_tandon"])
COORDS = np.array([id_to_v(i) for i in range(16807)], dtype=np.int16)
NBR = [closed_nbrs_5d(i) for i in range(16807)]
def pack(a): return (((a[:,0]*7+a[:,1])*7+a[:,2])*7+a[:,3])*7+a[:,4]

def build_component_gadget(I_pts, X_pts, name):
    """Extract ALL disjoint bipartite port components of I_pts and build the EXACT factorized separation graph!"""
    cnt=[0]*16807; blk=[-1]*16807
    for idx,x in enumerate(I_pts):
        for y in NBR[x]: cnt[y]+=1; blk[y]=idx
    I_s = set(I_pts)
    ports={}
    for y in range(16807):
        if cnt[y]==1 and y not in I_s: ports.setdefault(I_pts[blk[y]],[]).append(y)
    items=sorted(ports.items()); srcs=[s for s,_ in items]; alts=[m[0] for _,m in items]
    n = len(srcs)
    adj=[[] for _ in range(n)]
    for i in range(n):
        for j in range(i+1,n):
            if is_close_5d(id_to_v(alts[i]),id_to_v(alts[j])): adj[i].append(j); adj[j].append(i)
    vis=[False]*n; comps=[]
    for i in range(n):
        if vis[i]: continue
        col={i:0}; q=[i]; vis[i]=True; ok=True; comp=[]
        while q:
            u=q.pop(); comp.append(u)
            for v in adj[u]:
                if not vis[v]: vis[v]=True; col[v]=1-col[u]; q.append(v)
                elif col[v]==col[u]: ok=False
        if ok:
            H = sorted([srcs[k] for k in comp if col[k]==0] + [alts[k] for k in comp if col[k]==1])
            V = sorted([alts[k] for k in comp if col[k]==0] + [srcs[k] for k in comp if col[k]==1])
            comps.append((H, V, [srcs[k] for k in comp]))
    used_srcs = set(s for _,_,sl in comps for s in sl)
    B = sorted(I_s - used_srcs)

    # Verify ALL pairwise separations directly in C_7^5!
    # Letters: B, H_0, V_0, ..., H_{C-1}, V_{C-1}, plus equivalence classes of X_pts by hit-mask on (H_0, V_0, ..., H_{C-1}, V_{C-1})!
    C = len(comps)
    port_sets = []
    port_names = []
    for ci, (H, V, _) in enumerate(comps):
        port_sets.append(H); port_names.append(f"H{ci}")
        port_sets.append(V); port_names.append(f"V{ci}")
    port_masks = []
    for ps in port_sets:
        m = np.zeros(16807, dtype=np.int8)
        for v in ps: m[NBR[v]] = 1
        port_masks.append(m)

    # Group X_pts by their exact 2C-bit hit pattern on port_sets!
    x_classes = {}
    for x in X_pts:
        mask = 0
        for pi in range(2*C):
            if port_masks[pi][x]: mask |= (1 << pi)
        x_classes.setdefault(mask, []).append(x)

    # Build exact letter list (name, vertex_set)
    letters = [("B", B)] + list(zip(port_names, port_sets))
    for m in sorted(x_classes.keys()):
        letters.append((f"X_{m}", x_classes[m]))
    L = len(letters)
    weights = [len(s) for _, s in letters]

    # Compute EXACT 100%-verified Sep(letters[i], letters[j]) directly from vertex sets!
    masks_all = []
    for _, s in letters:
        m = np.zeros(16807, dtype=np.int8)
        for v in s: m[NBR[v]] = 1
        masks_all.append(m)
    sep = [[0]*L for _ in range(L)]
    for i in range(L):
        for j in range(i+1, L):
            # Sep(Si, Sj) iff no vertex of Sj is in N[Si]!
            ok = True
            mi = masks_all[i]
            for v in letters[j][1]:
                if mi[v]: ok = False; break
            if ok:
                sep[i][j] = sep[j][i] = 1

    print(f"\n=== FACTORIZED GADGET [{name}]: {C} components (total b={sum(len(h) for h,_,_ in comps)}), |B|={len(B)}, "
          f"|X_classes|={len(x_classes)}, total_letters={L} ===", flush=True)
    # Verify component-to-component sep!
    comp_sep_ok = all(sep[1+2*c1+a][1+2*c2+b] == 1 for c1 in range(C) for c2 in range(c1+1, C) for a in (0,1) for b in (0,1))
    print(f"  All cross-component pairs (H_c/V_c vs H_c'/V_c') 100% SEPARATED: {comp_sep_ok}", flush=True)

    # Solve EXACT 10D (k=2) max-weight independent set in Gamma_comp^{box 2}!
    model = cp_model.CpModel()
    xv = {}
    for a in range(L):
        for b in range(L):
            xv[(a, b)] = model.NewBoolVar(f"x_{a}_{b}")
    # Edges between (a,b) and (c,d) iff sep[a][c]==0 AND sep[b][d]==0!
    pairs_L = [(a, b) for a in range(L) for b in range(L)]
    nP = len(pairs_L)
    for i in range(nP):
        a, b = pairs_L[i]
        vi = xv[(a, b)]
        for j in range(i+1, nP):
            c, dd = pairs_L[j]
            if sep[a][c] == 0 and sep[b][dd] == 0:
                model.AddBoolOr([vi.Not(), xv[(c, dd)].Not()])
    model.Maximize(sum(weights[a] * weights[b] * xv[(a, b)] for a, b in pairs_L))
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = 30.0
    solver.parameters.num_search_workers = 8
    st = solver.Solve(model)
    val = int(round(solver.ObjectiveValue()))
    rate = val ** 0.1
    print(f"  [EXACT 10D (k=2) on {name}] status={solver.StatusName(st)} ({solver.WallTime():.2f}s) "
          f"max_card10={val} (vs baseR5=134753, target={TARGET_D10}) rate10={rate:.10f} (equiv_5D={math.sqrt(val):.4f})", flush=True)
    # Print chosen blocks!
    chosen = [(letters[a][0], letters[b][0], weights[a]*weights[b]) for a, b in pairs_L if solver.Value(xv[(a, b)]) == 1]
    print(f"  Chosen blocks ({len(chosen)}): {chosen[:15]} ...", flush=True)
    return val, sep, weights, letters

# 1. Test factorized baseR5 (ref367 + X_tandon, 4 components!)
build_component_gadget(REF, XT, "baseR5_4comp")

# 2. Test factorized X_tandon (ALL 5 components = 10 ports!) against ALL 4 zsyms!
cnt=[0]*16807; blk=[-1]*16807
for idx,x in enumerate(XT):
    for y in NBR[x]: cnt[y]+=1; blk[y]=idx
ports={}
for y in range(16807):
    if cnt[y]==1 and y not in set(XT): ports.setdefault(XT[blk[y]],[]).append(y)
sumS=np.zeros(16807)
for s,ms in ports.items():
    m1=np.zeros(16807,dtype=np.int8); m2=np.zeros(16807,dtype=np.int8)
    m1[NBR[s]]=1; m2[NBR[ms[0]]]=1; sumS+=(m1&m2)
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

for si, Xz in enumerate(zsyms):
    build_component_gadget(XT, Xz, f"Xtan_5comp_zsym{si}")
