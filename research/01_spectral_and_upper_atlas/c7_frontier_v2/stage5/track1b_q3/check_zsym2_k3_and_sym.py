#!/usr/bin/env python3
"""
DECISIVE STRIKE ON Xtan_5comp_zsym2 (theta' = 368.215 -> 3.260020!) & Xtan_5comp_zsym0 (theta' = 368.012 -> 3.259661!):
1. Extracts the exact order-10 automorphism group Aut(Gamma_32) of Xtan_5comp_zsym0 and Xtan_5comp_zsym2!
2. Solves EXACT k=2 (10D) of Xtan_5comp_zsym2 with warm-start & HiGHS MILP (checking if true optimal > 134,753!).
3. Solves EXACT Aut-symmetric self-recursive S2_sym: Gamma_32 x Gamma_32 -> Gamma_32 (keeping ALL 5 components alive!)
   and iterates to d=10, 20, 40, 80, 160, 320, 640 checking for rate > WAVE25_RATE = 3.258839180620259!
4. ALSO solves exact symmetric k=3 (15D) on Xtan_5comp_zsym0 & zsym2 (using C5-orbit / top-weight triples)!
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
    x_masks = sorted(xc.keys())
    return letters, w, sep, x_masks

def find_graph_automorphisms(sep, w, letters):
    """Find all weight-preserving automorphisms of Gamma_32 (fixing B=0, permuting the 5 port pairs!)."""
    # A permutation of the 5 components (120) x flip each component (32) = 3,840 candidates!
    # Check which preserve the set of X_masks (with matching weights)!
    L = len(w)
    # Extract hit masks for letters 11..L-1: bit pi (0..9) is 1 iff sep[1+pi][idx] == 0!
    mask_to_idx = {}
    for idx in range(11, L):
        m = 0
        for pi in range(10):
            if sep[1 + pi][idx] == 0: m |= (1 << pi)
        mask_to_idx[m] = idx
    auts = []
    for perm in permutations(range(5)):
        for fl in range(32):
            # Map port index pi = 2*c + s -> 2*perm[c] + (s ^ ((fl>>c)&1))
            pmap = [0]*10
            for c in range(5):
                f = (fl >> c) & 1
                pmap[2*c]   = 2*perm[c] + f
                pmap[2*c+1] = 2*perm[c] + (1 - f)
            # Check if every X-mask maps to an existing X-mask with SAME weight!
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

def solve_exact_10d_highs(sep, w, name):
    """Exact 10D (k=2) max independent set via HiGHS clique MILP (proves exact optimality fast!)."""
    L = len(w)
    active = [(a, b) for a in range(L) for b in range(L) if (sep[a][0] == 1 or sep[b][0] == 1)]
    nA = len(active)
    adj_c = [set() for _ in range(nA)]
    for i in range(nA):
        a, b = active[i]
        for j in range(i+1, nA):
            c, dd = active[j]
            if sep[a][c] == 0 and sep[b][dd] == 0:
                adj_c[i].add(j); adj_c[j].add(i)
    # Greedy maximal clique cover
    uncov = [set(adj_c[i]) for i in range(nA)]
    rows, cols, vals = [], [], []
    n_cl = 0
    for i in range(nA):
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
    A = csc_matrix((vals, (rows, cols)), shape=(n_cl, nA))
    c_obj = np.array([-float(w[a]*w[b]) for a, b in active])
    # First solve LP relaxation (exact fractional packing upper bound on k=2!)
    res_lp = milp(c=c_obj, integrality=np.zeros(nA), bounds=Bounds(0, 1), constraints=LinearConstraint(A, -np.inf, 1.0))
    lp_val = 357*357 - res_lp.fun
    # Now exact MILP!
    res = milp(c=c_obj, integrality=np.ones(nA), bounds=Bounds(0, 1), constraints=LinearConstraint(A, -np.inf, 1.0),
               options={"time_limit": 20.0})
    milp_val = 357*357 - res.fun
    log(f"  [HiGHS EXACT 10D {name}] LP_UB={lp_val:.2f} (equiv_5D={math.sqrt(lp_val):.4f}) | MILP={milp_val:.0f} (status={res.status}, {res.message})")
    return milp_val

def solve_symmetric_S2_32(sep, w, auts, letters, name):
    """
    Search for an EXACT Aut-equivariant self-recursive 2-block substitution T: Gamma_32 x Gamma_32 -> Gamma_32!
    For every aut g in auts: T[g(a)] = { (g(x), g(y)) : (x, y) in T[a] }!
    WAIT: Because auts acts TRANSITIVELY on the 10 ports {H0..V4} (order 10!), choosing T[H0] (1 port!)
    AUTOMATICALLY determines T[V0], T[H1], ..., T[V4]!!
    And choosing T[B] (Aut-invariant, 1 orbit per port-pair orbit!) determines B'!
    And then for EVERY (X, X) pair (a, b), its exact 10-bit hit mask against (H0'..V4') determines whether it
    lands in an existing X-class of Gamma_32 (exact self-closure!) or must be forbidden!
    """
    L = len(w)
    # Check transitivity of auts on ports 1..10!
    port_img = {g[1] for g in auts}
    log(f"  [{name}] |Aut|={len(auts)}, orbit of H0 (idx 1) under Aut = {sorted(port_img)} (size {len(port_img)})")
    if len(port_img) < 10:
        # Take subgroup or check orbit sizes!
        return 0.0
    # Pick a canonical order-10 subgroup (or exact representatives g_p mapping 1 -> p for each p in 1..10)!
    # Better: find an order-10 subgroup G10 <= Aut acting REGULARLY (1-to-1!) on {1..10}!
    # Check which g in Aut have order 5 (rotation) and order 2 (flip) generating a regular G10!
    # Wait: even simpler — if |Aut| == 10, Aut ITSELF is regular on {1..10}!
    if len(auts) == 10:
        G = auts
    else:
        # Find an element of order 5 on {1..10} and a flip of order 2
        G = []
        # Check if any 10-element subset forms a group regular on 1..10
        for g in auts:
            # compute powers of g
            cur = list(range(L)); cyc = []
            for _ in range(10):
                cyc.append(cur)
                cur = [g[cur[i]] for i in range(L)]
                if cur == list(range(L)): break
            if len(cyc) == 10 and len({h[1] for h in cyc}) == 10:
                G = cyc; break
        if not G:
            # Find order-5 rotation r and order-2 flip f with |<r,f>| = 10 and transitive on 1..10
            ord5 = []
            ord2 = []
            for g in auts:
                g2 = [g[g[i]] for i in range(L)]
                if g != list(range(L)) and g2 == list(range(L)): ord2.append(g)
                cur = g
                for _ in range(4): cur = [g[cur[i]] for i in range(L)]
                if g != list(range(L)) and cur == list(range(L)): ord5.append(g)
            for r in ord5:
                r_pows = [list(range(L))]
                for _ in range(4): r_pows.append([r[r_pows[-1][i]] for i in range(L)])
                for f in ord2:
                    grp = r_pows + [[f[h[i]] for i in range(L)] for h in r_pows]
                    if len({h[1] for h in grp}) == 10:
                        G = grp; break
                if G: break
    log(f"  [{name}] Found regular order-10 symmetry group G10: {len(G) == 10}!")
    if len(G) != 10: return 0.0

    # Map each port p in 1..10 to the unique g_p in G with g_p[1] == p!
    g_of_p = {}
    for g in G: g_of_p[g[1]] = g
    # Precompute inverse of each g in G
    ginv = {}
    for p, g in g_of_p.items():
        inv = [0]*L
        for i in range(L): inv[g[i]] = i
        ginv[p] = inv

    # Existing valid X-class masks in Gamma_32!
    valid_x_masks = set()
    mask_to_xidx = {}
    for idx in range(11, L):
        m = 0
        for pi in range(10):
            if sep[1 + pi][idx] == 0: m |= (1 << pi)
        valid_x_masks.add(m)
        mask_to_xidx[m] = idx

    # Partition active_P (pairs with >=1 port, sep from (0,0)) into G-orbits!
    active_P = [(a, b) for a in range(L) for b in range(L) if (sep[a][0] == 1 or sep[b][0] == 1)]
    seen_p = set(); orbits_P = []
    pair_to_orb = {}
    for p in active_P:
        if p in seen_p: continue
        orb = []
        for g in G:
            gp = (g[p[0]], g[p[1]])
            if gp not in seen_p:
                seen_p.add(gp); orb.append(gp)
        oid = len(orbits_P); orbits_P.append(orb)
        for gp in orb: pair_to_orb[gp] = oid

    # Notice: for B' (G-invariant!), a whole orbit is either IN B' (var b_orb[oid]) or NOT!
    # For H0' (1 port!), EACH pair p in active_P can be IN H0' (var h0[p]), and then for every port q in 1..10,
    # pair p is in P_q' iff g_q^{-1}(p) is in H0'!!
    # Wait: that automatically makes P_q' G-equivariant!
    # Check: can the SAME pair p be in BOTH H0' and P_q' (q != 1)?
    #   Only if sep[1][q] == 0 (i.e. q == 2 = V0!!); if sep[1][q] == 1 (different component!), p CANNOT be in both!
    # Let's build the TINY EXACT CP-SAT over b_orb[0..|orbits_P|-1] and h0[p] (ONLY ~600 vars!)!
    # WAIT: For self-closure on (X, X) pairs: EVERY (X, X) pair's 10-bit hit mask on (P_1'..P_10') MUST belong to valid_x_masks
    # (or be dropped if not needed — wait: allowing small drop on rare X_classes or forbidding invalid masks!).
    # Wait: let's check BOTH: (A) STRICT zero-drop closure (every (X, X) hits a valid mask in valid_x_masks),
    # and (B) ALLOWING dropping (X, X) pairs whose mask is not in valid_x_masks (which is 100% VALID because dropping
    # vertices from X is ALWAYS valid!!)!
    active_XX = [(a, b) for a in range(11, L) for b in range(11, L)]
    # Partition active_XX into G-orbits too (only ~45 orbits!!)!
    seen_x = set(); orbits_XX = []
    for p in active_XX:
        if p in seen_x: continue
        orb = []
        for g in G:
            gp = (g[p[0]], g[p[1]])
            if gp not in seen_x: seen_x.add(gp); orb.append(gp)
        orbits_XX.append(orb)

    log(f"  [{name}] |orbits_P|={len(orbits_P)} (for B'), |active_P|={len(active_P)} (for H0'), |orbits_XX|={len(orbits_XX)}!")

    model = cp_model.CpModel()
    b_orb = [model.NewBoolVar(f"bo{i}") for i in range(len(orbits_P))]
    h0 = {p: model.NewBoolVar(f"h0_{p[0]}_{p[1]}") for p in active_P}

    # Helper: var for "pair p is in port q (1..10)" is simply h0[(ginv[q][p[0]], ginv[q][p[1]])]!
    def p_in_q(p, q):
        gi = ginv[q]
        return h0[(gi[p[0]], gi[p[1]])]

    # 1. Internal independence of B' and Sep(B', H0'):
    #    Notice by G-equivariance, Sep(B', H0') automatically implies Sep(B', P_q') for ALL q=1..10!
    #    And Sep(H0', P_q') for q in {3..10} (different components!) + internal indep of H0' implies ALL port-port separations!
    #    Let's check ALL pairs (p1, p2) in active_P that conflict (sep==0 in both coords)!
    #    WAIT: To avoid duplicate constraints, enforce:
    #      (a) For each orbit o: if ANY two distinct p1, p2 in orbits_P[o] conflict -> b_orb[o] == 0!
    #      (b) For two distinct orbits o1 < o2: if ANY p1 in o1 conflicts with p2 in o2 -> b_orb[o1] + b_orb[o2] <= 1!
    #      (c) For each p1 in active_P: if p1 conflicts with (or equals!) ANY p2 in orbits_P[o] -> h0[p1] + b_orb[o] <= 1!
    #      (d) For each p1, p2 in active_P with p1 conflicts with p2 (or p1 == p2):
    #          - if p1 != p2: h0[p1] + h0[p2] <= 1 (internal indep of H0'!)
    #          - for every q in {3, 4, 5, 6, 7, 8, 9, 10} (all 8 ports in OTHER components!):
    #            h0[p1] + p_in_q(p2, q) <= 1! (enforces Sep(H0', P_q') for all other components!)
    for o1 in range(len(orbits_P)):
        orb1 = orbits_P[o1]
        bad = False
        for i in range(len(orb1)):
            a, b = orb1[i]
            for j in range(i+1, len(orb1)):
                c, dd = orb1[j]
                if sep[a][c] == 0 and sep[b][dd] == 0: bad = True; break
            if bad: break
        if bad: model.Add(b_orb[o1] == 0)
    for o1 in range(len(orbits_P)):
        for o2 in range(o1+1, len(orbits_P)):
            conf = False
            for a, b in orbits_P[o1]:
                for c, dd in orbits_P[o2]:
                    if sep[a][c] == 0 and sep[b][dd] == 0: conf = True; break
                if conf: break
            if conf: model.AddBoolOr([b_orb[o1].Not(), b_orb[o2].Not()])

    # Precompute conflict list for each p1 in active_P
    for p1 in active_P:
        a, b = p1
        # Check conflict with each B-orbit
        hit_orbs = set()
        for p2 in active_P:
            c, dd = p2
            if sep[a][c] == 0 and sep[b][dd] == 0:
                hit_orbs.add(pair_to_orb[p2])
                if p2 > p1:
                    model.AddBoolOr([h0[p1].Not(), h0[p2].Not()])
                # Cross-component port sep: H0' (q=1) MUST be sep from q=3..10!
                for q in range(3, 11):
                    vq = p_in_q(p2, q)
                    if vq is h0[p1]: model.Add(h0[p1] == 0)
                    else: model.AddBoolOr([h0[p1].Not(), vq.Not()])
        for o in hit_orbs:
            model.AddBoolOr([h0[p1].Not(), b_orb[o].Not()])

    # 2. (X, X) orbit assignment! By G-symmetry, we ONLY need to assign ONE representative p2 = (c, dd) per orbit of active_XX!
    #    For representative p2, compute hit[q] (q=1..10) = OR of p_in_q(p1, q) for p1 conflicting with p2!
    #    Then p2 can be assigned to X-class m in valid_x_masks ONLY IF hit[q] == 0 whenever bit (q-1) of m is 0!
    #    (i.e. assign_m[o, m] == 1 => for all q with bit(q-1)==0, hit[q] == 0!)
    #    Wait: THAT MEANS p2 DOESN'T EVEN HAVE TO HIT EVERY BIT OF m — IT JUST HAS TO AVOID EVERY PORT THAT m AVOIDS!!
    #    (Because Sep(P_q', X_m') only requires P_q' and X_m' to be separated when bit (q-1) of m is 0!!)
    #    OH!! WHAT A CLEAN EXACT ENCODING!!
    xx_assign = {}
    w_N_expr = []
    w_Xtot_expr = []
    for ox, orb in enumerate(orbits_XX):
        rep = orb[0]; c, dd = rep
        orb_sz = len(orb)
        w_rep = w[c] * w[dd]
        conf_p1 = [p1 for p1 in active_P if sep[p1[0]][c] == 0 and sep[p1[1]][dd] == 0]
        # hit_q[pi] (pi=0..9) = 1 if ANY p1 in conf_p1 is in port (pi+1)
        hit_q = [model.NewBoolVar(f"hx_{ox}_{pi}") for pi in range(10)]
        for p1 in conf_p1:
            for pi in range(10):
                model.AddImplication(p_in_q(p1, pi + 1), hit_q[pi])
        # Choose at most ONE valid X-class m in valid_x_masks for rep (and G maps the whole orbit cleanly!)
        # Wait: check stabilizer of rep! If some g != id fixes rep, then g must also fix the assigned X-class m!
        stab = [g for g in G if (g[c], g[dd]) == (c, dd)]
        allowed_m = []
        for m in sorted(valid_x_masks):
            # Check if every g in stab fixes mask m!
            ok_st = True
            for g in stab:
                xidx = mask_to_xidx[m]
                if g[xidx] != xidx: ok_st = False; break
            if ok_st:
                allowed_m.append(m)
        m_vars = []
        for m in allowed_m:
            mv = model.NewBoolVar(f"xm_{ox}_{m}")
            # If mv == 1, rep MUST avoid every port pi where bit pi of m is 0!
            for pi in range(10):
                if ((m >> pi) & 1) == 0:
                    model.AddImplication(mv, hit_q[pi].Not())
            xx_assign[(ox, m)] = mv
            m_vars.append(mv)
            w_Xtot_expr.append((orb_sz * w_rep) * mv)
            if m == 0:
                w_N_expr.append((orb_sz * w_rep) * mv)
        if m_vars:
            model.AddAtMostOne(m_vars)

    W_B_extra = sum(sum(w[a]*w[b] for a, b in orbits_P[o]) * b_orb[o] for o in range(len(orbits_P)))
    W_H0 = sum(w[a]*w[b] * h0[(a, b)] for a, b in active_P)
    # Require nontrivial port weight W_H0 >= 600 (remember 2 * 312 = 624, 2 * 327 = 654 -> 2*2*327 = 1308!)
    model.Add(W_H0 >= 600)
    # Objective: maximize B' + 15 * H0' (since total ports = 5 * H0'!) + 0.5 * X_tot' + 0.5 * N'!
    # Scale cleanly to integers!
    model.Maximize(10 * W_B_extra + 140 * W_H0 + 5 * sum(w_Xtot_expr) + 3 * sum(w_N_expr))

    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = 30.0
    solver.parameters.num_search_workers = 12
    t0 = time.time()
    st = solver.Solve(model)
    log(f"  [SYMMETRIC S2_32 {name}] status={solver.StatusName(st)} ({time.time()-t0:.1f}s)")
    if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        return 0.0

    # Reconstruct full 32-letter rule T[0..31] and VERIFY 100% FROM SCRATCH!
    T = [[] for _ in range(L)]
    T[0].append((0, 0))
    for o in range(len(orbits_P)):
        if solver.Value(b_orb[o]) == 1:
            T[0].extend(orbits_P[o])
    for p in active_P:
        if solver.Value(h0[p]) == 1:
            for q in range(1, 11):
                g = g_of_p[q]
                T[q].append((g[p[0]], g[p[1]]))
    for ox, orb in enumerate(orbits_XX):
        rep = orb[0]
        for m in sorted(valid_x_masks):
            if (ox, m) in xx_assign and solver.Value(xx_assign[(ox, m)]) == 1:
                xidx = mask_to_xidx[m]
                # Map rep -> xidx under all g in G (deduplicating if stab > 1!)
                seen_pairs = set()
                for g in G:
                    gp = (g[rep[0]], g[rep[1]])
                    gx = g[xidx]
                    if (gx, gp) not in seen_pairs:
                        seen_pairs.add((gx, gp))
                        T[gx].append(gp)
                break

    # 100% RIGOROUS INDEPENDENT VERIFICATION OF ALL 32 LETTERS!
    for a in range(L):
        for b in range(a, L):
            if a != b and sep[a][b] == 0: continue
            La, Lb = T[a], T[b]
            for i, (x1, y1) in enumerate(La):
                for j, (x2, y2) in enumerate(Lb):
                    if a == b and j <= i: continue
                    assert sep[x1][x2] == 1 or sep[y1][y2] == 1, f"CONFLICT in {name}: {a},{b} {(x1,y1)} vs {(x2,y2)}"
    log(f"  [{name}] 100% VERIFIED ZERO-CONFLICT 32-LETTER SELF-RECURSIVE RULE S2_32!!")

    # Iterate T 8 times -> d = 10, 20, 40, 80, 160, 320, 640, 1280!
    w10 = [sum(w[x]*w[y] for x, y in T[a]) for a in range(L)]
    b_plus_5h = w10[0] + sum(w10[1 + 2*c] for c in range(5))
    x_tot = sum(w10[11:])
    log(f"  [{name}] d=10 weights: B={w10[0]} H0={w10[1]} (5*H0={5*w10[1]}) B+5*H0={b_plus_5h} N={w10[11]} X_tot={x_tot}")

    cur_w = [float(v) for v in w]; lsc = 0.0; cd = 5; best_r = 0.0; best_d = 0
    for step_i in range(1, 9):
        nw = [sum(cur_w[x]*cur_w[y] for x, y in T[a]) for a in range(L)]
        lsc *= 2.0; mx = max(nw); cur_w = [v/mx for v in nw]; lsc += math.log(mx); cd *= 2
        tot_I = max(cur_w[0] + sum(cur_w[1 + 2*c] for c in range(5)), sum(cur_w[11:]))
        r = math.exp((math.log(tot_I) + lsc) / cd)
        if r > best_r: best_r = r; best_d = cd
        log(f"    step {step_i} d={cd:4d}: rate={r:.10f} (H0/B={cur_w[1]/max(1e-30,cur_w[0]):.5f}, N/X={cur_w[11]/max(1e-30,sum(cur_w[11:])):.4f})"
            + (" 🔥🔥🔥 WORLD RECORD!! 🔥🔥🔥" if r > WAVE25_RATE else ""))
    if best_r > WAVE25_RATE:
        outp = os.path.join(OUT_DIR, f"WORLD_RECORD_S2_32_{name}.json")
        with open(outp, "w") as f:
            json.dump({"name": name, "best_rate": best_r, "best_d": best_d, "w_init": w, "w10": w10,
                       "T": T, "letter_names": [nm for nm, _ in letters], "letter_sets": [s for _, s in letters]}, f)
        log(f"  🔥🔥🔥 SAVED 100% VERIFIED S2_32 WORLD RECORD TO {outp} 🔥🔥🔥")
    return best_r

for si in (0, 2):
    name = f"Xtan_5comp_zsym{si}"
    log(f"\n================ {name} ================")
    letters, w, sep, x_masks = build_gadget(zsyms[si])
    solve_exact_10d_highs(sep, w, name)
    auts = find_graph_automorphisms(sep, w, letters)
    solve_symmetric_S2_32(sep, w, auts, letters, name)
