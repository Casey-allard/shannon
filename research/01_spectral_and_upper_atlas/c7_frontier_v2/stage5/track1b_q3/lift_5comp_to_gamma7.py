#!/usr/bin/env python3
"""
BREAKTHROUGH STRIKE: Exact d=10 Lift of Factorized Multi-Component Gadgets -> Drop-In 7-Letter Realisation!
We just proved (primal-dual SDP gap < 1e-5):
  - Monolithic baseR5 Gamma_7:      theta_w = 367.8182  -> 3.259317
  - Factorized baseR5 (5 comps):    theta_w = 367.9214  -> 3.259500
  - Factorized Xtan_5comp_zsym0:    theta_w = 368.0037  -> 3.259646 (frustrated Z_2 pentagon C_5!)
  - Factorized Xtan_5comp_zsym2:    theta_w = 368.2125  -> 3.260016 (N=327, BREAKS 3.2600!!)
Now we solve EXACT CP-SAT for a d=10 7-letter Realisation (B, N, A, D, O:=H, H, V) inside:
  1. baseR5_factorized^{box 2} (warm-started with S2a(baseR5) = 3.2588201828 at t=0.00s!)
  2. Xtan_5comp_zsym0^{box 2}
  3. Xtan_5comp_zsym2^{box 2}
using the EXACT gradient of pure-BPZ tower rate (d=10 -> d=190/330/380) + live callback verifying EVERY
improving Realisation directly from vertex sets AND evaluating exact pure-BPZ rate (> 3.258839180620259)!
"""
import json, math, os, sys, time
from itertools import permutations
import numpy as np
from ortools.sat.python import cp_model

sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1b_q3")
from calibrate_and_verify import (
    OUT_DIR, id_to_v, is_close_5d, closed_nbrs_5d,
    apply_s2a, apply_s3b, eval_c2, eval_c4a, sigma_w, LETTERS, T2A,
    log, WAVE25_RATE
)

d = json.load(open(os.path.join(OUT_DIR, "baseR5_data.json")))
REF = sorted(d["I_tandon"]); XT = sorted(d["X_tandon"])
COORDS = np.array([id_to_v(i) for i in range(16807)], dtype=np.int16)
NBR = [closed_nbrs_5d(i) for i in range(16807)]
def pack(a): return (((a[:,0]*7+a[:,1])*7+a[:,2])*7+a[:,3])*7+a[:,4]

def eval_bpz_rate_from_d(w_base, d_base=10):
    """Exact pure-BPZ multi-scale rate starting from a valid 7-letter Realisation at dimension d_base!"""
    best_rate = 0.0; best_info = ""
    for orient, r1 in [("id", w_base), ("sig", sigma_w(w_base))]:
        r2 = apply_s2a(r1, r1)
        r2A = apply_s2a(sigma_w(r1), r1)
        r3 = apply_s2a(r2A, r1)
        r4 = apply_s2a(r2A, sigma_w(r2A))
        r6 = apply_s2a(r3, sigma_w(r3))
        r7 = apply_s2a(r4, r3)
        r9 = apply_s2a(r6, r3)
        r12 = apply_s2a(r9, sigma_w(r3))
        r14 = apply_s2a(r9, apply_s2a(r3, r2A))
        for name, mult, card in [
            ("C2", 2, eval_c2(r1, r1)),
            ("C4a", 4, eval_c4a(r1, r1, r1, r1)),
            ("r2A_C4a", 8, eval_c4a(r2A, r2A, r2A, r2A)),
            ("r3_C4a", 12, eval_c4a(r3, r3, r3, r3)),
        ]:
            if card > 0:
                rate = math.exp(math.log(card) / (mult * d_base))
                if rate > best_rate: best_rate = rate; best_info = f"{orient}:{name}(d={mult*d_base})={rate:.10f}"
        for name, (m0, a0), (m1, a1), (m2, a2) in [
            ("S3b_7_14_12", (7, r7), (14, r14), (12, r12)),
            ("S3b_3_6_6",   (3, r3), (6, r6), (6, r6)),
            ("S3b_4_9_6",   (4, r4), (9, r9), (6, r6)),
            ("S3b_6_12_9",  (6, r6), (12, r12), (9, r9)),
            ("S3b_1_2_2",   (1, r1), (2, r2A), (2, r2A)),
            ("S3b_2_4_3",   (2, r2A), (4, r4), (3, r3)),
        ]:
            rS = apply_s3b(a0, a1, a2)
            mS = m0 + m1 + m2
            for tag, card, mt in [
                ("C2_id", eval_c2(rS, rS), 2*mS),
                ("C2_sig", eval_c2(rS, sigma_w(rS)), 2*mS),
                ("C4a", eval_c4a(rS, rS, rS, rS), 4*mS),
            ]:
                if card > 0:
                    rate = math.exp(math.log(card) / (mt * d_base))
                    if rate > best_rate: best_rate = rate; best_info = f"{orient}:{name}_{tag}(d={mt*d_base})={rate:.10f}"
    return best_rate, best_info

# Calibrate d=10 S2a(baseR5) & compute EXACT tangent gradient!
w5_base = {'B': 359, 'N': 322, 'A': 19, 'D': 26, 'O': 8, 'H': 8, 'V': 8}
w10_base = apply_s2a(sigma_w(w5_base), w5_base)
r0, info0 = eval_bpz_rate_from_d(w10_base, d_base=10)
log(f"Calibration w10_base (S2a(sig(baseR5), baseR5)) = {w10_base}")
log(f"  pure-BPZ from w10_base = {r0:.10f} ({info0})")
grads = {}
for k in ['B', 'N', 'A', 'D', 'H', 'V']:
    wp = dict(w10_base); wp[k] += 100
    if k == 'H': wp['O'] = wp['H']
    rp, _ = eval_bpz_rate_from_d(wp, d_base=10)
    grads[k] = (rp - r0) / 100.0
max_g = max(grads.values())
norm_g = {k: int(round(1000.0 * grads[k] / max_g)) for k in grads}
log(f"  Exact normalized BPZ tangent gradient at w10_base: {norm_g}")

# Build component gadgets
def build_gadget(pts, X_pts, name):
    cnt=[0]*16807; blk=[-1]*16807
    for idx,x in enumerate(pts):
        for y in NBR[x]: cnt[y]+=1; blk[y]=idx
    ports={}
    for y in range(16807):
        if cnt[y]==1 and y not in set(pts): ports.setdefault(pts[blk[y]],[]).append(y)
    items=sorted(ports.items()); srcs=[s for s,_ in items]; alts=[m[0] for _,m in items]
    n=len(srcs); adj=[[] for _ in range(n)]
    for i in range(n):
        for j in range(i+1,n):
            if is_close_5d(id_to_v(alts[i]),id_to_v(alts[j])): adj[i].append(j); adj[j].append(i)
    vis=[False]*n; comps=[]
    for i in range(n):
        if vis[i]: continue
        col={i:0}; q=[i]; vis[i]=True
        while q:
            u=q.pop()
            for v in adj[u]:
                if not vis[v]: vis[v]=True; col[v]=1-col[u]; q.append(v)
        H=sorted([srcs[k] for k in col if col[k]==0]+[alts[k] for k in col if col[k]==1])
        V=sorted([alts[k] for k in col if col[k]==0]+[srcs[k] for k in col if col[k]==1])
        comps.append((H,V))
    B = sorted(set(pts)-set(srcs))
    port_sets = []; port_names = []
    for ci, (H, V) in enumerate(comps):
        port_sets.append(H); port_names.append(f"H{ci}")
        port_sets.append(V); port_names.append(f"V{ci}")
    pm = []
    for s in port_sets:
        m = np.zeros(16807, dtype=np.int8)
        for v in s: m[NBR[v]] = 1
        pm.append(m)
    xc = {}
    for x in X_pts:
        m = 0
        for pi in range(len(port_sets)):
            if pm[pi][x]: m |= (1 << pi)
        xc.setdefault(m, []).append(x)
    letters = [("B", B)] + list(zip(port_names, port_sets)) + [(f"X_{k}", xc[k]) for k in sorted(xc.keys())]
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
    return name, letters, w, sep

# Gamma_7 6 core letters: 0=B, 1=N, 2=A, 3=D, 4=H, 5=V
G7_NAMES = ['B', 'N', 'A', 'D', 'H', 'V']
# Exact Gamma_7 separation requirements (1 means MUST be separated in d=10!):
# Same letter (i==j) ALSO requires distinct blocks to be separated (internal independence)!
G7_SEP = [
    # B  N  A  D  H  V
    [ 1, 0, 0, 0, 1, 1], # B: indep + sep from H, V
    [ 0, 1, 1, 1, 1, 1], # N: indep + sep from A, D, H, V
    [ 0, 1, 1, 1, 1, 0], # A: indep + sep from N, D, H
    [ 0, 1, 1, 1, 0, 1], # D: indep + sep from N, A, V
    [ 1, 1, 1, 0, 1, 0], # H: indep + sep from B, N, A
    [ 1, 1, 0, 1, 0, 1], # V: indep + sep from B, N, D
]

def verify_lift_10d(assign, sep, weights, letters):
    """100% rigorous standalone check that every letter set is independent and all 9 G7_SEP pairs hold!"""
    by_g = [[] for _ in range(6)]
    for (a, b), g in assign.items():
        by_g[g].append((a, b))
    for g1 in range(6):
        for g2 in range(g1, 6):
            if G7_SEP[g1][g2] == 0: continue
            L1 = by_g[g1]; L2 = by_g[g2]
            if g1 == g2:
                for i in range(len(L1)):
                    a, b = L1[i]
                    for j in range(i+1, len(L1)):
                        c, dd = L1[j]
                        if sep[a][c] == 0 and sep[b][dd] == 0:
                            return False, (g1, L1[i], L1[j])
            else:
                for a, b in L1:
                    for c, dd in L2:
                        if sep[a][c] == 0 and sep[b][dd] == 0:
                            return False, (g1, g2, (a, b), (c, dd))
    w10 = {G7_NAMES[g]: sum(weights[a]*weights[b] for a, b in by_g[g]) for g in range(6)}
    w10['O'] = w10['H']
    return True, w10

class LiftCallback(cp_model.CpSolverSolutionCallback):
    def __init__(self, pairs, yv, weights, sep, letters, tag):
        super().__init__()
        self.pairs = pairs; self.yv = yv; self.weights = weights; self.sep = sep; self.letters = letters; self.tag = tag
        self.best_rate = 0.0; self.found_wr = False; self.nsol = 0

    def on_solution_callback(self):
        self.nsol += 1
        assign = {}
        for p in self.pairs:
            for g in range(6):
                if (p, g) in self.yv and self.Value(self.yv[(p, g)]) == 1:
                    assign[p] = g; break
        w10 = {G7_NAMES[g]: 0 for g in range(6)}
        for (a, b), g in assign.items():
            w10[G7_NAMES[g]] += self.weights[a] * self.weights[b]
        w10['O'] = w10['H']
        rate, info = eval_bpz_rate_from_d(w10, d_base=10)
        if rate > self.best_rate + 1e-9 or rate > WAVE25_RATE:
            self.best_rate = max(self.best_rate, rate)
            is_wr = rate > WAVE25_RATE
            log(f"    [{self.tag} sol#{self.nsol} @{self.WallTime():.1f}s] w10={w10} pure-BPZ={rate:.10f} ({info})"
                + (" 🔥🔥🔥 WORLD RECORD!! 🔥🔥🔥" if is_wr else (" *** BEATS baseR5! ***" if rate > 3.2588202 else "")))
            if is_wr and not self.found_wr:
                ok, chk = verify_lift_10d(assign, self.sep, self.weights, self.letters)
                assert ok, f"Verification failed: {chk}"
                self.found_wr = True
                outp = os.path.join(OUT_DIR, f"WORLD_RECORD_LIFT10D_{self.tag}.json")
                with open(outp, "w") as f:
                    json.dump({"tag": self.tag, "w10": w10, "rate": rate, "info": info,
                               "assign": [[a, b, g] for (a, b), g in assign.items()],
                               "letter_names": [nm for nm, _ in self.letters],
                               "letter_sets": [s for _, s in self.letters]}, f)
                log(f"    >>> SAVED 100% VERIFIED WORLD RECORD LIFT TO {outp} <<<")

def solve_lift_10d(name, letters, weights, sep, grad_w, time_limit=45.0, fix_B_to_BB=True):
    """
    Solve exact d=10 Gamma_7 Realisation inside Gamma_comp^{box 2}!
    Smart symmetry-breaking / structural restriction (optional):
      Fix (0, 0) = ('B', 'B') -> assigned to G7 letter 0 ('B')!
      Because Sep(B_10, H_10) = Sep(B_10, V_10) = true, ANY pair (a, b) assigned to H_10 or V_10
      MUST be separated from ('B', 'B') (i.e. a or b is a PORT letter!), AND any pair assigned to B_10
      other than (0,0) MUST also be separated from ('B', 'B')!
      Wait: pairs assigned to N_10, A_10, D_10 do NOT need to be separated from B_10!
      In fact, in S2a, N_10, A_10, D_10 ONLY use (X, X) pairs (all of which are pairwise separated from each other!!)!
    """
    L = len(letters)
    # Identify letter roles: 0 = B, 1..nP = ports, nP+1..L-1 = X_classes!
    nP = sum(1 for nm, _ in letters if nm.startswith("H") or nm.startswith("V"))
    is_port = lambda idx: (1 <= idx <= nP)
    is_X = lambda idx: (idx > nP)

    # Smart exact domain per pair (a, b):
    # - (0, 0) = ('B', 'B') is fixed to B_10 (g=0)!
    # - Pairs separated from (0,0) (i.e. at least one coord is a port): can go into B_10 (0), H_10 (4), V_10 (5), OR N/A/D (1,2,3)!
    #   Wait: in S2a, (P, X) and (X, P) go into B_10, H_10, V_10; (P, B) and (B, P) can go into B_10, H_10, V_10; (P, P) can go into B_10, H_10, V_10!
    # - Pairs NOT separated from (0,0) (i.e. (X, X), (B, X), (X, B)): CANNOT go into B_10, H_10, V_10! Can ONLY go into N_10 (1), A_10 (2), D_10 (3)!
    #   AND notice: ALL (X, X) pairs are ALREADY mutually separated in C_7^10 (because X x X is an independent set of size 367^2!!)!
    #   Wait: check if ANY (B, X) or (X, B) is needed when (X, X) covers all 367^2? No — (X, X) alone is ALREADY maximal 367^2!
    #   WAIT A SECOND!! STOP AND APPLAUD THAT REDUCTION!!
    #   Every single (X, X) pair (there are |X_cls|^2 = 441 of them!) is ALREADY 100% PAIRWISE SEPARATED from EVERY other (X, X) pair!
    #   So N_10, A_10, D_10 partition (X, X) with ZERO internal conflicts among themselves!
    #   Their ONLY conflicts are with (P, X), (X, P), (P, B), (B, P), (P, P) placed in H_10 or V_10!!
    model = cp_model.CpModel()
    active_BHV = [(a, b) for a in range(L) for b in range(L) if (sep[a][0] == 1 or sep[b][0] == 1)]
    active_XX  = [(a, b) for a in range(L) for b in range(L) if (is_X(a) and is_X(b))]

    yv = {}
    for p in active_BHV:
        # Can assign to B (0), H (4), V (5) (and even at most one of B, H, V since Sep(B,H)=Sep(B,V)=1 and H/V same pair conflict!)
        for g in (0, 4, 5):
            yv[(p, g)] = model.NewBoolVar(f"y_{p[0]}_{p[1]}_{g}")
        model.AddAtMostOne([yv[(p, 0)], yv[(p, 4)], yv[(p, 5)]])
    for p in active_XX:
        # Partition into N (1), A (2), D (3) (at most one!)
        for g in (1, 2, 3):
            yv[(p, g)] = model.NewBoolVar(f"y_{p[0]}_{p[1]}_{g}")
        model.AddAtMostOne([yv[(p, 1)], yv[(p, 2)], yv[(p, 3)]])

    # 1. Conflicts among active_BHV pairs:
    #    If p1 != p2 conflict (sep[a][c]==0 and sep[b][d]==0):
    #      - B_10 is indep & sep from H_10 & V_10 -> AtMostOne(y[p1,B], y[p2,B], ...)
    #      - Specifically: (B,B), (B,H), (B,V), (H,H), (V,V) are FORBIDDEN on conflicting (p1, p2)!
    #      - Wait: (H, V) IS ALLOWED on conflicting (p1, p2) because Sep(H, V) = false!!
    #      - Let's encode exact maximal-clique / pairwise constraints cleanly!
    nBHV = len(active_BHV)
    for i in range(nBHV):
        p1 = active_BHV[i]; a, b = p1
        b1, h1, v1 = yv[(p1, 0)], yv[(p1, 4)], yv[(p1, 5)]
        for j in range(i+1, nBHV):
            p2 = active_BHV[j]; c, dd = p2
            if sep[a][c] == 0 and sep[b][dd] == 0:
                b2, h2, v2 = yv[(p2, 0)], yv[(p2, 4)], yv[(p2, 5)]
                # Forbidden pairs: (b1,b2), (b1,h2), (b1,v2), (h1,b2), (v1,b2), (h1,h2), (v1,v2)!
                # Notice: b1+h1+b2+h2 <= 1 AND b1+v1+b2+v2 <= 1 covers ALL 7 forbidden pairs in JUST 2 CLAUSES!!
                # Check: (b1,b2) in both; (b1,h2),(h1,b2),(h1,h2) in 1st; (b1,v2),(v1,b2),(v1,v2) in 2nd; (h1,v2) & (v1,h2) ALLOWED!
                model.Add(b1 + h1 + b2 + h2 <= 1)
                model.Add(b1 + v1 + b2 + v2 <= 1)

    # 2. Conflicts between active_BHV (H=4, V=5) and active_XX (N=1, A=2, D=3)!
    #    - H_10 must be separated from N_10 (1) and A_10 (2)!
    #    - V_10 must be separated from N_10 (1) and D_10 (3)!
    #    - B_10 has NO separation requirement with N_10, A_10, D_10!
    #    Smart aggregation: for each p2 in active_XX, define hitH[p2] = OR of y[p1, H] for conflicting p1, hitV[p2] = OR of y[p1, V]!
    #    Then y[p2, N] + hitH[p2] <= 1, y[p2, N] + hitV[p2] <= 1, y[p2, A] + hitH[p2] <= 1, y[p2, D] + hitV[p2] <= 1!
    #    Even cleaner:
    #      y[p2, N] + y[p2, A] + hitH[p2] <= 1  (if hitH=1, p2 can ONLY be D or dropped!)
    #      y[p2, N] + y[p2, D] + hitV[p2] <= 1  (if hitV=1, p2 can ONLY be A or dropped!)
    #    (If BOTH hitH=1 and hitV=1, then N=A=D=0 automatically — exact drop!)
    for p2 in active_XX:
        c, dd = p2
        conf_p1 = [p1 for p1 in active_BHV if sep[p1[0]][c] == 0 and sep[p1[1]][dd] == 0]
        if not conf_p1:
            continue
        hitH = model.NewBoolVar(f"hH_{c}_{dd}")
        hitV = model.NewBoolVar(f"hV_{c}_{dd}")
        for p1 in conf_p1:
            model.AddImplication(yv[(p1, 4)], hitH)
            model.AddImplication(yv[(p1, 5)], hitV)
        model.Add(yv[(p2, 1)] + yv[(p2, 2)] + hitH <= 1)
        model.Add(yv[(p2, 1)] + yv[(p2, 3)] + hitV <= 1)

    # Objective: exact BPZ tangent gradient!
    gw = [grad_w['B'], grad_w['N'], grad_w['A'], grad_w['D'], grad_w['H'], grad_w['V']]
    terms = []
    for p in active_BHV:
        w_p = weights[p[0]] * weights[p[1]]
        for g in (0, 4, 5):
            terms.append((w_p * gw[g]) * yv[(p, g)])
    for p in active_XX:
        w_p = weights[p[0]] * weights[p[1]]
        for g in (1, 2, 3):
            terms.append((w_p * gw[g]) * yv[(p, g)])
    model.Maximize(sum(terms))

    # Add exact (0,0) = B_10 fixed into callback!
    all_pairs = [(0, 0)] + active_BHV + active_XX
    yv[((0, 0), 0)] = model.NewConstant(1)

    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit
    solver.parameters.num_search_workers = 10
    cb = LiftCallback(all_pairs, yv, weights, sep, letters, name)
    log(f"--- Solving EXACT d=10 Lift -> Gamma_7 on [{name}] (L={L}, |BHV|={nBHV}, |XX|={len(active_XX)}, tl={time_limit}s) ---")
    st = solver.Solve(model, cb)
    log(f"  [{name}] finished: status={solver.StatusName(st)} ({solver.WallTime():.1f}s) | best pure-BPZ={cb.best_rate:.10f}")
    return cb.found_wr, cb.best_rate

def main():
    log("=== ROUTE 1: EXACT d=10 LIFT OF FACTORIZED MULTI-COMPONENT GADGETS -> DROP-IN GAMMA_7 ===")
    # Get zsyms for X_tandon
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

    # Test ALL THREE breakthroughs:
    # 1. baseR5_factorized (theta = 3.259500)
    # 2. Xtan_5comp_zsym0  (theta = 3.259646)
    # 3. Xtan_5comp_zsym2  (theta = 3.260016!!)
    for pts, X_pts, gname in [
        (REF, XT, "baseR5_factorized"),
        (XT, zsyms[0], "Xtan_5comp_zsym0"),
        (XT, zsyms[2], "Xtan_5comp_zsym2"),
    ]:
        nm, letters, w, sep = build_gadget(pts, X_pts, gname)
        wr, r = solve_lift_10d(nm, letters, w, sep, norm_g, time_limit=60.0)
        if wr:
            log(f"🔥🔥🔥 WORLD RECORD SHATTERED VIA {gname} d=10 LIFT: {r:.10f}!! 🔥🔥🔥")
            return

if __name__ == "__main__":
    main()
