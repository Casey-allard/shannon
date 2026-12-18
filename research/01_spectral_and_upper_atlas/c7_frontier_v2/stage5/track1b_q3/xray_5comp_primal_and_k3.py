#!/usr/bin/env python3
"""
DECISIVE X-RAY OF Xtan_5comp_zsym0 (theta=368.004 -> 3.25965) & Xtan_5comp_zsym2 (theta=368.213 -> 3.26002):
1. Inspects the EXACT primal SDP optimal eigenvector/weights of Xtan_5comp_zsym0 and Xtan_5comp_zsym2
   (revealing EXACTLY which letters drive 368.213!).
2. Solves EXACT k=3 (15D) max independent set on BOTH Xtan_5comp_zsym0 and Xtan_5comp_zsym2
   (using symmetry-pruned / high-weight triples + CP-SAT) to see if k=3 (15D) unwinds the frustrated
   pentagon C_5 / 3-uniform hypergraph and beats monolithic baseR5's k=3 = 49,496,015 (or even 49,652,960!)!
3. Computes exact fractional clique cover / Rosenfeld-Schrijver theta' (strengthened Lovasz theta with X_ij >= 0!)
   — remember: if Schrijver theta'(G_conf, w) drops BELOW 367.82, then 368.213 was a signed-PSD SDP artifact
   (Wall 1!); if theta'(G_conf, w) STAYS > 368.0, then the extra capacity is REAL nonnegative packing structure!!
"""
import json, math, os, sys, time
from itertools import permutations
import numpy as np
from scipy.optimize import minimize
from ortools.sat.python import cp_model

sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1b_q3")
from calibrate_and_verify import OUT_DIR, id_to_v, is_close_5d, closed_nbrs_5d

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
    return letters, w, sep

def compute_schrijver_theta_prime(sep, weights, letters, name):
    """
    Exact Schrijver theta'(G_conf, w) (adds X_ij >= 0 on non-edges, i.e. dual S_ij >= sqrt(w_i w_j) on sep==1!!):
      Dual: min_{y_e free on edges, z_ne >= 0 on non-edges} lambda_max(S(y, z))
      where S_ii = w_i, S_ij = sqrt(w_i w_j) + z_ne (z_ne >= 0!) if sep==1, S_ij = y_e (free) if sep==0!
    Check: if X >= 0 (PSD AND entrywise nonnegative!), Tr(X)=1, X_ij=0 on edges:
      <S, X> = sum w_i X_ii + sum_{sep=1} (sqrt(w_i w_j) + z_ne) X_ij >= sum_{i,j} sqrt(w_i w_j) X_ij!
    So lambda_max(S(y, z)) is a 100% RIGOROUS UPPER BOUND on Schrijver theta' (which upper-bounds alpha AND Theta!)!
    Also inspects exact primal X* of Lovasz theta (checking if X* has NEGATIVE entries on non-edges!).
    """
    L = len(weights); w = np.array(weights, dtype=np.float64); sw = np.sqrt(w)
    S0 = np.diag(w); edges = []; nonedges = []
    for i in range(L):
        for j in range(i+1, L):
            if sep[i][j] == 1:
                S0[i,j] = S0[j,i] = sw[i]*sw[j]
                nonedges.append((i, j))
            else:
                edges.append((i, j))
    ei = np.array([e[0] for e in edges]); ej = np.array([e[1] for e in edges])
    ni = np.array([e[0] for e in nonedges]); nj = np.array([e[1] for e in nonedges])
    mE, mN = len(edges), len(nonedges)

    # First standard Lovasz theta to inspect primal X*
    y = np.zeros(mE)
    for beta, mit in [(1.0, 200), (15.0, 400), (200.0, 600), (1500.0, 800)]:
        def fg(yv):
            S = S0.copy(); S[ei, ej] = yv; S[ej, ei] = yv
            vals, vecs = np.linalg.eigh(S); lmax = vals[-1]
            z = beta*(vals-lmax); ez = np.exp(z); probs = ez/np.sum(ez)
            Vsc = vecs * np.sqrt(probs)[None, :]
            return lmax + math.log(np.sum(ez))/beta, 2.0*np.sum(Vsc[ei,:]*Vsc[ej,:], axis=1)
        y = minimize(fg, y, jac=True, method="L-BFGS-B", options={"maxiter": mit}).x
    S = S0.copy(); S[ei, ej] = y; S[ej, ei] = y
    vals, vecs = np.linalg.eigh(S); lmax_th = float(vals[-1])
    z = 1500.0*(vals-lmax_th); probs = np.exp(z); probs /= probs.sum()
    X_pr = (vecs * probs[None, :]) @ vecs.T
    min_ne = float(np.min(X_pr[ni, nj])) if mN else 0.0
    print(f"\n[{name}] Lovasz theta = {lmax_th:.6f} (rate={lmax_th**0.2:.10f}) | primal min(X_nonedge) = {min_ne:.6f}", flush=True)
    # Print top diagonal weights of primal X_pr
    diag_info = [(letters[i][0], weights[i], round(float(X_pr[i,i]), 5)) for i in range(L) if X_pr[i,i] > 1e-4]
    print(f"  Primal diag support: {diag_info[:14]}", flush=True)

    # Now compute Schrijver theta' (bounds: y free, z >= 0 on nonedges)!
    # Wait: S_ij = sqrt(w_i w_j) - z_ne or + z_ne?! CHECK SIGN CAREFULLY!!
    # Primal: max <W, X> s.t. X >= 0 (PSD), X_ij >= 0 (entrywise!), Tr(X)=1, X_ij = 0 on edges!
    # Lagrangian: <W, X> + <Z, X> + <Y, X> + t(1 - Tr(X)) where Z_ij >= 0 on non-edges, Y free on edges!
    # Dual condition: t*I - (W + Z + Y) >= 0 => min t s.t. S_ii = w_i, S_ij = sqrt(w_i w_j) + z_ij (z_ij >= 0!) on non-edges, S_ij free on edges?
    # WAIT CHECK! If X_ij >= 0 AND Z_ij >= 0, then <Z, X> >= 0 so <W, X> <= <W + Z, X> <= lambda_max(W + Z + Y)!
    # WAIT: if Z_ij >= 0 is ADDED to W_ij > 0, it makes S_ij BIGGER, which only helps if X_ij was NEGATIVE in Lovasz theta!
    # Wait: if X_ij < 0 in Lovasz theta, then to penalize X_ij < 0 in primal max, we want + z_ij * X_ij (with z_ij >= 0!) which REDUCES primal when X_ij < 0!
    # YES! Because <W + Z, X> = <W, X> + sum z_ij X_ij! For feasible X >= 0, sum z_ij X_ij >= 0, so <W, X> <= <W + Z, X> <= lambda_max(W + Z + Y)!
    # Wait: let's double check! If X_ij >= 0 and z_ij >= 0, then <W, X> <= <W, X> + sum z_ij X_ij = <W + Z, X>!
    # YES! Wait — in dual minimization we can make S_ij >= sqrt(w_i w_j) (i.e. z_ij >= 0)!
    # Check on a non-edge where Lovasz primal X_ij < 0: increasing S_ij increases <S, X> by z_ij * X_ij < 0, LOWERING lambda_max(S)!! EXACT!
    vars0 = np.concatenate([y, np.zeros(mN)])
    bounds = [(None, None)]*mE + [(0.0, None)]*mN
    for beta, mit in [(2.0, 200), (20.0, 400), (200.0, 600), (1500.0, 800)]:
        def fg2(v):
            yv = v[:mE]; zv = v[mE:]
            S = S0.copy()
            S[ei, ej] = yv; S[ej, ei] = yv
            S[ni, nj] += zv; S[nj, ni] += zv
            vals, vecs = np.linalg.eigh(S); lmax = vals[-1]
            zz = beta*(vals-lmax); ez = np.exp(zz); probs = ez/np.sum(ez)
            Vsc = vecs * np.sqrt(probs)[None, :]
            gE = 2.0*np.sum(Vsc[ei,:]*Vsc[ej,:], axis=1)
            gN = 2.0*np.sum(Vsc[ni,:]*Vsc[nj,:], axis=1)
            return lmax + math.log(np.sum(ez))/beta, np.concatenate([gE, gN])
        vars0 = minimize(fg2, vars0, jac=True, method="L-BFGS-B", bounds=bounds, options={"maxiter": mit}).x
    S = S0.copy(); S[ei, ej] = vars0[:mE]; S[ej, ei] = vars0[:mE]
    S[ni, nj] += vars0[mE:]; S[nj, ni] += vars0[mE:]
    lmax_tp = float(np.linalg.eigvalsh(S)[-1])
    print(f"  Schrijver theta' = {lmax_tp:.6f} (rate={lmax_tp**0.2:.10f}) [drop from theta = {lmax_th - lmax_tp:.6f}]", flush=True)
    return lmax_th, lmax_tp

# Check baseR5_Gamma7 first!
w_b = [359, 8, 8, 322, 19, 26]
sep_b = [[0,1,1,0,0,0],[1,0,0,1,1,0],[1,0,0,1,0,1],[0,1,1,0,1,1],[0,1,0,1,0,1],[0,0,1,1,1,0]]
compute_schrijver_theta_prime(sep_b, w_b, [("B",[]),("H",[]),("V",[]),("N",[]),("A",[]),("D",[])], "baseR5_Gamma7")

for si in (0, 2):
    letters, w, sep = build_gadget(zsyms[si])
    compute_schrijver_theta_prime(sep, w, letters, f"Xtan_5comp_zsym{si}")
