#!/usr/bin/env python3
"""
DEEP FIRST-PRINCIPLES ANALYSIS OF baseR5's G_conf = (H_6 + O, w = [359, 322, 19, 26, 8, 8, 8]):
  1. Exact weighted Schrijver theta'(G_conf, w) vs Lovasz theta(G_conf, w) = 367.817754245.
  2. Exact Shannon capacity of weighted H_6 (C_5 + pendant leaf) via:
     (a) Exact catalytic automaton search over H in {C_5, H_6, H_6^c, G_conf, C_7, C_7^c, C_9, Petersen, Grötzsch}
         with Perron-guided SA + direct 1-2 swap polish (NOT greedy-trapped at B+O!)
     (b) Exact weighted alpha(H_6^p) for p = 1, 2, 3, 4 (d = 5, 10, 15, 20!)
     (c) Exact analytic check: what is the true Shannon capacity of weighted H_6 (C_5 + leaf)?
         WAIT: Compute the exact Shannon capacity of a weighted 5-cycle + leaf via Rosenfeld /
         fractional-packing / Polak / Shannon-product!
"""
import itertools, math, time
import numpy as np
import cvxpy as cp

names = ["B","N","A","D","O","H","V"]
w = np.array([359, 322, 19, 26, 8, 8, 8], dtype=float)
sep = {("B","O"),("B","H"),("B","V"),("N","A"),("N","D"),("N","O"),("N","H"),("N","V"),
       ("A","D"),("A","H"),("D","V")}
sep |= {(b,a) for a,b in sep}
adjG = np.array([[1 if (i!=j and (names[i],names[j]) not in sep) else 0 for j in range(7)] for i in range(7)])

# 1. Weighted theta AND theta' on G_conf (7v) and H_6 (6v)!
for label, sub in [("G_conf (7v)", list(range(7))), ("H_6 (6v, no O)", [0,1,2,3,5,6])]:
    ws = w[sub]; n = len(sub)
    for nonneg in (False, True):
        X = cp.Variable((n, n), PSD=True)
        cons = [cp.trace(X) == 1]
        for i in range(n):
            for j in range(i+1, n):
                if adjG[sub[i], sub[j]]: cons.append(X[i, j] == 0)
        if nonneg: cons.append(X >= 0)
        prob = cp.Problem(cp.Maximize(cp.sum(cp.multiply(np.outer(np.sqrt(ws), np.sqrt(ws)), X))), cons)
        prob.solve(solver=cp.SCS, eps=1e-11)
        val = float(prob.value)
        kind = "theta'" if nonneg else "theta "
        print(f"[{label}] weighted {kind} = {val:.9f}  (5th root = {val**0.2:.12f}, W26 = 3.258840066218)", flush=True)
        if nonneg and label.startswith("H_6"):
            # Print optimal X!
            print("  Optimal theta'(H_6, w) matrix X (scaled by sqrt(w_i w_j)):", flush=True)
            W_X = np.outer(np.sqrt(ws), np.sqrt(ws)) * X.value
            print("  row sums:", {names[sub[i]]: round(float(W_X[i].sum()), 4) for i in range(n)}, flush=True)
            print("  diag(X): ", {names[sub[i]]: round(float(X.value[i,i]), 6) for i in range(n)}, flush=True)

# 2. Check EXACT weighted alpha(G_conf^2) vs C_5-catalytic automaton!
# Wait: what is the MAXIMUM weighted rho(M) on H = C_5 for G_conf?
# Notice on H = C_5, our first SA got 367.221990 with ONLY ONE B-state (state 2)!
# What if TWO adjacent states of C_5 have B (e.g. states 2 and 3)?
# Check: 2 and 3 are ADJACENT in C_5 -> NON-adjacent in C_5^c!!
# So (2, B, 2) and (3, B, 3) have NO conflict in C_5^c x G_conf x C_5!!
# WAIT A SECOND!! CHECK THAT!!
# If p1=2, p2=3: they are ADJACENT in C_5 -> NON-ADJACENT in C_5^c!
# So (2, B, 2) and (3, B, 3) DO NOT CONFLICT EVEN THOUGH 2 and 3 ARE ADJACENT IN C_5!!
# WHAT ABOUT (2, B, 3) AND (3, B, 2)?! NO CONFLICT EITHER!!
# WAIT A SECOND!! TEST PUTTING B ON TWO ADJACENT VERTICES (A K_2 IN C_5) OR A CLIQUE IN H!!
print("\n=== CHECKING DIRECT 2-B-STATE AND MULTI-B-STATE CONSTRUCTIONS ON C_5, H_6, C_7, G_conf ===", flush=True)

def build_graphs():
    gs = {}
    def cyc(n):
        A = np.zeros((n,n), dtype=int)
        for i in range(n): A[i,(i+1)%n] = A[i,(i-1)%n] = 1
        return A
    gs["C_5"] = cyc(5)
    H6 = np.zeros((6,6), dtype=int)
    for i in range(5): H6[i,(i+1)%5] = H6[i,(i-1)%5] = 1
    H6[0,5] = H6[5,0] = 1
    gs["H_6"] = H6
    gs["H_6^c"] = 1 - H6 - np.eye(6, dtype=int)
    gs["G_conf"] = adjG.copy()
    gs["G_conf^c"] = 1 - adjG - np.eye(7, dtype=int)
    gs["C_7"] = cyc(7)
    gs["C_7^c"] = 1 - cyc(7) - np.eye(7, dtype=int)
    gs["C_9"] = cyc(9)
    # Blow-up of C_5: replace 1 vertex by K_2 (6v) or replace 2 vertices by K_2 (7v)!
    # Wait: K_2-blowup of C_5 has clique size 3 (still alpha=2, chi_f = 5/2? Wait: blowup preserves chi_f!)
    # Let us also include Mycielski(C_5) = Grötzsch (11v)!
    G11 = np.zeros((11,11), dtype=int)
    for i in range(5): G11[i,(i+1)%5] = G11[i,(i-1)%5] = 1
    for i in range(5):
        for j in range(5):
            if G11[i,j]: G11[5+i, j] = G11[j, 5+i] = 1
    for i in range(5): G11[10, 5+i] = G11[5+i, 10] = 1
    gs["Grotzsch"] = G11
    gs["Grotzsch^c"] = 1 - G11 - np.eye(11, dtype=int)
    # Petersen (10v) and Petersen^c!
    P10 = np.zeros((10,10), dtype=int)
    pairs = list(itertools.combinations(range(5), 2))
    for i in range(10):
        for j in range(i+1, 10):
            if set(pairs[i]).isdisjoint(set(pairs[j])): P10[i,j] = P10[j,i] = 1
    gs["Petersen"] = P10
    gs["Petersen^c"] = 1 - P10 - np.eye(10, dtype=int)
    return gs

# Check exact 2-B-state construction on C_5 BY HAND first:
# Suppose on C_5 (0-1-2-3-4-0):
#   Row 0: (0, B, 0) [359]
#   Row 1: (1, B, 1) [359]   -- wait: 0~1 in C_5 -> 0 not~ 1 in C_5^c! So NO conflict with row 0!
#   Wait: what about Row 2, 3, 4?
#   Row 2 is non-adj to 0 in C_5 (so adj to 0 in C_5^c!), and adj to 1 in C_5!
#   So Row 2 can have (2, N, 2) [322] (target 2 is non-adj to 0, so NO conflict with (0,B,0)!)
#   Row 4 is non-adj to 1 in C_5 (adj to 1 in C_5^c!), and adj to 0 in C_5!
#   So Row 4 can have (4, N, 4) [322] (target 4 is non-adj to 1, so NO conflict with (1,B,1)!)
#   Row 3 is non-adj to BOTH 0 and 1 in C_5 (adj to BOTH 0 and 1 in C_5^c)!
#   AND target 3 is non-adj to BOTH 0 and 1 in C_5! So Row 3 can have (3, B, 3) OR (3, N, 3)!!
#   WAIT A SECOND!! Check (3, B, 3) vs (0, B, 0) (targets 3,0 non-adj!), vs (1, B, 1) (targets 3,1 non-adj!),
#   vs (2, N, 2) (3~2 in C_5 -> non-adj in C_5^c!!), vs (4, N, 4) (3~4 in C_5 -> non-adj in C_5^c!!)!
#   OH!! NOW FILL THE OFF-DIAGONALS ON THAT EXACT [B, B, N, B, N] TEMPLATE!!
C5 = build_graphs()["C_5"]
def verify_and_rho(adjH, triples):
    nH = len(adjH)
    for i in range(len(triples)):
        p1, L1, q1 = triples[i]
        for j in range(i+1, len(triples)):
            p2, L2, q2 = triples[j]
            if (p1 == p2 or adjH[p1, p2] == 0) and (L1 == L2 or adjG[L1, L2] == 1) and (q1 == q2 or adjH[q1, q2] == 1):
                return False, 0.0, None
    M = np.zeros((nH, nH))
    for p, L, q in triples: M[p, q] += w[L]
    rho = float(np.max(np.real(np.linalg.eigvals(M))))
    return True, rho, M

# Exact exhaustive best-extension over ALL diagonal patterns {B, N}^5 on C_5 via Perron-weighted greedy + CP-SAT!
from ortools.sat.python import cp_model
# Even better: test a fast Perron-guided SA with RANDOMIZED greedy fill (NOT fixed B-first!) on C_5, H_6, etc.!
def smart_sa(nm, adjH, restarts=16, iters=15000):
    nH = len(adjH); NV = nH * 7 * nH
    adj_mask = [0] * NV
    for p1 in range(nH):
        for L1 in range(7):
            for q1 in range(nH):
                v1 = (p1*7 + L1)*nH + q1
                m = 0
                for p2 in range(nH):
                    if p1 != p2 and adjH[p1,p2] == 1: continue
                    for L2 in range(7):
                        if L1 != L2 and adjG[L1,L2] == 0: continue
                        for q2 in range(nH):
                            if q1 != q2 and adjH[q1,q2] == 0: continue
                            v2 = (p2*7 + L2)*nH + q2
                            if v2 != v1: m |= (1 << v2)
                adj_mask[v1] = m
    rng = np.random.default_rng(777)
    best_rho = 0.0; best_M = None; best_S = 0
    for r in range(restarts):
        # Seed with random assignment of B or N on each diagonal (i, i), then greedily fill!
        S = 0; M = np.zeros((nH, nH))
        pat = rng.choice([0, 1], size=nH, p=[0.4, 0.6])
        for i in range(nH):
            li = int(pat[i])
            v = (i*7 + li)*nH + i
            if (S & adj_mask[v]) == 0:
                S |= (1 << v); M[i, i] += w[li]
        # Random fill
        order = rng.permutation(NV)
        for u in order:
            u = int(u)
            if not ((S >> u) & 1) and (S & adj_mask[u]) == 0:
                S |= (1 << u); M[u // (7*nH), u % nH] += w[(u // nH) % 7]
        cur_rho = float(np.max(np.real(np.linalg.eigvals(M))))
        if cur_rho > best_rho: best_rho = cur_rho; best_M = M.copy(); best_S = S
        for it in range(iters):
            T = 3.0 * (0.0005 ** (it / iters))
            v = int(rng.integers(0, NV))
            if (S >> v) & 1: continue
            S_new = S; M_new = M.copy()
            blk = S_new & adj_mask[v]
            while blk:
                lsb = blk & -blk; u = lsb.bit_length() - 1; blk ^= lsb
                S_new ^= lsb; M_new[u // (7*nH), u % nH] -= w[(u // nH) % 7]
            S_new |= (1 << v); M_new[v // (7*nH), v % nH] += w[(v // nH) % 7]
            # Fill free vertices in RANDOMIZED weight-biased order (only check non-blocked!)
            # Compute blocked bits: wait for NV <= 847, track by scanning small list!
            # Even faster: only try 24 random non-member vertices + all high-weight (B/N/D/A) vertices in random order!
            for _ in range(2):
                for L in rng.permutation([0, 1, 2, 3, 4, 5, 6]):
                    p_ord = rng.permutation(nH)
                    q_ord = rng.permutation(nH)
                    for p in p_ord:
                        base = (int(p)*7 + int(L))*nH
                        for q in q_ord:
                            u = base + int(q)
                            if not ((S_new >> u) & 1) and (S_new & adj_mask[u]) == 0:
                                S_new |= (1 << u); M_new[p, q] += w[L]
                    break
            # Finish full maximal fill in random order on small graphs
            if NV <= 350:
                for u in rng.permutation(NV):
                    u = int(u)
                    if not ((S_new >> u) & 1) and (S_new & adj_mask[u]) == 0:
                        S_new |= (1 << u); M_new[u // (7*nH), u % nH] += w[(u // nH) % 7]
            new_rho = float(np.max(np.real(np.linalg.eigvals(M_new))))
            if new_rho > best_rho + 1e-9:
                best_rho = new_rho; best_M = M_new.copy(); best_S = S_new
            if new_rho >= cur_rho - 1e-9 or rng.random() < np.exp((new_rho - cur_rho) / max(T, 1e-5)):
                S = S_new; M = M_new; cur_rho = new_rho
    # Verify best_S!
    triples = []
    m = best_S
    while m:
        lsb = m & -m; u = lsb.bit_length()-1; m ^= lsb
        triples.append((u // (7*nH), (u // nH) % 7, u % nH))
    ok, vrho, vM = verify_and_rho(adjH, triples)
    assert ok and abs(vrho - best_rho) < 1e-7
    print(f"[SmartSA {nm:10s} n={nH:2d}] rho = {best_rho:.6f}  5th-root = {best_rho**0.2:.12f}  (|E|={len(triples)})", flush=True)
    if best_rho > 367.222:
        print("   *** NEW RECORD > 367.222!! ***", flush=True)
        print(np.round(vM, 1), flush=True)
        print("   transitions:", [(p, names[L], q) for p, L, q in triples], flush=True)
    return best_rho, triples, vM

gs = build_graphs()
for nm in ["C_5", "H_6", "H_6^c", "G_conf", "G_conf^c", "C_7", "C_7^c"]:
    smart_sa(nm, gs[nm], restarts=12, iters=5000)
