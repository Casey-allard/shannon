#!/usr/bin/env python3
"""Phase-1 audit preparation library for c7-v-w3 (Pod T audit).

Generic sound pattern-fitting checks:
  * fitting for an arbitrary pattern graph on the modes (edges list)
  * membership in the 3 maximal 77-support s=3 sound families
  * exact verification of subrank certificates D_k <= T (A,B,C maps) over a
    finite field or Q (Fraction)
  * monomial-degeneration certificate check (weights alpha,beta,gamma;
    unique minimizer set over a given support)
  * homogeneity/additivity/multiplicativity law checkers (reuse lawcheck.py)

Everything exact (int/Fraction); no solver residual used as proof.
"""
import sys, os, itertools, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as F
from auditlib_w3 import cycle_adj, flattening_matrix, matrix_rank_exact, tensor_power

P = 7
ADJ = cycle_adj(P)
def closed(u, v): return u == v or bool((ADJ[u] >> v) & 1)

def pattern_masks_3():
    pairs = [(0,1),(0,2),(1,2)]
    def mask(t):
        m = 0
        for i,(a,b) in enumerate(pairs):
            if closed(t[a], t[b]): m |= 1 << i
        return m
    return mask, pairs

def p3_support(center=0):
    others = [i for i in range(3) if i != center]
    out = set()
    for u in range(P):
        for a in range(P):
            if not closed(u, a): continue
            for b in range(P):
                if not closed(u, b): continue
                t = [0,0,0]; t[center] = u; t[others[0]] = a; t[others[1]] = b
                out.add(tuple(t))
    return out

def k3_support():
    return set(t for t in itertools.product(range(P), repeat=3)
               if all(closed(t[a], t[b]) for a,b in [(0,1),(0,2),(1,2)]))

def family77_support(masks):
    """masks: subset of {3,5,7} etc (3-bit masks of (01,02,12))."""
    mask, _ = pattern_masks_3()
    return set(t for t in itertools.product(range(P), repeat=3) if mask(t) in set(masks))

def check_fitting_pattern(T, edges):
    """T: dict {(i,j,k): val}. Check diagonal nonzero and zero unless every
    edge (a,b) of the pattern has closed-adjacent values."""
    diag_bad = [v for v in range(P) if T.get((v,v,v), 0) == 0]
    bad = []
    for t, v in T.items():
        if v == 0: continue
        for a,b in edges:
            if not closed(t[a], t[b]):
                bad.append((t, v, (a,b))); break
    return {"fitting": not diag_bad and not bad, "diag_bad": diag_bad, "bad": bad[:10]}

def apply_maps_mod(A, B, C, T, p):
    """R_ijk = sum_{a,b,c} A[i][a] B[j][b] C[k][c] T[a,b,c] mod p."""
    k = len(A)
    R = [[[0]*k for _ in range(k)] for _ in range(k)]
    for a,b,c in itertools.product(range(P), repeat=3):
        v = T.get((a,b,c), 0)
        if not v: continue
        v = int(v) % p
        for i in range(k):
            ai = A[i][a] % p
            if not ai: continue
            for j in range(k):
                bj = B[j][b] % p
                if not bj: continue
                ab = (ai*bj) % p
                for l in range(k):
                    cl = C[l][c] % p
                    if cl: R[i][j][l] = (R[i][j][l] + ab*cl*v) % p
    return R

def check_subrank_cert_mod(T, A, B, C, p, k=None):
    """Verify (A x B x C) T = unit_k exactly mod p."""
    if k is None: k = len(A)
    R = apply_maps_mod(A,B,C,T,p)
    ok = all(R[i][j][l] == (1 if i==j==l else 0) for i,j,l in itertools.product(range(k),repeat=3))
    return {"ok": ok, "diag": [R[i][i][i] for i in range(k)],
            "offdiag_nonzero": sum(1 for i,j,l in itertools.product(range(k),repeat=3) if not(i==j==l) and R[i][j][l]!=0)}

def apply_maps_Q(A, B, C, T, k):
    """Exact over Q: A,B,C lists of lists of int/Fraction, k rows."""
    R = [[[F(0)]*k for _ in range(k)] for _ in range(k)]
    for a,b,c in itertools.product(range(P), repeat=3):
        v = T.get((a,b,c), 0)
        if not v: continue
        v = F(v)
        for i in range(k):
            ai = F(A[i][a])
            if not ai: continue
            for j in range(k):
                bj = F(B[j][b])
                if not bj: continue
                ab = ai*bj
                for l in range(k):
                    cl = F(C[l][c])
                    if cl: R[i][j][l] += ab*cl*v
    return R

def check_subrank_cert_Q(T, A, B, C, k=None):
    if k is None: k = len(A)
    R = apply_maps_Q(A,B,C,T,k)
    ok = all(R[i][j][l] == (1 if i==j==l else 0) for i,j,l in itertools.product(range(k),repeat=3))
    return {"ok": ok, "diag": [str(R[i][i][i]) for i in range(k)]}

def check_diag_restriction(T, order, I):
    """Verify T^{x n}|_{I^order} diagonal with nonzero diagonal (soundness check)."""
    def entry(pts):
        n = len(pts[0]); v = F(1)
        for r in range(n): v *= F(T.get(tuple(p[r] for p in pts), 0))
        return v
    bad = 0; zd = 0
    for a in I:
        if entry((a,)*order) == 0: zd += 1
    for pts in itertools.product(I, repeat=order):
        if all(x == pts[0] for x in pts): continue
        if entry(pts) != 0:
            bad += 1
    return {"set_size": len(I), "n_coords": len(I[0]), "zero_diag": zd, "bad_offdiag": bad}

def check_monomial_cert(alpha, beta, gamma, support):
    """Check weights w(a,b,c)=alpha[a]+beta[b]+gamma[c] over support:
    return min weight and minimizer set; caller compares."""
    w = {t: alpha[t[0]] + beta[t[1]] + gamma[t[2]] for t in support}
    mn = min(w.values())
    return {"min": mn, "minimizers": sorted(t for t,v in w.items() if v == mn)}

if __name__ == "__main__":
    # quick self-tests
    print("K3 size", len(k3_support()), "P3 sizes", [len(p3_support(c)) for c in range(3)])
    for masks in [{3,7},{3,5,7}]:
        print("family", masks, "size", len(family77_support(masks)))
    mask,_ = pattern_masks_3()
    print("realizable masks", sorted(set(mask(t) for t in itertools.product(range(P), repeat=3))))
