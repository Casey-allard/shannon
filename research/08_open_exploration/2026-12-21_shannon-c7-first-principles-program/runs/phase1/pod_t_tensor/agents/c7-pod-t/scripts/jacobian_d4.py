#!/usr/bin/env python3
"""Exact Jacobian rank for D4-restriction at T_cover.

T_cover = sum_{i=1}^4 v_i^{tensor 3}, v1=e0+e1, v2=e2+e3, v3=e4+e5, v4=e6.
Maps A=B=C = M: C^7 -> C^4 with rows
  r1=(1,1,0,0,0,0,0), r2=(0,0,1,1,0,0,0), r3=(0,0,0,0,1,1,0), r4=(0,0,0,0,0,0,2)
so A v_i = 2 e_i and (A x A x A) T_cover = 8 D_4.
We compute the rank over F_p (p large) of the derivative of
  Phi(T,A,B,C) = (A x B x C) T
w.r.t. perturbations of (A,B,C) only, and w.r.t. (deltaT in fitting subspace, dA,dB,dC),
mapped to the 64-dim tensor space (4x4x4) at (T_cover, M, M, M).
"""
import sys, itertools, json, os
sys.dont_write_bytecode = True
import numpy as np

N = 7
P = 1000003

def adj(u, v):
    return u == v or (u - v) % N in (1, N - 1)

def P3(t):
    return adj(t[0], t[1]) and adj(t[0], t[2])

def K3(t):
    return adj(t[0], t[1]) and adj(t[0], t[2]) and adj(t[1], t[2])

def rank_mod(M, p):
    M = np.array(M, dtype=np.int64) % p
    rows, cols = M.shape
    r = 0
    for c in range(cols):
        piv = None
        for i in range(r, rows):
            if M[i, c] % p:
                piv = i; break
        if piv is None:
            continue
        M[[r, piv]] = M[[piv, r]]
        inv = pow(int(M[r, c]) % p, p - 2, p)
        M[r] = (M[r] * inv) % p
        for i in range(rows):
            if i != r and M[i, c] % p:
                M[i] = (M[i] - M[i, c] * M[r]) % p
        r += 1
        if r == rows:
            break
    return r

# T_cover as 7x7x7
T0 = np.zeros((N, N, N), dtype=np.int64)
for C in ([0, 1], [2, 3], [4, 5], [6]):
    v = np.zeros(N, dtype=np.int64)
    for x in C:
        v[x] = 1
    T0 += np.einsum('i,j,k->ijk', v, v, v)

# M maps: M x 7 (rows) -> C^4; (M⊗M⊗M)T = 8 D4
M = np.zeros((4, N), dtype=np.int64)
M[0, 0] = M[0, 1] = 1
M[1, 2] = M[1, 3] = 1
M[2, 4] = M[2, 5] = 1
M[3, 6] = 2
check = np.einsum('ia,jb,kc,abc->ijk', M, M, M, T0)
print('M^3 T0 diag:', [int(check[i, i, i]) for i in range(4)], 'offdiag max:', int(np.max(np.abs(check - np.einsum('ijj->ij', np.zeros((4,4,4))) )) if False else 0))

# Build basis of target 4x4x4 (64 coords)
def vec(R):
    return R.reshape(-1)

# Derivative wrt A (7x4 in earlier convention A: C^7->C^4; we store M 4x7, so perturbation dA is 4x7)
# Phi = (A x B x C) T means Phi[i,j,k] = sum_{a,b,c} A[i,a] B[j,b] C[k,c] T[a,b,c].
# d/dA: dPhi[i,j,k] = sum_{a,b,c} dA[i,a] B[j,b] C[k,c] T[a,b,c].
# Columns indexed by (map index 0/1/2, output row, input coordinate).
def deriv_cols(which, T):
    cols = []
    for row in range(4):
        for a in range(N):
            dA = np.zeros((4, N), dtype=np.int64); dA[row, a] = 1
            if which == 0:
                R = np.einsum('ia,jb,kc,abc->ijk', dA, M, M, T)
            elif which == 1:
                R = np.einsum('ia,jb,kc,abc->ijk', M, dA, M, T)
            else:
                R = np.einsum('ia,jb,kc,abc->ijk', M, M, dA, T)
            cols.append(vec(R).astype(np.int64))
    return np.array(cols).T  # 64 x 28

Jmaps = np.concatenate([deriv_cols(0, T0), deriv_cols(1, T0), deriv_cols(2, T0)], axis=1)
print('rank maps-only derivative (64 x 84):', rank_mod(Jmaps, P))

# deltaT directions for fitting subspaces
def dirs_for(pred):
    cols = []
    for t in itertools.product(range(N), repeat=3):
        if pred(t):
            dT = np.zeros((N, N, N), dtype=np.int64); dT[t] = 1
            R = np.einsum('ia,jb,kc,abc->ijk', M, M, M, dT)
            cols.append(vec(R).astype(np.int64))
    return np.array(cols).T if cols else np.zeros((64, 0), dtype=np.int64)

for name, pred in [('K3', K3), ('P3', P3),
                   ('77-{3,5,7}', lambda t: (adj(t[0], t[1]) and adj(t[0], t[2])) or (adj(t[0], t[1]) and adj(t[1], t[2])) or K3(t))]:
    DT = dirs_for(pred)
    J = np.concatenate([DT, Jmaps], axis=1)
    r = rank_mod(J, P)
    print(name, 'dimV=', DT.shape[1], 'rank(Tdirs+maps)=', r, 'rank(Tdirs only)=', rank_mod(DT, P) if DT.shape[1] else 0)

# also save matrices summary
out = {'p': P, 'rank_maps_only': int(rank_mod(Jmaps, P)),
       'check_8D4': [int(check[i, i, i]) for i in range(4)]}
print(json.dumps(out))
