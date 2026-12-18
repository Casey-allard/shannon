#!/usr/bin/env python3
"""Track M exploration: load G_710, G_bridge900, g3frame; identify I/X/ports; components;
check whether X_tandon is an Aut(C_7^5)-image of I_tandon; test Dual-Bohr affine frame map."""
import json, itertools
import numpy as np
import scipy.sparse as sp
import scipy.sparse.csgraph as csg

T1 = "/home/callard/shannon/research/06_socratic_steps/socratic_step18_c7_head_to_head/track1_primal_asymptotic"
B5 = "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1b_q3/baseR5_data.json"
S41 = "/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/scripts/m2_wp23_nonperiodic_multibox.json"

def dec(idx):
    idx = np.array(idx, dtype=np.int64); P = np.zeros((len(idx), 5), dtype=np.int64)
    for j in range(5):
        P[:, j] = idx % 7; idx //= 7
    return P

def enc(P):
    return (np.asarray(P, dtype=np.int64) % 7) @ (7 ** np.arange(5, dtype=np.int64))

def adj(P):
    D = np.abs(P[:, None, :] - P[None, :, :]); D = np.minimum(D, 7 - D)
    A = np.all(D <= 1, axis=2); np.fill_diagonal(A, False); return A

b5 = json.load(open(B5))
I = dec(b5["I_tandon"]); X = dec(b5["X_tandon"])
Iset, Xset = set(enc(I).tolist()), set(enc(X).tolist())
print("|I|,|X|,|I&X|", len(Iset), len(Xset), len(Iset & Xset))
print("I indep:", adj(I).sum() == 0, " X indep:", adj(X).sum() == 0)
for name in ["g710_verts.txt", "gbridge900_verts.txt", "g3frame_verts.txt"]:
    P = np.loadtxt(f"{T1}/{name}", dtype=np.int64)
    e = enc(P); s = set(e.tolist())
    A = adj(P)
    deg = A.sum(1)
    ncomp, lab = csg.connected_components(sp.csr_matrix(A), directed=False)
    sizes = np.bincount(lab)
    ports = s - Iset - Xset
    print(f"{name}: n={len(P)} uniq={len(s)} E={A.sum()//2} iso={int((deg==0).sum())} I_in={len(s&Iset)} X_in={len(s&Xset)} others={len(ports)} comps={ncomp} sizes(top)={sorted(sizes.tolist())[-5:]}")

# Aut(C_7^5) = D_7 wr S_5 : check whether X = sigma(I)
def canon_check():
    hits = []
    for perm in itertools.permutations(range(5)):
        for sg in itertools.product([1, -1], repeat=5):
            Z = (I[:, list(perm)] * np.array(sg)) % 7
            # translation must map some point of Z to X[0]; try all z in Z
            z0 = Z[0]
            for x in X:
                t = (x - z0) % 7
                if set(enc(Z + t).tolist()) == Xset:
                    hits.append((perm, sg, t.tolist()))
                    return hits
    return hits
h = canon_check()
print("Aut map I->X:", h)

# stabilizer size of I inside D_7 wr S_5
stab = 0
for perm in itertools.permutations(range(5)):
    for sg in itertools.product([1, -1], repeat=5):
        Z = (I[:, list(perm)] * np.array(sg)) % 7
        z0 = Z[0]
        for x in I:
            t = (x - z0) % 7
            if set(enc(Z + t).tolist()) == Iset:
                stab += 1
print("|Stab_Aut(I)| =", stab, " |Aut| =", 120 * 32 * 7**5, " orbit size =", 120 * 32 * 7**5 // max(stab, 1))
stabX = 0
for perm in itertools.permutations(range(5)):
    for sg in itertools.product([1, -1], repeat=5):
        Z = (X[:, list(perm)] * np.array(sg)) % 7
        z0 = Z[0]
        for x in X:
            t = (x - z0) % 7
            if set(enc(Z + t).tolist()) == Xset:
                stabX += 1
print("|Stab_Aut(X)| =", stabX)

# Dual-Bohr affine frame map
s41 = json.load(open(S41))["thm_M2_3_1_two_frame_multibox_resolution"]
YI = np.array(s41["Y5_I_tandon"]); YX = np.array(s41["Y5_X_tandon"])
shI = np.array(s41["I_tandon_in_Y5_I"]["opt_shift"]); shX = np.array(s41["X_tandon_in_Y5_X"]["opt_shift"])
def inv7(M):
    M = np.array(M) % 7; n = len(M); A = np.hstack([M, np.eye(n, dtype=np.int64)])
    for c in range(n):
        p = next(r for r in range(c, n) if A[r, c] % 7)
        A[[c, p]] = A[[p, c]]; A[c] = (A[c] * pow(int(A[c, c]), 5, 7)) % 7
        for r in range(n):
            if r != c and A[r, c]:
                A[r] = (A[r] - A[r, c] * A[c]) % 7
    return A[:, n:]
YXi = inv7(YX)
T = (YX @ inv7(YI)) % 7
print("T (mod 7) signed:\n", ((T + 3) % 7) - 3)
L = (YXi @ YI) % 7
def phi(P):  # I-frame box coords -> X-frame box coords
    y = (P @ YI.T - shI) % 7
    return ((y + shX) @ YXi.T) % 7
PI = phi(I)
print("phi(I): uniq", len(set(enc(PI).tolist())), " overlap with X", len(set(enc(PI).tolist()) & Xset), " edges inside", adj(PI).sum() // 2)
print("L = YX^-1 YI mod 7:\n", L, "\n order of L:", next(k for k in range(1, 3000) if np.array_equal(np.linalg.matrix_power(L, k) % 7, np.eye(5, dtype=np.int64)) or False) if True else "")
