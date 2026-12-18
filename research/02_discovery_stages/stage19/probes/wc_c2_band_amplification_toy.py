#!/usr/bin/env python3
"""Wedge C, Cycle 2: toy test of the Band-Amplification lemma on the certified Stage-18 49x10 strict
vector colouring of complement(C_7^2) (read-only input research/02_discovery_stages/stage18/probes/witness_svc_c7_2_r10.json).

Lemma (bilinear homogenised Schur lift): a_hat = (s a, t), product w = P(a_hat (x) b_hat), P projects out
e_t (x) e_t.  Kernel F(c1,c2) = (c1+rho)(c2+rho) - rho^2, rho = t^2/s^2, dim (k+1)^2 - 1.
It is a strict colouring of complement(G boxtimes G) only if the non-adjacent cosine band
[-R, -g] of G satisfies roughly  1 - g/R < rho/(1+rho)  (near-flatness).  We measure the band of the
certified colouring and scan rho, counting violated non-adjacent pairs of C_7^4 (2401 vertices).
A success would give alpha(C_7^4) <= 121 < 121.15 = vartheta^4 (still no Theta consequence).
"""
import json, itertools
import numpy as np

W = json.load(open("/home/callard/shannon/research/02_discovery_stages/stage18/probes/witness_svc_c7_2_r10.json"))
V = np.array(W["vectors"], float)
V /= np.linalg.norm(V, axis=1, keepdims=True)
P2 = list(itertools.product(range(7), repeat=2))
adj = lambda x, y: x != y and all((a-b) % 7 in (0, 1, 6) for a, b in zip(x, y))
C = V @ V.T
non = np.array([[x != y and not adj(x, y) for y in P2] for x in P2])
adjm = np.array([[adj(x, y) for y in P2] for x in P2])
band = C[non]
R, g = -band.min(), -band.max()
print(f"certified colouring: dim {V.shape[1]}, non-adjacent cosines in [-{R:.4f}, -{g:.4f}], band ratio g/R = {g/R:.4f}")
print(f"adjacent cosines in [{C[adjm].min():.4f}, {C[adjm].max():.4f}]")
# product pairs of C_7^4: indices (i,j); cosines c1 = C[i,i'], c2 = C[j,j']
N = len(P2)
best = None
for rho in np.concatenate([np.linspace(0.005, 0.2, 40), np.linspace(0.2, 2, 37)]):
    F = (C + rho)[:, None, :, None] * (C + rho)[None, :, None, :] - rho**2      # F[i,j,i',j']
    nonP = non[:, None, :, None] | non[None, :, None, :]                          # non-adjacent in product
    # (diagonal pairs i=i',j=j' are never in nonP)
    viol = int((F[nonP] >= 0).sum())
    if best is None or viol < best[1]:
        best = (rho, viol, float(F[nonP].max()))
tot = int((non[:, None, :, None] | non[None, :, None, :]).sum())
print(f"best homogenisation rho={best[0]:.4f}: {best[1]} / {tot} non-adjacent C_7^4 pairs violated (max F={best[2]:.4f})")
print(f"near-flatness needed: 1 - g/R = {1-g/R:.4f}  vs  rho/(1+rho) at rho=R: {R/(1+R):.4f}")
