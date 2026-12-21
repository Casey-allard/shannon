#!/usr/bin/env python3
"""c7-v-w2 independent verification of w4's exact integer rank-10 sign-rank
certificate for C7^2 (runs/phase0/pod_s_spectral/w4_beyond_closed/outputs/
signrank_r10_integer_certificate.json).

Rebuilds C7^2 adjacency, checks Vint Vint^T non-edges < 0, diag > 0, and exact
rank over Q = 10 (Fraction Gauss-Jordan).  Output => r_+(C7^2) <= 10,
Phi_Box(C7^2) <= 11; with alpha(C7^2)=10 => interval [10,11]; 10>9=Phi_Box(C7)^2
exact nonmultiplicativity.
"""
import json
import os
from fractions import Fraction

S = ("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/"
     "08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase0/pod_s_spectral")
with open(os.path.join(S, "w4_beyond_closed/outputs/signrank_r10_integer_certificate.json")) as fh:
    d = json.load(fh)
Vint = d["Vint"]
rows = len(Vint)
cols = len(Vint[0])
assert (rows, cols) == (49, 10)
V = [[int(x) for x in row] for row in Vint]
G = [[sum(V[a][k] * V[b][k] for k in range(cols)) for b in range(rows)] for a in range(rows)]
adj = []
for i in range(7):
    for j in range(7):
        nb = set()
        for di in (-1, 0, 1):
            for dj in (-1, 0, 1):
                if di == 0 and dj == 0:
                    continue
                nb.add(((i + di) % 7) * 7 + (j + dj) % 7)
        adj.append(nb)
maxne = None
okneg = True
okdiag = True
for a in range(49):
    if G[a][a] <= 0:
        okdiag = False
    for b in range(49):
        if a != b and b not in adj[a]:
            if G[a][b] >= 0:
                okneg = False
            maxne = G[a][b] if maxne is None else max(maxne, G[a][b])
print("all nonedges strictly negative:", okneg, "max nonedge:", maxne, "all diag>0:", okdiag)
# exact rank over Q
R = [[Fraction(x) for x in row] for row in V]
rank = 0
for c in range(cols):
    piv = None
    for r in range(rank, rows):
        if R[r][c] != 0:
            piv = r
            break
    if piv is None:
        continue
    R[rank], R[piv] = R[piv], R[rank]
    pv = R[rank][c]
    R[rank] = [x / pv for x in R[rank]]
    for r in range(rows):
        if r != rank and R[r][c] != 0:
            f = R[r][c]
            R[r] = [R[r][k] - f * R[rank][k] for k in range(cols)]
    rank += 1
print("exact rank over Q:", rank, "(expected 10)")
print("CERTIFICATE PASS" if (okneg and okdiag and rank == 10 and rows == 49 and cols == 10) else "CERTIFICATE FAIL")
