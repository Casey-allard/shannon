"""02_n2_repdata.py -- D_7 wr S_2 representation data and H=C_2 wr S_2 branching.

Corrected wreath-product irreps (20 = 20 conjugacy classes):
  * distinct pair {rho,sigma}: induced rep dim 2 d_rho d_sigma,
      R(g1,g2;0)=diag(rho(g1)ox sigma(g2), sigma(g1)ox rho(g2)),
      R(g1,g2;1)=R(g;0) * block-swap.
  * diagonal rho: two irreps Lambda_+ and Lambda_- of dimension d_rho^2,
      R(g1,g2;0)=rho(g1)ox rho(g2),  R(g1,g2;1)= +- (rho(g1)ox rho(g2)) * SW.
Also H = Stab_G(0,0) = C_2 wr S_2, its 5 irreps, and branching multiplicities.
"""
from __future__ import annotations
import itertools, json
import numpy as np

M = 7
X = [(x1, x2) for x1 in range(M) for x2 in range(M)]
XIDX = {x: i for i, x in enumerate(X)}
NG = 14 * 14 * 2


def apply(g, x):
    a1, b1, a2, b2, pi = g
    if pi == 0:
        return (((-1) ** b1) * x[0] + a1) % M, (((-1) ** b2) * x[1] + a2) % M
    return (((-1) ** b1) * x[1] + a1) % M, (((-1) ** b2) * x[0] + a2) % M


G = [(a1, b1, a2, b2, pi) for a1 in range(M) for b1 in range(2)
     for a2 in range(M) for b2 in range(2) for pi in range(2)]
GIDX = {g: i for i, g in enumerate(G)}
ID = GIDX[(0, 0, 0, 0, 0)]
PERM = np.zeros((NG, 49), dtype=int)
for i, g in enumerate(G):
    for j, x in enumerate(X):
        PERM[i, j] = XIDX[apply(g, x)]

perm_key = {}
for i in range(NG):
    perm_key.setdefault(tuple(PERM[i]), i)
MULT = np.zeros((NG, NG), dtype=int)
for i in range(NG):
    pi = PERM[i]
    for j in range(NG):
        MULT[i, j] = perm_key[tuple(pi[PERM[j]])]
assert np.array_equal(MULT[ID], np.arange(NG)) and np.array_equal(MULT[:, ID], np.arange(NG))
INV = np.zeros(NG, dtype=int)
for i in range(NG):
    INV[i] = np.where(MULT[i] == ID)[0][0]
print("G multiplication table ok, |G| =", NG)


def d_irreps():
    out = {}
    out["triv"] = [np.array([[1.0]]) for _ in range(14)]
    out["sign"] = [np.array([[-1.0 if b else 1.0]]) for a in range(M) for b in range(2)]
    for k in range(1, 4):
        th = 2 * np.pi * k / M
        R = np.array([[np.cos(th), -np.sin(th)], [np.sin(th), np.cos(th)]])
        S = np.diag([1.0, -1.0])
        out[f"V{k}"] = [np.linalg.matrix_power(R, a) @ np.linalg.matrix_power(S, b)
                          for a in range(M) for b in range(2)]
    return out


DI = d_irreps()
dname = list(DI.keys())
ddim = {n: DI[n][0].shape[0] for n in dname}


def g_irreps():
    reps = {}
    names = []
    for i, rn in enumerate(dname):
        for sn in dname[i + 1:]:
            d_r, d_s = ddim[rn], ddim[sn]
            nblk = d_r * d_s
            mats = []
            for gi, g in enumerate(G):
                a1, b1, a2, b2, pi = g
                g1 = a1 * 2 + b1
                g2 = a2 * 2 + b2
                K1 = np.kron(DI[rn][g1], DI[sn][g2])
                K2 = np.kron(DI[rn][g2], DI[sn][g1])
                if pi == 0:
                    mats.append(np.block([[K1, np.zeros((nblk, nblk))],
                                           [np.zeros((nblk, nblk)), K2]]))
                else:
                    mats.append(np.block([[np.zeros((nblk, nblk)), K1],
                                           [K2, np.zeros((nblk, nblk))]]))
            reps[f"({rn},{sn})"] = mats
            names.append(f"({rn},{sn})")
    for rn in dname:
        d_r = ddim[rn]
        d2 = d_r * d_r
        SW = np.zeros((d2, d2))
        for i in range(d_r):
            for j in range(d_r):
                SW[i * d_r + j, j * d_r + i] = 1.0
        for tag, sgn in (("+", 1.0), ("-", -1.0)):
            mats = []
            for gi, g in enumerate(G):
                a1, b1, a2, b2, pi = g
                g1 = a1 * 2 + b1
                g2 = a2 * 2 + b2
                A = np.kron(DI[rn][g1], DI[rn][g2])
                if pi == 1:
                    A = sgn * (A @ SW)
                mats.append(A)
            nm = f"({rn},{rn}){tag}"
            reps[nm] = mats
            names.append(nm)
    return reps, names


GR, GNAMES = g_irreps()
print("num G irreps:", len(GNAMES))
for nm in GNAMES:
    print("  ", nm, GR[nm][0].shape[0])


def char_norm(mats):
    return float(np.mean([abs(np.trace(A)) ** 2 for A in mats]))


rep_bad = []
for nm in GNAMES:
    for i in range(NG):
        for j in range(NG):
            if not np.allclose(GR[nm][MULT[i, j]], GR[nm][i] @ GR[nm][j], atol=1e-8):
                rep_bad.append(nm); break
        if rep_bad and rep_bad[-1] == nm: break
print("rep property failures:", rep_bad[:5])
print("irreducibility norm failures:",
      [(nm, round(char_norm(GR[nm]), 6)) for nm in GNAMES if abs(char_norm(GR[nm]) - 1) > 1e-6])
ips = []
for i, a in enumerate(GNAMES):
    for b in GNAMES[i + 1:]:
        ip = np.mean([np.trace(GR[a][k]).conj() * np.trace(GR[b][k]) for k in range(NG)])
        if abs(ip) > 1e-6:
            ips.append((a, b, ip))
print("orthogonality failures:", ips[:10])
print("dimension square sum:", sum(GR[n][0].shape[0] ** 2 for n in GNAMES), "vs |G|", NG)

# H = Stab_G(0,0)
H_idx = [i for i in range(NG) if PERM[i][XIDX[(0, 0)]] == XIDX[(0, 0)]]
print("|H| =", len(H_idx))
H = []
for i in H_idx:
    a1, b1, a2, b2, pi = G[i]
    assert a1 == 0 and a2 == 0
    H.append((b1, b2, pi))


def h_irreps():
    out = {}
    out["triv"] = [np.array([[1.0]]) for _ in H]
    out["sgn"] = [np.array([[(-1.0) ** (b1 + b2)]]) for b1, b2, pi in H]
    out["psgn"] = [np.array([[(-1.0) ** pi]]) for b1, b2, pi in H]
    out["bsgn"] = [np.array([[(-1.0) ** (b1 + b2 + pi)]]) for b1, b2, pi in H]
    mats = []
    for b1, b2, pi in H:
        if pi == 0:
            mats.append(np.diag([(-1.0) ** b1, (-1.0) ** b2]))
        else:
            mats.append(np.array([[0.0, (-1.0) ** b1], [(-1.0) ** b2, 0.0]]))
    out["std"] = mats
    return out


HI = h_irreps()
for nm, mats in HI.items():
    print("   H", nm, "char norm", np.mean([abs(np.trace(A)) ** 2 for A in mats]))
# orthogonality & completeness: sum dim^2 =8
print("H dims square sum:", sum(v[0].shape[0] ** 2 for v in HI.values()))


def branch_dims():
    out = {}
    for en, Em in HI.items():
        row = {}
        for gn in GNAMES:
            ip = np.mean([np.trace(GR[gn][H_idx[k]]).conj() * np.trace(Em[k]) for k in range(len(H_idx))])
            row[gn] = int(round(float(np.real(ip))))
        out[en] = row
    return out


BR = branch_dims()
for en in HI:
    nz = {g: v for g, v in BR[en].items() if v}
    print(f"\nE={en}: nonzero branching (count {len(nz)}):")
    for g, v in nz.items():
        print(f"    {g:22s} dim={GR[g][0].shape[0]:2d}  mult={v}")
    print("   max mult:", max(BR[en].values()))

meta = {"G_names": GNAMES, "G_dims": {n: int(GR[n][0].shape[0]) for n in GNAMES},
        "H_names": list(HI), "H_dims": {k: int(v[0].shape[0]) for k, v in HI.items()},
        "branch": BR, "H_idx": [int(i) for i in H_idx]}
with open("/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/coding_hierarchy/n2_repdata.json", "w") as fh:
    json.dump(meta, fh, indent=1)
print("wrote n2_repdata.json")