#!/usr/bin/env python3
"""p99-w3: verify composition of the nested-F2 recurrence and of an X-block
coordinate marginal (the case used for n63's j=34=21+13) on a small fully
enumerated two-level code.

A=n9 (K9), B=n3.  C=F2(A=n9,B=n3) with arbitrary U-column w0.  Then
D=F2(A=n9,B=C) with the functional on coordinate 8 of C (an A-block/x-block
coordinate of C).  All D-cosets are enumerated explicitly and R_phi computed
with our Decimal trie; compare against the composed formula and marginals.
"""
import sys, json, time
from pathlib import Path
from decimal import Decimal, getcontext
import numpy as np
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import w3_lib as L
PREC = 50
getcontext().prec = PREC + 20
OUT = L.OUT
t0 = time.time()
cc = L.dec_consts(PREC); u, ln1u, ln7 = cc['u'], cc['ln1u'], cc['ln7']
ds = lambda x, n=40: format(x, f'.{n}f')

K3 = np.array([[1, 2, 3]], dtype=np.int64) % 7
K9 = np.array([[1,4,0,5,0,6,1,6,4],[0,0,1,0,0,1,0,3,5],[0,0,0,0,1,4,2,4,6]], dtype=np.int64) % 7
T3 = L.ternary(3)
T9 = L.ternary(9)

def synB(rows, K):
    return ((rows.astype(np.int64) @ K.T) % 7 + 7) % 7

# index all ternary vectors by syndrome tuple
def coset_map(T, K):
    S = synB(T, K)
    d = {}
    for s in np.unique(S, axis=0):
        sel = T[np.all(S == s[None, :], axis=1)].astype(np.int8)
        wt = (sel != 0).sum(1).astype(np.int16)
        d[tuple(int(x) for x in s)] = (sel, wt)
    return d

cos3 = coset_map(T3, K3)
cos9 = coset_map(T9, K9)
print("n3 coset sizes", {k: len(v[0]) for k, v in cos3.items()}, flush=True)
print("n9 coset sizes min/max", min(len(v[0]) for v in cos9.values()), max(len(v[0]) for v in cos9.values()), flush=True)

def build_coset(AK, Bcos, tA, tB, wcol):
    """Explicit signed kernel rows of K_new for syndrome (tA,tB):
       y in D_B(tB), x in D_A(tA + y_j wcol) (U[:,j] = -wcol)."""
    yB, wB = Bcos[tB]
    blocks = []; wts = []; j = 0
    for yrow, wy in zip(yB.tolist(), wB.tolist()):
        v = yrow[j]
        tv = tuple(int((tA[r] + v * wcol[r]) % 7) for r in range(AK.shape[0]))
        X, wx = cos9[tv]
        m = len(X)
        block = np.empty((m, len(Bcos[tB][0][0]) + 9), dtype=np.int8)
        block[:, :len(yrow)] = np.asarray(yrow, dtype=np.int8)[None, :]
        block[:, len(yrow):] = X
        blocks.append(block); wts.append(wx.astype(np.int32) + wy)
    return np.concatenate(blocks), np.concatenate(wts).astype(np.int16)

def rphi(rows, wt):
    return L.rphi_dec(rows, wt, u, ln1u, ln7, prec=PREC)

def q_and_P(rows, wt):
    wts = [u ** int(x) for x in wt.tolist()]; Z = sum(wts, Decimal(0))
    q = [sum((w for w, row in zip(wts, rows.tolist()) if row[k] != 0), Decimal(0)) / Z for k in range(rows.shape[1])]
    return q, wts, Z

# --- Build C = F2(A=n9, B=n3, j=0), arbitrary wcol_C in F7^3
wC = np.array([1, 3, 5], dtype=np.int64)  # nonzero so high shifts exercised
tB0 = (0,)
Ccos = {}
for yrow, wy in zip(*cos3[tB0]):
    pass
# enumerate C cosets for one tB=0 and two tA
Cstats = {}
for tA in [(0,0,0), (1,2,3), (4,0,6)]:
    blocks=[]; wts=[]
    yB, wB = cos3[(0,)]
    for yrow, wy in zip(yB.tolist(), wB.tolist()):
        v = yrow[0]
        tv = tuple(int((tA[r] + v * wC[r]) % 7) for r in range(3))
        X, wx = cos9[tv]
        block = np.empty((len(X), 12), dtype=np.int8)
        block[:, :3] = np.asarray(yrow, dtype=np.int8)[None, :]
        block[:, 3:] = X
        blocks.append(block); wts.append(wx.astype(np.int32) + wy)
    D = np.concatenate(blocks); wt = np.concatenate(wts).astype(np.int16)
    r, z, ea, tg = rphi(D, wt); Cstats[tA] = (D, wt, r)
    print("C tA", tA, "rows", len(D), "R", ds(r, 30), flush=True)

# --- Build D = F2(A=n9, B=C, j=8 = 3+5, coordinate 5 of C's x-block)
wD = np.array([1, 4, 2], dtype=np.int64)
# Need C cosets for many (tA_C, tB_C=0) syndromes tA_C in F7^3 -> enumerate all 343
Ccos = {}
for tA in [(a,b,c) for a in range(7) for b in range(7) for c in range(7)]:
    yB, wB = cos3[(0,)]
    blocks=[]; wts=[]
    for yrow, wy in zip(yB.tolist(), wB.tolist()):
        v = yrow[0]
        tv = tuple(int((tA[r] + v * wC[r]) % 7) for r in range(3))
        X, wx = cos9[tv]
        block = np.empty((len(X), 12), dtype=np.int8)
        block[:, :3] = np.asarray(yrow, dtype=np.int8)[None, :]
        block[:, 3:] = X
        blocks.append(block); wts.append(wx.astype(np.int32) + wy)
    D = np.concatenate(blocks); wt = np.concatenate(wts).astype(np.int16)
    Ccos[tA] = (D, wt)
print("built all", len(Ccos), "C cosets", flush=True)
# choose D syndromes (tA_D, tC=(tA_C, tB_C=0))
cases = [((0,0,0), (0,0,0)), ((1,4,2), (0,0,0)), ((0,0,0), (2,5,1)), ((3,3,3), (6,1,4))]
res = []
for tAD, tAC in cases:
    tC = tAC + (0,0,0) if False else tAC  # last 3 coords are C's syndrome on its B-block n3; choose tB_C=0
    yC, wCw = Ccos[tAC]
    blocks=[]; wts=[]
    for yrow, wy in zip(yC.tolist(), wCw.tolist()):
        v = yrow[8]
        tv = tuple(int((tAD[r] + v * wD[r]) % 7) for r in range(3))
        X, wx = cos9[tv]
        block = np.empty((len(X), 21), dtype=np.int8)
        block[:, :12] = np.asarray(yrow, dtype=np.int8)[None, :]
        block[:, 12:] = X
        blocks.append(block); wts.append(wx.astype(np.int32) + wy)
    D = np.concatenate(blocks); wt = np.concatenate(wts).astype(np.int16)
    # verify joint syndrome of full KnewD
    synD = ((D.astype(np.int64) @ np.vstack([np.hstack([np.zeros((3,3),dtype=np.int64), wD[:,None]*0]), ]).T) if False else None)
    rD, z, ea, tg = rphi(D, wt)
    # formula: R_C(tC)+ sum_v P_{tC}(C_8=v) R_A(tAD+v*wD)
    qC, wtsC, ZC = q_and_P(yC, wCw)
    valC8 = np.bincount((yC[:, 8].astype(np.int64)+1), weights=wCw.astype(np.float64), minlength=3)
    # use Decimal weights for exact probabilities
    Pv = {}
    wtsdec = [u ** int(x) for x in wCw.tolist()]; Zdec = sum(wtsdec, Decimal(0))
    for v in (-1,0,1):
        Pv[v] = sum((w for w, row in zip(wtsdec, yC.tolist()) if row[8] == v), Decimal(0)) / Zdec
    RAs = {}
    for v in (-1,0,1):
        tv = tuple(int((tAD[r] + v * wD[r]) % 7) for r in range(3))
        RAs[v] = Cstats[tv][2] if tv in Cstats else None
    # compute R_A for all needed tv via direct rphi (cos9)
    def RA(tv):
        X, wx = cos9[tv]
        return rphi(X, wx)[0]
    Rform = rphi(yC, wCw)[0] + sum(Pv[v] * RA(tuple(int((tAD[r] + v*wD[r])%7) for r in range(3))) for v in (-1,0,1))
    # marginals: y-block of D = C coset marginals qC; x-block = mixture of n9 coset marginals
    qD, wtsD, ZD = q_and_P(D, wt)
    # qC exact
    qCdec = []
    for k in range(12):
        qCdec.append(sum((w for w, row in zip(wtsdec, yC.tolist()) if row[k] != 0), Decimal(0)) / Zdec)
    qA_by_tv = {}
    def qA(tv):
        if tv not in qA_by_tv:
            X, wx = cos9[tv]
            wtsx = [u ** int(x) for x in wx.tolist()]; Zx = sum(wtsx, Decimal(0))
            qA_by_tv[tv] = [sum((w for w, row in zip(wtsx, X.tolist()) if row[k] != 0), Decimal(0)) / Zx for k in range(9)]
        return qA_by_tv[tv]
    qpred = list(qCdec)
    for k in range(9):
        qpred.append(sum(Pv[v] * qA(tuple(int((tAD[r] + v * wD[r]) % 7) for r in range(3)))[k] for v in (-1, 0, 1)))
    mdq = max(abs(qD[k] - qpred[k]) for k in range(21))
    res.append(dict(tAD=list(tAD), tAC=list(tAC), rows=int(len(D)),
                    R_direct=ds(rD, 45), R_formula=ds(Rform, 45),
                    diff=ds(rD - Rform, 45), max_abs_q_diff=ds(mdq, 40)))
    print("case", tAD, tAC, "rows", len(D), "Rdiff", ds(rD-Rform, 45), "max_qdiff", ds(mdq, 40), "sec", round(time.time()-t0,1), flush=True)
out = dict(precision=PREC, cases=res, elapsed=round(time.time()-t0, 2))
(OUT/"07_compose_verify.json").write_text(json.dumps(out, indent=1))
print("saved; elapsed", out["elapsed"], flush=True)
