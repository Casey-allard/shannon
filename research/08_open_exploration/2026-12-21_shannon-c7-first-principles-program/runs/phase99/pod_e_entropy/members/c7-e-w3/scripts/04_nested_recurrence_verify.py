#!/usr/bin/env python3
"""p99-w3: independent explicit-D verification of the nested F2 coset recurrence
and of the marginal-distribution composition rules used for n42/n63.

We build the actual n24 = F2(A=n21,B=n3,j=0,U[:,j]=-t*) kernel's signed kernel
cosets by brute force (ternary enumeration), compute R_phi with our Decimal
trie DP, and compare with
   R_new(tA,tB) = R_B(tB) + sum_v P_{tB}(y_j=v) R_A(tA + v t*).
Also compare all 24 coordinate nonzero marginals.
"""
import sys, json, time
from pathlib import Path
from decimal import Decimal, getcontext
import numpy as np
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import w3_lib as L

PREC = 70
getcontext().prec = PREC + 25
OUT = L.OUT
t0 = time.time()
cc = L.dec_consts(PREC)
u, ln1u, ln7 = cc['u'], cc['ln1u'], cc['ln7']
ds = lambda x, n=60: format(x, f'.{n}f')

# exact R21(c t*) from 03 output
e3 = json.loads((OUT/"03_n63_exact.json").read_text())
R21 = {c: Decimal(e3["R21"][str(c)]) for c in range(7)}
q21 = {c: [Decimal(x) for x in e3["q21_zero"][str(c)]] for c in range(7)}

K3 = np.array([[1, 2, 3]], dtype=np.int64) % 7
T3 = L.ternary(3)
def coset_B(tB):
    syn = ((T3.astype(np.int64) @ K3.T) % 7).reshape(-1)
    sel = T3[syn == tB % 7].astype(np.int8)
    wt = (sel != 0).sum(1).astype(np.int16)
    return sel, wt

cache21 = {}
def D21(c):
    if c not in cache21:
        cache21[c] = L.coset_rows(c)
    return cache21[c]

def rphi_dec(rows, wt):
    return L.rphi_dec(rows, wt, u, ln1u, ln7, prec=PREC)

# --- R_B(tB) for n3 and value probabilities at j=0
RB = {}; Pj = {}; qB = {}
for tB in range(7):
    rows, wt = coset_B(tB)
    r, z, ea, tg = rphi_dec(rows, wt)
    RB[tB] = r
    wts = [u ** int(x) for x in wt.tolist()]
    Z = sum(wts, Decimal(0))
    Pj[tB] = {}
    for v in (-1, 0, 1):
        Pj[tB][v] = sum((w for w, row in zip(wts, rows.tolist()) if row[0] == v), Decimal(0)) / Z
    qB[tB] = [sum((w for w, row in zip(wts, rows.tolist()) if row[k] != 0), Decimal(0)) / Z for k in range(3)]
print("n3 R_B:", {t: ds(RB[t], 25) for t in range(7)}, flush=True)
# sanity: Pj sums to 1
print("Pj sum check", [ds(sum(Pj[t].values())-1, 5) for t in range(7)], flush=True)

# --- explicit nested cosets
Knew = np.zeros((8, 24), dtype=np.int64)
U = np.zeros((7, 3), dtype=np.int64)
U[:, 0] = (-L.TSTAR) % 7
A21 = L.K21
Knew[:7, :3] = U; Knew[:7, 3:] = A21
Knew[7:, :3] = K3
# verify rank
def rank_mod7(M):
    M = M.copy() % 7; r = 0
    for col in range(M.shape[1]):
        piv = None
        for i in range(r, M.shape[0]):
            if M[i, col] % 7: piv = i; break
        if piv is None: continue
        M[[r, piv]] = M[[piv, r]]
        inv = pow(int(M[r, col]), -1, 7)
        M[r] = (M[r] * inv) % 7
        for i in range(M.shape[0]):
            if i != r and M[i, col] % 7:
                M[i] = (M[i] - M[i, col] * M[r]) % 7
        r += 1
    return r
print("rank Knew", rank_mod7(Knew), flush=True)
assert rank_mod7(Knew) == 8

results = []
pairs = [(0, 0), (0, 1), (0, 6), (1, 0), (1, 1), (2, 1), (6, 6)]
for cA, tB in pairs:
    yB, wB = coset_B(tB)
    blocks = []; wts = []
    for yrow, wy in zip(yB.tolist(), wB.tolist()):
        v = yrow[0]
        c = (cA + v) % 7
        X, wx = D21(c)
        m = len(X)
        block = np.empty((m, 24), dtype=np.int8)
        block[:, :3] = np.asarray(yrow, dtype=np.int8)[None, :]
        block[:, 3:] = X
        blocks.append(block)
        wts.append(wx.astype(np.int32) + wy)
    Dn = np.concatenate(blocks, axis=0)
    wtn = np.concatenate(wts).astype(np.int16)
    # verify Knew syndrome = (cA t*, tB)
    syn = ((Dn.astype(np.int64) @ Knew.T) % 7 + 7) % 7
    exp_top = (cA * L.TSTAR) % 7
    ok = bool(np.all(syn[:, :7] == exp_top[None, :]) and np.all(syn[:, 7:] == (tB % 7)))
    Rdir, z, ea, tg = rphi_dec(Dn, wtn)
    # formula
    Rform = RB[tB] + sum(Pj[tB][v] * R21[(cA + v) % 7] for v in (-1, 0, 1))
    # margins
    wtf = [u ** int(x) for x in wtn.tolist()]
    Z = sum(wtf, Decimal(0))
    qdir = [sum((w for w, row in zip(wtf, Dn.tolist()) if row[k] != 0), Decimal(0)) / Z for k in range(24)]
    qpred = []
    for k in range(3):
        qpred.append(qB[tB][k])
    for k in range(21):
        qpred.append(sum(Pj[tB][v] * q21[(cA + v) % 7][k] for v in (-1, 0, 1)))
    maxdq = max(abs(qdir[k] - qpred[k]) for k in range(24))
    rec = dict(cA=cA, tB=tB, rows=int(len(Dn)), syndrome_ok=ok,
               R_direct=ds(Rdir), R_formula=ds(Rform),
               diff=ds(Rdir - Rform, 60), max_abs_q_diff=ds(maxdq, 50))
    results.append(rec)
    print(f"cA={cA} tB={tB} rows={len(Dn)} syn_ok={ok} Rdiff={rec['diff']} max_qdiff={rec['max_abs_q_diff']} sec={time.time()-t0:.1f}", flush=True)

# compare n24 zero coset with Phase95 record
rec24 = "1.099236811613770282729227409438451878214052738885295547012678211797675434855873073866306718943173703746947748188511376437882259838435466981788347171691673715575332454803"
mdiff = abs(Decimal(results[0]["R_direct"]) - Decimal(rec24))
out = dict(precision=PREC, n3_R={str(t): ds(RB[t], 60) for t in range(7)},
           Pj={str(t): {str(v): ds(Pj[t][v], 60) for v in (-1,0,1)} for t in range(7)},
           pairs=results,
           n24_zero_vs_phase95=ds(mdiff, 50), elapsed=round(time.time()-t0,2))
(OUT/"04_nested_recurrence_verify.json").write_text(json.dumps(out, indent=1))
print("n24 exact vs Phase95 record diff:", ds(mdiff, 50), "elapsed", out["elapsed"], flush=True)
