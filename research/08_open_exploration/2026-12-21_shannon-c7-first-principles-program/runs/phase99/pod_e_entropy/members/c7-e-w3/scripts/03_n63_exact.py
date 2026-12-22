#!/usr/bin/env python3
"""p99-w3: exact (80+ digit Decimal) n63 structured coset minimum, q-vectors,
H63 fixed point / effective p, and achievable rates.

All coset statistics are exact integer counts of u-weight coefficients built by
the independent MITM in 01_coset_stats.py; R_phi values for n21 cosets are
computed by our own Decimal trie DP in w3_lib.py.
"""
import sys, json, time
from pathlib import Path
from decimal import Decimal, getcontext
import numpy as np
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import w3_lib as L

PREC = 90
DIG = 70
getcontext().prec = PREC + 25
OUT = L.OUT
t0 = time.time()
c = L.dec_consts(PREC)
u, ln1u, ln7 = c['u'], c['ln1u'], c['ln7']

def ds(x, n=DIG):
    return format(x, f'.{n}f')

stats = np.load(OUT/"n21_cosets_stats.npz")
# ---------------------------------------------------------------- exact Q(u)
QZ = {}; P10 = {}; P13 = {}; Q10 = {}; Q13 = {}; Qnz = {}; Qnzk = {}
for cc in range(7):
    cw = stats[f'cw_{cc}']
    Z = L.poly_eval_weights(cw, u)
    QZ[cc] = Z
    T = stats[f'T_{cc}']
    # Q10 value weights (a index 0,1,2 = value -1,0,+1)
    q10 = [[sum(int(T[w, a, b]) for b in range(3)) for w in range(22)] for a in range(3)]
    q13 = [[sum(int(T[w, a, b]) for a in range(3)) for w in range(22)] for b in range(3)]
    Q10[cc] = q10; Q13[cc] = q13
    P10[cc] = [L.poly_eval_weights(q, u) / Z for q in q10]
    P13[cc] = [L.poly_eval_weights(q, u) / Z for q in q13]
    nzk = stats[f'nzk_{cc}']
    Qnzk[cc] = nzk
    Qnz[cc] = [[sum(int(nzk[k, w]) for k in []) or [int(nzk[k, w]) for w in range(22)] for k in range(21)]]
    # flatten correctly
    Qnz[cc] = np.array([[int(nzk[k, w]) for w in range(22)] for k in range(21)], dtype=np.int64)

print("Z constancy across c*t*:", [ds(QZ[cc]) for cc in range(7)], flush=True)
Zmax = max(QZ.values()); Zmin = min(QZ.values())
print("Z spread:", ds(Zmax-Zmin), flush=True)

# ---------------------------------------------------------------- Decimal R_phi for n21 cosets (exact trie)
Rdec = {}
for cc in (0, 1, 2, 3):
    D, wt = L.coset_rows(cc)
    r, z, ea, tg = L.rphi_dec(D, wt, u, ln1u, ln7, prec=PREC)
    Rdec[cc] = r
    print(f"R21({cc} t*) = {ds(r)}  (sec {time.time()-t0:.1f})", flush=True)
# negation symmetry R(-c)=R(c)
for cc in (4, 5, 6):
    Rdec[cc] = Rdec[7-cc]
R21 = Rdec
R0 = R21[0]; Rmin = R21[1]; delta21 = R0 - Rmin

# compare with audited cache prefixes
cache_path = Path(__file__).resolve().parents[5]/"phase98/pod_e_entropy/members/c7-e-w5/resume_outputs/ptc_phase97_coset_cache.json"
cache = json.loads(cache_path.read_text())
audit_R = {0: Decimal(cache[f"n21:0:330"]["R_phi"]),
           1: Decimal(cache[f"n21:{L.COSET_CODES[1]}:330"]["R_phi"])}
print("check R21(0) vs audited cache diff:", ds(abs(R0-audit_R[0]), 80), flush=True)
print("check R21(t*) vs audited cache diff:", ds(abs(Rmin-audit_R[1]), 80), flush=True)

# ---------------------------------------------------------------- R42 and R63
def R42(s, t):
    """s,t are F7 coefficients along t*: syndrome (s*t*, t*t*) of n42new."""
    return R21[t] + sum(P10[t][a] * R21[(s + a - 1) % 7] for a in range(3))

def Px13(s, t):
    out = [Decimal(0)] * 3
    for a in range(3):
        for v in range(3):
            out[v] += P10[t][a] * P13[(s + a - 1) % 7][v]
    return out

def R63(tA, s, t):
    pv = Px13(s, t)
    return R42(s, t) + sum(pv[v] * R21[(tA + v - 1) % 7] for v in range(3))

tab = {}
for tA in range(7):
    for s in range(7):
        for t in range(7):
            tab[(tA, s, t)] = R63(tA, s, t)
R63_0 = tab[(0, 0, 0)]
minval = min(tab.values())
argmins = [k for k, v in tab.items() if v == minval]
delta63 = R63_0 - minval
print("R63(0,0,0) =", ds(R63_0, 80), flush=True)
print("R63 min =", ds(minval, 80), "argmins(tA,s,t)=", argmins, flush=True)
print("delta63 =", ds(delta63, 80), flush=True)
# exact phase97/phase96 n63 string comparison
phase96 = "2.8400864301790019131509299025945620108826344324050824450144390853989307398615322012018489540609439901285516697660578547933174483865842102671042082971555487122759161200961621818094650779719365047318356222931975818642048786695377428797414725861446083365207503514"
ph = Decimal(phase96)
print("R63(0) - Phase97 exact n63 record =", ds(R63_0 - ph, 80), flush=True)
# float comparison to parent message values
parent_R630 = Decimal("2.8400864301789843")
parent_Rmin = Decimal("2.8394910939190785")
print("R63(0) - parent float value =", ds(R63_0 - parent_R630, 20), flush=True)
print("R63min - parent float value =", ds(minval - parent_Rmin, 20), flush=True)

# R42 checks
R42_00 = R42(0, 0); R42_min = min(R42(s, t) for s in range(7) for t in range(7))
arg42 = [(s, t) for s in range(7) for t in range(7) if R42(s, t) == R42_min]
print("R42(0,0) =", ds(R42_00, 80), "R42 min =", ds(R42_min, 80), "arg42", arg42, flush=True)
print("R42(0,0) - Phase98 exact =", ds(R42_00 - Decimal("1.893499825435048557702879896159101859081262841030536680751791"), 60), flush=True)

# ---------------------------------------------------------------- q vectors
def qvec(cc):
    Z = QZ[cc]
    return [L.poly_eval_weights(Qnz[cc][k], u) / Z for k in range(21)]
q21 = {cc: qvec(cc) for cc in range(7)}

def q63(tA, s, t):
    qy = q21[t]
    px = [Decimal(0)] * 21
    for a in range(3):
        qa = q21[(s + a - 1) % 7]
        pa = P10[t][a]
        px = [px[k] + pa * qa[k] for k in range(21)]
    pv = Px13(s, t)
    qo = [Decimal(0)] * 21
    for v in range(3):
        qv = q21[(tA + v - 1) % 7]
        pvv = pv[v]
        qo = [qo[k] + pvv * qv[k] for k in range(21)]
    return qy + px + qo

q0 = q63(0, 0, 0)
qt = q63(0, 0, 1)
qn = q63(0, 0, 6)
print("q(t=1)==q(t=6):", qn == qt, flush=True)
# fixed point
bestp = Decimal(0); bestk = None
terms = []
for k in range(63):
    if qt[k] > q0[k]:
        cand = q0[k] / (Decimal(1) - (qt[k] - q0[k]))
        terms.append((cand, k, q0[k], qt[k]))
terms.sort(reverse=True)
pstar63 = terms[0][0]; kstar = terms[0][1]
print("H63 fixed point p*63 =", ds(pstar63, 80), "at k", kstar, "lambda", ds(qt[kstar]-q0[kstar], 30), flush=True)
# compare with n21 p*
terms21 = []
for k in range(21):
    if q21[1][k] > q21[0][k]:
        terms21.append((q21[0][k] / (Decimal(1) - (q21[1][k] - q21[0][k])), k))
terms21.sort(reverse=True)
pstar21 = terms21[0][0]; kstar21 = terms21[0][1]
print("H21 fixed point p*21 =", ds(pstar21, 80), "at k", kstar21, "lambda", ds(q21[1][kstar21]-q21[0][kstar21], 30), flush=True)
print("p*63 - p*21 =", ds(pstar63 - pstar21, 60), flush=True)

gamma21 = (R0 - delta21 * pstar21) / Decimal(21)
gamma63 = (R63_0 - delta63 * pstar63) / Decimal(63)
print("gamma21 =", ds(gamma21, 80), flush=True)
print("gamma63 =", ds(gamma63, 80), flush=True)
print("gamma63 - gamma21 =", ds(gamma63 - gamma21, 80), flush=True)
print("ideal R63min/63 =", ds(minval / Decimal(63), 80), flush=True)
p_req = (R63_0 - Decimal(63) * gamma21) / delta63
print("required p for gamma21 with drop delta63 =", ds(p_req, 80), flush=True)
print("p*63 - p_req =", ds(pstar63 - p_req, 80), flush=True)
pmax63 = max(q0); pmax_idx = int(np.argmax([float(x) for x in q0]))
print("pmax of n63 coset 0 =", ds(pmax63, 60), "at", pmax_idx, flush=True)
rate_src = (R63_0 + R0 - delta21 * pmax63) / Decimal(84)
print("single-column F2(A=n21,B=n63) rate using pmax =", ds(rate_src, 80), "minus gamma21", ds(rate_src - gamma21, 80), flush=True)
# also best top-2 coordinates maybe
q0s = sorted([(float(x), k) for k, x in enumerate(q0)], reverse=True)
print("top q0 coords", q0s[:8], flush=True)

# enumerate all cosets with R63 < R63(0) among full F7^3 span combos
below = [(k, ds(v, 30)) for k, v in sorted(tab.items(), key=lambda kv: kv[1]) if v < R63_0]
print("cosets in span^3 with R63(t) < R63(0):", below, flush=True)

# higher cosets bounds constants from stored full n21 spectrum (audited Phase97/98)
Rspec = np.load(Path(__file__).resolve().parents[5]/"phase95/pod_e_entropy/members/c7-e-w1/outputs/spectrum_n21_Rphi.npy")
Rfloat0 = float(Rspec[0]); Rfloatmin = float(Rspec[L.COSET_CODES[1]])
loss_min = float(Rspec[(Rspec > Rfloat0 + 1e-12)].min() - Rfloat0)
print("spectrum float loss_min =", repr(loss_min), flush=True)
# margin of exclusion bound: loss_min - 2*delta vs 0
print("loss_min - 2*delta21 =", repr(loss_min - 2*float(delta21)), flush=True)

out = dict(
    method="exact integer Q(u) coefficients + 90-digit Decimal; independent MITM and Decimal trie DP",
    precision_digits=PREC, stats=dict(codes=L.COSET_CODES,
        sizes={str(cc): int(len(L.coset_rows(cc)[0])) for cc in range(7)}),
    QZ={str(cc): [int(x) for x in stats[f'cw_{cc}'].tolist()] for cc in range(7)},
    Z_equal_spread=ds(Zmax-Zmin, 80),
    R21={str(cc): ds(R21[cc], 80) for cc in range(7)},
    R21_audited_cache_diff=dict(c0=ds(abs(R0-audit_R[0]), 80), c1=ds(abs(Rmin-audit_R[1]), 80)),
    R63_zero=ds(R63_0, 80), R63_min=ds(minval, 80),
    argmins=[dict(tA=k[0], s=k[1], t=k[2]) for k in argmins],
    delta63=ds(delta63, 80),
    R63_zero_minus_phase97_exact=ds(R63_0 - ph, 80),
    R42_zero=ds(R42_00, 80), R42_min=ds(R42_min, 80),
    argmin_R42=[dict(s=s, t=t) for s, t in arg42],
    pstar21=ds(pstar21, 80), pstar63=ds(pstar63, 80),
    pstar63_minus_pstar21=ds(pstar63-pstar21, 80),
    kstar21=kstar21, kstar63=int(kstar),
    lambda21=ds(q21[1][kstar21]-q21[0][kstar21], 40),
    lambda63=ds(qt[kstar]-q0[kstar], 40),
    gamma21=ds(gamma21, 80), gamma63=ds(gamma63, 80),
    gamma63_minus_gamma21=ds(gamma63-gamma21, 80),
    ideal_rate63=ds(minval/Decimal(63), 80),
    p_required_for_gamma21=ds(p_req, 80),
    pstar63_minus_p_required=ds(pstar63-p_req, 80),
    pmax63=ds(pmax63, 60), pmax63_coord=pmax_idx,
    rate_F2_A21_Bn63=ds(rate_src, 80),
    rate_F2_A21_Bn63_minus_gamma21=ds(rate_src-gamma21, 80),
    cosets_below_R63_zero=below,
    spectrum_float=dict(R0=Rfloat0, Rmin=Rfloatmin, loss_min=loss_min),
    P10={str(cc): [ds(x, 60) for x in P10[cc]] for cc in range(7)},
    P13={str(cc): [ds(x, 60) for x in P13[cc]] for cc in range(7)},
    q0=[ds(x, 100) for x in q0], qt=[ds(x, 100) for x in qt],
    q21_zero={str(cc): [ds(x, 100) for x in q21[cc]] for cc in range(7)},
    elapsed=round(time.time()-t0, 2),
)
(OUT/"03_n63_exact.json").write_text(json.dumps(out, indent=1))
print("saved", OUT/"03_n63_exact.json", "elapsed", out["elapsed"], flush=True)
