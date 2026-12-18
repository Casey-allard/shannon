"""X12 red-team evidence (2026-12-18): n=2 flag cone feasibility at the Delsarte optimizer.

Computes: (1) n=2 Delsarte type-LP optimum; (2) type-constant T LP at M=theta^2
(103 pair orbits under the T symmetry group); (3) full type-constant C_2^flag SDP
(181 P-orbits, P>=0, seven 49x49 PSD blocks for the seven nonedge nonzero a-types,
P(a,b)>=0 for the two edge a-types) with the missing identities P(a,a)=r(a),
P(b,b)=r(b), T(0,b)=r(b) added; (4) independent verification of the reported solution.
Reconstruction of the P/T values from the SDP solution is in verify_sdp3.py logic below.
Requires numpy, scipy, cvxpy (CLARABEL/SCS).
"""
import itertools, json, math, time
import numpy as np
from scipy.optimize import linprog
import cvxpy as cp

# ---------- types / difference arithmetic ----------
def typ(diff):
    return tuple(sorted((min(a % 7, (-a) % 7) for a in diff), reverse=True))
X = [(a, b) for a in range(7) for b in range(7)]
idx = {x: i for i, x in enumerate(X)}
types = sorted(set(typ(c) for c in X), reverse=True)      # 10 D7-wr-S2 types
tid = {t: i for i, t in enumerate(types)}
def add(a, b): return ((a[0] + b[0]) % 7, (a[1] + b[1]) % 7)
def sub(a, b): return ((a[0] - b[0]) % 7, (a[1] - b[1]) % 7)
def neg(a): return ((-a[0]) % 7, (-a[1]) % 7)
def cswap(a): return (a[1], a[0])
def csign(a): return ((-a[0]) % 7, a[1])
EDGE = {(1, 1), (1, 0)}

# ---------- 1. Delsarte type LP at n=2 ----------
N = 49
A = np.zeros((len(types), N, N)); Nt = np.zeros(len(types), int)
for i, x in enumerate(X):
    for j, y in enumerate(X):
        t = tid[typ(sub(x, y))]; A[t, i, j] = 1.0
Nt = A[:, 0, :].sum(1).astype(int)
a = cp.Variable(len(types)); Xa = sum((a[i] / Nt[i]) * A[i] for i in range(len(types)))
cons = [a[tid[(0, 0)]] == 1, a[[i for i, t in enumerate(types) if t in EDGE]] == 0, a >= 0, Xa >> 0]
prob = cp.Problem(cp.Maximize(cp.sum(a)), cons); prob.solve(solver='CLARABEL')
M = float(prob.value); astar = a.value
r = np.array([M * astar[i] / Nt[i] for i in range(len(types))])
print("Delsarte LP optimum", M, " theta^2", 3.3176672073940954 ** 2)
print("types", types); print("r", np.round(r, 8).tolist())
assert abs(M - 3.3176672073940954 ** 2) < 1e-6

# ---------- 2. orbit machinery ----------
def make_orbits(gens):
    seen = set(); orbs = []; oid = {}
    for u in X:
        for v in X:
            if (u, v) in seen: continue
            O = set(); st = [(u, v)]
            while st:
                p = st.pop()
                if p in O: continue
                O.add(p)
                for g in gens: st.append(g(*p))
            seen |= O
            for p in O: oid[p] = len(orbs)
            orbs.append(O)
    return orbs, oid
gensP = [lambda p, q: (neg(p), neg(q)), lambda p, q: (cswap(p), cswap(q)),
         lambda p, q: (csign(p), csign(q)), lambda p, q: (q, p)]
orbsP, orbP = make_orbits(gensP); nP = len(orbsP)
gensT = gensP + [lambda p, q: (neg(p), q), lambda p, q: (p, neg(q))]
orbsT, orbT = make_orbits(gensT); nT = len(orbsT)
print("P orbits", nP, "T orbits", nT)

# ---------- 3. T LP at r ----------
rows = []; rhs = []
for t, tr in enumerate(types):
    d = next(c for c in X if typ(c) == tr)
    row = np.zeros(nT)
    for e in X: row[orbT[(d, e)]] += 1
    rows.append(row); rhs.append(r[t] ** 2)
rows = np.array(rows); rhs = np.array(rhs)
ub = []
for O in orbsT:
    vals = []
    for d, e in O:
        vals += [r[tid[typ(d)]], r[tid[typ(e)]], r[tid[typ(add(d, e))]]]
        if typ(d) in EDGE or typ(e) in EDGE or typ(add(d, e)) in EDGE or typ(sub(d, e)) in EDGE:
            vals.append(0.0)
    ub.append(min(vals))
ub = np.array(ub)
res = linprog(np.zeros(nT), A_eq=rows, b_eq=rhs, bounds=[(0, u) for u in ub], method='highs')
print("T LP at theta^2:", res.status, res.message)
assert res.status == 0

# ---------- 4. full type-constant C_2^flag SDP ----------
seen = set(); ao = []
for u in X:
    if u in seen: continue
    O = set(); st = [u]
    while st:
        p = st.pop()
        if p in O: continue
        O.add(p)
        for f in [neg, cswap, csign]: st.append(f(p))
    seen |= O; ao.append(O)
reps = [sorted(O)[0] for O in ao if typ(sorted(O)[0]) not in ((0, 0),) + tuple(EDGE)]
edgereps = [sorted(O)[0] for O in ao if typ(sorted(O)[0]) in EDGE]
print("a reps", reps, "edge reps", edgereps)

p = cp.Variable(nP); t = cp.Variable(nT)
cons = [p >= 0, t >= 0, t <= ub, rows @ t == rhs]
for b in X: cons.append(t[orbT[((0, 0), b)]] == r[tid[typ(b)]])      # T(0,b)=r(b)
Pmat = 0
for o, O in enumerate(orbsP):
    E = np.zeros((49, 49))
    for (u, v) in O: E[idx[u], idx[v]] = 1.0
    Pmat = Pmat + p[o] * E
cons.append(Pmat >> 0)                                                # a=0 block is P
for u in X:
    cons.append(p[orbP[(u, (0, 0))]] == r[tid[typ(u)]])               # P(a,0)=r(a)
    cons.append(p[orbP[(u, u)]] == r[tid[typ(u)]])                    # P(a,a)=r(a)
for u in edgereps:                                                    # edge-a blocks PSD
    for b in X: cons.append(p[orbP[(u, b)]] >= 0)
Gs = []
for u in reps:
    G = cp.Variable((49, 49), symmetric=True); Gs.append(G); cons.append(G >> 0)
    for b in X:
        cons.append(G[idx[b], idx[b]] == p[orbP[(u, b)]] / M)         # G^a_bb = P(a,b)/N
        cons.append(G[idx[b], idx[add(u, b)]] == t[orbT[(u, b)]] / M) # G^a_{b,a+b} = T(a,b)/N
prob = cp.Problem(cp.Minimize(0), cons)
t0 = time.time(); prob.solve(solver='CLARABEL'); print("SDP CLARABEL", prob.status, "time", time.time() - t0)
assert prob.status == 'optimal'
pv, tv = p.value, t.value
print("min P orbit", pv.min(), "min T orbit", tv.min())
np.save('/tmp/X12_evidence_p.npy', pv); np.save('/tmp/X12_evidence_t.npy', tv)

# ---------- 5. independent verification ----------
P = np.zeros((49, 49)); T = np.zeros((49, 49))
for i, u in enumerate(X):
    for j, v in enumerate(X):
        P[i, j] = pv[orbP[(u, v)]]; T[i, j] = tv[orbT[(u, v)]]
rs = np.array([r[tid[typ(u)]] for u in X])
print("min eig P", np.linalg.eigvalsh(P).min())
print("max |P(a,0)-r(a)|", np.abs(P[:, idx[(0, 0)]] - rs).max())
print("max |P(a,a)-r(a)|", np.abs(np.diag(P) - rs).max())
print("max |T(0,b)-r(b)|", np.abs(T[idx[(0, 0)], :] - rs).max())
print("max |sum_e T(d,e)-r(d)^2|", np.abs(T.sum(1) - rs ** 2).max())
# R2 dominance/zero violations and CS violations (tolerance 1e-6 for solver noise)
viol = 0; bad = 0
for i, u in enumerate(X):
    for j, v in enumerate(X):
        if T[i, j] > min(rs[i], rs[j], rs[idx[add(u, v)]]) + 1e-6: viol += 1
        lhs = T[i, j] ** 2; rhs2 = P[i, j] * P[i, idx[add(u, v)]]
        if rhs2 > 1e-12:
            if lhs > rhs2 * (1 + 1e-6): bad += 1
        elif lhs > 1e-9: bad += 1
print("R2 violations", viol, "CS violations", bad)
# 7-cycle angle-polygon test
worst = -1e9; ncyc = 0
for u in X:
    if u == (0, 0): continue
    seen = set()
    for b0 in X:
        if b0 in seen: continue
        cyc = []; b = b0
        for k in range(7): cyc.append(b); seen.add(b); b = add(b, u)
        d = [P[idx[u], idx[b]] / M for b in cyc]; tt = [T[idx[u], idx[b]] / M for b in cyc]
        c = []
        for k in range(7):
            if d[k] <= 1e-12 or d[(k + 1) % 7] <= 1e-12: c.append(0.0)
            else: c.append(tt[k] / math.sqrt(d[k] * d[(k + 1) % 7]))
        th = np.arccos(np.clip(c, -1, 1))
        worst = max(worst, float(np.max(th - (th.sum() - th)))); ncyc += 1
print("cycles", ncyc, "max angle-polygon margin (<=0 means feasible):", worst)
