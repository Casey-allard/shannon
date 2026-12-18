"""Red-team evidence for X06 / X06b (F05 x F21 fusion).

Checks, at n=2 only (finite diagnostics; no Theta claim):
 1. all maximum independent sets of C7 strong-product C7: count, coordinate fibers,
    relative 1-coordinate defect under uniform mu0;
 2. B_2 = C2 wr S_2 isotypic projectors are homogeneous in C2-sign degree |beta|,
    hence P_{alpha,beta} Q_S = 0 when |beta| > |S| (the card's dictionary), by
    simultaneous block diagonalisation of the class sums on L^2(Z7^2);
 3. R6 and the block Littlewood-Paley ratio for one n=2 maximum code;
 4. the proposed tilt nu* is reflection-symmetric with mean 3, variance 4, and
    has zero weights at 1 and 5.

Run: python3 -B X06_evidence.py
"""
import numpy as np
from collections import Counter

# ---------- 1. maximum independent sets of C7 strong-product C7 ----------
V = [(a, b) for a in range(7) for b in range(7)]
idx = {v: i for i, v in enumerate(V)}


def diff(a, b):
    return (a - b) % 7 in (0, 1, 6)


adjG = [0] * 49
for i, (a, b) in enumerate(V):
    for j, (c, d) in enumerate(V):
        if i != j and diff(a, c) and diff(b, d):
            adjG[i] |= 1 << j
comp = [((1 << 49) - 1) ^ adjG[i] ^ (1 << i) for i in range(49)]

best = [0]
sols = []


def bk(R, P, X):
    if not P and not X:
        c = R.bit_count()
        if c > best[0]:
            best[0] = c
            sols.clear()
            sols.append(R)
        elif c == best[0]:
            sols.append(R)
        return
    UX = P | X
    u = None
    bestc = -1
    tmp = UX
    while tmp:
        b = tmp & -tmp
        i = b.bit_length() - 1
        tmp ^= b
        c = (P & comp[i]).bit_count()
        if c > bestc:
            bestc, u = c, i
    cand = P if u is None else P & ~comp[u]
    while cand:
        b = cand & -cand
        v = b.bit_length() - 1
        cand ^= b
        bk(R | b, P & comp[v], X & comp[v])
        P &= ~b
        X |= b


bk(0, (1 << 49) - 1, 0)
sets = [[V[i] for i in range(49) if R >> i & 1] for R in sols]
print("alpha(C7^2) =", best[0], " #maximum independent sets =", len(sets))
profiles = Counter()
for S in sets:
    ca = Counter(a for a, b in S)
    cb = Counter(b for a, b in S)
    profiles[(tuple(sorted(ca.values())), tuple(sorted(cb.values())))] += 1
print("coordinate fiber profiles over all max sets:", dict(profiles))
rel = sorted({abs(7 * n - 10) / 10 for S in sets
              for n in list(Counter(a for a, b in S).values())
              + list(Counter(b for a, b in S).values())})
print("possible 1-coordinate relative mu0 defects on max sets:", rel,
      " max:", max(rel))

# ---------- 2. B_2 isotypic projectors vs C2-sign degree ----------
rng = np.random.default_rng(0)
elems = [(e1, e2, p) for e1 in (0, 1) for e2 in (0, 1) for p in (0, 1)]


def apply(g, x):
    e1, e2, p = g
    a, b = x
    if p:
        a, b = b, a
    if e1:
        a = (7 - a) % 7
    if e2:
        b = (7 - b) % 7
    return (a, b)


perm_of = {tuple(apply(g, y) for y in V): gi for gi, g in enumerate(elems)}
table = {}
for gi, g in enumerate(elems):
    for hi, h in enumerate(elems):
        table[(gi, hi)] = perm_of[tuple(apply(g, apply(h, y)) for y in V)]
Rho = []
for g in elems:
    M = np.zeros((49, 49))
    for y in V:
        M[idx[apply(g, y)], idx[y]] = 1.0
    Rho.append(M)
seen = set()
classes = []
for gi in range(8):
    if gi in seen:
        continue
    cl = set()
    for hi in range(8):
        hinv = next(k for k in range(8) if table[(hi, k)] == 0 and table[(k, hi)] == 0)
        cl.add(table[(hi, table[(gi, hinv)])])
    seen |= cl
    classes.append(sorted(cl))
Z = [sum(Rho[g] for g in c) for c in classes]
w = rng.normal(size=len(classes))
Mcomb = sum(wi * Zi for wi, Zi in zip(w, Z))
vals, vecs = np.linalg.eigh(Mcomb)
groups = []
used = np.zeros(len(vals), bool)
for i in range(len(vals)):
    if used[i]:
        continue
    ids = [j for j in range(len(vals)) if abs(vals[j] - vals[i]) < 1e-7]
    for j in ids:
        used[j] = True
    groups.append(ids)
Projs = [vecs[:, ids] @ vecs[:, ids].T for ids in groups]
I = np.eye(49)
Sflip = []
for i in range(2):
    M = np.zeros((49, 49))
    for y in V:
        z = list(y)
        z[i] = (7 - z[i]) % 7
        M[idx[tuple(z)], idx[y]] = 1
    Sflip.append(M)
Pplus = [(I + Sflip[i]) / 2 for i in range(2)]
Pminus = [(I - Sflip[i]) / 2 for i in range(2)]
Bideg = {0: Pplus[0] @ Pplus[1],
         1: Pminus[0] @ Pplus[1] + Pplus[0] @ Pminus[1],
         2: Pminus[0] @ Pminus[1]}
print("B_2 class sizes:", [len(c) for c in classes])
print("isotypic block dims:", sorted(round(float(np.trace(P)), 3) for P in Projs))
print("idempotence/orthogonality max err:", max(
    np.abs(Projs[i] @ Projs[j] - (Projs[i] if i == j else 0)).max()
    for i in range(len(Projs)) for j in range(len(Projs))))
deg = {}
for i, P in enumerate(Projs):
    wts = [float(np.trace(P @ Bideg[k])) for k in (0, 1, 2)]
    deg[i] = max((0, 1, 2), key=lambda k: wts[k])
    print("block dim", round(float(np.trace(P)), 2), "V_- degree weights:", [round(q, 6) for q in wts])
A = []
for i in range(2):
    M = np.zeros((49, 49))
    for y in V:
        for t in range(7):
            z = list(y)
            z[i] = t
            M[idx[tuple(z)], idx[y]] += 1 / 7
    A.append(M)
Q = {}
for S in [(), (0,), (1,), (0, 1)]:
    op = np.eye(49)
    for i in range(2):
        op = op @ ((I - A[i]) if i in S else A[i])
    Q[S] = op
bad = max(float(np.abs(Projs[i] @ Q[S]).max())
          for i in range(len(Projs)) for S in Q if len(S) < deg[i])
good = max(float(np.abs(Projs[i] @ Q[S]).max())
           for i in range(len(Projs)) for S in Q if len(S) >= deg[i])
print("max |P Q_S| when |S| < |beta| (must be 0):", bad)
print("max |P Q_S| when |S| >= |beta| (allowed):", good)

# ---------- 3. R6 and block LP ratio for one max n=2 code ----------
A2 = 1 + 2 * np.cos(2 * np.pi / 7)
kern = np.zeros(7)
kern[0] = 1 / (1 + 2 * A2)
kern[1] = A2 / (1 + 2 * A2)
kern[6] = A2 / (1 + 2 * A2)
Tm = np.array([[kern[(x - y) % 7] for y in range(7)] for x in range(7)])
T2 = np.kron(Tm, Tm)
S0 = sets[0]
x = np.zeros(49)
for (a, b) in S0:
    x[idx[(a, b)]] = 1 / 10
y = 49 * T2 @ x - 1
m2 = float(np.mean(y ** 2))
m6 = float(np.mean(y ** 6))
print("one max n=2 code: |C|=", len(S0), " m2=", m2, " m6=", m6,
      " R6=", m6 / (15 * m2 ** 3))
num6 = sum(float(np.sum(np.abs(P @ y) ** 6)) ** (1 / 6) for P in Projs)
den2 = sum(float(np.linalg.norm(P @ y)) for P in Projs)
print("block LP ratio (sum ||P y||6)/(sum ||P y||2) =", num6 / den2)

# ---------- 4. the proposed nu* ----------
wts = {0: 0.2, 1: 0.0, 2: 0.2, 3: 0.2, 4: 0.2, 5: 0.0, 6: 0.2}
mean = sum(a * p for a, p in wts.items())
second = sum(a * a * p for a, p in wts.items())
print("nu* sum", sum(wts.values()), " mean", mean, " variance", second - mean ** 2,
      " reflection-symmetric:",
      all(abs(wts[a] - wts[(6 - a) % 7]) < 1e-12 for a in wts),
      " zero-weight coords:", [a for a in wts if wts[a] == 0])
