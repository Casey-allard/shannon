"""Lift-restricted Las2 on C7 x C7 (strong product), translation-orbit variables.
Vertices (i,h): i = new C7 coordinate, h = fibre (old graph H = C7).
Variants:
  A  unrestricted Las2 (control; Stage 38 value 10.016679)
  B  blow-up control: y = 0 on any set with two points in adjacent fibres (lexicographic product H[C7]); r8 s7.2 predicts 9
  C  lift: fibre-count moments on independent fibre sets T match lam_|T| * yH(T),
     yH = uniform mixture of the 7 maximum independent sets of C7 (Las2(C7)=3 optimum); maximise value = 3*lam_1
Conjecture M's lift shape needs C >= theta*3 = 9.953.
"""
import itertools, math, sys
import numpy as np, cvxpy as cp

q = 7
theta = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
V = [(i, h) for i in range(q) for h in range(q)]
def cyc(a, b): return min((a - b) % q, (b - a) % q)
def adj(u, v):
    if u == v: return False
    return cyc(u[0], v[0]) <= 1 and cyc(u[1], v[1]) <= 1
def indep(S): return not any(adj(u, v) for u, v in itertools.combinations(S, 2))
def canon(S):
    best = None
    for a in range(q):
        for b in range(q):
            t = tuple(sorted(((i + a) % q, (h + b) % q) for i, h in S))
            if best is None or t < best: best = t
    return best

# Translation-orbit row reps: singles -> (0,0); pairs -> {0,d}, one d per +-class, non-adjacent
O = (0, 0)
def tr(S, t): return tuple(sorted(((i + t[0]) % q, (h + t[1]) % q) for i, h in S))
dreps = []
for d in V:
    if d == O or adj(O, d): continue
    nd = ((-d[0]) % q, (-d[1]) % q)
    if nd not in dreps: dreps.append(d)
reps = [(O,)] + [tuple(sorted((O, d))) for d in dreps]
m = len(reps)
orb = {(): 0}
def var(u):
    u = tuple(sorted(set(u)))
    if len(u) > 4 or not indep(u): return None
    return orb.setdefault(canon(u), len(orb))
T = [(a, b) for a in range(q) for b in range(q)]
entries = {}   # (r, s, t) -> var index
for r in range(m):
    for s_ in range(m):
        for t in T:
            k = var(reps[r] + tr(reps[s_], t))
            if k is not None: entries[(r, s_, t)] = k
nv = len(orb)
print(f"row_orbits={m} orbit_vars={nv}", flush=True)
w = np.exp(2j * np.pi / q)
blocks = []   # per frequency k (half + self-conjugate): complex coefficient tensor C[r,s,var]
for kf in T:
    nk = ((-kf[0]) % q, (-kf[1]) % q)
    if nk < kf: continue
    C = np.zeros((m, m, nv), dtype=complex)
    for (r, s_, t), k in entries.items():
        C[r, s_, k] += w ** (kf[0] * t[0] + kf[1] * t[1])
    blocks.append((kf, C))
first = np.zeros((m, nv))
for s_ in range(m): first[s_, orb[canon(reps[s_])]] = q   # <empty | e_s^0> = 7 y(rep_s)

def psd_constraints(y):
    cons = []
    for kf, C in blocks:
        Re = cp.reshape(C.real.reshape(m * m, nv) @ y, (m, m), order="C")
        Im = cp.reshape(C.imag.reshape(m * m, nv) @ y, (m, m), order="C")
        if kf == O:
            f = cp.reshape(first @ y, (m, 1), order="C")
            cons.append(cp.bmat([[cp.reshape(y[0], (1, 1), order="C"), f.T], [f, Re]]) >> 0)
        else:
            cons.append(cp.bmat([[Re, -Im], [Im, Re]]) >> 0)
    return cons

# yH: uniform over the 7 sets {a, a+2, a+4}
maxsets = [frozenset(((a) % q, (a + 2) % q, (a + 4) % q)) for a in range(q)]
def yH(T): return sum(1 for s in maxsets if set(T) <= s) / 7.0
indepH = [T for r in (1, 2, 3) for T in itertools.combinations(range(q), r)
          if all(cyc(a, b) >= 2 for a, b in itertools.combinations(T, 2))]

def solve(variant, solver):
    y = cp.Variable(nv)
    cons = [y[0] == 1] + psd_constraints(y)
    lam = None
    if variant == "B":
        for c, k in orb.items():
            if any(cyc(u[1], v[1]) == 1 for u, v in itertools.combinations(c, 2)):
                cons.append(y[k] == 0)
    if variant == "C":
        lam = cp.Variable(3)
        for T in indepH:
            coef = np.zeros(nv)
            for labels in itertools.product(range(q), repeat=len(T)):
                S = tuple(sorted(zip(labels, T)))
                coef[orb[canon(S)]] += 1.0
            cons.append(coef @ y == lam[len(T) - 1] * yH(T))
    prob = cp.Problem(cp.Maximize(q * q * y[orb[canon(((0, 0),))]]), cons)
    prob.solve(solver=solver, **({"eps": 1e-6, "max_iters": 200000} if solver == cp.SCS else {}))
    return prob.value, (None if lam is None else lam.value)

# Diagnostic: fibre-count moments E[z_h z_h'] of the UNRESTRICTED optimum (z_h = number of chosen points in fibre h)
y = cp.Variable(nv)
prob = cp.Problem(cp.Maximize(q * q * y[orb[canon(((0, 0),))]]), [y[0] == 1] + psd_constraints(y))
prob.solve(solver=cp.SCS, eps=1e-6, max_iters=200000)
yv = y.value
def mom(Tset):
    tot = 0.0
    for labels in itertools.product(range(q), repeat=len(Tset)):
        S = tuple(sorted(set(zip(labels, Tset))))
        if len(S) == len(Tset) and indep(S): tot += yv[orb[canon(S)]]
    return tot
def within(h):   # E[z_h (z_h - 1)] : ordered pairs inside one fibre
    return sum(yv[orb[canon(((i, h), (j, h)))]] for i in range(q) for j in range(q) if i != j and indep(((i, h), (j, h))))
print(f"unrestricted value={prob.value:.6f}")
print(f"E[z]={mom((0,)):.6f}  E[z(z-1)] within fibre={within(0):.6f}")
for d in (1, 2, 3):
    print(f"fibre distance {d}: E[z_0 z_d]={mom((0, d)):.6f}   ratio to E[z]^2={mom((0, d)) / mom((0,))**2:.6f}")
