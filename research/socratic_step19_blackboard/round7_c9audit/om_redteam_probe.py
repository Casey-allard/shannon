"""Seat Omega, round 7: two small probes (own code; nothing imported from other seats).

P1 (red team of Gamma-2 (ii)/(iii)): the Gamma-2 ghost p on Z7^2 (spec copied from the board
    post, values only) and its tensor square on Z7^4 (400 lines).  For EVERY line, independently of
    Gamma's convolution argument, search phases for phi(x) = 1 + sum_t 2 sqrt(P_t) cos(2 pi t x/7 + th_t)
    and report the best min phi; then apply the epsilon-floor (j=2) and re-check positivity and the
    norm floor prod_t P'_t >= s^-6.
P2 (C9 section 18 follow-up): sparse points of the optimal face of TH(complement of C9 x C9),
    i.e. candidate proper parts S of C9^2 with theta(C9bar^{*2}[S]) = thetabar^2; report sizes and
    check balance theta(C9^2[S]) = |S|(th/9)^2 and the floor |S| >= 9.
"""
import itertools
import math
import numpy as np
import cvxpy as cp

rng = np.random.default_rng(7)
# ---------------- P1 ----------------
c = math.cos(math.pi / 7)
q = 1 / (2 * c)
th = 7 * c / (1 + c)
def p1(x):
    a, b = x[0] % 7, x[1] % 7
    A = {0: 0, 1: 1, 6: 1, 2: 2, 5: 2, 3: 3, 4: 3}
    u, v = A[a], A[b]
    if (u, v) == (0, 0):
        return th**2
    if {u, v} == {0, 3}:
        return (2 * q - 1) * th**2
    if {u, v} == {1, 3}:
        return (q * q - q + 0.5) * th**2
    if {u, v} == {2, 3}:
        return (q - 0.5) * th**2
    if (u, v) == (3, 3):
        return q * q * (1 - q) * th**2
    return 0.0
Z2 = list(itertools.product(range(7), repeat=2))
P = {x: p1(x) for x in Z2}
f = {d: sum(P[x] * math.cos(2 * math.pi * (d[0] * x[0] + d[1] * x[1]) / 7) for x in Z2) / 49 for d in Z2}
edges = [d for d in Z2 if d != (0, 0) and all(min(v, 7 - v) <= 1 for v in d)]
print(f"P1 ghost: f(0)={f[(0,0)]:.12f} max|f on edges|={max(abs(f[d]) for d in edges):.2e} min f={min(f.values()):.2e} "
      f"sum f={sum(f.values()):.10f} theta^2={th**2:.10f} min p={min(P.values()):.3e}")

grid = np.linspace(0, 2 * np.pi, 36, endpoint=False)
T1, T2, T3 = np.meshgrid(grid, grid, grid, indexing="ij")
X = np.arange(7)
def best_min(trip):
    amps = 2 * np.sqrt(np.maximum(trip, 0))
    phi = np.ones(T1.shape + (7,))
    for t, (a, Th) in enumerate(zip(amps, (T1, T2, T3)), start=1):
        phi = phi + a * np.cos(2 * np.pi * t * X / 7 + Th[..., None])
    mins = phi.min(axis=-1)
    i = np.unravel_index(np.argmax(mins), mins.shape)
    return mins[i], (grid[i[0]], grid[i[1]], grid[i[2]])

def lines(dim):
    reps = []
    for xi in itertools.product(range(7), repeat=dim):
        if any(xi):
            first = next(v for v in xi if v)
            if first == 1:
                reps.append(xi)
    return reps

def ptensor(xi, j):
    v = 1.0
    for b in range(j):
        v *= P[(xi[2 * b], xi[2 * b + 1])]
    return v

for j in (() if __import__('os').environ.get('SKIP_P1') else (1, 2)):
    L = lines(2 * j)
    p0 = th ** (2 * j)
    worst = (9, None)
    nzero = 0
    for xi in L:
        trip = np.array([ptensor(tuple((t * v) % 7 for v in xi), j) / p0 for t in (1, 2, 3)])
        if np.all(trip < 1e-15):
            nzero += 1
            continue
        m, _ = best_min(trip)
        if m < worst[0]:
            worst = (m, xi, trip)
    print(f"P1 j={j}: {len(L)} lines, {nzero} with zero triple; worst best-min over lines = {worst[0]:.4f} at {worst[1]} triple {np.round(worst[2],6)}")
    if j == 2:
        eps = 2 * th ** (-4)
        s = (1 - eps) * p0 + eps
        worst2, worstnorm = 9, 9
        for xi in L:
            trip = np.array([ptensor(tuple((t * v) % 7 for v in xi), j) / p0 for t in (1, 2, 3)])
            lamb = (1 - eps) * p0 / s
            tp = lamb * trip + (1 - lamb)
            m, _ = best_min(tp)
            worst2 = min(worst2, m)
            worstnorm = min(worstnorm, float(np.prod(tp)) * s**6)
        print(f"P1 j=2 with eps-floor (eps={eps:.5f}, s={s:.4f}): worst best-min {worst2:.4f}; min_lines prod(P')*s^6 = {worstnorm:.3e} (needs >= 1)")

# ---------------- P2 ----------------
n9 = 9
V = list(itertools.product(range(n9), repeat=2))
idx = {v: i for i, v in enumerate(V)}
def adj9(a, b):
    return a != b and all(min((x - y) % 9, (y - x) % 9) <= 1 for x, y in zip(a, b))
nonadj = [(idx[a], idx[b]) for a, b in itertools.combinations(V, 2) if not adj9(a, b)]   # edges of complement H
adjE = [(idx[a], idx[b]) for a, b in itertools.combinations(V, 2) if adj9(a, b)]
def th_body(n, E, obj, extra=None):
    Y = cp.Variable((n + 1, n + 1), PSD=True)
    x = cp.diag(Y)[1:]
    cons = [Y[0, 0] == 1] + [Y[0, i + 1] == Y[i + 1, i + 1] for i in range(n)]
    cons += [Y[u + 1, v + 1] == 0 for (u, v) in E]
    if extra is not None:
        cons += extra(x)
    pr = cp.Problem(obj(x), cons)
    import warnings
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        pr.solve(solver="CLARABEL")
    if w:
        print(f"   [solver note: {pr.status}; {str(w[0].message)[:40]}]")
    return pr.value, np.array(x.value).ravel()
c9 = math.cos(math.pi / 9)
th9 = 9 * c9 / (1 + c9)
val, x0 = th_body(81, nonadj, lambda x: cp.Maximize(cp.sum(x)))
print(f"P2 theta(C9bar^*2) = {val:.8f}  vs 81/th9^2 = {81/th9**2:.8f}")
sizes = []
for trial in range(4):
    cvec = rng.random(81)
    v2, xs = th_body(81, nonadj, lambda x: cp.Minimize(cvec @ x), extra=lambda x: [cp.sum(x) >= val - 1e-6])
    S = [i for i in range(81) if xs[i] > 1e-4]
    sub = {i: k for k, i in enumerate(S)}
    Esub_H = [(sub[u], sub[v]) for (u, v) in nonadj if u in sub and v in sub]
    Esub_G = [(sub[u], sub[v]) for (u, v) in adjE if u in sub and v in sub]
    tH, _ = th_body(len(S), Esub_H, lambda x: cp.Maximize(cp.sum(x)))
    tG, _ = th_body(len(S), Esub_G, lambda x: cp.Maximize(cp.sum(x)))
    sizes.append(len(S))
    print(f"P2 trial {trial}: |S|={len(S)} theta(Hbar[S])={tH:.6f} (target {81/th9**2:.6f}); theta(C9^2[S])={tG:.6f} vs |S|(th/9)^2={len(S)*(th9/9)**2:.6f}")
print("P2 support sizes:", sizes)
