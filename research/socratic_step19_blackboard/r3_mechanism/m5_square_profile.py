"""r3 m5: profile f(w)=sqrt(alpha_w(C5^2)) vs theta_w(C5) over weights.
 (i) enumerate all maximal independent sets of C5^2 (brute force over 2^25 is too big -> clique-free search by recursion)
 (ii) region where theta_w > f(w);  (iii) convexity test of f along random segments (spectral points restricted to
 blow-ups of C5 are convex, homogeneous, monotone in w)."""
import itertools, numpy as np, cvxpy as cp
V = [(a, b) for a in range(5) for b in range(5)]
def adj1(a, b): return (a - b) % 5 in (1, 4)
def conf(u, v): return u != v and all(p == q or adj1(p, q) for p, q in zip(u, v))
N = {u: {v for v in V if conf(u, v)} for u in V}
maxsets = []
def bk(R, P, X):
    if not P and not X: maxsets.append(frozenset(R)); return
    for v in list(P):
        bk(R | {v}, {p for p in P if p != v and p not in N[v]}, {q for q in X if q != v and q not in N[v]})
        P = P - {v}; X = X | {v}
bk(set(), set(V), set())
sizes = {}
for S in maxsets: sizes[len(S)] = sizes.get(len(S), 0) + 1
print("maximal independent sets of C5^2 by size:", sizes)
def f(w): return np.sqrt(max(sum(w[a] * w[b] for a, b in S) for S in maxsets))
def theta(w):
    B = cp.Variable((5, 5), symmetric=True); s = np.sqrt(np.array(w, float))
    p = cp.Problem(cp.Maximize(cp.sum(cp.multiply(np.outer(s, s), B))), [B >> 0, cp.trace(B) == 1] + [B[i, (i+1) % 5] == 0 for i in range(5)])
    p.solve(solver="CLARABEL"); return p.value
rng = np.random.default_rng(1)
gaps = []
for t in range(300):
    w = rng.uniform(0.2, 1.0, 5); gaps.append((theta(w) - f(w)) / theta(w))
gaps = np.array(gaps)
print(f"random w: rel gap (theta-f)/theta  min={gaps.min():.2e} median={np.median(gaps):.2e} max={gaps.max():.2e}; #gap<1e-7: {(gaps<1e-7).sum()}")
for eps in [0.3, 0.1, 0.03, 0.01]:
    vals = []
    for t in range(40):
        v = rng.normal(size=5); v -= v.mean(); w = 1 + eps * v / np.abs(v).max()
        vals.append((theta(w) - f(w)) / eps**2)
    print(f"near-uniform eps={eps}: (theta-f)/eps^2 min={min(vals):.4f} max={max(vals):.4f}")
viol = 0
for t in range(3000):
    w1, w2 = rng.uniform(0.1, 1, 5), rng.uniform(0.1, 1, 5)
    if f((w1 + w2) / 2) > (f(w1) + f(w2)) / 2 + 1e-12: viol += 1
print("convexity violations of f on random midpoints:", viol, "/ 3000")
# explicit near-uniform violation search
best = 0
for t in range(20000):
    w1 = 1 + 0.2 * rng.normal(size=5); w2 = 1 + 0.2 * rng.normal(size=5)
    if (w1 <= 0).any() or (w2 <= 0).any(): continue
    d = f((w1 + w2) / 2) - (f(w1) + f(w2)) / 2
    if d > best: best, arg = d, (w1, w2)
print("max midpoint excess of f (convexity violation size):", best)
if best > 0: print("  witness", np.round(arg[0], 4), np.round(arg[1], 4))
