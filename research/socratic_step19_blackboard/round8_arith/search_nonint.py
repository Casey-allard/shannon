"""As search_small, but only genuinely non-integral matrices (e_1 < k) are scored;
reports best beta and the smallest one-copy count #{e<=k} seen."""
import sys, random, math
from padic_schatten import smith_vals, beta, cycle_edges
from search_small import randentry
g, p, k, seed, iters = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
nv = int(g[1:]); E = sorted(cycle_edges(nv)); m = 14
random.seed(seed)
def fresh():
    A = [[0] * nv for _ in range(nv)]
    for a in range(nv): A[a][a] = p ** k * random.choice([u for u in range(1, 3 * p) if u % p])
    for (a, b) in E: A[a][b] = randentry(p, m, 5) if random.random() < 0.8 else 0
    return A
def score(A):
    ev = smith_vals(A, p, m)
    if ev[0] >= k: return 99.0, ev
    return beta(ev, k, m)[0], ev
best = (99, None, None); mincount = (99, None)
A = fresh(); s, ev = score(A)
for it in range(iters):
    B = [r[:] for r in A]
    a, b = random.choice(E)
    B[a][b] = randentry(p, m, 5) if random.random() < 0.85 else 0
    s2, ev2 = score(B)
    c = sum(1 for e in ev2 if e <= k)
    if ev2[0] < k and c < mincount[0]: mincount = (c, ev2, [r[:] for r in B])
    if s2 <= s or random.random() < math.exp((s - s2) / 0.3):
        A, s, ev = B, s2, ev2
        if s < best[0] - 1e-12: best = (s, [r[:] for r in A], ev)
    if it % 3000 == 2999: A = fresh(); s, ev = score(A)
print(g, "p", p, "k", k, "best nonintegral beta %.6f" % best[0], best[2], "| min one-copy count", mincount)
print(best[1])
