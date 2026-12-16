"""Hill-climb for the smallest Smith-Chernoff value beta on a small graph.
Usage: search_small.py <graph: C5|C7|C9> <p> <k> <seed> <iters>"""
import sys, random, math
from padic_schatten import smith_vals, beta, cycle_edges

def randentry(p, m, maxv):
    v = random.randint(0, maxv)
    u = random.randrange(1, p ** 3)
    while u % p == 0: u = random.randrange(1, p ** 3)
    return (p ** v) * u * random.choice([1, -1])

def run(nv, edges, p, k, seed, iters, m=14, maxv=6):
    random.seed(seed)
    E = sorted(edges)
    def fresh():
        A = [[0] * nv for _ in range(nv)]
        for a in range(nv):
            A[a][a] = p ** k * random.choice([u for u in range(1, 3 * p) if u % p])
        for (a, b) in E:
            A[a][b] = randentry(p, m, maxv) if random.random() < 0.8 else 0
        return A
    def score(A):
        ev = smith_vals(A, p, m)
        return beta(ev, k, m)[0], ev
    best = (1e9, None, None)
    A = fresh(); s, ev = score(A)
    T = 0.3
    for it in range(iters):
        B = [r[:] for r in A]
        r = random.random()
        if r < 0.75:
            a, b = random.choice(E)
            B[a][b] = randentry(p, m, maxv) if random.random() < 0.85 else 0
        else:
            a = random.randrange(nv)
            B[a][a] = p ** k * random.choice([u for u in range(1, p ** 3) if u % p])
        s2, ev2 = score(B)
        if s2 <= s or random.random() < math.exp((s - s2) / T):
            A, s, ev = B, s2, ev2
            if s < best[0] - 1e-12:
                best = (s, [r[:] for r in A], ev)
        if it % 2000 == 1999:
            A = fresh(); s, ev = score(A)
    return best

if __name__ == "__main__":
    g, p, k, seed, iters = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
    nv = int(g[1:]); edges = cycle_edges(nv)
    b = run(nv, edges, p, k, seed, iters)
    print(g, "p", p, "k", k, "beta %.6f" % b[0], "e", b[2], "#(e<=k)", sum(1 for e in b[2] if e <= k))
    print(b[1])
