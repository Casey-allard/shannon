"""r3 constructor c06: exact best binary-hierarchy pair family, IDEALISED (every unmatched element
weight sing=45, i.e. V certified for free), and REALISABLE (V only with a lit cherry anchor).
Normalised by 367^n.  Scalar DP over split sizes (M is monotone in children's M)."""
import sys, math
sing = 45.0
N = int(sys.argv[1]) if len(sys.argv) > 1 else 1024
e = [0.0] * (N + 1); o = [0.0] * (N + 1); M = [0.0] * (N + 1)
e[1] = 322 / 367; o[1] = 1 / 367; M[1] = 0.0
for n in range(2, N + 1):
    e[n] = (322 / 367) ** n; o[n] = n * (322 / 367) ** (n - 1) / 367
    best = -1.0
    for a in range(1, n // 2 + 1):
        b = n - a
        v = o[a] * o[b] * 2089 + o[a] * sing * M[b] + o[b] * sing * M[a] + M[a] * M[b] + e[a] * M[b] + e[b] * M[a]
        if v > best: best = v
    M[n] = best
for n in (2, 4, 8, 16, 32, 64, 128, 256, 512, 1024):
    if n <= N:
        tot = e[n] + sing * o[n] + M[n]
        print(n, "ideal best-binary-tree rate", 367 * tot ** (1 / n))
