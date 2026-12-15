"""r3 constructor c02: search for gap-closed ("order-isomorphic") core languages K over Q given by
light-DFAs with open flags.

A light-DFA: states 0..n-1, start 0, partial transitions delta[q][l] for lights l in {A,V,H,D},
open[q] in {0,1} (B self-loop allowed iff open), accepting set F.
K = accepted words over {B,A,V,H,D}.  The corresponding H6 language replaces the B self-loop by
B (weight 359) on open states and N (weight 322) on closed states; its growth is 322 + rho(M_Q).
(Every H6 word is a Track-P marked skeleton word; B-runs only in open gaps, N-runs in closed gaps.)

Validity (all lengths): no two distinct equal-length accepted words that are confusable letterwise.
Checked by BFS on the synchronous product (q,q',diff).
Growth: spectral radius of M_Q on the trim automaton.
usage: c02_gapdfa_search.py n iters seed
"""
import sys, math, random
import numpy as np

WQ = [37, 19, 8, 8, 26]  # B A V H D


def conf(a, b):
    return a == b or (a - b) % 5 in (1, 4)


CPAIRS = [(a, b) for a in range(5) for b in range(5) if conf(a, b)]


def valid(n, delta, opn, F):
    seen = set([(0, 0, 0)]); st = [(0, 0, 0)]
    while st:
        q, r, d = st.pop()
        if d and F[q] and F[r]:
            return False
        for a, b in CPAIRS:
            if a == 0:
                if not opn[q]: continue
                q2 = q
            else:
                q2 = delta[q][a - 1]
                if q2 < 0: continue
            if b == 0:
                if not opn[r]: continue
                r2 = r
            else:
                r2 = delta[r][b - 1]
                if r2 < 0: continue
            d2 = d or (a != b)
            if d2 and q2 == r2 and not d:
                pass
            key = (q2, r2, 1 if d2 else 0)
            if key not in seen:
                seen.add(key); st.append(key)
    return True


def growth(n, delta, opn, F):
    # trim
    reach = {0}; st = [0]
    while st:
        q = st.pop()
        for l in range(4):
            q2 = delta[q][l]
            if q2 >= 0 and q2 not in reach:
                reach.add(q2); st.append(q2)
    co = set(q for q in range(n) if F[q])
    ch = True
    while ch:
        ch = False
        for q in range(n):
            if q in co: continue
            if any(delta[q][l] in co for l in range(4) if delta[q][l] >= 0):
                co.add(q); ch = True
    keep = sorted(reach & co)
    if not keep: return 0.0
    ix = {q: i for i, q in enumerate(keep)}
    M = np.zeros((len(keep), len(keep)))
    for q in keep:
        if opn[q]: M[ix[q], ix[q]] += 37
        for l in range(4):
            q2 = delta[q][l]
            if q2 in ix: M[ix[q], ix[q2]] += WQ[l + 1]
    ev = np.linalg.eigvals(M)
    return float(max(abs(ev)))


def rand_dfa(n, rng):
    delta = [[rng.randrange(-1, n) for _ in range(4)] for _ in range(n)]
    opn = [rng.randrange(2) for _ in range(n)]
    F = [rng.randrange(2) for _ in range(n)]; F[0] = 1
    return delta, opn, F


def main():
    n = int(sys.argv[1]); iters = int(sys.argv[2]); seed = int(sys.argv[3])
    rng = random.Random(seed)
    best = (0, None)
    delta, opn, F = rand_dfa(n, rng)
    # start from trivial valid: B* only
    delta = [[-1] * 4 for _ in range(n)]; opn = [1] + [0] * (n - 1); F = [1] + [0] * (n - 1)
    cur = growth(n, delta, opn, F) if valid(n, delta, opn, F) else 0
    T0 = 0.5
    for it in range(iters):
        T = T0 * (1 - it / iters) + 1e-3
        d2 = [row[:] for row in delta]; o2 = opn[:]; f2 = F[:]
        k = rng.randrange(3)
        for _ in range(rng.randrange(1, 3)):
            if k == 0:
                q = rng.randrange(n); l = rng.randrange(4); d2[q][l] = rng.randrange(-1, n)
            elif k == 1:
                q = rng.randrange(n); o2[q] ^= 1
            else:
                q = rng.randrange(1, n) if n > 1 else 0; f2[q] ^= 1
        if not valid(n, d2, o2, f2):
            continue
        g = growth(n, d2, o2, f2)
        if g >= cur or rng.random() < math.exp((g - cur) / T):
            delta, opn, F, cur = d2, o2, f2, g
            if g > best[0] + 1e-9:
                best = (g, ([r[:] for r in d2], o2[:], f2[:]))
    print("n", n, "seed", seed, "best growth", best[0])
    if best[1]:
        d, o, f = best[1]
        print("delta", d); print("open", o); print("F", f)


if __name__ == "__main__":
    main()
