"""Exact finite-K rate of a 2-zone code file: core pairs (both zones level <= L) plus
V-only tails (levels > L, all up to M) x S, S x tail, tail x tail, S read from the file."""
import sys, math
def lev(p): return sum(1 for _ in p.split("|")[1::2])
def isV(p): return all(t == "v" for t in p.split("|")[1::2]) and all(t == "B" for t in p.split("|")[0::2])
fn, L = sys.argv[1], int(sys.argv[2])
with open(fn) as fh:
    rows = [[z.strip() for z in l.split("||")] for l in fh if l.strip()]
core = [r for r in rows if lev(r[0]) <= L and lev(r[1]) <= L]
S = sorted(set(r[1] for r in rows if lev(r[0]) > L and lev(r[1]) <= L))
for K in [int(k) for k in sys.argv[3].split(",")]:
    best = (0, 0)
    for M in range(max(1, K // 5), 2 * K + 3):
        pw = lambda l: math.comb(M, l) * K ** (M - l) if l <= M else 0
        tail = sum(pw(l) for l in range(L + 1, M + 1))
        tot = sum(pw(lev(a)) * pw(lev(b)) for a, b in core) + 2 * tail * sum(pw(lev(s)) for s in S) + tail ** 2
        r = math.exp(math.log(tot) / (2 * M))
        if r > best[0]:
            best = (r, M, tot)
    print(f"K={K}: rate {best[0]:.6f} at m={2*best[1]} (zones {best[1]}+{best[1]}) excess {best[0]-K-1:.6f}")
