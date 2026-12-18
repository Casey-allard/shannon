"""Exact finite-K weight of a multi-zone pattern code file (lines 'P1 || P2'), zones m1,m2:
weight = sum over lines prod_z C(m_z, l_z) K^(m_z - l_z); tails beyond listed levels added as
V-only families (tail x S, S x tail, tail x tail) with S = {B, B|v|B, B|v|B|v|B} as in the file."""
import sys, math
def lev(p): return sum(1 for t in p.split("|")[1::2])
K = int(sys.argv[2])
with open(sys.argv[1]) as fh:
    lines = [l.split("||") for l in fh.read().splitlines() if l.strip()]
core = [l for l in lines if max(lev(z) for z in l) <= 2]
best = (0, 0)
for M in range(1, 6 * K):
    def pw(l): return math.comb(M, l) * K ** (M - l)
    tail = sum(pw(l) for l in range(3, M + 1))
    S = pw(0) + pw(1) + pw(2)
    tot = sum(pw(lev(a)) * pw(lev(b)) for a, b in core) + 2 * tail * S + tail * tail
    r = math.exp(math.log(tot) / (2 * M))
    if r > best[0]:
        best = (r, M)
print(f"K={K}: best 2-zone rate {best[0]:.6f} at m={2*best[1]} excess {best[0]-K-1:.6f}")
