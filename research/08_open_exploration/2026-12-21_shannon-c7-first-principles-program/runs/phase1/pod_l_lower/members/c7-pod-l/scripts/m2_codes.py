"""Enumerate all maximum independent sets (10-codes) of C7^box2 exactly."""
import itertools, json

V = [(a, b) for a in range(7) for b in range(7)]
N = 49
def rel(x, y):
    return all((a - b) % 7 in (0, 1, 6) for a, b in zip(x, y))

# compatibility graph as bitmasks: edge i-j if i!=j and not related
compat = [0] * N
for i in range(N):
    for j in range(N):
        if i != j and not rel(V[i], V[j]):
            compat[i] |= 1 << j

maximal = []
max_size = 0
size_counts = {}

def bronk(R, P, X):
    global max_size
    if not P and not X:
        sz = len(R)
        size_counts[sz] = size_counts.get(sz, 0) + 1
        if sz > max_size:
            max_size = sz
        maximal.append((sz, tuple(R)))
        return
    # pivot
    PX = P | X
    if PX:
        bestc = -1; u = None; t = PX
        while t:
            v = (t & -t).bit_length() - 1; t &= t - 1
            c = (P & compat[v]).bit_count()
            if c > bestc:
                bestc = c; u = v
        cand = P & ~compat[u]
    else:
        cand = P
    while cand:
        v = (cand & -cand).bit_length() - 1
        cand &= cand - 1
        bronk(R + [v], P & compat[v], X & compat[v])
        P &= ~(1 << v)
        X |= 1 << v

bronk([], (1 << N) - 1, 0)
max_sets = [tuple(sorted(s)) for sz, s in maximal if sz == max_size]
print("max_size", max_size, "num_max", len(max_sets), "maximal_counts_by_size", dict(sorted(size_counts.items())))
# write compact
out = {"max_size": max_size, "num_max": len(max_sets),
       "maximal_size_counts": {str(k): v for k, v in sorted(size_counts.items())},
       "max_sets": [[V[i] for i in s] for s in max_sets]}
with open("outputs/m2_max_codes.json", "w") as f:
    json.dump(out, f)
