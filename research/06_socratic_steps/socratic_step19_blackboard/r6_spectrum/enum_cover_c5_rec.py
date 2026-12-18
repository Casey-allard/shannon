"""M1(n, C5) for larger n by the exact recursion c_{k+1}[X] = sum_{i in Z7} c_k[X ∩ A(i)] over maximal
shadow maps (Lemma S6-0), keeping only Pareto-maximal coverage vectors (the recursion is monotone with
nonnegative coefficients, so dominated vectors can never win). M1(n) = max_c c_n[Z5]."""
import itertools, json, sys
import numpy as np
E = {(x, (x + 1) % 7) for x in range(7)} | {((x + 1) % 7, x) for x in range(7)}
def ind(S): return not any((x, y) in E for x in S for y in S)
IND = [frozenset(S) for k in range(4) for S in itertools.combinations(range(7), k) if ind(S)]
def valid(t): return all(ind(t[a] | t[(a + 1) % 5]) for a in range(5))
MX = []
for t in itertools.product(IND, repeat=5):
    if valid(t) and all(not valid(t[:a] + (t[a] | {x},) + t[a + 1:]) for a in range(5) for x in range(7) if x not in t[a]):
        MX.append(t)
AS = np.array([[sum(1 << a for a in range(5) if i in t[a]) for i in range(7)] for t in MX])
SUB = np.arange(32)
INTER = SUB[None, None, :] & AS[:, :, None]          # (maps, 7, 32): X ∩ A(i)
def pareto(V):
    V = np.unique(V, axis=0)
    order = np.argsort(-V.sum(axis=1)); V = V[order]
    keep = []
    for v in V:
        if not any(np.all(w >= v) for w in keep):
            keep.append(v)
    return np.array(keep)
# c_1[X] = |∪_{a in X} tau(a)| = number of i with A(i) ∩ X != 0
C = pareto((INTER != 0).sum(axis=1))
out = [{"n": 1, "M1": int(C[:, 31].max()), "pareto": len(C)}]
print(json.dumps(out[-1]), flush=True)
N = int(sys.argv[1])
for n in range(2, N + 1):
    new = C[:, INTER].sum(axis=2)        # (|C|, maps, 32)
    C = pareto(new.reshape(-1, 32))
    out.append({"n": n, "M1": int(C[:, 31].max()), "7*3^(n-1)": 7 * 3 ** (n - 1), "pareto": len(C)})
    print(json.dumps(out[-1]), flush=True)
