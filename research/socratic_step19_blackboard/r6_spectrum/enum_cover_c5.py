"""Independent exact computation of M1(n, C5) = max |S| with C7bar^n[S] <= C5, n = 1..4, by exhaustive
enumeration (shares no code with the CP-SAT models).

By Lemma S6-0 a cohomomorphism C7bar^n[S] -> C5 is the same as n maps tau_j : Z5 -> Ind(C7)
(independent sets of C7 = cliques of C7bar) with tau_j(a) ∪ tau_j(a+1) independent, S ⊆ ∪_a ∏_j tau_j(a).
Enlarging any tau_j(a) keeps validity and can only enlarge the union, so WLOG every tau_j is MAXIMAL.
Coverage is invariant under applying an arbitrary dihedral map of Z7 to each coordinate separately, so we
take tau_1..tau_{n-1} from D7-orbit representatives and tau_n arbitrary maximal.
cov_{n}(tau) = sum_{i in Z7} cov_{n-1}(A_n(i)),  A_n(i) = {a : i in tau_n(a)}, cov_{n-1}(X) = |∪_{a∈X} box(a)|.
"""
import itertools, json, sys
import numpy as np

def indep(S): return all((x - y) % 7 not in (1, 6) for x in S for y in S)
OM = [frozenset(c) for r in range(4) for c in itertools.combinations(range(7), r) if indep(c)]
def ok(m): return all(indep(m[a] | m[(a + 1) % 5]) for a in range(5))
MAPS = [m for m in itertools.product(OM, repeat=5) if ok(m)]
def maximal(m):
    for a in range(5):
        for x in range(7):
            if x not in m[a]:
                mm = list(m); mm[a] = m[a] | {x}
                if ok(mm): return False
    return True
MAX = [m for m in MAPS if maximal(m)]
D7 = [lambda x, s=s, r=r: (s * x + r) % 7 for s in (1, -1) for r in range(7)]
def canon(m):
    return min(tuple(tuple(sorted(g(x) for x in m[a])) for a in range(5)) for g in D7)
reps = {}
for m in MAX:
    reps.setdefault(canon(m), m)
REPS = list(reps.values())
SUBSETS = list(range(32))
# incidence count matrix Minc[X, tau] = #{i : A_tau(i) == X}
Minc = np.zeros((32, len(MAX)), dtype=np.int64)
for k, m in enumerate(MAX):
    for i in range(7):
        X = sum(1 << a for a in range(5) if i in m[a])
        Minc[X, k] += 1

def cov_vectors(prefix_maps):
    """for a tuple of maps (tau_1..tau_k), return cov_k(X) for all 32 subsets X (as ints)."""
    k = len(prefix_maps)
    boxes = []
    for a in range(5):
        pts = set(itertools.product(*[sorted(prefix_maps[j][a]) for j in range(k)]))
        boxes.append(pts)
    out = []
    for X in SUBSETS:
        U = set()
        for a in range(5):
            if X >> a & 1:
                U |= boxes[a]
        out.append(len(U))
    return np.array(out, dtype=np.int64)

def M1(n):
    if n == 1:
        return int(max(Minc[[X for X in SUBSETS], :].T @ np.array([1 if X else 0 for X in SUBSETS])) ), None
    best, arg = -1, None
    first = REPS if n >= 2 else MAX
    for prefix in itertools.product(*([REPS] * (n - 1))):
        c = cov_vectors(prefix)
        vals = c @ Minc
        k = int(np.argmax(vals))
        if vals[k] > best:
            best, arg = int(vals[k]), (prefix, MAX[k])
    return best, arg

if __name__ == "__main__":
    print(json.dumps({"|Ind(C7)|": len(OM), "valid maps": len(MAPS), "maximal": len(MAX), "D7-orbit reps": len(REPS)}), flush=True)
    for n in [int(a) for a in sys.argv[1:]]:
        best, arg = M1(n)
        print(json.dumps({"n": n, "M1(n,C5)": best,
                          "argmax": None if arg is None else [[sorted(s) for s in m] for m in list(arg[0]) + [arg[1]]]}), flush=True)
