"""Independent check of the exact identity (Stage 26 POSTERIOR, re-derived in r6_branchA):
   log M = n log 7 - n h2(p) - D(P_Y||U) - I(Y;Z),   p = 2a/(1+2a),
for every independent set C of C7^n and every a in (0,1).  H(Y|Z) is computed by brute force
(no use of the injectivity argument), so the identity is a genuine check.
Also checks the forced sums D+I at a* and a = 1/2.
"""
import itertools, json, math
import numpy as np

CERT = "/home/callard/shannon/external/c7_proof_bundle/certificates/"


def load(k):
    if k == 1:
        return [(0,), (2,), (4,)]
    fn = {2: "witness_k2_10.json", 3: "witness_k3_33.json"}[k]
    with open(CERT + fn) as fh:
        d = json.load(fh)
    return [tuple(w) for w in d["words"]]


def is_indep(C):
    for x, y in itertools.combinations(C, 2):
        if all(min((a - b) % 7, (b - a) % 7) <= 1 for a, b in zip(x, y)):
            return False
    return True


def check(C, a):
    n = len(C[0]); M = len(C)
    v = 1 + 2 * a; p = 2 * a / v
    noise = {0: 1 / v, 1: a / v, 6: a / v}
    # P_Y
    PY = np.zeros(7 ** n)
    pw = 7 ** np.arange(n)[::-1]
    for x in C:
        for e in itertools.product((0, 1, 6), repeat=n):
            y = [(xi + ei) % 7 for xi, ei in zip(x, e)]
            PY[int(np.dot(y, pw))] += np.prod([noise[ei] for ei in e]) / M
    HY = -sum(q * math.log(q) for q in PY if q > 0)
    D = n * math.log(7) - HY
    # H(Y|Z) by brute force: given z, noise_i in {0, z_i} w.p. (1-p, p)
    HYZ = 0.0
    for z in itertools.product((1, -1), repeat=n):
        Pz = np.zeros(7 ** n)
        for x in C:
            for b in itertools.product((0, 1), repeat=n):
                y = [(xi + bi * zi) % 7 for xi, bi, zi in zip(x, b, z)]
                Pz[int(np.dot(y, pw))] += np.prod([p if bi else 1 - p for bi in b]) / M
        HYZ += (0.5 ** n) * -sum(q * math.log(q) for q in Pz if q > 0)
    I = HY - HYZ
    h2 = -p * math.log(p) - (1 - p) * math.log(1 - p)
    lhs = math.log(M)
    rhs = n * math.log(7) - n * h2 - D - I
    return dict(n=n, M=M, a=a, D=D, I=I, D_plus_I=D + I, lhs=lhs, rhs=rhs, err=abs(lhs - rhs),
                forced=n * (math.log(7 / v) + p * math.log(2 * a)) - math.log(M))


if __name__ == "__main__":
    astar = 1 / (2 * math.cos(math.pi / 7))
    th = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
    print("p* log(2a*) =", (2 * astar / (1 + 2 * astar)) * math.log(2 * astar), " log(3.5/theta) =", math.log(3.5 / th))
    for k in (1, 2, 3):
        C = load(k)
        assert is_indep(C), "witness not independent"
        for a in (0.5, astar, 0.6):
            r = check(C, a)
            print({kk: (round(vv, 12) if isinstance(vv, float) else vv) for kk, vv in r.items()})
