#!/usr/bin/env python3
"""Own from-scratch exact n9 rank3 hitting + D-kernel/trie Rphi evaluator.

Standalone (no import of fast9 / n9_lib87): direct 3^9 signed-vector kernel
enumeration, direct 342-word hitting scan, pure-Python trie recursion and
the general phi(C) minimization over all two-valued extremizers.
"""
import itertools
import math
import time

u = 1 / (2 * math.cos(math.pi / 7))
ln1u = math.log(1 / u)


def phi(C):
    if C >= 1 - 1e-15:
        return 0.0
    best = 1e99
    for m in range(2, 8):
        if C < 1 / m - 1e-14:
            continue
        for k in range(1, m):
            d2 = ((C - 1 / m) * m) / (k * (m - k))
            if d2 < -1e-12:
                continue
            dd = math.sqrt(max(0.0, d2)); aa = (1 - k * dd) / m; bb = aa + dd
            if aa < -1e-10 or bb > 1 + 1e-10:
                continue
            H = 0.0
            if bb > 0:
                H -= k * bb * math.log(bb)
            if aa > 0:
                H -= (m - k) * aa * math.log(aa)
            best = min(best, H)
    return best


def rref(rows):
    A = [list(r) for r in rows]; m = len(A); n = len(A[0]); r = 0; piv = []
    for c in range(n):
        pivrow = None
        for i in range(r, m):
            if A[i][c] % 7:
                pivrow = i; break
        if pivrow is None:
            continue
        A[r], A[pivrow] = A[pivrow], A[r]
        inv = pow(A[r][c] % 7, -1, 7); A[r] = [(x * inv) % 7 for x in A[r]]
        for i in range(m):
            if i != r and A[i][c] % 7:
                f = A[i][c] % 7; A[i] = [(A[i][j] - f * A[r][j]) % 7 for j in range(n)]
        piv.append(c); r += 1
        if r == m:
            break
    return A[:r], piv


def hitting(K):
    R, piv = rref(K)
    rows = [[int(x) % 7 for x in r] for r in R]; rk = len(rows); n = len(rows[0])
    bad = 0; total = 0; witness = []
    # hitting depends only on the row space: scan all nonzero c in F7^rk
    for coef in itertools.product(range(7), repeat=rk):
        if not any(coef):
            continue
        total += 1
        v = [sum(coef[i] * rows[i][j] for i in range(rk)) % 7 for j in range(n)]
        good = any(x in (3, 4) for x in v)
        if not good:
            bad += 1
            if len(witness) < 3:
                witness.append(v)
    return bad, total, witness


def evalk(K, order=None):
    R, piv = rref(K); rk = len(R); n = len(R[0])
    assert rk == 3 and n == 9, (rk, n)
    if order is not None:
        R = [[r[j] for j in order] for r in R]
    items = []
    for d in itertools.product((0, 1, -1), repeat=9):
        vec = [x % 7 for x in d]
        if all(sum(R[r][j] * vec[j] for j in range(9)) % 7 == 0 for r in range(rk)):
            wt = sum(1 for x in d if x != 0)
            items.append((d, u ** wt))
    Z = sum(w for d, w in items)
    EC = [0.0] * 9; EL = [0.0] * 9; EP = [0.0] * 9

    def rec(its, depth, den):
        groups = {}
        for d, w in its:
            z = d[depth]
            groups[z] = groups.get(z, 0.0) + w
        mass = den / Z
        qz = [v / den for v in groups.values()]
        C = sum(v * v for v in qz)
        ph = phi(C)
        EC[depth] += mass * C
        EL[depth] += mass * (-math.log(C))
        EP[depth] += mass * ph
        if depth == 8:
            return
        for z, v in groups.items():
            rec([(d, w) for d, w in its if d[depth] == z], depth + 1, v)

    rec(items, 0, Z)
    Ea = sum(w * sum(1 for x in d if x != 0) for d, w in items) / Z
    target = Ea * ln1u
    Cfull = sum((w / Z) ** 2 for d, w in items)
    return {'R_phi': sum(EP) - target, 'R2': sum(EL) - target,
            'RJ': sum(-math.log(c) for c in EC) - target,
            'Rfull': -math.log(Cfull) - target,
            'D': len(items), 'Z': Z, 'Ea': Ea, 'target': target,
            'EC': EC, 'Ephi': sum(EP), 'Cfull': Cfull}


if __name__ == '__main__':
    import json
    import sys
    K = json.loads(sys.argv[1]) if len(sys.argv) > 1 else [
        [1, 0, 4, 3, 5, 1, 0, 6, 0],
        [0, 1, 2, 0, 0, 4, 0, 5, 3],
        [0, 0, 0, 0, 0, 0, 1, 2, 3],
    ]
    t = time.time(); R, piv = rref(K)
    print('rank', len(R), 'piv', piv)
    print('hitting', hitting(K)[:2])
    r = evalk(K)
    print('own9', {k: r[k] for k in ['D', 'R_phi', 'R2', 'RJ', 'Rfull', 'Z', 'Ea', 'target', 'Cfull']},
          'wall', time.time() - t)
