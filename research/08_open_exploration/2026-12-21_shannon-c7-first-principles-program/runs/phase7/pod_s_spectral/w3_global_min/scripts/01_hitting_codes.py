#!/usr/bin/env python3
"""Phase 7: enumerate linear codes K <= F7^n with every nonzero codeword hitting {3,4}.

At s=u1, W^{otimes n}=theta^{-n}J+R_n, R_n>=0, R_n 1=0; uniform p on H=K^perp
is a global minimizer whenever every nonzero k in K has some coordinate 3 or 4
(a zero Fourier mode of W_{u1}).  Then |H|=7^{n-k}, m=theta^{-n},
n Delta = (n-k) ln 7 - n ln theta, and R = nDelta / I_q with
I_q = E_q[a] ln u1 + n ln theta, E_q[a]=sum_{d in H} a(d) u1^{a(d)}/sum u1^{a(d)}.
"""
import itertools
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(HERE, 'outputs')
os.makedirs(OUT, exist_ok=True)
P = 7
U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
THETA = 7.0 / (1.0 + 2.0 * U1)


def vadd(a, b):
    return tuple((x + y) % P for x, y in zip(a, b))


def vscale(c, a):
    return tuple((c * x) % P for x in a)


def nullspace_basis(rows, n):
    """Basis of {h in F7^n : rows . h = 0}."""
    A = [list(r) for r in rows]
    pivots = []
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, len(A)):
            if A[i][c] % P:
                piv = i; break
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = pow(A[r][c] % P, -1, P)
        A[r] = [(x * inv) % P for x in A[r]]
        for i in range(len(A)):
            if i != r and A[i][c] % P:
                f = A[i][c] % P
                A[i] = [(A[i][j] - f * A[r][j]) % P for j in range(n)]
        pivots.append(c)
        r += 1
        if r == len(A):
            break
    free = [c for c in range(n) if c not in pivots]
    basis = []
    for fc in free:
        v = [0] * n
        v[fc] = 1
        for i, pc in enumerate(pivots):
            v[pc] = (-A[i][fc]) % P
        basis.append(tuple(v))
    return basis, pivots, free


def code_properties(rows, n):
    k = len(rows)
    H, _, _ = nullspace_basis(rows, n)
    hsize = P ** len(H)
    sum_w = 0.0
    sum_aw = 0.0
    # enumerate H
    for coeffs in itertools.product(range(P), repeat=len(H)):
        v = [0] * n
        for c, h in zip(coeffs, H):
            if c:
                for i in range(n):
                    v[i] = (v[i] + c * h[i]) % P
        vt = tuple(v)
        a = sum(1 for x in vt if x in (1, P - 1))
        if all(x in (0, 1, P - 1) for x in vt):
            w = U1 ** a
            sum_w += w
            sum_aw += a * w
    Eqa = sum_aw / sum_w if sum_w else None
    # check normalization sum_w = |H|*theta^{-n}
    nDelta = math.log(hsize) - n * math.log(THETA)
    Iq = Eqa * math.log(U1) + n * math.log(THETA)
    R = nDelta / Iq if Iq and abs(Iq) > 1e-15 else None
    return dict(k=k, rate=k / n, h_size=hsize, sum_w=sum_w,
                expected_sum_w=hsize * (THETA ** (-n)),
                Eq_a=Eqa, nDelta=nDelta, I_q=Iq, R=R)


def valid_K(rows):
    # every nonzero linear combination hits {3,4}
    k = len(rows)
    for coeffs in itertools.product(range(P), repeat=k):
        if not any(coeffs):
            continue
        v = [0] * len(rows[0])
        for c, row in zip(coeffs, rows):
            if c:
                for i in range(len(v)):
                    v[i] = (v[i] + c * row[i]) % P
        if not any(x in (3, 4) for x in v):
            return False
    return True


def rref_subspaces(n, k):
    """Generate all RREF pivot bases of k-dim subspaces of F7^n."""
    for pivots in itertools.combinations(range(n), k):
        # free positions: nonpivot columns greater than pivot of each row
        pivot_set = set(pivots)
        free_positions = []
        for ri, p in enumerate(pivots):
            for c in range(p + 1, n):
                if c not in pivot_set:
                    free_positions.append((ri, c))
        for vals in itertools.product(range(P), repeat=len(free_positions)):
            rows = [[0] * n for _ in range(k)]
            for ri, p in enumerate(pivots):
                rows[ri][p] = 1
            for (ri, c), val in zip(free_positions, vals):
                rows[ri][c] = val
            yield [tuple(r) for r in rows]


def main():
    out = {'u1': U1, 'theta': THETA, 'codes': {}}
    # n=3 exhaustive k=1,2 (k=3 impossible as K=F7^3 contains A^n nonzero)
    for n in [3, 4]:
        for k in range(1, n):
            vals = []
            t_n = 0
            for rows in rref_subspaces(n, k):
                if valid_K(rows):
                    prop = code_properties(rows, n)
                    prop['basis'] = [list(r) for r in rows]
                    vals.append(prop)
                    t_n += 1
            key = f'n{n}_k{k}'
            out['codes'][key] = dict(count=len(vals), best=min(vals, key=lambda x: x['R']) if vals else None,
                                     all=[{kk: vv for kk, vv in v.items() if kk != 'basis'} for v in vals[:20]])
            if vals:
                best = min(vals, key=lambda x: x['R'])
                print(key, 'count', len(vals), 'best R', best['R'], 'basis', best['basis'],
                      'Eqa', best['Eq_a'], 'nDelta', best['nDelta'], 'Iq', best['I_q'], flush=True)
            else:
                print(key, 'count 0', flush=True)
    with open(os.path.join(OUT, '01_hitting_codes.json'), 'w') as f:
        json.dump(out, f, indent=2)


if __name__ == '__main__':
    main()
