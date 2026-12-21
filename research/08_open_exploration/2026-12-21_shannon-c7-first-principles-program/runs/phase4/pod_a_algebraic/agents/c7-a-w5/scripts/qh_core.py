#!/usr/bin/env python3
r"""Q_H reconstruction from first principles (Z7 arithmetic only).
B line = (1,b,c) = (1,2,3) (bc=6=-1 mod 7).  D3 = {0,1,6}^3 \ {0}.
Quotient map pi_B(x1,x2,x3) = (x2 - x1*b, x3 - x1*c) mod 7 (x1 coset coord).
S0 = pi_B(D3) union {(0,0)}; Q_H is the Cayley graph on Z7^2 with
connection set S0 \ {0}.  This reproduces the Phase-2 helper qh_common.py
(read-only reference) independently."""
import itertools
import numpy as np

P = 7
B = (1, 2, 3)
D3 = [x for x in itertools.product((6, 0, 1), repeat=3) if any(x)]


def reduce_line(x, b=B):
    c0 = x[0] % 7
    return ((x[1] - c0 * b[1]) % 7, (x[2] - c0 * b[2]) % 7)


def quotient_S(b=B):
    return sorted({reduce_line(x, b) for x in D3})


def S0(b=B):
    return set(quotient_S(b)) | {(0, 0)}


def vertices():
    return list(itertools.product(range(7), repeat=2))


def adjacency(b=B):
    s = S0(b)
    verts = vertices()
    n = len(verts)
    A = np.zeros((n, n), dtype=np.int8)
    for i, u in enumerate(verts):
        for j, v in enumerate(verts):
            if i == j:
                continue
            d = ((v[0] - u[0]) % 7, (v[1] - u[1]) % 7)
            if d in s:
                A[i, j] = 1
    return verts, A


if __name__ == '__main__':
    s = quotient_S()
    A_v, A = adjacency()
    print('B', B, '|D3|', len(D3), '|quotient_S|', len(s), '|S0|', len(S0()),
          'S0={}', sorted(S0()))
    print('n', A.shape[0], 'degrees', sorted(set(A.sum(axis=1).tolist())),
          'edges', int(A.sum() // 2), 'symmetric', bool(np.array_equal(A, A.T)))
    vals = np.linalg.eigvalsh(A.astype(float))
    print('eigenvalues distinct:', sorted(set(np.round(vals, 8).tolist())))
    print('lambda_min', vals.min(), 'Hoffman', 49 * (-vals.min()) / (26 - vals.min()))
