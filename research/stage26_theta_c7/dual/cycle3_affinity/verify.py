"""Exact certificate for GL(2,7) paired readout and the EF#1 falsifier."""
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from verify_cycle2_block_compression import COS_LO, COS_HI, SCALE, check_cosines, row_reduce

LINES = [(1, slope) for slope in range(7)] + [(0, 1)]


def squared_norm_certificate(a, b, c, d, modulus_bound):
    # sqrt(q(t)) = |1+2cos(2pi*t/7)+2cos(4pi*t/7)| / sqrt(35).
    upper = [max(abs(SCALE + 2*COS_LO[t]+2*COS_LO[2*t % 7]),
                 abs(SCALE + 2*COS_HI[t]+2*COS_HI[2*t % 7])) for t in range(7)]
    inverse_det = pow((a*d-b*c) % 7, -1, 7)
    K = [[upper[inverse_det*(d*u-b*v) % 7]*upper[inverse_det*(-c*u+a*v) % 7]
          for v in range(7)] for u in range(7)]
    Kden = 35*SCALE**2
    gram = [[sum(x*y for x, y in zip(row, col)) for col in K] for row in K]
    def multiply(v):
        return [sum(x*y for x, y in zip(row, v)) for row in gram]
    w = [10**8]*7
    for _ in range(60):
        y = multiply(w)
        w = [max(1, 10**8*i//y[0]) for i in y]
    assert all(val*1000**2 < wi*modulus_bound**2*Kden**2 for wi, val in zip(w, multiply(w)))


def extractable_pairs(M):
    n = len(M)
    rank, reduced = row_reduce([list(row)+[int(i == j) for j in range(n)]
                                for i, row in enumerate(M)], n)
    assert rank == n
    inv = [row[n:] for row in reduced]
    count = 0
    for i, j in combinations(range(n), 2):
        supports = [{k for k in range(n) if (a*inv[i][k]+b*inv[j][k]) % 7} for a, b in LINES]
        for f, g in combinations(range(8), 2):
            if (f, g) != (0, 7) and supports[f].isdisjoint(supports[g]):
                count += 1
    return count


def matvec(M, x):
    return tuple(sum(a*b for a, b in zip(row, x)) % 7 for row in M)


def family_controls():
    for k in (1, 2, 3):
        A = [[2 if i == j else int(i < j) for j in range(k)] for i in range(k)]
        B = [[2 if i == j else int(i > j) for j in range(k)] for i in range(k)]
        M = [row+row for row in A] + [row+[-x for x in row] for row in B]
        for matrix in (M, list(zip(*M))):
            assert all(x == (0,)*(2*k) or any(y not in (0, 1, 6) for y in matvec(matrix, x))
                       for x in product((0, 1, 6), repeat=2*k))
        assert extractable_pairs(M) >= k


if __name__ == '__main__':
    check_cosines()
    mixed = dense = 0
    for f, g in combinations(LINES, 2):
        if (f, g) == ((1, 0), (0, 1)):
            continue
        no_zeros = all(f) and all(g)
        squared_norm_certificate(*f, *g, 771 if no_zeros else 915)
        mixed += 1
        dense += int(no_zeros)
    assert (mixed, dense) == (27, 15)
    source = Path(__file__).resolve().parents[1]/'cycle1_cert_out.json'
    data = source.read_bytes()
    assert sha256(data).hexdigest() == '3cdd172a6a0e7f9271cf8d4fcf0edefa685b64054c91251f5cbcb8ddd1503dc0'
    counts = []
    for record in json.loads(data)['thm_S26_B1']['EF10_5_benchmarks']:
        M = record['M']
        counts.append((extractable_pairs(M), extractable_pairs(list(zip(*M)))))
    assert counts == [(0, 0), (1, 1)]
    family_controls()
    print('27 nonmonomial GL2 row-line types certified below 0.915, including all 15 full types below 0.771.')
    print('Stage 26 EF#1 has zero readouts in both orientations, EF#2 has one in each orientation.')
    print('Both edge-free orientations verified directly for the opposite-triangular examples at k=1,2,3.')
