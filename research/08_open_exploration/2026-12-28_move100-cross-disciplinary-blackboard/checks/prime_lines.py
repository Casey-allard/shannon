"""Integer certificate for the pinned 367-seed marginal, with no solver."""
from hashlib import sha256
from itertools import combinations, combinations_with_replacement, product
from math import isqrt, prod
from pathlib import Path
import json

import numpy as np

if not __debug__:
    raise RuntimeError("enable assertions")

Z = range(7)
D = 5


def prime(n):
    return n > 1 and all(n % j for j in range(2, isqrt(n)+1))


def norm(h):
    # Multiplication by |A|^2 in 1,x,x^2 with x=zeta+1/zeta.
    g, b, c, d = (sum(t*h[j-i] for j, t in enumerate(h)) for i in range(4))
    u, v, w = g-d, b-d, c-d
    a = u-2*w
    return (a*((a+2*w)*(a-v+3*w)-(v-w)*(2*v-w))
            - w*(v*(a-v+3*w)-w*(2*v-w))
            + (v-w)*(v*(v-w)-w*(a+2*w)))


def lines(code):
    for i in range(D):
        for tail in product(Z, repeat=D-i-1):
            v = (0,)*i+(1,)+tail
            h = [0]*7
            for x in code:
                h[sum(a*b for a, b in zip(v, x)) % 7] += 1
            if sum(j**3*b for j, b in enumerate(h)) % 7 and prime(norm(h)):
                yield v


def full_rank(V):
    terms = list(combinations_with_replacement(range(D), 6))
    assert len(terms) == 210
    A = np.array([[prod(v[i] for i in t) % 7 for t in terms] for v in V], dtype=np.int64)
    for k in range(len(terms)):
        j = next(i for i in range(k, len(V)) if A[i, k])
        A[[k, j]] = A[[j, k]]
        A[k] = A[k]*pow(int(A[k, k]), -1, 7) % 7
        A[k+1:] = (A[k+1:]-A[k+1:, k, None]*A[k]) % 7


def inf_norm(A):
    return int(np.abs(A).sum(axis=1).max())


def certificate(code, V):
    # Signed int64 throughout. Check caps before matrix products.
    X = np.indices((7,)*D, dtype=np.int64).reshape(D, -1)
    K = np.zeros(7**D, dtype=np.int64)
    for v in V:
        K += 7*((np.array(v, dtype=np.int64) @ X) % 7 == 0)-1
    K = K.reshape((7,)*D)
    assert abs(K).max() == 5814
    extras = [(1, 4, 5, 6, 2), (2, 4, 4, 3, 3), (5, 2, 3, 0, 1), (6, 2, 2, 4, 2)]
    T = code+extras
    assert len(set(T)) == len(T) == 371
    J = tuple(np.array(T).T)
    axes = tuple(range(D))
    H = np.array([np.roll(K, x, axis=axes)[J] for x in T])
    assert np.array_equal(H, H.T)
    # Every entry of H is at most 5814 in absolute value.
    # 371*5814*10^9 < 2^52, also safe summed over a full residual row.
    scale = 10**11
    I = np.eye(len(T), dtype=np.int64)*scale
    B = np.zeros_like(I)
    for _ in range(15):
        assert abs(B).max() < 10**9
        B += (I-H@B+3100)//6200
    assert abs(B).max() < 10**9
    rho = inf_norm(I-H@B)
    beta = inf_norm(B)
    assert rho == 1789234 and beta == 85774991
    # Integer approximation to B times [1 on the seed, 2/5 on extras].
    w = B[:, :367].sum(axis=1)+(2*B[:, 367:].sum(axis=1)+2)//5
    assert abs(w).max() < 10**9
    target = np.array([scale]*367+[2*scale//5]*4, dtype=np.int64)
    for _ in range(6):
        w += (target-H@w+3100)//6200
        assert abs(w).max() < 10**9
    error = int(abs(target-H@w).max())
    field = sum(int(u)*np.roll(K, x, axis=axes) for x, u in zip(T, w))
    assert np.array_equal(field[J], H@w)
    off = np.ones(K.shape, dtype=bool)
    off[tuple(np.array(code).T)] = False
    peak = int(field[off].max())
    assert error == 10952 and peak == 94404072512
    correction = len(T)*5814*beta*error
    assert 20*(peak*(scale-rho)+correction) < 19*scale*(scale-rho)
    print("rho, beta, residual, off-code peak", rho, beta, error, peak)
    print("Exact extension has value 1 on seed and <19/20 elsewhere")


if __name__ == "__main__":
    source = Path(__file__).resolve().parents[4]/"external/c7_proof_bundle/certificates/witness_k5_367.json"
    raw = source.read_bytes()
    assert sha256(raw).hexdigest() == "942f3cbea98a100596b1b5a23ad547b44b45bc07ac5ce3802cc0b716029497ce"
    C = json.loads(raw)["words"]
    assert len(C) == 367 and prime(367) and all(len(x) == D and set(x) <= set(Z) for x in C)
    assert all(any((i-j) % 7 in (2, 3, 4, 5) for i, j in zip(x, y)) for x, y in combinations(C, 2))
    mean = tuple(sum(col)*pow(len(C), -1, 7) % 7 for col in zip(*C))
    assert mean == (2, 4, 2, 2, 0)
    centered = [tuple((i-j) % 7 for i, j in zip(x, mean)) for x in C]
    selected = list(lines(centered))
    assert len(selected) == 969
    full_rank(selected)
    print("Centered at", mean, "directions", len(selected), "sextic rank 210")
    certificate(centered, selected)
