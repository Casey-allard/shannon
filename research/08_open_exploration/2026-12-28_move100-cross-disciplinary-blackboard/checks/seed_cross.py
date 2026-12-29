"""Check two competing alignments of the five-pitch Ocean seed."""

import json
import sys
from array import array
from hashlib import sha256
from itertools import combinations_with_replacement, product
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching

if not __debug__:
    raise ValueError("Assertions required")
data = Path(sys.argv[1]).read_bytes()
assert (
    sha256(data).hexdigest()
    == "da1de93507a0bbad82be6af8839d72512c7008cbc76dbaf4f8c98c9e83d5b70e"
)
S = json.loads(data)["seed"]
W = set().union(*(S[i] for i in "NAD"))


def hood(x):
    return {
        sum(t)
        for t in product(
            *[[(x // p + d) % 7 * p for d in (-1, 0, 1)] for p in (1, 7, 49, 343, 2401)]
        )
    }


assert all(hood(x) & W == {x} for x in W)
for T in [W, W - {700, 11554}]:
    A = sorted(T)
    n = len(A)
    adj = [[] for _ in range(7**5)]
    for i, x in enumerate(A):
        for j in hood(x):
            adj[j].append(i)
    for p, q in combinations_with_replacement([1, 7, 49, 343, 2401], 2):
        row = array("i", [0])
        col = array("i")
        for x, y in product(A, repeat=2):
            d = y // q % 7 - x // p % 7
            col.extend(i * n + j for i in adj[x + p * d] for j in adj[y - q * d])
            row.append(len(col))
        M = csr_matrix(
            (np.ones(len(col), dtype=np.int8), col, row), shape=(n * n, n * n)
        )
        m = maximum_bipartite_matching(M, perm_type="column").tolist()
        assert sorted(m) == list(range(n * n)), (n, p, q, m.count(-1))
        for k, v in enumerate(m):
            x, y = A[k // n], A[k % n]
            i, j = divmod(v, n)
            d = (y // q - x // p) % 7
            a = x - x // p % 7 * p + (x // p + d) % 7 * p
            b = y - y // q % 7 * q + (y // q - d) % 7 * q
            assert i in adj[a] and j in adj[b]
        print(n, p, q, "PASS", flush=True)
