"""Certify upper bounds for independently retiming both checksum letters."""

import itertools
import json
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching
from scipy.spatial import cKDTree


REPO = Path(__file__).resolve().parents[5]
SOURCES = (
    "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_func.txt",
    "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_release_from_func.txt",
    "external/c7_proof_bundle/certificates/witness_k7_3686.json",
)


def near(diff):
    return (diff <= 1) | (diff == 6)


def matching_cap(prefixes, pairs, signs):
    n = len(prefixes)
    a, b = pairs.T
    u, v = np.r_[a, b], np.r_[b, a]
    zero = -(prefixes @ signs) % 7
    cross = near((zero[u] - zero[v] - 3) % 7)
    graph = csr_matrix((np.ones(cross.sum(), dtype=np.int8), (u[cross], v[cross])),
                       shape=(n, n))
    mates = maximum_bipartite_matching(graph, perm_type="column")
    left = np.flatnonzero(mates >= 0)
    matching = list(zip(left, n + mates[left], strict=True))
    unmatched = [set(np.flatnonzero(mates < 0)), set(range(n)) - set(mates[left])]

    inside_layer = near((zero[a] - zero[b]) % 7)
    for i, j in pairs[inside_layer]:
        for side in range(2):
            free = unmatched[side]
            if i in free and j in free:
                free.remove(i)
                free.remove(j)
                matching.append((side * n + i, side * n + j))

    # Recheck the entire certificate against physical coordinates, independently
    # of how the search generated the candidate edges and matched them.
    ends = np.asarray(matching)
    assert len(set(ends.ravel())) == 2 * len(ends)
    i, j = ends.T
    timed = np.r_[zero, (zero + 3) % 7]
    assert np.all(near((timed[i] - timed[j]) % 7))
    assert np.all(near((prefixes[i % n] - prefixes[j % n]) % 7))
    return 2 * n - len(ends)


def main():
    published = (3751, 3735, 3840)
    for name, cap in zip(SOURCES, published, strict=True):
        path = REPO / name
        words = (np.array(json.loads(path.read_text())["words"]) if path.suffix == ".json"
                 else np.loadtxt(path, dtype=int))
        bounds = []
        for slot in range(7):
            prefixes = np.unique(np.delete(words, slot, axis=1), axis=0)
            pairs = cKDTree(prefixes, boxsize=7).query_pairs(1, p=np.inf, output_type="ndarray")
            pairs = pairs[np.lexsort((pairs[:, 1], pairs[:, 0]))]
            caps = [matching_cap(prefixes, pairs, np.array((1,) + signs))
                    for signs in itertools.product((-1, 1), repeat=5)]
            bounds.append(max(caps))
        assert max(bounds) <= cap < 3904
        print(path.name, "worst cap per timed slot", bounds, flush=True)


if __name__ == "__main__":
    main()
