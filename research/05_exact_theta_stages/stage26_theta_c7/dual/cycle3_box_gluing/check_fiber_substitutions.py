"""Check that promoting arbitrary subsets of translated 108-code suffixes has no gain."""
from itertools import product
from pathlib import Path
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_flow


def independent(words):
    for i, word in enumerate(words):
        close = np.all(np.isin((words[:i] - word) % 7, (0, 1, 6)), axis=1)
        if np.any(close):
            return False
    return True


def flow_certificate(conflicts, size):
    """Saturate every center at price 3.260 and check the integer flow itself."""
    centers, old_words = conflicts.shape
    source, sink = centers + old_words, centers + old_words + 1
    left, right = np.nonzero(conflicts)
    starts = np.r_[np.full(centers, source), left, np.arange(centers, centers+old_words)]
    ends = np.r_[np.arange(centers), right+centers, np.full(old_words, sink)]
    bounds = np.r_[np.full(centers, 3260), np.full(len(left), size), np.full(old_words, 1000)]
    graph = csr_matrix((bounds.astype(np.int32), (starts, ends)), shape=(sink+1, sink+1))
    flow = maximum_flow(graph, source, sink).flow
    assert (flow + flow.T).count_nonzero() == 0
    assert np.all((flow-graph).data <= 0)
    balance = np.asarray(flow.sum(axis=1)).ravel()
    assert balance[source] == size and balance[sink] == -size
    assert np.all(balance[:source] == 0)


def main():
    seeds = Path(__file__).resolve().parents[4] / '02_discovery_stages/stage12/plan_a1_cont_md/seeds'
    centers = np.loadtxt(seeds/'seed_d4_108.txt', dtype=np.int32)
    incumbent = np.loadtxt(seeds/'seed_d5_367.txt', dtype=np.int32)
    assert centers.shape == (108, 4) and incumbent.shape == (367, 5)
    assert independent(centers) and independent(incumbent)
    space = np.array(list(product(range(7), repeat=4)), dtype=np.int32)
    translations = ((centers[None, :, :] + space[:, None, :]) % 7) @ np.array([343, 49, 7, 1])
    for axis in range(5):
        suffix = np.delete(incumbent, axis, axis=1)
        close = np.all(np.isin((space[:, None, :] - suffix[None, :, :]) % 7, (0, 1, 6)), axis=2)
        for translated in translations:
            flow_certificate(close[translated], 3260*len(centers))
        print(f'Prefix axis {axis}: verified 2,401 integral flows at cost 3.260 per center.')


if __name__ == '__main__':
    main()
