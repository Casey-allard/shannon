"""Integer checks for the B157 stopped-prefix policy conversion."""
from collections import Counter
from itertools import product
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[4] / 'scripts'))
from calibration_suite import build_g27, c5_nonlinear_keyed_flat_4d

if not __debug__:
    raise RuntimeError("Run with assertions")


def check(words, q, k):
    n, total = len(words[0]), len(words)
    assert 2 <= n and 1 <= k <= n
    paths = []
    for x in words:
        free = list(range(n))
        path = []
        for j in range(k):
            i = free.pop((sum(a for _, a in path) + j) % len(free))
            path.append((i, x[i]))
        paths.append(tuple(path))
    counts = Counter(p[:j] for p in paths for j in range(1, k + 1))
    score = Counter()
    old = 0
    for p, mass in Counter(paths).items():
        old += mass**5
        node = next((p[:j] for j in range(1, k + 1)
                     if counts[p[:j]] * n**2 <= total), p)
        score[node] += mass**5
    assert len(score) <= 1 + q*n**3
    node = max(score, key=score.get)
    sites = [i for i, _ in node]
    fill = [i for i in range(n) if i not in sites][:k-len(sites)]
    answers = Counter()
    exceptional = 0
    for x, p in zip(words, paths):
        prefix = tuple((i, x[i]) for i in sites)
        assert (prefix == node) == (p[:len(node)] == node)
        new = p if prefix == node else prefix + tuple((i, x[i]) for i in fill)
        assert len(new) == len({i for i, _ in new}) == k
        exceptional += set(i for i, _ in new) != set(sites + fill)
        answers[new] += 1
    assert exceptional * n**2 <= total
    assert sum(v**5 for v in answers.values()) >= score[node]
    assert score[node] * len(score) >= old
    print(q, n, k, len(score), exceptional, total)
    return exceptional


if __name__ == '__main__':
    keyed = c5_nonlinear_keyed_flat_4d()
    check(keyed, 5, 3)
    check([(u, 2*u % 5) for u in range(5)], 5, 2)
    check([a + b for a, b in product(keyed, repeat=2)], 5, 6)
    assert len(build_g27()[0]) == 27
    check(list(product(range(27), repeat=3)), 27, 2)
    assert check(list(product(range(7), repeat=5)), 7, 4)
