"""Identify the signed axis words with closed-neighborhood queries on the heptagon torus."""
from itertools import combinations, product


def hit(probe, word):
    return int(all((a-b) % 7 in (0, 1, 6) for a, b in zip(probe, word, strict=True)))


def axis_words(n):
    words = [(0,) * n]
    for i in range(n):
        for sign in (1, -1):
            words.append(tuple(sign if j == i else 0 for j in range(n)))
    return words


def optimal_probes(n):
    # Use one representative of each nonconstant complementary bit pair.
    width = (2*n).bit_length()
    columns = [bits for bits in product((0, 1), repeat=width)
               if bits[0] == 1 and 0 in bits][:n]
    assert len(columns) == n
    return [tuple(1 if bit else -1 for bit in row) for row in zip(*columns, strict=True)]


def signatures(probes, words):
    return [tuple(hit(probe, word) for probe in probes) for word in words]


def audit():
    for n in range(1, 33):
        words = axis_words(n)
        probes = optimal_probes(n)
        assert len(set(signatures(probes, words))) == len(words)
        assert 2**(len(probes)-1) < 2*n+1 <= 2**len(probes)
    words = axis_words(3)
    probes = [(1, 1, 1), (1, -1, -1), (-1, 1, -1)]
    codes = signatures(probes, words)
    assert codes == [(1,1,1), (1,1,0), (0,0,1), (1,0,1), (0,1,0), (1,0,0), (0,1,1)]
    assert set(signatures([words[0]], words)) == {(1,)}
    profiles = {tuple(hit(p, w) for w in words) for p in product(range(7), repeat=3)}
    assert len(profiles) == 34
    assert sum(len(set(zip(*triple))) == 7 for triple in combinations(profiles, 3)) == 8
    assert all(len(set(signatures(probes, words))) < 7 for probes in combinations(words, 5))
    assert len(set(signatures(words[1:], words))) == 7
    print('Seven distinct signatures from three probes. Eight unordered triples of response profiles work.')
    print('With probes restricted to the candidate words the minimum is six.')


if __name__ == '__main__':
    audit()
