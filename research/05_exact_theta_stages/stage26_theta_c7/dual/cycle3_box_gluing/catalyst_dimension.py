"""Verify minimum-width embeddings of three complementary odd cycles."""
from itertools import combinations


def check(length):
    vertices = tuple(range(length))
    edges = {frozenset((v, (v+1) % length)) for v in vertices}
    width = (length+1)//2
    assert not any(all(edge.intersection(centers) for edge in edges)
                   for centers in combinations(vertices, width-1))
    centers = vertices[::2]
    assert all(edge.intersection(centers) for edge in edges)
    words = []
    for v in vertices:
        word = []
        for center in centers:
            if v == center:
                word.append(0)
            elif frozenset((v, center)) in edges:
                word.append(2)
            else:
                word.append(1)
        words.append(tuple(word))
    assert len(set(words)) == length
    for u, v in combinations(vertices, 2):
        close = all((a-b) % 7 in (0, 1, 6) for a, b in zip(words[u], words[v]))
        assert close == (frozenset((u, v)) not in edges)
    print(f'Complement of C{length}: minimum width {width}, all {length*(length-1)//2} pairs checked.')


if __name__ == '__main__':
    for length in (5, 7, 9):
        check(length)
