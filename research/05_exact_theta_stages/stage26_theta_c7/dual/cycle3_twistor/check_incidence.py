"""Exact small configurations for projective-line and torus models of the heptagon."""
from itertools import combinations, product


def close(x, y):
    return all((a-b) % 7 in (0, 1, 6) for a, b in zip(x,y,strict=True))


def symbol_line(i):
    i %= 7
    return i, (i+1) % 7


def bracket(i, j):
    """The wedge of the two edge lines, a Vandermonde determinant up to orientation."""
    vertices = (*symbol_line(i), *symbol_line(j))
    value = 1
    for a,b in combinations(vertices,2):
        value *= b-a
    return value


def cross():
    words = [(0,0,0)]
    for i in range(3):
        for value in (1,-1):
            word = [0]*3
            word[i] = value
            words.append(tuple(word))
    return words


def square():
    return [((7*k//10)%7, (21*k//10)%7) for k in range(10)]


def check_square_strip():
    columns = [{(i, 0), (i, 1)} for i in range(7)]
    strip = set.union(*columns)
    cliques = [columns[i] | columns[(i + 1) % 7] for i in range(7)]
    outer_pairs = set()
    for i, clique in enumerate(cliques):
        assert all(close(x, y) for x, y in combinations(clique, 2))
        assert clique & cliques[(i + 1) % 7] == columns[(i + 1) % 7]
        for x, y in product(columns[i], columns[(i + 2) % 7]):
            assert not close(x, y)
            outer_pairs.add(frozenset((x, y)))
    assert len(outer_pairs) == 28
    assert not any(all(labels[i] != labels[(i + 1) % 7] for i in range(7))
                   for labels in product((0, 1), repeat=7))
    extra = {(0, 2), (3, 2), (5, 2)}
    enlarged = strip | extra
    # Coincident lines would give identical closed neighborhoods.
    for vertices, expected in ((strip, 7), (enlarged, 14)):
        signatures = {frozenset(y for y in vertices if close(x, y)) for x in strip}
        assert len(signatures) == expected


def audit():
    check_square_strip()
    assert all((bracket(i,j) == 0) == close((i,), (j,)) for i,j in product(range(7),repeat=2))
    words = cross()
    opposite = {(1,2),(3,4),(5,6)}
    assert {(i,j) for i,j in combinations(range(7),2)
            if not close(words[i],words[j])} == opposite
    assert all((sum(bracket(a,b)**2 for a,b in zip(words[i],words[j])) == 0) == ((i,j) not in opposite)
               for i,j in combinations(range(7),2))
    occupied = {}
    for i,(a,b) in enumerate(square()):
        for du,dv in product((0,1),repeat=2):
            point = (a+du)%7, (b+dv)%7
            assert point not in occupied
            occupied[point] = i
    assert len(occupied) == 40 and all(not close(u,v) for u,v in combinations(square(),2))
    return occupied


if __name__ == '__main__':
    audit()
    print('All 49 symbol-line tests agree with the cycle. The seven-word cube has exactly three skew pairs.')
    print('The ten disjoint two-coordinate squares cover 40 of the 49 cells.')
    print('The 14-word strip has seven overlapping four-cliques and 28 outer pairs.')
    print('Three extra words force all fourteen strip lines distinct even when repetitions are allowed.')
