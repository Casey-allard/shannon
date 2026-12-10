"""Integer certificate for the 13-coordinate dual-line test and its counterexample."""
from collections import Counter
from functools import cache
from itertools import combinations, product

Q = 10**7
LOW = 5549581
HIGH = 5549582
H = (
    (1, 0, 0, 0, 0, 5, 1, 2, 0, 1, 3, 6, 3),
    (0, 4, 0, 0, 0, 0, 2, 0, 4, 4, 5, 4, 4),
    (0, 0, 1, 0, 0, 5, 5, 6, 0, 2, 1, 0, 3),
    (0, 0, 0, 1, 0, 3, 5, 1, 3, 2, 3, 2, 6),
    (0, 0, 0, 0, 1, 0, 5, 6, 6, 6, 1, 1, 3),
)


def rotations(v):
    return (v, v[1:] + v[:1], v[2:] + v[:2])


@cache
def row_numerator(t, composition):
    row = [1, 0, 0, 0, 0, 0, 0]
    for j, count in enumerate(composition):
        for _ in range(count):
            row = [Q*row[x] + t*(row[(x-j) % 7] + row[(x+j) % 7]) for x in range(7)]
    return row[0]


def forbidden(composition):
    zeros, *counts = composition
    w = 13 - zeros
    if w <= 5:
        end = w - 1
    elif w <= 9:
        end = 3
    elif w <= 12:
        end = 2
    else:
        end = 1
    return any((0, w-j, j) in rotations(tuple(counts)) for j in range(end+1))


def column_rank(cols):
    rows = [[row[j] for j in cols] for row in H]
    rank = 0
    for j in range(len(cols)):
        if rank == len(H):
            break
        pivot = next((s for s in range(rank, len(H)) if rows[s][j]), None)
        if pivot is None:
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        inverse = pow(rows[rank][j], -1, 7)
        rows[rank] = [a*inverse % 7 for a in rows[rank]]
        for s in range(rank + 1, len(H)):
            scale = rows[s][j]
            rows[s] = [(a-scale*b) % 7 for a, b in zip(rows[s],rows[rank],strict=True)]
        rank += 1
    return rank


def main():
    def cubic(u):
        return Q**3-u*Q**2-2*u*u*Q+u**3
    assert cubic(LOW) > 0 > cubic(HIGH)
    killed = Counter()
    for w in range(1, 14):
        for a in range(w+1):
            for b in range(w-a+1):
                v = (a, b, w-a-b)
                if v != min(rotations(v)):
                    continue
                composition = (13-w,) + v
                for t in (LOW, HIGH):
                    assert (row_numerator(t, composition) > 7**4 * Q**13) == forbidden(composition)
                killed[w] += forbidden(composition)
    assert sum(killed.values()) == 42
    assert sum(killed[w] for w in range(6,14)) == 27
    rank_support = [0]*6
    for k in range(14):
        for cols in combinations(range(13), k):
            rank_support[column_rank(cols)] = k
    assert rank_support == [0,1,2,4,7,13]

    base = (Q+2*LOW)**13
    masses = []
    for y in product(range(7), repeat=5):
        if next((v for v in y if v), 0) != 1:
            continue
        word = [sum(u*v for u,v in zip(y,col,strict=True)) % 7 for col in zip(*H,strict=True)]
        composition = tuple(sum(min(x,(-x) % 7) == j for x in word) for j in range(4))
        assert not forbidden(composition)
        mass = 7*row_numerator(LOW,composition) - base
        masses.append((mass,y))
    masses.sort(reverse=True)
    assert len(masses) == 2801
    assert [row[1] for row in masses[:2]] == [(0,1,3,0,0),(1,3,1,1,1)]
    upper_one = 7**13 * Q**13 // (base + masses[0][0])
    upper_two = 7**13 * Q**13 // (base + masses[0][0] + masses[1][0])
    assert (upper_one, upper_two) == (5787423,5700458)
    edge = (1,0,-1,0,1,0,0,-1,1,0,0,-1,0)
    assert all(sum(a*b for a,b in zip(row,edge,strict=True)) % 7 == 0 for row in H)
    print("42 scalar compositions fail, including 27 at weight at least six.")
    print("All 2,801 lines pass for the matrix with generalized weights (6,9,11,12,13).")
    print(f"Strongest single rational-kernel cap {upper_one}; two-line cap {upper_two}.")


if __name__ == "__main__":
    main()
