"""Exact small controls for the quotient and retained check criterion."""
from itertools import product

V = set(product(range(7), repeat=2))


def dot(u, v):
    return sum(a*b for a, b in zip(u, v)) % 7


def subtract(u, v):
    return tuple((a-b) % 7 for a, b in zip(u, v))


def check():
    gains = {}
    for x, y, z in product((-1, 0, 1), repeat=3):
        label = ((y-2*x) % 7, (z-3*x) % 7)
        assert label not in gains
        gains[label] = x % 7
    for x, y, z in product(range(7), repeat=3):
        label = ((y-2*x) % 7, (z-3*x) % 7)
        assert (gains.get(label) == x) == ({x, y, z} <= {0, 1, 6})

    spaces = [{(0, 0)}, V]
    for u in [(0, 1)] + [(1, j) for j in range(7)]:
        spaces.append({(i*u[0] % 7, i*u[1] % 7) for i in range(7)})
    kernels = [{v for v in V if all(dot(u, v) == 0 for u in space)}
               for space in spaces]
    for i, j in product(range(len(spaces)), repeat=2):
        direct = {subtract(x, y) for x in kernels[i] for y in kernels[j]}
        shared = spaces[i] & spaces[j]
        assert direct == {v for v in V if all(dot(u, v) == 0 for u in shared)}
    print("PASS: 343 triple differences and 100 ordered check-space pairs in dimension two")


if __name__ == "__main__":
    check()
