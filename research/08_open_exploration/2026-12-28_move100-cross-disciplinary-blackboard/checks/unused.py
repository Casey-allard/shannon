"""Two open positions in the cyclic gluing identity. Same input as phase_lift."""

from itertools import combinations, product

from phase_lift import W, rotate


def separate(x, y):
    return any((u - v) % 7 in (2, 3, 4, 5) for u, v in zip(x, y, strict=True))


before = {"02", "10", "14", "22", "34", "36", "41", "60", "64"}
after = (before - {"64"}) | {"53", "55"}
for family in (before, after):
    assert all(
        separate(tuple(map(int, x)), tuple(map(int, y)))
        for x, y in combinations(family, 2)
    )
assert {int(x[1]) for x in before} == set(range(7)) - {3, 5}
print("PASS nine to ten")


def path(m):
    n = 0
    while m:
        if m & 3 == 3:
            n += 1
            m >>= 2
        else:
            m >>= 1
    return n


def gain(m):
    return (path(2 * m + 1) - path(m), path(32 + m) - path(m))


for m in range(32):
    l, r = gain(m)
    for left, right in product((0, 1), repeat=2):
        pairs = [
            (i, (i + 1) % 7)
            for i in range(7)
            if all((m + 32 * right + 64 * left) >> j & 1 for j in (i, (i + 1) % 7))
        ]
        exact = max(
            len(A)
            for k in range(4)
            for A in combinations(pairs, k)
            if len(set().union(*A)) == 2 * k
        )
        assert exact == path(m) + max(
            left * l + right * r - int(m == 31) * left * right, left * right
        )
print("PASS all 128 masks")


def hood(x):
    a = [0]
    for p in (1, 7, 49, 343):
        a = [j + p * ((x // p + d) % 7) for j in a for d in (-1, 0, 1)]
    return set(a)


def cover(U, Z, extra):
    J = {x: (Z & H[x]) | extra for x in U - Z}
    Q = {a: {a} & Z for a in Z | extra}

    def rec(todo):
        if not todo:
            return True
        choices = {x: [a for a in J[x] if Q[a] <= H[x]] for x in todo}
        x = min(todo, key=lambda x: len(choices[x]))
        for a in choices[x]:
            Q[a].add(x)
            if rec(todo - {x}):
                return True
            Q[a].remove(x)
        return False

    assert rec(U - Z)
    assert set().union(*Q.values()) == U
    assert all(y in H[x] for group in Q.values() for x, y in combinations(group, 2))


assert set(map(rotate, W)) == W
H = {x: hood(x) for x in range(2401)}
S = [{x // 7 for x in W if x % 7 == i} for i in range(7)]
C = [S[i] | S[i - 1] for i in range(7)]
total = 0
for i in range(7):
    B = (C + C)[i : i + 5]
    T = {x: sum(1 << a for a, b in enumerate(B) if x in b) for x in set.union(*B)}
    L = {x for x, m in T.items() if gain(m)[0]}
    R = {x for x, m in T.items() if gain(m)[1]}
    assert 31 not in T.values()
    base = sum(map(path, T.values())) + len(L) + len(R)
    Z = S[(i + 5) % 7]
    assert base + len(Z) == 367
    blockers = {x: H[x] & (L | R) for x in H}
    for r in [None] + sorted(L ^ R):
        extra = set() if r is None else {r}
        U = {x for x in H if blockers[x] <= extra}
        assert Z <= U and not Z & extra
        cover(U, Z, extra)
        total += 1
        if not extra:
            print(i, base, len(U), len(Z), len(Z - T.keys()))
assert total == 733
print("PASS", total, "covers")
