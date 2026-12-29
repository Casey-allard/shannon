"""Exact reorientation of three pairs of rows. Same input as phase_lift."""

from itertools import combinations, product

from phase_lift import W, rotate


def hood(x):
    a = [0]
    for p in (1, 7, 49, 343):
        a = [j + p * ((x // p + d) % 7) for j in a for d in (-1, 0, 1)]
    return set(a)


def check(A, B, D, Z):
    def through(T):
        neighbors = {a: H[a] & B for a in T}
        return {z: set().union(*(neighbors[x] for x in H[z] & T)) for z in H}

    L, R = map(through, [A, D])
    U = {x for x in H if not L[x] & R[x]}
    assert Z <= U
    G = {x: {y for y in U if y in H[x] or L[x] & R[y] or R[x] & L[y]} for x in U}
    assert all(y not in G[x] for x, y in combinations(Z, 2))
    groups = {a: {a} for a in Z}

    def rec(todo):
        if not todo:
            return True
        choices = {x: [a for a in G[x] & Z if groups[a] <= G[x]] for x in todo}
        x = min(todo, key=lambda x: len(choices[x]))
        for a in choices[x]:
            groups[a].add(x)
            if rec(todo - {x}):
                return True
            groups[a].remove(x)
        return False

    assert rec(U - Z)
    assert set().union(*groups.values()) == U
    assert all(
        y in G[x] for group in groups.values() for x, y in combinations(group, 2)
    )
    return len(U)


# Enumerate every orientation constraint pattern for two occurrences per pair.
arcs = [(i, j) for i in range(4) for j in range(i // 2 * 2 + 2, i // 2 * 2 + 4)]
for mask in range(4096):
    edges = [e for k, e in enumerate(arcs) if mask >> k & 1]
    start = {i for i in (0, 1) if mask >> (8 + i) & 1}
    end = {i for i in (4, 5) if mask >> (6 + i) & 1}
    force = set(start)
    for x, y in edges:
        if x in force:
            force.add(y)
    assert (not force & end) == any(
        all(t[x] for x in start)
        and not any(t[x] for x in end)
        and all(t[x] <= t[y] for x, y in edges)
        for t in product((0, 1), repeat=6)
    )

assert set(map(rotate, W)) == W
S = [{x // 7 for x in W if x % 7 == i} for i in range(7)]
C = [S[i] | S[i - 1] for i in range(7)]
H = {x: hood(x) for x in range(2401)}
print([check(C[(i + 2) % 7], C[(i + 4) % 7], C[(i + 6) % 7], S[i]) for i in range(7)])
