"""Verify clique covers with repeated five-coordinate signs."""
from itertools import combinations, product

if not __debug__:
    raise RuntimeError("enable assertions")

Z = range(7)
T = (-1, 0, 1)


def syndrome(a, b, c, d, t):
    return (a+c+d+3*t) % 7, (b+2*c+4*d+t) % 7


def shifts(letters):
    return {(syndrome(*x), x[-1]) for x in product(*letters)}


def signs(pattern):
    return shifts([(0, 1 if e == '+' else -1) for e in pattern])


patterns = {
    (0,): ['+++++'],
    (0, 1): ['--+-+', '--++-'],
    (0, 2): ['++-++', '++---'],
    (0, 3): ['+++++']*2,
    (0, 1, 3): ['--+--', '--++-', '--+--'],
    (0, 1, 4): ['--+--', '--++-', '-----'],
    (0, 2, 4): ['-----', '--+--', '--+--'],
}


def main():
    assert sum(syndrome(*x) == (0, 0) for x in product(T, repeat=5)) == 1
    assert 3268054**10 < 7**5*(5000000+3268054)*1000000**9
    full = shifts([T]*5)
    J = {a: {t for b, t in full if b == a} for a in product(Z, repeat=2)}
    assert J[0, 0] == {0}
    assert all(len(v) >= 2 for a, v in J.items() if a != (0, 0))
    for S, rows in patterns.items():
        boxes = [signs(p) for p in rows]
        eligible = 0
        for a, b, t in product(J, J, Z):
            if all((t-u-v) % 7 in S for u in J[a] for v in J[b]):
                eligible += 1
                assert any((a, u) in box and (b, v) in box and (t-u-v) % 7 == s
                           for box, s in zip(boxes, S) for u in T for v in T)
        print(S, eligible)
    covered = {tuple(sorted((a+e*s) % 7 for s in S))
               for S in patterns for a in Z for e in (-1, 1)}
    missing = {s for j in (1, 2, 3) for s in combinations(Z, j)}-covered
    assert missing == {tuple(sorted((i+j) % 7 for j in range(3))) for i in Z}
    print("Uncovered triples", len(missing))


if __name__ == "__main__":
    main()
