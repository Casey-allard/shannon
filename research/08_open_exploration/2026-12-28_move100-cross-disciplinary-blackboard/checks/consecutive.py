"""Integer fractional clique covers when the omitted sums are 0,1,2."""
from sum_cliques import T, Z, product, shifts, signs

ONE = [
    (0, 6, 0, 14),
    (1, 0, 1, 14),
    (2, 2, 1, 48),
    (2, 4, 0, 48),
    (2, 5, 0, 120),
    (3, 0, 0, 120),
    (3, 0, 1, 14),
    (3, 1, 0, 48),
    (3, 1, 1, 114),
    (3, 2, 1, 100),
    (3, 4, 0, 74),
    (3, 4, 1, 220),
    (3, 5, 1, 38),
    (3, 6, 1, 276),
    (4, 0, 1, 100),
    (4, 6, 0, 100),
    (5, 0, 0, 276),
    (5, 0, 1, 126),
    (5, 1, 0, 38),
    (5, 1, 1, 16),
    (5, 2, 0, 220),
    (5, 2, 1, 74),
    (5, 4, 0, 100),
    (5, 4, 1, 58),
    (5, 5, 0, 114),
    (5, 6, 0, 14),
    (6, 0, 1, 126),
    (6, 3, 1, 58),
    (6, 4, 0, 48),
    (6, 6, 1, 16),
]

MANY = [
    (0, '----+', 2),
    (0, '---++', 2),
    (0, '--+-+', 11),
    (0, '-+-++', 2),
    (0, '+---+', 4),
    (0, '++--+', 4),
    (1, '---+-', 7),
    (1, '--+-+', 1),
    (1, '--+++', 1),
    (1, '-+-+-', 4),
    (1, '-++++', 6),
    (1, '+-+--', 7),
    (1, '++---', 1),
    (1, '++-++', 3),
    (1, '+++-+', 2),
    (2, '-+++-', 6),
    (2, '+-+--', 2),
    (2, '++-+-', 13),
    (2, '+++--', 2),
    (2, '++++-', 4),
]


def main():
    F = shifts([T]*5)
    J = {a: {u for b, u in F if a == b} for a in product(Z, repeat=2)}
    assert J[0, 0] == {0}
    assert all(len(B) >= 2 for a, B in J.items() if a != (0, 0))
    S = {0, 1, 2}
    W = signs('+++++')
    one = []
    for (a, b), t in product(J, Z):
        if all((t-u) % 7 in S for u in J[a, b]):
            one.append(sum(w for i, j, s, w in ONE
                           if (((a-i) % 7, (b-j) % 7), (t-s) % 7) in W))
    many = []
    rows = [(s, signs(p), w) for s, p, w in MANY]
    for a, b, t in product(J, J, Z):
        if all((t-u-v) % 7 in S for u in J[a] for v in J[b]):
            many.append(sum(w for s, B, w in rows
                            if any((a, u) in B and (b, v) in B and (t-u-v) % 7 == s
                                   for u in T for v in T)))
    assert all(r[-1] > 0 for r in ONE+MANY)
    assert len(one) == 65 and min(one) >= 810
    assert len(many) == 323 and min(many) >= 21
    assert sum(r[-1] for r in ONE) == 2732
    assert sum(r[-1] for r in MANY) == 84
    print("One block, many blocks: eligible types, minimum weights",
          (len(one), min(one)), (len(many), min(many)))
    # Compare to 3.2588 using exact integers, then induct by five sites.
    assert 49*(4*810+2732)*10000**5 < 810*32588**5
    assert 8*7**5*10000**10 < 32588**10
    assert 343*10000**5 < 32588**5


if __name__ == "__main__":
    main()
