"""Exact certificates for the five-arc relaxation of two heptagon coordinates."""
from collections import Counter
from itertools import combinations

MASS = 7021
MIX = {
    0x0a05020: 430,
    0x140a040: 430,
    0x0a04480: 14,
    0x0024480: 49,
    0x0a040a0: 122,
    0x15040a0: 84,
    0x140c0a0: 196,
    0x08140a0: 628,
    0x1028120: 392,
    0x0048120: 98,
    0x0050120: 196,
    0x1408140: 234,
    0x1028140: 680,
    0x00a8140: 80,
    0x15002a0: 112,
    0x1402801: 350,
    0x1502801: 80,
    0x01a0481: 32,
    0x0814081: 1242,
    0x1014081: 36,
    0x102c081: 164,
    0x1024481: 67,
    0x1120501: 2,
    0x0280901: 234,
    0x0240681: 52,
    0x080d002: 252,
    0x140d002: 80,
    0x0a05402: 66,
    0x0809202: 141,
    0x1409202: 312,
    0x0489202: 134,
    0x0481602: 32,
}

SCALE = 19548096
TRANSFERS = [
    (0x1100000, 0x0900000, 17620136),
    (0x1008000, 0x0808000, 30318696),
    (0x0010000, 0x0100000, -22046736),
    (0x0020000, 0x0100000, -151807468),
    (0x0028000, 0x0500000, 23927871),
    (0x1028000, 0x1408000, -10027040),
    (0x0048000, 0x0900000, -41075897),
    (0x0050000, 0x0500000, -21964044),
    (0x0088000, 0x0900000, 74037364),
    (0x1000400, 0x0800400, 17219320),
    (0x1100400, 0x0900400, -17620136),
    (0x0040400, 0x0808000, -44522886),
    (0x0080400, 0x0808000, 48845388),
    (0x0180400, 0x0140400, 14460628),
    (0x1100800, 0x1200400, 16158499),
    (0x0040800, 0x0408000, -15294846),
    (0x0080800, 0x0808000, -12165913),
    (0x0101000, 0x0400400, -2515490),
    (0x0201000, 0x0408000, -11666253),
    (0x0401000, 0x0500000, -40533516),
    (0x0501000, 0x0500400, -10175296),
    (0x0a01000, 0x0120400, -10448584),
    (0x0409000, 0x0120400, -183414),
    (0x1009000, 0x0480400, 2756502),
    (0x0081400, 0x1408000, 22810582),
    (0x0002400, 0x0900000, -10250946),
    (0x0102400, 0x0900400, -22915880),
    (0x0004400, 0x0900000, 84491816),
    (0x0204400, 0x1200400, 32322515),
    (0x1000020, 0x0800020, -45080740),
    (0x1100020, 0x0900020, 13295908),
    (0x0040020, 0x0800400, -2893537),
    (0x0050020, 0x0a00400, -2479776),
    (0x0080020, 0x0800400, 58818508),
    (0x0180020, 0x0140020, 22491824),
    (0x0088020, 0x0900400, -879960),
    (0x1001020, 0x1020020, -3786945),
    (0x0402020, 0x0240020, 12953998),
    (0x0104020, 0x0140020, 21185800),
    (0x0204020, 0x0280020, -371870),
    (0x0804020, 0x1010020, -4679776),
    (0x1004020, 0x0a00020, -14085643),
    (0x000c020, 0x0140400, 8937712),
    (0x0014020, 0x0280400, 6557865),
    (0x1400040, 0x0a00020, 2541217),
    (0x1010040, 0x0a00020, 12513330),
    (0x0240040, 0x0900800, -8502246),
    (0x0480040, 0x0240020, 3166838),
    (0x0088040, 0x1200400, 13570083),
    (0x0104040, 0x0280020, -1306024),
    (0x0014040, 0x0140400, -23647720),
    (0x1008080, 0x0404020, 3268833),
    (0x1000120, 0x1200020, 21580618),
    (0x1400001, 0x1400020, 5292337),
    (0x0280001, 0x1010001, 60747848),
    (0x0480001, 0x1020001, 34752284),
    (0x0200201, 0x1010001, -69504568),
]


def coordinates(x):
    return [divmod(i, 5) for i in range(25) if x >> i & 1]


def images(x, n):
    # Row-major 5x5 input. On the torus also allow every translation.
    points = coordinates(x)
    for _ in range(4):
        for mirror in [1, -1]:
            for a in range(n if n == 7 else 1):
                for b in range(n if n == 7 else 1):
                    yield sum(1 << (((i+a) % n)*n + (mirror*j+b) % n)
                              for i, j in points)
        points = [(j, -i) for i, j in points]


def local(x):
    points = coordinates(x)
    for _ in range(4):
        for mirrored in (False, True):
            yield sum(1 << (i*5 + (4-j if mirrored else j)) for i, j in points)
        points = [(j, 4-i) for i, j in points]


def independent(available, chosen=0):
    yield chosen
    while available:
        bit = available & -available
        available ^= bit
        i, j = coordinates(bit)[0]
        near = sum(1 << (5*r+c) for r in range(5) for c in range(5)
                   if abs(r-i) <= 1 and abs(c-j) <= 1)
        yield from independent(available & ~near, chosen | bit)


def patterns(x, limit):
    bits = [1 << i for i in range(25) if x >> i & 1]
    for k in range(1, limit+1):
        for part in combinations(bits, k):
            yield sum(part)


def run():
    packings = set(independent((1 << 25)-1))
    assert set(MIX) <= packings and min(MIX.values()) > 0 and sum(MIX.values()) == MASS
    freq = Counter()
    for x, mass in MIX.items():
        for y in local(x):
            for p in patterns(y, 2):
                freq[p] += mass
    # Verify all one- and two-word inclusion probabilities across all placements.
    values = {}
    for p in patterns((1 << 25)-1, 2):
        key = min(images(p, 7))
        assert values.setdefault(key, freq[p]) == freq[p]
    num = 49 * freq[1]
    assert num * 1003 == 10129 * 8 * MASS
    print('Consistent pair probabilities at virtual count 10129/1003 > 10.')

    charge = Counter()
    for x, y, price in TRANSFERS:
        assert 1 <= x.bit_count() == y.bit_count() <= 3
        assert min(images(x, 7)) == min(images(y, 7))
        first, second = set(local(x)), set(local(y))
        for z in first:
            charge[z] += price * len(second)
        for z in second:
            charge[z] -= price * len(first)
    tight = 0
    for x in packings:
        slack = SCALE*(250 - 49*x.bit_count()) + sum(charge[p] for p in patterns(x, 3))
        assert slack >= 0, (x, slack)
        tight += (slack == 0)
    print(len(packings), 'packings checked,', tight, 'tight. Upper bound 10.')
    code = [(0, 0), (0, 2), (1, 4), (2, 6), (2, 1),
            (3, 3), (4, 5), (4, 0), (5, 2), (6, 4)]
    for a, b in combinations(code, 2):
        assert any((i-j) % 7 in (2, 3, 4, 5) for i, j in zip(a, b))
    print('Ten-word matching code verified.')


if __name__ == '__main__':
    run()
