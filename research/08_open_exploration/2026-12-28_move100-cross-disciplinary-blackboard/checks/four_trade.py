"""Integer fractional clique covers for simultaneous sum-3 and reflected sum-6 trades."""
from fractions import Fraction as F
from consecutive import T, Z, product, shifts, signs

if not __debug__:
    raise RuntimeError("enable assertions")

ONE = """
006:62 060:14 066:38 101:14 162:100 221:48 230:38 250:22
300:60 301:14 310:48 311:114 312:434 320:58 321:100 340:48
341:220 351:38 360:126 361:276 401:100 406:276 416:434 460:100
462:276 500:276 501:126 510:38 511:16 520:220 521:74 540:100
541:20 550:114 551:48 560:14 561:98 611:60 640:48 651:26
661:16
"""
TWO = [
    (
        "16/17:67655 16/20:9189 16/24:152 17/17:46215 17/20:43537 "
        "17/23:15820 17/26:2608 19/19:214038 19/25:68898 24/25:17174 "
        "24/26:11898 26/26:45781 27/30:45781 28/30:34035 31/31:26747"
    ),
    (
        "3/10:75034 5/10:136664 5/28:75034 7/7:27874 7/20:14465 "
        "7/24:41434 10/20:54090 11/20:20338 11/21:54090 11/24:14465 "
        "14/16:17326 14/17:123554 15/17:17326 24/24:27874"
    ),
    (
        "0/0:26747 1/3:34035 1/4:45781 5/5:45781 5/7:11898 5/12:2608 "
        "6/7:17174 6/12:58457 6/14:10442 7/15:152 8/14:15820 11/11:21769 "
        "11/15:9189 12/12:162556 14/14:8668 14/15:67655 14/28:110797"
    ),
]
MORE = [
    (
        "16/16:84184 17/17:106010 19/19:188209 20/20:45919 23/23:129819 "
        "24/24:30046 26/26:30046 27/27:54422 31/31:21542"
    ),
    (
        "3/3:20409 4/4:49320 5/5:136905 7/7:99774 10/10:107994 "
        "12/12:32597 14/14:67177 17/17:70579 19/19:13322 24/24:83901 "
        "26/26:25511 27/27:42518"
    ),
    (
        "0/0:19275 4/4:47620 5/5:41384 7/7:41384 8/8:125284 11/11:25511 "
        "12/12:186508 14/14:108277 15/15:73980 28/28:13039"
    ),
]
alt = [6, 8, 42, 43]
target = F(32588, 10000)
W = signs('+++++')


def encode(box):
    return {(a+7*b, t) for (a, b), t in box}


boxes = [encode(signs(''.join('+' if p >> j & 1 else '-' for j in range(5))))
         for p in range(32)]
full = encode(shifts([T]*5))
J = [{t for b, t in full if b == a} for a in range(49)]
assert J[0] == {0} and all(len(j) >= 2 for j in J[1:])
base = {(a, b, t) for a, b, t in product(range(49), range(49), Z)
        if all((t-u-v) % 7 < 3 for u in J[a] for v in J[b])}
assert len(base) == 323
extra = {(a, 2) for a in alt} | {((-a % 7)+7*(-(a//7) % 7), 0) for a in alt}
one = {(a, t) for a, b, t in base if b == 0} | extra | {(0, 3), (0, 6)}
entries = [(int(k[0]), int(k[1]), int(k[2]), int(w))
           for k, w in (row.split(':') for row in ONE.split())]
assert all(w > 0 for *_, w in entries)
minimum = min(sum(w for i, j, s, w in entries
                  if (((a % 7-i) % 7, (a//7-j) % 7), (t-s) % 7) in W)
              for a, t in one)
cost = sum(w for *_, w in entries)
print(1, len(one), minimum, cost)
assert minimum >= 810 and (2+F(cost, 810))*49 < target**5
for m, table, den in [(2, TWO, 10**6), (3, MORE, 10**6)]:
    rows = []
    for s, line in enumerate(table):
        for pair in line.split():
            mask, w = pair.split(':')
            masks = list(map(int, mask.split('/')))
            assert masks[0] == masks[-1] or m == 2
            assert int(w) > 0
            for i, j in [masks, masks[::-1]]:
                rows.append((s, boxes[i], boxes[j], int(w)))
    types = base | {(a, 0, t) for a, t in extra}
    if m == 2:
        types |= {(0, a, t) for a, t in extra}
    minimum = min(sum(w for s, P, Q, w in rows
                      if any((a, u) in P and (b, v) in Q and (t-u-v) % 7 == s
                             for u in T for v in T)) for a, b, t in types)
    weight = sum(row[-1] for row in rows)
    print(m, len(types), minimum, weight)
    assert minimum >= den
    assert (4+F(weight, den))*7**(3*m-1) < target**(5*m)
assert 343 < target**5
