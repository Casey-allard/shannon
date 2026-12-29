"""Exact alpha(C7 square times complement). Run with python3 -B catalyst.py."""
from itertools import combinations
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from refill_square import reps, separated


def patterns():
    # Six dividers among ten slots distribute four units of deficit.
    for pos in combinations(range(10), 6):
        totals = [10 - (j-i-1) for i, j in zip((-1,)+pos, pos+(10,))]
        if totals[0] != 10:
            continue
        n = [0]
        for i in range(1, 7):
            n.append(n[-1] + totals[i] - totals[(i+2) % 7])
        n = tuple(x + (22-sum(n))//7 for x in n)
        assert sum(n) == 22 and min(n) >= 0
        assert all(n[i]+n[(i+2)%7]+n[(i+4)%7] == totals[i] for i in range(7))
        yield n


def canonical(n):
    return min(tuple(n[(i+s*j)%7] for j in range(7))
               for i in range(7) for s in (1, -1))


# Lower witness and positive search control.
code = [(7*i+y, i) for i in range(7) for y in (0, 2, 4)]
assert all(separated(x, y) or (i-j)%7 in (1, 6)
           for (x, i), (y, j) in combinations(code, 2))
control = sum(1 << x for x, i in code if i in (0, 2, 4))
cases = [(control, (3,)*7)]
seen = set()
# Favor tight triples early in the recursion.
for n in sorted(patterns(), key=lambda n: (n[0]+n[2]+n[5], n[0]+n[5]+n[3], n[5]),
                reverse=True):
    if canonical(n) not in seen:
        seen.add(canonical(n))
        cases.extend((s, n) for s in reps)
assert len(seen) == 20 and len(cases) == 61
data = ''.join(' '.join(map(str, (s, *n)))+'\n' for s, n in cases)
with TemporaryDirectory() as tmp:
    binary = Path(tmp)/'search'
    run(['c++', '-std=c++17', '-O3', Path(__file__).with_suffix('.cpp'),
         '-o', binary], check=True)
    result = run([binary], input=data, text=True, capture_output=True, check=True)
assert result.stdout.split() == ['1'] + ['0']*60
print('21 verified, 22 excluded across 20 layer patterns and 3 square orbits.')
