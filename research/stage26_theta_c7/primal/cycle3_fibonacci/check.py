"""Compare rational Fibonacci lattices after seven-bin quantization on the square."""
from collections import Counter
from functools import cache
from itertools import product


def packing_number(points):
    size = len(points)
    closed = []
    for x in points:
        mask = sum(1 << i for i,y in enumerate(points)
                   if all((a-b) % 7 in (0,1,6) for a,b in zip(x,y)))
        closed.append(mask)

    @cache
    def best(mask):
        if not mask:
            return 0
        i = max((i for i in range(size) if (mask >> i) & 1),
                key=lambda i: (mask & closed[i]).bit_count())
        return max(best(mask ^ (1 << i)), 1+best(mask & ~closed[i]))

    return best((1 << size)-1)


def phases(modulus, slope):
    counts = Counter()
    for a,b in product(range(modulus),repeat=2):
        points = {(((7*j+a)//modulus) % 7, ((7*slope*j+b)//modulus) % 7)
                  for j in range(modulus)}
        counts[packing_number(sorted(points))] += 1
    return dict(sorted(counts.items()))


if __name__ == '__main__':
    assert next(k for k in range(1,13) if pow(7,k,13) == 1) == 12
    theta_upper_numerator = 3317667207395
    theta_upper_denominator = 10**12
    assert 7**21 * theta_upper_denominator**34 > theta_upper_numerator**34
    expected = {(5,3): {5:25}, (8,5): {7:32, 8:32}, (13,8): {7:104, 8:52, 9:13},
                (21,13): {7:147, 9:294}, (10,3): {10:100}}
    for (modulus,slope), control in expected.items():
        found = phases(modulus,slope)
        assert found == control
        print(f'Order {modulus}, slope {slope}, packing sizes and phase counts {found}')
