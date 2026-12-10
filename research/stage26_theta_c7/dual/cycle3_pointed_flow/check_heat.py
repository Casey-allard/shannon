"""Exact rational observer-centered heat identities on actual heptagon packings."""
from fractions import Fraction
from itertools import product


def advance(values, n):
    """Apply the numerator of a product of lazy nearest-neighbor walks."""
    for axis in range(n):
        output = {}
        for word, value in values.items():
            def neighbor(step):
                return word[:axis] + ((word[axis]+step) % 7,) + word[axis+1:]
            output[word] = 2*value + values[neighbor(-1)] + values[neighbor(1)]
        values = output
    return values


def heat_tables(code, horizon):
    n = len(next(iter(code)))
    denominator = 4**n
    heated = {p: int(p in code) for p in product(range(7), repeat=n)}
    returns = []
    pointed = []
    for s in range(horizon+1):
        returns.append({p: Fraction(heated[p], denominator**s) for p in code})
        weighted = {p: value**2 for p, value in heated.items()}
        for _ in range(horizon-s):
            weighted = advance(weighted, n)
        pointed.append({p: Fraction(value, denominator**(horizon+s)) for p, value in weighted.items()})
        heated = advance(heated, n)
    for first, second in zip(pointed, pointed[1:]):
        assert all(first[p] >= second[p] for p in first)
    assert all(pointed[0][p] == returns[-1][p] and pointed[-1][p] == returns[-1][p]**2 for p in code)
    averages = [sum(table.values()) / len(code) for table in returns]
    assert all(a >= b for a, b in zip(averages, averages[1:]))
    return returns, pointed


def main():
    line = {(0,), (2,), (4,)}
    returns, pointed = heat_tables(line, 6)
    assert returns[5][(0,)] == Fraction(107,256) < Fraction(1717,4096) == returns[6][(0,)]
    pair = {left + right for left in line for right in line}
    _, product_pointed = heat_tables(pair, 6)
    assert all(product_pointed[s][p+q] == pointed[s][p]*pointed[s][q]
               for p in line for q in line for s in range(7))
    square = {((7*k//10) % 7, (21*k//10) % 7) for k in range(10)}
    reflected = {((-x) % 7, y) for x, y in square}
    _, direct = heat_tables(square, 5)
    _, mirror = heat_tables(reflected, 5)
    assert all(direct[s][(x,y)] == mirror[s][((-x)%7,y)] for s in range(6) for x,y in square)
    print('Single-root return increases from 107/256 at step five to 1717/4096 at step six.')
    print('Pointed backward heat energies decrease at every ambient basepoint and multiply on the square product.')
    print('The centered energies agree under a reflection exchanging the two optimal square components.')


if __name__ == '__main__':
    main()
