"""Exact checks for the switched pentagon code and its crossing matchings."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations, product


def near(x, y):
    return all((a-b) % 5 in (0, 1, 4) for a,b in zip(x,y))


def main():
    code = {(i, 2*i % 5, j, (2 if i == 0 else 3)*j % 5)
            for i,j in product(range(5), repeat=2)}
    assert len(code) == 25 and all(not near(a,b) for a,b in combinations(code,2))
    diff = Counter(tuple((x-y)%5 for x,y in zip(a,b)) for a,b in product(code, repeat=2))
    assert {d for d,count in diff.items() if count == len(code)} == {(0,0,0,0)}
    energy = sum(v*v for v in diff.values())
    assert energy == 8425 and Fraction(energy, 25**3) == Fraction(337, 625)
    print("25 independent words, trivial physical stabilizer, energy ratio 337/625.")
    matchings = []
    for p in permutations(range(5)):
        if all(near((j,2*j%5), (p[j],3*p[j]%5)) for j in range(5)):
            matchings.append(p)
    assert matchings == [(0,1,3,2,4), (0,2,1,4,3)]
    assert not any(all(p[j]==(a*j+b)%5 for j in range(5))
                   for p in matchings for a,b in product(range(1,5),range(5)))
    print("Exactly two zero-shift crossing matchings; neither is affine.")


if __name__ == "__main__":
    main()
