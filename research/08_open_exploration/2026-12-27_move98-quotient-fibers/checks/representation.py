"""Direct verification of the local one-parity representation and product bound."""
from itertools import combinations, product
from math import comb

if not __debug__:
    raise RuntimeError("Run without -O")

F = range(7)
labels = list(product(F, repeat=2))
triples = list(product((-1, 0, 1), repeat=3))


def shift(x, y):
    choices = [a for a,b,c in triples
               if (y[0]-x[0]+2*a-b) % 7 == (y[1]-x[1]+3*a-c) % 7 == 0]
    assert len(choices) <= 1
    return choices[0] if choices else None


assert sum(shift(x,y) is None for x,y in combinations(labels, 2)) == 539
line = [(j, 2*j % 7) for j in F]
table = [[shift(x, y) for y in line] for x in line]
for i, j in product((0, 1, 3), repeat=2):
    assert (table[i][j] is None) == (abs(i-j) == 3)
assert table[0][1] == table[0][2] == -1


def word(f, g):
    # Types use the bit of f as the high bit.
    for i, j in product(range(3), repeat=2):
        t = 2*((f >> i) & 1) + ((g >> j) & 1)
        weight = 2**(i+j)
        for a, b in [(2, 1), (2, 3), (3, 1)]:
            yield weight, int(t in (a,b))
            yield -weight, int(t == a) + 2*int(t == b)


encoding = {x: list(word(*x)) for x in labels}
for x, y in product(labels, repeat=2):
    assert len(encoding[x]) == 54
    total = 0
    for (w,u), (z,v) in zip(encoding[x], encoding[y]):
        assert w == z
        total += w*table[u][v]
    assert total % 7 == (x[0]*y[1]-x[1]*y[0]) % 7
print("PASS: 539 forbidden letter pairs, path gadget, 2401 wedge identities")

# One parity on a product of actual binary edges. Check the voltage on each pair.
for m in (2, 3):
    cube = list(product((0, 1), repeat=m))
    good = []
    for c in product(F, repeat=m):
        if all(sum(z*table[i][j] for z,i,j in zip(c,x,y)) % 7
               for x,y in combinations(cube, 2)):
            good.append(c)
    assert ((1, 2) in good if m == 2 else not good)
    print(f"PASS: {len(good)} admissible check vectors for {m} binary factors")

# Cross all residue boundaries for three successive powers.
for p in (7, 49, 343):
    for t in range(0, 2*p+2):
        residue = sum((-1)**j * comb(t, j) for j in range(min(t, p-1)+1))
        assert residue % 7 == (t % p == 0)
print("PASS: multiplicity indicator across powers 7, 49 and 343")
