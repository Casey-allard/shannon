"""Replay the odd-XOR, maximum-bag and padded-holonomy controls in C7^3."""
from collections import Counter
from functools import cache
from hashlib import sha256
from itertools import product
from pathlib import Path
import sys

DUAL = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(DUAL))
from verify_record_square_skew import maximum_square_codes, orbit


def mask(points):
    return sum(1 << (7*x+y) for x, y in points)


def vertices(bag):
    return [i for i in range(49) if 1 << i & bag]


def confusable(x, y):
    return all((a-b) % 7 in (0,1,6) for a,b in zip(divmod(x,7), divmod(y,7)))


def phase(bag, axis):
    counts = Counter(divmod(x,7)[axis] for x in vertices(bag))
    for s in range(7):
        if all(counts[i] == 1 + ((i-s)%7 in (0,2,4)) for i in range(7)):
            return s
    raise AssertionError('unexpected square profile')


def zero_xor_replay(bags, representatives):
    phases = {b: (phase(b,0),phase(b,1)) for b in bags}
    for fixed in representatives:
        row, col = phases[fixed]
        rows = [[b for b in bags if phases[b][0] == i and phases[b][1] != col]
                for i in range(7) if i != row]

        def triples(three):
            for x,y,z in product(*three):
                if len({phases[x][1],phases[y][1],phases[z][1]}) == 3:
                    yield x ^ y ^ z

        left = set(triples(rows[:3]))
        assert all((fixed ^ right) not in left for right in triples(rows[3:]))


@cache
def bijections(left_mask, right_mask):
    left, right = vertices(left_mask), vertices(right_mask)
    shared = set(left) & set(right)
    left.extend(range(49,49+10-len(left)))
    right.extend(range(49,49+10-len(right)))
    allowed = [{j for j,y in enumerate(right) if
                (x == y if x in shared or y in shared else x >= 49 or y >= 49 or confusable(x,y))}
               for x in left]
    mapping = [0] * 10
    result = []

    def extend(todo, used):
        if not todo:
            result.append(tuple(mapping))
            return
        i = min(todo,key=lambda i: len(allowed[i] - used))
        for j in allowed[i] - used:
            mapping[i] = j
            extend(todo-{i},used|{j})

    extend(set(range(10)),set())
    assert result
    return tuple(result)


def cycles(mapping):
    unseen = set(range(10))
    result = []
    while unseen:
        x = min(unseen)
        size = 0
        while x in unseen:
            unseen.remove(x)
            size += 1
            x = mapping[x]
        result.append(size)
    return result


def find_odd_count(bags, target):
    maps = [bijections(b,bags[(i+1)%7]) for i,b in enumerate(bags)]
    partial = {tuple(range(10))}
    for choices in maps[:-1]:
        partial = {tuple(move[x] for x in p) for p in partial for move in choices}
    return any(sum(k%2 for k in cycles(tuple(move[x] for x in p))) == target
               for p in partial for move in maps[-1])


def main():
    points = list(maximum_square_codes())
    bags = {mask(code) for code in points}
    assert len(points) == len(bags) == 980
    seen = set()
    reps = []
    sizes = []
    for code in points:
        if mask(code) not in seen:
            images = {mask(c) for c in orbit(code)}
            assert images <= bags and not (images & seen)
            seen |= images
            reps.append(mask(code))
            sizes.append(len(images))
    assert sorted(sizes) == [196,392,392]
    zero_xor_replay(bags, reps)

    @cache
    def has_completion(b):
        return any(m & b == b for m in bags)

    path = DUAL.parents[2]/'search/upper/c7_cube_33_orbits.txt'
    assert sha256(path.read_bytes()).hexdigest() == 'af0c5cfa17b55df395b761a67ec72402c818bb4c5333c08ad6919500a29fc912'
    cuts = 0
    for line in path.read_text().splitlines():
        if line.startswith('#'):
            continue
        rows = [int(v,16) for v in line.split()[3:]]
        words = [(i,*divmod(p,7)) for i,b in enumerate(rows) for p in vertices(b)]
        assert len(words) == 33
        for axis in range(3):
            slices = [set() for _ in range(7)]
            for word in words:
                slices[word[axis]].add(word[:axis] + word[axis+1:])
            raw = [mask(s | slices[(i+1)%7]) for i,s in enumerate(slices)]
            assert sum(10-b.bit_count() for b in raw) == 4
            assert not all(has_completion(b) for b in raw)
            assert find_odd_count(raw,4)
            cuts += 1
    assert cuts == 3048

    slices = [8607762437,268468224,290272210718720,549757911176,10996190347296,4429185160,140909291241472]
    assert sum(b.bit_count() for b in slices) == 32
    for i,b in enumerate(slices):
        c = slices[(i+1)%7]
        assert not b&c and has_completion(b|c)

    opposite = [4539784757544,17180917760,35257395184161,2199025352704,274961803268,145136071770112,17180917760]
    assert sum(b.bit_count() for b in opposite) == 32
    for i,b in enumerate(opposite):
        c = opposite[(i+1)%7]
        points_in_bag = vertices(b | c)
        assert not b & c
        assert all(not confusable(x,y) for j,x in enumerate(points_in_bag) for y in points_in_bag[:j])
    def orientation(b):
        sites = {divmod(x,7) for x in vertices(b)}
        return sum(int(((x+j)%7,(y+2*j)%7) in sites) - int(((x+j)%7,(y-2*j)%7) in sites)
                   for x,y in sites for j in (-1,1))
    adjacent = [opposite[0] | opposite[1], opposite[1] | opposite[2]]
    assert all(b in bags for b in adjacent)
    assert [orientation(b) for b in adjacent] == [-10,10]

    rigid = [4540058566952,290554548330760,281827174776980,281835758813332,5102442643620,145294454030600,140913592770824]
    assert set(rigid) <= bags
    loop = tuple(range(10))
    for i,b in enumerate(rigid):
        (move,) = bijections(b,rigid[(i+1)%7])
        loop = tuple(move[x] for x in loop)
    assert cycles(loop) == [10]
    def dominoes(s):
        shifts = ((mask | ((mask << 1 | mask >> 6) & 127),mask.bit_count())
                  for mask in range(128) if not (mask & ((mask << 1 | mask >> 6) & 127)))
        return max(size for sites,size in shifts if sites & s == sites)
    value = sum(dominoes(sum(1<<i for i,b in enumerate(rigid) if b>>x&1)) for x in range(49))
    assert value == 24
    print('square maxima 980; odd XOR zero absent; optimal cuts 3048; all-max cuts 0; four-odd cuts 3048; all-max optimum 32; rigid even loop (10) at lift 24')


if __name__ == '__main__':
    main()
