"""Construct padded physical matchings on the three slices of the optimal 33-word code."""
from itertools import combinations, product
from pathlib import Path
import json
import random


def close(x, y):
    return all((a-b) % 7 in (0,1,6) for a,b in zip(x,y))


def dominoes(mask):
    return max((p.bit_count() for p in range(128)
                if not (p & (((p << 1) | (p >> 6)) & 127))
                and not ((p | (((p << 1) | (p >> 6)) & 127)) & ~mask)), default=0)


PACK = tuple(dominoes(mask) for mask in range(128))


def bijection(left, right, rng):
    common = set(left).intersection(right)
    images = {left.index(x):right.index(x) for x in common}
    targets = [j for j,y in enumerate(right) if y not in common]
    unmatched = [i for i,x in enumerate(left) if x not in common]
    rng.shuffle(targets)
    rng.shuffle(unmatched)
    owner = {}

    def augment(i, seen):
        for j in targets:
            if j in seen or not close(left[i],right[j]):
                continue
            seen.add(j)
            if j not in owner or augment(owner[j], seen):
                owner[j] = i
                return True
        return False

    for i in unmatched:
        augment(i, set())
    images.update({i:j for j,i in owner.items()})
    missing_left = [i for i in range(len(left)) if i not in images]
    missing_right = [j for j in range(len(right)) if j not in images.values()]
    left_dummy, right_dummy = list(range(len(left),10)), list(range(len(right),10))
    rng.shuffle(left_dummy)
    rng.shuffle(right_dummy)
    assert len(missing_left) <= len(right_dummy) and len(missing_right) <= len(left_dummy)
    images.update(zip(missing_left, right_dummy))
    images.update(zip(left_dummy, missing_right))
    images.update(zip(left_dummy[len(missing_right):],right_dummy[len(missing_left):],strict=True))
    assert set(images) == set(images.values()) == set(range(10))
    for i, j in images.items():
        if i < len(left) and j < len(right):
            assert close(left[i],right[j])
        if i < len(left) and left[i] in common:
            assert right[j] == left[i]
    return [images[i] for i in range(10)]


def cycle_lengths(permutation):
    unseen = set(range(len(permutation)))
    lengths = []
    while unseen:
        k = min(unseen)
        size = 0
        while k in unseen:
            unseen.remove(k)
            k = permutation[k]
            size += 1
        lengths.append(size)
    return sorted(lengths)


def check(words, axis):
    universe = list(product(range(7),repeat=2))
    bags = [set() for _ in range(7)]
    for word in words:
        center = word[axis]
        suffix = tuple(x for i,x in enumerate(word) if i != axis)
        bags[center].add(suffix)
        bags[(center-1) % 7].add(suffix)
    for bag in bags:
        for y in universe:
            if all(not close(y, z) for z in bag):
                bag.add(y)
        assert all(not close(y, z) for y,z in combinations(bag,2))
    value = sum(PACK[sum(1 << i for i,bag in enumerate(bags) if x in bag)] for x in universe)
    assert value == 33
    tables = [sorted(bag) for bag in bags]
    rng = random.Random(250+axis)
    best, lengths, witness = -1, [], []
    for _ in range(320):
        loop = list(range(10))
        maps = []
        for i in range(7):
            perm = bijection(tables[i], tables[(i+1)%7], rng)
            loop = [perm[x] for x in loop]
            maps.append(perm)
        cycles = cycle_lengths(loop)
        odd = sum(k%2 for k in cycles)
        assert odd <= 70-2*value
        if odd > best:
            best, lengths, witness = odd, cycles, maps
        if best == 4:
            break
    return dict(axis=axis, bags=list(map(len,tables)), lifted=value, loss=70-2*value,
                witnessed_odd_cycles=best, cycle_lengths=lengths, bijections=witness)


if __name__ == '__main__':
    path = Path(__file__).resolve().parents[4]/'external/c7_proof_bundle/certificates/witness_k3_33.json'
    words = json.loads(path.read_text())['words']
    assert len(words) == 33 and all(not close(x,y) for x,y in combinations(words,2))
    audits = [check(words,axis) for axis in range(3)]
    assert audits[0]["witnessed_odd_cycles"] == audits[0]["loss"] == 4
    print(json.dumps(audits, indent=2))
