"""Bound retained messages by overloaded cells that a particular message can free."""

from itertools import product
import numpy as np
from check_cross_coupling import SHIFTS, half_books, packet_words, sector_masks


def combined(x, y):
    x1, x2 = x
    y1, y2 = y
    four = x2 & y2
    return x1 | y1, x2 | y2 | (x1 & y1), (x2 & y1) | (x1 & y2), four, four.bit_count()


def prefix_ids(words, sector, mask):
    def index(label, cross):
        shift = SHIFTS[2*sector + cross]
        i,j,k = ((v+t) % 7 for v,t in zip(words[label],shift,strict=True))
        return 49*i+7*j+k
    indices = []
    for x,y in product(range(32),repeat=2):
        a,b = x % 2,y % 2
        first = index(x ^ ((mask >> b) & 1), b)
        second = index(y ^ ((mask >> (2+a)) & 1), a)
        indices.append(343*first + second)
    return np.array(indices)


def relief_map(overload):
    size = 343**2
    raw = np.frombuffer(overload.to_bytes((size+7)//8, "little"), dtype=np.uint8)
    load = np.unpackbits(raw, count=size, bitorder="little").reshape((7,)*6)
    for axis in range(6):
        load = load + np.roll(load, -1, axis=axis)
    return load


def weighted_bound(relief, selected, excess):
    # Reconstruct all physical loads from the actual 4,096 prefix words.
    loads = np.bincount(selected, minlength=343**2).reshape((7,)*6).astype(np.uint8)
    for axis in range(6):
        loads += np.roll(loads, 1, axis=axis)
    demands = np.maximum(loads, 3) - 3
    assert int(demands.sum()) == excess and int(loads.max()) <= 8
    largest = np.zeros_like(relief)
    largest.ravel()[selected] = relief.ravel()[selected]
    for axis in range(6):
        largest = np.maximum(largest, np.roll(largest, 1, axis=axis))
    scale = 1024
    weights = scale // np.maximum(largest.astype(np.int32), 1)
    numerator = int((weights * demands).sum())
    return (numerator+scale-1)//scale


def required_deletions(histogram, excess):
    count = 0
    for h in range(64, 0, -1):
        available = int(histogram[h])
        if excess <= available*h:
            return count + (excess+h-1)//h
        count += available
        excess -= available*h
    raise ArithmeticError("More excess than all local relief combined")


def scan():
    words = packet_words()
    books = half_books(words)
    sectors = [sector_masks(books, s) for s in range(4)]
    ids = [[prefix_ids(words,s,p) for p in range(16)] for s in range(4)]
    left = [combined(a,b) for a,b in product(sectors[0],sectors[1])]
    right = [combined(a,b) for a,b in product(sectors[2],sectors[3])]
    smallest = best_unweighted = 4097
    best_polarity = unweighted_polarity = None
    for i,(a1,a2,a3,a4,count_a4) in enumerate(left):
        for j,(b1,b2,b3,b4,count_b4) in enumerate(right):
            first, second, third = a1 & b3, a2 & b2, a3 & b1
            excess = count_a4 + count_b4 + first.bit_count() + second.bit_count() + third.bit_count()
            if excess > 64*(smallest-1):
                continue
            masks = (i//16, i%16, j//16, j%16)
            selected = np.concatenate([values[p] for values,p in zip(ids,masks,strict=True)])
            relief = relief_map(a4 | b4 | first | second | third)
            # Each message has its own label, including coincident projected centers.
            counts = np.bincount(relief.ravel()[selected], minlength=65)
            deletions = required_deletions(counts, excess)
            if deletions < best_unweighted:
                best_unweighted = deletions
                unweighted_polarity = masks
            if deletions < smallest:
                deletions = max(deletions, weighted_bound(relief, selected, excess))
            if deletions < smallest:
                smallest = deletions
                best_polarity = masks
    return smallest, best_polarity, best_unweighted, unweighted_polarity


if __name__ == "__main__":
    count, masks, plain, plain_masks = scan()
    assert (count, masks, plain, plain_masks) == (495, (15,5,10,10), 374, (15,5,10,10))
    print(f"The unweighted per-message certificate gives {plain} deletions at {plain_masks}.")
    print(f"At least {count} deletions are required. The weakest certificate is at polarities {masks}.")
    print(f"Every assignment carries at most {4096-count} words.")
