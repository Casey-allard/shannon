"""Check whether a variable two-coordinate encoder can avoid any collision returning to zero."""
from collections import defaultdict
from itertools import product
from pathlib import Path
import sys
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]/'dual'))
from verify_record_square_skew import maximum_square_codes, orbit


def alphabet_histograms():
    """Undo all physical symmetries explicitly on difference supports; translations cancel."""
    universe = set(product(range(7), repeat=2))
    remaining = set(maximum_square_codes())
    assert len(remaining) == 980
    histograms = set()
    classes = []
    while remaining:
        base = min(remaining, key=sorted)
        copies = orbit(base)
        assert copies <= remaining
        remaining.difference_update(copies)
        classes.append(len(copies))
        for extra in universe-base:
            letters = base | {extra}
            for swap in (False, True):
                for sign in (1, -1):
                    # The omitted simultaneous sign change negates A-A, which leaves it fixed.
                    oriented = {(sign*y, x) if swap else (x, sign*y) for x,y in letters}
                    counts = [0]*49
                    for u, v in oriented:
                        for x, y in oriented:
                            counts[7*((u-x) % 7)+(v-y) % 7] += 1
                    histograms.add(tuple(counts))
    assert sorted(classes) == [196, 392, 392]
    return histograms


def main():
    representatives = np.array([(0, 0), (0, 1), (1, 0), (1, 1), (1, -1)])
    gains = np.array(list(product(range(7), repeat=4))).reshape(-1, 2, 2)
    applied = representatives @ gains.transpose(0, 2, 1)
    plus = (representatives[None, None, :, :] - applied[:, :, None, :]) % 7
    minus = (-representatives[None, None, :, :] - applied[:, :, None, :]) % 7
    place = np.array([7, 1])
    plus, minus = plus @ place, minus @ place
    transitions = defaultdict(set)
    histograms = alphabet_histograms()
    bits = np.array([1, 2, 4, 8, 16])
    populations = np.array([m.bit_count() for m in range(32)])
    for histogram in histograms:
        counts = np.array(histogram)
        transfer = counts[plus]
        transfer[:, :, 1:] += counts[minus[:, :, 1:]]
        rows = (transfer > 0) @ bits
        for live in range(1, 32, 2):
            retained = [i for i in range(5) if (1 << i) & live]
            live_counts = np.sum(transfer[:, :, retained], axis=2)
            upstream = (live_counts > 0) @ bits
            assert np.all(populations[upstream] >= populations[live])
            equal_size = live_counts[populations[upstream] == populations[live]]
            assert np.all((equal_size == 0) | (equal_size >= 13))
        for prior in range(16):
            active = [i+1 for i in range(4) if (1 << i) & prior]
            safe = np.ones(len(gains), dtype=bool)
            if active:
                safe = np.all((rows[:, active] & 1) == 0, axis=1)
            next_masks = np.bitwise_or.reduce(rows[:, [0]+active], axis=1) >> 1
            transitions[prior].update(int(x) for x in np.unique(next_masks[safe]))
    first = {1, 2, 4, 5, 6, 8, 9, 10, 12, 13, 14}
    assert transitions[0] == first
    assert all(transitions[m] == {15} for m in range(1, 15))
    assert transitions[15] == set()
    print(f'{len(histograms)} distinct difference histograms, all {len(gains)} gains.')
    print('Every backward live-state set grows or every live row has at least 13 continuations.')
    print('Return-free layers from zero: {0}, eleven nonempty masks, {15}, empty.')
    print('Every three-symbol window has a distinct confusable pair with the same final state.')


if __name__ == '__main__':
    main()
