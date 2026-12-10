"""Exclude a quiet 27-word cube with seven adjacent slice sums at most eight."""

from itertools import combinations_with_replacement, product

from check_rational import indices, kernel, symmetry_images


# Each profile begins with a largest slice. Among equivalent orientations
# these have the larger next slices first, reducing the extension tree.
PROFILES = {
    (5, 3, 4, 4, 4, 4, 3): (155, 1089),
    (5, 3, 5, 3, 5, 3, 3): (155, 700),
    (5, 3, 5, 3, 4, 4, 3): (155, 700),
    (4, 4, 4, 4, 4, 4, 3): (94, 1003),
}


def necklace(profile):
    return min(s[i:] + s[:i] for s in (profile, profile[::-1]) for i in range(7))


def classify_profiles():
    # The seven band sums total 54. Their deficits from eight total two.
    profiles = set()
    for i, j in combinations_with_replacement(range(7), 2):
        bands = [8] * 7
        bands[i] -= 1
        bands[j] -= 1
        twice_first = sum((-1)**k * b for k, b in enumerate(bands))
        assert twice_first % 2 == 0
        sizes = [twice_first // 2]
        for band in bands[:-1]:
            sizes.append(band - sizes[-1])
        assert min(sizes) >= 0 and sum(sizes) == 27 and sizes[-1] + sizes[0] == bands[-1]
        profiles.add(necklace(tuple(sizes)))
    assert len(profiles) == len(PROFILES) and profiles == {necklace(s) for s in PROFILES}


def quiet_slice_representatives(size):
    points = list(product(range(7), repeat=2))
    loads = [[kernel(x, observer) for observer in points] for x in points]
    # A quiet square slice has load at most 16^2 on each observer in its own
    # cube layer. Each pair must meet the same necessary condition by positivity.
    incompatible = [sum(1 << j for j in range(49)
                        if any(u + v > 256 for u, v in zip(loads[i], loads[j], strict=True)))
                    for i in range(49)]

    def candidates(mask, available, needed):
        if needed == 0:
            yield mask
            return
        while available.bit_count() >= needed:
            bit = available & -available
            available ^= bit
            j = bit.bit_length() - 1
            yield from candidates(mask | bit, available & ~incompatible[j], needed - 1)

    pending = set(candidates(0, (1 << 49) - 1, size))
    maps = symmetry_images()
    representatives = []
    quiet_count = 0
    while pending:
        mask = next(iter(pending))
        sites = indices(mask)
        orbit = {sum(perm[i] for i in sites) for perm in maps}
        assert orbit <= pending
        pending.difference_update(orbit)
        if all(sum(loads[i][k] for i in sites) <= 256 for k in range(49)):
            representatives.append(min(orbit))
            quiet_count += len(orbit)
    assert (quiet_count, len(representatives)) == {4: (29596, 94), 5: (55125, 155)}[size]
    return sorted(representatives)


def main():
    from check_nine_anchor import run_extension

    classify_profiles()
    reps = {size: quiet_slice_representatives(size) for size in (4, 5)}
    for sizes, expected in PROFILES.items():
        seeds = [((mask,), sizes) for mask in reps[sizes[0]]]
        actual = run_extension(seeds)
        assert actual == expected, (sizes, actual, expected)
        print(sizes, 'representatives', actual[0], 'complete slice states', actual[1])
    print('All 559 seeded extensions rejected after 3,492 complete slice states.')


if __name__ == '__main__':
    main()
