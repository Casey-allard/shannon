"""Exclude a quiet 27-word cube with a nine-word adjacent band at weight 9/16."""

from itertools import product
from pathlib import Path
import re
import subprocess
import tempfile

import numpy as np

from check_rational import indices, kernel, square_bags, symmetry_images


def nine_anchors():
    sites = list(product(range(7), repeat=2))
    weights = np.array([[kernel(x, y) for y in sites] for x in sites], dtype=np.int32)
    colors = np.array(list(product((0, 1), repeat=9)), dtype=np.int32)
    maps = symmetry_images()
    pending = square_bags(9)
    assert len(pending) == 81095
    anchors = []
    orbit_count = 0
    while pending:
        bag = indices(min(pending))
        orbit = {sum(image[i] for i in bag) for image in maps}
        assert orbit <= pending
        pending.difference_update(orbit)
        orbit_count += 1
        left = colors @ weights[bag]
        right = (1 - colors) @ weights[bag]
        peak = np.maximum(16 * left + 9 * right, 9 * left + 16 * right).max(axis=1)
        for flags in colors[peak <= 4096]:
            first = tuple(i for i, flag in zip(bag, flags) if flag)
            second = tuple(i for i, flag in zip(bag, flags) if not flag)
            anchors.append((first, second))
    assert orbit_count == 219 and len(anchors) == 88
    return anchors


def row_profiles():
    # Rotate a nine-word band to zero. The seven adjacent sums total 2*27.
    profiles = set()
    for tail in product(range(10), repeat=6):
        bands = (9,) + tail
        if sum(bands) != 54 or any(bands[i] == bands[(i+1) % 7] == 9 for i in range(7)):
            continue
        # Twice the first slice is the alternating sum of the seven bands.
        sizes = tuple(sum((-1)**j * bands[(i+j) % 7] for j in range(7)) // 2
                      for i in range(7))
        assert all(sizes[i] + sizes[(i+1) % 7] == bands[i] for i in range(7))
        if min(sizes) >= 0:
            profiles.add(sizes)
    return sorted(profiles)


def run_extension(seeds):
    """Return (seed count, complete row states); raise on any feasible completion."""
    source = Path(__file__).with_name("extend_cube_slices.cpp")
    lines = [" ".join(map(str, (len(masks), *masks, *sizes))) for masks, sizes in seeds]
    with tempfile.TemporaryDirectory() as directory:
        binary = Path(directory) / "extend_cube_slices"
        subprocess.run(["c++", "-std=c++17", "-O2", str(source), "-o", str(binary)], check=True)
        result = subprocess.run([str(binary)], input="\n".join(lines) + "\n",
                                capture_output=True, text=True)
    if result.returncode:
        raise RuntimeError(result.stdout + result.stderr)
    match = re.fullmatch(r"inputs=(\d+) complete_row_states=(\d+) completions=0\n", result.stdout)
    assert match and int(match[1]) == len(lines)
    return (int(match[1]), int(match[2]))


def main():
    profiles = row_profiles()
    seeds = []
    for first, second in nine_anchors():
        masks = tuple(sum(1 << i for i in row) for row in (first, second))
        for sizes in profiles:
            if sizes[:2] == (len(first), len(second)):
                seeds.append((masks, sizes))
    inputs, states = run_extension(seeds)
    assert (inputs, states) == (7272, 708749)
    print(f"27 words with a nine-band: {inputs} inputs, {states} complete row states, 0 completions.")


if __name__ == "__main__":
    main()
