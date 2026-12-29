"""Replay the adaptive witness with Ocean's unmodified compiler and arithmetic.

Run in the pinned Ocean directory. Imports the checked external Python sources.
"""

import importlib
import json
import lzma
import sys
from functools import cache
from hashlib import sha256
from pathlib import Path

if not __debug__:
    raise ValueError("Assertions required")
root = Path(__file__).resolve().parents[1]
manifest = Path("SHA256SUMS").read_bytes()
assert (
    sha256(manifest).hexdigest()
    == "ec6c8afaf5869671c22ce1d021335f5a463e5123787589e86464550f9be31169"
)
for entry in manifest.decode().splitlines():
    expected, name = entry.split("  ", 1)
    assert sha256(Path(name).read_bytes()).hexdigest() == expected, name

sys.path.insert(0, str(Path("witness").resolve()))
v = importlib.import_module("verify_compass")
w = v.w
raw = v.load(Path("witness").resolve())
data = v.v.integer.setup(v.v.schedule)


def freeze(x):
    return tuple(map(freeze, x)) if isinstance(x, list) else x


packed = (root / "artifacts/ocean_slots.json.xz").read_bytes()
assert (
    sha256(packed).hexdigest()
    == "c0269ce1a4adae48defe8ea8d44ed089bc065b587fac7aac1dc5e20489c9bb2b"
)
keys, streams = json.loads(lzma.decompress(packed))
series = {freeze(k): bytes(v) for k, v in zip(keys, streams, strict=True)}
n = len(streams[0])
assert (
    n == 1182
    and len(keys) == len(series) == 10073
    and all(len(u) == n for u in series.values())
)
del keys, streams


@cache
def rewrite(t, mode="main", encoded=True):
    if isinstance(t, str):
        return t
    a, b, *slots = t
    if not slots:
        return rewrite(a), rewrite(b)
    left = rewrite(a, "plain" if mode == "plain" else "spine", False)
    right = rewrite(b, "main" if mode == "main" else "plain", encoded)
    return (left, right) + tuple(
        -1 if j == -1 else series[t, mode, encoded, p][turn]
        for p, j in zip("pru", slots, strict=True)
    )


def modify(row):
    tag, ts = row
    if tag.split(".")[0] in ("base", "small"):
        return tag, tuple(map(rewrite, ts))
    t = ts[0]
    if tag == "p":
        t = (t[0], rewrite(t[1]), *t[2:])
    return tag, (t, rewrite(ts[1]), rewrite(ts[2]))


turn = n - 1
forest = tuple(
    map(rewrite, freeze(json.loads((root / "data/ocean_terminal.json").read_bytes())))
)


class Schedule:
    # weight compiles all public plans before asking for the first route.
    # Replace only private columns when yielding later rounds. Always
    # start from the original template, even for repeated plan numbers.
    def __len__(self):
        return n + 100

    def __iter__(self):
        global turn
        yield from raw["routes"][:100]
        for turn in range(n):
            rewrite.cache_clear()
            for k, ids in enumerate(raw["routes"][-1]):
                for j in set(ids):
                    tables[k][j] = modify(original[k][j])
            if turn % 100 == 0:
                print(turn, flush=True)
            yield raw["routes"][-1]


if sys.argv[1:] not in ([], ["--fine"]):
    raise SystemExit("usage: ocean_adaptive.py [--fine]")
fine = sys.argv[1:] == ["--fine"]
doc, original, _, _, width, compiler = data
tables = list(map(list, original))
excess = (
    w.weight(
        (doc, tables, forest, 100 + n, width, compiler),
        Schedule(),
        325885888402050 if fine else 325885888402000,
        overrides=raw["continuations"],
    )
    - 10**50
)
print(excess)
if fine:
    assert excess == 41066295174052770316991617214162216074359094168
else:
    assert excess == 111827705488552851477451105725260295237951877141
