"""Replay the adaptive witness with Ocean's compiler and optional private interpolation.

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


def interpolated(row):
    if not row:
        return []
    # Add the all-positive policy explicitly, and march along the
    # upper boundary by picking the largest slope from each vertex.
    points = {}
    queries = []
    for counts in row:
        neg = [sum(n for x, n in counts.items() if x[i] == -1) for i in range(4)]
        queries.append(neg[0])
        x = max(neg)
        points[x] = max(points.get(x, 0), sum(counts.values()))
    a, b = 0, max(points.values())
    start = b
    segments = []
    while a < max(points):
        c = None
        for x, y in points.items():
            if x <= a:
                continue
            if c is None or (y - b) * (c - a) > (d - b) * (x - a):
                c, d = x, y
        segments.append((a, b, c, d))
        a, b = c, d
    out = []
    for q in queries:
        total = start
        if q:
            a, b, c, d = next(s for s in segments if s[0] < q <= s[2])
            total = b + (d - b) * (q - a) // (c - a)
        out.append((total - q, q))
    return out


def alternate():
    import inspect

    # The external source was authenticated against the pinned manifest.
    # Preserve the original first 100 rounds and all public operations.
    code = inspect.getsource(w.weight)
    source = "previous = [list(map(split, row)) for row in hist]"
    assert code.count(source) == 2
    code = code.replace("for stage in routes:", "for step, stage in enumerate(routes):")
    code = code.replace(source, "previous = [interpolated(row) for row in hist]")
    code = code.replace("previous = [interpolated(row) for row in hist]",
                        "previous = [interpolated(row) for row in hist] if step >= 100 else [list(map(split, row)) for row in hist]", 1)
    namespace = dict(vars(w), interpolated=interpolated)
    exec(code, namespace)
    return namespace["weight"]


hull_mode = sys.argv[1:] == ["--hull"]
if hull_mode:
    n = 1150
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


if sys.argv[1:] not in ([], ["--fine"], ["--hull"]):
    raise SystemExit("usage: ocean_adaptive.py [--fine | --hull]")
fine = sys.argv[1:] == ["--fine"]
doc, original, _, _, width, compiler = data
tables = list(map(list, original))
excess = (
    (alternate() if hull_mode else w.weight)(
        (doc, tables, forest, 100 + n, width, compiler),
        Schedule(),
        325885888402100 if hull_mode else 325885888402050 if fine else 325885888402000,
        overrides=raw["continuations"],
    )
    - 10**50
)
print(excess)
if hull_mode:
    assert excess == 2071994088406360734932796155197100959456709833
elif fine:
    assert excess == 41066295174052770316991617214162216074359094168
else:
    assert excess == 111827705488552851477451105725260295237951877141
