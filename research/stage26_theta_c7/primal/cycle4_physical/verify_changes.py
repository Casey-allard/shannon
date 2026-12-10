"""Replay each changed final physical row from the cycle-three certificate."""

import argparse
import hashlib
import json
from pathlib import Path
from search_replacement import Baseline, BEFORE, PROFILE
from terminal import Terminal


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    options = argparse.ArgumentParser(description=__doc__)
    options.add_argument("ahmed", type=Path)
    options.add_argument("sparks", type=Path)
    options.add_argument("additions", type=Path)
    options.add_argument("changes", type=Path)
    args = options.parse_args()
    base = Baseline(args.ahmed.resolve(), args.sparks.resolve())
    changes = json.loads(args.changes.read_text())
    assert changes["baselineSHA256"] == digest(BEFORE / "cycle3_appended_rows.json")
    assert changes["appendSHA256"] == digest(args.additions)
    extras = json.loads(args.additions.read_text())
    terminal = Terminal(base)
    current = base.side.copy()
    assert terminal.mass(current) == int(base.append["M"])
    assert set(changes["books"]) == set(base.selections)

    tested = 0
    changed_rows = 0
    for name, entry in changes["books"].items():
        keys, original = base.rows(name)
        to_index = {key: i for i, key in enumerate(keys)}
        final = list(original)
        changed = set()
        for source, address, col, drop, insert in entry["originalRowEdits"]:
            i = to_index[source, address]
            row = list(final[i])
            assert 0 <= col < len(row)
            assert all(type(x) is int and 0 <= x < 7**5 for x in (drop, insert))
            old_factor = set(base.phys[row[col]])
            assert drop in old_factor and insert not in old_factor
            new_factor = (old_factor - {drop}) | {insert}
            assert base.api.F.independent(new_factor)
            row[col] = base.factor(new_factor)
            final[i] = tuple(row)
            changed.add(i)
        gains = [0, 0]
        for i in changed:
            old = PROFILE(base.api, [base.phys[f] for f in original[i]], base.balls)
            new = PROFILE(base.api, [base.phys[f] for f in final[i]], base.balls)
            for j in range(2):
                gains[j] += new[j] - old[j]
        assert gains == [0, entry["deltaQ"]]
        extra_gains = [0, 0]
        for raw in extras["rows"].get(name, ()):
            assert all(type(i) is int and 0 <= i < len(extras["factors"]) for i in raw)
            assert all(type(x) is int and 0 <= x < 7**5
                       for i in raw for x in extras["factors"][i])
            row = tuple(base.factor(extras["factors"][i]) for i in raw)
            assert len(row) == len(original[0]) and all(base.api.F.independent(base.phys[f]) for f in row)
            profile = PROFILE(base.api, [base.phys[f] for f in row], base.balls)
            for j in range(2):
                extra_gains[j] += profile[j]
            changed.add(len(final))
            final.append(row)
        assert extra_gains == entry["addJQ"]

        # Construct all physical factor separations independently of the search.
        factors = set(i for row in final for i in row)
        disjoint = {i: {j for j in factors if not (base.halos[i] & base.masks[j])} for i in factors}
        for i in changed:
            row = final[i]
            for j, other in enumerate(final):
                if i == j or (j in changed and j < i):
                    continue
                assert any(y in disjoint[x] for x, y in zip(row, other, strict=True)), (name, i, j)
                tested += 1
        changed_rows += len(changed)
        current[name] = tuple(sum(x) for x in zip(current[name], gains, extra_gains, strict=True))
        assert list(current[name]) == entry["side"]
    mass = terminal.mass(current)
    root = base.api.X.checked_floor(mass, 700, 30)
    scaled = int(root.replace(".", ""))
    assert int(changes["M"]) == mass > int(base.append["M"])
    assert root == changes["root"] and scaled**700 < mass * 10**21000 < (scaled+1)**700
    print(json.dumps({"M":str(mass),"root":root,"affectedRows":changed_rows,
                      "checkedFinalRowPairs":tested}))


if __name__ == "__main__":
    main()
