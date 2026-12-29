"""Check joint Ocean coverage including arbitrary private joins."""

import ast
import runpy
import sys
from functools import cache
from itertools import combinations, product
from pathlib import Path

root = Path(__file__).resolve().parent
public = runpy.run_path(str(root / "ocean_projection.py"))
sys.argv[1] = "pairpass3/strongest.json"
private = runpy.run_path(str(root / "contact.py"))
# Evaluate the audited join rules without running the price iteration.
source = ast.parse((root / "ocean_mass.py").read_text())
env = {"cache": cache, "combinations": combinations}
for stmt in source.body:
    if (isinstance(stmt, ast.FunctionDef) and stmt.name in {"relation", "join"}) or (
        isinstance(stmt, ast.Assign)
        and isinstance(stmt.targets[0], ast.Name)
        and stmt.targets[0].id in {"full", "plain", "pairs"}
    ):
        exec(compile(ast.Module([stmt], []), "ocean_mass.py", "exec"), env)  # noqa: S102 - local audited definitions only

minimal = private["minimal"]
alias = private["alias"]
leaf = {
    frozenset(
        {"*"}
        | {i for i in list(private["rules"]) + list("NAD") if set(alias.get(i, i)) & p}
    )
    for p in private["P"]
}


def close(exposed=None):
    current = leaf
    while True:
        more = set(current)
        for active in [True] if exposed is None else [True, False]:
            rules = env["join"]((True,) * 3 if active else (), exposed is None)
            left = exposed if active and exposed is not None else current
            for a, b in product(left, current):
                for extra in product(*env["pairs"]) if active else [()]:
                    x = a.union(extra)
                    more.add(
                        frozenset(
                            {"*"}
                            | {
                                r
                                for r, row in rules.items()
                                if any(i in x and j in b for i, j in row)
                            }
                        )
                    )
        new = minimal(more)
        if current == new:
            return current
        current = new


spine = close()
main = close(spine)
assert (len(spine), len(main)) == (36, 12)
for triple in product(main, repeat=3):
    assert any(
        all(i in s for i, s in zip(w, triple, strict=True)) for w in private["terms"]
    )
print("Terminal PASS", flush=True)

diagram = public["diagram"]
hit = public["hit"]


@cache
def cover(ids):
    if 1 in ids:
        return True
    if not ids:
        return False
    key = min(diagram[i][0] for i in ids)
    stable = frozenset(i for i in ids if diagram[i][0] != key)
    children = [diagram[i][1] for i in ids - stable]
    for branch in set(zip(*children, strict=True)):
        if 1 in branch:
            continue
        if not cover(stable | (frozenset(branch) - {0})):
            return False
    return True


count = 0
for k, j, rows in reversed(public["plans"]):
    (size,) = {len(w) for w, i in rows}
    assert size in (2, 3)
    masks = {(1 << len(rows)) - 1}
    for pos in range(size):
        column = {
            sum(1 << u for u, (w, i) in enumerate(rows) if w[pos] in s) for s in main
        }
        masks = {x & y for x in masks for y in column}
    tests = set()
    for x in masks:
        r = set()
        while x:
            b = x & -x
            r.add(hit(rows[b.bit_length() - 1][1], k, 0))
            x -= b
        if 1 not in r:
            tests.add(frozenset(r) - {0})
    for test in minimal(tests):
        assert cover(test), (k, j, len(test))
    count += 1
    if j % 20 == 0:
        print(k, j, cover.cache_info(), flush=True)
    if j == 0:
        cover.cache_clear()
print("Joint PASS", count)


# G123. A wildcard projects away one input coordinate.
def neighborhood(words, omit):
    return {
        p
        for x in words
        for p in product(
            *[[(x // 7**j + a) % 7 for a in (-1, 0, 1)] for j in range(5) if j != omit]
        )
    }


seed = private["S"]
for i, expected in enumerate((781, 689, 777, 770, 728)):
    odd = neighborhood(seed["A"] | seed["D"], i)
    exits = neighborhood({700, 11554}, i)
    even = neighborhood(seed["N"], i)
    assert len(exits) == 162 and len(even - odd - exits) == expected
