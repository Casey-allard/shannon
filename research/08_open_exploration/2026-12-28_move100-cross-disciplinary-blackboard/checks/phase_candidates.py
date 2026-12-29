"""Optional Wick candidate search. Run with phase_lift.py's input, then mode.
A positive result is a necessary count profile only. No labels are certified.
"""

import sys
from collections import defaultdict

from ortools.sat.python import cp_model as cp
from phase_lift import S3, W, box, rotate, rows

mode = sys.argv[2]
assert mode in {"counts", "row", "row-symmetric", "marked"}


def key(x):
    if mode == "row":
        return x
    orbit = [x]
    for _ in range(4):
        orbit.append(rotate(orbit[-1]))
    assert rotate(orbit[-1]) == x
    return min(orbit)


pair = mode.startswith("row")
bound = 2 if pair else 7
model = cp.CpModel()
points = sorted(S3 - W) + sorted(W)
keys = sorted(set(map(key, points)))
counts = {j: model.NewIntVar(0, bound, f"v{j}") for j in keys}
v = {x: counts[key(x)] for x in points}
cells = defaultdict(list)
for x in v:
    for j in box(x):
        cells[j].append(x)
cliques = sorted({tuple(y) for y in cells.values() if len(y) > 1})
for y in cliques:
    model.Add(sum(v[x] for x in y) <= bound)
model.Add(sum(v.values()) >= (736 if pair else 2573))
if not pair:
    # When all selected cells fill and no other odd prefix is active,
    # the seven physical indicators at the anchor equal the row parity.
    for tag in ("", "exact_"):
        old = dict(rows(tag + "counts"))
        for centers in rows(tag + "parity"):
            odd = set()
            for j in centers:
                odd.symmetric_difference_update(cells[j])
            (anchor,) = odd.intersection(old)
            slack = sum(7 - sum(v[x] for x in cells[j]) for j in centers)
            other = sum(v[x] for x in odd if x != anchor)
            mismatch = 7 - v[anchor] if len(centers) % 2 else v[anchor]
            model.Add(mismatch <= 7 * (slack + other))
if mode == "marked":
    marked = {j: model.NewIntVar(0, 2, f"u{j}") for j in keys}
    u = {x: marked[key(x)] for x in points}
    model.Add(sum(u.values()) >= 368)
    for j in keys:
        model.Add(marked[j] <= counts[j])
        model.Add(counts[j] + marked[j] <= 8)
        model.Add(counts[j] - marked[j] <= 6)
    for y in cliques:
        n = sum(v[x] for x in y)
        m = sum(u[x] for x in y)
        model.Add(m <= 2)
        model.Add(n + m <= 8)
        model.Add(n - m <= 6)
solver = cp.CpSolver()
solver.parameters.num_search_workers = 1
solver.parameters.linearization_level = 2
status = solver.Solve(model)
print(mode, solver.StatusName(status))
if status in (cp.FEASIBLE, cp.OPTIMAL):
    for x, a in v.items():
        if solver.Value(a):
            print(x, solver.Value(a))


def forced_failures(profile):
    basis = {}
    for y in cells.values():
        if sum(profile.get(x, 0) for x in y) != 7:
            continue
        xs = set(y).intersection(profile)
        while xs:
            pivot = max(xs)
            if pivot not in basis:
                basis[pivot] = xs
                break
            xs ^= basis[pivot]
    failed = []
    for x, n in profile.items():
        if n == 7:
            continue
        xs = {x}
        while xs and max(xs) in basis:
            xs ^= basis[max(xs)]
        if not xs:
            failed.append(x)
    return failed


if not pair and status in (cp.FEASIBLE, cp.OPTIMAL):
    profile = {x: solver.Value(a) for x, a in v.items() if solver.Value(a)}
    failures = forced_failures(profile)
    if failures:
        sys.exit(f"Rejected on {len(failures)} forced partial prefixes")
    print("No singleton obstruction. Physical notes and labels still unverified.")
