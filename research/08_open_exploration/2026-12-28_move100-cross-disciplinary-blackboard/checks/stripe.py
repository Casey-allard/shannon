"""Coupled input square. Run --solvers only on Wick with one CPU worker."""

import sys
from itertools import combinations


def close(i, j):
    return all(
        (x - y) % 7 in (0, 1, 6) for x, y in zip(divmod(i, 7), divmod(j, 7))
    )


def tens():
    # Expand separated sets, representing each row by a seven-bit mask.
    rows = [m for m in range(128) if not m & ((m << 1) | (m >> 6))]
    peers = {
        m: [r for r in rows if not r & (m | m << 1 | m >> 1 | m << 6 | m >> 6)]
        for m in rows
    }

    def visit(a, n):
        if len(a) == 7:
            if n == 10 and a[0] in peers[a[-1]]:
                yield frozenset(i for i in range(49) if a[i // 7] >> (i % 7) & 1)
            return
        # Two adjacent rows have at most three points.
        if n + 3 * ((8 - len(a)) // 2) >= 10:
            for m in peers[a[-1]]:
                yield from visit(a + [m], n + m.bit_count())

    return {s for r in rows for s in visit([r], r.bit_count())}


def verify_weights(tests):
    import numpy as np
    from ortools.sat.python import cp_model
    from scipy.optimize import Bounds, LinearConstraint, milp
    from scipy.sparse import csr_matrix

    bands = [
        [i for i in range(49) if (divmod(i, 7)[axis] - j) % 7 < 2]
        for axis in (0, 1)
        for j in range(7)
    ]
    for name in ("high", "low", "spread", 2, 3, 4):
        constraints = [(list(range(49)), 160, 160)] + [(t, 0, 33) for t in tests]
        if name == "high":
            constraints.append(([0], 5, 33))
        elif name == "low":
            constraints.append(([0], 0, 1))
        elif name == "spread":
            constraints.extend((b, 0, 54) for b in bands)
            constraints.append(([0], 4, 33))
        else:
            constraints.extend([(bands[0], 55, 160), ([7 * name], 4, 33)])
        m = cp_model.CpModel()
        w = [m.new_int_var(0, 33, "") for _ in range(49)]
        for ids, lo, hi in constraints:
            m.add_linear_constraint(sum(w[i] for i in ids), lo, hi)
        solver = cp_model.CpSolver()
        solver.parameters.num_search_workers = 1
        assert solver.solve(m) == cp_model.INFEASIBLE
        # Independent MILP check on the same integer inequalities.
        rs, cs = zip(*((j, i) for j, (ids, _, _) in enumerate(constraints) for i in ids))
        a = csr_matrix((np.ones(len(rs)), (rs, cs)), shape=(len(constraints), 49))
        _, lo, hi = zip(*constraints)
        r = milp(
            np.zeros(49), integrality=1, bounds=Bounds(0, 33),
            constraints=LinearConstraint(a, lo, hi),
        )
        assert r.status == 2, r.message
        print("Both infeasible", name)


def exchanges(tests):
    strip = set(range(14))
    for hole in (-1, 0, 14, 21, 28):
        w = [3 + int(i in strip) - int(i == hole) for i in range(49)]
        tight = [t for t in tests if sum(w[i] for i in t) == 33]
        assert max(sum(w[i] for i in t) for t in tests) == 33
        must = [{i} for i in range(49)]
        for t in tight:
            for q in t:
                for p in range(49):
                    if p not in t and (t - {q}) | {p} in tests:
                        must[p].add(q)
        possible = {
            (p, q) for p, q in combinations(range(49), 2)
            if all(close(q, r) for r in must[p]) and all(close(p, r) for r in must[q])
        }
        assert possible == {(j, j + 7) for j in range(7)}
        for j in range(7):
            assert any(
                b in must[a] and w[b] - w[a] <= 1
                for a, b in ((j + 42, j), (j + 14, j + 7))
            )
        print(hole, len(tight), sum(map(len, must)) - 49, len(possible))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    tests = tens()
    assert len(tests) == 980
    assert all(not close(i, j) for t in tests for i, j in combinations(t, 2))
    exchanges(tests)
    if "--solvers" in sys.argv:
        verify_weights(tests)
