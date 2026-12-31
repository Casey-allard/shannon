"""Exact dual checks for the three weak edges test. SciPy proposes prices only."""
import warnings
import itertools
import math
import os

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("VECLIB_MAXIMUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")

import numpy as np
from scipy.optimize import linprog, OptimizeWarning

N = 7
U_DEN = 16
SCALE = 10**6
DUAL_SCALE = 10**6
MID_SCALE = 10**6
GRID = 64
BOUND_NUM = 3317
BOUND_DEN = 1000
WEAK_NUM = 101
WEAK_DEN = 100


def icbrt_ceil(n: int) -> int:
    if n <= 0:
        return 0
    r = int(round(n ** (1.0 / 3.0)))
    while r * r * r < n:
        r += 1
    while (r - 1) * (r - 1) * (r - 1) >= n:
        r -= 1
    assert r * r * r >= n and (r - 1) * (r - 1) * (r - 1) < n
    return r


def build_base_constraints():
    uv_pairs = [(U_DEN, j) for j in range(U_DEN + 1)] + [
        (j, U_DEN) for j in range(U_DEN)
    ]
    rows = []
    rhs_int = []
    unit_idx = {}
    for i in range(N):
        j_next = (i + 1) % N
        for u, v in uv_pairs:
            row = [0] * N
            row[i] = u
            row[j_next] = v
            r_int = icbrt_ceil((SCALE**3) * (u**3 + v**3))
            if u == U_DEN and v == 0:
                unit_idx[i] = len(rows)
            rows.append(row)
            rhs_int.append(r_int)
    assert len(unit_idx) == N
    return rows, rhs_int, unit_idx


def certify_objective(A_int, B_int, A_np, b_np, unit_idx, c_int):
    c_np = np.array(c_int, dtype=np.float64)
    with warnings.catch_warnings():
        # SciPy forwards this solver-specific thread option to HiGHS.
        warnings.filterwarnings("ignore", message="Unrecognized options detected: .*threads.*passed to HiGHS verbatim", category=OptimizeWarning)
        res = linprog(
            -c_np,
            A_ub=A_np,
            b_ub=b_np,
            bounds=(0.0, None),
            method="highs",
            options={"threads": 1},
        )
    if (
        not res.success
        or res.ineqlin is None
        or res.ineqlin.marginals is None
    ):
        raise RuntimeError(f"LP discovery failed: {res.message}")

    y_float = -np.asarray(res.ineqlin.marginals, dtype=np.float64)
    y = [max(0, int(math.ceil(DUAL_SCALE * float(val)))) for val in y_float]

    for i in range(N):
        lhs = sum(y[r] * A_int[r][i] for r in range(len(A_int)))
        req = DUAL_SCALE * c_int[i]
        if lhs < req:
            deficit = req - lhs
            y[unit_idx[i]] += (deficit + U_DEN - 1) // U_DEN

    for val in y:
        assert val >= 0
    for i in range(N):
        assert sum(y[r] * A_int[r][i] for r in range(len(A_int))) >= DUAL_SCALE * c_int[i]

    return sum(y[r] * B_int[r] for r in range(len(B_int)))


def verify_all_triples():
    base_rows, base_rhs, unit_idx = build_base_constraints()
    assert SCALE % WEAK_DEN == 0
    weak_rhs = WEAK_NUM * (SCALE // WEAK_DEN)

    all_triples = list(itertools.combinations(range(N), 3))
    covered = set()

    q = 2 * GRID
    mid_data = []
    for k in range(GRID):
        p = 2 * k + 1
        n_mid = q**3 + p**3
        r_mid = icbrt_ceil((MID_SCALE**3) * n_mid)
        assert n_mid > p * p
        mid_data.append((p, n_mid, r_mid))

    for triple in all_triples:
        A_int = list(base_rows)
        B_int = list(base_rhs)
        for i in triple:
            row = [0] * N
            row[i] = 1
            row[(i + 1) % N] = 1
            A_int.append(row)
            B_int.append(weak_rhs)

        A_np = np.array(A_int, dtype=np.float64)
        b_np = np.array(B_int, dtype=np.float64) / float(SCALE)

        for swap in (False, True):
            u_nums = []
            for k in range(GRID + 1):
                if not swap:
                    c_int = [GRID if i % 2 == 0 else k for i in range(N)]
                else:
                    c_int = [k if i % 2 == 0 else GRID for i in range(N)]
                u_nums.append(
                    certify_objective(A_int, B_int, A_np, b_np, unit_idx, c_int)
                )

            for k in range(GRID):
                p, n_mid, r_mid = mid_data[k]
                lhs_scale = BOUND_DEN * q * r_mid * r_mid
                rhs_scale = BOUND_NUM * (MID_SCALE**2) * GRID * DUAL_SCALE * SCALE
                assert u_nums[k] * lhs_scale <= (n_mid - p * p) * rhs_scale
                assert u_nums[k + 1] * lhs_scale <= (n_mid + p * p) * rhs_scale

        covered.add(triple)

    assert covered == set(all_triples)
    assert len(covered) == 35


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    verify_all_triples()
    print("35 triples, both directions, 64 intervals each. Bound 3317/1000.")
