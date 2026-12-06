import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import itertools
import math
import time
import numpy as np
import highspy


def generate_d6_k1_reps():
    reps = set()
    for comb in itertools.combinations_with_replacement([1, 2, 3], 6):
        best = None
        for c in (1, 2, 3, 4, 5, 6):
            scaled = tuple(sorted(min((c * x) % 7, 7 - ((c * x) % 7)) for x in comb))
            if best is None or scaled < best:
                best = scaled
        indep = True
        for t in (1, 2, 3):
            if all(((t * x) % 7) in (0, 1, 6) for x in best):
                indep = False
                break
        if indep:
            reps.add(best)
    return sorted(reps)


def solve_cayley_lovasz(N, pairs_arr, xis_arr):
    """
    Exact Lovasz theta for Cayley graph on Z_p^m of order N, edge pairs pairs_arr, nonzero half-dual xis_arr.
    M = J + sum_p z_p (E_p + E_{-p}), min lambda s.t.
      xi=0: N + 2*sum z_p - lambda <= 0
      xi!=0: sum (2 cos(2pi <xi, p>/7)) z_p - lambda <= 0
    Wait: works for general modulus p=7 (or p=5 in self-test).
    """
    p_mod = int(round(N ** (1.0 / pairs_arr.shape[1]))) if pairs_arr.shape[1] > 0 else 7
    dots = (xis_arr @ pairs_arr.T) % p_mod
    cos_lut = 2.0 * np.cos(2.0 * np.pi * np.arange(p_mod) / float(p_mod))
    C_mat = cos_lut[dots]  # (nxis, npairs)

    deg = 2 * pairs_arr.shape[0]
    lam_min = float(np.min(C_mat.sum(axis=1)))
    hoffman = float(N) / (1.0 - float(deg) / lam_min)

    nrows = 1 + C_mat.shape[0]
    npairs = pairs_arr.shape[0]
    ncols = npairs + 1

    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", 1)
    h.setOptionValue("solver", "ipm")
    h.changeObjectiveSense(highspy.ObjSense.kMinimize)
    inf = highspy.kHighsInf

    obj = np.zeros(ncols, dtype=np.float64)
    obj[-1] = 1.0
    h.addCols(ncols, obj, np.full(ncols, -inf), np.full(ncols, inf),
              0, np.array([], dtype=np.int32), np.array([], dtype=np.int32), np.array([], dtype=np.float64))

    A = np.empty((nrows, ncols), dtype=np.float64)
    A[0, :npairs] = 2.0
    A[1:, :npairs] = C_mat
    A[:, npairs] = -1.0

    row_hi = np.zeros(nrows, dtype=np.float64)
    row_hi[0] = -float(N)

    starts = np.arange(0, nrows * ncols, ncols, dtype=np.int32)
    idxs = np.tile(np.arange(ncols, dtype=np.int32), nrows)
    h.addRows(nrows, np.full(nrows, -inf), row_hi, nrows * ncols, starts, idxs, A.ravel())
    h.run()
    theta = float(h.getObjectiveValue())
    return deg, hoffman, theta


def self_test():
    # Test C5 and C7
    th5 = solve_cayley_lovasz(5, np.array([[1]], dtype=np.int32), np.array([[1], [2]], dtype=np.int32))[2]
    th7 = solve_cayley_lovasz(7, np.array([[1]], dtype=np.int32), np.array([[1], [2], [3]], dtype=np.int32))[2]
    assert abs(th5 - math.sqrt(5)) < 1e-8, f"C5 failed: {th5}"
    expected_th7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    assert abs(th7 - expected_th7) < 1e-8, f"C7 failed: {th7}"
    print(f"[Self-test PASS] theta(C5)={th5:.10f}, theta(C7)={th7:.10f}", flush=True)


def eval_quotient_lovasz_d6_k1(v, xis_arr):
    inv0 = pow(v[0], -1, 7)
    vs = tuple((x * inv0) % 7 for x in v)
    S_set = set()
    for e in itertools.product((-1, 0, 1), repeat=6):
        c = tuple((e[i] - e[0] * vs[i]) % 7 for i in range(1, 6))
        if c != (0, 0, 0, 0, 0):
            S_set.add(c)
    pairs = []
    seen = set()
    for x in sorted(S_set):
        if x in seen:
            continue
        nx = tuple((-a) % 7 for a in x)
        seen.add(x)
        seen.add(nx)
        pairs.append(x)
    pairs_arr = np.array(pairs, dtype=np.int32)
    deg, hoff_Q, th_Q = solve_cayley_lovasz(16807, pairs_arr, xis_arr)
    return deg, 7.0 * hoff_Q, 7.0 * th_Q


def main():
    self_test()
    reps = generate_d6_k1_reps()
    if (1, 2, 2, 2, 3, 3) in reps:
        reps.remove((1, 2, 2, 2, 3, 3))
        reps.insert(0, (1, 2, 2, 2, 3, 3))

    xis = []
    for xi in itertools.product(range(7), repeat=5):
        for a in xi:
            if a != 0:
                if a in (1, 2, 3):
                    xis.append(xi)
                break
    xis_arr = np.array(xis, dtype=np.int32)

    print(f"Testing {len(reps)} D_7 wr S_6-inequivalent d=6, k=1 sublattices (|L|=7, N_Q=16807)...", flush=True)
    t0 = time.perf_counter()
    results = []
    for idx, v in enumerate(reps):
        ts = time.perf_counter()
        deg, hoff7, th7 = eval_quotient_lovasz_d6_k1(v, xis_arr)
        results.append((th7, hoff7, deg, v))
        print(f"[{idx+1:2d}/{len(reps)}] v={str(v):20s} deg={deg:3d} 7*Hoff={hoff7:8.3f} 7*theta={th7:9.4f} ({time.perf_counter()-ts:.2f}s)", flush=True)
    results.sort(reverse=True)
    print(f"\nDone in {time.perf_counter()-t0:.2f}s. Sorted by 7*theta(Q_L):")
    for th7, hoff7, deg, v in results[:10]:
        tag = ">=1198(W26)" if th7 >= 1198 else (">=1109" if th7 >= 1109 else "<1109")
        print(f"  v={str(v):20s} deg={deg:3d} 7*Hoff={hoff7:8.3f} 7*theta={th7:9.4f} {tag}")


if __name__ == "__main__":
    main()
