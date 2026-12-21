"""Exact solve of tiny fiber subproblems (allowed<=43) to test single-fiber improvement."""
import os
import time
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix
import z7lib

HERE = os.path.dirname(os.path.abspath(__file__))
N5 = 7 ** 5
B5 = np.array([1, 7, 49, 343, 2401], dtype=np.int64)


def decode5(flat):
    c = np.empty((len(flat), 5), dtype=np.int64)
    t = np.asarray(flat, dtype=np.int64).copy()
    for j in range(5):
        c[:, j] = t % 7
        t //= 7
    return c


def conflict_edges(C):
    n = len(C)
    edges = []
    for i in range(n):
        d = C[i + 1:] - C[i]
        cyc = np.minimum(d % 7, (-d) % 7)
        conf = np.all(cyc <= 1, axis=1)
        for j in np.flatnonzero(conf):
            edges.append((i, i + 1 + int(j)))
    return edges


def mis_milp(C):
    """Exact maximum independent set in conflict graph on rows of C."""
    n = len(C)
    edges = conflict_edges(C)
    if edges:
        A = lil_matrix((len(edges), n))
        for r, (i, j) in enumerate(edges):
            A[r, i] = 1
            A[r, j] = 1
        A = A.tocsr()
        cons = LinearConstraint(A, -np.inf, 1.0)
    else:
        cons = ()
    res = milp(c=-np.ones(n), integrality=np.ones(n), bounds=Bounds(0, 1), constraints=cons,
               options={"mip_rel_gap": 0.0})
    assert res.success, res.message
    x = np.round(res.x).astype(int)
    return int(x.sum()), np.flatnonzero(x == 1)


def main():
    seed = os.path.normpath(os.path.join(HERE, "..", "..", "..", "..", "..", "seeds", "d8_M12143.txt"))
    pts = z7lib.load_points_txt(seed)
    P = np.array(pts, dtype=np.int64)
    keys3 = P[:, 0] * 49 + P[:, 1] * 7 + P[:, 2]
    u = np.unique(keys3)
    coords3 = {int(k): (int(k) // 49, (int(k) // 7) % 7, int(k) % 7) for k in u}
    slices = {}
    for k in u:
        m = keys3 == k
        slices[int(k)] = P[m][:, 3:].astype(np.int64)
    off5 = np.array(np.meshgrid(*[[-1, 0, 1]] * 5, indexing="ij")).reshape(5, -1).T.astype(np.int64)
    masks = {}
    for k in u:
        S = slices[int(k)]
        idx = (S[:, None, :] + off5[None, :, :]) % 7
        flat = (idx * B5).sum(axis=2).ravel()
        mask = np.zeros(N5, dtype=bool)
        mask[flat] = True
        masks[int(k)] = mask
    results = []
    for k in u:
        k = int(k)
        a, b, cc = coords3[k]
        forb = np.zeros(N5, dtype=bool)
        for k2 in u:
            k2 = int(k2)
            if k2 == k:
                continue
            a2, b2, c2 = coords3[k2]
            if (min((a - a2) % 7, (a2 - a) % 7) <= 1 and
                    min((b - b2) % 7, (b2 - b) % 7) <= 1 and
                    min((cc - c2) % 7, (c2 - cc) % 7) <= 1):
                forb |= masks[k2]
        allowed = np.flatnonzero(~forb)
        if len(allowed) > 60:
            continue
        C = decode5(allowed)
        t0 = time.time()
        opt, sel = mis_milp(C)
        cur = len(slices[k])
        results.append((k, (a, b, cc), cur, len(allowed), opt, time.time() - t0))
        print("triple %d (%d,%d,%d) cur=%d allowed=%d MIS=%d  %s  (%.2fs)" % (
            k, a, b, cc, cur, len(allowed), opt, "IMPROVES +%d" % (opt - cur) if opt > cur else "no", time.time() - t0))
    print("checked %d triples; any improvement: %s" % (
        len(results), any(r[4] > r[2] for r in results)))
    print("summary: min/max MIS-cur:", min(r[4] - r[2] for r in results), max(r[4] - r[2] for r in results))


if __name__ == "__main__":
    main()
