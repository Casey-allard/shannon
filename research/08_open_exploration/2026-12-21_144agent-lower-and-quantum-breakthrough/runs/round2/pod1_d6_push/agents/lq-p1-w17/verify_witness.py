"""Independent two-method exact verifier for a discrete Z_7^6 witness JSON.

Usage:
  CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error verify_witness.py witness.json

Method 1 (exact big-integer bitmasks, Z_7^3 x Z_7^3 row split):
  a = (x0,x1,x2), b = (x3,x4,x5).  Each row a is a 343-bit Python integer
  B[a] whose bit b is set iff (a,b) is occupied.  Nmask3[b] is the 343-bit
  integer of b's closed 3-coordinate neighbourhood (27 bits).  Two points
  conflict iff a' in N3(a) and b' in N3(b), so for every occupied x=(a,b)
      conf_count(x) = sum_{a' in N3(a)} popcount( Nmask3[b] & B[a'] )
  is the exact number of occupied points in x's closed 6-coordinate
  neighbourhood.  Independence <=> conf_count(x)==1 for all x and
  sum_x conf_count(x) == M.

Method 2 (direct cyclic-coordinate / Chebyshev test):
  all M(M-1)/2 unordered pairs, exact integer per-coordinate cyclic distance
  min(|dx|, 7-|dx|); conflict iff all 6 coordinates have distance <= 1.
  Requires 0 conflicting pairs and min over pairs of max_j distance >= 2.

Format checks + SHA-256 printed; exit 0 iff everything passes.
"""
import hashlib
import json
import os
import sys
import time

import numpy as np

W3 = 7 ** np.arange(2, -1, -1, dtype=np.int64)
BASELINE_A = 32588407547461085
BASELINE_B = 10 ** 16
THRESHOLD_D6 = 1198


def decode3(v):
    v = np.atleast_1d(np.asarray(v, dtype=np.int64))
    out = np.empty((v.size, 3), dtype=np.int64)
    r = v.copy()
    for j in range(2, -1, -1):
        out[:, j] = r % 7
        r //= 7
    return out


def build_tables():
    dec = decode3(np.arange(343))
    offs = np.array([(d0, d1, d2) for d0 in (-1, 0, 1) for d1 in (-1, 0, 1)
                     for d2 in (-1, 0, 1)], dtype=np.int64)
    nbr3 = []
    nmask3 = []
    for v in range(343):
        c = dec[v]
        nb = ((c[None, :] + offs) % 7 * W3[None, :]).sum(axis=1)
        nb = [int(x) for x in nb.tolist()]
        nbr3.append(nb)
        m = 0
        for x in nb:
            m |= (1 << x)
        nmask3.append(m)
    return nbr3, nmask3


def main():
    try:
        sys.stdout.reconfigure(line_buffering=True)
    except Exception:
        pass
    path = sys.argv[1]
    with open(path, 'rb') as fh:
        raw = fh.read()
    sha = hashlib.sha256(raw).hexdigest()
    obj = json.loads(raw)
    d = obj['d']
    pts = np.array(obj['points'], dtype=np.int64)
    M = int(obj['claimed_M'])
    print(f"file: {path}")
    print(f"sha256: {sha}")
    print(f"witness_id: {obj.get('witness_id')}  kind: {obj.get('kind')}  d: {d}  claimed_M: {M}  len(points): {len(pts)}")
    ok_fmt = True
    if obj.get('kind') != 'discrete_z7':
        print("FORMAT FAIL: kind != discrete_z7"); ok_fmt = False
    if pts.ndim != 2 or pts.shape[1] != d or d != 6:
        print("FORMAT FAIL: shape/d", pts.shape, d); ok_fmt = False
    if len(pts) != M:
        print("FORMAT FAIL: len(points) != claimed_M"); ok_fmt = False
    if pts.size and (pts.min() < 0 or pts.max() > 6):
        print("FORMAT FAIL: coordinate outside [0,6]"); ok_fmt = False
    if not np.array_equal(pts, np.rint(pts)):
        print("FORMAT FAIL: non-integer coordinates"); ok_fmt = False
    else:
        if np.unique(pts, axis=0).shape[0] != len(pts):
            print("FORMAT FAIL: duplicate points"); ok_fmt = False
    print("format checks:", "PASS" if ok_fmt else "FAIL")

    # ---- Method 1: row-level big-integer bitmasks ----
    t0 = time.time()
    nbr3, nmask3 = build_tables()
    a_idx = (pts[:, :3] * W3).sum(axis=1)
    b_idx = (pts[:, 3:] * W3).sum(axis=1)
    B = [0] * 343
    for ai, bi in zip(a_idx.tolist(), b_idx.tolist()):
        B[ai] |= (1 << bi)
    bad_points = 0
    total_incl = 0
    for i in range(M):
        ai = int(a_idx[i])
        mb = nmask3[int(b_idx[i])]
        cnt = 0
        for ap in nbr3[ai]:
            cnt += (mb & B[ap]).bit_count()
        total_incl += cnt
        if cnt != 1:
            bad_points += 1
    print(f"[method 1 big-int bitmasks] points={M} total_closed_nbhd_inclusions={total_incl} "
          f"expected={M} bad_points={bad_points} time={time.time()-t0:.2f}s")
    m1 = (bad_points == 0 and total_incl == M)

    # ---- Method 2: direct cyclic coordinate/Chebyshev ----
    t0 = time.time()
    p6 = pts.astype(np.int16)
    bad_pairs = 0
    min_cheb = 99
    n_pairs = 0
    for i in range(M - 1):
        diff = np.abs(p6[i + 1:] - p6[i])
        dist = np.minimum(diff, 7 - diff)
        maxd = dist.max(axis=1)
        bad_pairs += int((dist <= 1).all(axis=1).sum())
        n_pairs += int(maxd.size)
        v = int(maxd.min())
        if v < min_cheb:
            min_cheb = v
    print(f"[method 2 direct cyclic Chebyshev] pairs={n_pairs} conflicting_pairs={bad_pairs} "
          f"min_over_pairs(max_j dist)={min_cheb} time={time.time()-t0:.2f}s")
    m2 = (bad_pairs == 0 and min_cheb >= 2 and n_pairs == M * (M - 1) // 2)
    print("method 1 (big-int bitmask):", "PASS (0 conflicts)" if m1 else "FAIL")
    print("method 2 (direct cyclic):", "PASS (0 conflicts)" if m2 else "FAIL")

    beats = M * (BASELINE_B ** d) > (BASELINE_A ** d)
    thr = next(m for m in range(1, 2000) if m * (BASELINE_B ** d) > (BASELINE_A ** d))
    print(f"M={M}: beats certified baseline 3.2588407547461085: {beats}; "
          f"minimal d=6 M beating baseline: {thr}; new record vs previous best 1120: {M > 1120}")
    print(f"root = M^(1/d) approx {float(M) ** (1.0 / d):.12f}")
    ok = bool(ok_fmt and m1 and m2)
    print("VERDICT:", "PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
