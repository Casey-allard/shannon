"""Independent two-method exact verifier for a discrete Z_7^d witness JSON.

Usage:
  CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error verify_witness.py witness.json

Method 1 (exact big-integer bitmasks, d=8):
  Split Z_7^8 = Z_7^4 (prefix a = coords 0..3) x Z_7^4 (suffix b = coords 4..7).
  Each row a is represented by a 2401-bit Python integer B[a] whose bit b is
  set iff (a,b) is an occupied point.  For every suffix point b we precompute
  the 2401-bit integer Nmask4[b] of its closed 4-coordinate neighbourhood
  (81 bits).  Two occupied points (a,b),(a',b') conflict iff a' is in the
  closed 4-coordinate neighbourhood N4(a) AND b' in N4(b).  Hence for every
  occupied point x=(a,b)
      conf_count(x) = sum_{a' in N4(a)} popcount( Nmask4[b] & B[a'] )
  is the exact number of occupied points in its closed 8-coordinate
  neighbourhood; independence holds iff conf_count(x) == 1 for all x in S
  (only x itself).  We additionally check sum_x conf_count(x) == M, which is
  M + 2*(number of conflicting pairs).

Method 2 (direct cyclic-coordinate / Chebyshev test):
  For every unordered pair (x,y), compute per-coordinate cyclic distance
  min(|x_j-y_j|, 7-|x_j-y_j|) in exact integer arithmetic and require
  max_j distance >= 2.  Conflict pairs are counted explicitly.

The script also checks format constraints and prints SHA-256 of the file.
Exit code 0 iff both methods certify zero conflicts and the format is valid.
"""
import hashlib
import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import z7lib as Z

BASELINE_CERT = "3.2588407547461085"
THRESHOLD_D8 = 12721
W4 = 7 ** np.arange(3, -1, -1, dtype=np.int64)


def decode4(v):
    v = np.atleast_1d(np.asarray(v, dtype=np.int64))
    out = np.empty((v.size, 4), dtype=np.int64)
    r = v.copy()
    for j in range(3, -1, -1):
        out[:, j] = r % 7
        r //= 7
    return out


def build_method1_tables():
    """Nmask4[b] (2401-bit int) and NBR4[a] (list of 81 prefix indices)."""
    dec = decode4(np.arange(2401))
    # closed 4-coordinate neighbourhood index lists
    offs = np.array([(d0, d1, d2, d3) for d0 in (-1, 0, 1) for d1 in (-1, 0, 1)
                     for d2 in (-1, 0, 1) for d3 in (-1, 0, 1)], dtype=np.int64)
    nbr4 = []
    nmask4 = []
    for v in range(2401):
        c = dec[v]
        nb = ((c[None, :] + offs) % 7 * W4[None, :]).sum(axis=1)
        nb = [int(x) for x in nb.tolist()]
        nbr4.append(nb)
        m = 0
        for x in nb:
            m |= (1 << x)
        nmask4.append(m)
    return nbr4, nmask4


def main():
    try:
        sys.stdout.reconfigure(line_buffering=True)
    except Exception:
        pass
    path = sys.argv[1]
    with open(path, 'rb') as _fh:
        raw = _fh.read()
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
    if pts.ndim != 2 or pts.shape[1] != d:
        print("FORMAT FAIL: point shape", pts.shape); ok_fmt = False
    if len(pts) != M:
        print("FORMAT FAIL: len(points) != claimed_M"); ok_fmt = False
    if d != 8:
        print("NOTE: d != 8; this agent only claims d=8"); ok_fmt = False
    if pts.size and (pts.min() < 0 or pts.max() > 6):
        print("FORMAT FAIL: coordinate outside [0,6]"); ok_fmt = False
    if not np.array_equal(pts, np.rint(pts)):
        print("FORMAT FAIL: non-integer coordinates"); ok_fmt = False
    else:
        if np.unique(pts, axis=0).shape[0] != len(pts):
            print("FORMAT FAIL: duplicate points"); ok_fmt = False
    print("format checks:", "PASS" if ok_fmt else "FAIL")

    # ---------------- Method 1: exact big-integer bitmasks -------------------
    t0 = time.time()
    nbr4, nmask4 = build_method1_tables()
    a_idx = (pts[:, :4] * W4).sum(axis=1)
    b_idx = (pts[:, 4:] * W4).sum(axis=1)
    B = [0] * 2401
    for ai, bi in zip(a_idx.tolist(), b_idx.tolist()):
        B[ai] |= (1 << bi)
    bad_points = 0
    total_incl = 0
    for i in range(M):
        ai = int(a_idx[i])
        mb = nmask4[int(b_idx[i])]
        cnt = 0
        for ap in nbr4[ai]:
            cnt += (mb & B[ap]).bit_count()
        total_incl += cnt
        if cnt != 1:
            bad_points += 1
    print(f"[method 1 big-int bitmasks] points={M} total_closed_nbhd_inclusions={total_incl} "
          f"expected={M} bad_points={bad_points} time={time.time()-t0:.1f}s")
    m1 = (bad_points == 0 and total_incl == M)

    # ---------------- Method 2: direct cyclic coordinate check --------------
    t0 = time.time()
    bad_pairs = 0
    min_cheb = 99
    n_pairs = 0
    p8 = pts.astype(np.int16)
    for i in range(M - 1):
        diff = np.abs(p8[i + 1:] - p8[i])
        dist = np.minimum(diff, 7 - diff)
        maxd = dist.max(axis=1)
        bad = (dist <= 1).all(axis=1)
        bad_pairs += int(bad.sum())
        n_pairs += int(maxd.size)
        v = int(maxd.min())
        if v < min_cheb:
            min_cheb = v
    print(f"[method 2 direct cyclic Chebyshev] pairs={n_pairs} conflicting_pairs={bad_pairs} "
          f"min_over_pairs(max_j dist)={min_cheb} time={time.time()-t0:.1f}s")
    m2 = (bad_pairs == 0 and min_cheb >= 2 and n_pairs == M * (M - 1) // 2)

    print("method 1 (big-int bitmask):", "PASS (0 conflicts)" if m1 else "FAIL")
    print("method 2 (direct cyclic):", "PASS (0 conflicts)" if m2 else "FAIL")

    # ---------------- threshold bookkeeping (exact integers) -----------------
    a, b = 32588407547461085, 10 ** 16
    beats = M * (b ** d) > (a ** d)   # M > (a/b)^d
    print(f"M={M}: beats certified baseline {BASELINE_CERT}: {beats}; "
          f"threshold to beat baseline at d={d}: {THRESHOLD_D8}; new integer record vs seed 12143: {M > 12143}")
    print(f"root = M^(1/d) approx {float(M) ** (1.0 / d):.12f}")

    ok = bool(ok_fmt and m1 and m2)
    print("VERDICT:", "PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
