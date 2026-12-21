#!/usr/bin/env python3
"""Shared exact-arithmetic helpers for agent qd-p3-w15 (Part B seat 4/12).

All computations are exact integer / Python big-int / numpy integer arithmetic.
No floating point is used for any record claim.

Paths:
  ROOT     = shannon repository root
  CAMPAIGN = 2026-12-21_144agent-quantum-decision-and-d10-breakthrough
  PRIOR    = read-only 2026-12-21_144agent-lower-and-quantum-breakthrough
  HERE     = this agent directory
"""
from pathlib import Path
import hashlib
import json
import itertools

import numpy as np

HERE = Path(__file__).resolve().parent
CAMPAIGN = HERE.parents[4]
ROOT = HERE.parents[7]
PRIOR = CAMPAIGN.parent / "2026-12-21_144agent-lower-and-quantum-breakthrough"
SEEDS = CAMPAIGN / "seeds"
PRIOR_SEEDS = PRIOR / "seeds"
WITNESSES = HERE / "witnesses"
LOGS = HERE / "logs"

BASELINE_NUM = 32588407547461085  # B = 3.2588407547461085 = BASELINE_NUM / 10^16
BASELINE_DEN = 10 ** 16

# The prior read-only small witnesses proved/verified in the previous campaign.
PRIOR_D3_WITNESS = (PRIOR / "runs" / "round2" / "pod5_lean_round2" / "agents" /
                     "lq-p5-w16" / "witness_d3_M33.json")
PRIOR_D2_WITNESS = (PRIOR / "runs" / "round2" / "pod5_lean_round2" / "agents" /
                     "lq-p5-w16" / "witness_d2_M10.json")


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def sha256_points(points):
    h = hashlib.sha256()
    for p in points:
        h.update((",".join(str(int(x)) for x in p) + "\n").encode())
    return h.hexdigest()


def read_seed_txt(path):
    pts = []
    with open(path) as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            pts.append(tuple(int(x) for x in s.split()))
    return pts


def read_witness_json(path):
    obj = json.loads(Path(path).read_text())
    pts = [tuple(int(x) for x in p) for p in obj["points"]]
    return obj, pts


def beats_baseline(M, d):
    """Exact integer comparison M > B^d."""
    return bool(M * (BASELINE_DEN ** d) > (BASELINE_NUM ** d))


def baseline_gap(M, d):
    """Signed integer (M*10^(16d) - num^d); positive means beats B."""
    return M * (BASELINE_DEN ** d) - (BASELINE_NUM ** d)


def baseline_report(M, d):
    gap = baseline_gap(M, d)
    return {
        "d": d,
        "M": M,
        "beats_baseline": gap > 0,
        "exact_gap_integer": str(gap),
    }


def confusable(a, b):
    """True iff a,b are equal or adjacent in C7^boxtimes d, d=len(a)."""
    return all(min((a[i] - b[i]) % 7, (b[i] - a[i]) % 7) <= 1 for i in range(len(a)))


def is_independent(points):
    pts = list(points)
    for i in range(len(pts)):
        for j in range(i + 1, len(pts)):
            if confusable(pts[i], pts[j]):
                return False
    return True


def box_sum(occ, d=None):
    """Exact separable cyclic box sum over {0..6}^d (numpy integer arithmetic)."""
    out = occ
    nd = out.ndim if d is None else d
    for ax in range(nd):
        out = out + np.roll(out, 1, axis=ax) + np.roll(out, -1, axis=ax)
    return out


def private_pairs_census(points, d):
    """Exact private-pair census via separable integer box sums on Z7^d.

    Returns private pairs (r, q), outside-blocker-count histogram, and the
    occupancy count array histogram.  Only used for d <= 8 (7^d manageable).
    """
    assert d <= 8
    shape = (7,) * d
    occ = np.zeros(shape, dtype=np.int32)
    for p in points:
        occ[p] = 1
    assert int(occ.sum()) == len(points)
    cnt = box_sum(occ.copy())
    # private neighbours: q not in I and cnt[q] == 1
    qs = np.argwhere((cnt == 0) | (cnt == 1))
    pairs = []
    P = set(points)
    for q_arr in np.argwhere(cnt == 1):
        q = tuple(int(x) for x in q_arr)
        if q in P:
            continue
        # recover unique centre via direct scan of the closed neighbourhood
        centre = None
        for delta in itertools.product((-1, 0, 1), repeat=d):
            r = tuple((q[i] + delta[i]) % 7 for i in range(d))
            if r in P:
                assert centre is None, (q, centre, r)
                centre = r
        assert centre is not None
        pairs.append((centre, q))
    hist = {}
    vals, counts = np.unique(cnt, return_counts=True)
    for v, c in zip(vals.tolist(), counts.tolist()):
        hist[int(v)] = int(c)
    return pairs, hist


def write_json(path, obj):
    Path(path).write_text(json.dumps(obj, indent=1) + "\n")
