"""Shared exact / fast utilities for d=5 Z7^5 independent-set search.

Coordinate convention: point x = (x_0,...,x_4) in Z_7^5 maps to integer
index  sum_i x_i * 7^i.
Two points conflict (confusable in C_7^{boxtimes 5}) iff every coordinate has
cyclic distance mod 7 <= 1, i.e. the difference lies in {-1,0,1}^5 minus {0}.
The closed Chebyshev-1 ball B(x) = x + {-1,0,1}^5 has size 3^5 = 243.
"""
import numpy as np

D = 5
N = 7 ** D                 # 16807
NOFF = 3 ** D              # 243
POW7 = (7 ** np.arange(D)).astype(np.int64)


def _build_offsets():
    import itertools
    arr = np.array(list(itertools.product((-1, 0, 1), repeat=D)), dtype=np.int8)
    zero = np.all(arr == 0, axis=1)
    order = np.concatenate([np.where(zero)[0], np.where(~zero)[0]])
    return arr[order]


OFFSETS = _build_offsets()          # (243,5) int8, row 0 = zero offset
NZOFFSETS = OFFSETS[1:]             # (242,5)


def coords_to_index(coords):
    return np.asarray(coords, dtype=np.int64) @ POW7


def index_to_coords(idx):
    idx = np.asarray(idx, dtype=np.int64)
    out = np.empty(idx.shape + (D,), dtype=np.int8)
    r = idx.copy()
    for i in range(D):
        out[..., i] = (r % 7).astype(np.int8)
        r //= 7
    return out


ALL_COORDS = index_to_coords(np.arange(N, dtype=np.int64))   # (16807,5)


def load_seed_txt(path):
    pts = []
    with open(path) as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith('#'):
                continue
            parts = s.split()
            if len(parts) != D:
                raise ValueError("bad line %r" % line)
            v = [int(p) for p in parts]
            if any(x < 0 or x > 6 for x in v):
                raise ValueError("coordinate out of range")
            pts.append(v)
    return np.array(pts, dtype=np.int8)


def load_points_txt(path):
    return load_seed_txt(path)


def points_to_idx(points):
    return np.asarray(points, dtype=np.int64) @ POW7


def _build_nbr_table():
    c = ALL_COORDS.astype(np.int16)                      # (N,5)
    out = np.empty((N, NOFF), dtype=np.int32)
    for s in range(0, N, 1024):
        e = min(s + 1024, N)
        nc = (c[s:e, None, :] + OFFSETS[None, :, :]) % 7   # (b,243,5)
        out[s:e] = (nc.astype(np.int64) @ POW7).astype(np.int32)
    return out


NBR = _build_nbr_table()        # (N,243) int32; NBR[p,0]=p


def neighbors_of_points(idxs):
    return NBR[np.asarray(idxs, dtype=np.int64)]


def build_hit(idxs):
    idxs = np.asarray(idxs, dtype=np.int64)
    nbr = NBR[idxs]                     # (M,243)
    hit = np.bincount(nbr.ravel(), minlength=N).astype(np.int32)
    return hit, nbr


def conflict_pairs_from_hit(hit, idxs):
    idxs = np.asarray(idxs, dtype=np.int64)
    return int((hit[idxs].astype(np.int64) - 1).sum() // 2)


# ----------------------------------------------------------------------------
# Exact independent verifiers (two methods)
# ----------------------------------------------------------------------------
_DIGIT_MASKS = None


def _digit_masks():
    global _DIGIT_MASKS
    if _DIGIT_MASKS is not None:
        return _DIGIT_MASKS
    masks = [[0] * 7 for _ in range(D)]
    for i in range(D):
        s = int(POW7[i])
        period = 7 * s
        G = ((1 << N) - 1) // ((1 << period) - 1)
        for v in range(7):
            masks[i][v] = (((1 << s) - 1) << (v * s)) * G
        assert sum(masks[i][v].bit_count() for v in range(7)) == N
    _DIGIT_MASKS = masks
    return masks


def _translate_mask(S, off, masks):
    for i in range(D):
        o = int(off[i])
        if o == 0:
            continue
        r = o % 7
        s = int(POW7[i])
        Mi = masks[i]
        newS = 0
        for v in range(7):
            part = S & Mi[v]
            if part:
                w = (v + r) % 7
                shift = (w - v) * s
                if shift >= 0:
                    newS |= part << shift
                else:
                    newS |= part >> (-shift)
        S = newS
    return S


def verify_method_a_bitmask(points):
    """Exact method A: Python big-int bitmask + torus-translation test."""
    import itertools
    pts = [tuple(int(v) for v in p) for p in points]
    m = len(pts)
    if len(set(pts)) != m:
        return False, "duplicate points"
    for p in pts:
        if len(p) != D or any(v < 0 or v > 6 for v in p):
            return False, "coordinate out of range"
    S = 0
    for p in pts:
        idx = 0
        for i in range(D):
            idx += p[i] * (7 ** i)
        S |= (1 << idx)
    if S.bit_count() != m:
        return False, "bitcount mismatch"
    masks = _digit_masks()
    for off in itertools.product((-1, 0, 1), repeat=D):
        if all(o == 0 for o in off):
            continue
        if _translate_mask(S, off, masks) & S:
            return False, "conflict at offset %r" % (off,)
    return True, "ok"


def verify_method_b_fast(points):
    """Exact method B: direct cyclic-coordinate pairwise Chebyshev test."""
    P = np.asarray(points, dtype=np.int64)
    m = len(P)
    if P.shape != (m, D):
        return False, "bad shape"
    if np.any(P < 0) or np.any(P > 6):
        return False, "coordinate out of range"
    if len(set(map(tuple, P.tolist()))) != m:
        return False, "duplicate points"
    for s in range(0, m, 512):
        e = min(s + 512, m)
        diff = np.abs(P[s:e, None, :] - P[None, :, :])
        diff = np.minimum(diff, 7 - diff)
        ok = diff.max(axis=2) >= 2
        rows = np.arange(e - s)
        ok[rows, s + rows] = True
        if not ok.all():
            return False, "conflict pair"
    return True, "ok"


def verify_method_b_direct(points):
    """Exact method B (slow pure-Python direct pair loop)."""
    pts = [tuple(int(v) for v in p) for p in points]
    m = len(pts)
    if len(set(pts)) != m:
        return False, "duplicate points"
    for p in pts:
        if len(p) != D or any(v < 0 or v > 6 for v in p):
            return False, "coordinate out of range"
    for i in range(m):
        a = pts[i]
        for j in range(i + 1, m):
            b = pts[j]
            ok = False
            for k in range(D):
                diff = abs(a[k] - b[k])
                if diff > 3:
                    diff = 7 - diff
                if diff >= 2:
                    ok = True
                    break
            if not ok:
                return False, "conflict pair %d %d" % (i, j)
    return True, "ok"


def verify_hit_count(points):
    """Exact third check via the forbidden-hit array: conflict pair count."""
    pts = np.asarray(points, dtype=np.int64)
    idx = pts @ POW7
    if len(set(idx.tolist())) != len(idx):
        return False, "duplicate points", -1
    hit, _ = build_hit(idx)
    c = conflict_pairs_from_hit(hit, idx)
    return c == 0, "ok" if c == 0 else "%d conflicting pairs" % c, c


def write_witness_json(path, witness_id, points, source, notes):
    import json, hashlib
    pts = [[int(v) for v in p] for p in points]
    obj = {
        "witness_id": witness_id,
        "kind": "discrete_z7",
        "d": D,
        "claimed_M": len(pts),
        "points": pts,
        "source": source,
        "notes": notes,
    }
    raw = (json.dumps(obj, separators=(',', ':')) + "\n").encode()
    with open(path, 'wb') as f:
        f.write(raw)
    sha = hashlib.sha256(raw).hexdigest()
    with open(path + '.sha256', 'w') as f:
        f.write(sha + "  " + path.split('/')[-1] + "\n")
    return sha
