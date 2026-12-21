"""Exact integer tools for d=5 C7^boxtimes5 code / Gao-gadget analysis.

All independence / private-pair computations use exact small integer box sums
and direct cyclic Chebyshev checks.  No floats are used for any decision.
"""
import itertools, json, os
import numpy as np

D = 5
P = 7
N = P ** D  # 16807
OFFS = np.array(list(itertools.product((-1, 0, 1), repeat=D)), dtype=np.int64)  # (243,5)
POW5 = (P ** np.arange(D - 1, -1, -1)).astype(np.int64)

def encode(pts):
    arr = np.asarray(pts, dtype=np.int64) % P
    return (arr @ POW5).astype(np.int64)

def decode(flat):
    flat = np.asarray(flat, dtype=np.int64)
    out = np.empty((len(flat), D), dtype=np.int64)
    x = flat.copy()
    for ax in range(D - 1, -1, -1):
        out[:, ax] = x % P
        x //= P
    return out

def load_points(path):
    """Load a d5 point set from .txt, witness JSON, or npy."""
    p = str(path)
    if p.endswith('.npy'):
        arr = np.load(p)
        return [tuple(map(int, row)) for row in arr.tolist()]
    with open(p) as f:
        txt = f.read()
    txt_s = txt.lstrip()
    if txt_s.startswith('{'):
        obj = json.loads(txt)
        pts = obj['points'] if 'points' in obj else obj.get('I', obj.get('pts'))
        return [tuple(map(int, row)) for row in pts]
    pts = []
    for line in txt.splitlines():
        s = line.strip()
        if not s or s.startswith('#'):
            continue
        pts.append(tuple(int(x) for x in s.split()))
    return pts

def check_independent(pts):
    """Exact pairwise cyclic Chebyshev independence check; returns (ok, pair)."""
    M = len(pts)
    if M <= 1:
        return True, None
    arr = np.asarray(pts, dtype=np.int64)
    if arr.shape != (M, D) or np.any(arr < 0) or np.any(arr > 6):
        return False, 'shape/range'
    if len(np.unique(arr, axis=0)) != M:
        return False, 'duplicate'
    for i in range(M - 1):
        diff = np.abs(arr[i+1:] - arr[i])
        cyc = np.minimum(diff, P - diff)
        bad = np.all(cyc <= 1, axis=1)
        if bad.any():
            j = i + 1 + int(np.argmax(bad))
            return False, (i, j)
    return True, None

def box_sum(arr):
    out = arr
    for ax in range(D):
        out = out + np.roll(out, 1, axis=ax) + np.roll(out, -1, axis=ax)
    return out

def census(pts):
    """Closed-neighborhood census.  Returns dict with t, hist, private pairs."""
    ok, pair = check_independent(pts)
    if not ok:
        raise ValueError(f"not independent: {pair}")
    arr = np.asarray(pts, dtype=np.int64) % P
    occ = np.zeros((P,) * D, dtype=np.int32)
    flat = encode(arr)
    occ.reshape(-1)[flat] = 1
    cnt = box_sum(occ)
    hist = {int(k): int(np.sum(cnt == k)) for k in range(0, 8)}
    hist['>=8'] = int(np.sum(cnt >= 8))
    q_flat = np.flatnonzero(((cnt == 1) & (occ == 0)).reshape(-1))
    q_pts = decode(q_flat)
    # find unique blocker r for each q via offsets (exact)
    ptset = set(map(tuple, arr.tolist()))
    pairs = []
    for q in q_pts.tolist():
        qt = tuple(q)
        cand = []
        for off in OFFS.tolist():
            r = tuple((q[i] + off[i]) % P for i in range(D))
            if r in ptset:
                cand.append(r)
        if len(cand) != 1:
            raise AssertionError(('private blocker count', qt, cand))
        pairs.append((cand[0], qt))
    rs = [r for r, q in pairs]
    qs = [q for r, q in pairs]
    return {"M": len(pts), "independent": True, "t": len(pairs),
            "distinct_private_q": len(set(qs)), "distinct_centres": len(set(rs)),
            "centre_multiplicity": {k: sum(1 for r in set(rs) if rs.count(r) == k)
                                     for k in sorted(set(rs.count(r) for r in set(rs)))},
            "hist": hist, "pairs": pairs}

def confusable(a, b):
    for i in range(D):
        dx = abs(a[i] - b[i])
        if min(dx, P - dx) > 1:
            return False
    return True

def is_independent_list(ps):
    ps = [tuple(p) for p in ps]
    for i in range(len(ps)):
        for j in range(i+1, len(ps)):
            if confusable(ps[i], ps[j]):
                return False
    return True

def N_mask(points):
    """Boolean flat mask (16807,) of closed neighbourhood union of points."""
    mask = np.zeros(N, dtype=bool)
    if not points:
        return mask
    arr = np.asarray(points, dtype=np.int64) % P
    for p in arr:
        idx = (((p[None, :] + OFFS) % P) @ POW5).astype(np.int64)
        mask[idx] = True
    return mask

class GadgetEvaluator:
    """Evaluates Gao gadget profile for a d5 code I and a set of selected pairs."""
    def __init__(self, pts):
        self.pts = [tuple(map(int, p)) for p in pts]
        self.I_flat = encode(np.array(self.pts))
        self.I_mask = np.zeros(N, dtype=bool)
        self.I_mask[self.I_flat] = True
        self.I_digits = decode(np.arange(N, dtype=np.int64))  # (16807,5)
        # flat masks of all translations: translate by t means flat index of x+t
        # Precompute for each shift c the array?  For N=16807, 16807 shifts x 367
        # is 6.2M lookups, cheap enough in vectorised chunks.

    def translate_mask(self, shift):
        digits = (self.I_digits[self.I_flat] + np.asarray(shift, dtype=np.int64)) % P
        idx = (digits @ POW5).astype(np.int64)
        m = np.zeros(N, dtype=bool)
        m[idx] = True
        return m, idx

    def eval_selection(self, pairs, state):
        """pairs: list of (r,q); state: list of 0/1 (0 -> r in PH, q in PV).

        Returns dict with PH/PV independence, profile, best translation, d10 size.
        """
        sel = [i for i, s in enumerate(state) if s >= 0]
        PH = [pairs[i][0] if state[i] == 0 else pairs[i][1] for i in sel]
        PV = [pairs[i][1] if state[i] == 0 else pairs[i][0] for i in sel]
        okH, _ = check_independent(PH) if PH else (True, None)
        okV, _ = check_independent(PV) if PV else (True, None)
        if not (okH and okV):
            return {"valid": False, "why": "transversal_not_independent",
                    "okPH": okH, "okPV": okV}
        t = len(sel)
        NPH = N_mask(PH)
        NPV = N_mask(PV)
        Z = NPH & NPV
        # test all translations for X=I+c trimmed by Z
        # full-mask dot Z gives |X & Z|.  We vectorise by iterating translations
        # over the first coordinate of the cumulative grid?  16807 loops x 367 = fine.
        best = None
        # For speed: compute for each c in 16807 the intersection count using
        # precomputed I_digits.  ~16807*367 = 6.2M ops -> fast numpy.
        I_dig = self.I_digits[self.I_flat]                  # (367,5)
        for cflat in range(N):
            cdig = self.I_digits[cflat]                     # (5,)
            idx = (((I_dig + cdig[None, :]) % P) @ POW5).astype(np.int64)
            inter = int(Z[idx].sum())
            s = 367 - inter
            if best is None or s > best[0]:
                best = (s, cflat, idx)
                if s == 367:
                    break
        s, cflat, idx = best
        Xmask = np.zeros(N, dtype=bool); Xmask[idx] = True
        h = int((Xmask & (NPH & ~NPV)).sum())
        v = int((Xmask & (NPV & ~NPH)).sum())
        o = s - h - v
        prof = (367, t, s, o, h, v)
        # symmetric Gao binary product size
        M10 = (367 - t) ** 2 + 2 * t * s
        return {"valid": True, "t": t, "s": s, "o": o, "h": h, "v": v,
                "profile": prof, "shift_flat": cflat, "shift": decode([cflat])[0].tolist(),
                "X_intersection_Z": 367 - s, "M10_symmetric": M10,
                "PH": [list(x) for x in PH], "PV": [list(x) for x in PV],
                "Z_size": int(Z.sum())}

    def best_compatible_subset(self, pairs, tmax=None, tries=400, rng=None):
        """Greedy/2-SAT style search for a large subset of private pairs that has
        independent complementary transversals.  Returns (best_state, best_dict).

        state[i] in {0,1} if pair i selected and oriented, -1 if unselected.
        Selection feasibility is checked directly by one of the two possible
        orientations greedy assignment: we use randomised greedy addition with
        local conflict repair (the number of private pairs is small).
        """
        if rng is None:
            rng = np.random.default_rng(12345)
        t_all = len(pairs)
        if t_all == 0:
            return [-1] * t_all, {"valid": True, "t": 0, "profile": (367,0,367,367,0,0), "M10_symmetric": 367**2}
        if tmax is None:
            tmax = t_all
        # Precompute endpoint conflict relation between pairs.
        # conflict[i][j][a][b] where a,b in {0,1} labels endpoints (0=R,1=Q)
        conf = [[None] * t_all for _ in range(t_all)]
        for i in range(t_all):
            for j in range(t_all):
                if i == j:
                    continue
                c = [[False, False], [False, False]]
                for a in (0, 1):
                    for b in (0, 1):
                        c[a][b] = confusable(pairs[i][a], pairs[j][b])
                conf[i][j] = c
        best_state = [-1] * t_all
        best_t = 0
        # randomised greedy + random restarts; each attempt adds pairs and checks
        # orientation feasibility by exhaustive 2^s if s <= 20 else local parity.
        order_pool = list(range(t_all))
        for attempt in range(tries):
            order = list(rng.permutation(order_pool))
            if attempt == 0:
                order = list(range(t_all))
            state = [-1] * t_all
            # orientation array only for selected (values 0/1 -> R in PH or Q in PH)
            orient = {}
            for i in order:
                if len(orient) >= tmax:
                    break
                # try orientations 0,1 respecting conflicts with selected pairs
                rng.shuffle(oo := [0, 1])
                placed = False
                for oi in oo:
                    ok = True
                    for j, oj in orient.items():
                        # endpoint labels: label 0 = R, 1 = Q; state orientation o:
                        # oi=0 -> R in PH (label H?), we define color c_i=0 if R in PH.
                        # conflict matrix between endpoints i[a],j[b] with a=label endpoint R/Q.
                        # If i chooses oi: R i is in PH if oi==0, in PV if oi==1.
                        # j chooses oj similarly.
                        for a in (0, 1):
                            for b in (0, 1):
                                if not conf[i][j][a][b]:
                                    continue
                                # endpoint label a of i: its transversal side is
                                # PH if (a==0) == (oi==0) -> (a==oi) side H
                                side_i_H = (a == oi)
                                side_j_H = (b == oj)
                                if side_i_H == side_j_H:
                                    ok = False
                                    break
                            if not ok:
                                break
                        if not ok:
                            break
                    if ok:
                        orient[i] = oi
                        placed = True
                        break
                if placed:
                    state[i] = orient[i]
            if len(orient) > best_t:
                best_t = len(orient)
                best_state = state[:]
        # validate orientation feasibility exactly by constructing transversals
        sel = [i for i in range(t_all) if best_state[i] >= 0]
        PH = [pairs[i][0] if best_state[i] == 0 else pairs[i][1] for i in sel]
        PV = [pairs[i][1] if best_state[i] == 0 else pairs[i][0] for i in sel]
        okH = is_independent_list(PH); okV = is_independent_list(PV)
        assert okH and okV, (okH, okV, best_state)
        # compute profile with best translation
        ev = self.eval_selection(pairs, [best_state[i] if best_state[i] >= 0 else -1 for i in range(t_all)])
        return best_state, ev
