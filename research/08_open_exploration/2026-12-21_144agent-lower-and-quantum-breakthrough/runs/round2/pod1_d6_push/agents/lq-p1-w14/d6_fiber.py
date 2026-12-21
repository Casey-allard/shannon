"""Generic d=6 base/fiber decomposition for a chosen 2D fiber coordinate pair
(a,b): fiber = coords (a,b) in C7^2 (49 vertices), base = the other 4 coords
(Z7^4, 2401 cells).  Two points conflict iff base parts conflict in C7^4 and
fiber parts conflict in C7^2.
"""
import common6 as C

NF = 49
FULL = (1 << 49) - 1


def _offsets(n):
    out = [()]
    for _ in range(n):
        out = [o + (e,) for o in out for e in (-1, 0, 1)]
    return out


OFF2 = _offsets(2)
OFF4 = _offsets(4)


def _fiber_nb_mask(f):
    a, b = divmod(f, 7)
    m = 0
    for o in OFF2:
        m |= 1 << (((a + o[0]) % 7) * 7 + ((b + o[1]) % 7))
    return m


FIBER_NB_MASK = [_fiber_nb_mask(f) for f in range(NF)]
FIBER_ADJ = [FIBER_NB_MASK[f] & ~(1 << f) for f in range(NF)]


def exact_mis_fiber(mask, cache=None):
    """Exact maximum independent set of C7^2 induced on `mask` (49-bit).
    Returns (size, chosen_mask).  Memoised by candidate mask when cache given."""
    if mask == 0:
        return 0, 0
    if cache is not None and mask in cache:
        return cache[mask]
    best = [0, 0]

    def rec(cand, chosen, size):
        if size + cand.bit_count() <= best[0]:
            return
        if cand == 0:
            if size > best[0]:
                best[0] = size
                best[1] = chosen
            return
        m = cand
        bv = -1
        bd = -1
        while m:
            lb = m & -m
            v = lb.bit_length() - 1
            deg = (FIBER_ADJ[v] & cand).bit_count()
            if deg > bd:
                bd = deg
                bv = v
            m ^= lb
        vb = 1 << bv
        rec(cand & ~FIBER_ADJ[bv] & ~vb, chosen | vb, size + 1)
        rec(cand & ~vb, chosen, size)

    rec(mask, 0, 0)
    res = (best[0], best[1])
    if cache is not None:
        cache[mask] = res
    return res


def base_encode(bt):
    idx = 0
    for k in range(4):
        idx += bt[k] * (7 ** k)
    return idx


def base_decode(idx):
    bt = []
    for _ in range(4):
        bt.append(idx % 7)
        idx //= 7
    return tuple(bt)


_BASE_NB4 = {}


def base_nb4(bi):
    v = _BASE_NB4.get(bi)
    if v is None:
        bt = base_decode(bi)
        v = tuple(base_encode(tuple((bt[k] + o[k]) % 7 for k in range(4))) for o in OFF4)
        _BASE_NB4[bi] = v
    return v


def pair_setup(pts, a, b):
    """Return cells: list length 2401 of 49-bit fiber masks, and rem: list of
    49-bit masks of fiber points conflicting with any point in the cell."""
    other = [i for i in range(6) if i not in (a, b)]
    cells = [0] * 2401
    for p in pts:
        bt = tuple(p[i] for i in other)
        bi = base_encode(bt)
        fi = p[a] * 7 + p[b]
        cells[bi] |= 1 << fi
    rem = [0] * 2401
    for bi in range(2401):
        m = cells[bi]
        r = 0
        while m:
            lb = m & -m
            f = lb.bit_length() - 1
            m ^= lb
            r |= FIBER_NB_MASK[f]
        rem[bi] = r
    return cells, rem


def candidates_all(cells, rem):
    """For every base cell bi return the candidate fiber mask when only that
    cell is released (boundary = all other cells fixed)."""
    cands = [0] * 2401
    for bi in range(2401):
        forb = 0
        for nb in base_nb4(bi):
            if nb != bi:
                forb |= rem[nb]
        cands[bi] = FULL & ~forb
    return cands
