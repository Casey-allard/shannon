"""Fast occupancy / forbidden-count engine for Z_7^7 independent-set LNS.

All arithmetic is exact integer numpy. cover[v] = number of code points in the
closed box v + {-1,0,1}^7 (mod 7). Free vertices are exactly cover == 0.
"""
import numpy as np

D = 7
N = 7 ** D
STRIDE = np.array([7 ** j for j in range(D)], dtype=np.int64)

# digit table: DIGITS[x, j] = coordinate j of flat index x (little-endian base 7)
_ar = np.arange(N, dtype=np.int64)
DIGITS = np.empty((N, D), dtype=np.int8)
_q = _ar.copy()
for _j in range(D):
    DIGITS[:, _j] = _q % 7
    _q //= 7

_OFF = np.array(np.meshgrid(*([[-1, 0, 1]] * D), indexing="ij")).reshape(D, -1).T.astype(np.int8)
OFFSETS = _OFF


def flat_of(coords):
    c = np.asarray(coords, dtype=np.int64)
    return (c * STRIDE).sum(axis=-1)


def coords_of(flat_idx):
    return DIGITS[np.asarray(flat_idx, dtype=np.int64)]


def box_slices(digs):
    """slices for reshape((7,)*7) C-order (coord 6 is axis 0)."""
    return [[(int(digs[j]) + t) % 7 for t in (-1, 0, 1)] for j in range(D - 1, -1, -1)]


def box_flat(digs):
    """2187 flat indices of the closed box around digs."""
    out = np.zeros(len(OFFSETS), dtype=np.int64)
    for j in range(D):
        out += ((int(digs[j]) + OFFSETS[:, j].astype(np.int64)) % 7) * (7 ** j)
    return out


def cover_from_points(flat_idx):
    occ = np.zeros(N, dtype=np.int16)
    occ[flat_idx] = 1
    arr = occ.reshape((7,) * D)
    for ax in range(D):
        arr = arr + np.roll(arr, 1, axis=ax) + np.roll(arr, -1, axis=ax)
    return arr.reshape(-1).astype(np.int16)


class State:
    def __init__(self, pts_flat):
        self.cover = cover_from_points(np.asarray(pts_flat, dtype=np.int64))
        self.occ = np.zeros(N, dtype=bool)
        self.occ[np.asarray(pts_flat, dtype=np.int64)] = True
        self.M = int(self.occ.sum())

    def add(self, x):
        digs = DIGITS[x]
        sl = box_slices(digs)
        self.cover.reshape((7,) * D)[np.ix_(*sl)] += 1
        self.occ[x] = True
        self.M += 1

    def remove(self, x):
        digs = DIGITS[x]
        sl = box_slices(digs)
        self.cover.reshape((7,) * D)[np.ix_(*sl)] -= 1
        self.occ[x] = False
        self.M -= 1

    def free(self):
        return np.nonzero(self.cover == 0)[0]

    def profile(self):
        u, c = np.unique(self.cover, return_counts=True)
        return {int(a): int(b) for a, b in zip(u, c)}

    def points(self):
        return np.nonzero(self.occ)[0]


def greedy_pack(state, F, rng, blocked=None, order=None):
    """Randomised greedy independent set inside free-vertex array F.

    Does not mutate state. Returns list of chosen flat indices.
    """
    if blocked is None:
        blocked = (state.cover != 0).copy()
    else:
        blocked = blocked.copy()
    bview = blocked.reshape((7,) * D)
    if order is None:
        order = rng.permutation(F)
    chosen = []
    for xx in order:
        x = int(xx)
        if not blocked[x]:
            chosen.append(x)
            digs = DIGITS[x]
            sl = box_slices(digs)
            bview[np.ix_(*sl)] = True
    return chosen


def greedy_many(state, F, rng, tries=10):
    best = []
    for _ in range(tries):
        ch = greedy_pack(state, F, rng)
        if len(ch) > len(best):
            best = ch
    return best
