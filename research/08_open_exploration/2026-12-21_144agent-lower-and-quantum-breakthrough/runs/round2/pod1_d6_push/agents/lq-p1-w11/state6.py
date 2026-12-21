"""Mutable d=6 state with incremental occupancy m, weighted Lovasz field phi,
W=K*K field G, and exact atomic remove/add/relocate operations."""
import itertools

import numpy as np

import common6

N = common6.NGRID
P7 = common6.pow7()
ALL_OFFS = common6.ALL_OFFS
ALL_KW = common6.ALL_KW
D = 6
C1 = common6.C1


def _build_offs5():
    w1 = 2.0 * C1
    w2 = C1 * C1
    vals = [1.0 + 2.0 * w2, w1, w2]
    offs = []
    wts = []
    for v in itertools.product((-2, -1, 0, 1, 2), repeat=D):
        w = 1.0
        for t in v:
            w *= vals[abs(t)]
        offs.append(v)
        wts.append(w)
    return np.asarray(offs, dtype=np.int64), np.asarray(wts, dtype=np.float64)


OFFS5, W5 = _build_offs5()


def box_idx(p):
    return (((np.asarray(p, dtype=np.int64)[None, :] + ALL_OFFS) % 7) * P7[None, :]).sum(axis=1)


def idx5(p):
    return (((np.asarray(p, dtype=np.int64)[None, :] + OFFS5) % 7) * P7[None, :]).sum(axis=1)


class State:
    def __init__(self, pts):
        pts = np.asarray(pts, dtype=np.int64)
        self.pts = pts.copy()
        self.M = len(pts)
        fl = common6.flat_encode(pts)
        self.occ = np.zeros(N, dtype=bool)
        self.occ[fl] = True
        self.flat_to_idx = np.full(N, -1, dtype=np.int32)
        self.flat_to_idx[fl] = np.arange(self.M, dtype=np.int32)
        C, m, phi = common6.reconstruct(pts)
        self.C = C
        self.m = m.astype(np.int32)
        self.phi = phi
        self.G = common6.G_field_from_phi(phi)
        self.F = float(np.dot(phi, phi))

    def copy(self):
        s = State.__new__(State)
        s.pts = self.pts.copy()
        s.M = self.M
        s.occ = self.occ.copy()
        s.flat_to_idx = self.flat_to_idx.copy()
        s.m = self.m.copy()
        s.phi = self.phi.copy()
        s.G = self.G.copy()
        s.F = self.F
        s.C = None
        return s

    def resync(self):
        self.pts = self.pts[:self.M].copy()
        fl = common6.flat_encode(self.pts)
        self.occ[:] = False
        self.occ[fl] = True
        self.flat_to_idx[:] = -1
        self.flat_to_idx[fl] = np.arange(self.M, dtype=np.int32)
        C, m, phi = common6.reconstruct(self.pts)
        self.C = C
        self.m = m.astype(np.int32)
        self.phi = phi
        self.G = common6.G_field_from_phi(phi)
        self.F = float(np.dot(phi, phi))
        return self

    def _add_raw(self, p, new_index=None):
        p = np.asarray(p, dtype=np.int64)
        flat = int((p * P7).sum())
        assert not self.occ[flat], "point already occupied"
        assert int(self.m[flat]) == 0, f"point {p.tolist()} conflicts: m={int(self.m[flat])}"
        if new_index is None:
            new_index = self.M
            if new_index >= len(self.pts):
                self.pts = np.vstack([self.pts, p[None, :]])
            else:
                self.pts[new_index] = p
        else:
            self.pts[new_index] = p
        self.occ[flat] = True
        self.flat_to_idx[flat] = new_index
        bi = box_idx(p)
        self.m[bi] += 1
        self.phi[bi] += ALL_KW
        self.G[idx5(p)] += W5
        self.G[flat] += 0.0  # no-op keeps G writable
        if new_index == self.M:
            self.M += 1
        self.F = float(np.dot(self.phi, self.phi))
        return new_index

    def add_point(self, p):
        return self._add_raw(p, None)

    def remove_point(self, i):
        p = self.pts[i]
        flat = int((p * P7).sum())
        assert self.occ[flat]
        self.occ[flat] = False
        self.flat_to_idx[flat] = -1
        bi = box_idx(p)
        self.m[bi] -= 1
        self.phi[bi] -= ALL_KW
        self.G[idx5(p)] -= W5
        # swap with last
        newM = self.M - 1
        if i != newM:
            last = self.pts[newM].copy()
            self.pts[i] = last
            lastflat = int((last * P7).sum())
            self.flat_to_idx[lastflat] = i
        self.M = newM
        self.F = float(np.dot(self.phi, self.phi))
        return p

    def relocate(self, i, x):
        p = self.pts[i].copy()
        x = np.asarray(x, dtype=np.int64)
        flatp = int((p * P7).sum())
        flatx = int((x * P7).sum())
        assert self.occ[flatp] and not self.occ[flatx]
        # relocation candidate x must be covered only by the point being moved
        assert int(self.m[flatx]) == 1, f"relocation target not uniquely covered: m={int(self.m[flatx])}"
        bi_p = box_idx(p)
        bi_x = box_idx(x)
        self.m[bi_p] -= 1
        self.m[bi_x] += 1
        self.phi[bi_p] -= ALL_KW
        self.phi[bi_x] += ALL_KW
        self.G[idx5(p)] -= W5
        self.G[idx5(x)] += W5
        self.occ[flatp] = False
        self.occ[flatx] = True
        self.flat_to_idx[flatp] = -1
        self.flat_to_idx[flatx] = i
        self.pts[i] = x
        self.F = float(np.dot(self.phi, self.phi))
        return True

    def flat_points(self):
        return common6.flat_encode(self.pts[:self.M])
