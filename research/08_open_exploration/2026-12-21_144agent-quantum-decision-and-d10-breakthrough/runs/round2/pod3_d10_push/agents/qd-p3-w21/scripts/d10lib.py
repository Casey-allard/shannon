"""Exact 5+5 coset/fiber representation for Z7^10 independent sets (qd-p3-w21 R2)."""
from __future__ import annotations
import json, itertools, time
from pathlib import Path
import numpy as np

POW5 = 7 ** np.arange(4, -1, -1, dtype=np.int64)
N5CELLS = 7 ** 5  # 16807

def coord_to_key(coords5: np.ndarray) -> np.ndarray:
    return (coords5.astype(np.int64) * POW5).sum(axis=1)

def key_to_coords(keys: np.ndarray) -> np.ndarray:
    k = keys.astype(np.int64).copy()
    out = np.empty((len(k), 5), dtype=np.int8)
    for i in range(4, -1, -1):
        out[:, i] = k % 7
        k //= 7
    return out

def build_nb5():
    """NB5[key, :] = all 243 base7 keys within cyclic L_inf <=1 of key."""
    grid = np.indices((7,5))  # wrong order; build coords explicitly
    keys = np.arange(N5CELLS, dtype=np.int64)
    coords = key_to_coords(keys).astype(np.int64)
    offs = np.array(list(itertools.product((-1,0,1), repeat=5)), dtype=np.int8)
    # shape (243, 16807, 5) too big 4M*5 int8=20MB fine
    nb = ((coords[None, :, :] + offs[:, None, :]) % 7)
    nb_keys = (nb.astype(np.int64) * POW5[None, None, :]).sum(axis=2).astype(np.uint16)
    return np.ascontiguousarray(nb_keys.T)  # (16807,243)

class Fibers:
    def __init__(self, points, nb5=None, build_matrices=True):
        pts = np.asarray(points, dtype=np.int16)
        assert pts.ndim == 2 and pts.shape[1] == 10
        self.pts = pts
        self.M = len(pts)
        self.pref = coord_to_key(pts[:, :5])
        self.suff = coord_to_key(pts[:, 5:])
        self.NB5 = nb5 if nb5 is not None else build_nb5()
        # group fibers
        order = np.argsort(self.pref, kind='stable')
        self.pref_sorted = self.pref[order]
        self.suff_sorted = self.suff[order]
        up, start, counts = np.unique(self.pref_sorted, return_index=True, return_counts=True)
        self.prefixes = up.astype(np.int32)
        self.counts = counts
        self.fiber_ys = [self.suff_sorted[start[i]:start[i]+counts[i]].astype(np.int32) for i in range(len(up))]
        self.nrows = len(up)
        # row_of_prefix: -1 if empty
        if build_matrices:
            self.row_of_prefix = np.full(N5CELLS, -1, dtype=np.int32)
            self.row_of_prefix[self.prefixes] = np.arange(self.nrows, dtype=np.int32)
            self.pref_row = self.row_of_prefix[self.prefixes]
            # DIL[row, y] = 1 iff some point in fiber row is within L_inf<=1 of y
            dil = np.zeros((self.nrows, N5CELLS), dtype=bool)
            for r in range(self.nrows):
                ys = self.fiber_ys[r]
                dil[r, self.NB5[ys].reshape(-1)] = True
            self.dil = dil
            # neighbor row ids for every prefix x (all occupied rows whose prefix is in N5(x))
            # build CSR: for each row prefix p, it is a neighbor of all x in NB5[p]
            lists = [[] for _ in range(N5CELLS)]
            for r, p in enumerate(self.prefixes):
                for x in self.NB5[int(p)]:
                    lists[int(x)].append(r)
            self.nbr_rows = [np.array(l, dtype=np.int32) for l in lists]
            # prefix adjacency membership bool for pairs of occupied rows? optional
    def exact_independent(self, verbose=False):
        """Independent iff intra-fiber independent and cross-fiber dilated masks disjoint."""
        if not hasattr(self, 'dil'):
            raise RuntimeError("matrices not built")
        ok = True
        # intra-fiber check via pairwise on sorted suffix arrays (exact cyclic distance)
        for r in range(self.nrows):
            ys = self.fiber_ys[r]
            if len(ys) <= 1: continue
            coords = key_to_coords(ys).astype(np.int16)
            for i in range(len(ys)-1):
                d = np.abs(coords[i+1:] - coords[i]); d = np.minimum(d, 7-d)
                if bool((d <= 1).all(axis=1).any()):
                    ok = False
                    if verbose: print("intra conflict row", r)
                    break
            if not ok: break
        if ok:
            # cross-fiber: for each row x, no point y in Y_x lies in DIL of other rows x' in N5(x)
            for r in range(self.nrows):
                x = int(self.prefixes[r])
                rows = self.nbr_rows[x]
                others = rows[rows != r]
                if len(others) == 0: continue
                u = self.dil[others].any(axis=0)
                if bool(u[self.fiber_ys[r]].any()):
                    ok = False
                    if verbose: print("cross conflict row", r, int(x))
                    break
        return ok
    def allowed_by_coset(self):
        """For each occupied coset row, compute allowed mask relative to other rows
        (16807 bools = union of DIL others). Returns dict/list union_masks + sizes."""
        allow = []
        sizes = []
        for r in range(self.nrows):
            x = int(self.prefixes[r])
            rows = self.nbr_rows[x]
            others = rows[rows != r]
            if len(others):
                u = self.dil[others].any(axis=0)
            else:
                u = np.zeros(N5CELLS, dtype=bool)
            allow.append(~u)
            sizes.append(int((~u).sum()))
        return allow, np.array(sizes)
    def histogram(self):
        u, c = np.unique(self.counts, return_counts=True)
        return {int(a): int(b) for a, b in zip(u, c)}

def load_witness(path):
    obj = json.loads(Path(path).read_text())
    return np.array(obj['points'], dtype=np.int16), obj

if __name__ == '__main__':
    import sys
    path = sys.argv[1] if len(sys.argv) > 1 else None
    if path:
        t0=time.time(); pts,obj=load_witness(path)
        nb=build_nb5(); print("nb built",time.time()-t0)
        fb=Fibers(pts,nb); print("Fibers built",time.time()-t0,"nrows",fb.nrows,"hist",fb.histogram())
        print("exact independent:",fb.exact_independent(verbose=True),"time",time.time()-t0)
        al,sizes=fb.allowed_by_cosets() if False else fb.allowed_by_coset()
        u,c=np.unique(sizes,return_counts=True)
        print("allowed sizes hist:",{int(a):int(b) for a,b in zip(u,c)})
        # compare pairs (fiber size, allowed size)
        from collections import Counter
        print("pair hist:",Counter(zip(fb.counts.tolist(),sizes.tolist())))
