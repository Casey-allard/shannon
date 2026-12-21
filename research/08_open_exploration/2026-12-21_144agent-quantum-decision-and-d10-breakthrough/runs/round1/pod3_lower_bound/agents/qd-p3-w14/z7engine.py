"""Core exact incremental packing engine for C_7^{\\boxtimes d} (Z_7^d strong-product graph).

Conventions
-----------
Vertices are integer vectors x in Z_7^d, encoded as idx = sum_j x_j 7^j.
Two distinct vertices conflict (are adjacent) iff their cyclic coordinatewise
differences are all <= 1, i.e. x - y in {-1,0,1}^d mod 7.

`Packing` maintains
    c[v] = |S intersect N[v]|,   N[v] = v + {-1,0,1}^d (closed neighbourhood)
for the current independent set S.  Adding v is legal iff c[v] == 0.
The engine also supports general translation-invariant Cayley graphs on Z_7^m
with an arbitrary symmetric connection set `deltas` (used for quotient /
twisted-boundary searches).
"""
import numpy as np

POW7 = np.array([7 ** i for i in range(16)], dtype=np.int64)


def delta_box(d):
    """All closed-neighbourhood offsets {-1,0,1}^d as an int8 array (3^d, d)."""
    m = np.array([-1, 0, 1], dtype=np.int16)
    grids = np.meshgrid(*([m] * d), indexing="ij")
    return np.stack([g.ravel() for g in grids], axis=1).astype(np.int16)


def coords_all(m):
    """All 7^m coordinate vectors in Z_7^m, shape (7^m, m) int8, ordered by base-7 index."""
    n = 7 ** m
    idx = np.arange(n, dtype=np.int64)
    c = np.empty((n, m), dtype=np.int8)
    for j in range(m):
        c[:, j] = (idx // (7 ** j)) % 7
    return c


class Packing:
    """Incremental independent-set state on a Cayley graph of Z_7^m."""

    def __init__(self, m, deltas=None, conn_mod=True):
        self.m = int(m)
        self.N = 7 ** self.m
        self.base = POW7[: self.m].copy()
        if deltas is None:
            deltas = delta_box(self.m)
        self.deltas = np.asarray(deltas, dtype=np.int16)
        if conn_mod:
            self.deltas = (self.deltas % 7).astype(np.int16)
        self.K = self.deltas.shape[0]
        self.coords = coords_all(self.m)
        self.c = np.zeros(self.N, dtype=np.int16)
        self.occ = np.zeros(self.N, dtype=bool)
        self.pts = np.zeros((0, self.m), dtype=np.int8)
        self.count = 0

    # -- coordinate/index helpers -------------------------------------
    def encode(self, p):
        return int(np.asarray(p, dtype=np.int64) @ self.base)

    def decode(self, idx):
        return self.coords[idx].copy()

    def nbr_idx(self, p):
        """Neighbour indices p + deltas (all in 0..6)."""
        sh = (np.asarray(p, dtype=np.int16)[None, :] + self.deltas) % 7
        return sh @ self.base

    # -- incremental updates ------------------------------------------
    def add_vec(self, p):
        idx = int(np.asarray(p, dtype=np.int64) @ self.base)
        if self.occ[idx]:
            raise ValueError("already present")
        self.c[self.nbr_idx(p)] += 1
        self.occ[idx] = True
        self.pts = np.vstack([self.pts, np.asarray(p, dtype=np.int8)[None, :]])
        self.count += 1
        return idx

    def add_idx(self, idx):
        if self.occ[idx]:
            raise ValueError("already present")
        p = self.coords[idx]
        self.c[self.nbr_idx(p)] += 1
        self.occ[idx] = True
        self.pts = np.vstack([self.pts, p[None, :]])
        self.count += 1
        return idx

    def remove_vec(self, p):
        idx = int(np.asarray(p, dtype=np.int64) @ self.base)
        if not self.occ[idx]:
            raise ValueError("absent")
        self.c[self.nbr_idx(p)] -= 1
        self.occ[idx] = False
        keep = np.any(self.pts != np.asarray(p, dtype=np.int8)[None, :], axis=1)
        self.pts = self.pts[keep]
        self.count -= 1
        return idx

    def remove_idx(self, idx):
        if not self.occ[idx]:
            raise ValueError("absent")
        p = self.coords[idx]
        self.c[self.nbr_idx(p)] -= 1
        self.occ[idx] = False
        keep = np.any(self.pts != p[None, :], axis=1)
        self.pts = self.pts[keep]
        self.count -= 1
        return idx

    def load_points(self, pts):
        pts = np.asarray(pts, dtype=np.int64) % 7
        for p in pts:
            self.add_vec(p.astype(np.int8))
        return self

    # -- exact independent-set check (independent of the verifier) ---
    def conflicts(self, pts=None):
        """Return (ok, list of conflicting pairs).  Vectorised bucketed exact check."""
        if pts is None:
            pts = self.pts.astype(np.int64)
        pts = np.asarray(pts, dtype=np.int64)
        M = len(pts)
        if M <= 1:
            return True, []
        # Bucket by first coordinate, then direct Chebyshev test in remaining coords.
        out = []
        for a in range(7):
            ia = np.flatnonzero(pts[:, 0] == a)
            for b in ((a - 1) % 7, a, (a + 1) % 7):
                ib = np.flatnonzero(pts[:, 0] == b)
                if len(ia) == 0 or len(ib) == 0:
                    continue
                A = pts[ia]
                Bv = pts[ib]
                # blockwise compare rows of A vs Bv
                for s in range(0, len(ia), 256):
                    Aa = A[s:s + 256]
                    diff = np.abs(Aa[:, None, :] - Bv[None, :, :])
                    diff = np.minimum(diff, 7 - diff)
                    near = np.all(diff <= 1, axis=2)
                    # exclude self pairs
                    ii = ia[s:s + 256][:, None]
                    jj = ib[None, :]
                    near &= ii != jj
                    if near.any():
                        u, v = np.nonzero(near)
                        for x, y in zip(u, v):
                            out.append((int(ii[x, 0]), int(jj[0, y])))
        return (len(out) == 0), out

    # -- copy ----------------------------------------------------------
    def copy(self):
        q = Packing.__new__(Packing)
        q.m = self.m
        q.N = self.N
        q.base = self.base
        q.deltas = self.deltas
        q.K = self.K
        q.coords = self.coords
        q.c = self.c.copy()
        q.occ = self.occ.copy()
        q.pts = self.pts.copy()
        q.count = self.count
        return q


# ----------------------------------------------------------------------
# Greedy / LNS drivers
# ----------------------------------------------------------------------

def greedy_from_order(pk, order):
    """Add vertices in `order` whenever legal.  Returns number added."""
    c = pk.c
    occ = pk.occ
    added = 0
    for i in order:
        i = int(i)
        if not occ[i] and c[i] == 0:
            pk.add_idx(i)
            added += 1
    return added


def greedy_from_scratch(m, deltas=None, rng=None, weights=None, coords=None):
    """Randomised greedy independent set on the (quotient) Cayley graph."""
    pk = Packing(m, deltas)
    N = pk.N
    if rng is None:
        rng = np.random.default_rng(0)
    if weights is not None:
        # perturb weights to break ties
        w = weights + rng.normal(0.0, 1e-9, size=N)
        order = np.argsort(-w)
    else:
        order = rng.permutation(N)
    greedy_from_order(pk, order)
    return pk


def refill_free(pk, candidate_idx, rng, weights=None):
    """Greedily add legal vertices from candidate_idx in randomised/weighted order."""
    candidate_idx = np.asarray(candidate_idx, dtype=np.int64)
    if len(candidate_idx) == 0:
        return 0
    cand = candidate_idx[(~pk.occ[candidate_idx]) & (pk.c[candidate_idx] == 0)]
    if len(cand) == 0:
        return 0
    if weights is not None:
        w = weights[cand] + rng.normal(0.0, 1e-9, size=len(cand))
        cand = cand[np.argsort(-w)]
    else:
        rng.shuffle(cand)
    c = pk.c
    occ = pk.occ
    added = 0
    for i in cand:
        i = int(i)
        if not occ[i] and c[i] == 0:
            pk.add_idx(i)
            added += 1
    return added


def local_removal_candidates(pk, removed_pts):
    """Union of closed-neighbourhood indices of removed points."""
    if len(removed_pts) == 0:
        return np.zeros(0, dtype=np.int64)
    blocks = [(np.asarray(p, dtype=np.int16)[None, :] + pk.deltas) % 7 for p in removed_pts]
    arr = np.concatenate(blocks, axis=0) @ pk.base
    return np.unique(arr)


def lns_step(pk, rng, k=8, mode="randk", weights=None, sideways=True):
    """One ruin-and-recreate step on `pk` in place.

    Returns (old_count, new_count).  If the new count is smaller than the old one
    (or equal when sideways=False) the step is rolled back exactly.
    """
    M = pk.count
    if M == 0:
        return 0, 0
    old_pts = pk.pts.astype(np.int64)
    if mode == "randk":
        sel = rng.choice(M, size=min(k, M), replace=False)
    elif mode == "ball":
        # remove points within cyclic Chebyshev radius r of a random centre
        centre = rng.integers(0, 7, size=pk.m)
        r = k
        diff = np.abs(old_pts - centre[None, :])
        diff = np.minimum(diff, 7 - diff)
        mask = np.all(diff <= r, axis=1)
        sel = np.flatnonzero(mask)
        if len(sel) == 0:
            sel = np.array([int(rng.integers(0, M))])
    elif mode == "blocker":
        # pick a random target vertex, remove all blockers, plus extra random points
        tgt = rng.integers(0, pk.N)
        in_nb = pk.occ[pk.nbr_idx(pk.coords[tgt])]
        block_idx = pk.nbr_idx(pk.coords[tgt])[in_nb]
        sel_idx = set(int(z) for z in block_idx)
        extra = rng.choice(M, size=min(k, M), replace=False)
        # map extra positions to their vertex indices
        for e in extra:
            sel_idx.add(pk.encode(old_pts[e]))
        sel = np.array([i for i, p in enumerate(old_pts) if pk.encode(p) in sel_idx], dtype=int)
        if len(sel) == 0:
            sel = np.array([int(rng.integers(0, M))])
    else:
        raise ValueError(mode)
    removed_pts = old_pts[sel]
    # remove
    for p in removed_pts:
        pk.remove_vec(p.astype(np.int8))
    cand = local_removal_candidates(pk, removed_pts)
    added = refill_free(pk, cand, rng, weights=weights)
    new_count = pk.count
    if new_count < len(old_pts) or (new_count == len(old_pts) and not sideways):
        # rollback: remove newly added points (everything not in kept old points)
        kept_ids = set(pk.encode(p) for p in old_pts[~np.isin(np.arange(M), sel)])
        new_ids = [pk.encode(p) for p in pk.pts.astype(np.int64)]
        for v in new_ids:
            if v not in kept_ids:
                pk.remove_idx(v)
        for p in removed_pts:
            pk.add_vec(p.astype(np.int8))
        return len(old_pts), pk.count
    return len(old_pts), new_count


def lns_run(pk, rng, iters, k_schedule=(4, 8, 16, 32, 64), mode_schedule=("randk",),
            weights=None, sideways=True, verbose=False, callback=None):
    """Run `iters` LNS steps with a cyclic schedule.  Returns best Packing copy."""
    best = pk.copy()
    hist = []
    for it in range(iters):
        k = k_schedule[it % len(k_schedule)]
        mode = mode_schedule[(it // len(k_schedule)) % len(mode_schedule)]
        old, new = lns_step(pk, rng, k=int(k), mode=mode, weights=weights, sideways=sideways)
        if pk.count > best.count:
            best = pk.copy()
            if verbose:
                print(f"[lns] it={it} mode={mode} k={k} {old}->{new} NEW BEST {pk.count}", flush=True)
        if callback is not None:
            callback(it, pk, old, new)
    return best, pk


def repair(pk, rng, weights=None, max_rounds=50):
    """Exact repair: repeatedly remove one endpoint of every conflicting pair,
    then refill legal candidates.  Returns final Packing (guaranteed independent)."""
    for _ in range(max_rounds):
        ok, pairs = pk.conflicts()
        if ok:
            break
        # remove a random endpoint of each conflict (deduplicated)
        rm = set()
        for (i, j) in pairs:
            rm.add(int(i) if rng.random() < 0.5 else int(j))
        for i in rm:
            if pk.occ[i]:
                pk.remove_idx(i)
        cand = np.arange(pk.N)
        refill_free(pk, cand, rng, weights=weights)
    ok, pairs = pk.conflicts()
    return pk, ok


def encode_points_json(pts):
    return [[int(x) for x in row] for row in pts]
