#!/usr/bin/env python3
"""Incremental Lovasz-field engine for swaps / augmenting-set checks.

All flat indices use big-endian base-7 flattening:  flat(c) = sum_j c_j 7^{d-1-j}.
The field is Phi_I = sum_{y in I} c1^{wt(x-y)} on {-1,0,1}^d boxes and
bare(x) = #{y in I : x-y in {-1,0,1}^d}.  Both are maintained incrementally
under point removals/insertions.
"""
from __future__ import annotations

import itertools
import math

import numpy as np

import lovasz_field as lf

C1 = lf.DEFAULT_C1


def flat_from_coords(coords, d):
    coords = np.asarray(coords, dtype=np.int64)
    flat = np.zeros(coords.shape[:-1], dtype=np.int64)
    for j in range(d):
        flat = flat * 7 + coords[..., j]
    return flat


def coords_from_flat(flat, d):
    flat = np.asarray(flat, dtype=np.int64)
    out = np.empty(flat.shape + (d,), dtype=np.int64)
    x = flat.copy()
    for j in range(d - 1, -1, -1):
        out[..., j] = x % 7
        x //= 7
    return out


def points_conflict(a, b, d):
    """True iff cyclic Chebyshev distance <= 1 in every coordinate."""
    diff = (np.asarray(a) - np.asarray(b)) % 7
    return bool(np.all((diff == 0) | (diff == 1) | (diff == 6)))


def compatible_pairs_mask(coords):
    """Boolean matrix C[i,j] = True iff points i,j are NON-conflicting."""
    coords = np.asarray(coords)
    m = len(coords)
    out = np.zeros((m, m), dtype=bool)
    for i in range(m):
        diff = (coords[i] - coords) % 7
        bad = np.all((diff == 0) | (diff == 1) | (diff == 6), axis=1)
        out[i] = ~bad
    return out


class Engine:
    def __init__(self, points, d):
        self.d = int(d)
        self.N = 7 ** self.d
        self.points = np.asarray(points, dtype=np.int64).copy()
        self.M = len(self.points)
        assert self.points.shape == (self.M, self.d)
        self.offs, self.wt, self.w = lf.offsets_and_weights(self.d)
        self.powers = np.array([C1 ** k for k in range(self.d + 1)])
        self.theta = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
        self.mu = self.M / (self.theta ** self.d)
        counts, _, _ = lf.shell_counts(self.points, self.d)
        self.phi = (counts * self.powers[:, None]).sum(axis=0).astype(np.float64)
        self.bare = counts.sum(axis=0).astype(np.int32)
        self.point_id = np.full(self.N, -1, dtype=np.int32)
        self.point_id[self.flat_pts()] = np.arange(self.M, dtype=np.int32)
        self.n_cells = 3 ** self.d
        # variance identity check
        self.var = float(np.sum((self.phi - self.mu) ** 2) / self.N)

    # ---------- flat / box helpers ----------
    def flat_pts(self):
        return flat_from_coords(self.points, self.d)

    def box_flat(self, coords):
        """Box flat indices around one or many coords: shape (...,3^d)."""
        coords = np.asarray(coords, dtype=np.int64)
        idx = (coords[..., None, :] + self.offs) % 7
        flat = np.zeros(idx.shape[:-1], dtype=np.int64)
        for j in range(self.d):
            flat = flat * 7 + idx[..., j]
        return flat

    def neighbors_of_sites(self, sites_flat, chunk=2048):
        """Yield (site_flat_array, neighbor_flat_array shape (C,3^d))."""
        sites_flat = np.asarray(sites_flat, dtype=np.int64)
        for s in range(0, len(sites_flat), chunk):
            part = sites_flat[s:s + chunk]
            coords = coords_from_flat(part, self.d)
            nbr = self.box_flat(coords)
            yield part, nbr

    # ---------- incremental field update ----------
    def add_points(self, coords, sign):
        coords = np.asarray(coords, dtype=np.int64)
        if len(coords) == 0:
            return
        box = self.box_flat(coords)               # (K,3^d)
        bflat = box.ravel()
        wval = np.tile(self.w, len(coords))
        np.add.at(self.phi, bflat, sign * wval)
        np.add.at(self.bare, bflat, sign * np.ones(len(bflat), dtype=np.int32))

    def apply_changes(self, remove_idx, add_coords):
        """Remove point indices and add new integer coordinates (all at once)."""
        remove_idx = list(remove_idx)
        if remove_idx:
            self.add_points(self.points[remove_idx], -1.0)
        if len(add_coords):
            add_coords = np.asarray(add_coords, dtype=np.int64)
            self.add_points(add_coords, +1.0)
        keep = np.ones(self.M, dtype=bool)
        if remove_idx:
            keep[remove_idx] = False
        self.points = np.vstack([self.points[keep], np.asarray(add_coords, dtype=np.int64).reshape(-1, self.d)])
        self.M = len(self.points)
        self.point_id[:] = -1
        self.point_id[self.flat_pts()] = np.arange(self.M, dtype=np.int32)
        self.mu = self.M / (self.theta ** self.d)
        self.var = float(np.sum((self.phi - self.mu) ** 2) / self.N)

    # ---------- candidate enumeration ----------
    def exclusive_sites(self):
        """Sites x (not in I) with bare(x)=1 -> unique conflict point id array.

        Returns (xs_flat, conflict_pid).
        """
        sites = np.flatnonzero((self.bare == 1) & (self.point_id < 0))
        if len(sites) == 0:
            return sites, np.zeros(0, dtype=np.int32)
        out_pid = []
        for part, nbr in self.neighbors_of_sites(sites):
            pids = self.point_id[nbr]
            # each row has exactly one hit (=1); max gives it
            out_pid.append(pids.max(axis=1))
        pids = np.concatenate(out_pid).astype(np.int32)
        return sites, pids

    def conflict_sets_for_low_bare(self, rmax):
        """For sites with 1<=bare<=rmax and not in I, return (site, tuple conflict ids)."""
        sites = np.flatnonzero((self.bare >= 1) & (self.bare <= rmax) & (self.point_id < 0))
        rows = []
        for part, nbr in self.neighbors_of_sites(sites):
            pids = np.sort(self.point_id[nbr], axis=1)      # -1 first, then sorted ids
            c = (pids >= 0).sum(axis=1)
            for k, (site, cc, row) in enumerate(zip(part, c, pids)):
                if cc == 0:
                    continue
                rows.append((int(site), tuple(int(v) for v in row[-cc:])))
        return rows

    def delta_var_move(self, y_idx, x_flat, box_y=None):
        """Delta Var for replacing point y_idx by site x_flat. Returns (dvar, dsumsq)."""
        if box_y is None:
            by = self.box_flat(self.points[y_idx])
        else:
            by = box_y
        bx = self.box_flat(coords_from_flat(np.array([x_flat]), self.d))[0]
        S = np.union1d(by, bx)
        dloc = np.zeros(len(S), dtype=np.float64)
        dloc[np.searchsorted(S, by)] -= self.w
        dloc[np.searchsorted(S, bx)] += self.w
        old = self.phi[S] - self.mu
        new = old + dloc
        dsumsq = float(np.sum(new * new) - np.sum(old * old))
        return dsumsq / self.N, dsumsq

    def void_delta_move(self, y_idx, x_flat, threshold=0.7, box_y=None, mode="count_lt"):
        """Delta of void-related objectives for replacing y by x (only changed cells)."""
        if box_y is None:
            by = self.box_flat(self.points[y_idx])
        else:
            by = box_y
        bx = self.box_flat(coords_from_flat(np.array([x_flat]), self.d))[0]
        S = np.union1d(by, bx)
        dloc = np.zeros(len(S), dtype=np.float64)
        dloc[np.searchsorted(S, by)] -= self.w
        dloc[np.searchsorted(S, bx)] += self.w
        old = self.phi[S]
        new = old + dloc
        if mode == "count_lt":
            delta = int(np.sum(new < threshold) - np.sum(old < threshold))
        elif mode == "min":
            # change in global minimum is awkward; return -min(new) proxy only
            delta = float(np.min(new) - np.min(old))
        else:
            raise ValueError(mode)
        return delta


def find_augmenting(engine, max_r=2, verbose=False):
    """Search for minimal augmenting sets R (size r) -> S (size r+1), r<=max_r.

    Returns list of dicts {r, R: [point indices], S_coords: [[...]], S_flat:[...]}
    (first found per r) and search statistics.
    """
    d = engine.d
    rows = engine.conflict_sets_for_low_bare(max_r)
    singles = {}
    pairs = {}
    triples = {}
    for site, key in rows:
        if len(key) == 1:
            singles.setdefault(key[0], []).append(site)
        elif len(key) == 2:
            pairs.setdefault(key, []).append(site)
        elif len(key) == 3:
            triples.setdefault(key, []).append(site)
    stats = {"r1_candidates": sum(len(v) for v in singles.values()),
             "r2_candidates": sum(len(v) for v in pairs.values()),
             "r3_candidates": sum(len(v) for v in triples.values()),
             "singles_points": len(singles), "pair_keys": len(pairs), "triple_keys": len(triples)}
    found = []

    def coords_of(sites):
        return coords_from_flat(np.asarray(sites, dtype=np.int64), d)

    def clique_check(pool, need):
        """pool: list of flat sites; need: clique size. Return list of flat sites or None."""
        pool = sorted(set(int(s) for s in pool))
        if len(pool) < need:
            return None
        coords = coords_of(pool)
        comp = compatible_pairs_mask(coords)
        # simple recursive clique search (small pools)
        def rec(start, chosen):
            if len(chosen) == need:
                return list(chosen)
            for i in range(start, len(pool)):
                if all(comp[i, j] for j in chosen):
                    chosen.append(i)
                    res = rec(i + 1, chosen)
                    if res is not None:
                        return res
                    chosen.pop()
            return None
        idx = rec(0, [])
        if idx is None:
            return None
        return [pool[i] for i in idx]

    # r=1
    if max_r >= 1:
        for y, pool in singles.items():
            if len(pool) >= 2:
                got = clique_check(pool, 2)
                if got is not None:
                    found.append({"r": 1, "R": [int(y)], "S_flat": [int(g) for g in got],
                                  "S_coords": coords_of(got).tolist()})
                    break

    # r=2: pools from exact pair keys and from unions of two single keys
    if max_r >= 2:
        tried = 0
        # (a) R = key of some c=2 candidate
        for R, plist in pairs.items():
            y1, y2 = R
            pool = list(plist) + singles.get(y1, []) + singles.get(y2, [])
            if len(pool) >= 3:
                tried += 1
                got = clique_check(pool, 3)
                if got is not None:
                    found.append({"r": 2, "R": [int(y1), int(y2)], "S_flat": [int(g) for g in got],
                                  "S_coords": coords_of(got).tolist()})
                    break
        if not any(f["r"] == 2 for f in found):
            # (b) R = union of two singleton keys
            active = sorted(y for y, v in singles.items() if len(v) >= 1)
            done = False
            for y1, y2 in itertools.combinations(active, 2):
                pool = singles[y1] + singles[y2]
                if len(pool) < 3:
                    continue
                tried += 1
                got = clique_check(pool, 3)
                if got is not None:
                    found.append({"r": 2, "R": [int(y1), int(y2)],
                                  "S_flat": [int(g) for g in got],
                                  "S_coords": coords_of(got).tolist()})
                    done = True
                    break
            if verbose:
                print("r=2 pools tried:", tried, "found", done)
        stats["r2_pools_tried"] = tried

    # r=3: pools from exact triple keys (plus contained single/pair keys) -- bounded
    if max_r >= 3:
        tried = 0
        for R, plist in triples.items():
            y1, y2, y3 = R
            pool = list(plist) + singles.get(y1, []) + singles.get(y2, []) + singles.get(y3, [])
            pool += pairs.get((y1, y2), []) + pairs.get((y1, y3), []) + pairs.get((y2, y3), [])
            if len(pool) >= 4:
                tried += 1
                got = clique_check(pool, 4)
                if got is not None:
                    found.append({"r": 3, "R": [int(y1), int(y2), int(y3)],
                                  "S_flat": [int(g) for g in got],
                                  "S_coords": coords_of(got).tolist()})
                    break
        stats["r3_pools_tried"] = tried
    stats["found"] = len(found)
    return found, stats
