#!/usr/bin/env python3
"""Orbit-level moment space and sum-rule / zero-product rank for D<=4 (exploration)."""
import sys, time
from itertools import product
import numpy as np

N = 7
NVERT = 49
D4 = [(s1, s2, sw) for s1 in (1, -1) for s2 in (1, -1) for sw in (0, 1)]
VEC = [(a, b) for a in range(N) for b in range(N)]


def act_vec(g, v):
    s1, s2, sw = g
    a, b = v
    if sw:
        return ((s2 * b) % N, (s1 * a) % N)
    return ((s1 * a) % N, (s2 * b) % N)


def canon_key(tup):
    """canonical key of Aut-orbit of ordered k-tuple: translate tup[0] -> 0, then D4 min."""
    if len(tup) == 1:
        return ()
    v0 = tup[0]
    diffs = [((v[0] - v0[0]) % N, (v[1] - v0[1]) % N) for v in tup[1:]]
    best = None
    for g in D4:
        cand = tuple(act_vec(g, d) for d in diffs)
        if best is None or cand < best:
            best = cand
    return best


def build_vertex_orbits(k):
    if k == 1:
        return {(): 0}, [((0, 0),)]
    keys = set()
    for ds in product(VEC, repeat=k - 1):
        tup = ((0, 0),) + ds
        keys.add(canon_key(tup))
    keys = sorted(keys)
    idmap = {c: i for i, c in enumerate(keys)}
    reps = [((0, 0),) + c for c in keys]
    return idmap, reps


def confusable(u, v):
    dx = (u[0] - v[0]) % N
    dy = (u[1] - v[1]) % N
    dx = min(dx, N - dx)
    dy = min(dy, N - dy)
    return max(dx, dy) <= 1


def set_partitions(k):
    out = []
    def rec(pos, cur, mx):
        if pos == k:
            out.append(tuple(cur)); return
        for val in range(mx + 2):
            cur.append(val); rec(pos + 1, cur, max(mx, val)); cur.pop()
    rec(0, [], -1)
    return out


def canon_pattern(p):
    mp = {}; out = []
    for v in p:
        if v not in mp:
            mp[v] = len(mp)
        out.append(mp[v])
    return tuple(out)


def rotate_seq(t, r):
    return t[r:] + t[:r]


class OrbitSpace:
    def __init__(self, k, m):
        self.k = k; self.m = m
        self.idmap, self.reps = build_vertex_orbits(k)
        self.V = len(self.reps)
        allp = set_partitions(k)
        self.pats = [p for p in allp if max(p) + 1 <= m]
        self.pidx = {p: i for i, p in enumerate(self.pats)}
        self.P = len(self.pats)
        self.nstates = self.P * self.V
        # rotation maps
        self.rot_v = []
        self.rot_p = []
        for r in range(1, k):
            rv = []
            for tup in self.reps:
                rt = rotate_seq(tup, r)
                rv.append(self.idmap[canon_key(rt)])
            self.rot_v.append(rv)
            rp = []
            for p in self.pats:
                rp.append(self.pidx[canon_pattern(rotate_seq(p, r))])
            self.rot_p.append(rp)
        # union-find under rotation
        parent = list(range(self.nstates))
        def find(x):
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x
        def union(a, b):
            ra, rb = find(a), find(b)
            if ra != rb:
                parent[rb] = ra
        V = self.V
        # state index = pi*V + vi
        for pi in range(self.P):
            for vi in range(V):
                s = pi * V + vi
                for r in range(k - 1):
                    t = self.rot_p[r][pi] * V + self.rot_v[r][vi]
                    union(s, t)
        # killed flag per ordered state
        killed = np.zeros(self.nstates, dtype=bool)
        for pi, p in enumerate(self.pats):
            for vi, tup in enumerate(self.reps):
                bad = False
                for pos in range(k):
                    q = (pos + 1) % k
                    if p[pos] != p[q] and confusable(tup[pos], tup[q]):
                        bad = True; break
                killed[pi * V + vi] = bad
        roots = {}
        slot_of_root = {}
        for s in range(self.nstates):
            r = find(s)
            if r not in roots:
                roots[r] = []
            roots[r].append(s)
        self.roots = roots
        self.root_of = [find(s) for s in range(self.nstates)]
        self.slot_of_root = {}
        self.slot_state = {}
        # survivor necklace slots
        surv_roots = []
        for r, members in roots.items():
            ks = [killed[s] for s in members]
            if any(ks) and not all(ks):
                raise RuntimeError("kill not rotation invariant")
            if not any(ks):
                surv_roots.append(r)
        # deterministic order by min member
        surv_roots.sort(key=lambda r: min(roots[r]))
        for i, r in enumerate(surv_roots):
            self.slot_of_root[r] = i
        self.nslots = len(surv_roots)
        self.surv_roots = surv_roots
        # deletion vid: delete position 0 from representative tuple
        if k >= 2:
            idmap_del, reps_del = build_vertex_orbits(k - 1)
            self.del_vid = []
            for tup in self.reps:
                dt = rotate_seq(tup, 1)[:-1]  # positions 1..k-1 (remove position0)
                self.del_vid.append(idmap_del[canon_key(dt)])
            self.del_idmap = idmap_del
            self.del_reps = reps_del
        # replacement vid table: rep tuple (0,d2,...) with slot0 replaced by u
        self.repl_vid = np.zeros((self.V, NVERT), dtype=np.int32)
        for vi, tup in enumerate(self.reps):
            others = tup[1:]
            for ui, u in enumerate(VEC):
                nt = (u,) + others
                self.repl_vid[vi, ui] = self.idmap[canon_key(nt)]

    def state(self, pi, vi):
        return pi * self.V + vi

    def slot_of_ordered(self, pi, vi):
        r = self.root_of[pi * self.V + vi]
        return self.slot_of_root.get(r, None)


def build_convention_A_rows(m, maxk=4, verbose=True):
    """Return per-degree list of (k, dict cols->coef) relation rows and the OrbitSpaces."""
    spaces = {k: OrbitSpace(k, m) for k in range(1, maxk + 1)}
    const_slot = 0  # global constant column
    rows_by_k = {k: [] for k in range(1, maxk + 1)}
    # column offsets per degree
    off = {}
    o = 1
    for k in range(1, maxk + 1):
        off[k] = o
        o += spaces[k].nslots
    for k in range(1, maxk + 1):
        sp = spaces[k]
        V = sp.V
        for pi, pat in enumerate(sp.pats):
            for vi in range(V):
                row = {}
                # replacements
                for uidx in range(NVERT):
                    nvi = int(sp.repl_vid[vi, uidx])
                    slot = sp.slot_of_ordered(pi, nvi)
                    if slot is not None:
                        col = off[k] + slot
                        row[col] = row.get(col, 0) + 1
                # deletion
                delpat = canon_pattern(rotate_seq(pat, 1)[:-1]) if k >= 2 else ()
                if k == 1:
                    row[const_slot] = row.get(const_slot, 0) - 1
                else:
                    spd = spaces[k - 1]
                    dpi = spd.pidx[delpat]
                    dvi = sp.del_vid[vi]
                    slot = spd.slot_of_ordered(dpi, dvi)
                    if slot is not None:
                        col = off[k - 1] + slot
                        row[col] = row.get(col, 0) - 1
                if row:
                    rows_by_k[k].append(row)
        if verbose:
            print(f"  conv A k={k}: rooted states {sp.P*V}, rows(nonzero) {len(rows_by_k[k])}", flush=True)
    return spaces, rows_by_k, off


def build_convention_B_rows(m, maxk=4, verbose=True):
    """Message-independence of sum over vertices; relations stay within degree k."""
    spaces = {k: OrbitSpace(k, m) for k in range(1, maxk + 1)}
    rows_by_k = {k: [] for k in range(1, maxk + 1)}
    off = {}
    o = 1
    for k in range(1, maxk + 1):
        off[k] = o
        o += spaces[k].nslots
    for k in range(1, maxk + 1):
        sp = spaces[k]; V = sp.V
        for pi, pat in enumerate(sp.pats):
            # alternative pattern at position 0: change label
            alts = []
            # merge block 0 with existing block b>0
            for b in range(1, max(pat) + 1):
                if b != pat[0]:
                    q = list(pat); q[0] = b
                    alts.append(canon_pattern(tuple(q)))
            # fresh label (only if uses < m distinct messages)
            if max(pat) + 1 < m:
                q = list(pat); q[0] = max(pat) + 1
                alts.append(canon_pattern(tuple(q)))
            alts = [a for a in set(alts) if a != pat]
            for vi in range(V):
                # replacement counts for base pattern
                base = {}
                for uidx in range(NVERT):
                    nvi = int(sp.repl_vid[vi, uidx])
                    slot = sp.slot_of_ordered(pi, nvi)
                    if slot is not None:
                        col = off[k] + slot
                        base[col] = base.get(col, 0) + 1
                for ap in alts:
                    api = sp.pidx[ap]
                    row = dict(base)
                    for uidx in range(NVERT):
                        nvi = int(sp.repl_vid[vi, uidx])
                        slot = sp.slot_of_ordered(api, nvi)
                        if slot is not None:
                            col = off[k] + slot
                            row[col] = row.get(col, 0) - 1
                    row = {c: v for c, v in row.items() if v != 0}
                    if row:
                        rows_by_k[k].append(row)
        if verbose:
            print(f"  conv B k={k}: rows(nonzero) {len(rows_by_k[k])}", flush=True)
    return spaces, rows_by_k, off


def rank_mod(rows, ncols, p=1000000007, verbose=False):
    """Exact rank over GF(p) via dense numpy elimination (small matrices)."""
    M = np.zeros((len(rows), ncols), dtype=np.int64)
    for i, row in enumerate(rows):
        for c, v in row.items():
            M[i, c] = v % p
    nr = M.shape[0]
    rank = 0
    for col in range(ncols):
        # find pivot among rows >= rank
        nz = np.nonzero(M[rank:, col])[0]
        if len(nz) == 0:
            continue
        piv = rank + int(nz[0])
        if piv != rank:
            M[[rank, piv]] = M[[piv, rank]]
        inv = pow(int(M[rank, col]), p - 2, p)
        M[rank] = (M[rank] * inv) % p
        # eliminate below
        colv = M[rank + 1:, col].copy()
        idx = np.nonzero(colv)[0]
        if len(idx):
            factors = colv[idx]
            M[rank + 1 + idx] = (M[rank + 1 + idx] - factors[:, None] * M[rank][None, :]) % p
        rank += 1
        if verbose and col % 50 == 0:
            print("   rank", rank, "col", col, flush=True)
        if rank == nr:
            break
    return rank


def rank_sparse_mod(rows, ncols, p=1000000007):
    """Sparse exact rank over GF(p): dict-of-rows Gaussian elimination with Markowitz-ish pivot."""
    # store rows as dict col->val
    pivots = {}  # pivot col -> row dict normalized
    rank = 0
    for ridx, r in enumerate(rows):
        r = {c: v % p for c, v in r.items() if v % p}
        while r:
            c = min(r.keys())
            if c in pivots:
                f = r[c]
                pr = pivots[c]
                # r -= f*pr
                for cc, vv in pr.items():
                    nv = (r.get(cc, 0) - f * vv) % p
                    if nv:
                        r[cc] = nv
                    elif cc in r:
                        del r[cc]
            else:
                inv = pow(r[c], p - 2, p)
                r = {cc: (vv * inv) % p for cc, vv in r.items()}
                pivots[c] = r
                rank += 1
                break
    return rank


if __name__ == "__main__":
    t0 = time.time()
    for m in (2, 3, 4):
        print("=== m =", m)
        spaces, rowsA, off = build_convention_A_rows(m, maxk=3)
        # rank incrementally per degree on combined rows restricted to cols up to k
        for k in range(1, 4):
            cols = off[k] + spaces[k].nslots
            allrows = []
            for kk in range(1, k + 1):
                allrows += rowsA[kk]
            rk = rank_sparse_mod(allrows, cols)
            nslots = 1 + sum(spaces[kk].nslots for kk in range(1, k + 1))
            print(f"  convA D={k}: slots incl const {nslots}, rank {rk}, quotient dim {nslots-rk}, nontrivial dim {nslots-rk-1}")
        # convention B
        spacesB, rowsB, offB = build_convention_B_rows(m, maxk=3)
        for k in range(1, 4):
            cols = offB[k] + spacesB[k].nslots
            allrows = []
            for kk in range(1, k + 1):
                allrows += rowsB[kk]
            rk = rank_sparse_mod(allrows, cols)
            nslots = 1 + sum(spacesB[kk].nslots for kk in range(1, k + 1))
            print(f"  convB D={k}: slots incl const {nslots}, rank {rk}, quotient dim {nslots-rk}, nontrivial dim {nslots-rk-1}")
        print("  elapsed", time.time() - t0, flush=True)
