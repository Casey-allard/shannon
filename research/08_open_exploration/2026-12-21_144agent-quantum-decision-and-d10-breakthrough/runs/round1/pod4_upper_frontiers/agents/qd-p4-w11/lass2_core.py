"""Symmetry-reduced Lasserre level-2 (degree-4 moment) relaxation for
alpha(C7 strong-power d), d=1,2,3.

Group G = D7 wr S_d acting on V = Z7^d: translations Z7^d, signed coordinate
permutations B_d (z_i -> +- z_{perm(i)}), order 14^d * d!.

The level-2 Lasserre moment matrix M_2(y) is indexed by independent subsets
of size <= 2 (rows: {{}}, singletons, non-edge pairs) and has entries
M[S,T] = y_{S u T} (0 if S u T contains an edge), with y_S real and
G-invariant.  Rows are Fourier-transformed over the translation subgroup,
giving blocks B^{(k)} indexed by momentum k in Z7^d.  Blocks for momenta in
the same B_d-orbit are unitarily equivalent under G, so only one block per
momentum orbit type is imposed PSD.

Everything below is exact integer / cyclotomic (7th root of unity) linear
algebra; floating point appears only in the final SDP solve.
"""
from __future__ import annotations
import itertools, time
import numpy as np

from math import sqrt


def dim_coords(d):
    ver = list(itertools.product(range(7), repeat=d))
    coords = np.array(ver, dtype=np.int64)
    return coords


def build_graph(d):
    coords = dim_coords(d)
    N = 7 ** d
    A = np.zeros((N, N), dtype=bool)
    for i in range(N):
        diff = (coords - coords[i]) % 7
        adj = np.all((diff == 0) | (diff == 1) | (diff == 6), axis=1)
        adj[i] = False
        A[i] = adj
    return A


def b3_transforms(d):
    perms = list(itertools.permutations(range(d)))
    signs = list(itertools.product([1, -1], repeat=d))
    return [(p, s) for p in perms for s in signs]


def vertex_index(coords, d):
    # lexicographic, 7-ary
    idx = np.zeros(coords.shape[:-1], dtype=np.int64)
    for j in range(d):
        idx = idx * 7 + coords[..., j]
    return idx


def build_group_tables(d, coords, N):
    """g_perm[g, v] = index of g(v), linear part only (no translation)."""
    elems = b3_transforms(d)
    G0 = len(elems)
    g_perm = np.zeros((G0, N), dtype=np.int32)
    for gi, (p, s) in enumerate(elems):
        out = np.zeros_like(coords)
        for i in range(d):
            out[:, i] = (s[i] * coords[:, p[i]]) % 7
        g_perm[gi] = vertex_index(out, d)
    # sub_idx[a, v] = index of (v - a) mod 7
    sub = np.zeros((N, N), dtype=np.int32)
    for a in range(N):
        diff = (coords - coords[a]) % 7
        sub[a] = vertex_index(diff, d)
    return g_perm, sub


def canonicalize_batch(C, sub, g_perm, N):
    """Canonical G-orbit key for each subset (row of C, variable length m<=4).
    key encodes sorted tuple in base N, minimized over translations anchoring
    an element at 0 and signed coordinate permutations."""
    C = np.asarray(C, dtype=np.int64)
    if C.size == 0:
        return np.zeros(0, dtype=np.int64), np.zeros((0, 0), dtype=np.int64)
    nc, m = C.shape
    best = np.full(nc, np.iinfo(np.int64).max // 2, dtype=np.int64)
    bestC = np.zeros((nc, m), dtype=np.int64)
    G0 = g_perm.shape[0]
    for i in range(m):
        anchor = C[:, i]
        D = sub[anchor[:, None], C]  # translate so C[:,i] -> 0
        for g in range(G0):
            T = g_perm[g][D]
            T.sort(axis=1)
            key = np.zeros(nc, dtype=np.int64)
            for j in range(m):
                key = key * N + T[:, j]
            mask = key < best
            if np.any(mask):
                best[mask] = key[mask]
                bestC[mask] = T[mask]
    return best, bestC


def decode_keys(keys, m, N):
    keys = np.asarray(keys, dtype=np.int64)
    C = np.zeros((len(keys), m), dtype=np.int64)
    x = keys.copy()
    for j in range(m - 1, -1, -1):
        C[:, j] = x % N
        x //= N
    return C


def enumerate_orbits(d):
    """Return orbit representatives (canonical tuples) by size 1..4 and
    moment variables: list of (size, rep_tuple), dict key -> var id."""
    coords = dim_coords(d)
    N = 7 ** d
    A = build_graph(d)
    g_perm, sub = build_group_tables(d, coords, N)
    adj_bits = [0] * N
    for v in range(N):
        b = 0
        for u in np.nonzero(A[v])[0]:
            b |= 1 << int(u)
        adj_bits[v] = b

    reps_by_size = {1: [np.array([0], dtype=np.int64)], 2: None, 3: None, 4: None}
    t0 = time.time()
    # ---- size 2: from {0,q} non-edge
    qs = [q for q in range(1, N) if not A[0, q]]
    C = np.array([[0, q] for q in qs], dtype=np.int64)
    keys, bestC = canonicalize_batch(C, sub, g_perm, N)
    uk = np.unique(keys)
    # choose representative for each key: pick a canonical form (already minimal)
    sel = {int(k): None for k in uk}
    for k, bc in zip(keys, bestC):
        k = int(k)
        if sel[k] is None:
            sel[k] = tuple(int(x) for x in bc)
    reps2 = [sel[int(k)] for k in uk]
    reps_by_size[2] = [np.array(r, dtype=np.int64) for r in reps2]
    # ---- size 3: extend pair reps
    cand = []
    for T in reps_by_size[2]:
        ti = [int(x) for x in T]
        blocked = 0
        for v in ti:
            blocked |= adj_bits[v] | (1 << v)
        full = (1 << N) - 1
        avail = full & ~blocked
        x = avail
        while x:
            lsb = x & -x
            u = lsb.bit_length() - 1
            cand.append(ti + [u])
            x ^= lsb
    C = np.array(cand, dtype=np.int64)
    keys, bestC = canonicalize_batch(C, sub, g_perm, N)
    uk = np.unique(keys)
    sel = {int(k): None for k in uk}
    for k, bc in zip(keys, bestC):
        k = int(k)
        if sel[k] is None:
            sel[k] = tuple(int(x) for x in bc)
    reps_by_size[3] = [np.array(sel[int(k)], dtype=np.int64) for k in uk]
    # ---- size 4: extend triple reps
    cand = []
    for T in reps_by_size[3]:
        ti = [int(x) for x in T]
        blocked = 0
        for v in ti:
            blocked |= adj_bits[v] | (1 << v)
        full = (1 << N) - 1
        avail = full & ~blocked
        x = avail
        while x:
            lsb = x & -x
            u = lsb.bit_length() - 1
            cand.append(ti + [u])
            x ^= lsb
    C = np.array(cand, dtype=np.int64)
    keys, bestC = canonicalize_batch(C, sub, g_perm, N)
    uk = np.unique(keys)
    sel = {int(k): None for k in uk}
    for k, bc in zip(keys, bestC):
        k = int(k)
        if sel[k] is None:
            sel[k] = tuple(int(x) for x in bc)
    reps_by_size[4] = [np.array(sel[int(k)], dtype=np.int64) for k in uk]

    # assemble variables: index 0 = y_empty (value 1, not an orbit variable)
    var_key = {}
    var_rep = []
    var_size = []
    sizes_counts = {}
    for m in (1, 2, 3, 4):
        reps = reps_by_size[m]
        sizes_counts[m] = len(reps)
        for r in reps:
            key = 0
            for x in r:
                key = key * N + int(x)
            var_key[key] = len(var_rep)
            var_rep.append(tuple(int(x) for x in r))
            var_size.append(m)
    meta = dict(d=d, N=N, coords=coords, A=A, g_perm=g_perm, sub=sub,
                adj_bits=adj_bits, reps_by_size=reps_by_size,
                var_key=var_key, var_rep=var_rep, var_size=var_size,
                sizes_counts=sizes_counts, enum_seconds=time.time() - t0)
    return meta


def oriented_differences(meta):
    d = meta['d']; N = meta['N']; A = meta['A']; coords = meta['coords']
    D = []
    for v in range(1, N):
        if A[0, v]:
            continue
        c = coords[v]
        # first nonzero coordinate
        nz = np.nonzero(c)[0]
        first = int(c[nz[0]])
        vv = v
        if first in (4, 5, 6):
            vv = int(meta['sub'][v, 0])  # -v
        D.append(vv)
    D = sorted(set(D))
    return D


def momentum_orbit_reps(d):
    """B_d-orbits on momentum space Z7^d: sorted absolute coordinates."""
    reps = []
    for k in itertools.product(range(7), repeat=d):
        typ = tuple(sorted(min(x, 7 - x) for x in k))
        if typ not in [r[1] for r in reps]:
            reps.append((k, typ))
    reps.sort(key=lambda r: r[1])
    return reps


class Blocks:
    """Sparse COO representation of the linear maps y -> B^{(k)} blocks.
    Variable index 0 is y_empty = 1; indices 1..nv are orbit variables.
    """
    def __init__(self, meta):
        self.meta = meta
        self.d = meta['d']; self.N = meta['N']
        self.nv = len(meta['var_rep'])
        self.D = oriented_differences(meta)
        self.nd = len(self.D)
        self.Dpos = {d: i for i, d in enumerate(self.D)}
        self.mom_reps = momentum_orbit_reps(self.d)
        self.K = len(self.mom_reps)
        # rows: nonzero momentum: ['s'] + D
        #       zero momentum:     ['empty', 's'] + D
        self.row_layouts = []
        self.row_D = []
        self.row_s = []
        self.row_empty = []
        for t, (k, typ) in enumerate(self.mom_reps):
            zero = all(x == 0 for x in k)
            if zero:
                layout = ['empty', 's'] + [('D', dd) for dd in self.D]
                rD = {dd: 2 + i for i, dd in enumerate(self.D)}
                rs = 1; re = 0
            else:
                layout = ['s'] + [('D', dd) for dd in self.D]
                rD = {dd: 1 + i for i, dd in enumerate(self.D)}
                rs = 0; re = None
            self.row_layouts.append(layout)
            self.row_D.append(rD)
            self.row_s.append(rs)
            self.row_empty.append(re)
        self.nrows = [len(x) for x in self.row_layouts]
        # phase table: phase[t, z] = exp(2 pi i <k_t,z>/7)
        self.phase = np.zeros((self.K, self.N), dtype=np.complex128)
        for t, (k, typ) in enumerate(self.mom_reps):
            kk = np.array(k, dtype=np.int64)
            dots = (meta['coords'] @ kk) % 7
            self.phase[t] = np.exp(2j * np.pi * dots / 7.0)
        self._build()

    def pair_to_e_z(self, u, v):
        """Given non-edge unordered pair {u,v}, return (e in D, z) with
        {u,v} = {z, z+e}."""
        meta = self.meta
        diff = int(meta['sub'][u, v])  # v - u
        if diff in self.Dpos:
            return diff, u
        nd = int(meta['sub'][v, u])  # u - v
        assert nd in self.Dpos, (u, v, diff, nd)
        return nd, v

    def _add(self, t, r, c, var, val):
        # Store only the upper triangle (r <= c); assemble_dense fills the
        # Hermitian lower triangle with conjugates.  Scatter formulas generate
        # the upper entry directly exactly once.
        if r > c:
            return
        self.R[t].append(r); self.Cc[t].append(c)
        self.V[t].append(var); self.W[t].append(val)

    def _build(self):
        meta = self.meta
        N = self.N; vk = meta['var_key']; var_rep = meta['var_rep']
        var_size = meta['var_size']
        self.R = [[] for _ in range(self.K)]
        self.Cc = [[] for _ in range(self.K)]
        self.V = [[] for _ in range(self.K)]
        self.W = [[] for _ in range(self.K)]
        ph = self.phase
        zero_t = [t for t, (k, typ) in enumerate(self.mom_reps) if all(x == 0 for x in k)]
        assert len(zero_t) == 1
        zt = zero_t[0]
        sqrtN = sqrt(N)
        # constant block: B_empty_empty = x_empty
        self._add(zt, 0, 0, 0, 1.0)
        # empty rows: B_empty_s = sqrtN * y_single ; B_empty_d = sqrtN * y_pair({0,d})
        single_var = 1  # convention: first orbit variable is singleton
        for t in range(self.K):
            pass
        self._add(zt, 0, self.row_s[zt], single_var, sqrtN)
        D = self.D
        for dd in D:
            pair_set = (0, dd)
            key = 0
            for x in pair_set:
                key = key * N + int(x)
            # pair orbit var: canonicalize directly via lookup of all reps
            pv = self._find_pair_var(pair_set)
            self._add(zt, 0, self.row_D[zt][dd], pv, sqrtN)

        # scatter over orbit variables
        for vi, rep in enumerate(var_rep):
            var = vi + 1  # +1 because index 0 is y_empty
            S = tuple(rep)
            m = len(S)
            if m == 1:
                # singleton {0}: B_{s,s} term z=0
                for t in range(self.K):
                    self._add(t, self.row_s[t], self.row_s[t], var, 1.0 + 0j)
                continue
            if m == 2:
                # anchors for B_ss and B_se
                for a in S:
                    T = tuple(int(meta['sub'][a, v]) for v in S)
                    u = [x for x in T if x != 0]
                    assert len(u) == 1
                    w = u[0]
                    e, z = self.pair_to_e_z(0, w)
                    for t in range(self.K):
                        self._add(t, self.row_s[t], self.row_s[t], var, ph[t, w])
                        self._add(t, self.row_s[t], self.row_D[t][e], var, ph[t, z])
                # ordered pair (a,b) with b-a in D
                done = False
                for a in S:
                    for b in S:
                        if a == b: continue
                        diff = int(meta['sub'][a, b])
                        if diff in self.Dpos:
                            T = tuple(int(meta['sub'][a, v]) for v in S)
                            dd = diff
                            for t in range(self.K):
                                rd = self.row_D[t][dd]
                                self._add(t, rd, rd, var, 1.0 + 0j)
                            done = True
                assert done
                continue
            if m == 3:
                # B_{s,e}: anchors a in S
                for a in S:
                    T = [int(meta['sub'][a, v]) for v in S]
                    T = [x for x in T if x != 0]
                    assert len(T) == 2
                    e, z = self.pair_to_e_z(T[0], T[1])
                    for t in range(self.K):
                        self._add(t, self.row_s[t], self.row_D[t][e], var, ph[t, z])
                # anchors ordered pairs
                for a in S:
                    for b in S:
                        if a == b: continue
                        diff = int(meta['sub'][a, b])
                        if diff not in self.Dpos: continue
                        dd = diff
                        T = [int(meta['sub'][a, v]) for v in S]
                        T = [x for x in T if x != 0]
                        assert len(T) == 2 and dd in T
                        q = [x for x in T if x != dd][0]
                        # B_{d,s} is the Hermitian mirror of B_{s,d} (formula 2, e=d)
                        # B_{d,e}: Q={q,0} and Q={q,d}
                        for (u, v) in ((q, 0), (q, dd)):
                            e, z = self.pair_to_e_z(u, v)
                            for t in range(self.K):
                                self._add(t, self.row_D[t][dd], self.row_D[t][e], var, ph[t, z])
                continue
            if m == 4:
                for a in S:
                    for b in S:
                        if a == b: continue
                        diff = int(meta['sub'][a, b])
                        if diff not in self.Dpos: continue
                        dd = diff
                        T = [int(meta['sub'][a, v]) for v in S]
                        T = [x for x in T if x != 0]
                        assert len(T) == 3 and dd in T
                        Q = [x for x in T if x != dd]
                        assert len(Q) == 2
                        e, z = self.pair_to_e_z(Q[0], Q[1])
                        for t in range(self.K):
                            self._add(t, self.row_D[t][dd], self.row_D[t][e], var, ph[t, z])
                continue
            raise RuntimeError('bad m')

    def _find_pair_var(self, pair_set):
        meta = self.meta
        N = self.N
        key0 = 0
        for x in sorted(pair_set):
            key0 = key0 * N + int(x)
        vk = meta['var_key']
        if key0 in vk:
            return vk[key0] + 1
        # canonicalize this pair
        C = np.array([sorted(pair_set)], dtype=np.int64)
        keys, bestC = canonicalize_batch(C, meta['sub'], meta['g_perm'], N)
        key = int(keys[0])
        if key not in vk:
            # find by canonical rep tuple
            rep = tuple(int(x) for x in bestC[0])
            return meta['var_rep'].index(rep) + 1
        return vk[key] + 1

    def matrices(self):
        """Return list of dict-like (rows, cols, vals, var) arrays per block
        consolidated, plus dense orientation info.  Values are complex."""
        out = []
        for t in range(self.K):
            r = np.array(self.R[t], dtype=np.int32)
            c = np.array(self.Cc[t], dtype=np.int32)
            v = np.array(self.V[t], dtype=np.int32)
            w = np.array(self.W[t], dtype=np.complex128)
            out.append((r, c, v, w, self.nrows[t]))
        return out

    def stats(self):
        total = 0
        for t in range(self.K):
            total += len(self.R[t])
        return dict(K=self.K, nd=self.nd, nrows=self.nrows,
                    nz_entries=total,
                    vars=1 + self.nv,
                    sizes=self.meta['sizes_counts'])
