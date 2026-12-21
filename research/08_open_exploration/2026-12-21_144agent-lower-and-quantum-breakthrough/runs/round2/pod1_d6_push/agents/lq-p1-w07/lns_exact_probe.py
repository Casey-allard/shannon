"""Exact maximum independent set on freed pools, probe on d6 M=1118 seed."""
import itertools
import time
import numpy as np
from z7core import Core, load_points, SEED_D6, unflatten
from probe_lns import greedy_fill


def conflict_matrix(points, d=6):
    """boolean n x n conflict matrix for flattened indices (self False)."""
    P = np.array([unflatten(int(u), d) for u in points], dtype=np.int16)
    n = len(P)
    diff = P[:, None, :] - P[None, :, :]
    diff = np.abs(diff)
    diff = np.minimum(diff, 7 - diff)
    conflict = (diff.max(axis=2) <= 1)
    np.fill_diagonal(conflict, False)
    return conflict


def max_independent(F, d=6, randomize_rng=None, node_limit=2_000_000):
    """Exact maximum independent set in induced conflict graph on F.

    Uses Tomita-style branch-and-bound maximum clique on the complement of
    the conflict graph (i.e. the compatibility graph).  Returns list of
    flattened vertices.  If node_limit is exceeded returns the best found
    (flagged exact=False).
    """
    n = len(F)
    if n == 0:
        return [], True
    conf = conflict_matrix(F, d)
    if randomize_rng is not None:
        perm = randomize_rng.permutation(n)
    else:
        perm = np.arange(n)
    # adj[i] is bitmask of vertices compatible with i (and != i)
    adj = [0] * n
    for ii in range(n):
        i = int(perm[ii])
        row = conf[i][perm]
        bits = 0
        for j in np.flatnonzero(~row):
            if j != ii:
                bits |= 1 << int(j)
        adj[ii] = bits

    best_size = [0]
    best_mask = [0]
    nodes = [0]
    aborted = [False]

    def color_sort(P):
        order = []
        bounds = []
        color = 0
        U = P
        while U:
            color += 1
            Q = U
            while Q:
                v = (Q & -Q).bit_length() - 1
                order.append(v)
                bounds.append(color)
                U &= ~(1 << v)
                Q &= ~(1 << v)
                Q &= ~adj[v]
        return order, bounds

    def expand(Rsize, Rmask, P):
        nodes[0] += 1
        if nodes[0] > node_limit:
            aborted[0] = True
            return
        if not P:
            if Rsize > best_size[0]:
                best_size[0] = Rsize
                best_mask[0] = Rmask
            return
        order, bounds = color_sort(P)
        for idx in range(len(order) - 1, -1, -1):
            if aborted[0]:
                return
            if Rsize + bounds[idx] <= best_size[0]:
                return
            v = order[idx]
            bit = 1 << v
            expand(Rsize + 1, Rmask | bit, P & adj[v])
            P &= ~bit

    all_bits = (1 << n) - 1
    expand(0, 0, all_bits)
    chosen = [int(F[int(perm[i])]) for i in range(n) if (best_mask[0] >> i) & 1]
    return chosen, not aborted[0]


def main():
    rng = np.random.default_rng(777)
    core = Core(6)
    pts = load_points(SEED_D6, 6)
    core.populate(pts)

    def curP():
        return np.array([unflatten(v, 6) for v in core.S], dtype=np.int16)

    def try_move(R, rnd=False, trials_greedy=0):
        k = len(R)
        for v in R:
            core.remove(v)
        F = core.free_vertices()
        if rnd:
            T, exact = max_independent(F, 6, randomize_rng=rng)
        else:
            T, exact = max_independent(F, 6)
        if trials_greedy:
            Tg = greedy_fill(core, F, rng, trials=trials_greedy)
            if len(Tg) > len(T):
                T = Tg
        g = len(T) - k
        if g >= 0:
            for u in T:
                core.add(unflatten(u, 6))
        else:
            for v in R:
                core.add(unflatten(v, 6))
        return g, len(F), len(T), exact

    print("== random k exact MIS ==")
    for k in [1, 2, 3, 4, 6, 8, 12, 16, 20]:
        t0 = time.time()
        gs = []
        fs = []
        offs = []
        for it in range(100):
            R = rng.choice(core.S, size=k, replace=False).tolist()
            g, nf, nt, exact = try_move(R)
            gs.append(g)
            fs.append(nf)
            offs.append(nt)
        print(f"k={k} gs={sorted(set(gs))} maxF={max(fs)} meanF={np.mean(fs):.1f} maxT={max(offs)} t={time.time()-t0:.2f} size={len(core.S)}")

    print("== pair fibers exact MIS (all 735) ==")
    t0 = time.time()
    bestg = -9
    for j1, j2 in itertools.combinations(range(6), 2):
        for a in range(7):
            for b in range(7):
                P = curP()
                sel = np.flatnonzero(P[:, j1] == a)
                sel = sel[P[sel, j2] == b]
                R = [int(core.S[i]) for i in sel]
                if not R:
                    continue
                g, nf, nt, exact = try_move(R, rnd=True)
                if g > bestg:
                    bestg = g
                    print(f" new best gain={g} fiber({j1},{j2})=({a},{b}) k={len(R)} F={nf} T={nt} exact={exact}")
    print("pair fibers done t", round(time.time() - t0, 2), "best gain", bestg, "size", len(core.S))

    print("== kick-a-random-vertex: remove all selected conflict-neighbors ==")
    t0 = time.time()
    gs = []
    ks = []
    fs = []
    for it in range(500):
        u = int(rng.integers(core.N))
        if core.cnt[u] == 0:
            # just add
            core.add(unflatten(u, 6))
            gs.append(1)
            continue
        idx = core.nbr_indices(u)
        R = [int(v) for v in idx if core.cnt[v] > 0 and v in core.Sset]
        if len(R) > 60:
            continue
        g, nf, nt, exact = try_move(R, rnd=True)
        gs.append(g)
        ks.append(len(R))
        fs.append(nf)
    print("kicks: k mean/max", np.mean(ks), max(ks), "F max", max(fs),
          "gain hist", dict(zip(*np.unique(gs, return_counts=True))), "t", round(time.time() - t0, 2),
          "size", len(core.S))


if __name__ == "__main__":
    main()
