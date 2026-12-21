"""Deep-void / local-neighborhood LNS primitives for d=6."""
import numpy as np

import common6
from state6 import ALL_OFFS, P7, N


def covering_indices(state, flat_cell):
    """Indices of points of state covering cell flat_cell (x in box(point))."""
    x = common6.decode_flat(np.array([flat_cell]))[0]
    bi = (((x[None, :] + ALL_OFFS) % 7) * P7[None, :]).sum(axis=1)
    hits = state.flat_to_idx[bi]
    return hits[hits >= 0].astype(np.int64)


def freed_cells(state, R):
    """Cells that become insertable (m_after==0) after removing point indices R.
    Returns (freed flat indices, m_after local)."""
    pts = state.pts[np.asarray(R, dtype=np.int64)]
    boxes = [(((p[None, :] + ALL_OFFS) % 7) * P7[None, :]).sum(axis=1) for p in pts]
    if not boxes:
        return np.array([], dtype=np.int64)
    allidx = np.unique(np.concatenate(boxes))
    dec = np.zeros(len(allidx), dtype=np.int32)
    for bi in boxes:
        pos = np.searchsorted(allidx, bi)
        dec[pos] += 1
    mafter = state.m[allidx] - dec
    freed = allidx[mafter == 0]
    return freed


def conflict_adj(cand):
    L = len(cand)
    adj = np.ones((L, L), dtype=bool)
    for j in range(6):
        diff = np.abs(cand[:, None, j] - cand[None, :, j])
        cd = np.minimum(diff, 7 - diff)
        adj &= (cd <= 1)
    np.fill_diagonal(adj, False)
    return adj


def greedy_mis(cand, rng, trials=24, adj=None):
    L = len(cand)
    if L == 0:
        return []
    if adj is None:
        adj = conflict_adj(cand)
    deg = adj.sum(axis=1)
    best = []
    for t in range(trials):
        if t == 0:
            order = np.argsort(deg, kind="stable")
        elif t == 1:
            order = np.argsort(-deg, kind="stable")
        else:
            order = rng.permutation(L)
        blocked = np.zeros(L, dtype=bool)
        sel = []
        for i in order:
            if not blocked[i]:
                sel.append(int(i))
                blocked |= adj[i]
        if len(sel) > len(best):
            best = sel
    return best


def exact_indep_at_least(adj, target, node_limit=200000):
    """Exact bitset branch-and-bound decision: return list of indices of an
    independent set of size >= target, or None if not found within node_limit.
    adj[i] are conflict edges (no self loops)."""
    L = len(adj)
    if target <= 0:
        return []
    if L < target:
        return None
    adj_bits = []
    for i in range(L):
        m = 0
        for j in np.flatnonzero(adj[i]).tolist():
            m |= (1 << j)
        adj_bits.append(m)
    nodes = [0]
    found = [None]

    def expand(cand_mask, chosen):
        if found[0] is not None:
            return True
        nodes[0] += 1
        if nodes[0] > node_limit:
            return False
        if len(chosen) >= target:
            found[0] = list(chosen)
            return True
        if cand_mask == 0 or len(chosen) + cand_mask.bit_count() < target:
            return False
        # choose vertex with largest degree inside cand_mask (branching heuristic)
        tmp = cand_mask
        bestv = -1
        bestd = -1
        while tmp:
            lb = tmp & -tmp
            v = lb.bit_length() - 1
            d = (adj_bits[v] & cand_mask).bit_count()
            if d > bestd:
                bestd = d
                bestv = v
            tmp ^= lb
        v = bestv
        # include v
        newcand = cand_mask & ~adj_bits[v] & ~(1 << v)
        if expand(newcand, chosen + [v]):
            return True
        # exclude v
        if expand(cand_mask & ~(1 << v), chosen):
            return True
        return False

    expand((1 << L) - 1, [])
    return found[0]


def evaluate_removal(state, R, rng, greedy_trials=24, exact_nodes=80000):
    R = [int(i) for i in R]
    k = len(R)
    freed = freed_cells(state, R)
    L = len(freed)
    out = {"k": k, "freed_count": L, "greedy_mis": 0, "greedy_gain": -k,
           "exact_mis": None, "exact_gain": None, "adj": None, "cand": None,
           "freed": freed, "greedy_flat": []}
    if L == 0:
        return out
    cand = common6.decode_flat(freed)
    adj = conflict_adj(cand)
    out["adj"] = adj
    out["cand"] = cand
    if L == 1:
        sel = [0]
    else:
        sel = greedy_mis(cand, rng, trials=greedy_trials, adj=adj)
    out["greedy_mis"] = len(sel)
    out["greedy_gain"] = len(sel) - k
    out["greedy_flat"] = [int(freed[i]) for i in sel]
    # exact search for >= k+1 (and optionally maximize up to greedy bound+?)
    target = k + 1
    if L >= target:
        ex = exact_indep_at_least(adj, target, node_limit=exact_nodes)
        if ex is not None:
            out["exact_mis"] = len(ex)
            out["exact_gain"] = len(ex) - k
            out["exact_flat"] = [int(freed[i]) for i in ex]
    return out


def apply_removal_add(state, R, add_flats):
    for i in sorted([int(t) for t in R], reverse=True):
        state.remove_point(i)
    for fl in add_flats:
        p = common6.decode_flat(np.array([int(fl)]))[0]
        state.add_point(p)
    return state
