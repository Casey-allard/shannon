"""Seat U (round 5): pattern / marked-skeleton graph of ONE zone of finite length m, for a base
graph whose 'heavy' letters form a clique (P*: B,D; H6: B,N).

Pattern P of level l = (labels lam in LIGHT^l, gap letters g in HEAVY^(l+1)).
Class C(P, m) = all words of length m with lam_1..lam_l (in order) on some l-subset S of [m] and
every position of gap j (positions strictly between the j-th and (j+1)-th light) equal to g_j.
|C(P,m)| = C(m,l) distinct words; weight W(P,m) = prod w(lam_i) * h_{m-l}(w(g_0),...,w(g_l)).

Finite-m relation (exact):
  two realisations x in C(P,m), y in C(Q,m) are compared only at the positions of S_P u S_Q
  (heavy-vs-heavy positions are always confusable since HEAVY is a clique with loops).
  An 'arrangement' = order-preserving merge of the two supports with ties; it is realisable at
  zone length m iff its number of events (distinct positions) is <= m.
  P self-feasible at m  <=>  no realisable arrangement other than the identical one makes two
                            realisations confusable (distinct words of C(P,m) pairwise non-adjacent).
  P ~ Q (P != Q)         <=>  some realisable arrangement makes all events confusable
                            (includes the case of a common word).
Every function here is deterministic and uses exact integers for weights.
"""
import itertools, functools, math
import numpy as np

BASES = {
    # letters, weights, edges (undirected, loops implicit), heavy letters, light letters
    "Pstar": (list("BAVHD"), [359, 19, 8, 8, 348],
              [("B", "A"), ("A", "V"), ("V", "H"), ("H", "D"), ("D", "B")], "BD", "AVH"),
    "H6": (list("BAVHDN"), [359, 19, 8, 8, 26, 322],
           [("B", "A"), ("A", "V"), ("V", "H"), ("H", "D"), ("D", "B"), ("B", "N")], "BN", "AVHD"),
}


def base(name, weights=None):
    let, w, E, heavy, light = BASES[name]
    if weights is not None:
        w = list(weights)
    k = len(let)
    conf = np.eye(k, dtype=bool)
    for a, b in E:
        i, j = let.index(a), let.index(b)
        conf[i, j] = conf[j, i] = True
    H = [let.index(c) for c in heavy]
    Lt = [let.index(c) for c in light]
    for a in H:
        for b in H:
            assert conf[a, b], "heavy letters must form a clique"
    return dict(let=let, w=[int(x) for x in w], conf=conf, heavy=H, light=Lt)


@functools.lru_cache(None)
def arrangements(l1, l2):
    """order-preserving merges with ties; each = tuple of events (fp, fq) with feature indices
    fp in P-features (labels 0..l1-1, gaps l1..2*l1) and fq likewise for Q."""
    res = []

    def rec(i, j, ev):
        if i == l1 and j == l2:
            res.append(tuple(ev)); return
        if i < l1:                       # P label i sits in Q gap j
            rec(i + 1, j, ev + [(i, l2 + j)])
        if j < l2:                       # Q label j sits in P gap i
            rec(i, j + 1, ev + [(l1 + i, j)])
        if i < l1 and j < l2:            # tie
            rec(i + 1, j + 1, ev + [(i, j)])
    rec(0, 0, [])
    return res


def raw_patterns(B, l):
    out = []
    for lam in itertools.product(B["light"], repeat=l):
        for g in itertools.product(B["heavy"], repeat=l + 1):
            out.append(lam + g)
    return np.array(out, dtype=np.int16).reshape(len(out), 2 * l + 1)


def realisable(ev, m):
    return len(ev) <= m


def self_feasible(B, P, l, m):
    conf = B["conf"]
    ok = np.ones(len(P), bool)
    for ev in arrangements(l, l):
        if not realisable(ev, m):
            continue
        if all(a < l and b < l and a == b for a, b in ev):   # identical realisation
            continue
        M = np.ones(len(P), bool)
        for a, b in ev:
            M &= conf[P[:, a], P[:, b]]
        ok &= ~M
    return ok


def conflict(B, P1, l1, P2, l2, m, same):
    conf = B["conf"]
    C = np.zeros((len(P1), len(P2)), bool)
    for ev in arrangements(l1, l2):
        if not realisable(ev, m):
            continue
        M = np.ones((len(P1), len(P2)), bool)
        for a, b in ev:
            M &= conf[P1[:, a][:, None], P2[:, b][None, :]]
            if not M.any():
                break
        C |= M
    if same:
        np.fill_diagonal(C, False)
    return C


def hpoly(vals, n):
    dp = [1] + [0] * n
    for v in vals:
        for k in range(1, n + 1):
            dp[k] += v * dp[k - 1]
    return dp[n]


def pat_weight(B, p, l, m):
    if l > m:
        return 0
    w = B["w"]
    pw = 1
    for x in p[:l]:
        pw *= w[int(x)]
    return pw * hpoly([w[int(x)] for x in p[l:]], m - l)


def name(B, p, l):
    let = B["let"]
    s = let[int(p[l])]
    for i in range(l):
        s += "|" + let[int(p[i])].lower() + "|" + let[int(p[l + i + 1])]
    return s


def build(B, m, L):
    """vertices = self-feasible patterns of levels 0..min(L,m) at zone length m.
    returns (pats list of (l, featvec)), weights (python ints), adjacency (bool n x n)."""
    L = min(L, m)
    Q = {}
    for l in range(L + 1):
        P = raw_patterns(B, l)
        if l == m:      # all gaps empty: classes identical for every g (true twins) -> keep one
            P = P[np.all(P[:, l:] == B["heavy"][0], axis=1)]
        ok = self_feasible(B, P, l, m)
        Q[l] = P[ok]
    pats, wts, off = [], [], {}
    for l in range(L + 1):
        off[l] = len(pats)
        for p in Q[l]:
            pats.append((l, p)); wts.append(pat_weight(B, p, l, m))
    n = len(pats)
    A = np.zeros((n, n), bool)
    for l1 in range(L + 1):
        for l2 in range(l1, L + 1):
            C = conflict(B, Q[l1], l1, Q[l2], l2, m, same=(l1 == l2))
            A[off[l1]:off[l1] + len(Q[l1]), off[l2]:off[l2] + len(Q[l2])] |= C
    A = A | A.T
    np.fill_diagonal(A, False)
    return pats, wts, A, {l: len(Q[l]) for l in Q}


def dominate(wts, A):
    """Exact theta-preserving reduction: u is removed if some v != u has N[v] subset N[u] and
    w_v >= w_u (closed neighbourhoods), with a strict tie-break so that the relation is acyclic.
    Valid for theta: ONR vector of u := that of v (see r5_ceiling.md Lemma R1).  Also valid for alpha.
    Returns indices of survivors (in the ORIGINAL numbering)."""
    n = len(wts)
    N = (A | np.eye(n, dtype=bool)).astype(np.float32)
    # extra[v,u] = |N[v] \ N[u]|
    extra = N @ (1.0 - N).T
    order = sorted(range(n), key=lambda k: wts[k])
    keyrank = {k: r for r, k in enumerate(sorted(range(n), key=lambda k: (wts[k], -k)))}
    alive = np.ones(n, bool)
    for u in range(n):
        cand = np.nonzero((extra[:, u] == 0) & A[:, u])[0]   # N[v] subset N[u], v adjacent to u
        for v in cand:
            if wts[v] > wts[u] or (wts[v] == wts[u] and (extra[u, v] > 0 or v < u)):
                alive[u] = False
                break
    # acyclicity: dominance 'v beats u' is (w_v,strict-subset,index) lexicographic => acyclic, and
    # transitive along chains, so every removed vertex is dominated by a survivor.
    return np.nonzero(alive)[0]
