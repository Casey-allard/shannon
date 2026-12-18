"""Seat C (round 5) BUILDER library: marked skeletons on H6, zone graphs, domination, 2-zone CP-SAT.
NOT used by the verifier.  Letters B=0 A=1 V=2 H=3 D=4 N=5."""
import os, sys, math, itertools, subprocess, tempfile
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
LET = "BAVHDN"
W = {0: 359, 1: 19, 2: 8, 3: 8, 4: 26, 5: 322}
TARGET = 367.549380


def enum_skeletons(L):
    c = []
    for t in range(L + 1):
        for l in itertools.product([1, 2, 3, 4], repeat=t):
            for g in itertools.product([0, 5], repeat=t + 1):
                c.append((l, g))
    return c


def conflict_lengths(cands, workers=12):
    """n x n uint8 matrix of minimal conflict length (255 = never)."""
    tmp = os.environ.get("TMPDIR", tempfile.gettempdir())
    d = tempfile.mkdtemp(dir=tmp)
    exe = os.path.join(d, "skc"); inp = os.path.join(d, "in.txt"); out = os.path.join(d, "out.bin")
    try:
        subprocess.run(["gcc", "-O2", "-fopenmp", "-o", exe, os.path.join(HERE, "sk_conf.c")], check=True)
        with open(inp, "w") as fh:
            fh.write(f"{len(cands)}\n")
            for l, g in cands:
                fh.write(" ".join(map(str, [len(l)] + list(l) + list(g))) + "\n")
        env = dict(os.environ, OMP_NUM_THREADS=str(workers))
        subprocess.run([exe, inp, out], check=True, env=env)
        M = np.fromfile(out, dtype=np.uint8).reshape(len(cands), len(cands))
    finally:
        for f in (exe, inp, out):
            if os.path.exists(f):
                os.remove(f)
        os.rmdir(d)
    return M


def hpoly(ws, k):
    """complete homogeneous symmetric polynomial h_k(ws) (exact ints)."""
    poly = [1] + [0] * k
    for wk in ws:
        new = [0] * (k + 1)
        acc = 0
        for i in range(k + 1):
            acc = acc * wk + poly[i]
            new[i] = acc
        poly = new
    return poly[k]


def skel_weight(l, g, m):
    t = len(l)
    if m < t:
        return 0
    return math.prod(W[a] for a in l) * hpoly([W[x] for x in g], m - t)


def name(l, g):
    s = LET[g[0]]
    for i in range(len(l)):
        s += "|" + LET[l[i]] + "|" + LET[g[i + 1]]
    return s


def tail_weight(m, L):
    """V-only all-B skeletons at levels L+1..m (isolated from every skeleton of level <= L)."""
    return sum(math.comb(m, l) * 8 ** l * 359 ** (m - l) for l in range(L + 1, m + 1))


def dominate(A, w, order=None):
    """A: bool adjacency (no diagonal). weighted closed-neighbourhood domination; returns alive mask.
    u removed if some alive v (adjacent to u) has w_v >= w_u and N[v] cap alive subset N[u]."""
    n = len(w)
    N = A | np.eye(n, dtype=bool)
    alive = np.ones(n, bool)
    idx = sorted(range(n), key=lambda k: (w[k], -k))
    for u in idx:
        if not alive[u]:
            continue
        cand = np.nonzero(N[u] & alive)[0]
        cand = cand[cand != u]
        if len(cand) == 0:
            continue
        cw = np.array([w[v] >= w[u] for v in cand])
        cand = cand[cw]
        if len(cand) == 0:
            continue
        sub = N[np.ix_(cand, np.nonzero(alive)[0])]
        Nu = N[u, np.nonzero(alive)[0]]
        ok = ~np.any(sub & ~Nu, axis=1)
        if ok.any():
            alive[u] = False
    return alive


def clique_cover(A):
    n = len(A)
    unc = np.triu(A, 1).copy()
    cl = []
    deg = A.sum(1)
    while unc.any():
        i, j = np.argwhere(unc)[0]
        C = [i, j]
        cand = np.nonzero(A[i] & A[j])[0].tolist()
        while cand:
            sc = [(unc[min(k, c), max(k, c)] for c in C) for k in cand]
            sc = [sum(s) for s in sc]
            best = cand[int(np.argmax(sc))]
            C.append(best)
            cand = [k for k in cand if k != best and A[best, k]]
        for a, b in itertools.combinations(C, 2):
            unc[min(a, b), max(a, b)] = False
        cl.append(C)
    cov = set(v for C in cl for v in C)
    for v in range(n):
        if v not in cov:
            cl.append([v])
    return cl
