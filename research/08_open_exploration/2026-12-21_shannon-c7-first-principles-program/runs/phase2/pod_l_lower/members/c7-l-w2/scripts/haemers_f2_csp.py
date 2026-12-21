#!/usr/bin/env python3
r"""Search for a rank<=5 symmetric Haemers matrix over F2 of the form M=B B^T.

Over F2, diagonal M_ii=B_i.B_i=1 requires each B_i odd weight; we may take
B_i in F2^5 (or fewer).  For a nonedge {i,j}, M_ij=B_i.B_j=0.

This is a graph-homomorphism CSP from the complement of Q_H (nonedge graph,
degree 22) to the orthogonality graph on odd vectors of F2^5.
"""
import itertools, json, os, sys, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qh_fourier_lp import build_S_H


def build_graph():
    S, _ = build_S_H(); S = S - {(0, 0)}
    verts = [(i, j) for i in range(7) for j in range(7)]
    idx = {v: k for k, v in enumerate(verts)}
    A = np.zeros((49, 49), dtype=np.int8)
    for k, u in enumerate(verts):
        for s in S:
            v = ((u[0] + s[0]) % 7, (u[1] + s[1]) % 7)
            A[k, idx[v]] = 1
    return A


def odd_vectors(r):
    return [v for v in itertools.product([0, 1], repeat=r) if sum(v) % 2 == 1]


def dot(a, b):
    return sum(x * y for x, y in zip(a, b)) % 2


def solve(r=5, seconds=60.0):
    A = build_graph()
    n = 49
    nonedge = [[] for _ in range(n)]
    for i in range(n):
        for j in range(n):
            if i != j and A[i, j] == 0:
                nonedge[i].append(j)
    O = odd_vectors(r)
    # drop vectors with no orthogonal partner in O (useless for vertices with nonedge degree>0)
    O = [x for x in O if any(dot(x, y) == 0 for y in O if y != x)]
    m = len(O)
    # domain bitmask over O
    ALL = (1 << m) - 1
    orth_mask = [[0] * m for _ in range(m)]
    for i, x in enumerate(O):
        for j, y in enumerate(O):
            if dot(x, y) == 0:
                orth_mask[i][j] = 1
    allowed = []
    for i in range(m):
        mask = 0
        for j in range(m):
            if orth_mask[i][j]:
                mask |= 1 << j
        allowed.append(mask)
    print(f"r={r} odd vectors used={m}", flush=True)
    dom0 = [ALL] * n
    nodes = [0]
    t0 = time.time()
    solution = [None]

    def propagate(dom, v, validx):
        # assign v -> valindex validx; filter nonedge neighbors
        dom = dom[:]
        dom[v] = 1 << validx
        stack = [v]
        while stack:
            u = stack.pop()
            du = dom[u]
            # for each nonedge neighbor w, allowed values for w = union allowed[i] for i in du
            am = 0
            mm = du
            while mm:
                b = mm & -mm
                idx = b.bit_length() - 1
                am |= allowed[idx]
                mm ^= b
            for w in nonedge[u]:
                nw = dom[w] & am
                if nw == 0:
                    return None
                if nw != dom[w]:
                    dom[w] = nw
                    stack.append(w)
        return dom

    def dfs(dom, assigned):
        if time.time() - t0 > seconds:
            raise TimeoutError
        nodes[0] += 1
        # find unassigned vertex with smallest domain >1 bit
        best = -1
        best_size = 10 ** 9
        for v in range(n):
            d = dom[v]
            if d & (d - 1):  # more than one value
                sz = d.bit_count()
                if sz < best_size:
                    best_size = sz; best = v
        if best == -1:
            solution[0] = dom[:]
            return True
        v = best
        mm = dom[v]
        # try values
        vals = []
        while mm:
            b = mm & -mm; idx = b.bit_length() - 1; vals.append(idx); mm ^= b
        for idx in vals:
            d2 = propagate(dom, v, idx)
            if d2 is not None:
                if dfs(d2, assigned + [v]):
                    return True
        return False

    # symmetry: fix vertex 0 to each orbit representative; try all values sequentially
    try:
        ok = dfs(dom0, [])
    except TimeoutError:
        ok = False
        print("TIMEOUT", flush=True)
    out = {"r": r, "m_vectors": m, "nodes": nodes[0], "seconds": time.time() - t0,
           "found": bool(ok)}
    if ok:
        assign = [solution[0][v].bit_length() - 1 for v in range(n)]
        out["assign_idx"] = assign
        out["assign_vectors"] = [list(O[a]) for a in assign]
        B = np.array([O[a] for a in assign], dtype=np.int64)  # 49 x r
        M = (B @ B.T) % 2
        out["M"] = M.tolist()
        # verify
        okdiag = all(M[i, i] == 1 for i in range(n))
        oknon = all(M[i, j] == 0 for i in range(n) for j in range(n)
                     if i != j and A[i, j] == 0)
        out["verify_diag"] = bool(okdiag)
        out["verify_nonedges_zero"] = bool(oknon)
        out["rank_upper"] = int(r)
    print(json.dumps({k: v for k, v in out.items() if k not in ("M", "assign_vectors")}), flush=True)
    return out


if __name__ == "__main__":
    r = int(sys.argv[1]) if len(sys.argv) > 1 else 5
    sec = float(sys.argv[2]) if len(sys.argv) > 2 else 60.0
    out = solve(r, sec)
    outpath = sys.argv[3] if len(sys.argv) > 3 else None
    if outpath:
        with open(outpath, "w") as fh:
            json.dump(out, fh, indent=1)
