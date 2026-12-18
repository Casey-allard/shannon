#!/usr/bin/env python3
"""Track M3 — 'frame-atom' quotient lift for G_712 = I u X u (10 frame-flip ports).

Atoms = classes of vertices of G with identical membership in (a) every Aut(C_7^5)-image of I_tandon / X_tandon
contained in G (all 367-independent 'frames' inside G), (b) the 7 baseR5 letter blocks.  Each atom lies in some
frame, hence is independent.  The atom quotient Q (atoms adjacent iff some vertex pair adjacent-or-equal; every atom
conflicts with itself) is a REFINEMENT of the baseR5 letter quotient, so
    alpha(G^m) >= alpha_w(Q^m) >= alpha_w(H_7^m)   (134,753 for m=2, 49,496,015 for m=3).
alpha_w(Q^m) is solved exactly with CP-SAT using clique constraints = products of maximal cliques of Q.
CLI: python m3_atom_quotient.py <G verts> <tag> <m> [time_limit] [workers]
"""
import itertools
import json
import os
import sys
import time

import numpy as np
from ortools.sat.python import cp_model

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from m2_build_frames import score_all, apply, load  # noqa: E402


def maximal_cliques(adj, verts):
    out = []

    def bk(R, P, X):
        if not P and not X:
            out.append(R)
            return
        u = max(P | X, key=lambda w: len(adj[w] & P))
        for v in list(P - adj[u]):
            bk(R + [v], P & adj[v], X & adj[v])
            P = P - {v}
            X = X | {v}

    bk([], set(verts), set())
    return out


def main():
    gpath, tag, m = sys.argv[1], sys.argv[2], int(sys.argv[3])
    tl = float(sys.argv[4]) if len(sys.argv) > 4 else 3600.0
    workers = int(sys.argv[5]) if len(sys.argv) > 5 else 8
    G = load(gpath)
    gi = {tuple(r): i for i, r in enumerate(G.tolist())}
    n = len(G)
    I = load(os.path.join(HERE, "data/I_tandon.txt"))
    X = load(os.path.join(HERE, "data/X_tandon.txt"))
    frames = []
    for bname, perm, sg, ov, ne in score_all({"I": I, "X": X}, G):
        for t in np.argwhere(ov >= 367):
            F = apply({"I": I, "X": X}[bname], perm, sg, t)
            frames.append(frozenset(gi[tuple(r)] for r in F.tolist()))
    frames = sorted(set(frames), key=lambda s: sorted(s))
    with open("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1b_q3/baseR5_data.json") as f:
        b5 = json.load(f)
    pw = 7 ** np.arange(5)
    blocks = []
    for k in ["tB5", "tS5", "tPH5", "tPV5", "tX05", "tXH5", "tXV5"]:
        P = np.zeros((len(b5[k]), 5), dtype=np.int64)
        idx = np.array(b5[k], dtype=np.int64)
        for j in range(5):
            P[:, j] = idx % 7
            idx //= 7
        blocks.append(frozenset(gi[tuple(r)] for r in P.tolist() if tuple(r) in gi))
    sets = frames + blocks
    sig = {}
    for v in range(n):
        key = tuple(int(v in s) for s in sets)
        sig.setdefault(key, []).append(v)
    atoms = sorted(sig.values(), key=lambda a: (-len(a), a))
    K = len(atoms)
    D = np.abs(G[:, None, :] - G[None, :, :])
    D = np.minimum(D, 7 - D)
    A = np.all(D <= 1, axis=2)
    for a in atoms:
        sub = A[np.ix_(a, a)] & ~np.eye(len(a), dtype=bool)
        assert not sub.any(), "atom not independent"
    Q = np.array([[bool(A[np.ix_(atoms[i], atoms[j])].any()) for j in range(K)] for i in range(K)])
    w = [len(a) for a in atoms]
    adj = {i: set(np.nonzero(Q[i])[0].tolist()) - {i} for i in range(K)}
    cl = maximal_cliques(adj, range(K))
    info = {"graph": gpath, "n": n, "frames_inside": len(frames), "atoms": K, "atom_sizes": w,
            "quotient_edges": int((Q.sum() - K) // 2), "maximal_cliques": len(cl)}
    print(json.dumps({k: v for k, v in info.items() if k != "atom_sizes"}), flush=True)
    # base solution from the 7 letter blocks: block tuples of the known optimum, lifted to atoms
    mdl = cp_model.CpModel()
    tup = list(itertools.product(range(K), repeat=m))
    x = {t: mdl.NewBoolVar("") for t in tup}
    for cs in itertools.product(cl, repeat=m):
        terms = [x[t] for t in itertools.product(*cs)]
        if len(terms) > 1:
            mdl.Add(sum(terms) <= 1)
    mdl.Maximize(sum(int(np.prod([w[k] for k in t])) * x[t] for t in tup))
    # hint: block-seed optimum (blocks are unions of atoms)
    with open(os.path.join(HERE, "m3/block_seeds.json")) as fh:
        bs = json.load(fh)
    if str(m) in bs:
        chosen = [tuple(t) for t in bs[str(m)]["tuples"]]
        atom_in_block = [[set(a) <= set(b) for b in blocks] for a in atoms]
        hint = set()
        for t in chosen:
            opts = [[i for i in range(K) if atom_in_block[i][t[k]]] for k in range(m)]
            hint.update(itertools.product(*opts))
        for t in tup:
            mdl.AddHint(x[t], 1 if t in hint else 0)
        info["hint_value"] = int(sum(np.prod([w[k] for k in t]) for t in hint))
    sol = cp_model.CpSolver()
    sol.parameters.max_time_in_seconds = tl
    sol.parameters.num_search_workers = workers
    t0 = time.time()
    st = sol.Solve(mdl)
    chosen = [list(t) for t in tup if sol.Value(x[t])]
    info.update({"m": m, "status": sol.StatusName(st), "value": int(round(sol.ObjectiveValue())),
                 "bound": float(sol.BestObjectiveBound()), "secs": time.time() - t0,
                 "gain_vs_367^m": int(round(sol.ObjectiveValue())) - 367 ** m})
    print(json.dumps({k: v for k, v in info.items() if k != "atom_sizes"}), flush=True)
    with open(os.path.join(HERE, f"m3/atomq_{tag}_m{m}.json"), "w") as f:
        json.dump({**info, "atoms": [list(map(int, a)) for a in atoms], "chosen_tuples": chosen}, f)


if __name__ == "__main__":
    main()
