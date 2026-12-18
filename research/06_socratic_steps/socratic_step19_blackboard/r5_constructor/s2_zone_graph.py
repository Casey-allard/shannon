"""Seat C builder step 2: zone graph S_{m_z} (levels <= L), weights, domination, 1-zone MWIS.
usage: s2_zone_graph.py L mz [tl]   -> writes zg_L{L}_m{mz}.npz (pruned graph) and prints 1-zone optimum"""
import sys, time, math, pickle, numpy as np
sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/r5_constructor")
from sk_lib import *
from ortools.sat.python import cp_model


def zone_graph(L, mz):
    d = np.load(f"skg_L{L}.npz")
    M, T, Larr, Garr = d["M"], d["T"], d["Larr"], d["Garr"]
    ok = np.nonzero((np.diag(M) > mz) & (T <= mz))[0]
    c = [(tuple(int(x) for x in Larr[k, :T[k]]), tuple(int(x) for x in Garr[k, :T[k] + 1])) for k in ok]
    A = M[np.ix_(ok, ok)] <= mz
    np.fill_diagonal(A, False)
    w = [skel_weight(l, g, mz) for l, g in c]
    return c, A, w


def mwis(A, w, tl=60, workers=12, hint=None):
    n = len(w)
    md = cp_model.CpModel(); x = [md.NewBoolVar("") for _ in range(n)]
    for u, v in np.argwhere(np.triu(A, 1)):
        md.AddBoolOr([x[u].Not(), x[v].Not()])
    top = max(w)
    md.Maximize(sum((w[i] * 10 ** 12 // top) * x[i] for i in range(n)))
    if hint is not None:
        for i in range(n):
            md.AddHint(x[i], 1 if i in hint else 0)
    sv = cp_model.CpSolver(); sv.parameters.num_workers = workers; sv.parameters.max_time_in_seconds = tl
    st = sv.Solve(md)
    S = [i for i in range(n) if sv.Value(x[i])]
    return S, sv.StatusName(st)


if __name__ == "__main__":
    L, mz = int(sys.argv[1]), int(sys.argv[2]); tl = float(sys.argv[3]) if len(sys.argv) > 3 else 120
    t0 = time.time()
    c, A, w = zone_graph(L, mz)
    alive = dominate(A, w)
    idx = np.nonzero(alive)[0]
    c2 = [c[i] for i in idx]; A2 = A[np.ix_(idx, idx)]; w2 = [w[i] for i in idx]
    print(f"L={L} mz={mz}: self-feasible {len(c)}, after domination {len(c2)}, edges {A2.sum()//2}, {time.time()-t0:.1f}s", flush=True)
    import json, glob
    hint = set()
    nm2 = {name(*c2[i]): i for i in range(len(c2))}
    for f in ["/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/track_p/skel_T4_m12.json"] + (["/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/track_p/skel_T3_m12.json"] if L == 3 else []):
        with open(f) as fh_:
            fam = json.load(fh_)["chosen"]
        hs = set()
        for l, g in fam:
            s = g[0] + "".join("|" + a + "|" + b for a, b in zip(l, g[1:]))
            if s in nm2:
                hs.add(nm2[s])
        if len(hs) > len(hint) and len(hs) == len([1 for l, g in fam if len(l) <= L]):
            hint = hs
    print(f" Track P hint: {len(hint)} skeletons present", flush=True)
    S, st = mwis(A2, w2, tl, workers=int(__import__('os').environ.get('CW', '12')), hint=hint if hint else None)
    tail = tail_weight(mz, L)
    a1 = sum(w2[i] for i in S)
    tot = a1 + tail
    print(f" 1-zone {st}: |S|={len(S)} alpha_core={a1} tail={tail} total={tot} rate={math.exp(math.log(tot)/mz):.6f}")
    for i in sorted(S, key=lambda i: -w2[i]):
        print("   ", name(*c2[i]), w2[i])
    with open(f"zg_L{L}_m{mz}.pkl", "wb") as fh:
        pickle.dump({"c": c2, "A": A2, "w": w2, "S1": S, "st1": st, "tail": tail, "L": L, "mz": mz}, fh)
