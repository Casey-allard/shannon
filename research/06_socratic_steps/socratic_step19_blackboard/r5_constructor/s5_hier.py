"""Seat C builder step 5: generic restricted strong products of zone graphs (k-zone codes, k = 2,3,4,...).
A 'graph' = (labels: list of tuples of skeleton names, weights: exact ints, F: closed adjacency bool matrix).
Level-1 graph = zone graph S_m (dominated-pruned, levels <= L) + the isolated V-only all-B tail skeletons.
mis_product(Ga, Gb): CP-SAT weighted independent set of Ga x Gb restricted to top-Ka x top-Kb (+ seeds),
warm-started from a hint, then greedy extension over all of Va x Vb.
Products can be iterated (Gab := Ga x Gb restricted to IS + top pairs) to get 3-, 4-, ... zone codes.
usage: s5_hier.py PLAN.json   (see run plans in the report)"""
import sys, time, math, pickle, json, itertools, numpy as np
sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/r5_constructor")
from sk_lib import *
from ortools.sat.python import cp_model


def level1(L, m):
    with open(f"zg_L{L}_m{m}.pkl", "rb") as fh:
        z = pickle.load(fh)
    labels = [(name(*c),) for c in z["c"]]
    w = list(z["w"])
    tails = ["B" + "|V|B" * l for l in range(L + 1, m + 1)]
    for l in range(L + 1, m + 1):
        labels.append(("B" + "|V|B" * l,)); w.append(math.comb(m, l) * 8 ** l * 359 ** (m - l))
    n = len(w)
    F = np.zeros((n, n), bool)
    k = len(z["w"])
    F[:k, :k] = z["A"]
    F |= np.eye(n, dtype=bool)
    return {"labels": labels, "w": w, "F": F, "ms": (m,), "S1": list(z["S1"]) + list(range(k, n))}


def restrict(G, idx):
    idx = list(idx)
    return {"labels": [G["labels"][i] for i in idx], "w": [G["w"][i] for i in idx], "F": G["F"][np.ix_(idx, idx)], "ms": G["ms"]}


def product(Ga, Gb, pairs):
    a = np.array([p[0] for p in pairs]); b = np.array([p[1] for p in pairs])
    return {"labels": [Ga["labels"][i] + Gb["labels"][j] for i, j in pairs],
            "w": [Ga["w"][i] * Gb["w"][j] for i, j in pairs],
            "F": Ga["F"][np.ix_(a, a)] & Gb["F"][np.ix_(b, b)], "ms": Ga["ms"] + Gb["ms"]}


def mis_product(Ga, Gb, Ka, Kb, hint_pairs, tl, workers, log=print, greedy_thr=1e-10, add_hint_vertices=True, fallback=None):
    fa = np.array([float(x) for x in Ga["w"]]); fb = np.array([float(x) for x in Gb["w"]])
    oa = list(np.argsort(-fa)); ob = list(np.argsort(-fb))
    if add_hint_vertices:
        Va = list(dict.fromkeys([int(x) for x in oa[:Ka]] + [p[0] for p in hint_pairs]))
        Vb = list(dict.fromkeys([int(x) for x in ob[:Kb]] + [p[1] for p in hint_pairs]))
    else:
        Va = [int(x) for x in oa[:Ka]]; Vb = [int(x) for x in ob[:Kb]]
        sa_, sb_ = set(Va), set(Vb)
        hint_pairs = [p for p in hint_pairs if p[0] in sa_ and p[1] in sb_]
    pa = {v: k for k, v in enumerate(Va)}; pb = {v: k for k, v in enumerate(Vb)}
    Aa = Ga["F"][np.ix_(Va, Va)].copy(); np.fill_diagonal(Aa, False)
    Ab = Gb["F"][np.ix_(Vb, Vb)].copy(); np.fill_diagonal(Ab, False)
    cla = clique_cover(Aa); clb = clique_cover(Ab)
    na, nb = len(Va), len(Vb)
    md = cp_model.CpModel()
    X = [[md.NewBoolVar("") for _ in range(nb)] for _ in range(na)]
    for C1 in cla:
        if len(C1) == 1:
            Y = X[C1[0]]
        else:
            Y = []
            for j in range(nb):
                y = md.NewBoolVar(""); md.Add(sum(X[i][j] for i in C1) == y); Y.append(y)
        for C2 in clb:
            if len(C2) > 1:
                md.AddAtMostOne([Y[j] for j in C2])
    wa = [Ga["w"][v] for v in Va]; wb = [Gb["w"][v] for v in Vb]
    top = max(wa) * max(wb)
    md.Maximize(sum((wa[i] * wb[j] * 10 ** 13 // top) * X[i][j] for i in range(na) for j in range(nb)))
    hs = {(pa[i], pb[j]) for i, j in hint_pairs}
    for i in range(na):
        for j in range(nb):
            md.AddHint(X[i][j], 1 if (i, j) in hs else 0)
    sv = cp_model.CpSolver(); sv.parameters.num_workers = workers; sv.parameters.max_time_in_seconds = tl
    t0 = time.time(); st = sv.Solve(md)
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        ch = [(Va[i], Vb[j]) for i in range(na) for j in range(nb) if sv.Value(X[i][j])]
    else:
        ch = list(hint_pairs)
    wcp = sum(Ga["w"][i] * Gb["w"][j] for i, j in ch)
    whint = sum(Ga["w"][i] * Gb["w"][j] for i, j in hint_pairs)
    if wcp < whint:
        ch = list(hint_pairs)
    log(f"   CP-SAT {sv.StatusName(st)} na={na} nb={nb} cliques {len(cla)}x{len(clb)} pairs={len(ch)} {time.time()-t0:.0f}s gain_vs_hint={wcp/max(1,whint):.6f}")
    # greedy extension over all of Va x Vb
    thr = float(top) * greedy_thr
    cands = []
    for a in oa:
        if fa[a] * fb[ob[0]] < thr:
            break
        for b in ob:
            v = fa[a] * fb[b]
            if v < thr:
                break
            cands.append((v, int(a), int(b)))
    cands.sort(reverse=True)
    if fallback is not None:
        cands = [(fa[a] * fb[b], a, b) for a, b in sorted(fallback, key=lambda p: -fa[p[0]] * fb[p[1]])] + cands
    ca = np.array([p[0] for p in ch], dtype=int); cb = np.array([p[1] for p in ch], dtype=int)
    chs = set(ch); added = 0
    for v, a, b in cands:
        if (a, b) in chs or np.any(Ga["F"][a, ca] & Gb["F"][b, cb]):
            continue
        ca = np.append(ca, a); cb = np.append(cb, b); ch.append((a, b)); chs.add((a, b)); added += 1
    log(f"   greedy +{added} (of {len(cands)} candidates)")
    return ch


def weight(G, S):
    return sum(G["w"][i] for i in S)


def rate(W, m):
    return math.exp(math.log(W) / m)


def write_code(G, S, fn, note=""):
    with open(fn, "w") as fh:
        fh.write(f"# H6 {len(G['ms'])}-zone marked-skeleton code, zones {'+'.join(map(str, G['ms']))} {note}, builder W={weight(G, S)}\n")
        for i in S:
            fh.write(" || ".join(G["labels"][i]) + "\n")


def check_is(G, S):
    S = np.array(S)
    sub = G["F"][np.ix_(S, S)].copy(); np.fill_diagonal(sub, False)
    assert not sub.any(), "not independent"


def lns_product(Ga, Gb, X, iters, na=30, nb=30, sub_tl=10, workers=2, seed=0, log=print, top_frac=0.5, every=50, save=None):
    """Large-neighbourhood search for a weighted independent set X (list of (a,b)) of Ga x Gb.
    Each step frees the pairs inside Sa x Sb (Sa, Sb: heavy-biased random neighbourhoods) and re-solves
    exactly (CP-SAT) the MWIS of the pairs in Sa x Sb compatible with all fixed pairs."""
    rng = np.random.default_rng(seed)
    fa = np.array([float(x) for x in Ga["w"]]); fb = np.array([float(x) for x in Gb["w"]])
    pa_ = fa / fa.sum(); pb_ = fb / fb.sum()
    oa = np.argsort(-fa); ob = np.argsort(-fb)
    X = list(X); Wcur = sum(Ga["w"][a] * Gb["w"][b] for a, b in X)
    gains = 0
    for it in range(iters):
        def hood(G, o, f, used, n):
            S = set()
            # seed: a used vertex (prob 0.7) or a heavy vertex
            if used and rng.random() < 0.7:
                s = int(rng.choice(used))
            else:
                s = int(o[min(len(o) - 1, int(rng.exponential(len(o) * 0.05)))])
            S.add(s)
            nbr = np.nonzero(G["F"][s])[0]
            if len(nbr):
                pr = f[nbr] / f[nbr].sum()
                take = rng.choice(nbr, size=min(len(nbr), n // 2), replace=False, p=pr)
                S.update(int(x) for x in take)
            k = 0
            while len(S) < n and k < 10 * n:
                k += 1
                if rng.random() < top_frac:
                    S.add(int(o[min(len(o) - 1, int(rng.exponential(len(o) * 0.03)))]))
                elif used:
                    S.add(int(rng.choice(used)))
            return sorted(S)
        ua = sorted(set(a for a, b in X)); ub = sorted(set(b for a, b in X))
        Sa = hood(Ga, oa, fa, ua, na); Sb = hood(Gb, ob, fb, ub, nb)
        sa, sb = set(Sa), set(Sb)
        R = [(a, b) for a, b in X if a in sa and b in sb]
        Fx = [(a, b) for a, b in X if not (a in sa and b in sb)]
        fa_arr = np.array([p[0] for p in Fx], dtype=int); fb_arr = np.array([p[1] for p in Fx], dtype=int)
        # allowed pairs
        if len(Fx):
            blockA = Ga["F"][np.ix_(Sa, fa_arr)]  # |Sa| x |Fx|
            blockB = Gb["F"][np.ix_(Sb, fb_arr)]
            bad = (blockA.astype(np.float32) @ blockB.T.astype(np.float32)) > 0.5  # |Sa| x |Sb|
        else:
            bad = np.zeros((len(Sa), len(Sb)), bool)
        cand = [(i, j) for i in range(len(Sa)) for j in range(len(Sb)) if not bad[i, j]]
        if not cand:
            continue
        md = cp_model.CpModel()
        xv = {c: md.NewBoolVar("") for c in cand}
        Aa = Ga["F"][np.ix_(Sa, Sa)]; Ab = Gb["F"][np.ix_(Sb, Sb)]
        # pairwise conflicts among candidates via clique covers
        Aa0 = Aa.copy(); np.fill_diagonal(Aa0, False); Ab0 = Ab.copy(); np.fill_diagonal(Ab0, False)
        cla = clique_cover(Aa0); clb = clique_cover(Ab0)
        for C1 in cla:
            for C2 in clb:
                lits = [xv[(i, j)] for i in C1 for j in C2 if (i, j) in xv]
                if len(lits) > 1:
                    md.AddAtMostOne(lits)
        wl = {c: Ga["w"][Sa[c[0]]] * Gb["w"][Sb[c[1]]] for c in cand}
        top = max(wl.values())
        md.Maximize(sum((wl[c] * 10 ** 12 // top) * xv[c] for c in cand))
        posa = {v: k for k, v in enumerate(Sa)}; posb = {v: k for k, v in enumerate(Sb)}
        Rl = {(posa[a], posb[b]) for a, b in R}
        for c in cand:
            md.AddHint(xv[c], 1 if c in Rl else 0)
        sv = cp_model.CpSolver(); sv.parameters.num_workers = workers; sv.parameters.max_time_in_seconds = sub_tl
        st = sv.Solve(md)
        if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            continue
        new = [(Sa[i], Sb[j]) for (i, j) in cand if sv.Value(xv[(i, j)])]
        wn = sum(Ga["w"][a] * Gb["w"][b] for a, b in new); wr = sum(Ga["w"][a] * Gb["w"][b] for a, b in R)
        if wn > wr:
            X = Fx + new; Wcur += wn - wr; gains += 1
            log(f"   lns it {it}: +{(wn - wr) / Wcur:.3e} rel  (|X|={len(X)})")
        if every and it % every == 0:
            log(f"   lns it {it}: W = {Wcur}")
            if save is not None and it % (every * 10) == 0:
                save(X)
    return X
