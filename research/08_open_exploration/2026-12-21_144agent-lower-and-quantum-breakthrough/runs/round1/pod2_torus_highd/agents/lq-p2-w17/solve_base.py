#!/usr/bin/env python3
"""Solve independent-set on base graph G/K (rank r) for a chosen valid H (k=4).

For a K-stabilized F: any independent set I in G=F7^6 projects injectively to
an independent set J in G/K, and conversely picking one representative per
coset of J gives an independent set I of the same size.  Then
C = pi_H^{-1}(I) has |C| = 7^4 * |I| and is a valid Z_7^10 code.

Usage: python3 solve_base.py <candidate_index_or_|F|> <seconds> [seed]
"""
from __future__ import annotations
import json, sys, time, random
import numpy as np

sys.path.insert(0, __file__.rsplit("/", 1)[0])
import quot, ig

D, T = 10, 6
N = 7 ** T


def fast_rank(M):
    A = np.array(M, dtype=np.int64) % 7
    if len(A) == 0:
        return 0, A
    r = 0
    ncol = A.shape[1]
    for c in range(ncol):
        idx = np.flatnonzero(A[r:, c])
        if len(idx) == 0:
            continue
        p = r + int(idx[0])
        A[[r, p]] = A[[p, r]]
        inv = pow(int(A[r, c]), -1, 7)
        A[r] = (A[r] * inv) % 7
        mask = A[:, c] != 0
        mask[r] = False
        A[mask] = (A[mask] - A[mask, c][:, None] * A[r][None, :]) % 7
        r += 1
        if r == len(A):
            break
    return r, A[:r]


def nullspace(M, ncol=6):
    """Return RREF rows of nullspace basis on the right; M is (r,ncol)."""
    M = np.array(M, dtype=np.int64) % 7
    piv = []
    rr = 0
    for c in range(ncol):
        idx = np.flatnonzero(M[rr:, c])
        if len(idx) == 0:
            continue
        p = rr + int(idx[0])
        M[[rr, p]] = M[[p, rr]]
        inv = pow(int(M[rr, c]), -1, 7)
        M[rr] = (M[rr] * inv) % 7
        for i in range(len(M)):
            if i != rr and M[i, c]:
                M[i] = (M[i] - int(M[i, c]) * M[rr]) % 7
        piv.append(c)
        rr += 1
        if rr == len(M):
            break
    free = [c for c in range(ncol) if c not in piv]
    Kb = []
    for f in free:
        x = np.zeros(ncol, dtype=np.int64)
        x[f] = 1
        for i, c in enumerate(piv):
            x[c] = (-M[i, f]) % 7
        Kb.append(x % 7)
    return np.array(Kb, dtype=np.int64)


def build_base(rows, pivots, nonpiv, F):
    """Return dict with K basis, basefree, Fl (base connection set), base graph."""
    ind = np.zeros(N)
    ind[F] = 1.0
    ev = np.fft.fftn(ind.reshape((7,) * T)).real
    nz = np.flatnonzero(np.abs(ev) > 1e-6)
    sd = ig.digits_of(nz)
    r, R = fast_rank(sd)
    Kb = nullspace(R, 6)  # dim 6-r, rows in G digit coords
    # RREF K for quotient
    Kr = Kb.copy()
    kpiv = []
    rr = 0
    for c in range(T):
        idx = np.flatnonzero(Kr[rr:, c])
        if len(idx) == 0:
            continue
        p = rr + int(idx[0])
        Kr[[rr, p]] = Kr[[p, rr]]
        inv = pow(int(Kr[rr, c]), -1, 7)
        Kr[rr] = (Kr[rr] * inv) % 7
        for i in range(len(Kr)):
            if i != rr and Kr[i, c]:
                Kr[i] = (Kr[i] - int(Kr[i, c]) * Kr[rr]) % 7
        kpiv.append(c)
        rr += 1
        if rr == len(Kr):
            break
    basefree = [c for c in range(T) if c not in kpiv]

    def qmap(Dg):
        V = np.array(Dg, dtype=np.int64) % 7
        V = V.copy()
        for i, p in enumerate(kpiv):
            cc = V[:, p]
            V = (V - cc[:, None] * Kr[i][None, :]) % 7
        lab = np.zeros(len(V), dtype=np.int64)
        for j in basefree:
            lab = lab * 7 + V[:, j]
        return lab

    Fd = ig.digits_of(F)
    Fl = np.unique(qmap(Fd))
    rdim = len(basefree)
    Nb = 7 ** rdim
    Wb = np.array([7 ** (rdim - 1 - j) for j in range(rdim)], dtype=np.int64)
    Fb = ig.digits_of(Fl, t=rdim)
    Bd = ig.digits_of(np.arange(Nb, dtype=np.int64), t=rdim)
    # adjacency: neighbor rows (Nb, m) labels
    nbr = ((Bd[:, None, :] + Fb[None, :, :]) % 7) @ Wb
    return {"rank": rdim, "Nb": Nb, "Kb": Kb, "Kr": Kr, "kpiv": kpiv,
            "basefree": basefree, "Fl": Fl, "Fb": Fb, "Bd": Bd, "Wb": Wb,
            "nbr": nbr, "nonpiv": nonpiv, "F": F}


def greedy_base(B, rng, forbidden=None):
    Nb = B["Nb"]
    nbr = B["nbr"]
    allowed = np.ones(Nb, dtype=bool)
    if forbidden is not None:
        for u in forbidden:
            allowed[u] = False
            allowed[nbr[u]] = False
    S = list(forbidden) if forbidden is not None else []
    while True:
        cand = np.flatnonzero(allowed)
        if len(cand) == 0:
            break
        v = int(cand[rng.randrange(len(cand))])
        S.append(v)
        allowed[v] = False
        allowed[nbr[v]] = False
    return S


def main():
    cands = json.load(open("sample_H_k4_rank.json"))
    key = sys.argv[1] if len(sys.argv) > 1 else "minF_rank4"
    budget = float(sys.argv[2]) if len(sys.argv) > 2 else 20.0
    seed = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    if key.isdigit():
        cand = [c for c in cands if c["|F|"] == int(key)][0]
    elif key == "minF_rank4":
        r4 = [c for c in cands if c["rank"] == 4]
        r4.sort(key=lambda c: c["|F|"])
        cand = r4[0]
    else:
        cand = [c for c in cands if str(c.get("name")) == key][0]
    rows = np.array(cand["rows"], dtype=np.int64) % 7
    pivots = cand["pivots"]
    nonpiv = cand["nonpiv"]
    F, nonpiv2, _ = quot.image_F(rows, pivots)
    assert nonpiv2 == nonpiv, (nonpiv2, nonpiv)
    assert quot.h_avoids_cube(rows)
    B = build_base(rows, pivots, nonpiv, F)
    print(f"cand |F|={cand['|F|']} rank={B['rank']} Nb={B['Nb']} |Fl|={len(B['Fl'])} "
          f"deg={len(B['Fl'])-1}", flush=True)
    rng = random.Random(seed)
    t0 = time.time()
    runs = 0
    best = []
    # random restarts + ILS destroy/repair
    cur = []
    while time.time() - t0 < budget:
        if runs == 0 or len(cur) == 0 or rng.random() < 0.15:
            cur = greedy_base(B, rng)
            runs += 1
        else:
            # destroy random subset, repair
            k = rng.choice([1, 1, 2, 2, 3, 4])
            if len(cur) <= k:
                continue
            keep = list(cur)
            rng.shuffle(keep)
            removed = keep[:k]
            kept = keep[k:]
            cur = greedy_base(B, rng, forbidden=kept)
            runs += 1
        if len(cur) > len(best):
            best = list(cur)
            out = {"cand_|F|": cand["|F|"], "rank": B["rank"], "Nb": B["Nb"],
                   "H_rows": [[int(x) for x in r] for r in rows],
                   "pivots": [int(x) for x in pivots], "nonpiv": [int(x) for x in nonpiv],
                   "K_basis": [[int(x) for x in r] for r in B["Kb"]],
                   "basefree": [int(x) for x in B["basefree"]],
                   "I_base": sorted(int(x) for x in best), "size": len(best),
                   "F_size": len(F), "seed": seed}
            with open("best_base_I.json", "w") as fh:
                json.dump(out, fh, indent=1)
            print(f"t={time.time()-t0:.1f} runs={runs} NEW BEST |J|={len(best)} "
                  f"M={len(best)*2401}", flush=True)
    print("done best", len(best), "runs", runs, "M", len(best) * 2401)


if __name__ == "__main__":
    main()
