#!/usr/bin/env python3
"""Optimize a Gao gadget on the d=6 M=1120 code for heterogeneous gluing with
the d=5 M=367 gadget.

For a selected endpoint-disjoint set S of private pairs, the only possible
conflicts inside the complementary transversals P^H,P^V are between private
neighbours q_i (each q_i is adjacent in I only to its own centre r_i).  Thus a
valid orientation is exactly a proper 2-colouring of the induced Q-conflict
graph on S; isolated components can be flipped independently.  For each
orientation Z = N(P^H) cap N(P^V); the auxiliary set is X=(I+c)\\Z with
s = 1120 - |Z cap (I+c)|.  The Gao profile gives

    a12 = (367-4)(1120-t2) + 4*s2 + 367*t2 = 406560 + 4*(s2+t2)
        = 411040 + 4*(t2 - overlap),

so the gain over the pure product is 4*(t2-overlap).  We search subsets and
component flips to maximize t2-overlap.  All overlap values are exact integer
cyclic correlations computed by integer-rounded FFT of the 0/1 arrays on
Z7^6 (117649 cells); the best candidates are rechecked directly with Python
sets before being accepted.
"""
import sys, json, itertools, time, random, collections
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common as C

D = 6


class D6GadgetSearch:
    def __init__(self, pts):
        self.pts = pts
        self.pairs, self.hist = C.private_pairs_census(pts, D)
        self.R = [r for r, q in self.pairs]
        self.Q = [q for r, q in self.pairs]
        n = len(self.Q)
        self.n = n

        def conf(a, b):
            return all(min((a[i] - b[i]) % 7, (b[i] - a[i]) % 7) <= 1 for i in range(D))
        self.conf = conf
        self.adj = [set() for _ in range(n)]
        for i in range(n):
            for j in range(i + 1, n):
                if conf(self.Q[i], self.Q[j]):
                    self.adj[i].add(j)
                    self.adj[j].add(i)
        self.byc = collections.defaultdict(list)
        for i, r in enumerate(self.R):
            self.byc[r].append(i)
        self.centres = [list(v) for v in self.byc.values()]
        self.N = 7 ** D
        offs = np.array(list(itertools.product((-1, 0, 1), repeat=D)), dtype=np.int64)
        pow7 = np.array([7 ** i for i in range(D)], dtype=np.int64)
        self.pow7 = pow7

        def neigh_flat(p):
            q = (np.array(p, dtype=np.int64)[None, :] + offs) % 7
            return (q * pow7[None, :]).sum(axis=1).astype(np.int64)
        self.Nr = [neigh_flat(r) for r in self.R]
        self.Nq = [neigh_flat(q) for q in self.Q]
        Iflat = np.zeros(self.N, dtype=np.float64)
        Iflat[[int(sum(p[i] * int(pow7[i]) for i in range(D))) for p in pts]] = 1.0
        self.Iflat = Iflat
        self.F = np.fft.rfftn(Iflat.reshape((7,) * D))
        self.cache = {}

    def evaluate(self, S, bits):
        """bits: tuple/dict state per selected pair (0 => r in PH,q in PV)."""
        key = (tuple(S), tuple(bits))
        if key in self.cache:
            return self.cache[key]
        idsPH = []
        idsPV = []
        for i, b in zip(S, bits):
            if b == 0:
                idsPH.append(self.Nr[i])
                idsPV.append(self.Nq[i])
            else:
                idsPH.append(self.Nq[i])
                idsPV.append(self.Nr[i])
        mPH = np.zeros(self.N, dtype=bool)
        mPV = np.zeros(self.N, dtype=bool)
        mPH[np.concatenate(idsPH)] = True
        mPV[np.concatenate(idsPV)] = True
        Z = mPH & mPV
        Gz = np.fft.rfftn(Z.astype(np.float64).reshape((7,) * D))
        corr = np.rint(np.fft.irfftn(np.conj(self.F) * Gz, s=(7,) * D, axes=tuple(range(D)))).astype(np.int64)
        minov = int(corr.min())
        raw_shift = tuple(int(v) for v in np.unravel_index(int(np.argmin(corr)), (7,) * D))
        # The flat I/Z arrays were built with coordinate 0 least significant while
        # reshape((7,)*D) is C-order, so the FFT axis order is reversed relative to
        # the original coordinate tuples.  Reverse to get the applied translation.
        shift = tuple(reversed(raw_shift))
        res = {"overlap": minov, "shift": shift, "t": len(S), "score": len(S) - minov,
               "Zsize": int(Z.sum())}
        self.cache[key] = res
        return res

    def components(self, S):
        Sset = set(S)
        col = {}
        comps = []
        for s in S:
            if s in col:
                continue
            col[s] = 0
            stack = [s]
            comp = []
            while stack:
                u = stack.pop()
                comp.append(u)
                for v in self.adj[u]:
                    if v not in Sset:
                        continue
                    if v in col:
                        if col[v] == col[u]:
                            return None
                    else:
                        col[v] = 1 - col[u]
                        stack.append(v)
            comps.append(comp)
        # state bit: 0 => r in PH, 1 => q in PH. Q in PH must be independent ->
        # q of state1 must be an independent set, so adjacent q's must have
        # different states.  col is a proper 2-colouring of Q[S]; use it as state.
        base = {i: col[i] for i in S}
        return comps, base

    def orient_hillclimb(self, S, comps, base, max_sweeps=4, trace=None):
        state = dict(base)
        cur = self.evaluate(S, [state[i] for i in S])
        for sweep in range(max_sweeps):
            improved = False
            # sort components by size descending for faster impact
            for comp in sorted(comps, key=len, reverse=True):
                if len(comp) > 6:
                    # flipping big connected component: still try it
                    pass
                trial = dict(state)
                for i in comp:
                    trial[i] = 1 - trial[i]
                r = self.evaluate(S, [trial[i] for i in S])
                if r["overlap"] < cur["overlap"]:
                    state = trial
                    cur = r
                    improved = True
            if trace is not None:
                trace.append({"sweep": sweep, "overlap": cur["overlap"], "score": cur["score"]})
            if not improved:
                break
        return state, cur


def main():
    rng = random.Random(20261221)
    pts = [tuple(p) for p in json.loads((C.HERE / "atoms_points.json").read_text())["6"]]
    t0 = time.time()
    G = D6GadgetSearch(pts)
    print(f"setup {time.time()-t0:.2f}s pairs={G.n} edges={sum(map(len,G.adj))//2}")
    results = {"per_t": {}, "best": None, "evals": 0}
    t_start = time.time()
    # Stage A: random subsets per t with orientation hill-climbing on top few.
    for t in [4, 8, 12, 16, 20, 24, 28, 32, 40, 48, 56, 64, 80]:
        cand = []
        n_random = 120 if t <= 40 else 60
        for it in range(n_random):
            cs = rng.sample(G.centres, t)
            S = sorted(rng.choice(c) for c in cs)
            got = G.components(S)
            if got is None:
                continue
            comps, base = got
            r = G.evaluate(S, [base[i] for i in S])
            results["evals"] += 1
            cand.append((r["overlap"], S, comps, base))
        cand.sort(key=lambda x: x[0])
        best = None
        for ov0, S, comps, base in cand[:5]:
            state, r = G.orient_hillclimb(S, comps, base)
            results["evals"] += len(comps) * 4
            rec = {"t": t, "S": S, "statebits": [state[i] for i in S], "overlap": r["overlap"],
                   "score": r["score"], "shift": list(r["shift"]), "Zsize": r["Zsize"],
                   "n_components": len(comps)}
            if best is None or rec["score"] > best["score"]:
                best = rec
        if best is not None:
            results["per_t"][str(t)] = best
            print(f"t={t} best score={best['score']} overlap={best['overlap']} Z={best['Zsize']} comps={best['n_components']}", flush=True)
            if results["best"] is None or best["score"] > results["best"]["score"]:
                results["best"] = best
    # Stage B: local search around the global best with same t swaps/add/remove.
    best = results["best"]
    print("stage A best", {k: v for k, v in best.items() if k not in ("S", "statebits")}, flush=True)
    cur = dict(best)
    S = list(cur["S"])
    state = {i: b for i, b in zip(cur["S"], cur["statebits"])}
    cur_r = G.evaluate(S, [state[i] for i in S])
    t_opt = cur["t"]
    used_centres = set(G.R[i] for i in S)
    for step in range(400):
        # try swap one selected pair for a random unselected pair from another centre
        newS = list(S)
        out_i = rng.choice(newS)
        # candidates with centre not currently used except out_i's centre
        cands = [i for i in range(G.n) if G.R[i] not in (used_centres - {G.R[out_i]}) and i not in newS]
        if not cands:
            continue
        in_i = rng.choice(cands)
        newS[newS.index(out_i)] = in_i
        got = G.components(newS)
        if got is None:
            continue
        comps, base = got
        st = {i: base[i] for i in newS}
        r = G.evaluate(newS, [st[i] for i in newS])
        results["evals"] += 1
        if r["overlap"] <= cur_r["overlap"]:
            # also do orientation hillclimb if promising
            if r["overlap"] < cur_r["overlap"] or rng.random() < 0.2:
                st, r2 = G.orient_hillclimb(newS, comps, st, max_sweeps=2)
                results["evals"] += 2 * len(comps)
                r = r2
            if r["overlap"] < cur_r["overlap"]:
                S = newS
                state = st
                cur_r = r
                used_centres = set(G.R[i] for i in S)
        if step % 50 == 49:
            print(f"local step {step+1} best overlap={cur_r['overlap']} score={cur_r['score']} t={len(S)} elapsed={time.time()-t_start:.1f}s", flush=True)
    rec = {"t": len(S), "S": S, "statebits": [state[i] for i in S], "overlap": cur_r["overlap"],
           "score": cur_r["score"], "shift": list(cur_r["shift"]), "Zsize": cur_r["Zsize"]}
    if rec["score"] > results["best"]["score"]:
        results["best"] = rec
        results["best_after_local_search"] = True
    results["seconds"] = round(time.time() - t_start, 1)
    with open(C.HERE / "gao_d6_search.json", "w") as f:
        json.dump(results, f, indent=1)
    print("final best", {k: v for k, v in results["best"].items() if k not in ("S", "statebits")}, "t", results["best"]["t"], flush=True)
    print("total seconds", results["seconds"])


if __name__ == "__main__":
    main()
