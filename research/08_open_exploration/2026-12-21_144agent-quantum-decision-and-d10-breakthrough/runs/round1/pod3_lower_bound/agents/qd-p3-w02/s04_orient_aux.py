#!/usr/bin/env python3
"""s04: exhaustive orientation census and auxiliary-X optimization.

For the canonical PS gadget (t=8) and the w07 seed gadget (t<=7) we:
  * enumerate all complementary-transversal orientations and check independence;
  * for every valid orientation compute Z = N(PH) cap N(PV);
  * optimize s = |(I+c) \\ Z| over ALL 7^5 translations c (exact convolution);
  * compute the resulting d=10 Gao binary size a12 = (367-t)^2 + 2 t s;
  * bounded heuristic local search for a larger independent X inside V \\ Z.
"""
import itertools
import json
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gaolib as G

OUT = G.ROOT / "out"
N5 = 7 ** 5


def build_neigh_idx():
    """NEIGH_IDX[v] = 243 indices of the closed neighborhood of v (big-endian base7)."""
    coords = np.zeros((N5, 5), dtype=np.int64)
    v = np.arange(N5, dtype=np.int64)
    for c in range(4, -1, -1):
        coords[:, c] = v % 7
        v //= 7
    offs = np.array(list(itertools.product((-1, 0, 1), repeat=5)), dtype=np.int64)  # (243,5)
    idx = np.zeros((N5, 243), dtype=np.int32)
    for i, off in enumerate(offs):
        sh = (coords + off) % 7
        col = np.zeros(N5, dtype=np.int64)
        for c in range(5):
            col = col * 7 + sh[:, c]
        idx[:, i] = col
    return idx, coords


def nmask(pts_idx, NEIGH_IDX):
    m = np.zeros(N5, dtype=bool)
    if len(pts_idx):
        m[NEIGH_IDX[pts_idx].ravel()] = True
    return m


def pts_to_idx(pts):
    idx = np.zeros(len(pts), dtype=np.int64)
    for c in range(5):
        idx = idx * 7 + np.array([int(p[c]) for p in pts], dtype=np.int64)
    return idx


def idx_to_pts(idx):
    idx = np.asarray(idx, dtype=np.int64)
    out = np.zeros((len(idx), 5), dtype=np.int64)
    v = idx.copy()
    for c in range(4, -1, -1):
        out[:, c] = v % 7
        v //= 7
    return out


def main():
    t0 = time.time()
    NEIGH_IDX, COORDS = build_neigh_idx()
    print("built NEIGH_IDX in %.2fs" % (time.time() - t0))

    can = G.load_canonical_gadget()
    w07 = G.load_w07_gadget()

    rep = {}

    # ---------------- canonical gadget: 2^8 orientations ----------------
    pairs = can["pairs"]  # (r,q) 8
    I = can["I"]
    I_idx = pts_to_idx(I)
    I_set = set(I)
    A = np.zeros(N5, dtype=np.float64)
    A[I_idx] = 1.0
    FA = np.fft.fftn(A)
    can_orient = []
    best_can = None
    t1 = time.time()
    for bits in range(1 << 8):
        PH, PV = [], []
        for i, (r, q) in enumerate(pairs):
            if (bits >> i) & 1:
                PH.append(r); PV.append(q)
            else:
                PH.append(q); PV.append(r)
        PH_idx = pts_to_idx(PH)
        PV_idx = pts_to_idx(PV)
        okH = G.is_independent(PH, 5)
        okV = G.is_independent(PV, 5)
        if not (okH and okV):
            continue
        NPH = nmask(PH_idx, NEIGH_IDX)
        NPV = nmask(PV_idx, NEIGH_IDX)
        Z = NPH & NPV
        zsize = int(Z.sum())
        B = Z.astype(np.float64)
        FB = np.fft.fftn(B)
        corr = np.fft.ifftn(FA * np.conj(FB)).real
        ov = np.rint(corr).astype(np.int64).ravel()
        mn, mx = int(ov.min()), int(ov.max())
        cstar = int(np.argmin(ov))
        s_best = 367 - mn
        # verify exact overlap for argmin by set computation
        cvec = idx_to_pts([cstar])[0]
        Zset = set(map(tuple, idx_to_pts(np.flatnonzero(Z))))
        exact_ov = sum(1 for x in I if tuple((x[j] + int(cvec[j])) % 7 for j in range(5)) in Zset)
        assert exact_ov == mn, (exact_ov, mn)
        arec = {
            "bits": int(bits), "Z_size": zsize, "translate_min_overlap": mn,
            "translate_max_s": s_best, "best_shift": [int(x) for x in cvec],
        }
        can_orient.append(arec)
        if best_can is None or s_best > best_can[0]:
            best_can = (s_best, bits, mn, zsize)
    print("canonical: valid orientations", len(can_orient), "/256",
          " best translate s =", best_can[0], " (bits", best_can[1], ", overlap", best_can[2], ")",
          " time %.1fs" % (time.time() - t1))
    rep["canonical_orientations"] = {
        "t": 8, "n_orientations": 256, "n_valid": len(can_orient),
        "best_translate_s": best_can[0],
        "best_d10_a12": (367 - 8) ** 2 + 2 * 8 * best_can[0],
        "min_Z_size": min(r["Z_size"] for r in can_orient),
        "max_Z_size": max(r["Z_size"] for r in can_orient),
        "records": can_orient,
    }

    # ---------------- w07 seed gadget: the 1322 valid partial orientations ----------------
    w07pairs = list(zip(w07["R"], w07["Q"]))  # selected only; need all 7 pairs
    # all 7 private pairs from raw
    rawpairs = [(tuple(int(v) for v in a), tuple(int(v) for v in b)) for a, b in w07["raw"]["private_pairs_all"]]
    I2 = w07["I"]
    I2_idx = pts_to_idx(I2)
    A2 = np.zeros(N5, dtype=np.float64)
    A2[I2_idx] = 1.0
    FA2 = np.fft.fftn(A2)
    states = w07["raw"]["valid_partial_orientations"]
    print("w07 valid partial orientations:", len(states))
    w07_orient = []
    best_by_t = {}
    t1 = time.time()
    for rec in states:
        state = rec["state"]
        sel = [i for i in range(7) if state[i] > 0]
        t = len(sel)
        PH = [rawpairs[i][0] if state[i] == 1 else rawpairs[i][1] for i in sel]
        PV = [rawpairs[i][1] if state[i] == 1 else rawpairs[i][0] for i in sel]
        # PH/PV independence is guaranteed by w07 enumeration; re-check
        assert G.is_independent(PH, 5) and G.is_independent(PV, 5)
        NPH = nmask(pts_to_idx(PH), NEIGH_IDX)
        NPV = nmask(pts_to_idx(PV), NEIGH_IDX)
        Z = NPH & NPV
        zsize = int(Z.sum())
        B = Z.astype(np.float64)
        corr = np.fft.ifftn(FA2 * np.conj(np.fft.fftn(B))).real
        ov = np.rint(corr).astype(np.int64).ravel()
        mn = int(ov.min())
        cstar = int(np.argmin(ov))
        s_best = 367 - mn
        a12 = (367 - t) ** 2 + 2 * t * s_best
        arec = {"state": state, "t": t, "Z_size": zsize, "min_overlap": mn,
                "max_s": s_best, "best_shift": [int(x) for x in idx_to_pts([cstar])[0]],
                "a12": int(a12)}
        w07_orient.append(arec)
        if t not in best_by_t or a12 > best_by_t[t]["a12"]:
            best_by_t[t] = arec
    print("w07 seed: processed", len(w07_orient), "in %.1fs" % (time.time() - t1))
    summary_t = {int(k): {"max_s": v["max_s"], "max_a12": v["a12"],
                          "Z_size": v["Z_size"], "state": v["state"]}
                 for k, v in sorted(best_by_t.items())}
    best_a = max(v["a12"] for v in best_by_t.values())
    print("w07 best-by-t:", json.dumps(summary_t, indent=1))
    print("w07 best d10 a12 over all partial orientations & translates:", best_a)
    rep["w07_orientations"] = {
        "n_valid": len(w07_orient), "best_by_t": summary_t,
        "best_a12": int(best_a),
        "note": "X restricted to full translates of I minus Z; exact min overlap via FFT convolution verified at the argmin shift.",
    }

    # ---------------- bounded heuristic: can an independent X in V\\Z exceed 367? ----------------
    # Bucketed 1-swap plateau local search on the allowed region V\\Z starting from the
    # best known independent set (size 367).  Invariant: cnt[w] is the exact number of
    # X-neighbours for every allowed vertex w not currently in X.  A cnt==0 vertex is
    # directly addable; a cnt==1 vertex allows a 1-for-1 plateau swap.
    t1 = time.time()
    heur = {}
    rng = np.random.default_rng(20261221)

    def orient_from(PHlist, pairs):
        PHset = set(PHlist)
        bits = 0
        for i, (r, q) in enumerate(pairs):
            if r in PHset:
                bits |= (1 << i)
        return bits

    paper_bits = orient_from(can["PH"], pairs)
    cand_bits = sorted(set([paper_bits, best_can[1]]))
    for bits in cand_bits:
        PH, PV = [], []
        for i, (r, q) in enumerate(pairs):
            if (bits >> i) & 1:
                PH.append(r); PV.append(q)
            else:
                PH.append(q); PV.append(r)
        Z = nmask(pts_to_idx(PH), NEIGH_IDX) & nmask(pts_to_idx(PV), NEIGH_IDX)
        allowed = ~Z
        if bits == paper_bits:
            X = can["X"]
        else:
            corr = np.fft.ifftn(FA * np.conj(np.fft.fftn(Z.astype(np.float64)))).real
            cstar = int(np.argmin(np.rint(corr).ravel()))
            cvec = idx_to_pts([cstar])[0]
            Zset = set(map(tuple, idx_to_pts(np.flatnonzero(Z))))
            X = [tuple((x[j] + int(cvec[j])) % 7 for j in range(5)) for x in I]
            X = [x for x in X if x not in Zset]
        assert G.is_independent(X, 5)
        inX = np.zeros(N5, dtype=bool)
        inX[pts_to_idx(X)] = True
        assert not np.any(inX & Z)
        cnt = np.zeros(N5, dtype=np.int32)
        for u in np.flatnonzero(inX):
            cnt[NEIGH_IDX[int(u)]] += 1
        CAP = 3
        buckets = [set() for _ in range(CAP + 1)]
        for v in np.flatnonzero(allowed & ~inX):
            buckets[min(int(cnt[v]), CAP)].add(int(v))
        size = int(inX.sum())
        best_size = size
        swaps = 0
        growths = 0
        MAXSW = 200000
        for it in range(MAXSW):
            if buckets[0]:
                v = buckets[0].pop()
                if inX[v] or not allowed[v] or cnt[v] != 0:
                    continue
                inX[v] = True
                for w in NEIGH_IDX[v]:
                    w = int(w)
                    if w == v or not allowed[w] or inX[w]:
                        continue
                    old = min(int(cnt[w]), CAP)
                    buckets[old].discard(w)
                    cnt[w] += 1
                    buckets[min(int(cnt[w]), CAP)].add(w)
                size += 1
                growths += 1
                if size > best_size:
                    best_size = size
                    print("  heuristic bits", bits, "new X size", best_size, "growth at swap", swaps, flush=True)
                if best_size > 367:
                    print("  *** FOUND X > 367 ***", flush=True)
                continue
            if not buckets[1]:
                break
            v = buckets[1].pop()
            if inX[v] or not allowed[v] or cnt[v] != 1:
                continue
            nbs = NEIGH_IDX[v]
            xs = nbs[inX[nbs]]
            if len(xs) != 1:
                continue
            u = int(xs[0])
            # remove u from X
            inX[u] = False
            u_newc = int(inX[NEIGH_IDX[u]].sum())
            for w in NEIGH_IDX[u]:
                w = int(w)
                if w == u or not allowed[w] or inX[w]:
                    continue
                old = min(int(cnt[w]), CAP)
                buckets[old].discard(w)
                cnt[w] -= 1
                buckets[min(int(cnt[w]), CAP)].add(w)
            cnt[u] = u_newc
            buckets[min(u_newc, CAP)].add(u)
            # add v to X
            inX[v] = True
            cnt[v] = 1 + int(inX[NEIGH_IDX[v]].sum()) - 1  # not used while in X
            for w in NEIGH_IDX[v]:
                w = int(w)
                if w == v or not allowed[w] or inX[w]:
                    continue
                old = min(int(cnt[w]), CAP)
                buckets[old].discard(w)
                cnt[w] += 1
                buckets[min(int(cnt[w]), CAP)].add(w)
            swaps += 1
        if best_size > 367:
            Xbest = np.flatnonzero(inX)
            pts = [tuple(int(c) for c in row) for row in idx_to_pts(Xbest)]
            assert len(pts) == len(set(pts))
            indep = G.is_independent(pts, 5)
            print("  VERIFY alleged X size", len(pts), "independent:", indep, flush=True)
            heur[str(bits)] = {"start_size": int(len(X)), "best_size": int(best_size),
                               "final_size": int(inX.sum()), "Z_size": int(Z.sum()),
                               "swaps": swaps, "growths": growths,
                               "alleged_X_size": int(len(pts)), "exact_independent": bool(indep)}
        else:
            heur[str(bits)] = {"start_size": int(len(X)), "best_size": int(best_size),
                               "final_size": int(inX.sum()), "Z_size": int(Z.sum()),
                               "swaps": swaps, "growths": growths,
                               "allowed_size": int(allowed.sum())}
        print("canonical heuristic bits", bits, "->", heur[str(bits)], "time %.1fs" % (time.time() - t1), flush=True)
    rep["canonical_aux_heuristic"] = heur

    (OUT / "s04_orient_aux.json").write_text(json.dumps(rep, indent=1) + "\n")
    print("wrote", OUT / "s04_orient_aux.json", "elapsed %.1fs" % (time.time() - t0))


if __name__ == "__main__":
    main()
