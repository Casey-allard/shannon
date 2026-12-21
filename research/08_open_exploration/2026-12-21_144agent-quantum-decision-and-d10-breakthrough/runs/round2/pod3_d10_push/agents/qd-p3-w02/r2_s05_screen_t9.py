#!/usr/bin/env python3
"""Round-2 s05: enumerate ALL valid orientations with t>=8 of code 1 and screen
t=9/t=10 orientations by |Z| and best translated-code overlap (22 candidate
367-sets x all 16807 translations, exact FFT min-overlap).

For t=9 a gadget profile with s=367 would give d10 = 367^2+9^2 = 134770 (>134753);
for t=10, a12=127449+20s, so s>=366 beats 134753 when paired with canonical
(t=8,s=367): a12=(357)(359)+10*367+s*8.
"""
import sys
import json
import itertools
import time
from functools import lru_cache
from collections import defaultdict
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gaolib as G
import r2_s02_aux_search as S2

OUT = G.ROOT / "out"
N5 = 7 ** 5


def enum_valid(code, NEIGH_IDX, min_t=8):
    pts = [tuple(int(x) for x in p) for p in code["points"]]
    I_idx = S2.pts_to_idx(pts)
    Sb = np.zeros(N5, dtype=bool); Sb[I_idx] = True
    cnt = np.zeros(N5, dtype=np.int16); np.add.at(cnt, NEIGH_IDX[I_idx].ravel(), 1)
    priv = np.flatnonzero((cnt == 1) & (~Sb))
    groups = defaultdict(list)
    for q in priv.tolist():
        nbrs = NEIGH_IDX[q][Sb[NEIGH_IDX[q]]]
        assert len(nbrs) == 1
        groups[int(nbrs[0])].append(q)
    centres = sorted(groups.keys())
    universe = sorted(set(centres) | set(int(q) for v in groups.values() for q in v))
    ubit = {v: i for i, v in enumerate(universe)}
    um = []
    for v in universe:
        nb = set(int(x) for x in NEIGH_IDX[v])
        mask = 0
        for j, w in enumerate(universe):
            if w in nb:
                mask |= (1 << j)
        um.append(mask)

    @lru_cache(maxsize=None)
    def is_indep(mask):
        if mask == 0:
            return True
        low = mask & -mask
        i = low.bit_length() - 1
        rest = mask ^ low
        return is_indep(rest) and (um[i] & rest) == 0

    choices = []
    for r in centres:
        ch = [(0, None)]
        for q in groups[r]:
            ch.append((1, (r, q)))
            ch.append((2, (r, q)))
        choices.append(ch)
    out = []

    def dfs(k, t, ph, pv, sel):
        if t + (len(choices) - k) < min_t:
            return
        if k == len(choices):
            if t >= min_t and is_indep(ph) and is_indep(pv):
                PH = [int(universe[i]) for i in range(len(universe)) if (ph >> i) & 1]
                PV = [int(universe[i]) for i in range(len(universe)) if (pv >> i) & 1]
                out.append({"t": t, "PH_idx": PH, "PV_idx": PV,
                            "pairs": [(int(r), int(q)) for (r, q) in sel]})
            return
        for state, pair in choices[k]:
            if state == 0:
                dfs(k + 1, t, ph, pv, sel)
            else:
                r, q = pair
                if state == 1:
                    dfs(k + 1, t + 1, ph | (1 << ubit[r]), pv | (1 << ubit[q]), sel + [(r, q)])
                else:
                    dfs(k + 1, t + 1, ph | (1 << ubit[q]), pv | (1 << ubit[r]), sel + [(r, q)])

    dfs(0, 0, 0, 0, [])
    return pts, out


def main():
    t0 = time.time()
    NEIGH_IDX, COORDS = S2.build_neigh_idx()
    census = json.loads((G.ROOT / "prior_codes_census.json").read_text())["codes"]
    pts1, orients = enum_valid(census[1], NEIGH_IDX, min_t=8)
    by_t = defaultdict(int)
    for o in orients:
        by_t[o["t"]] += 1
    print("valid orientations with t>=8:", dict(sorted(by_t.items())), flush=True)

    # candidate sets and their FFTs
    cands = {}
    for i, c in enumerate(census):
        cands[f"code{i}_{c['hash'][:8]}"] = [tuple(int(x) for x in p) for p in c["points"]]
    base = json.loads((G.ROOT / "input_w09_base_data.json").read_text())
    cands["canonical_BPZ_X"] = [tuple(int(x) for x in p) for p in base["X5"]]
    F_c = {}
    for name, ptsx in cands.items():
        A = np.zeros(N5, dtype=np.float64); A[S2.pts_to_idx(ptsx)] = 1.0
        F_c[name] = np.fft.fftn(A)

    results = []
    for oi, oc in enumerate(orients):
        if oc["t"] < 9:
            continue
        PH = S2.idx_to_pts(oc["PH_idx"]); PV = S2.idx_to_pts(oc["PV_idx"])
        NPH = np.zeros(N5, dtype=bool); NPH[NEIGH_IDX[S2.pts_to_idx(PH)].ravel()] = True
        NPV = np.zeros(N5, dtype=bool); NPV[NEIGH_IDX[S2.pts_to_idx(PV)].ravel()] = True
        Z = NPH & NPV
        FZ = np.fft.fftn(Z.astype(np.float64))
        best = None
        for name, FI in F_c.items():
            ov = np.rint(np.fft.ifftn(FI * np.conj(FZ)).real.ravel()).astype(np.int64)
            mn = int(ov.min())
            if best is None or mn < best[0]:
                best = (mn, name, int(np.argmin(ov)))
        rec = {"ori": oi, "t": oc["t"], "Z_size": int(Z.sum()),
               "min_overlap": best[0], "best_candidate": best[1], "best_shift_idx": best[2],
               "PH_idx": oc["PH_idx"], "PV_idx": oc["PV_idx"], "pairs": oc["pairs"]}
        results.append(rec)
        if len(results) <= 8 or rec["min_overlap"] <= 3:
            print(f"ori {oi} t={oc['t']} Z={rec['Z_size']} minov={rec['min_overlap']} cand={best[1]}", flush=True)

    # summaries
    summary = {}
    for t in (9, 10):
        rs = [r for r in results if r["t"] == t]
        if not rs:
            continue
        zs = sorted(r["Z_size"] for r in rs)
        ovs = sorted(r["min_overlap"] for r in rs)
        summary[str(t)] = {"n": len(rs), "Z_min": zs[0], "Z_median": zs[len(zs)//2], "Z_max": zs[-1],
                           "minov_min": ovs[0], "minov_values_head": ovs[:10]}
        print("t=", t, summary[str(t)], flush=True)
    results.sort(key=lambda r: (r["min_overlap"], r["Z_size"]))
    rep = {"n_orientations_t_ge_9": len(results), "by_t_counts": dict(by_t),
           "summary": summary, "top": results[:40], "all": results,
           "elapsed_sec": round(time.time() - t0, 1)}
    (OUT / "r2_s05_screen_t9.json").write_text(json.dumps(rep, indent=1) + "\n")
    print("best 10:", [(r["ori"], r["t"], r["Z_size"], r["min_overlap"], r["best_candidate"])
                        for r in results[:10]], flush=True)
    print("elapsed %.1fs" % (time.time() - t0))


if __name__ == "__main__":
    main()
