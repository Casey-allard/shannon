#!/usr/bin/env python3
"""Exact minimum intersection e = min_{g,t} |(g(I)+t) cap Z| for every valid
d=4 Gao state (all 440 orientations), over all affine automorphism auxiliary
images X = g(I)+t (g in D14 wr S4: 384 linear parts x 2401 translations).

Uses batched cross-correlation on Z7^4 via FFT; values are exact integers
(rounded with tolerance check), and the winning candidate of each state is
re-checked with direct integer set operations.  This determines the maximum
auxiliary size s = 108 - e available for every Gao profile.

Run (pinned):
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error -u gao_affine_mine.py
"""
from __future__ import annotations

import itertools
import json
import time
from collections import Counter
from pathlib import Path

import numpy as np

import z7lib

AGENT_DIR = Path(__file__).resolve().parent
D = 4
SHAPE = (7,) * D
N = 7 ** D
OFFS = z7lib.offsets(D)


def is_indep_small(ps):
    ps = list(ps)
    for i in range(len(ps)):
        for j in range(i + 1, len(ps)):
            if z7lib.confusable(ps[i], ps[j]):
                return False
    return True


def main():
    I = z7lib.load_points(AGENT_DIR / "d4_M108_seed.txt", D)
    pairs, _, _ = z7lib.private_pairs(I, D)
    R = [r for r, q in pairs]
    Q = [q for r, q in pairs]
    perms = list(itertools.permutations(range(D)))
    signs_list = list(itertools.product((1, 6), repeat=D))
    linear_maps = [(perm, signs) for perm in perms for signs in signs_list]
    assert len(linear_maps) == 384

    def make_mask(pts):
        a = np.zeros(N, dtype=np.float64)
        for p in pts:
            for e in OFFS:
                q = tuple((p[i] + int(e[i])) % 7 for i in range(D))
                a[np.ravel_multi_index(q, SHAPE)] = 1.0
        return a

    def flat_arr(arr):
        return np.ravel_multi_index(tuple(arr[..., k] for k in range(D)), SHAPE)

    ts_all = np.array(list(itertools.product(range(7), repeat=D)), dtype=np.int64)
    I_arr = np.array(I, dtype=np.int64)

    # Precompute FFT of each affine linear image g(I) indicator.
    gI_list = []
    FG = np.empty((384,) + SHAPE, dtype=np.complex128)
    for gi, (perm, signs) in enumerate(linear_maps):
        gI = np.empty_like(I_arr)
        for j in range(D):
            gI[:, j] = (signs[j] * I_arr[:, perm[j]]) % 7
        gI_list.append(gI)
        arr = np.zeros(N, dtype=np.float64)
        arr[flat_arr(gI)] = 1.0
        FG[gi] = np.fft.fftn(arr.reshape(SHAPE))
    print("prepared 384 affine linear images", flush=True)

    states = []
    for state in itertools.product((0, 1, 2), repeat=6):
        sel = [i for i in range(6) if state[i] > 0]
        if not sel:
            continue
        PH = [R[i] if state[i] == 1 else Q[i] for i in sel]
        PV = [Q[i] if state[i] == 1 else R[i] for i in sel]
        if is_indep_small(PH) and is_indep_small(PV):
            states.append((state, sel, PH, PV))
    print("valid states", len(states), flush=True)

    t0 = time.time()
    best_by_t = {}
    min_e_by_t = {}
    e_state_counts = {tt: Counter() for tt in range(1, 7)}
    records = []
    for si, (state, sel, PH, PV) in enumerate(states):
        tt = len(sel)
        NPH = make_mask(PH) > 0
        NPV = make_mask(PV) > 0
        Z = NPH & NPV
        FZ = np.fft.fftn(Z.astype(np.float64).reshape(SHAPE))
        C = np.fft.ifftn(np.conj(FG) * FZ[None, ...], axes=(1, 2, 3, 4)).real
        rounded = np.rint(C)
        assert np.max(np.abs(C - rounded)) < 1e-5, float(np.max(np.abs(C - rounded)))
        Ci = rounded.astype(np.int64).reshape(384, N)
        flat = int(np.argmin(Ci))
        gi, tflat = divmod(flat, N)
        e = int(Ci[gi, tflat])
        # direct exact verification of the winning (g,t): compute all intersection sizes directly
        gI = gI_list[gi]
        tvec = ts_all[tflat]
        X = (gI + tvec[None, :]) % 7
        xf = flat_arr(X)
        e_direct = int(Z.reshape(-1)[xf].sum())
        assert e_direct == e, (e, e_direct)
        # profile of X' = X \ Z
        xp = ~Z.reshape(-1)[xf]
        s = int(xp.sum())
        assert s == 108 - e
        h = int((NPH.reshape(-1)[xf] & xp).sum())
        v = int((NPV.reshape(-1)[xf] & xp).sum())
        o = s - h - v
        assert o >= 0
        prof = (108, tt, s, o, h, v)
        rec = {"state": list(state), "selected": sel, "t": tt, "min_intersection_e": e,
               "best_profile": list(prof), "linear_map_index": gi,
               "perm": list(linear_maps[gi][0]), "signs": list(linear_maps[gi][1]),
               "translate": [int(x) for x in tvec]}
        records.append(rec)
        if tt not in min_e_by_t or e < min_e_by_t[tt]:
            min_e_by_t[tt] = e
        e_state_counts[tt][e] += 1
        if tt not in best_by_t or tuple(prof) > tuple(best_by_t[tt]["best_profile"]):
            best_by_t[tt] = rec
        if (si + 1) % 100 == 0:
            print(f"  {si+1}/{len(states)} elapsed {time.time()-t0:.1f}s", flush=True)

    out = {
        "method": "all affine automorphism images X=g(I)+t, g in Aut(C7^4)=D14 wr S4; exact min intersection with Z via batched FFT cross-correlation, winner direct-rechecked",
        "valid_states_total": len(states),
        "min_intersection_e_by_t": {str(k): v for k, v in sorted(min_e_by_t.items())},
        "e_state_counts_by_t": {str(k): {str(e): n for e, n in sorted(v.items())}
                                for k, v in sorted(e_state_counts.items())},
        "best_profile_by_t": {str(k): v for k, v in sorted(best_by_t.items())},
        "records": records,
        "seconds": round(time.time() - t0, 2),
    }
    (AGENT_DIR / "gao_affine_mine_results.json").write_text(json.dumps(out, indent=1) + "\n")
    print("min_intersection_e_by_t", dict(sorted(min_e_by_t.items())))
    for k, v in sorted(best_by_t.items()):
        print("t=", k, "best_profile", v["best_profile"], "e", v["min_intersection_e"],
              "perm", v["perm"], "signs", v["signs"], "translate", v["translate"])
    print("seconds", round(time.time() - t0, 2))


if __name__ == "__main__":
    main()
