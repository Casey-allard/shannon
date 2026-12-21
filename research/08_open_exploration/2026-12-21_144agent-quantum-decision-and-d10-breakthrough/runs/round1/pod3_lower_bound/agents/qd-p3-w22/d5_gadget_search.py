#!/usr/bin/env python3
"""Exhaustive Gao-gadget scan for the d=5 M=367 seed over all partial choices
and orientations of its seven private pairs and all 16807 translates X=I5+t
as auxiliary set.  Cross-correlations on Z7^5 are evaluated by exact-integer-
rounded FFT convolutions; the winners are re-checked by direct integer set
operations.

Output: d5_gadget_search_results.json (valid states, best profile per t,
full-s=367 counts by t, best s+t ranking for heterogeneous d4 x d5 Gao).

Run (pinned):
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error -u d5_gadget_search.py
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
D = 5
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


def make_mask_flat(pts):
    a = np.zeros(N, dtype=np.float64)
    for p in pts:
        for e in OFFS:
            q = tuple((p[i] + int(e[i])) % 7 for i in range(D))
            a[np.ravel_multi_index(q, SHAPE)] = 1.0
    return a


def main():
    I = z7lib.load_points(AGENT_DIR / "d5_M367_seed.txt", D)
    assert len(I) == len(set(I)) == 367
    ok_direct, bad = z7lib.independent_direct(I)
    assert ok_direct, bad
    pairs, cnt, occ = z7lib.private_pairs(I, D)
    assert len(pairs) == 7
    R = [r for r, q in pairs]
    Q = [q for r, q in pairs]
    states = []
    for state in itertools.product((0, 1, 2), repeat=7):
        sel = [i for i in range(7) if state[i] > 0]
        if not sel:
            continue
        PH = [R[i] if state[i] == 1 else Q[i] for i in sel]
        PV = [Q[i] if state[i] == 1 else R[i] for i in sel]
        if is_indep_small(PH) and is_indep_small(PV):
            states.append((state, sel, PH, PV))
    t_counts = Counter(len(sel) for _, sel, _, _ in states)
    print("valid states", len(states), "t_counts", dict(sorted(t_counts.items())), flush=True)

    I_mask = np.zeros(N, dtype=np.float64)
    for p in I:
        I_mask[np.ravel_multi_index(p, SHAPE)] = 1.0
    FI = np.fft.fftn(I_mask.reshape(SHAPE))

    ts_all = np.array(list(itertools.product(range(7), repeat=D)), dtype=np.int64)

    def corr(FG):
        vals = np.fft.ifftn(np.conj(FI) * FG).real
        rounded = np.rint(vals)
        assert np.max(np.abs(vals - rounded)) < 1e-5
        return rounded.astype(np.int64).reshape(-1)

    t0 = time.time()
    records = []
    best_by_t = {}
    full_s_by_t = Counter()
    best_s_plus_t = None
    for si, (state, sel, PH, PV) in enumerate(states):
        tt = len(sel)
        nph = make_mask_flat(PH)
        npv = make_mask_flat(PV)
        z = (nph * npv)
        zc = corr(np.fft.fftn(z.reshape(SHAPE)))
        hc = corr(np.fft.fftn(nph.reshape(SHAPE)))
        vc = corr(np.fft.fftn(npv.reshape(SHAPE)))
        s = 367 - zc
        h = hc - zc
        v = vc - zc
        o = s - h - v
        assert int(s.min()) >= 0 and int(h.min()) >= 0 and int(v.min()) >= 0 and int(o.min()) >= 0
        keys = list(zip(s.tolist(), o.tolist(), np.minimum(h, v).tolist(), np.maximum(h, v).tolist()))
        bi = max(range(len(keys)), key=lambda i: keys[i])
        prof = (367, tt, int(s[bi]), int(o[bi]), int(h[bi]), int(v[bi]))
        rec = {"state": list(state), "selected": sel, "t": tt, "best_profile": list(prof),
               "best_translate": [int(x) for x in ts_all[bi]],
               "full_s367_states_translation_exists": bool(s.max() == 367)}
        records.append(rec)
        if tt not in best_by_t or tuple(prof) > tuple(best_by_t[tt]["best_profile"]):
            best_by_t[tt] = rec
        full_s_by_t[tt] += int(s.max() == 367)
        key_st = (int(s.max()) + tt, int(s.max()), int(o[bi]))
        if best_s_plus_t is None or key_st > best_s_plus_t[0]:
            best_s_plus_t = (key_st, rec)
        if (si + 1) % 250 == 0:
            print(f"  {si+1}/{len(states)} states elapsed {time.time()-t0:.1f}s", flush=True)

    # exact direct re-check of best_by_t winners and best_s_plus_t
    def direct_profile(rec):
        state = rec["state"]
        sel = [i for i in range(7) if state[i] > 0]
        PH = [R[i] if state[i] == 1 else Q[i] for i in sel]
        PV = [Q[i] if state[i] == 1 else R[i] for i in sel]
        t = tuple(rec["best_translate"])
        X = [tuple((p[i] + t[i]) % 7 for i in range(D)) for p in I]
        def Nset(ps):
            out = set()
            for p in ps:
                for e in OFFS:
                    out.add(tuple((p[i] + int(e[i])) % 7 for i in range(D)))
            return out
        NPH, NPV = Nset(PH), Nset(PV)
        Z = NPH & NPV
        Xp = [x for x in X if x not in Z]
        assert len(set(Xp)) == len(Xp) and not (set(Xp) & Z)
        o = sum(1 for x in Xp if x not in NPH and x not in NPV)
        h = sum(1 for x in Xp if x in NPH)
        v = sum(1 for x in Xp if x in NPV)
        return [367, len(sel), len(Xp), o, h, v]

    for tt, rec in best_by_t.items():
        got = direct_profile(rec)
        assert got == rec["best_profile"], (tt, got, rec["best_profile"], rec)
    got_st = direct_profile(best_s_plus_t[1])
    assert got_st == best_s_plus_t[1]["best_profile"]

    out = {
        "seed": "d5_M367_seed.txt",
        "seed_sha256": z7lib.sha256_file(AGENT_DIR / "d5_M367_seed.txt"),
        "M": 367,
        "d": 5,
        "num_private_pairs": len(pairs),
        "private_pairs": [{"r": list(r), "q": list(q)} for r, q in pairs],
        "valid_states_total": len(states),
        "valid_states_by_t": {str(k): v for k, v in sorted(t_counts.items())},
        "full_s367_translation_states_by_t": {str(k): v for k, v in sorted(full_s_by_t.items())},
        "best_profile_by_t": {str(k): v for k, v in sorted(best_by_t.items())},
        "best_s_plus_t": best_s_plus_t[1],
        "max_s_plus_t": int(best_s_plus_t[0][0]),
        "records": records,
        "seconds": round(time.time() - t0, 2),
        "direct_rechecked_winners": True,
    }
    (AGENT_DIR / "d5_gadget_search_results.json").write_text(json.dumps(out, indent=1) + "\n")
    print("full_s367_translation_states_by_t", dict(sorted(full_s_by_t.items())))
    for k, v in sorted(best_by_t.items()):
        print("t=", k, "best_profile", v["best_profile"], "translate", v["best_translate"])
    print("best_s_plus_t", best_s_plus_t[1]["best_profile"], "t", best_s_plus_t[1]["t"], "max", out["max_s_plus_t"])
    print("seconds", round(time.time() - t0, 2))


if __name__ == "__main__":
    main()
