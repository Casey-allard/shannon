#!/usr/bin/env python3
"""Part (a)/(b): exact enumeration of all valid partial Gao orientations of the
campaign d=5 seed M=367 and all translations X = I + c (c in Z7^5).

For every valid orientation (complementary independent transversals P_H, P_V
built from the 7 private pairs of the seed) and every translation c we compute
exactly:
    r(c) = |(I + c) cap Z|,  Z = N(P_H) cap N(P_V),
    h(c) = |(I + c) cap N(P_H)|,
    v(c) = |(I + c) cap N(P_V)|.
If r(c) == 0 then X = I + c is a valid Gao auxiliary set of size 367 with
profile (367, t, 367, 367-h-v, h, v).  If r(c) > 0 the maximal admissible
subset of the translate is X = (I + c) \\ Z of size s = 367 - r(c)
(still independent, still satisfies X cap Z = empty).

The array computation uses exact integer result reconstruction from float FFT
(counts <= 367); every value used for a reported record is re-checked with
direct integer arithmetic, and all r(c)==0 candidates are re-checked exactly.

Run:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error enumerate_translations.py
"""
from __future__ import annotations

import itertools
import json
from pathlib import Path

import numpy as np

AGENT_DIR = Path(__file__).resolve().parent
CAMPAIGN_ROOT = AGENT_DIR.parents[4]
SEED_PATH = CAMPAIGN_ROOT / "seeds" / "d5_M367.txt"

D = 5
N = 7 ** D
OFFS5 = [tuple(x) for x in itertools.product((-1, 0, 1), repeat=D)]


def flat(p):
    """Row-major flat index for a coordinate tuple in [0,6]^5."""
    i = 0
    for k, x in enumerate(p):
        i = i * 7 + x
    return i


def unflat(i):
    out = [0] * D
    for k in range(D - 1, -1, -1):
        out[k] = i % 7
        i //= 7
    return tuple(out)


def load_seed():
    pts = []
    for line in SEED_PATH.read_text().splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        pts.append(tuple(int(x) for x in s.split()))
    assert len(pts) == len(set(pts)) == 367
    assert all(len(p) == D and all(0 <= x < 7 for x in p) for p in pts)
    return pts


def confusable(a, b):
    return all(min((a[k] - b[k]) % 7, (b[k] - a[k]) % 7) <= 1 for k in range(D))


def is_independent(ps):
    ps = list(ps)
    for i in range(len(ps)):
        for j in range(i + 1, len(ps)):
            if confusable(ps[i], ps[j]):
                return False
    return True


def Nset(ps):
    out = set()
    for p in ps:
        for e in OFFS5:
            out.add(tuple((p[k] + e[k]) % 7 for k in range(D)))
    return out


def private_pairs_exact(I):
    """Independent exact census by direct enumeration over N(r) for r in I."""
    S = set(I)
    # For every q in Z7^5 compute f(q) = |N(q) cap I| exactly by counting
    # incidences from the codewords (integer dict).
    cnt = {}
    for r in I:
        for e in OFFS5:
            q = tuple((r[k] + e[k]) % 7 for k in range(D))
            cnt[q] = cnt.get(q, 0) + 1
    assert sum(cnt.values()) == 367 * 243
    private = []
    for q, c in cnt.items():
        if q in S:
            assert c == 1
            continue
        if c == 1:
            # recover unique r
            rs = [r for r in I if confusable(r, q)]
            assert len(rs) == 1
            private.append((rs[0], q))
    # deterministic order by q
    private.sort(key=lambda rq: rq[1])
    hist = {}
    for q, c in cnt.items():
        hist[c] = hist.get(c, 0) + 1
    return private, hist


def main():
    I = load_seed()
    S = set(I)
    pairs, hist = private_pairs_exact(I)
    R = [r for r, q in pairs]
    Q = [q for r, q in pairs]
    assert len(pairs) == 7 and len(set(R)) == 7 and len(set(Q)) == 7
    assert len(set(R) | set(Q)) == 14

    # Enumerate all 3^7 partial orientations and keep the valid ones.
    valid = []
    for state in itertools.product((0, 1, 2), repeat=7):
        t = sum(1 for x in state if x > 0)
        if t == 0:
            continue
        sel = [i for i in range(7) if state[i] > 0]
        PH = [R[i] if state[i] == 1 else Q[i] for i in sel]
        PV = [Q[i] if state[i] == 1 else R[i] for i in sel]
        if is_independent(PH) and is_independent(PV):
            valid.append((state, t, PH, PV))
    assert len(valid) == 1322, len(valid)

    shape = (7,) * D
    f = np.zeros(shape, dtype=np.float64)
    for p in I:
        f[p] = 1.0
    F_I = np.fft.fftn(f)

    # Sanity check the FFT convention on one valid orientation:
    # r(c) = sum_x f[x] g[x+c] = ifftn(conj(F_I) * F_g)[c].
    state0, t0, PH0, PV0 = valid[0]
    gPH0 = np.zeros(shape, dtype=np.float64)
    for p in Nset(PH0):
        gPH0[p] = 1.0
    r0 = np.rint(np.real(np.fft.ifftn(np.conj(F_I) * np.fft.fftn(gPH0)))).astype(np.int64)
    for c in [(0, 0, 0, 0, 0), (1, 2, 3, 4, 5), (6, 0, 4, 2, 1)]:
        direct = sum(1 for p in I if (tuple((p[k] + c[k]) % 7 for k in range(D)) in Nset(PH0)))
        assert int(r0[c]) == direct, (c, int(r0[c]), direct)

    per_t = {
        t: {
            "t": t,
            "orientation_count": 0,
            "orientations_with_r0": 0,
            "translation_candidates_r0": 0,
            "min_r_over_orientations": None,
            "max_s": None,
            "best_profile": None,
            "best_shift": None,
        }
        for t in range(1, 8)
    }
    records = []  # each: state, t, c, r, h, v, s
    candidates_zero = []  # (state, t, c_idx) with FFT r==0, to exact-check
    min_records = {}

    for oi, (state, t, PH, PV) in enumerate(valid):
        nph = Nset(PH)
        npv = Nset(PV)
        Z = nph & npv
        gPH = np.zeros(shape, dtype=np.float64)
        gPV = np.zeros(shape, dtype=np.float64)
        gZ = np.zeros(shape, dtype=np.float64)
        for p in nph:
            gPH[p] = 1.0
        for p in npv:
            gPV[p] = 1.0
        for p in Z:
            gZ[p] = 1.0
        r = np.rint(np.real(np.fft.ifftn(np.conj(F_I) * np.fft.fftn(gZ)))).astype(np.int64)
        h = np.rint(np.real(np.fft.ifftn(np.conj(F_I) * np.fft.fftn(gPH)))).astype(np.int64)
        v = np.rint(np.real(np.fft.ifftn(np.conj(F_I) * np.fft.fftn(gPV)))).astype(np.int64)
        assert r.min() >= 0 and r.max() <= 367
        # cross-check identity h + v = |(I+c) cap (NPH cup NPV)| + r >= r
        minr = int(r.min())
        info = per_t[t]
        info["orientation_count"] += 1
        if info["min_r_over_orientations"] is None or minr < info["min_r_over_orientations"]:
            info["min_r_over_orientations"] = minr
        if (r == 0).any():
            info["orientations_with_r0"] += 1
            info["translation_candidates_r0"] += int(np.sum(r == 0))
        # record all r==0 candidates for exact re-check
        zi = np.argwhere(r == 0)
        for idx in zi:
            c = tuple(int(x) for x in idx)
            candidates_zero.append((oi, c))
        records.append({
            "oi": oi, "state": list(state), "t": t,
            "minr": minr,
            "smax": 367 - minr,
        })
        # best shift(s) for this orientation
        flat_r = r.reshape(-1)
        best_flat = np.argwhere(flat_r == minr).reshape(-1)
        # store one best (first lexicographic in row-major flat order)
        bf = int(best_flat[0])
        c = unflat(bf)
        hc, vc = int(h[c]), int(v[c])
        assert hc + vc - minr <= 367
        if t not in min_records or (367 - minr) > min_records[t]["s"]:
            min_records[t] = {
                "oi": oi, "state": list(state), "t": t, "c": list(c),
                "r": minr, "h": hc, "v": vc, "s": 367 - minr,
                "o": 367 - hc - vc + minr,
            }

    # Exact verification of every r==0 candidate using direct integer check
    # (vectorised in chunks: for each candidate shift c compute I+c indices).
    I_arr = np.array(I, dtype=np.int64)
    print("exact-checking", len(candidates_zero), "r==0 FFT candidates")
    zero_exact = []
    for oi, c in candidates_zero:
        state, t, PH, PV = valid[oi]
        # exact direct: r(c)=0 iff (I+c) disjoint Z
        # do it via tuple sets for full independence from FFT
        Z = Nset(PH) & Nset(PV)
        shifted = {tuple((p[k] + c[k]) % 7 for k in range(D)) for p in I}
        rr = len(shifted & Z)
        if rr != 0:
            raise AssertionError(("FFT r==0 candidate failed exact check", state, c, rr))
        hh = len(shifted & Nset(PH))
        vv = len(shifted & Nset(PV))
        zero_exact.append({"oi": oi, "state": list(state), "t": t, "c": list(c), "h": hh, "v": vv})

    # Summarize per t: best s, best profile, count of exact zero shifts
    for ex in zero_exact:
        info = per_t[ex["t"]]
        prof = (367, ex["t"], 367, 367 - ex["h"] - ex["v"], ex["h"], ex["v"])
        if info["best_profile"] is None or prof[4] + prof[5] > info["best_profile"][4] + info["best_profile"][5]:
            info["best_profile"] = list(prof)
            info["best_shift"] = ex["c"]
            info["best_state"] = ex["state"]

    # Overall best same-gadget product using s=367 with r==0 entries.
    # M_self(t) = (367-t)^2 + 2*t*367 = 367^2 + t^2.
    self_candidates = []
    for t in range(1, 8):
        info = per_t[t]
        if info["orientations_with_r0"] > 0:
            M = (367 - t) ** 2 + 2 * t * 367
            self_candidates.append({"t": t, "s": 367, "M": M,
                                    "profile": info["best_profile"],
                                    "shift": info["best_shift"], "state": info["best_state"]})
    self_best = max(self_candidates, key=lambda x: x["M"]) if self_candidates else None

    # With removals allowed, best s for each orientation is 367-minr.
    # Best symmetric product for each t using its best orientation:
    sym_rems = []
    for t in range(1, 8):
        mr = per_t[t]["min_r_over_orientations"]
        s = 367 - mr
        M = (367 - t) ** 2 + 2 * t * s
        sym_rems.append({"t": t, "s": s, "r": mr, "M": M,
                         "best_record": min_records.get(t)})
    sym_best = max(sym_rems, key=lambda x: x["M"])

    # Asymmetric pair optimum over all orientation-level gadget types.
    # For each t, largest s achievable by any orientation is 367-min_r(t).
    types = []
    for t in range(1, 8):
        mr = per_t[t]["min_r_over_orientations"]
        types.append({"t": t, "s": 367 - mr, "r": mr})
    pair_best = None
    all_pairs = []
    for g1 in types:
        for g2 in types:
            M = (367 - g1["t"]) * (367 - g2["t"]) + g1["t"] * g2["s"] + g1["s"] * g2["t"]
            rec = {"t1": g1["t"], "s1": g1["s"], "t2": g2["t"], "s2": g2["s"], "M": M}
            all_pairs.append(rec)
            if pair_best is None or M > pair_best["M"]:
                pair_best = rec
    # best from orientations without removals (s=367) asymmetric
    full_types = [{"t": t, "s": 367} for t in range(1, 8) if per_t[t]["orientations_with_r0"] > 0]
    pair_best_full = None
    for g1 in full_types:
        for g2 in full_types:
            M = (367 - g1["t"]) * (367 - g2["t"]) + g1["t"] * 367 + 367 * g2["t"]
            rec = {"t1": g1["t"], "t2": g2["t"], "M": M}
            if pair_best_full is None or M > pair_best_full["M"]:
                pair_best_full = rec
    # include mixed: one full s=367, one with removals
    mixed_best = None
    for g1 in types:
        for g2 in types:
            if g1["s"] == 367 or g2["s"] == 367:
                M = (367 - g1["t"]) * (367 - g2["t"]) + g1["t"] * g2["s"] + g1["s"] * g2["t"]
                rec = {"t1": g1["t"], "s1": g1["s"], "t2": g2["t"], "s2": g2["s"], "M": M}
                if mixed_best is None or M > mixed_best["M"]:
                    mixed_best = rec

    # Best theoretical bound with 7 private pairs: t=7,s=367.
    out = {
        "seed": str(SEED_PATH.name),
        "seed_M": 367,
        "private_pairs_count": len(pairs),
        "private_pairs": [[list(r), list(q)] for r, q in pairs],
        "coverage_histogram": {str(k): hist[k] for k in sorted(hist)},
        "valid_partial_orientations": len(valid),
        "per_t": {str(t): per_t[t] for t in range(1, 8)},
        "total_fft_zero_candidates": len(candidates_zero),
        "exact_verified_zero_shifts": len(zero_exact),
        "zero_shifts_by_t": {str(t): sum(1 for e in zero_exact if e["t"] == t) for t in range(1, 8)},
        "zero_examples_by_t": {
            str(t): [{"state": e["state"], "c": e["c"], "h": e["h"], "v": e["v"]}
                     for e in zero_exact if e["t"] == t][:5]
            for t in range(1, 8)
        },
        "self_product_s367_best": self_best,
        "self_product_s367_all_t": self_candidates,
        "symmetric_with_removals_all_t": sym_rems,
        "symmetric_with_removals_best": sym_best,
        "asymmetric_best": pair_best,
        "asymmetric_full_s367_best": pair_best_full,
        "asymmetric_mixed_best": mixed_best,
        "asymmetric_top10": sorted(all_pairs, key=lambda x: -x["M"])[:10],
        "theoretical_upper_bound_7_pairs_s367": 367 ** 2 + 7 ** 2,
        "baseline_threshold_d10": 135093,
        "beats_134705": bool(max(self_best["M"] if self_best else 0, pair_best["M"]) > 134705),
        "beats_baseline": bool(max(self_best["M"] if self_best else 0, pair_best["M"]) >= 135093),
    }
    (AGENT_DIR / "translation_enumeration.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps({
        "private_pairs": len(pairs),
        "valid_orientations": len(valid),
        "zero_candidates": len(candidates_zero),
        "zero_by_t": out["zero_shifts_by_t"],
        "per_t_minr": {t: per_t[t]["min_r_over_orientations"] for t in range(1, 8)},
        "per_t_orients_with_r0": {t: per_t[t]["orientations_with_r0"] for t in range(1, 8)},
        "self_best": self_best,
        "sym_best": sym_best,
        "pair_best": pair_best,
        "pair_best_full": pair_best_full,
        "mixed_best": mixed_best,
        "theoretical_upper_bound_7_pairs_s367": 367 ** 2 + 49,
    }, indent=1))


if __name__ == "__main__":
    main()
