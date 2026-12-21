#!/usr/bin/env python3
"""Gao-gadget profile probe for small factor codes d=1..5 (needed for d=7
non-product / twisted binary-product gluing d2 x d5 and d3 x d4).

For a code I subset Z_7^d:
  private pair (r,q): q not in I, |N(q) intersect I| = {r}
  choose t pairs and an orientation state in {0,1,2}^t:
      PH = one endpoint per pair, PV = the complementary endpoints
  require PH, PV independent.
  Z = N(PH) intersect N(PV)
  X = (I + shift) minus Z   for a translation shift
  profile (a,t,s,o,h,v) with s=|X|, o=|X minus (N(PH) u N(PV))|,
  h=|X cap N(PH)|, v=|X cap N(PV)|  (requires X cap Z = empty, by construction).

Gao binary product size: a12 = (a1-t1)(a2-t2) + t1*s2 + s1*t2.
We only need a,t,s to maximise a12 for d=7 pairs.
"""
from pathlib import Path
import itertools
import json
import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
OUT.mkdir(exist_ok=True)
CAMPAIGN = HERE.parents[4]
PRIOR = CAMPAIGN.parent / "2026-12-21_144agent-lower-and-quantum-breakthrough"
SIB = HERE.parent
OFFS = {}


def delta_box(d):
    if d not in OFFS:
        m = np.array([-1, 0, 1], dtype=np.int16)
        g = np.meshgrid(*([m] * d), indexing="ij")
        OFFS[d] = np.stack([x.ravel() for x in g], axis=1).astype(np.int64) % 7
    return OFFS[d]


def encode(pts, d):
    b = 7 ** np.arange(d, dtype=np.int64)
    return (np.asarray(pts, dtype=np.int64) @ b)


def boxsum_flat(occ_flat, d):
    a = occ_flat.reshape((7,) * d).astype(np.int32)
    for ax in range(d):
        a = np.roll(a, 1, axis=ax) + a + np.roll(a, -1, axis=ax)
    return a.ravel()


def cyclic_near(a, b, d):
    diff = np.abs(np.asarray(a) - np.asarray(b))
    return bool(np.all(np.minimum(diff, 7 - diff) <= 1))


def independent(pts, d):
    pts = [tuple(int(x) for x in p) for p in pts]
    for i in range(len(pts)):
        for j in range(i + 1, len(pts)):
            if cyclic_near(pts[i], pts[j], d):
                return False
    return True


def private_pairs(I, d):
    N = 7 ** d
    idx = encode(I, d)
    occ = np.zeros(N, dtype=np.int32)
    occ[idx] = 1
    cnt = boxsum_flat(occ, d)
    qs = np.flatnonzero((cnt == 1) & (occ == 0))
    pairs = []
    for qf in qs:
        q = np.array([(int(qf) // (7 ** j)) % 7 for j in range(d)], dtype=np.int64)
        hits = []
        for r in I:
            if cyclic_near(r, q, d):
                hits.append(r)
        assert len(hits) == 1, (q, hits)
        pairs.append((tuple(int(x) for x in hits[0]), tuple(int(x) for x in q)))
    return pairs


def neighbourhood_bool(pts, d):
    N = 7 ** d
    arr = np.zeros(N, dtype=bool)
    if len(pts) == 0:
        return arr
    deltas = delta_box(d)
    ids = []
    for p in pts:
        sh = (np.asarray(p, dtype=np.int64)[None, :] + deltas) % 7
        ids.append(encode(sh, d))
    arr[np.concatenate(ids)] = True
    return arr


def translate_idx(I, shift, d):
    return encode((I + np.asarray(shift, dtype=np.int64)[None, :]) % 7, d)


def probe_factor(name, I, d, shift_samples=None, rng=None, sample_states=None):
    I = np.asarray(I, dtype=np.int64) % 7
    assert independent(I, d)
    pairs = private_pairs(I, d)
    tmax = len(pairs)
    R = np.array([r for r, q in pairs], dtype=np.int64)
    Q = np.array([q for r, q in pairs], dtype=np.int64)
    N = 7 ** d
    all_shifts = np.array(list(itertools.product(range(7), repeat=d)), dtype=np.int64)
    if shift_samples is not None and shift_samples < len(all_shifts):
        sel = rng.choice(len(all_shifts), size=shift_samples, replace=False)
        shifts = all_shifts[np.sort(sel)]
    else:
        shifts = all_shifts
    # order shifts so that promising "diagonal" ones come first
    best = {}  # t -> dict(s, state, shift, o,h,v)
    t_counts = {}
    states = list(itertools.product((0, 1, 2), repeat=tmax))
    if sample_states is not None and len(states) > sample_states:
        order = rng.choice(len(states), size=sample_states, replace=False)
        states = [states[i] for i in sorted(order)]
    for state in states:
        sel = [i for i in range(tmax) if state[i] > 0]
        t = len(sel)
        if t == 0:
            continue
        PH = [R[i] if state[i] == 1 else Q[i] for i in sel]
        PV = [Q[i] if state[i] == 1 else R[i] for i in sel]
        if not independent(PH, d) or not independent(PV, d):
            continue
        t_counts[t] = t_counts.get(t, 0) + 1
        NPH = neighbourhood_bool(PH, d)
        NPV = neighbourhood_bool(PV, d)
        Z = NPH & NPV
        Zidx = np.flatnonzero(Z)
        unionNP = NPH | NPV
        Iflat = encode(I, d)
        for sh in shifts:
            xidx = translate_idx(I, sh, d)
            # X = (I+sh) \ Z
            if len(Zidx):
                hit = np.isin(xidx, Zidx)
                Xin = xidx[~hit]
            else:
                Xin = xidx
            s = len(Xin)
            cur = best.get(t)
            if cur is None or s > cur["s"]:
                # compute o,h,v for the winning X only later; do it now cheaply
                o = int(np.sum(~unionNP[Xin]))
                h = int(np.sum(NPH[Xin] & ~NPV[Xin]))
                v = int(np.sum(NPV[Xin] & ~NPH[Xin]))
                best[t] = {"a": int(len(I)), "t": int(t), "s": int(s), "o": o, "h": h, "v": v,
                           "state": [int(x) for x in state], "shift": [int(x) for x in sh],
                           "PH": [[int(x) for x in p] for p in PH],
                           "PV": [[int(x) for x in p] for p in PV]}
    return {"name": name, "d": d, "a": int(len(I)), "tmax": tmax,
            "private_pairs": [[list(r), list(q)] for r, q in pairs],
            "shift_count": int(len(shifts)), "state_count": int(len(states)),
            "best_by_t": best}


def main():
    rng = np.random.default_rng(0)
    factors = {}
    # d1 M3 (sibling reference)
    with (SIB / "qd-p3-w22" / "witness_d1_M3.json").open() as f:
        factors[1] = np.array(json.load(f)["points"], dtype=np.int64)
    with (SIB / "qd-p3-w22" / "witness_d2_M10.json").open() as f:
        factors[2] = np.array(json.load(f)["points"], dtype=np.int64)
    with (SIB / "qd-p3-w19" / "input_d3_M33.json").open() as f:
        factors[3] = np.array(json.load(f)["points"], dtype=np.int64)
    factors[4] = np.loadtxt(PRIOR / "seeds" / "d4_M108.txt", dtype=np.int64)
    factors[5] = np.loadtxt(PRIOR / "seeds" / "d5_M367.txt", dtype=np.int64)

    results = {}
    for d in [1, 2, 3, 4]:
        r = probe_factor(f"d{d}", factors[d], d, rng=rng)
        results[f"d{d}"] = r
        print(f"[probe d{d}] a={r['a']} tmax={r['tmax']} best_by_t=" +
              ", ".join(f"t{t}:s={v['s']}" for t, v in sorted(r["best_by_t"].items())), flush=True)
    # d5: sample states/shifts (full is 1322*16807 ~ 22M shift evals; sample)
    r5 = probe_factor("d5", factors[5], 5, shift_samples=350, rng=rng, sample_states=700)
    results["d5"] = r5
    print(f"[probe d5 sampled] a={r5['a']} tmax={r5['tmax']} best_by_t=" +
          ", ".join(f"t{t}:s={v['s']}" for t, v in sorted(r5["best_by_t"].items())), flush=True)

    with (OUT / "gao_probe_results.json").open("w") as f:
        json.dump(results, f, indent=1)

    # combine pairs summing to d=7 using Gao formula a12=(a1-t1)(a2-t2)+t1 s2+s1 t2
    combos = []
    for d1, d2 in [(2, 5), (3, 4), (4, 3), (5, 2), (1, 6), (6, 1)]:
        if d1 not in results or d2 not in results:
            continue
        for t1, p1 in sorted(results[f"d{d1}"]["best_by_t"].items()):
            for t2, p2 in sorted(results[f"d{d2}"]["best_by_t"].items()):
                a12 = (p1["a"] - p1["t"]) * (p2["a"] - p2["t"]) + p1["t"] * p2["s"] + p1["s"] * p2["t"]
                combos.append({"d1": d1, "d2": d2, "t1": p1["t"], "t2": p2["t"],
                               "s1": p1["s"], "s2": p2["s"], "a12": int(a12)})
    combos.sort(key=lambda z: -z["a12"])
    print("Top Gao pair combos (available factors d1..d5):")
    for c in combos[:10]:
        print("  ", c)
    with (OUT / "gao_pair_combos.json").open("w") as f:
        json.dump(combos, f, indent=1)


if __name__ == "__main__":
    main()
