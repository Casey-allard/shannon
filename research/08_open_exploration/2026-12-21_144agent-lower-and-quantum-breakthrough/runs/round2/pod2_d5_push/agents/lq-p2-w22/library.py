#!/usr/bin/env python3
"""Alternative d=5 M=367 independent-set library + addable/1-swap/2-swap analysis."""
from __future__ import annotations

import itertools
import json
import random
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import checkers as C

P = 7
D = 5
N = P ** D
POWERS = C.POWERS
POWERS_I = C.POWERS_I
B_ALL = np.array([b for b in itertools.product((-1, 0, 1), repeat=D)], dtype=np.int64)  # 243 incl 0
B_NZ = np.array([b for b in itertools.product((-1, 0, 1), repeat=D) if any(b)], dtype=np.int64)  # 242
COORDS = C.COORDS


def idxs_of(points):
    return np.array([C.enc(p) for p in points], dtype=np.int64)


def conflict_c(pts):
    """c[x] = number of s in S with x-s in B\\{0} (for all x in Z7^5)."""
    A = np.array(pts, dtype=np.int64)
    n = len(A)
    # all sums s + b
    xs = (A[:, None, :] + B_ALL[None, :, :]) % P  # (n, 243, 5)
    xi = xs @ POWERS  # int64
    c = np.bincount(xi.reshape(-1), minlength=N).astype(np.int32)
    idxs = A @ POWERS
    # for x in S, the b=0 term counted self once
    c[idxs] -= 1
    return c, idxs


def analyze(points, verbose=False):
    """Full local analysis: addable vertices, 1-swaps, 1-removal-2-add and 2-removal-3-add tests."""
    pts = [tuple(int(x) for x in p) for p in points]
    c, idxs = conflict_c(pts)
    S = np.zeros(N, dtype=bool)
    S[idxs] = True
    outside = ~S
    addable = np.nonzero((c == 0) & outside)[0]
    c1 = np.nonzero((c == 1) & outside)[0]
    c2 = np.nonzero((c == 2) & outside)[0]
    s_list = [C.enc(p) for p in pts]
    s_set = set(s_list)
    # map s idx -> position
    pos = {s: i for i, s in enumerate(s_list)}
    c1_by_s = {}
    for y in c1.tolist():
        yc = COORDS[y]
        found = None
        for b in B_NZ:
            sc = (yc - b) % P
            si = int(sc[0] * POWERS_I[0] + sc[1] * POWERS_I[1] + sc[2] * POWERS_I[2]
                     + sc[3] * POWERS_I[3] + sc[4] * POWERS_I[4])
            if si in s_set:
                found = si
                break
        if found is not None:
            c1_by_s.setdefault(pos[found], []).append(y)
    c2_by_pair = {}
    for y in c2.tolist():
        yc = COORDS[y]
        hits = []
        for b in B_NZ:
            sc = (yc - b) % P
            si = int(sc[0] * POWERS_I[0] + sc[1] * POWERS_I[1] + sc[2] * POWERS_I[2]
                     + sc[3] * POWERS_I[3] + sc[4] * POWERS_I[4])
            if si in s_set:
                hits.append(pos[si])
                if len(hits) == 2:
                    break
        if len(hits) == 2:
            c2_by_pair.setdefault(tuple(sorted(hits)), []).append(y)
    n_swaps = sum(len(v) for v in c1_by_s.values())

    def nonconflict(y, z):
        d = np.abs(COORDS[y] - COORDS[z])
        cyc = np.minimum(d, P - d)
        return not bool((cyc <= 1).all())

    # r=1: remove one s, add two new vertices (both from c1_by_s[s]) pairwise nonconflicting
    cand368_r1 = None
    for s_pos, ys in c1_by_s.items():
        if len(ys) >= 2:
            for a in range(len(ys)):
                for b_ in range(a + 1, len(ys)):
                    if nonconflict(ys[a], ys[b_]):
                        Snew = [pts[i] for i in range(len(pts)) if i != s_pos] + \
                               [tuple(int(x) for x in COORDS[ys[a]]),
                                tuple(int(x) for x in COORDS[ys[b_]])]
                        cand368_r1 = Snew
                        break
                if cand368_r1 is not None:
                    break
        if cand368_r1 is not None:
            break

    # r=2: remove pair s1,s2, add three new vertices pairwise nonconflicting
    cand368_r2 = None
    pair_candidates = []
    keys = list(c1_by_s.keys())
    for i in range(len(pts)):
        for j in range(i + 1, len(pts)):
            tot = len(c1_by_s.get(i, [])) + len(c1_by_s.get(j, [])) + len(c2_by_pair.get((i, j), []))
            if tot >= 3:
                pair_candidates.append((tot, i, j))
    pair_candidates.sort(reverse=True)
    pair_candidates = pair_candidates[:2000]
    for tot, i, j in pair_candidates:
        ys = list(dict.fromkeys(c1_by_s.get(i, []) + c1_by_s.get(j, []) + c2_by_pair.get((i, j), [])))
        # need independent triple
        found = None
        L = len(ys)
        for a in range(L):
            for b_ in range(a + 1, L):
                if not nonconflict(ys[a], ys[b_]):
                    continue
                for cc in range(b_ + 1, L):
                    if nonconflict(ys[a], ys[cc]) and nonconflict(ys[b_], ys[cc]):
                        found = (ys[a], ys[b_], ys[cc])
                        break
                if found:
                    break
            if found:
                break
        if found:
            keep = [pts[k] for k in range(len(pts)) if k not in (i, j)]
            Snew = keep + [tuple(int(x) for x in COORDS[y]) for y in found]
            cand368_r2 = Snew
            break

    out = {
        "M": len(pts),
        "addable_count": int(len(addable)),
        "addable_vertices": [tuple(int(x) for x in COORDS[y]) for y in addable[:20].tolist()],
        "n_c1_vertices": int(len(c1)),
        "n_c2_vertices": int(len(c2)),
        "valid_1_swap_count": int(n_swaps),
        "n_s_with_1swap": len(c1_by_s),
        "n_pairs_with_3addable": len(pair_candidates),
        "cand368_r1": cand368_r1,
        "cand368_r2": cand368_r2,
    }
    if verbose:
        print({k: v for k, v in out.items() if not k.startswith("cand368")}, flush=True)
    return out


def verify_and_save(points, tag, libdir):
    """Exact-verify a 367/368 set and save WITNESS_FORMAT JSON; return summary."""
    pts = [tuple(int(x) for x in p) for p in points]
    v = C.verify_candidate_points(pts, d=5)
    assert v["ok"], f"invalid set {tag}: {v}"
    M = len(pts)
    obj = {"witness_id": f"lq-p2-w22-{tag}", "kind": "discrete_z7", "d": 5,
           "claimed_M": M, "points": [list(p) for p in sorted(pts)],
           "source": {"pod": "pod2_d5_push", "agent": "lq-p2-w22",
                      "method": "randomized 1-swap local library from seeds/d5_M367.txt"}}
    p = libdir / f"{tag}.json"
    p.write_text(json.dumps(obj))
    import hashlib
    sha = hashlib.sha256(p.read_bytes()).hexdigest()
    return {"tag": tag, "M": M, "path": str(p), "sha256": sha,
            "verification": v, "bound": C.pe.check_bound(M, 5)}


def main(seconds=150.0, seed_run=7, max_library=25):
    rng = random.Random(seed_run)
    t0 = time.time()
    libdir = HERE / "library"
    libdir.mkdir(exist_ok=True)
    seed = C.parse_points_txt(C.CAMPAIGN / "seeds" / "d5_M367.txt")
    print("Analyzing seed ...", flush=True)
    a = analyze(seed, verbose=True)
    print("seed analysis time", round(time.time() - t0, 2), flush=True)
    library = {}
    summary = {"seed_analysis": a, "library": [], "candidate_368": None,
               "ruin_recreate_trials": 0, "ruin_recreate_best": 0}
    if a["cand368_r1"] is not None or a["cand368_r2"] is not None:
        cand = a["cand368_r1"] or a["cand368_r2"]
        r = verify_and_save(cand, "candidate_M368_seed", HERE)
        summary["candidate_368"] = r
        print("FOUND 368 from seed analysis!", r["sha256"], flush=True)
    vs = verify_and_save(seed, "lib_seed_copy", libdir)
    library[vs["sha256"]] = (seed, vs, a)
    summary["library"].append({**vs, "analysis": {k: v for k, v in a.items() if not k.startswith("cand368")}})

    # ---- random walk over valid 1-swaps -----------------------------------
    cur = list(seed)
    cur_analysis = a
    steps = 0
    while time.time() - t0 < seconds * 0.55 and len(library) < max_library:
        steps += 1
        # build valid 1-swaps for cur
        c, idxs = conflict_c(cur)
        S = np.zeros(N, dtype=bool)
        S[idxs] = True
        c1 = np.nonzero((c == 1) & ~S)[0]
        s_list = [C.enc(p) for p in cur]
        s_set = set(s_list)
        swaps = []
        for y in c1.tolist():
            yc = COORDS[y]
            for b in B_NZ:
                sc = (yc - b) % P
                si = int(sc[0] * POWERS_I[0] + sc[1] * POWERS_I[1] + sc[2] * POWERS_I[2]
                         + sc[3] * POWERS_I[3] + sc[4] * POWERS_I[4])
                if si in s_set:
                    swaps.append((s_list.index(si), y))
                    break
        if not swaps:
            break
        # pick a random swap, occasionally a few steps
        s_pos, y = swaps[rng.randrange(len(swaps))]
        newpts = [cur[i] for i in range(len(cur)) if i != s_pos] + \
                 [tuple(int(x) for x in COORDS[y])]
        # canonical sorted
        newpts = sorted(tuple(int(x) for x in p) for p in newpts)
        v = C.verify_candidate_points(newpts, d=5)
        if not v["ok"]:
            print("WARNING invalid swap generated", flush=True)
            break
        cur = newpts
        # save if new
        # compute hash quickly via json of points
        key = json.dumps([list(p) for p in newpts])
        import hashlib
        h = hashlib.sha256(key.encode()).hexdigest()
        if h not in library:
            an = analyze(newpts)
            vs = verify_and_save(newpts, f"lib_{len(library):02d}", libdir)
            library[h] = (newpts, vs, an)
            summary["library"].append({**vs, "analysis": {k: v for k, v in an.items() if not k.startswith("cand368")}})
            print(f"library[{len(library)}] M={vs['M']} add={an['addable_count']} "
                  f"c1={an['n_c1_vertices']} c2={an['n_c2_vertices']} swaps={an['valid_1_swap_count']} "
                  f"t={time.time()-t0:.1f}s", flush=True)
            if an["cand368_r1"] is not None or an["cand368_r2"] is not None:
                cand = an["cand368_r1"] or an["cand368_r2"]
                r = verify_and_save(cand, "candidate_M368", HERE)
                summary["candidate_368"] = r
                print("FOUND 368 via library analysis!", r["sha256"], flush=True)
                break
        if time.time() - t0 > seconds * 0.55:
            break

    # ---- ruin & recreate local search (r=1,2,3 removals, greedy random refill)
    cur = list(seed)
    best = len(cur)
    while time.time() - t0 < seconds and summary["candidate_368"] is None:
        summary["ruin_recreate_trials"] += 1
        r = rng.choice([1, 2, 2, 3, 3, 4])
        rem = set(rng.sample(range(len(cur)), r))
        T = [cur[i] for i in range(len(cur)) if i not in rem]
        cT, _ = conflict_c(T)
        ST = np.zeros(N, dtype=bool)
        ST[idxs_of(T)] = True
        while True:
            add = np.nonzero((cT == 0) & ~ST)[0]
            if len(add) == 0:
                break
            y = int(add[rng.randrange(len(add))])
            T.append(tuple(int(x) for x in COORDS[y]))
            # update cT: decrement conflicts for neighbours of y
            yc = COORDS[y]
            nb = (yc + B_NZ) % P
            nbi = nb @ POWERS
            # new y is now in S': for each existing/other vertex z, conflicts increase if z-y in B i.e. z in y+B
            cT[nbi] += 1
            ST[y] = True
            cT[y] = -1  # mark in set so it is not addable again
        if len(T) > best:
            best = len(T)
            print(f"ruin-recreate new best {best} (trial {summary['ruin_recreate_trials']}, t={time.time()-t0:.1f}s)", flush=True)
        if len(T) >= 368:
            v = C.verify_candidate_points(T, d=5)
            if v["ok"]:
                r368 = verify_and_save(T, "candidate_M368_ruin", HERE)
                summary["candidate_368"] = r368
                print("FOUND 368 via ruin-recreate!", r368["sha256"], flush=True)
                break
        if len(T) >= 367:
            # record any new 367 set briefly
            pass
        cur = T if len(T) >= len(cur) - 1 else cur
        summary["ruin_recreate_best"] = max(summary["ruin_recreate_best"], len(T))

    summary["seconds"] = round(time.time() - t0, 2)
    summary["n_library_distinct"] = len(library)
    summary["random_walk_steps"] = steps
    # strip huge per-analysis details for summary size
    for rec in summary["library"]:
        rec["analysis"].pop("addable_vertices", None)
    (HERE / "library_summary.json").write_text(json.dumps(summary, indent=1))
    print("DONE", {k: summary[k] for k in ("seconds", "n_library_distinct", "random_walk_steps",
                                           "ruin_recreate_trials", "ruin_recreate_best")})
    print("candidate_368:", None if summary["candidate_368"] is None else summary["candidate_368"]["sha256"])


if __name__ == "__main__":
    sec = float(sys.argv[1]) if len(sys.argv) > 1 else 150.0
    main(seconds=sec)
