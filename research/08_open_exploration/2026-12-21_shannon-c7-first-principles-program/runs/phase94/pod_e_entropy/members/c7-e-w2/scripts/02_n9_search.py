#!/usr/bin/env python3
"""p94-w2: factor n9 (KORDER rank3 n9 D47) structural + exhaustive + deep SA/ILS.

Modes:
  structural  exhaustive single-column replacements (286 feasible canon),
              single-entry, two-entry, shears, scalings.
  twocol      exhaustive TWO-column replacements with each new column from its
              exact hitting-feasible set (solver94), hitting re-checked.
  sa          fresh-seed multi-worker SA/ILS/evolution/beam-lite, budget seconds.
Fresh seeds 9402xx.
"""
from __future__ import annotations
import json, sys, time, itertools, math
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import lib94 as M
import lib91 as L
import codes94 as C
import solver94 as S

OUT = HERE.parent / "outputs"
OUT.mkdir(exist_ok=True)

BASE_F = 0.41896528721670934     # float C trie baseline n9
BASE_N21_F = 0.9468978101679006


def make_ev9():
    return C.Eval9(cache=24)


def valid(K, r=3, n=9):
    K = np.asarray(K, dtype=np.int64) % 7
    if L.rank_mod7(K) != r:
        return False
    return S.is_hitting(K, C.allvec(r))


def run_structural():
    ev = make_ev9()
    K0 = M.K9
    R0 = ev.eval_K(K0)["R_phi"]
    res = {"baseline_R_phi": R0, "baseline_R_phi_float_ref": BASE_F, "seeds": "deterministic 940201",
           "best": None, "lower": [], "ties": 0, "tie_distinct_D": 0, "counts": {}}
    t0 = time.time()
    best = {"R": R0, "K": K0.tolist(), "tag": "baseline"}
    rows_all = []

    def consider(K, tag, extra=None):
        nonlocal best
        if not valid(K):
            return None
        st = ev.eval_K(K)
        r = st["R_phi"]
        if r < best["R"] - 1e-11:
            best = {"R": r, "K": K.tolist(), "tag": tag, "extra": extra}
            res["lower"].append({"tag": tag, "R": r, "extra": extra, "K": K.tolist()})
        elif abs(r - R0) <= 1e-11:
            res["ties"] += 1
            if extra is not None:
                extra["tie_R"] = r
        return r, st

    # ---- exhaustive single-column replacements (feasible canon set) ----
    fl = C.feasible_lists(K0)
    Rset = set()
    n_eval = 0
    for j in range(9):
        V, info = fl[j]
        for v in V:
            K = K0.copy(); K[:, j] = v
            out = consider(K, "single_col", {"j": int(j), "v": [int(x) for x in v]})
            n_eval += 1
            if out and abs(out[0] - R0) <= 1e-11:
                Rset.add(tuple(M.K9.astype(int).tolist()[0]) if False else tuple(np.asarray(L.rref_mod7(K)[0]).ravel().tolist()))
    res["counts"]["single_col"] = n_eval
    res["single_col_distinct_tie_rrefs"] = len(Rset)

    # ---- exhaustive single-entry edits ----
    n_eval = 0
    for i in range(3):
        for j in range(9):
            for val in range(7):
                if val == int(K0[i, j]):
                    continue
                K = K0.copy(); K[i, j] = val
                consider(K, "single_entry", {"i": i, "j": j, "val": val})
                n_eval += 1
    res["counts"]["single_entry"] = n_eval

    # ---- exhaustive two-entry edits ----
    C3 = C.allvec(3)
    masks0 = [S.hit_mask(K0[:, j], C3) for j in range(9)]
    n_eval = 0
    for j1, j2 in itertools.combinations(range(9), 2):
        base = np.zeros(len(C3), dtype=bool)
        for k in range(9):
            if k != j1 and k != j2:
                base |= masks0[k]
        base[0] = True
        for i1 in range(3):
            for i2 in range(3):
                for v1 in range(1, 7):
                    # delta edits: K[i,j] += v1
                    for v2 in range(1,7):
                        K = K0.copy()
                        K[i1, j1] = (K[i1, j1] + v1) % 7
                        K[i2, j2] = (K[i2, j2] + v2) % 7
                        cov = base | S.hit_mask(K[:, j1], C3) | S.hit_mask(K[:, j2], C3)
                        n_eval += 1
                        if not cov.all():
                            continue
                        consider(K, "two_entry", {"i1": i1, "j1": j1, "v1": v1,
                                                  "i2": i2, "j2": j2, "v2": v2})
    # same-column two-entry edits
    for j in range(9):
        base = np.zeros(len(C3), dtype=bool)
        for k in range(9):
            if k != j:
                base |= masks0[k]
        base[0] = True
        for i1, i2 in itertools.combinations(range(3), 2):
            for v1 in range(1, 7):
                for v2 in range(1, 7):
                    K = K0.copy()
                    K[i1, j] = (K[i1, j] + v1) % 7
                    K[i2, j] = (K[i2, j] + v2) % 7
                    cov = base | S.hit_mask(K[:, j], C3)
                    n_eval += 1
                    if not cov.all():
                        continue
                    consider(K, "two_entry_samecol", {"i1": i1, "i2": i2, "j": j, "v1": v1, "v2": v2})
    res["counts"]["two_entry"] = n_eval

    # ---- exhaustive shears ----
    n_eval = 0
    for i in range(9):
        for j in range(9):
            if i == j:
                continue
            for a in range(1, 7):
                K = K0.copy()
                K[:, j] = (K[:, j] + a * K[:, i]) % 7
                consider(K, "shear", {"i": i, "j": j, "a": a})
                n_eval += 1
    res["counts"]["shear"] = n_eval

    # ---- exhaustive scalings ----
    n_eval = 0
    for j in range(9):
        for a in range(2, 7):
            K = K0.copy(); K[:, j] = (a * K[:, j]) % 7
            consider(K, "scale", {"j": j, "a": a})
            n_eval += 1
    res["counts"]["scale"] = n_eval

    res["best"] = best
    res["n_candidates"] = sum(res["counts"].values())
    res["any_lower"] = len(res["lower"]) > 0
    res["elapsed_s"] = round(time.time() - t0, 2)
    (OUT / "02_n9_structural.json").write_text(json.dumps(res, indent=1))
    print("structural counts", res["counts"], "best", best["R"], best["tag"],
          "lower", len(res["lower"]), "ties", res["ties"], "sec", res["elapsed_s"], flush=True)


def run_twocol():
    ev = make_ev9()
    K0 = M.K9
    R0 = ev.eval_K(K0)["R_phi"]
    fl = C.feasible_lists(K0)
    C3 = C.allvec(3)
    masks0 = [S.hit_mask(K0[:, j], C3) for j in range(9)]
    t0 = time.time()
    res = {"baseline_R_phi": R0, "seeds": "deterministic 940202", "lower": [],
           "best": {"R": R0, "K": K0.tolist(), "tag": "baseline"},
           "counts": {}, "ties": 0, "valid": 0, "n_proposals": 0}
    best = res["best"]
    for j1, j2 in itertools.combinations(range(9), 2):
        V1 = fl[j1][0]; V2 = fl[j2][0]
        base = np.zeros(len(C3), dtype=bool)
        for k in range(9):
            if k != j1 and k != j2:
                base |= masks0[k]
        base[0] = True
        for v1 in V1:
            K = K0.copy(); K[:, j1] = v1
            cov1 = base | S.hit_mask(v1, C3)
            for v2 in V2:
                res["n_proposals"] += 1
                cov = cov1 | S.hit_mask(v2, C3)
                if not cov.all():
                    continue
                K[:, j2] = v2
                if L.rank_mod7(K) != 3:
                    continue
                res["valid"] += 1
                r = ev.eval_K(K)["R_phi"]
                if r < best["R"] - 1e-11:
                    best = {"R": r, "K": K.tolist(), "tag": "twocol",
                            "j1": int(j1), "j2": int(j2)}
                    res["best"] = best
                    res["lower"].append({"j1": int(j1), "j2": int(j2),
                                         "v1": [int(x) for x in v1], "v2": [int(x) for x in v2],
                                         "R": r, "K": K.tolist()})
                elif abs(r - R0) <= 1e-11:
                    res["ties"] += 1
    res["any_lower"] = len(res["lower"]) > 0
    res["elapsed_s"] = round(time.time() - t0, 2)
    (OUT / "02_n9_twocol.json").write_text(json.dumps(res, indent=1))
    print("twocol proposals", res["n_proposals"], "valid", res["valid"],
          "best", best["R"], best["tag"], "lower", len(res["lower"]),
          "ties", res["ties"], "sec", res["elapsed_s"], flush=True)


# ------------------------- deep SA / ILS / evolution -------------------------
def _sa_worker(args):
    wid, seed, budget, start_mode = args
    rng = np.random.default_rng(seed)
    ev = make_ev9()
    K0 = M.K9
    fl = C.feasible_lists(K0)
    Vlists = [np.asarray(fl[j][0], dtype=np.int64) for j in range(9)]
    R0 = ev.eval_K(K0)["R_phi"]
    best = {"R": R0, "K": K0.tolist()}
    stats = {"evals": 0, "accepted": 0, "restarts": 0, "ties": 0,
             "moves": {k: 0 for k in ("col1", "col_pair", "entries", "shear",
                                        "scale", "swap", "multi", "gauge")},
             "below": 0}
    t0 = time.time()

    def evK(K):
        stats["evals"] += 1
        return ev.eval_K(K)["R_phi"]

    def hit(K):
        return S.is_hitting(K, C.allvec(3)) and L.rank_mod7(K) == 3

    def propose(K, rng, modeTemp):
        stats["moves"]["gauge"] += 0
        t = rng.random()
        if t < 0.34:
            j = int(rng.integers(9))
            v = Vlists[j][int(rng.integers(len(Vlists[j])))]
            if np.array_equal(v % 7, K[:, j] % 7) or np.array_equal((7 - v) % 7, K[:, j] % 7):
                # force a different vector
                v = Vlists[j][int(rng.integers(len(Vlists[j])))]
            K2 = K.copy(); K2[:, j] = v
            stats["moves"]["col1"] += 1
            return K2
        if t < 0.50:
            j1, j2 = rng.choice(9, size=2, replace=False)
            v1 = Vlists[int(j1)][int(rng.integers(len(Vlists[int(j1)])))]
            v2 = Vlists[int(j2)][int(rng.integers(len(Vlists[int(j2)])))]
            K2 = K.copy(); K2[:, j1] = v1; K2[:, j2] = v2
            stats["moves"]["col_pair"] += 1
            return K2
        if t < 0.68:
            nm = int(rng.integers(1, 4))
            K2 = K.copy()
            for _ in range(nm):
                i = int(rng.integers(3)); j = int(rng.integers(9))
                d = int(rng.integers(1, 7))
                K2[i, j] = (K2[i, j] + d) % 7
            stats["moves"]["entries"] += 1
            return K2
        if t < 0.78:
            i, j = rng.choice(9, size=2, replace=False)
            a = int(rng.integers(1, 7))
            K2 = K.copy(); K2[:, j] = (K2[:, j] + a * K2[:, i]) % 7
            stats["moves"]["shear"] += 1
            return K2
        if t < 0.83:
            j = int(rng.integers(9)); a = int(rng.integers(2, 7))
            K2 = K.copy(); K2[:, j] = (a * K2[:, j]) % 7
            stats["moves"]["scale"] += 1
            return K2
        if t < 0.90:
            j1, j2 = rng.choice(9, size=2, replace=False)
            K2 = K.copy(); K2[:, [j1, j2]] = K2[:, [j2, j1]]
            stats["moves"]["swap"] += 1
            return K2
        if t < 0.97:
            # multi: randomise k columns with random feasible-column vectors
            K2 = K.copy()
            kcols = rng.choice(9, size=int(rng.integers(2, 5)), replace=False)
            for j in kcols:
                j = int(j)
                K2[:, j] = Vlists[j][int(rng.integers(len(Vlists[j])))]
            stats["moves"]["multi"] += 1
            return K2
        # gauge + single entry edit
        K2 = C.random_gauge(K, rng, ops=6)
        i = int(rng.integers(3)); j = int(rng.integers(9))
        K2[i, j] = (K2[i, j] + int(rng.integers(1, 7))) % 7
        stats["moves"]["gauge"] += 1
        return K2

    cur = K0.copy(); curR = R0
    bestK = cur.copy(); bestR = curR
    T0 = 0.02
    last_improve = time.time()
    it = 0
    while time.time() - t0 < budget:
        it += 1
        K2 = propose(cur, rng, 0)
        if not hit(K2):
            continue
        r = evK(K2)
        if r < bestR - 1e-12:
            bestR = r; bestK = K2.copy()
            stats["below"] += 1
        if r <= curR + 1e-12:
            # greedy accept incl ties; ties accepted with small prob to drift plateau
            if r < curR - 1e-12 or rng.random() < 0.15:
                cur = K2; curR = r
                stats["accepted"] += 1
        else:
            T = T0 * max(0.05, 1.0 - (time.time() - t0) / budget)
            if rng.random() < math.exp(-(r - curR) / T):
                cur = K2; curR = r
                stats["accepted"] += 1
        if abs(curR - R0) <= 1e-11 and rng.random() < 0.15:
            stats["ties"] += 1
        # restart / ILS kick on stagnation
        if time.time() - last_improve > max(2.0, budget * 0.05) and rng.random() < 0.02:
            stats["restarts"] += 1
            cur = bestK.copy()
            # kick by feasible column replacements
            for _ in range(int(rng.integers(1, 4))):
                j = int(rng.integers(9))
                cur[:, j] = Vlists[j][int(rng.integers(len(Vlists[j])))]
            if not hit(cur):
                cur = K0.copy()
            curR = evK(cur) if hit(cur) else R0
            if hit(cur):
                pass
            last_improve = time.time()
        if it % 500 == 0 and curR < bestR - 1e-12:
            pass
    stats["elapsed"] = round(time.time() - t0, 2)
    return {"wid": wid, "seed": seed, "budget": budget,
            "best_R": bestR, "best_K": bestK.tolist(), "baseline_R": R0,
            "best_below_baseline": bool(bestR < R0 - 1e-11), "stats": stats}


def run_sa(workers, budget, seedbase):
    import multiprocessing as mp
    tasks = [(w, seedbase + w, budget, "gauge") for w in range(workers)]
    ctx = mp.get_context("spawn")
    t0 = time.time()
    with ctx.Pool(workers) as pool:
        outs = pool.map(_sa_worker, tasks)
    res = {"seeds": [seedbase + w for w in range(workers)], "workers": workers,
           "budget_s": budget, "results": outs,
           "total_evals": int(sum(o["stats"]["evals"] for o in outs)),
           "best_R": min(o["best_R"] for o in outs),
           "baseline_R": outs[0]["baseline_R"],
           "any_below": any(o["best_below_baseline"] for o in outs),
           "elapsed_s": round(time.time() - t0, 2)}
    res["best"] = min(outs, key=lambda o: o["best_R"])
    (OUT / ("02_n9_sa_%d.json" % seedbase)).write_text(json.dumps(res, indent=1))
    print("n9 SA workers", workers, "evals", res["total_evals"],
          "best", res["best_R"], "baseline", res["baseline_R"],
          "any_below", res["any_below"], "sec", res["elapsed_s"], flush=True)




def _mask_int(v, C3, ALLB):
    m = S.hit_mask(v, C3)
    return int.from_bytes(np.packbits(m, bitorder="little").tobytes(), "little")


def _tricol_worker(args):
    task_id, triples, seed = args
    K0 = M.K9
    ev = make_ev9()
    R0 = ev.eval_K(K0)["R_phi"]
    C3 = C.allvec(3)
    ALLB = (1 << len(C3)) - 1
    fl = C.feasible_lists(K0)
    Vlists = [np.asarray(fl[j][0], dtype=np.int64) for j in range(9)]
    masks0 = [_mask_int(K0[:, j], C3, ALLB) for j in range(9)]
    Vmask = [[_mask_int(v, C3, ALLB) for v in Vlists[j]] for j in range(9)]
    best = {"R": R0, "K": K0.tolist(), "tag": "baseline"}
    lower = []
    stats = {"proposals": 0, "valid": 0, "evals": 0, "ties": 0}
    for (j1, j2, j3) in triples:
        base = 0
        for k in range(9):
            if k not in (j1, j2, j3):
                base |= masks0[k]
        base |= 1  # ignore zero vector c=0
        K1 = K0.copy()
        for a1, v1 in enumerate(Vlists[j1]):
            cov1 = base | Vmask[j1][a1]
            K1[:, j1] = v1
            K2 = K1
            for a2, v2 in enumerate(Vlists[j2]):
                cov2 = cov1 | Vmask[j2][a2]
                K2[:, j2] = v2
                for a3, v3 in enumerate(Vlists[j3]):
                    stats["proposals"] += 1
                    if (cov2 | Vmask[j3][a3]) != ALLB:
                        continue
                    K = K2.copy(); K[:, j3] = v3
                    if L.rank_mod7(K) != 3:
                        continue
                    stats["valid"] += 1
                    stats["evals"] += 1
                    r = ev.eval_K(K)["R_phi"]
                    if r < best["R"] - 1e-11:
                        best = {"R": r, "K": K.tolist(), "tag": "tricol",
                                "cols": [int(j1), int(j2), int(j3)]}
                        lower.append({"cols": [int(j1), int(j2), int(j3)],
                                      "v1": [int(x) for x in v1],
                                      "v2": [int(x) for x in v2],
                                      "v3": [int(x) for x in v3],
                                      "R": r, "K": K.tolist()})
                    elif abs(r - R0) <= 1e-11:
                        stats["ties"] += 1
    return {"task": task_id, "best": best, "lower": lower, "stats": stats}


def run_tricol(workers):
    import multiprocessing as mp
    triples = list(itertools.combinations(range(9), 3))  # 84 triples
    # round-robin split triples among workers for balance (big triples are those with cols 4,5)
    buckets = [triples[w::workers] for w in range(workers)]
    tasks = [(w, buckets[w], 940203 + w) for w in range(workers)]
    ctx = mp.get_context("spawn")
    t0 = time.time()
    with ctx.Pool(workers) as pool:
        outs = pool.map(_tricol_worker, tasks)
    best = min([o["best"] for o in outs] + [{"R": BASE_F, "K": M.K9.tolist(), "tag": "baseline"}],
               key=lambda x: x["R"])
    lower = [x for o in outs for x in o["lower"]]
    stats = {k: int(sum(o["stats"][k] for o in outs))
             for k in ("proposals", "valid", "evals", "ties")}
    res = {"mode": "n9 exhaustive three-column replacement over per-column "
                   "hitting-feasible sets (with global hitting re-check)",
           "workers": workers, "seeds": [940203 + w for w in range(workers)],
           "stats": stats, "best": best, "lower": lower,
           "any_lower": len(lower) > 0, "elapsed_s": round(time.time() - t0, 2)}
    (OUT / "02_n9_tricol.json").write_text(json.dumps(res, indent=1))
    print("n9 tricol proposals", stats["proposals"], "valid", stats["valid"],
          "evals", stats["evals"], "ties", stats["ties"], "best", best["R"],
          "lower", len(lower), "sec", res["elapsed_s"], flush=True)


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "structural"
    if mode == "structural":
        run_structural()
    elif mode == "twocol":
        run_twocol()
    elif mode == "sa":
        workers = int(sys.argv[2]) if len(sys.argv) > 2 else 4
        budget = float(sys.argv[3]) if len(sys.argv) > 3 else 60
        seedbase = int(sys.argv[4]) if len(sys.argv) > 4 else 940201
        run_sa(workers, budget, seedbase)
    elif mode == "tricol":
        workers = int(sys.argv[2]) if len(sys.argv) > 2 else 6
        run_tricol(workers)
