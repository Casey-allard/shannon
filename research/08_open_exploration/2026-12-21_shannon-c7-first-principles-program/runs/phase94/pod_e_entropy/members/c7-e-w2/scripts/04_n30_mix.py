#!/usr/bin/env python3
"""p94-w2: direct n30 F1/F2 mixing search + reduction/coset evidence + exhaustive
F2 single/two-entry U (B-first order) + coset21 spectrum sampling.

Modes:
  theorem   verify F1 formula vs direct; F2 B-first formula vs direct; write JSON
  cosets    n21 coset R_phi sample (weight-1, weight-2 exhaustive, random,
            +-1 supports)
  f1wave    F1 formula random/local wave (formula is exact under theorem)
  f2exh     exhaustive F2 U single-entry + two-entry (B-first ordered)
  f2random  fresh-seed random/sparse U wave (B-first formula)
  f2natural direct natural-order F2 direct eval on sparse/random U samples
Fresh seeds 94xxxx.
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
import mix94 as X

OUT = HERE.parent / "outputs"
BASE30_F = 1.3658630973848302
BASE21_F = 0.9468978101679006
BASE9_F = 0.41896528721670934


def enc7(V):
    """V (...,7) -> base-7 key."""
    V = np.mod(np.asarray(V, dtype=np.int64), 7)
    key = V[..., 0].copy()
    p = 7
    for i in range(1, V.shape[-1]):
        key += V[..., i] * p
        p *= 7
    return key


def dec7(keys):
    keys = np.asarray(keys, dtype=np.int64)
    V = np.empty(keys.shape + (7,), dtype=np.int64)
    k = keys.copy()
    for i in range(7):
        V[..., i] = k % 7
        k //= 7
    return V


def run_theorem():
    t0 = time.time()
    Mx = X.Mix94()
    res = {"checks": [], "pass": True}

    def chk(name, cond, detail=None):
        res["checks"].append({"name": name, "ok": bool(cond), "detail": detail})
        if not cond:
            res["pass"] = False
        print(("PASS " if cond else "FAIL ") + name + " :: " + str(detail), flush=True)

    R9 = Mx.R9coset
    r9_0 = float(R9[0])
    chk("n9_coset_min_unique_at_0",
        abs(r9_0 - Mx.R9base) < 1e-11 and (R9 < r9_0 - 1e-11).sum() == 0 and
        (np.abs(R9 - r9_0) <= 1e-11).sum() == 1,
        {"min": float(R9.min()), "argmin": int(R9.argmin()),
         "second": float(np.partition(R9, 1)[1]), "max": float(R9.max())})
    zs = Mx.Z9coset
    chk("n9_coset_Z_uniform_hitting_identity",
        float((zs.max() - zs.min()) / zs.max()) < 1e-11,
        float((zs.max() - zs.min()) / zs.max()))
    res["n9_coset_spectrum"] = {
        "n": 343, "min": float(R9.min()), "argmin": int(R9.argmin()),
        "second_smallest": float(np.partition(R9, 1)[1]), "max": float(R9.max()),
        "base_Rphi9": Mx.R9base,
        "Z9_min": float(zs.min()), "Z9_max": float(zs.max()),
        "table": R9.tolist()}

    # F1 formula vs direct (a few W)
    rng = np.random.default_rng(940601)
    Wcases = []
    W = np.zeros((3, 21), dtype=np.int64); Wcases.append(("zero", W))
    W = np.zeros((3, 21), dtype=np.int64); W[:, 5] = [2, 3, 4]; Wcases.append(("col5", W))
    W = np.zeros((3, 21), dtype=np.int64); W[:, 13] = [1, 6, 3]; Wcases.append(("col13", W))
    Wcases.append(("dense", rng.integers(0, 7, size=(3, 21))))
    f1rec = []
    for name, W in Wcases:
        rf, _ = Mx.eval_F1_formula(W)
        direct = Mx.eval_F1_direct(W)
        dv = abs(rf - direct["R_phi"])
        chk("F1_formula_vs_direct_" + name, dv < 1e-9,
            {"formula": rf, "direct": direct["R_phi"], "diff": rf - direct["R_phi"],
             "D_size": direct["D_size"]})
        f1rec.append({"name": name, "formula": rf, "direct": direct["R_phi"],
                      "D_size": direct["D_size"]})
    res["f1_formula_checks"] = f1rec

    # F2 B-first formula vs direct BA order
    Ucases = []
    Ucases.append(("zero", np.zeros((7, 9), dtype=np.int64)))
    U = np.zeros((7, 9), dtype=np.int64); U[0, 3] = 2; Ucases.append(("single", U))
    Ucases.append(("dense", rng.integers(0, 7, size=(7, 9))))
    orderBA = list(range(21, 30)) + list(range(21))
    f2rec = []
    for name, U in Ucases:
        rb = Mx.eval_F2_Bfirst(U)
        direct = Mx.eval_F2_direct(U, order=orderBA)
        dv = abs(rb[0] - direct["R_phi"])
        chk("F2_Bfirst_formula_vs_direct_" + name, dv < 1e-9,
            {"formula": rb[0], "direct_BA": direct["R_phi"], "diff": rb[0] - direct["R_phi"],
             "D_size": direct["D_size"]})
        f2rec.append({"name": name, "formula_Bfirst": rb[0],
                      "direct_BA": direct["R_phi"], "D_size": direct["D_size"]})
    res["f2_formula_checks"] = f2rec
    s0 = Mx.eval_F2_direct(np.zeros((7, 9), dtype=np.int64))
    chk("F2_zero_equals_baseline", abs(s0["R_phi"] - BASE30_F) < 1e-8, s0["R_phi"])
    res["elapsed_s"] = round(time.time() - t0, 2)
    (OUT / "04_mixing_theorem.json").write_text(json.dumps(res, indent=1))
    print("THEOREM PASS", res["pass"], "checks", len(res["checks"]), "sec", res["elapsed_s"], flush=True)


# ---------------- coset sampling ----------------
def _coset_worker(args):
    wid, targets = args
    Mx = X.Mix94()
    out = []
    for t in targets:
        t = np.asarray(t, dtype=np.int64) % 7
        r, nrows, ea, z = Mx.R21coset(t)
        out.append((r, nrows, ea, z, enc7(t)))
    return out


def run_cosets(workers, nrand, seedbase):
    import multiprocessing as mp
    # build target list
    targs = []
    # weight 0
    targs.append(("weight0", np.zeros(7, dtype=np.int64)))
    # weight 1: all 7*6
    for i in range(7):
        for a in range(1, 7):
            t = np.zeros(7, dtype=np.int64); t[i] = a
            targs.append(("weight1", t))
    # weight 2: all C(7,2)*36
    for i, j in itertools.combinations(range(7), 2):
        for a in range(1, 7):
            for b in range(1, 7):
                t = np.zeros(7, dtype=np.int64); t[i] = a; t[j] = b
                targs.append(("weight2", t))
    rng = np.random.default_rng(seedbase)
    # random arbitrary
    for _ in range(nrand):
        targs.append(("random", rng.integers(0, 7, size=7)))
    # random +-1 support (entries in {0,1,6})
    for _ in range(nrand // 2):
        t = rng.choice(np.array([0, 1, 6], dtype=np.int64), size=7)
        targs.append(("pm1", t))
    chunks = [[] for _ in range(workers)]
    for i, (tag, t) in enumerate(targs):
        chunks[i % workers].append((tag, t))
    # strip tags for worker, keep separate mapping
    ctx = mp.get_context("spawn")
    t0 = time.time()
    with ctx.Pool(workers) as pool:
        outs = pool.map(_coset_worker,
                        [(w, [t for (_, t) in chunks[w]]) for w in range(workers)])
    vals = []
    idx = 0
    for w in range(workers):
        for k, o in enumerate(outs[w]):
            tag = chunks[w][k][0]
            vals.append({"tag": tag, "Rphi": o[0], "size": o[1], "Ea": o[2],
                         "Z": o[3], "tcode": int(o[4])})
    allR = np.array([v["Rphi"] for v in vals])
    bytag = {}
    for tag in sorted(set(v["tag"] for v in vals)):
        arr = np.array([v["Rphi"] for v in vals if v["tag"] == tag])
        bytag[tag] = {"count": int(len(arr)), "min": float(arr.min()),
                      "max": float(arr.max()), "mean": float(arr.mean()),
                      "n_below_base": int((arr < BASE21_F - 1e-11).sum()),
                      "n_ties_base": int((np.abs(arr - BASE21_F) <= 1e-11).sum())}
    vals_sorted = sorted(vals, key=lambda x: x["Rphi"])
    res = {"seed": seedbase, "workers": workers,
           "n_cosets": len(vals), "base_R21": BASE21_F,
           "min": float(allR.min()), "max": float(allR.max()),
           "n_below_base": int((allR < BASE21_F - 1e-11).sum()),
           "n_ties_base": int((np.abs(allR - BASE21_F) <= 1e-11).sum()),
           "by_tag": bytag,
           "lowest10": vals_sorted[:10],
           "elapsed_s": round(time.time() - t0, 2),
           "Z_rel_spread": float((max(v["Z"] for v in vals) - min(v["Z"] for v in vals)) /
                                  max(v["Z"] for v in vals))}
    (OUT / ("04_coset21_sample_%d.json" % seedbase)).write_text(json.dumps(res, indent=1))
    print("cosets", res["n_cosets"], "min", res["min"], "below_base", res["n_below_base"],
          "ties", res["n_ties_base"], "sec", res["elapsed_s"], flush=True)
    print("by_tag", json.dumps(bytag), flush=True)
    return res


# ---------------- F1 waves (formula) ----------------
def _f1_worker(args):
    wid, seed, budget = args
    rng = np.random.default_rng(seed)
    Mx = X.Mix94()
    t0 = time.time()
    n = 0; best = BASE30_F; bestW = None; below = 0; ties = 0
    base21 = Mx.R21base
    while time.time() - t0 < budget:
        mode = rng.random()
        if mode < 0.4:
            W = np.zeros((3, 21), dtype=np.int64)
            k = int(rng.integers(1, 5))
            cols = rng.choice(21, size=k, replace=False)
            for j in cols:
                W[:, j] = rng.integers(1, 7, size=3)
        elif mode < 0.7:
            W = rng.integers(0, 7, size=(3, 21))
        else:
            W = np.zeros((3, 21), dtype=np.int64)
            W[rng.integers(3), rng.integers(21)] = int(rng.integers(1, 7))
        rf, _ = Mx.eval_F1_formula(W)
        n += 1
        if rf < best - 1e-12:
            best = rf; bestW = W.tolist()
        if rf < BASE30_F - 1e-9:
            below += 1
        if abs(rf - BASE30_F) <= 1e-9:
            ties += 1
    return {"wid": wid, "seed": seed, "evals": n, "best": best,
            "bestW": bestW, "below": below, "ties": ties}


def run_f1wave(workers, budget, seedbase):
    import multiprocessing as mp
    ctx = mp.get_context("spawn")
    t0 = time.time()
    with ctx.Pool(workers) as pool:
        outs = pool.map(_f1_worker, [(w, seedbase + w, budget) for w in range(workers)])
    res = {"seeds": [seedbase + w for w in range(workers)], "budget_s": budget,
           "total_evals": int(sum(o["evals"] for o in outs)),
           "best": min(o["best"] for o in outs),
           "below": int(sum(o["below"] for o in outs)),
           "ties": int(sum(o["ties"] for o in outs)),
           "baseline": BASE30_F, "results": outs,
           "elapsed_s": round(time.time() - t0, 2)}
    (OUT / ("04_f1wave_%d.json" % seedbase)).write_text(json.dumps(res, indent=1))
    print("f1wave evals", res["total_evals"], "best", res["best"], "below", res["below"],
          "ties", res["ties"], "sec", res["elapsed_s"], flush=True)


# ---------------- F2 B-first exhaustive single/two-entry U ----------------
def run_f2exh():
    t0 = time.time()
    Mx = X.Mix94()
    Rall = np.full(7 ** 7, np.nan, dtype=np.float64)
    # weight 0
    Rall[0] = Mx.R21coset(np.zeros(7, dtype=np.int64))[0]
    # weight 1 and 2
    tgts = []
    for i in range(7):
        for a in range(1, 7):
            t = np.zeros(7, dtype=np.int64); t[i] = a; tgts.append(t)
    for i, j in itertools.combinations(range(7), 2):
        for a in range(1, 7):
            for b in range(1, 7):
                t = np.zeros(7, dtype=np.int64); t[i] = a; t[j] = b; tgts.append(t)
    for t in tgts:
        Rall[enc7(t)] = Mx.R21coset(t)[0]
    assert not np.isnan(Rall[[enc7(t) for t in tgts]]).any()
    p9 = Mx.U9 / Mx.Z9
    D9T = Mx.D9.astype(np.int64).T          # 9 x 47
    pows = (7 ** np.arange(7)).astype(np.int64)

    def score_batch(Ub):
        # Ub: (b,7,9) int -> targets (b,7,47) = -(Ub @ D9T)
        tg = (-(Ub @ D9T)) % 7
        keys = tg @ pows
        Rv = Rall[keys]
        if np.isnan(Rv).any():
            raise RuntimeError("nan target")
        return Mx.R9base + (Rv * p9[None, None, :]).sum(axis=2)

    specs = []   # (tag, [(pos,val),...])
    # single entry
    for p in range(63):
        for a in range(1, 7):
            specs.append(("single", [(p, a)]))
    # two entries (distinct positions)
    for p1, p2 in itertools.combinations(range(63), 2):
        for a in range(1, 7):
            for b in range(1, 7):
                specs.append(("two", [(p1, a), (p2, b)]))
    print("F2 exhaustive specs", len(specs), flush=True)
    best = {"R": BASE30_F, "tag": "zero", "U": np.zeros((7, 9), dtype=int).tolist()}
    below = []; n_ties = 0
    B = 4000
    for s in range(0, len(specs), B):
        chunk = specs[s:s + B]
        Ub = np.zeros((len(chunk), 7, 9), dtype=np.int64)
        for i, (tag, ents) in enumerate(chunk):
            for (p, a) in ents:
                Ub[i, p // 9, p % 9] = a
        sc = score_batch(Ub)                  # (b,47)
        # average over y -> compute (b,)
        val = (sc * p9[None, :]).sum(axis=1)  # R9base + sum_y p9(y) R21(t_y)
        mn = int(val.argmin())
        if val[mn] < best["R"] - 1e-12:
            best = {"R": float(val[mn]), "tag": chunk[mn][0], "spec": chunk[mn][1],
                    "U": Ub[mn].tolist()}
        n_ties += int((np.abs(val - BASE30_F) <= 1e-10).sum())
        bidx = np.nonzero(val < BASE30_F - 1e-9)[0]
        for k in bidx[:20]:
            below.append({"R": float(val[k]), "tag": chunk[k][0],
                          "spec": chunk[k][1], "U": Ub[k].tolist()})
    res = {"mode": "exhaustive F2 U single-entry + two-entry (B-first order)",
           "seed": "deterministic 940701",
           "n_single": 378, "n_two": 70308, "n_total": len(specs),
           "baseline": BASE30_F, "best": best, "n_below": len(below),
           "below": below[:50], "n_ties": n_ties,
           "elapsed_s": round(time.time() - t0, 2)}
    (OUT / "04_f2exh_single_two.json").write_text(json.dumps(res, indent=1))
    print("f2exh best", best["R"], best["tag"], "below", len(below),
          "ties", n_ties, "sec", res["elapsed_s"], flush=True)


# ---------------- F2 random B-first wave ----------------
def _f2_worker(args):
    wid, seed, budget = args
    rng = np.random.default_rng(seed)
    Mx = X.Mix94()
    t0 = time.time()
    n = 0; best = BASE30_F; bestU = None; below = 0; ties = 0
    while time.time() - t0 < budget:
        mode = rng.random()
        U = np.zeros((7, 9), dtype=np.int64)
        if mode < 0.35:
            k = int(rng.integers(1, 4))
            for _ in range(k):
                U[rng.integers(7), rng.integers(9)] = int(rng.integers(1, 7))
        elif mode < 0.6:
            k = int(rng.integers(4, 12))
            for _ in range(k):
                U[rng.integers(7), rng.integers(9)] = int(rng.integers(1, 7))
        elif mode < 0.8:
            U = rng.integers(0, 7, size=(7, 9))
        else:
            # single column dense
            j = int(rng.integers(9))
            U[:, j] = rng.integers(0, 7, size=7)
        rb, _ = Mx.eval_F2_Bfirst(U)
        n += 1
        if rb < best - 1e-12:
            best = rb; bestU = U.tolist()
        if rb < BASE30_F - 1e-9:
            below += 1
        if abs(rb - BASE30_F) <= 1e-9:
            ties += 1
    return {"wid": wid, "seed": seed, "evals": n, "best": best,
            "bestU": bestU, "below": below, "ties": ties}


def run_f2random(workers, budget, seedbase):
    import multiprocessing as mp
    ctx = mp.get_context("spawn")
    t0 = time.time()
    with ctx.Pool(workers) as pool:
        outs = pool.map(_f2_worker, [(w, seedbase + w, budget) for w in range(workers)])
    res = {"seeds": [seedbase + w for w in range(workers)], "budget_s": budget,
           "total_evals": int(sum(o["evals"] for o in outs)),
           "best": min(o["best"] for o in outs),
           "below": int(sum(o["below"] for o in outs)),
           "ties": int(sum(o["ties"] for o in outs)),
           "baseline": BASE30_F, "results": outs,
           "elapsed_s": round(time.time() - t0, 2)}
    (OUT / ("04_f2random_%d.json" % seedbase)).write_text(json.dumps(res, indent=1))
    print("f2random evals", res["total_evals"], "best", res["best"], "below", res["below"],
          "ties", res["ties"], "sec", res["elapsed_s"], flush=True)


# ---------------- F2 natural-order direct samples ----------------
def _f2nat_worker(args):
    wid, seed, ncases = args
    rng = np.random.default_rng(seed)
    Mx = X.Mix94()
    D9 = Mx.D9
    t0 = time.time()
    recs = []
    best = BASE30_F; below = 0
    for it in range(ncases):
        mode = it % 4
        U = np.zeros((7, 9), dtype=np.int64)
        if mode == 0:
            U[rng.integers(7), rng.integers(9)] = int(rng.integers(1, 7))
        elif mode == 1:
            k = int(rng.integers(2, 6))
            for _ in range(k):
                U[rng.integers(7), rng.integers(9)] = int(rng.integers(1, 7))
        elif mode == 2:
            j = int(rng.integers(9)); U[:, j] = rng.integers(0, 7, size=7)
        else:
            U = rng.integers(0, 7, size=(7, 9))
        st = Mx.eval_F2_direct(U)
        rb, _ = Mx.eval_F2_Bfirst(U)
        r = st["R_phi"]
        tag = ("single", "sparse", "col", "dense")[mode]
        recs.append({"tag": tag, "R_natural": r, "R_Bfirst": rb,
                     "D_size": st["D_size"], "U": U.tolist()})
        if r < best - 1e-12:
            best = r
        if r < BASE30_F - 1e-9:
            below += 1
    recs_sorted = sorted(recs, key=lambda x: x["R_natural"])
    return {"wid": wid, "seed": seed, "ncases": ncases, "best_natural": best,
            "below": below, "lowest5": recs_sorted[:5],
            "min_R_Bfirst": float(min(x["R_Bfirst"] for x in recs)),
            "elapsed": round(time.time() - t0, 2)}


def run_f2natural(workers, ncases, seedbase):
    import multiprocessing as mp
    ctx = mp.get_context("spawn")
    t0 = time.time()
    with ctx.Pool(workers) as pool:
        outs = pool.map(_f2nat_worker,
                        [(w, seedbase + w, ncases) for w in range(workers)])
    res = {"seeds": [seedbase + w for w in range(workers)], "ncases_per_worker": ncases,
           "total_cases": int(sum(o["ncases"] for o in outs)),
           "best_natural": min(o["best_natural"] for o in outs),
           "below": int(sum(o["below"] for o in outs)),
           "min_R_Bfirst": min(o["min_R_Bfirst"] for o in outs),
           "baseline": BASE30_F, "results": outs,
           "elapsed_s": round(time.time() - t0, 2)}
    (OUT / ("04_f2natural_%d.json" % seedbase)).write_text(json.dumps(res, indent=1))
    print("f2natural cases", res["total_cases"], "best_natural", res["best_natural"],
          "below", res["below"], "min_Bfirst", res["min_R_Bfirst"],
          "sec", res["elapsed_s"], flush=True)


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "theorem"
    if mode == "theorem":
        run_theorem()
    elif mode == "cosets":
        workers = int(sys.argv[2]) if len(sys.argv) > 2 else 8
        nrand = int(sys.argv[3]) if len(sys.argv) > 3 else 400
        seedbase = int(sys.argv[4]) if len(sys.argv) > 4 else 940801
        run_cosets(workers, nrand, seedbase)
    elif mode == "f1wave":
        workers = int(sys.argv[2]) if len(sys.argv) > 2 else 8
        budget = float(sys.argv[3]) if len(sys.argv) > 3 else 20
        seedbase = int(sys.argv[4]) if len(sys.argv) > 4 else 940901
        run_f1wave(workers, budget, seedbase)
    elif mode == "f2exh":
        run_f2exh()
    elif mode == "f2random":
        workers = int(sys.argv[2]) if len(sys.argv) > 2 else 8
        budget = float(sys.argv[3]) if len(sys.argv) > 3 else 30
        seedbase = int(sys.argv[4]) if len(sys.argv) > 4 else 940921
        run_f2random(workers, budget, seedbase)
    elif mode == "f2natural":
        workers = int(sys.argv[2]) if len(sys.argv) > 2 else 8
        ncases = int(sys.argv[3]) if len(sys.argv) > 3 else 10
        seedbase = int(sys.argv[4]) if len(sys.argv) > 4 else 940941
        run_f2natural(workers, ncases, seedbase)
