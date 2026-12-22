#!/usr/bin/env python3
"""Phase82 c7-e-w1 fresh-seed structural search on n24 D23163.

Modes:
  colsa       : SA/ILS chains of feasible single-column replacements
                (exact hitting-preserving moves; sparse+dense v; occasional
                coordinate-order transposition moves; hot/cold restarts).
  gauge_sa    : same, but each chain starts from a fresh random gauge
                (GL(8,7) row mix x random column permutation x random signs).
  sample_cols : random feasible single-column replacements from base K across
                selected columns (including huge feasible sets).
  order_polish: permutation local search on a fixed D set.
  random_sa   : column-SA plus small-probability unconstrained row-replacement
                / multi-entry edits that are accepted only if exact hitting
                re-check gives bad=0.
All accepted states verified rank8 and exact hitting bad=0.
"""
from __future__ import annotations
import argparse, json, math, sys, time
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n24lib as L


def load_K(path):
    if not path:
        return L.K24.copy()
    with open(path) as f:
        obj = json.load(f)
    for key in ("K", "K_rows", "best_K", "rows"):
        if isinstance(obj, dict) and key in obj:
            v = obj[key]
            if isinstance(v, dict):
                v = v.get("K", v.get("K_rows"))
            return np.array(v, dtype=np.int64) % 7
    if isinstance(obj, dict) and "best" in obj:
        return load_K_obj(obj["best"])
    if isinstance(obj, list):
        return np.array(obj, dtype=np.int64) % 7
    raise SystemExit("no K in %s" % path)


def load_K_obj(obj):
    if isinstance(obj, list):
        return np.array(obj, dtype=np.int64) % 7
    for key in ("K", "K_rows", "rows"):
        if key in obj:
            return np.array(obj[key], dtype=np.int64) % 7
    raise SystemExit("no K")


def random_gauge(K, rng):
    """Fresh gauge: invertible GL(r,7) row mix + column permutation + signs."""
    K = np.asarray(K, dtype=np.int64) % 7
    r, n = K.shape
    while True:
        G = rng.integers(0, 7, size=(r, r))
        if L._rank_mod(G) == r:
            break
    perm = rng.permutation(n)
    signs = rng.choice(np.array([1, 6], dtype=np.int64), size=n)  # 1 or -1 mod7
    Kp = (G @ K[:, perm]) % 7
    Kp = (Kp * signs[None, :]) % 7
    rr = L.rref_mod7(Kp)
    assert rr is not None
    return rr[0], rr[1], perm, signs, G


def build_state(K):
    rr = L.rref_mod7(K)
    assert rr is not None
    R, piv = rr
    bad, E = L.hit_tables(R)
    if bad != 0:
        return None
    D, wt = L.buildD(R)
    s = L.stats_fast(D, wt, 24)
    stl = [L.feasible_column_structure(E[j], 8) for j in range(R.shape[1])]
    return {"K": R, "piv": piv, "D": D, "wt": wt, "st": s, "E": E, "stl": stl, "R": s["R_phi"]}


def make_v(st, rng, sparse=True):
    Y = st["Y"]
    y = Y[int(rng.integers(len(Y)))]
    free = st["free"]
    pb = st["pb"]
    R = st["R"]
    inv = st["inv"]
    nfree = len(free)
    v = np.zeros(8, dtype=np.int64)
    if nfree > 0:
        if sparse and rng.random() < 0.82:
            u = rng.random()
            if u < 0.16:
                k = 0
            elif u < 0.56:
                k = 1
            elif u < 0.82:
                k = 2
            elif u < 0.94:
                k = 3
            else:
                k = min(4, nfree)
            k = min(k, nfree)
            if k > 0:
                pos = rng.choice(nfree, size=k, replace=False)
                for p in pos:
                    c = free[int(p)]
                    if rng.random() < 0.65:
                        v[c] = int(rng.choice([1, 6]))
                    else:
                        v[c] = int(rng.integers(1, 7))
        else:
            for c in free:
                v[c] = int(rng.integers(0, 7))
    yv = (inv @ y) % 7
    if free:
        v[list(pb)] = (yv - (R[:, free] @ v[free])) % 7
    else:
        v[list(pb)] = yv % 7
    return v


def compact(rec):
    return {k: rec[k] for k in rec if k not in ("K", "Dmat")}


def run_sa(args):
    t0 = time.time(); deadline = t0 + args.seconds
    rng = np.random.default_rng(args.seed)
    outdir = Path(args.outdir); outdir.mkdir(parents=True, exist_ok=True)
    tag = args.tag
    Kbase = load_K(args.candidate)
    base = build_state(Kbase)
    assert base is not None
    base_R = base["R"]
    print(f"[sa:{tag}] seed={args.seed} mode={args.mode} base_R={base_R!r} D={len(base['D'])} secs={args.seconds}", flush=True)
    qf = (outdir / f"queue_{tag}.jsonl").open("w")
    impf = outdir / f"improvements_{tag}.jsonl"
    statef = outdir / f"state_{tag}.json"
    # global best state starts at baseline
    best = base
    global_best = base_R
    best_record = {"K_rows": base["K"].tolist(), "R_phi": base_R, "D": int(len(base["D"])),
                   "pivots": list(base["piv"]), "R2": base["st"]["R2"], "R_J": base["st"]["R_J"],
                   "R_full": base["st"]["R_full"], "src": "baseline"}
    top = [{"R_phi": base_R, "D": int(len(base["D"])), "R2": base["st"]["R2"],
            "R_J": base["st"]["R_J"], "R_full": base["st"]["R_full"],
            "pivots": list(base["piv"]), "K_rows": base["K"].tolist(), "src": "baseline"}]
    counts = {"proposals": 0, "rank_fail": 0, "zero_v": 0, "equiv": 0, "evals": 0,
              "order_evals": 0, "accepts": 0, "accept_worse": 0, "improvements": 0,
              "gauge_starts": 0, "chains": 0, "row_trials": 0, "row_hit_pass": 0}
    cur = base
    cur_R = base_R
    T0 = args.temp
    tau = args.tau
    step = 0
    chain_evals = 0
    tlast = time.time(); tck = time.time()
    last_improve = t0

    def reset_chain(force_gauge=False):
        nonlocal cur, cur_R, step, chain_evals, T0, best, global_best, best_record, top, last_improve
        counts["chains"] += 1
        if args.mode in ("gauge_sa", "random_sa") or force_gauge:
            K0, piv0, perm, signs, G = random_gauge(Kbase, rng)
            # Evaluate gauge state (same D permuted by perm up to signs)
            D0 = base["D"][:, perm].copy()
            # sign flips map symbol 1<->6 on flipped coordinates
            flip = signs == 6
            if flip.any():
                D0[:, flip] = np.where(D0[:, flip] == 1, 6, np.where(D0[:, flip] == 6, 1, 0))
            wt0 = base["wt"]
            s0 = L.stats_fast(D0, wt0, 24)
            # rebuild full state (hit_tables etc.) for the gauge K
            st0 = build_state(K0)
            assert st0 is not None
            # D from MITM should equal D0 as a set; use st0's D for consistency
            cur = st0
            cur_R = st0["R"]
            counts["gauge_starts"] += 1
            if cur_R < global_best - 1e-11:
                counts["improvements"] += 1
                global_best = cur_R
                best = cur
                best_record = {"K_rows": cur["K"].tolist(), "R_phi": cur_R,
                               "D": int(len(cur["D"])), "pivots": list(cur["piv"]),
                               "R2": cur["st"]["R2"], "R_J": cur["st"]["R_J"],
                               "R_full": cur["st"]["R_full"],
                               "src": f"gauge_start seed={args.seed}",
                               "seconds": round(time.time()-t0, 2)}
                with open(impf, "a") as f:
                    f.write(json.dumps(best_record) + "\n")
                print(f"*** NEW BEST {cur_R!r} D={len(cur['D'])} gauge_start seed={args.seed}", flush=True)
                top.insert(0, best_record); top = top[:60]
            print(f"[sa:{tag}] gauge start R={cur_R!r} D={len(cur['D'])}", flush=True)
        else:
            cur = best
            cur_R = best["R"]
        step = 0; chain_evals = 0
        T0 = args.temp

    reset_chain()
    # Note: for gauge start, cur_R may be > best; SA tracked relative to cur_R.
    while time.time() < deadline:
        T = T0 * math.exp(-step / max(tau, 1.0)) + 1e-6
        # ---- occasionally propose unconstrained edit in random_sa ----
        if args.mode == "random_sa" and rng.random() < 0.03:
            counts["row_trials"] += 1
            K2 = cur["K"].copy()
            kind = rng.random()
            if kind < 0.5:
                i = int(rng.integers(8)); K2[i] = rng.integers(0, 7, size=24)
            else:
                k = int(rng.integers(1, 4))
                for _ in range(k):
                    i = int(rng.integers(8)); j = int(rng.integers(24))
                    K2[i, j] = (K2[i, j] + int(rng.integers(1, 7))) % 7
            rr2 = L.rref_mod7(K2)
            if rr2 is None:
                counts["rank_fail"] += 1
                step += 1
                continue
            R2, piv2 = rr2
            hb = L.hit_bad_pivots(R2, piv2)
            if hb != 0:
                step += 1
                continue
            counts["row_hit_pass"] += 1
            D2, wt2 = L.buildD(R2)
            s2 = L.stats_fast(D2, wt2, 24)
            counts["evals"] += 1; chain_evals += 1
            rec = {"mode": "random_edit", "R_phi": s2["R_phi"], "R2": s2["R2"], "R_J": s2["R_J"],
                   "R_full": s2["R_full"], "D": int(len(D2)), "pivots": [int(x) for x in piv2]}
            qf.write(json.dumps(rec) + "\n")
            delta = s2["R_phi"] - cur_R
            if delta <= 0 or rng.random() < math.exp(-delta / T):
                nst = build_state(R2)
                if nst is not None:
                    cur = nst; cur_R = nst["R"]; counts["accepts"] += 1
                    if delta > 0:
                        counts["accept_worse"] += 1
                    if cur_R < global_best - 1e-11:
                        counts["improvements"] += 1
                        global_best = cur_R; last_improve = time.time()
                        best = cur
                        best_record = {"K_rows": cur["K"].tolist(), "R_phi": cur_R,
                                       "D": int(len(cur["D"])), "pivots": list(cur["piv"]),
                                       "R2": cur["st"]["R2"], "R_J": cur["st"]["R_J"],
                                       "R_full": cur["st"]["R_full"], "src": f"random_edit seed={args.seed}",
                                       "seconds": round(time.time()-t0, 2)}
                        with open(impf, "a") as f:
                            f.write(json.dumps(best_record) + "\n")
                        print(f"*** NEW BEST {cur_R!r} D={len(cur['D'])} seed={args.seed}", flush=True)
                        top.insert(0, best_record); top = top[:60]
            step += 1
            continue

        # ---- choose move type: mostly feasible column replacement, some order swaps ----
        if rng.random() < args.order_prob:
            a, b = rng.choice(24, size=2, replace=False)
            perm = np.arange(24); perm[a], perm[b] = perm[b], perm[a]
            Dp = cur["D"][:, perm]
            sp = L.stats_fast(Dp, cur["wt"], 24)
            counts["order_evals"] += 1
            counts["evals"] += 1; chain_evals += 1
            delta = sp["R_phi"] - cur_R
            qf.write(json.dumps({"mode": "order_swap", "a": int(a), "b": int(b),
                                 "R_phi": sp["R_phi"], "D": int(len(Dp)),
                                 "R2": sp["R2"], "R_J": sp["R_J"], "R_full": sp["R_full"]}) + "\n")
            if delta <= 0 or rng.random() < math.exp(-delta / T):
                Kp = cur["K"][:, perm]
                rr2 = L.rref_mod7(Kp)
                if rr2 is not None:
                    nst = build_state(rr2[0])
                    if nst is not None and not np.array_equal(nst["D"], Dp):
                        # should be equal as multiset/order; trust nst
                        pass
                    if nst is not None:
                        cur = nst; cur_R = nst["R"]; counts["accepts"] += 1
                        if delta > 0:
                            counts["accept_worse"] += 1
                        if cur_R < global_best - 1e-11:
                            counts["improvements"] += 1
                            global_best = cur_R; last_improve = time.time()
                            best = cur
                            best_record = {"K_rows": cur["K"].tolist(), "R_phi": cur_R,
                                           "D": int(len(cur["D"])), "pivots": list(cur["piv"]),
                                           "R2": cur["st"]["R2"], "R_J": cur["st"]["R_J"],
                                           "R_full": cur["st"]["R_full"],
                                           "src": f"order_swap seed={args.seed}",
                                           "seconds": round(time.time()-t0, 2)}
                            with open(impf, "a") as f:
                                f.write(json.dumps(best_record) + "\n")
                            print(f"*** NEW BEST {cur_R!r} D={len(cur['D'])} seed={args.seed}", flush=True)
                            top.insert(0, best_record); top = top[:60]
            step += 1
            continue

        # ---- feasible single-column replacement proposal ----
        if rng.random() < 0.7:
            j = int(rng.integers(24))
        else:
            # bias to columns with small feasible set
            weights = np.array([1.0 / max(1, min(cur["stl"][j]["total"], 100000)) for j in range(24)])
            weights = weights / weights.sum()
            j = int(rng.choice(24, p=weights))
        stj = cur["stl"][j]
        v = make_v(stj, rng)
        counts["proposals"] += 1
        if not np.any(v):
            counts["zero_v"] += 1
            step += 1
            continue
        K2 = cur["K"].copy()
        K2[:, j] = (K2[:, j] + v) % 7
        rr2 = L.rref_mod7(K2)
        if rr2 is None:
            counts["rank_fail"] += 1
            step += 1
            continue
        R2, piv2 = rr2
        if np.array_equal(R2, cur["K"]):
            counts["equiv"] += 1
            step += 1
            continue
        D2, wt2 = L.buildD(R2)
        s2 = L.stats_fast(D2, wt2, 24)
        counts["evals"] += 1; chain_evals += 1
        rv = s2["R_phi"]
        qf.write(json.dumps({"mode": "col", "j": j, "v": [int(x) for x in v],
                             "R_phi": rv, "R2": s2["R2"], "R_J": s2["R_J"],
                             "R_full": s2["R_full"], "D": int(len(D2)),
                             "pivots": [int(x) for x in piv2]}) + "\n")
        delta = rv - cur_R
        if delta <= 0 or rng.random() < math.exp(-delta / T):
            nst = build_state(R2)
            if nst is not None:
                cur = nst; cur_R = nst["R"]; counts["accepts"] += 1
                if delta > 0:
                    counts["accept_worse"] += 1
                if cur_R < global_best - 1e-11:
                    counts["improvements"] += 1
                    global_best = cur_R; last_improve = time.time()
                    best = cur
                    best_record = {"K_rows": cur["K"].tolist(), "R_phi": cur_R,
                                   "D": int(len(cur["D"])), "pivots": list(cur["piv"]),
                                   "R2": cur["st"]["R2"], "R_J": cur["st"]["R_J"],
                                   "R_full": cur["st"]["R_full"],
                                   "src": f"col_sa j={j} v={[int(x) for x in v]} seed={args.seed}",
                                   "seconds": round(time.time()-t0, 2)}
                    with open(impf, "a") as f:
                        f.write(json.dumps(best_record) + "\n")
                    print(f"*** NEW BEST {cur_R!r} D={len(cur['D'])} seed={args.seed}", flush=True)
                    top.insert(0, best_record); top = top[:60]
        step += 1
        # chain restart / reheat criteria
        if step >= args.max_steps or (time.time() - last_improve > args.stag_sec and step > 30):
            print(f"[sa:{tag}] chain restart step={step} cur={cur_R!r} best={global_best!r}", flush=True)
            last_improve = time.time()
            reset_chain(force_gauge=(args.mode == "gauge_sa"))
        if time.time() - tlast > args.log_every:
            tlast = time.time()
            print(f"[sa:{tag}] t={time.time()-t0:.0f}s step={step} counts={counts} cur={cur_R!r} best={global_best!r}", flush=True)
        if time.time() - tck > 8:
            tck = time.time()
            top.sort(key=lambda z: z["R_phi"])
            L.save_json(statef, {"tag": tag, "seed": args.seed, "mode": args.mode,
                                 "elapsed": round(time.time()-t0, 1), "counts": counts,
                                 "base_R_phi": base_R, "best_R": global_best,
                                 "best": compact(best_record) if "K_rows" in best_record else best_record,
                                 "cur_R": cur_R, "top10": [compact(x) for x in top[:10]]})

    qf.close()
    top.sort(key=lambda z: z["R_phi"])
    out = {"tag": tag, "seed": args.seed, "mode": args.mode, "seconds": round(time.time()-t0, 2),
           "counts": counts, "base_R_phi": base_R, "best_R": global_best,
           "best": best_record, "top10": [compact(x) for x in top[:10]],
           "gauge": {"row_mixing_GL": "invertible random GL(8,7)", "column_permutation": "uniform random S24",
                     "signs": "uniform +/-1 per column"}}
    L.save_json(outdir / f"summary_{tag}.json", out)
    print(f"[sa:{tag}] DONE counts={counts} best={global_best!r} elapsed={out['seconds']}s", flush=True)


def run_order_polish(args):
    t0 = time.time(); deadline = t0 + args.seconds
    rng = np.random.default_rng(args.seed)
    outdir = Path(args.outdir); outdir.mkdir(parents=True, exist_ok=True)
    with open(args.candidate) as f:
        obj = json.load(f)
    K = load_K(args.candidate)
    rr = L.rref_mod7(K)
    assert rr is not None
    R, piv = rr
    bad, E = L.hit_tables(R)
    assert bad == 0
    D, wt = L.buildD(R)
    s = L.stats_fast(D, wt, 24)
    base_R = s["R_phi"]
    print(f"[op:{args.tag}] seed={args.seed} base_R={base_R!r} D={len(D)}", flush=True)
    # local search on permutations using stats on D permuted
    best_perm = np.arange(24)
    best_R = base_R
    counts = {"evals": 0, "improvements": 0}
    # adjacent swap descent sweeps
    cur_perm = best_perm.copy(); cur_R = base_R
    for sweep in range(6):
        improved = False
        for a in range(23):
            p = cur_perm.copy(); p[a], p[a+1] = p[a+1], p[a]
            r = L.stats_fast(D[:, p], wt, 24)["R_phi"]; counts["evals"] += 1
            if r < cur_R - 1e-14:
                cur_R = r; cur_perm = p; improved = True
                print(f"[op:{args.tag}] adj improve {cur_R!r} perm={p.tolist()}", flush=True)
                if r < best_R - 1e-14:
                    best_R = r; best_perm = p.copy(); counts["improvements"] += 1
        if not improved:
            break
    # randomized swaps / insertions / reversals with restarts from best
    top = [{"R_phi": best_R, "perm": best_perm.tolist()}]
    while time.time() < deadline:
        p = best_perm.copy()
        # random perturbation / SA hillclimb
        for _ in range(200):
            if time.time() >= deadline:
                break
            mode = rng.integers(0, 3)
            q = p.copy()
            if mode == 0:
                a, b = rng.choice(24, size=2, replace=False); q[a], q[b] = q[b], q[a]
            elif mode == 1:
                a, b = rng.choice(24, size=2, replace=False)
                x = q[a]
                if a < b:
                    q = np.concatenate([q[:a], q[a+1:b+1], [x], q[b+1:]])
                else:
                    q = np.concatenate([q[:b], [x], q[b:a], q[a+1:]])
            else:
                a, b = sorted(rng.choice(24, size=2, replace=False))
                q[a:b+1] = q[a:b+1][::-1]
            r = L.stats_fast(D[:, q], wt, 24)["R_phi"]; counts["evals"] += 1
            delta = r - cur_R
            if delta <= 0 or rng.random() < math.exp(-delta / max(1e-4, 0.002 * (1 - (time.time()-t0) / max(args.seconds, 1)))):
                p = q; cur_R = r
            if r < best_R - 1e-12:
                best_R = r; best_perm = q.copy(); counts["improvements"] += 1
                top.insert(0, {"R_phi": best_R, "perm": best_perm.tolist()}); top = top[:20]
                print(f"[op:{args.tag}] improve {best_R!r} perm={best_perm.tolist()}", flush=True)
        cur_R = best_R; p = best_perm.copy()
    # validate best permuted K
    Kb = R[:, best_perm]
    Db, wtb = L.buildD(Kb)
    sb = L.stats_fast(Db, wtb, 24)
    out = {"tag": args.tag, "seed": args.seed, "base_R_phi": base_R,
           "counts": counts, "seconds": round(time.time()-t0, 2),
           "best": {"R_phi": best_R, "perm": best_perm.tolist(),
                    "validated": {"R_phi": sb["R_phi"], "R2": sb["R2"], "R_J": sb["R_J"],
                                  "R_full": sb["R_full"], "D": int(len(Db)),
                                  "K_rows": Kb.tolist()},
                    "pivots": list(L.rref_mod7(Kb)[1])}}
    L.save_json(outdir / f"summary_{args.tag}.json", out)
    print(f"[op:{args.tag}] DONE best={best_R!r} evals={counts['evals']}", flush=True)


def run_sample_cols(args):
    t0 = time.time(); deadline = t0 + args.seconds
    rng = np.random.default_rng(args.seed)
    outdir = Path(args.outdir); outdir.mkdir(parents=True, exist_ok=True)
    tag = args.tag
    K = load_K(args.candidate)
    st0 = build_state(K)
    assert st0 is not None
    base_R = st0["R"]
    cols = [int(x) for x in args.cols.split(",")] if args.cols else list(range(24))
    print(f"[sc:{tag}] seed={args.seed} base_R={base_R!r} cols={cols} secs={args.seconds}", flush=True)
    qf = (outdir / f"queue_{tag}.jsonl").open("w")
    counts = {"evals": 0, "zero": 0, "equiv": 0, "rank_fail": 0, "improvements": 0}
    seen = set()
    top = []; impf = outdir / f"improvements_{tag}.jsonl"
    statef = outdir / f"state_{tag}.json"
    best_R = base_R; best_rec = None
    tlast = time.time(); tck = time.time(); n = 0
    while time.time() < deadline:
        j = cols[int(rng.integers(len(cols)))]
        stj = st0["stl"][j]
        if rng.random() < 0.55:
            v = make_v(stj, rng, sparse=True)
        else:
            # uniform random from feasible set (Y + random free)
            v = make_v(stj, rng, sparse=False)
        if not np.any(v):
            counts["zero"] += 1
            continue
        K2 = st0["K"].copy()
        K2[:, j] = (K2[:, j] + v) % 7
        rr2 = L.rref_mod7(K2)
        if rr2 is None:
            counts["rank_fail"] += 1
            continue
        R2, piv2 = rr2
        if np.array_equal(R2, st0["K"]):
            counts["equiv"] += 1
            continue
        key = R2.astype(np.int64).tobytes()
        if key in seen:
            counts["equiv"] += 1
            continue
        seen.add(key)
        D2, wt2 = L.buildD(R2)
        s2 = L.stats_fast(D2, wt2, 24)
        counts["evals"] += 1; n += 1
        rec = {"j": j, "v": [int(x) for x in v], "R_phi": s2["R_phi"], "R2": s2["R2"],
               "R_J": s2["R_J"], "R_full": s2["R_full"], "D": int(len(D2)),
               "pivots": [int(x) for x in piv2]}
        qf.write(json.dumps(rec) + "\n")
        top.append((s2["R_phi"], j, rec))
        if len(top) > 200:
            top.sort(key=lambda z: z[0]); top = top[:200]
        if s2["R_phi"] < best_R - 1e-11:
            hb = L.hit_bad_pivots(R2, piv2)
            if hb == 0:
                best_R = s2["R_phi"]; best_rec = dict(rec); best_rec["K_rows"] = R2.tolist()
                counts["improvements"] += 1
                with open(impf, "a") as f:
                    f.write(json.dumps(best_rec) + "\n")
                print(f"*** NEW BEST {best_R!r} D={len(D2)} j={j} seed={args.seed}", flush=True)
        if time.time() - tlast > args.log_every:
            tlast = time.time()
            print(f"[sc:{tag}] t={time.time()-t0:.0f}s evals={counts['evals']} best_seen={best_R!r}", flush=True)
        if time.time() - tck > 8:
            tck = time.time()
            top.sort(key=lambda z: z[0])
            L.save_json(statef, {"tag": tag, "seed": args.seed, "elapsed": round(time.time()-t0, 1),
                                 "counts": counts, "base_R_phi": base_R, "best_R": best_R,
                                 "top10": [{"R_phi": z[0], "j": z[1], **compact(z[2])} for z in top[:10]]})
    qf.close(); top.sort(key=lambda z: z[0])
    out = {"tag": tag, "seed": args.seed, "mode": "sample_cols", "cols": cols,
           "seconds": round(time.time()-t0, 2), "counts": counts, "base_R_phi": base_R,
           "best_R": best_R, "best": best_rec,
           "top20": [{"R_phi": z[0], "j": z[1], **compact(z[2])} for z in top[:20]]}
    L.save_json(outdir / f"summary_{tag}.json", out)
    print(f"[sc:{tag}] DONE counts={counts} best={best_R!r} elapsed={out['seconds']}s", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", default="colsa", choices=["colsa", "gauge_sa", "sample_cols", "order_polish", "random_sa"])
    ap.add_argument("--seed", type=int, default=821001)
    ap.add_argument("--seconds", type=float, default=300.0)
    ap.add_argument("--tag", default="sa")
    ap.add_argument("--candidate", default="")
    ap.add_argument("--cols", default="")
    ap.add_argument("--outdir", default="")
    ap.add_argument("--temp", type=float, default=0.01)
    ap.add_argument("--tau", type=float, default=80.0)
    ap.add_argument("--max-steps", type=int, default=260)
    ap.add_argument("--stag-sec", type=float, default=90.0)
    ap.add_argument("--order-prob", type=float, default=0.12)
    ap.add_argument("--log-every", type=float, default=20.0)
    args = ap.parse_args()
    if not args.outdir:
        args.outdir = str(HERE.parent / "outputs" / "search")
    if args.mode == "order_polish":
        run_order_polish(args)
    elif args.mode == "sample_cols":
        run_sample_cols(args)
    else:
        run_sa(args)


if __name__ == "__main__":
    main()
