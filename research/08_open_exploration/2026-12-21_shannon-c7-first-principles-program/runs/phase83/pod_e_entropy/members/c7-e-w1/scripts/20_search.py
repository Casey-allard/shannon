#!/usr/bin/env python3
"""20_search.py -- Phase83 c7-e-w1 fresh-seed structural SA on n27 K27 (D free).

Modes:
  colsa       : random-restart SA with batched feasible single-column
                replacements (exact feasibility structure per state).
  gauge_colsa : same, each chain starts from a fresh random column-permutation
                + sign gauge of the current best / baseline code.
  hybrid      : feasible-column batches + generic shear / single- & multi-entry
                edits / row replacements, each generic candidate accepted only
                if exact hitting bad=0 (C++ hit_bad) and rank9.
  shear_sa    : majority generic column shears and sparse edits; feasible
                column replacements as fallback.
  order_sa    : coordinate-order SA on fixed D (C++ order_eval) from baseline;
                accepted orders are rebuilt as permuted codes and re-evaluated.
All accepted states are rank9, hitting bad=0; exact Rphi/R2/RJ/Rfull/D saved.
"""
from __future__ import annotations
import argparse
import json
import math
import sys
import time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n27lib as L
import n27fast as F
import p83lib as P

OUT = HERE.parent / "outputs"
N = 27


def load_K_from_candidate(path):
    with open(path) as f:
        obj = json.load(f)
    for key in ("K_rows", "K", "rows", "best_K"):
        if isinstance(obj, dict) and key in obj:
            v = obj[key]
            if isinstance(v, dict):
                v = v.get("K_rows", v.get("K"))
            return np.array(v, dtype=np.int64) % 7
    if isinstance(obj, dict) and "best" in obj:
        return load_K_from_candidate_obj(obj["best"])
    if isinstance(obj, list):
        return np.array(obj, dtype=np.int64) % 7
    raise SystemExit("no K in " + path)


def load_K_from_candidate_obj(obj):
    if isinstance(obj, list):
        return np.array(obj, dtype=np.int64) % 7
    for key in ("K_rows", "K", "rows"):
        if key in obj:
            return np.array(obj[key], dtype=np.int64) % 7
    raise SystemExit("no K")


def compact_rec(rec, extra):
    d = {k: rec[k] for k in ("R_phi", "R2", "R_J", "R_full")}
    d["stats"] = rec["stats"]
    d.update(extra)
    return d


def propose_generic(cur, rng, kind):
    K = cur["K"]
    K2 = K.copy()
    if kind == "shear":
        if rng.random() < 0.08:
            # column sign flip (true symmetry, sanity gauge)
            j = int(rng.integers(N))
            K2[:, j] = (6 * K2[:, j]) % 7
            return K2, {"move": "signflip", "j": j}
        j, k = rng.choice(N, size=2, replace=False)
        a = int(rng.integers(1, 7))
        K2[:, j] = (K2[:, j] + a * K2[:, k]) % 7
        return K2, {"move": "shear", "j": int(j), "k": int(k), "a": a}
    if kind == "entry":
        i = int(rng.integers(9)); j = int(rng.integers(N)); d = int(rng.integers(1, 7))
        K2[i, j] = (K2[i, j] + d) % 7
        return K2, {"move": "entry", "i": i, "j": j, "d": d}
    if kind == "multi":
        kk = int(rng.integers(2, 6))
        edits = []
        for _ in range(kk):
            i = int(rng.integers(9)); j = int(rng.integers(N)); d = int(rng.integers(1, 7))
            K2[i, j] = (K2[i, j] + d) % 7
            edits.append([i, j, d])
        return K2, {"move": "multi", "edits": edits}
    if kind == "rowrepl":
        i = int(rng.integers(9))
        kk = int(rng.integers(1, 5))
        edits = []
        for _ in range(kk):
            j = int(rng.integers(N)); d = int(rng.integers(1, 7))
            K2[i, j] = (K2[i, j] + d) % 7
            edits.append([j, d])
        return K2, {"move": "rowrepl", "i": i, "edits": edits}
    if kind == "rank1":
        nr = int(rng.integers(1, 4)); nc = int(rng.integers(1, 5))
        rows = rng.choice(9, size=nr, replace=False)
        cols = rng.choice(N, size=nc, replace=False)
        u = rng.integers(1, 7, size=nr); w = rng.integers(1, 7, size=nc)
        K2[np.ix_(rows, cols)] = (K2[np.ix_(rows, cols)] + np.outer(u, w)) % 7
        return K2, {"move": "rank1", "rows": rows.tolist(), "cols": cols.tolist(),
                    "u": u.tolist(), "w": w.tolist()}
    if kind == "random_row":
        i = int(rng.integers(9))
        K2[i, :] = rng.integers(0, 7, size=N)
        return K2, {"move": "random_row", "i": i}
    raise ValueError(kind)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", default="colsa",
                    choices=["colsa", "gauge_colsa", "hybrid", "shear_sa", "order_sa"])
    ap.add_argument("--seed", type=int, required=True)
    ap.add_argument("--seconds", type=float, default=240.0)
    ap.add_argument("--tag", default=None)
    ap.add_argument("--batch", type=int, default=5)
    ap.add_argument("--temp", type=float, default=0.01)
    ap.add_argument("--tau", type=float, default=25.0)
    ap.add_argument("--max-steps", type=int, default=300)
    ap.add_argument("--start", default=None)
    ap.add_argument("--generic-prob", type=float, default=None)
    ap.add_argument("--gauge-prob", type=float, default=None)
    ap.add_argument("--order-prob", type=float, default=0.03)
    ap.add_argument("--outdir", default=str(OUT / "search"))
    args = ap.parse_args()
    tag = args.tag or f"{args.mode}_{args.seed}"
    outdir = Path(args.outdir); outdir.mkdir(parents=True, exist_ok=True)
    logdir = OUT / "logs"; logdir.mkdir(parents=True, exist_ok=True)

    def log(msg):
        print(f"[{tag}] {msg}", flush=True)

    t0 = time.time(); deadline = t0 + args.seconds
    rng = np.random.default_rng(args.seed)
    Kstart = load_K_from_candidate(args.start) if args.start else np.array(L.K27, dtype=np.int64)
    base_state, info = P.build_state(Kstart)
    if base_state is None:
        raise SystemExit("start state invalid: %r" % (info,))
    base_R = base_state["R"]
    Rphi_baseline = P.build_state(L.K27)[0]["R"] if args.start else base_R
    best_state = base_state
    best_R = base_R
    best_record = {"K_rows": base_state["K"].tolist(), "R_phi": base_R,
                   "stats": P.stats_compact(base_state["stats"]),
                   "pivots": base_state["piv"], "D": int(best_state["stats"]["D_size"]),
                   "src": "start", "seed": args.seed, "mode": args.mode,
                   "seconds": 0.0}
    top = [dict(best_record)]
    counts = {"proposals": 0, "evals": 0, "rank_fail": 0, "zero_v": 0,
              "generic_tried": 0, "generic_hit": 0, "generic_nonhit": 0,
              "generic_rankfail": 0, "accepts": 0, "accept_worse": 0,
              "improvements": 0, "chains": 0, "order_evals": 0,
              "order_accepts": 0, "rebuild_fail": 0, "improve_near": 0}
    qf = (outdir / f"queue_{tag}.jsonl").open("w")
    impf = (outdir / f"improvements_{tag}.jsonl").open("w")
    statef = outdir / f"state_{tag}.json"
    log(f"seed={args.seed} mode={args.mode} start_R={base_R!r} D={best_state['stats']['D_size']} secs={args.seconds}")

    def save_checkpoint(cur_R):
        top.sort(key=lambda z: z["R_phi"])
        L.save_json(statef, {"tag": tag, "seed": args.seed, "mode": args.mode,
                             "elapsed": round(time.time() - t0, 1), "counts": counts,
                             "base_R_phi": base_R, "best_R": best_R,
                             "cur_R": cur_R, "best": best_record,
                             "top10": top[:10]})

    def register(rec, src):
        nonlocal best_state, best_R, best_record
        rv = float(rec.get("R_phi", rec.get("R")))
        if rv < best_R - P.IMPROVE_EPS:
            best_R = rv
            best_state = None  # state object not needed separately; rebuild when used
            stc = P.stats_compact(rec["stats"]) if rec.get("stats") else None
            best_record = {"K_rows": rec["K"].tolist(), "R_phi": rv,
                           "stats": stc,
                           "pivots": rec.get("piv", []),
                           "D": int(stc["D_size"]) if False else (int(rec["stats"]["D_size"]) if rec.get("stats") else rec.get("D")),
                           "src": src, "seed": args.seed, "mode": args.mode,
                           "seconds": round(time.time() - t0, 2)}
            counts["improvements"] += 1
            impf.write(json.dumps(best_record) + "\n"); impf.flush()
            log(f"*** NEW BEST {rv!r} D={best_record['D']} src={src} t={time.time()-t0:.1f}s")
            top.insert(0, dict(best_record)); top[:] = top[:50]

    def order_move(cur, rng, T):
        nonlocal best_state, best_R
        D, wt = cur["D"], cur["wt"]
        perm = np.arange(N)
        m = rng.integers(0, 3)
        if m == 0:
            a, b = rng.choice(N, size=2, replace=False); perm[a], perm[b] = perm[b], perm[a]
        elif m == 1:
            a, b = sorted(rng.choice(N, size=2, replace=False))
            perm[a:b + 1] = perm[a:b + 1][::-1]
        else:
            a, b = sorted(rng.choice(N, size=2, replace=False))
            x = perm[a]
            perm = np.concatenate([perm[:a], perm[a + 1:b + 1], [x], perm[b + 1:]])
        r, r2, rj = P.order_stats(cur, perm)
        counts["order_evals"] += 1
        delta = r - cur["R"]
        qf.write(json.dumps({"src": "order", "perm": perm.tolist(), "R_phi": r,
                             "R2": r2, "R_J": rj}) + "\n")
        if delta <= 0 or rng.random() < math.exp(-delta / max(T, 1e-9)):
            Knew = cur["K"][:, perm]
            ns, info = P.build_state(Knew)
            if ns is not None and abs(ns["R"] - r) < 1e-9:
                counts["order_accepts"] += 1
                rec = {"K": ns["K"], "R": ns["R"], "stats": ns["stats"],
                       "piv": ns["piv"]}
                return ns, rec, perm
            counts["rebuild_fail"] += 1
        return cur, None, None

    def start_chain(chain):
        nonlocal cur, cur_R, step, T0, last_accept, chain_t0, best_state
        counts["chains"] += 1
        if best_state is None:
            bst, _ = P.build_state(np.array(best_record["K_rows"], dtype=np.int64))
            if bst is not None:
                best_state = bst
        use_gauge = args.mode in ("gauge_colsa",) or rng.random() < (args.gauge_prob or 0.0)
        if args.mode == "colsa" and args.gauge_prob is None:
            use_gauge = False
        if use_gauge:
            src = best_state["K"] if (best_state is not None and rng.random() < 0.65) else base_state["K"]
            perm = rng.permutation(N)
            signs = rng.choice(np.array([1, 6], dtype=np.int64), size=N) if rng.random() < 0.5 else np.ones(N, dtype=np.int64)
            K0 = (src[:, perm] * signs[None, :]) % 7
            ns, info = P.build_state(K0)
            if ns is None:
                log(f"gauge start failed {info}; using base")
                ns = base_state
            else:
                # verify gauge symmetry statistics vs order eval of src state if src is best_state
                pass
        else:
            if rng.random() < 0.55 and best_state is not None:
                ns, _ = P.build_state(best_state["K"])
                if ns is None:
                    ns = base_state
            else:
                ns = base_state
        cur = ns
        cur_R = cur["R"]
        step = 0
        T0 = args.temp
        last_accept = time.time()
        chain_t0 = time.time()
        log(f"chain {chain} start R={cur_R!r} D={cur['stats']['D_size']} gauge={use_gauge}")

    cur = base_state
    cur_R = cur["R"]
    step = 0
    T0 = args.temp
    last_accept = time.time(); chain_t0 = time.time()
    counts["chains"] = 1
    order_prob = args.order_prob if args.mode != "order_sa" else 0.97
    if args.mode in ("colsa", "gauge_colsa"):
        generic_prob = 0.0
    elif args.mode == "hybrid":
        generic_prob = args.generic_prob if args.generic_prob is not None else 0.25
    elif args.mode == "shear_sa":
        generic_prob = args.generic_prob if args.generic_prob is not None else 0.60
    else:
        generic_prob = 0.0
    generic_kinds = ["shear"] * 5 + ["entry"] * 2 + ["multi", "rowrepl", "rank1", "random_row"]
    tck = time.time(); tlast = time.time()

    while time.time() < deadline:
        T = T0 * math.exp(-step / max(args.tau, 1.0)) + 1e-7
        u = rng.random()
        if u < order_prob:
            cur, rec, perm = order_move(cur, rng, T)
            if rec is not None:
                counts["accepts"] += 1
                if rec["R"] < best_R - P.IMPROVE_EPS:
                    register(rec, f"order_accept perm={perm.tolist()}")
                step += 1
                if time.time() - tlast > 15:
                    tlast = time.time(); log(f"t={time.time()-t0:.0f}s step={step} cur={cur_R!r} counts={counts}")
            continue
        if rng.random() < generic_prob:
            kind = generic_kinds[int(rng.integers(len(generic_kinds)))]
            K2, desc = propose_generic(cur, rng, kind)
            counts["generic_tried"] += 1
            counts["proposals"] += 1
            rec, info2 = P.eval_K_checked(K2)
            if rec is None:
                if info2.get("reason") == "rank<9":
                    counts["generic_rankfail"] += 1
                else:
                    counts["generic_nonhit"] += 1
                step += 1
                if time.time() - tck > 8:
                    tck = time.time(); save_checkpoint(cur_R)
                    log(f"t={time.time()-t0:.0f}s step={step} cur={cur_R!r} counts={counts}")
                continue
            counts["generic_hit"] += 1
            counts["evals"] += 1
            rv = rec["R"]
            qrec = {"src": kind, "desc": desc, "R_phi": rv, "R2": rec["stats"]["R2"],
                    "R_J": rec["stats"]["R_J"], "R_full": rec["stats"]["R_full"],
                    "D": rec["stats"]["D_size"], "piv": rec["piv"],
                    "K_rows": rec["K"].tolist()}
            qf.write(json.dumps(qrec) + "\n")
            delta = rv - cur_R
            if delta <= 0 or rng.random() < math.exp(-delta / max(T, 1e-9)):
                ns, info3 = P.build_state(rec["K"])
                if ns is not None:
                    cur = ns; cur_R = cur["R"]; last_accept = time.time()
                    counts["accepts"] += 1
                    if delta > 0:
                        counts["accept_worse"] += 1
                    register({"K": ns["K"], "stats": ns["stats"], "R": ns["R"],
                              "piv": ns["piv"]}, f"{kind} {json.dumps(desc)}")
                else:
                    counts["rebuild_fail"] += 1
            step += 1
            if time.time() - tck > 8:
                tck = time.time(); save_checkpoint(cur_R)
                log(f"t={time.time()-t0:.0f}s step={step} cur={cur_R!r} counts={counts}")
            continue

        # feasible column-replacement batch
        bestcand = None
        for _ in range(args.batch):
            if time.time() >= deadline:
                break
            j, v = P.sample_feasible(cur, rng)
            counts["proposals"] += 1
            if v is None or not np.any(v):
                counts["zero_v"] += 1
                continue
            rec = P.eval_feasible_move(cur, j, v)
            if rec is None:
                counts["rank_fail"] += 1
                continue
            counts["evals"] += 1
            rv = rec["R"]
            qf.write(json.dumps({"src": "feasible", "j": int(j), "v": [int(x) for x in v],
                                 "R_phi": rv, "R2": rec["stats"]["R2"],
                                 "R_J": rec["stats"]["R_J"],
                                 "R_full": rec["stats"]["R_full"],
                                 "D": rec["stats"]["D_size"], "piv": rec["piv"],
                                 "K_rows": rec["K"].tolist()}) + "\n")
            if bestcand is None or rv < bestcand[0]["R"]:
                bestcand = (rec, int(j), v)
            if time.time() - tck > 8:
                tck = time.time(); save_checkpoint(cur_R)
                log(f"t={time.time()-t0:.0f}s step={step} cur={cur_R!r} counts={counts}")
        if bestcand is not None:
            rec, j, v = bestcand
            delta = rec["R"] - cur_R
            if delta <= 0 or rng.random() < math.exp(-delta / max(T, 1e-9)):
                ns, info3 = P.build_state(rec["K"])
                if ns is None:
                    counts["rebuild_fail"] += 1
                    log(f"feasible accept rebuild failed: {info3}")
                else:
                    cur = ns; cur_R = cur["R"]; last_accept = time.time()
                    counts["accepts"] += 1
                    if delta > 0:
                        counts["accept_worse"] += 1
                    register({"K": ns["K"], "stats": ns["stats"], "R": ns["R"],
                              "piv": ns["piv"]}, f"feasible j={j} v={[int(x) for x in v]}")
            step += 1
        if step >= args.max_steps or (time.time() - last_accept > args.stag_sec if hasattr(args, "stag_sec") else False):
            start_chain(counts["chains"] + 1)
        if time.time() - tck > 8:
            tck = time.time(); save_checkpoint(cur_R)
            log(f"t={time.time()-t0:.0f}s step={step} cur={cur_R!r} counts={counts}")
        if time.time() - tlast > 20:
            tlast = time.time()
            save_checkpoint(cur_R)
            log(f"t={time.time()-t0:.0f}s step={step} cur={cur_R!r} best={best_R!r} counts={counts}")

    qf.close(); impf.close()
    save_checkpoint(cur_R)
    top.sort(key=lambda z: z["R_phi"])
    out = {"tag": tag, "seed": args.seed, "mode": args.mode,
           "seconds": round(time.time() - t0, 2), "counts": counts,
           "base_R_phi": base_R, "best_R": best_R, "best": best_record,
           "top10": top[:10]}
    L.save_json(outdir / f"summary_{tag}.json", out)
    log(f"DONE counts={counts} best={best_R!r} elapsed={out['seconds']}s")


if __name__ == "__main__":
    main()
