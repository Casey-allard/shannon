#!/usr/bin/env python3
"""Phase 86 w1: two-column replacement search on n12 D153 baseline.

(A) exhaustive mode: for every feasible (j,k) column pair with total number of
    feasible replacement vector pairs <= --limit, evaluate ALL feasible pairs
    (v,w) in F7^4 x F7^4 that keep the matrix hitting.  Pairs are partitioned
    greedily across --workers by deterministic count balancing; worker takes
    bucket --worker-id.
(B) sample mode: draw --samples uniformly random feasible pairs across all 66
    column pairs (weighted by exact per-pair feasible counts) and evaluate.
All candidates are rank-4 (rejected otherwise) and hitting by construction
(2400-bit masks); exact evaluation by fast12.  Top candidates are
Decimal130-audited against the converged baseline .55908828028961520566...
"""
from __future__ import annotations
import argparse
import heapq
import json
import random
import sys
import time
from decimal import Decimal
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n12_lib86 as L

OUT = HERE.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
VDIG = [((v % 7), ((v // 7) % 7), ((v // 49) % 7), (v // 343)) for v in range(2401)]
ALLV = (1 << 2401) - 1


def pair_counts(hm, trans, cm):
    per = []
    for j in range(12):
        for k in range(j + 1, 12):
            U0 = 0
            for m in range(12):
                if m != j and m != k:
                    U0 |= cm[m]
            cnt = 0
            for v in range(2401):
                Uv = hm.ALL ^ (U0 | hm.masks[v])
                if Uv == 0:
                    cnt += 2401
                else:
                    cnt += L.allowed_bits(trans, Uv).bit_count()
            per.append((cnt, j, k, U0))
    per.sort(reverse=True, key=lambda x: x[0])
    return per


def set_cols(K, j, v, k, w):
    Rm = [list(row) for row in K]
    d0, d1, d2, d3 = VDIG[v]
    Rm[0][j] = d0; Rm[1][j] = d1; Rm[2][j] = d2; Rm[3][j] = d3
    e0, e1, e2, e3 = VDIG[w]
    Rm[0][k] = e0; Rm[1][k] = e1; Rm[2][k] = e2; Rm[3][k] = e3
    return Rm


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", required=True)
    ap.add_argument("--mode", default="exhaust", choices=["exhaust", "sample"])
    ap.add_argument("--limit", type=int, default=10000)
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--worker-id", type=int, default=0)
    ap.add_argument("--samples", type=int, default=20000)
    ap.add_argument("--seed", type=int, default=860101)
    ap.add_argument("--seconds", type=float, default=900.0)
    ap.add_argument("--audit", type=int, default=30)
    args = ap.parse_args()
    t0 = time.time()
    ev = L.Eval86()
    hm = ev.hm
    trans = L.transpose_masks(hm)
    K = L.K12
    base = ev.eval_K(K)[0]
    base_dec = Decimal(L.BASELINE_RPHI_DECIMAL130)
    cm = L.col_masks(hm, K)
    per = pair_counts(hm, trans, cm)
    evals0 = ev.counts["evals"]
    complete = False
    scanned = 0
    feasible = 0
    best = dict(base)
    best_dec = base_dec
    history = []
    # top candidates: keep min-heap of (-? use max-heap keyed negative) simplest: list prune
    top = []
    lower_float = []
    if args.mode == "exhaust":
        sel = [p for p in per if p[0] <= args.limit]
        # greedy balancing: sorted descending counts -> assign to least-loaded bucket
        buckets = [[] for _ in range(args.workers)]
        loads = [0] * args.workers
        for p in sel:
            b = min(range(args.workers), key=lambda i: loads[i])
            buckets[b].append(p)
            loads[b] += p[0]
        mine = buckets[args.worker_id]
        print("pairrepl worker", args.worker_id, "pairs", len(mine),
              "expected pairs", loads[args.worker_id], "total_selected", sum(p[0] for p in sel),
              flush=True)
        for cnt, j, k, U0 in mine:
            for v in range(2401):
                U1 = hm.ALL ^ (U0 | hm.masks[v])
                if U1 == 0:
                    al = ALLV
                else:
                    al = L.allowed_bits(trans, U1)
                x = al
                while x:
                    lsb = x & -x
                    w = lsb.bit_length() - 1
                    x ^= lsb
                    scanned += 1
                    K2 = set_cols(K, j, v, k, w)
                    rec, info = ev.eval_K(K2)
                    if rec is None:
                        continue
                    feasible += 1
                    rf = rec["R_phi"]
                    if len(top) < 400:
                        heapq.heappush(top, (-rf, rec["K"], rec))
                    elif rf < -top[0][0]:
                        heapq.heapreplace(top, (-rf, rec["K"], rec))
                    if rf < base["R_phi"] - 2e-14:
                        ds = L.decimal_stats(rec["K"], prec=80)
                        if ds["R_phi"] < best_dec:
                            best_dec = ds["R_phi"]
                            best = dict(rec)
                            best["decimal_R_phi"] = L.dec_to_str(ds["R_phi"])
                            lower_float.append({
                                "col_pair": [j, k], "v": v, "w": w,
                                "R_phi": rf, "D": rec["D"],
                                "R_phi_decimal80": L.dec_to_str(ds["R_phi"]),
                                "K": [[int(x) for x in row] for row in rec["K"]],
                            })
                            print("*** NEW BEST", args.tag, j, k, v, w, rf, rec["D"],
                                  L.dec_to_str(ds["R_phi"])[:60], flush=True)
            if time.time() - t0 > args.seconds:
                print("TIME", args.tag, flush=True)
                break
        complete = True
    else:
        rng = random.Random(args.seed)
        total = sum(p[0] for p in per)
        # per-pair counts for uniform sampling
        counts = [p[0] for p in per]
        cum = []
        acc = 0
        for c in counts:
            acc += c
            cum.append(acc)
        # cache allowed-per-v for chosen pair
        pcache = {}
        for it in range(args.samples):
            if time.time() - t0 > args.seconds:
                break
            # choose pair proportional to count
            r = rng.randrange(total)
            lo, hi = 0, len(cum) - 1
            while lo < hi:
                mid = (lo + hi) // 2
                if cum[mid] <= r:
                    lo = mid + 1
                else:
                    hi = mid
            cnt, j, k, U0 = per[lo]
            # build/cached per-pair vector counts
            if (j, k) not in pcache:
                al_list = []
                ac = []
                a = 0
                for v in range(2401):
                    U1 = hm.ALL ^ (U0 | hm.masks[v])
                    al = ALLV if U1 == 0 else L.allowed_bits(trans, U1)
                    al_list.append(al)
                    a += al.bit_count()
                    ac.append(a)
                pcache[(j, k)] = (al_list, ac, a)
            al_list, ac, a = pcache[(j, k)]
            rr = rng.randrange(a)
            lo2, hi2 = 0, len(ac) - 1
            while lo2 < hi2:
                mid = (lo2 + hi2) // 2
                if ac[mid] <= rr:
                    lo2 = mid + 1
                else:
                    hi2 = mid
            v = lo2
            w = L.pick_set_bit(al_list[v], rng)
            scanned += 1
            K2 = set_cols(K, j, v, k, w)
            rec, info = ev.eval_K(K2)
            if rec is None:
                continue
            feasible += 1
            rf = rec["R_phi"]
            if len(top) < 400:
                heapq.heappush(top, (-rf, rec["K"], rec))
            elif rf < -top[0][0]:
                heapq.heapreplace(top, (-rf, rec["K"], rec))
            if rf < base["R_phi"] - 2e-14:
                ds = L.decimal_stats(rec["K"], prec=80)
                if ds["R_phi"] < best_dec:
                    best_dec = ds["R_phi"]
                    best = dict(rec)
                    best["decimal_R_phi"] = L.dec_to_str(ds["R_phi"])
                    lower_float.append({
                        "col_pair": [j, k], "v": v, "w": w,
                        "R_phi": rf, "D": rec["D"],
                        "R_phi_decimal80": L.dec_to_str(ds["R_phi"]),
                        "K": [[int(x) for x in row] for row in rec["K"]],
                    })
                    print("*** NEW BEST", args.tag, j, k, v, w, rf, rec["D"],
                          L.dec_to_str(ds["R_phi"])[:60], flush=True)
        complete = True
    # Decimal200 audit of top distinct candidates (prec130 has ~1e-130
    # summation rounding which can spuriously flag an exact tie by -1e-130).
    AUD = 200
    base_aud = L.decimal_stats(L.K12, prec=AUD)["R_phi"]
    top_sorted = sorted(top, key=lambda x: x[0], reverse=True)
    seen = set()
    checks = []
    for negrf, key, rec in top_sorted:
        if key in seen:
            continue
        seen.add(key)
        if len(checks) >= args.audit:
            break
        ds = L.decimal_stats(key, prec=AUD)
        delta = ds["R_phi"] - base_aud
        checks.append({
            "R_phi_float": -negrf, "D": rec["D"],
            "R_phi_decimal": L.dec_to_str(ds["R_phi"]),
            "delta_vs_baseline_decimal": L.dec_to_str(delta),
            "strictly_lower_than_baseline": bool(delta < Decimal("-1e-100")),
            "K": [[int(x) for x in row] for row in key],
        })
    best_audit = min([base_aud] + [Decimal(c["R_phi_decimal"]) for c in checks])
    res = {
        "phase": 86, "worker": "c7-pod-e/p86-w1", "tag": args.tag, "mode": args.mode,
        "worker_id": args.worker_id, "workers": args.workers, "limit": args.limit,
        "samples": args.samples, "seed": args.seed,
        "counts": dict(ev.counts), "scanned": scanned, "feasible": feasible,
        "baseline": L.sanitize(base),
        "baseline_decimal_R_phi": L.BASELINE_RPHI_DECIMAL130,
        "best": L.sanitize(best),
        "best_decimal_R_phi": L.dec_to_str(best_dec),
        "strict_decimal_improvement": bool(best_dec < base_dec),
        "lower_float_updates": lower_float,
        "top_checks": checks,
        "any_audit_strictly_lower": bool(any(c["strictly_lower_than_baseline"] for c in checks)),
        "complete": complete,
        "seconds": round(time.time() - t0, 2),
    }
    path = OUT / f"02b_pairrepl_{args.tag}.json"
    path.write_text(json.dumps(res, indent=1))
    print("DONE", args.tag, "scanned", scanned, "feasible", feasible,
          "evals", ev.counts["evals"], "best", best["R_phi"], "D", best["D"],
          "strict_decimal_improvement", res["strict_decimal_improvement"],
          "any_audit_strictly_lower", res["any_audit_strictly_lower"],
          "seconds", res["seconds"], flush=True)


if __name__ == "__main__":
    main()
