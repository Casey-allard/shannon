#!/usr/bin/env python3
"""13_deep_order.py -- Phase77 Pod E w1 deep order-space workers.

Novel / wider order search beyond the Phase76 workers, all on the signed
kernel D of a fixed n21 D7633 code (default: preferred w1-stateK record):

  ils2 : multi-kick iterated local search; kicks from best / archive / random
         with wide move mixture (swap, insertion, reversal, block
         transposition, 3-cycle, double transposition), followed by a full
         best-improvement descent over all swaps + insertions + reversals.
  lahc : late-acceptance hill climbing over the same wide move mixture with
         restarts (history length L chosen per chain).
  evo2 : memetic population search (order crossover + adaptive mutation +
         occasional descent), random immigrants.
  wide : exhaustive super-neighbourhood audit around the current best order:
         swaps (210), insertions (420), reversals (190), block transpositions,
         3-cycles (2660) and double transpositions (17955); if an improving
         move exists it is taken and the audit is repeated to local
         optimality; remaining time is spent on ILS kicks with those moves.

Every exact record improvement is appended to outputs/queue/<role>.jsonl,
outputs/history/<role>.jsonl and checkpointed to outputs/states/state_<role>.json
every few seconds.  R_phi is compared with a 1e-12 margin so float summation
noise (~1e-15) is never reported as a new record.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
for d in (OUT, OUT / "states", OUT / "logs", OUT / "queue", OUT / "history"):
    d.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(HERE))
import n21_lib as L  # noqa: E402
import p77_lib as M  # noqa: E402
import p74_search_util as SU  # noqa: E402

HIST = OUT / "history"


def log(role, *a):
    print(f"[{time.strftime('%H:%M:%S')}][{role}]", *a, flush=True)


def extract_K(obj):
    if isinstance(obj, list):
        return obj
    if isinstance(obj, dict):
        if "K" in obj:
            return obj["K"]
        for k in ("best", "candidate"):
            if k in obj and isinstance(obj[k], dict):
                return extract_K(obj[k])
    raise SystemExit("no K in candidate")


def write_hist(role, rec, tag):
    try:
        with open(HIST / f"{role}.jsonl", "a") as f:
            q = L.compact(rec)
            q["tag"] = tag
            q["ts"] = time.time()
            f.write(json.dumps(q) + "\n")
    except Exception:
        pass


class Ctx:
    def __init__(self, role, K0, seed, seconds, tag=None):
        self.role = role
        self.tag = tag
        self.state_name = f"state_{role}" + (f"_{tag}" if tag else "") + ".json"
        self.K = np.array(K0, dtype=np.int64) % 7
        rr = L.rref_mod7(self.K)
        self.R, self.piv = rr
        self.D, self.wt = M.buildD_fast(self.R)
        self.fo = M.FastOrderEval(self.D, self.wt)
        counts = {"order_evals": 1}
        rec0 = M.eval_K(self.K, check_hitting=False)
        self.best = rec0
        self.best_perm = list(range(21))
        self.best_val = float(self.fo.rphi(self.best_perm))
        self.counts = counts
        counts["order_evals"] += 1
        self.archive = M.Archive(cap=1, maxlen=60)
        self.archive.add(rec0)
        self.queue = M.QueueWriter(role)
        self.start = time.time()
        self.deadline = self.start + float(seconds)
        self.state = {
            "member": "c7-pod-e/p78-w2", "role": role, "seed": int(seed),
            "seconds_budget": float(seconds),
            "started": time.strftime("%Y-%m-%d %H:%M:%S"),
            "started_epoch": self.start, "deadline_epoch": self.deadline,
            "complete": False, "best": None, "archive": [],
            "baseline_R_phi": rec0["R_phi"], "baseline_D": rec0["D"],
            "baseline_pivots": [int(x) for x in rec0["pivots"]],
        }
        self.last_ck = time.time()
        self.last_log = time.time()
        self.records = 0
        self.improvements = 0
        self.kicks = 0
        self.restarts = 0

    def _save(self, extra=None):
        self.state["counts"] = self.counts
        self.state["best"] = self.best
        self.state["archive"] = self.archive.items[:40]
        self.state["archive_len"] = len(self.archive.items)
        self.state["elapsed_sec"] = round(time.time() - self.start, 2)
        self.state["complete"] = bool(time.time() >= self.deadline)
        if extra:
            self.state.update(extra)
        p = OUT / "states" / self.state_name
        tmp = str(p) + ".tmp"
        with open(tmp, "w") as f:
            json.dump(self.state, f)
        os.replace(tmp, p)

    def housekeeping(self, extra=None):
        now = time.time()
        if now - self.last_log > 20.0:
            self.last_log = now
            log(self.role, "best", repr(self.best["R_phi"]), "D", self.best["D"],
                "arch", len(self.archive.items), "counts", self.counts)
        if now - self.last_ck > 4.0:
            self.last_ck = now
            self._save(extra)

    def note(self, perm, fast_val, src):
        """Record an exact candidate if it is a new local/global best."""
        if fast_val >= self.best_val - 1e-12:
            return
        rec = M.order_record(self.K, [int(x) for x in perm])
        if rec is None:
            return
        self.records += 1
        self.queue.write(rec, src + ":order")
        self.archive.add(rec)
        if rec["R_phi"] < self.best["R_phi"] - 1e-12:
            self.best = L.compact(rec)
            self.best_perm = [int(x) for x in perm]
            self.best_val = float(fast_val)
            self.improvements += 1
            self.counts["improved"] = self.counts.get("improved", 0) + 1
            log(self.role, "*** NEW BEST ***", "Rphi", repr(self.best["R_phi"]),
                "R2", repr(self.best["R2"]), "D", self.best["D"],
                "pivots", self.best["pivots"], "perm", self.best_perm,
                "src", src)
            write_hist(self.role, self.best, "new_best_" + src)
        # keep the fast best anchored to the exact global best order
        self.counts["order_evals"] += 1
        self.best_val = float(self.fo.rphi(self.best_perm))


# ------------------------- wide move primitives -----------------------------
def move_rand(rng, o):
    return SU.rand_move(rng, o)


def move_3cycle(rng, o):
    a, b, c = [int(x) for x in rng.choice(21, size=3, replace=False)]
    q = list(o)
    if rng.random() < 0.5:
        q[a], q[b], q[c] = o[b], o[c], o[a]
    else:
        q[a], q[b], q[c] = o[c], o[a], o[b]
    return q


def move_double_trans(rng, o):
    a, b, c, d = [int(x) for x in rng.choice(21, size=4, replace=False)]
    pairs = [((a, b), (c, d)), ((a, c), (b, d)), ((a, d), (b, c))]
    (i, j), (k, l) = pairs[int(rng.integers(0, 3))]
    q = list(o)
    q[i], q[j] = q[j], q[i]
    q[k], q[l] = q[l], q[k]
    return q


def move_block(rng, o):
    n = len(o)
    L = int(rng.integers(2, 9))
    s = int(rng.integers(0, n - L + 1))
    rest = list(o[:s]) + list(o[s + L:])
    t = int(rng.integers(0, len(rest) + 1))
    return rest[:t] + list(o[s:s + L]) + rest[t:]


def move_wide(rng, o):
    u = rng.random()
    if u < 0.48:
        return SU.rand_move(rng, o)
    if u < 0.66:
        return move_3cycle(rng, o)
    if u < 0.82:
        return move_double_trans(rng, o)
    return move_block(rng, o)


def kick(rng, perm, k):
    q = list(perm)
    for _ in range(k):
        q = move_wide(rng, q)
    return q


def wide_neighbors(o):
    """All swaps, insertions, reversals, block transpositions, 3-cycles and
    double transpositions of the order o (each yielded with its type)."""
    n = 21
    for i in range(n - 1):
        for j in range(i + 1, n):
            q = list(o)
            q[i], q[j] = q[j], q[i]
            yield "swap", q
    for i in range(n):
        for j in range(n):
            if i == j:
                continue
            q = list(o)
            x = q.pop(i)
            q.insert(j, x)
            yield "insertion", q
    for i in range(n):
        for j in range(i + 2, n):
            q = list(o)
            q[i:j + 1] = q[i:j + 1][::-1]
            yield "reversal", q
    for L in range(2, 9):
        for s in range(0, n - L + 1):
            rest = list(o[:s]) + list(o[s + L:])
            for t in range(0, len(rest) + 1):
                if t == s:
                    continue
                q = rest[:t] + list(o[s:s + L]) + rest[t:]
                if len(q) == n and q != list(o):
                    yield "block", q
    for a in range(n - 2):
        for b in range(a + 1, n - 1):
            for c in range(b + 1, n):
                q1 = list(o)
                q1[a], q1[b], q1[c] = o[b], o[c], o[a]
                yield "3cycle", q1
                q2 = list(o)
                q2[a], q2[b], q2[c] = o[c], o[a], o[b]
                yield "3cycle", q2
    for a in range(n - 3):
        for b in range(a + 1, n - 2):
            for c in range(b + 1, n - 1):
                for d in range(c + 1, n):
                    for (i, j, k, l) in ((a, b, c, d), (a, c, b, d), (a, d, b, c)):
                        q = list(o)
                        q[i], q[j] = q[j], q[i]
                        q[k], q[l] = q[l], q[k]
                        yield "double_trans", q


def descent_swaps_ins_rev(ctx, perm, tol=1e-13, max_sweeps=30, deadline=None):
    fo = ctx.fo
    counts = ctx.counts
    if deadline is None:
        deadline = ctx.deadline
    o = list(perm)
    cur = fo.rphi(o)
    counts["order_evals"] += 1
    for _ in range(max_sweeps):
        if time.time() >= deadline:
            break
        best_v = cur
        best_o = None
        for i in range(20):
            for j in range(i + 1, 21):
                q = o[:]
                q[i], q[j] = q[j], q[i]
                v = fo.rphi(q)
                counts["order_evals"] += 1
                if v < best_v - tol:
                    best_v = v
                    best_o = q
        for i in range(21):
            for j in range(21):
                if i == j:
                    continue
                q = o[:]
                x = q.pop(i)
                q.insert(j, x)
                v = fo.rphi(q)
                counts["order_evals"] += 1
                if v < best_v - tol:
                    best_v = v
                    best_o = q
        for i in range(19):
            for j in range(i + 2, 21):
                q = o[:]
                q[i:j + 1] = q[i:j + 1][::-1]
                v = fo.rphi(q)
                counts["order_evals"] += 1
                if v < best_v - tol:
                    best_v = v
                    best_o = q
        if best_o is None:
            break
        o = best_o
        cur = best_v
    return o, cur


def adj_descent(ctx, perm, max_sweeps=20, tol=1e-13):
    fo = ctx.fo
    counts = ctx.counts
    o = list(perm)
    cur = fo.rphi(o)
    counts["order_evals"] += 1
    for _ in range(max_sweeps):
        best_v = cur
        best_o = None
        for a in range(20):
            q = o[:]
            q[a], q[a + 1] = q[a + 1], q[a]
            v = fo.rphi(q)
            counts["order_evals"] += 1
            if v < best_v - tol:
                best_v = v
                best_o = q
        if best_o is None:
            break
        o = best_o
        cur = best_v
    return o, cur


# --------------------------------- roles ------------------------------------
def role_ils2(ctx, rng):
    counts = ctx.counts
    while time.time() < ctx.deadline:
        ctx.kicks += 1
        u = rng.random()
        if u < 0.55:
            base = list(ctx.best_perm)
            k = int(rng.choice([1, 2, 2, 3, 4, 5, 6, 8, 10, 12]))
        elif u < 0.82 and ctx.archive.items:
            base = list(rng.permutation(21).tolist())
            k = int(rng.choice([1, 2, 3, 4, 5, 6]))
            if ctx.archive.items:
                # also a kick from a random archived order occasionally
                if rng.random() < 0.5:
                    base = list(ctx.best_perm)
                    k = int(rng.choice([2, 3, 4, 5, 6]))
        else:
            base = list(rng.permutation(21).tolist())
            k = int(rng.choice([0, 1, 2, 3]))
        perm = kick(rng, base, k)
        val0 = ctx.fo.rphi(perm)
        counts["order_evals"] += 1
        loc_best_v = val0
        loc_best_p = perm
        # full swaps+insertions+reversals best-improvement descent
        perm, val = descent_swaps_ins_rev(ctx, perm, max_sweeps=25)
        if val < loc_best_v:
            loc_best_v, loc_best_p = val, perm
        if loc_best_v < ctx.best_val + 5e-4:
            ctx.note(loc_best_p, loc_best_v, "ils2_full")
        # if close to global best, also try an adjacent polish of the kick source
        if time.time() < ctx.deadline and rng.random() < 0.05:
            q, v = adj_descent(ctx, list(ctx.best_perm), max_sweeps=10)
            ctx.note(q, v, "ils2_adj")
        ctx.housekeeping({"kicks": ctx.kicks, "restarts": ctx.restarts})


def role_lahc(ctx, rng):
    counts = ctx.counts
    while time.time() < ctx.deadline:
        ctx.restarts += 1
        hist_len = int(rng.choice([1, 5, 15, 40, 100, 250]))
        if rng.random() < 0.5:
            perm = list(ctx.best_perm)
            k = int(rng.choice([0, 1, 2, 3, 5, 8]))
            if k:
                perm = kick(rng, perm, k)
            v = ctx.fo.rphi(perm)
            counts["order_evals"] += 1
        else:
            perm = rng.permutation(21).tolist()
            v = ctx.fo.rphi(perm)
            counts["order_evals"] += 1
        history = [v] * hist_len
        loc_best_v = v
        loc_best_p = perm
        no_improve = 0
        max_iter = int(rng.choice([8000, 20000, 50000]))
        for it in range(max_iter):
            if time.time() >= ctx.deadline:
                break
            q = move_wide(rng, perm)
            v2 = ctx.fo.rphi(q)
            counts["order_evals"] += 1
            idx = it % hist_len
            if v2 <= v or v2 <= history[idx]:
                perm, v = q, v2
                if v2 < loc_best_v - 1e-14:
                    loc_best_v, loc_best_p = v2, q
                    no_improve = 0
                    if v2 < ctx.best_val - 1e-12:
                        ctx.note(q, v2, "lahc")
                else:
                    no_improve += 1
            else:
                no_improve += 1
            history[idx] = v
            if no_improve > 15000:
                break
            if it % 500 == 0:
                ctx.housekeeping({"kicks": ctx.kicks, "restarts": ctx.restarts,
                                  "lahc_L": hist_len})
        # polish local best with adjacent descent
        if time.time() < ctx.deadline and loc_best_v < ctx.best["R_phi"] + 0.005:
            q, val = adj_descent(ctx, loc_best_p, max_sweeps=25)
            ctx.note(q, val, "lahc_adj")
        ctx.kicks += 1
        log(ctx.role, "lahc restart L", hist_len, "loc_best", round(loc_best_v, 12),
            "global", repr(ctx.best["R_phi"]), "counts", counts)


def order_crossover(rng, p1, p2):
    n = len(p1)
    a, b = sorted(int(x) for x in rng.choice(n, 2, replace=False))
    child = [-1] * n
    child[a:b + 1] = p1[a:b + 1]
    fill = [x for x in p2 if x not in child]
    it = iter(fill)
    for i in range(n):
        if child[i] == -1:
            child[i] = next(it)
    return child


def role_evo2(ctx, rng):
    counts = ctx.counts
    P = 56
    pop = [list(ctx.best_perm)]
    for _ in range(P - 1):
        if rng.random() < 0.7:
            o = kick(rng, list(ctx.best_perm), int(rng.integers(1, 12)))
        else:
            o = rng.permutation(21).tolist()
        pop.append(o)
    vals = []
    for o in pop:
        v = ctx.fo.rphi(o)
        counts["order_evals"] += 1
        vals.append(v)
        if v < ctx.best_val + 0.002:
            ctx.note(o, v, "evo2_init")
    gen = 0
    bestv_seen = min(vals)
    stagn = 0
    while time.time() < ctx.deadline:
        gen += 1
        order_idx = np.argsort(vals)
        pop = [pop[int(i)] for i in order_idx]
        vals = [vals[int(i)] for i in order_idx]

        def sel():
            idx = rng.choice(P, size=4, replace=False)
            return pop[int(idx[np.argmin([vals[int(i)] for i in idx])])]

        children = []
        mut_base = 1 if stagn < 8 else 3
        for _ in range(P // 2):
            if rng.random() < 0.15:
                c = rng.permutation(21).tolist()
            else:
                p1 = sel()
                p2 = sel()
                c = order_crossover(rng, p1, p2) if rng.random() < 0.75 else list(p1)
                nm = int(rng.poisson(0.7 * mut_base))
                nm = max(1, nm) if stagn < 8 else int(rng.integers(1, 5))
                for _ in range(nm):
                    c = move_wide(rng, c)
            if rng.random() < 0.18:
                c, cv = adj_descent(ctx, c, max_sweeps=8)
            else:
                cv = ctx.fo.rphi(c)
                counts["order_evals"] += 1
            children.append((cv, c))
            if cv < ctx.best_val + 3e-4:
                ctx.note(c, cv, "evo2_child")
        allp = sorted([(vals[i], pop[i]) for i in range(P)] + children,
                      key=lambda z: z[0])
        seen = set()
        newpop, newvals = [], []
        for v, o in allp:
            k = tuple(o)
            if k in seen:
                continue
            seen.add(k)
            newpop.append(o)
            newvals.append(v)
            if len(newpop) >= P:
                break
        pop, vals = newpop, newvals
        if vals[0] < bestv_seen - 1e-13:
            bestv_seen = vals[0]
            stagn = 0
            if vals[0] < ctx.best_val:
                ctx.note(pop[0], vals[0], "evo2_gen")
        else:
            stagn += 1
        if stagn > 12 and time.time() < ctx.deadline:
            # inject random immigrants and kick the elite
            for i in range(P - 6, P):
                pop[i] = kick(rng, list(ctx.best_perm), int(rng.integers(3, 14)))
                vals[i] = ctx.fo.rphi(pop[i])
                counts["order_evals"] += 1
            stagn = 0
        ctx.housekeeping({"kicks": ctx.kicks, "restarts": ctx.restarts,
                          "generation": gen})
        if gen % 10 == 0:
            log(ctx.role, "gen", gen, "pop_best", repr(vals[0]),
                "global", repr(ctx.best["R_phi"]), "counts", counts)


def role_wide(ctx, rng, tag):
    """Exhaustive super-neighbourhood audit, then ILS with wide moves."""
    counts = ctx.counts
    audit = {"role": ctx.role, "tag": tag, "seed": int(rng.integers(1 << 30)),
             "start_R_phi": ctx.best["R_phi"], "start_perm": list(ctx.best_perm),
             "passes": [], "by_type": {}, "improved": False}
    t0 = time.time()
    for p in range(20):
        if time.time() >= ctx.deadline:
            break
        o = list(ctx.best_perm)
        cur = ctx.fo.rphi(o)
        counts["order_evals"] += 1
        best_v = cur
        best_o = None
        best_type = None
        n_eval = 0
        secs = {}
        secs_t = {}
        for typ, q in wide_neighbors(o):
            if time.time() >= ctx.deadline:
                break
            v = ctx.fo.rphi(q)
            counts["order_evals"] += 1
            n_eval += 1
            secs[typ] = secs.get(typ, 0) + 1
            secs_t[typ] = time.time()
            if v < best_v - 1e-13:
                best_v = v
                best_o = q
                best_type = typ
        audit["passes"].append({"pass": p, "n_eval": n_eval, "best_v": best_v,
                                "improved": best_o is not None,
                                "best_type": best_type,
                                "completed": n_eval == 23367,
                                "secs": round(time.time() - t0, 2)})
        audit["by_type"] = secs
        log(ctx.role, "wide pass", p, "n_eval", n_eval, "best_v", repr(best_v),
            "improved", best_o is not None, "type", best_type)
        if best_o is not None:
            audit["improved"] = True
            before = ctx.best["R_phi"]
            ctx.note(best_o, best_v, "wide_" + str(best_type))
            # also full-descent polish the improving move
            q, v2 = descent_swaps_ins_rev(ctx, best_o, max_sweeps=15)
            ctx.note(q, v2, "wide_polish")
            if ctx.best["R_phi"] < before - 1e-12 and ctx.best.get("order_perm"):
                ctx.best_perm = [int(x) for x in ctx.best["order_perm"]]
            else:
                ctx.best_perm = list(q) if v2 <= best_v + 1e-15 else list(best_o)
            ctx.counts["order_evals"] += 1
            ctx.best_val = float(ctx.fo.rphi(ctx.best_perm))
        else:
            break
    audit["elapsed_audit_s"] = round(time.time() - t0, 2)
    audit["end_best_R_phi"] = ctx.best["R_phi"]
    audit["counts"] = dict(counts)
    with open(OUT / f"wide_audit_{tag}.json", "w") as f:
        json.dump(audit, f)
    ctx._save({"wide_audit": audit})
    # spend remaining time on ILS kicks with the wide moves
    while time.time() < ctx.deadline:
        ctx.kicks += 1
        base = list(ctx.best_perm) if rng.random() < 0.65 else rng.permutation(21).tolist()
        k = int(rng.choice([1, 2, 3, 4, 5, 6, 8, 10]))
        perm = kick(rng, base, k)
        q, v = adj_descent(ctx, perm, max_sweeps=20)
        ctx.note(q, v, "wide_ils")
        if time.time() < ctx.deadline and rng.random() < 0.15:
            q2, v2 = descent_swaps_ins_rev(ctx, q, max_sweeps=4)
            ctx.note(q2, v2, "wide_ils_full")
        ctx.housekeeping({"kicks": ctx.kicks})


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--role", required=True,
                    choices=["ils2", "lahc", "evo2", "wide",
                             "wideA", "wideB", "wideC"])
    ap.add_argument("--seconds", type=float, default=420.0)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--candidate", default=None)
    ap.add_argument("--tag", default=None,
                    help="optional unique tag for the state file (concurrent same-role workers)")
    args = ap.parse_args()
    rng = np.random.default_rng(args.seed)
    if args.candidate:
        with open(args.candidate) as _f:
            K0 = np.array(extract_K(json.load(_f)), dtype=np.int64)
    else:
        K0 = M.ORDERED_BASELINE.copy()
    ctx = Ctx(args.role, K0, args.seed, args.seconds, tag=args.tag)
    ctx._save()
    log(args.role, "START seconds", args.seconds, "seed", args.seed,
        "baseline", repr(ctx.best["R_phi"]), "D", ctx.best["D"],
        "pivots", ctx.best["pivots"], "fast_identity", repr(ctx.best_val))
    try:
        if args.role == "ils2":
            role_ils2(ctx, rng)
        elif args.role == "lahc":
            role_lahc(ctx, rng)
        elif args.role == "evo2":
            role_evo2(ctx, rng)
        else:
            role_wide(ctx, rng, args.role)
    except Exception as e:
        import traceback
        traceback.print_exc()
        ctx.state["error"] = repr(e)
        ctx._save()
        raise
    finally:
        ctx.queue.close()
    ctx._save({"complete": True})
    log(args.role, "DONE elapsed", round(time.time() - ctx.start, 2),
        "best", repr(ctx.best["R_phi"]), "R2", repr(ctx.best["R2"]),
        "D", ctx.best["D"], "pivots", ctx.best["pivots"],
        "counts", ctx.counts, "archive", len(ctx.archive.items))
    return 0


if __name__ == "__main__":
    sys.exit(main())
