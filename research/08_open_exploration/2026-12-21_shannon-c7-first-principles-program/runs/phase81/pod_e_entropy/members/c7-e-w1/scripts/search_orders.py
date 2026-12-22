#!/usr/bin/env python3
"""search_orders.py -- Phase81 Pod E w1 order-space search workers.

Roles (fresh seeds supplied on the command line):
  sa21    simulated annealing on S_21 (D7721) with n21 C++ trie evaluator
  sa21low low-temperature SA on S_21 (basin refinement)
  ils21   iterated local search on S_21 (full swap-neighbourhood descent +
          insertion/reversal wide polish)
  lahc21  late-acceptance hill climbing on S_21
  evo21   evolutionary order search on S_21
  beam21  prefix beam search over subsets of {0..20} (exact incremental Ephi)
  sa27c   SA over S_27 using exact composite r21(pi|21)+r6(pi|6)
  sa27d   SA over S_27 using direct C++ trie on D27 (m=84931,n=27)
  ils27c  ILS over S_27 using composite evaluator

For the product code D27 = D21 x D6 the order objective depends only on the
relative orders inside the two blocks (interleaving is neutral for R_phi,
R2, R_J, R_full).  Composite evaluation is mathematically exact; direct C++
n27 evaluation is used for periodic audits and the sa27d worker.

Every role checkpoints outputs/states/state_<role>.json and appends each new
float-minimum record to outputs/queue/<role>.jsonl.  A strict improvement is
val < baseline - 1e-9 (float C++ summation noise ~5e-12 for n27, ~1e-14 for
n21); all near-band candidates are exact-audited separately.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import random
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
sys.path.insert(0, str(HERE))
import n27_lib as L  # noqa: E402

STRICT_MARGIN = 1e-9


def log(role, *a):
    print(f"[{time.strftime('%H:%M:%S')}][{role}]", *a, flush=True)


def save_json(path, obj):
    tmp = str(path) + ".tmp"
    with open(tmp, "w") as f:
        json.dump(obj, f, indent=1)
    os.replace(tmp, path)


# ----------------------------- move operators -----------------------------
def apply_random_move(p, rng, n):
    r = rng.random()
    if r < 0.32:
        i = rng.randrange(n)
        j = rng.randrange(n - 1)
        if j >= i:
            j += 1
        p[i], p[j] = p[j], p[i]
    elif r < 0.62:
        i = rng.randrange(n)
        j = rng.randrange(n - 1)
        if j >= i:
            j += 1
        x = p.pop(i)
        p.insert(j, x)
    elif r < 0.78:
        i = rng.randrange(n - 1)
        j = rng.randrange(i + 1, n)
        p[i:j + 1] = p[i:j + 1][::-1]
    elif r < 0.92:
        while True:
            cuts = sorted(rng.sample(range(n + 1), 3))
            i, j, k = cuts
            if i < j < k:
                break
        p[i:k] = p[j:k] + p[i:j]
    elif r < 0.985:
        a, b, c = sorted(rng.sample(range(n), 3))
        old = p[:]
        if rng.random() < 0.5:
            p[a], p[b], p[c] = old[b], old[c], old[a]
        else:
            p[a], p[b], p[c] = old[c], old[a], old[b]
    else:
        a, b, c, d = sorted(rng.sample(range(n), 4))
        old = p[:]
        pairing = rng.randrange(3)
        if pairing == 0:
            pairs = ((a, b), (c, d))
        elif pairing == 1:
            pairs = ((a, c), (b, d))
        else:
            pairs = ((a, d), (b, c))
        for x, y in pairs:
            p[x], p[y] = old[y], old[x]
    return p


def perturb(p, rng, n, k):
    q = p[:]
    for _ in range(k):
        apply_random_move(q, rng, n)
    return q


class Recorder:
    def __init__(self, role, seed, base, seconds, meta=None):
        self.role = role
        self.seed = int(seed)
        self.base = float(base)
        self.seconds = float(seconds)
        self.start = time.time()
        self.deadline = self.start + self.seconds
        self.state_path = OUT / "states" / f"state_{role}.json"
        self.queue_path = OUT / "queue" / f"{role}.jsonl"
        self.counts = {"order_evals": 0}
        self.best_val = float("inf")
        self.best_order = None
        self.improvements = []
        self.archive = []  # list of (val, tuple)
        self.arch_set = set()
        self.last_ck = 0.0
        self.meta = meta or {}

    def time_left(self):
        return self.deadline - time.time()

    def consider(self, val, order, eval_inc=0):
        self.counts["order_evals"] += eval_inc
        t = tuple(order)
        v = float(val)
        if v < self.best_val:
            self.best_val = v
            self.best_order = list(order)
            rec = {"role": self.role, "seed": self.seed, "ts": time.time(),
                   "evals": self.counts["order_evals"], "R_phi": v,
                   "baseline_identity": self.base, "delta_vs_base": v - self.base,
                   "strict_improvement": bool(v < self.base - STRICT_MARGIN),
                   "order": list(order)}
            try:
                with open(self.queue_path, "a") as f:
                    f.write(json.dumps(rec) + "\n")
            except Exception:
                pass
            if v < self.base - STRICT_MARGIN:
                self.improvements.append({
                    "R_phi": v, "order": list(order),
                    "delta_vs_base": v - self.base, "ts": time.time()})
                log(self.role, "STRICT IMPROVEMENT", repr(v), "order", list(order))
        if t not in self.arch_set and (
                len(self.archive) < 40 or v < self.archive[-1][0]):
            self.archive.append((v, t))
            self.arch_set.add(t)
            self.archive.sort(key=lambda x: x[0])
            if len(self.archive) > 40:
                drop = self.archive.pop()
                self.arch_set.discard(drop[1])

    def checkpoint(self, complete=False, extra=None, force=False):
        now = time.time()
        if not force and not complete and now - self.last_ck < 5.0:
            return
        self.last_ck = now
        st = {
            "member": "c7-pod-e/p81-w1", "role": self.role, "seed": self.seed,
            "seconds_budget": self.seconds,
            "started": time.strftime("%Y-%m-%d %H:%M:%S", time.localtime(self.start)),
            "started_epoch": self.start, "deadline_epoch": self.deadline,
            "elapsed": now - self.start, "complete": bool(complete),
            "baseline_identity": self.base,
            "strict_margin": STRICT_MARGIN,
            "counts": self.counts,
            "best_val": None if self.best_order is None else self.best_val,
            "best_order": self.best_order,
            "best_delta_vs_base": (None if self.best_order is None
                                   else self.best_val - self.base),
            "improvements": self.improvements[-50:],
            "n_improvements": len(self.improvements),
            "archive_top": [{"R_phi": v, "order": list(o)}
                            for v, o in self.archive[:20]],
            "meta": self.meta,
        }
        if extra:
            st.update(extra)
        save_json(self.state_path, st)

    def finish(self, extra=None):
        self.checkpoint(complete=True, extra=extra, force=True)
        log(self.role, "DONE evals", self.counts["order_evals"],
            "best", repr(self.best_val), "delta", repr(self.best_val - self.base),
            "n_improvements", len(self.improvements))


class Tracked:
    """Counts + archives every trie evaluation."""

    def __init__(self, fo, rec):
        self.fo = fo
        self.rec = rec

    def rphi(self, perm):
        v = self.fo.rphi(perm)
        self.rec.counts["order_evals"] += 1
        self.rec.consider(v, perm, eval_inc=0)
        return v


class Counter:
    """Counts every trie evaluation; archive handled by caller."""

    def __init__(self, fo, rec):
        self.fo = fo
        self.rec = rec

    def rphi(self, perm):
        v = self.fo.rphi(perm)
        self.rec.counts["order_evals"] += 1
        return v


# ------------------------------ contexts -----------------------------------
class Ctx21:
    def __init__(self):
        D, wt = L.build_D21()
        self.D = D
        self.wt = wt
        self.fo = L.FastOrderEvalN(D, wt)
        self.base = self.fo.rphi(list(range(21)))
        self.target = self.fo.target


class Ctx27:
    def __init__(self, direct=True):
        self.direct = direct
        self.nevals = 0
        if direct:
            D, wt = L.materialize_D27()
            self.fo = L.FastOrderEvalN(D, wt)
            self.base = self.fo.rphi(list(range(27)))
        else:
            self.D21, self.w21 = L.build_D21()
            self.D6, self.w6 = L.build_D6()
            self.fo21 = L.FastOrderEvalN(self.D21, self.w21)
            self.fo6 = L.FastOrderEvalN(self.D6, self.w6)
            self.base = self.fo21.rphi(list(range(21))) + self.fo6.rphi(list(range(6)))

    def eval(self, perm):
        self.nevals += 1
        r21 = [x for x in perm if x < 21]
        r6 = [x - 21 for x in perm if x >= 21]
        return self.fo21.rphi(r21) + self.fo6.rphi(r6)

    def eval_direct(self, perm):
        return self.fo.rphi(list(perm))


# -------------------------------- roles -------------------------------------
def run_sa21(role, seed, seconds, t0_cycles=(0.03, 0.015, 0.008, 0.004, 0.002, 0.001)):
    ctx = Ctx21()
    base = ctx.base
    rng = random.Random(seed)
    rec = Recorder(role, seed, base, seconds)
    fo = Tracked(ctx.fo, rec)
    rec.consider(base, list(range(21)))
    best = list(range(21))
    bestv = base
    cur = best[:]
    curv = base
    chain = 0
    steps_per_chain = 4000
    while rec.time_left() > 0:
        T0 = t0_cycles[chain % len(t0_cycles)]
        mode = chain % 4
        if mode == 0:
            cur = best[:]
            curv = bestv
        elif mode == 1:
            cur = best[:]
            for _ in range(rng.randint(2, 5)):
                apply_random_move(cur, rng, 21)
            curv = fo.rphi(cur)
        elif mode == 2:
            cur = list(range(21))
            rng.shuffle(cur)
            curv = fo.rphi(cur)
        else:
            cur = best[:]
            for _ in range(rng.randint(6, 12)):
                apply_random_move(cur, rng, 21)
            curv = fo.rphi(cur)
        for s in range(steps_per_chain):
            if time.time() > rec.deadline:
                break
            T = T0 * (1e-5 / T0) ** (s / steps_per_chain)
            cand = cur[:]
            apply_random_move(cand, rng, 21)
            v = fo.rphi(cand)
            if v <= curv or rng.random() < math.exp(-(v - curv) / T):
                cur = cand
                curv = v
                if v < bestv:
                    bestv = v
                    best = cand[:]
            if (s & 63) == 0:
                rec.checkpoint()
        rec.checkpoint()
        chain += 1
    rec.finish(extra={"chains": chain})


def run_sa21low(role, seed, seconds):
    run_sa21(role, seed, seconds, t0_cycles=(0.002, 0.001, 0.0005, 0.0002, 0.0001))


def run_ils21(role, seed, seconds):
    ctx = Ctx21()
    fo = ctx.fo
    base = ctx.base
    rng = random.Random(seed)
    rec = Recorder(role, seed, base, seconds)
    rec.consider(base, list(range(21)))
    best = list(range(21))
    bestv = base
    iters = 0
    descents = 0
    while rec.time_left() > 0:
        if iters % 5 == 4:
            cand = list(range(21))
            rng.shuffle(cand)
        else:
            cand = best[:]
            for _ in range(rng.randint(1, 5)):
                apply_random_move(cand, rng, 21)
        v = fo.rphi(cand)
        rec.counts["order_evals"] += 1
        rec.consider(v, cand)
        while rec.time_left() > 0:
            bn = None
            bnv = v
            for i in range(20):
                for j in range(i + 1, 21):
                    q = cand[:]
                    q[i], q[j] = q[j], q[i]
                    w = fo.rphi(q)
                    rec.counts["order_evals"] += 1
                    rec.consider(w, q)
                    if w < bnv - 1e-13:
                        bnv = w
                        bn = q
            if bn is None:
                break
            cand = bn
            v = bnv
            descents += 1
            if v < bestv - 1e-13:
                bestv = v
                best = cand[:]
            rec.checkpoint()
        if rec.time_left() > 0:
            bn = None
            bnv = v
            for i in range(21):
                for j in range(20):
                    if i == j:
                        continue
                    q = cand[:]
                    x = q.pop(i)
                    q.insert(j, x)
                    w = fo.rphi(q)
                    rec.counts["order_evals"] += 1
                    rec.consider(w, q)
                    if w < bnv - 1e-13:
                        bnv = w
                        bn = q
            for i in range(20):
                for j in range(i + 1, 21):
                    q = cand[:]
                    q[i:j + 1] = q[i:j + 1][::-1]
                    w = fo.rphi(q)
                    rec.counts["order_evals"] += 1
                    rec.consider(w, q)
                    if w < bnv - 1e-13:
                        bnv = w
                        bn = q
            if bn is not None:
                cand = bn
                v = bnv
                if v < bestv - 1e-13:
                    bestv = v
                    best = cand[:]
        iters += 1
        rec.checkpoint()
    rec.finish(extra={"iters": iters, "descent_steps": descents})


def run_lahc21(role, seed, seconds, L=2000):
    ctx = Ctx21()
    fo = ctx.fo
    base = ctx.base
    rng = random.Random(seed)
    rec = Recorder(role, seed, base, seconds)
    rec.consider(base, list(range(21)))
    best = list(range(21))
    bestv = base
    cur = best[:]
    curv = base
    hist = [base] * L
    it = 0
    restarts = 0
    while rec.time_left() > 0:
        cand = cur[:]
        apply_random_move(cand, rng, 21)
        v = fo.rphi(cand)
        rec.counts["order_evals"] += 1
        rec.consider(v, cand)
        vi = it % L
        if v <= curv or v <= hist[vi]:
            cur = cand
            curv = v
            hist[vi] = curv
            if v < bestv:
                bestv = v
                best = cand[:]
        else:
            hist[vi] = curv
        it += 1
        if it % 40000 == 0:
            restarts += 1
            if restarts % 2 == 0:
                cur = list(range(21))
                rng.shuffle(cur)
            else:
                cur = best[:]
            curv = fo.rphi(cur)
            rec.counts["order_evals"] += 1
            rec.consider(curv, cur)
            hist = [curv] * L
        if (it & 63) == 0:
            rec.checkpoint()
    rec.finish(extra={"iters": it, "L": L, "restarts": restarts})


def order_crossover(p1, p2, rng):
    n = len(p1)
    a = rng.randrange(n)
    b = rng.randrange(a + 1, n + 1)
    child = [None] * n
    child[a:b] = p1[a:b]
    used = set(p1[a:b])
    fill = [x for x in p2 if x not in used]
    idx = 0
    for i in range(n):
        if child[i] is None:
            child[i] = fill[idx]
            idx += 1
    return child


def run_evo21(role, seed, seconds, popsize=80):
    ctx = Ctx21()
    fo = ctx.fo
    base = ctx.base
    rng = random.Random(seed)
    rec = Recorder(role, seed, base, seconds)
    rec.consider(base, list(range(21)))
    pop = []
    idp = list(range(21))
    pop.append((base, idp))
    seen = {tuple(idp)}
    while len(pop) < popsize:
        if rng.random() < 0.5:
            q = perturb(idp, rng, 21, rng.randint(1, 4))
        else:
            q = idp[:]
            rng.shuffle(q)
        t = tuple(q)
        if t in seen:
            continue
        seen.add(t)
        v = fo.rphi(q)
        rec.counts["order_evals"] += 1
        rec.consider(v, q)
        pop.append((v, q))
    pop.sort(key=lambda x: x[0])
    bestv, best = pop[0]
    gens = 0
    while rec.time_left() > 0:
        children = []
        n_elite = max(4, popsize // 8)
        children.extend(pop[:n_elite])
        while len(children) < popsize:
            a1 = min(rng.randrange(popsize), rng.randrange(popsize))
            a2 = min(rng.randrange(popsize), rng.randrange(popsize))
            p1 = pop[a1][1]
            p2 = pop[a2][1]
            child = order_crossover(p1, p2, rng)
            r = rng.random()
            if r < 0.35:
                nm = 1
            elif r < 0.75:
                nm = 2
            elif r < 0.93:
                nm = 3
            else:
                nm = rng.randint(4, 8)
            for _ in range(nm):
                apply_random_move(child, rng, 21)
            v = fo.rphi(child)
            rec.counts["order_evals"] += 1
            rec.consider(v, child)
            if v < bestv:
                bestv = v
                best = child[:]
            children.append((v, child))
        pop = children
        pop.sort(key=lambda x: x[0])
        if len(pop) > popsize:
            pop = pop[:popsize]
        gens += 1
        if gens % 5 == 0:
            q = idp[:]
            rng.shuffle(q)
            v = fo.rphi(q)
            rec.counts["order_evals"] += 1
            rec.consider(v, q)
            pop[-1] = (v, q)
            pop.sort(key=lambda x: x[0])
        rec.checkpoint()
    rec.finish(extra={"generations": gens, "popsize": popsize})


def run_beam21(role, seed, seconds):
    """Prefix beam search over subsets: state = (acc Ephi, order, gid, pm)."""
    D, wt = L.build_D21()
    n = 21
    Dsig = np.where(D == 6, 0, np.where(D == 0, 1, 2)).astype(np.int32)
    w = L.U1 ** wt.astype(np.float64)
    r = (w / w.sum()).astype(np.float64)
    fo = L.FastOrderEvalN(D, wt)
    base = fo.rphi(list(range(21)))
    rng = random.Random(seed)
    rec = Recorder(role, seed, base, seconds)
    rec.consider(base, list(range(21)))
    m = len(D)
    zeros = np.zeros(m, dtype=np.int32)
    bestv = base
    best = list(range(21))
    passes = 0
    widths = [24, 32, 48, 64, 16, 96, 32, 48]
    while rec.time_left() > 0:
        B = widths[passes % len(widths)]
        jitter = 0.0 if passes == 0 else 1e-10
        beam = [(0.0, tuple(), zeros, np.array([1.0]))]
        ok = True
        for depth in range(n):
            if time.time() > rec.deadline:
                ok = False
                break
            cands = []
            for cost, order, gid, pm in beam:
                rem = [c for c in range(n) if c not in order]
                ng = len(pm)
                Kmax = 3 * ng
                for c in rem:
                    ck = gid * 3 + Dsig[:, c]
                    cnt = np.bincount(ck, minlength=Kmax)
                    uk = np.flatnonzero(cnt)
                    cw = np.bincount(ck, weights=r, minlength=Kmax)[uk]
                    comp = (np.cumsum(cnt > 0, dtype=np.int32) - 1)
                    inv = comp[ck]
                    par = (uk // 3).astype(np.int64)
                    sumsq = np.bincount(par, weights=cw * cw, minlength=ng)
                    C = sumsq / (pm * pm)
                    ephi = float(np.sum(pm * L.default_phi(C)))
                    nc = cost + ephi
                    if jitter:
                        nck = nc + rng.random() * jitter
                    else:
                        nck = nc
                    cands.append((nck, nc, order + (c,), inv, cw))
            rec.counts["order_evals"] += len(cands)
            cands.sort(key=lambda t: (t[0], t[2]))
            beam = [(nc, order, inv, cw) for (nck, nc, order, inv, cw) in cands[:B]]
        if ok and beam:
            for cost, order, gid, pm in beam[:10]:
                v = fo.rphi(list(order))
                rec.counts["order_evals"] += 1
                rec.consider(v, list(order))
                if v < bestv:
                    bestv = v
                    best = list(order)
            passes += 1
            log(role, "pass", passes, "B", B, "best_so_far", repr(bestv),
                "evals", rec.counts["order_evals"])
            rec.checkpoint(extra={"beam_passes": passes})
        else:
            break
    rec.finish(extra={"beam_passes": passes, "widths": widths})


def run_sa27c(role, seed, seconds, t0_cycles=(0.03, 0.015, 0.008, 0.004, 0.002)):
    ctx = Ctx27(direct=False)
    base = ctx.base
    rng = random.Random(seed)
    rec = Recorder(role, seed, base, seconds)
    t21 = Counter(ctx.fo21, rec)
    t6 = Counter(ctx.fo6, rec)

    def ev(p):
        ctx.nevals += 1
        r21 = [x for x in p if x < 21]
        r6 = [x - 21 for x in p if x >= 21]
        return t21.rphi(r21) + t6.rphi(r6)

    rec.consider(base, list(range(27)))
    best = list(range(27))
    bestv = base
    cur = best[:]
    curv = base
    chain = 0
    steps_per_chain = 3000
    while rec.time_left() > 0:
        T0 = t0_cycles[chain % len(t0_cycles)]
        mode = chain % 4
        if mode == 0:
            cur = best[:]
            curv = bestv
        elif mode == 1:
            cur = best[:]
            for _ in range(rng.randint(1, 5)):
                apply_random_move(cur, rng, 27)
            curv = ev(cur)
            rec.consider(curv, cur)
        elif mode == 2:
            cur = list(range(27))
            rng.shuffle(cur)
            curv = ev(cur)
            rec.consider(curv, cur)
        else:
            r21 = list(range(21))
            rng.shuffle(r21)
            cur = r21 + list(range(21, 27))
            curv = ev(cur)
            rec.consider(curv, cur)
        for s in range(steps_per_chain):
            if time.time() > rec.deadline:
                break
            T = T0 * (1e-5 / T0) ** (s / steps_per_chain)
            cand = cur[:]
            apply_random_move(cand, rng, 27)
            v = ev(cand)
            rec.consider(v, cand)
            if v <= curv or rng.random() < math.exp(-(v - curv) / T):
                cur = cand
                curv = v
                if v < bestv:
                    bestv = v
                    best = cand[:]
            if (s & 63) == 0:
                rec.checkpoint()
        rec.checkpoint()
        chain += 1
    # direct C++ audit of final best
    dfo = Ctx27(direct=True)
    direct = dfo.fo.rphi(best)
    rec.checkpoint(complete=True, extra={
        "chains": chain, "composite_order_evals": ctx.nevals,
        "best_direct_n27": direct,
        "best_rel21": [x for x in best if x < 21],
        "best_rel6": [x - 21 for x in best if x >= 21],
    }, force=True)
    log(role, "DONE evals", rec.counts["order_evals"],
        "composite_order_evals", ctx.nevals, "best", repr(rec.best_val),
        "direct_n27", repr(direct), "delta", repr(rec.best_val - base))


def run_sa27d(role, seed, seconds, t0_cycles=(0.03, 0.01, 0.004)):
    ctx = Ctx27(direct=True)
    fo = ctx.fo
    base = ctx.base
    rng = random.Random(seed)
    rec = Recorder(role, seed, base, seconds)
    rec.consider(base, list(range(27)))
    best = list(range(27))
    bestv = base
    cur = best[:]
    curv = base
    chain = 0
    steps_per_chain = 600
    while rec.time_left() > 0:
        T0 = t0_cycles[chain % len(t0_cycles)]
        mode = chain % 3
        if mode == 0:
            cur = best[:]
            curv = bestv
        elif mode == 1:
            cur = best[:]
            for _ in range(rng.randint(1, 4)):
                apply_random_move(cur, rng, 27)
            curv = fo.rphi(cur)
            rec.counts["order_evals"] += 1
            rec.consider(curv, cur)
        else:
            cur = list(range(27))
            rng.shuffle(cur)
            curv = fo.rphi(cur)
            rec.counts["order_evals"] += 1
            rec.consider(curv, cur)
        for s in range(steps_per_chain):
            if time.time() > rec.deadline:
                break
            T = T0 * (1e-5 / T0) ** (s / steps_per_chain)
            cand = cur[:]
            apply_random_move(cand, rng, 27)
            v = fo.rphi(cand)
            rec.counts["order_evals"] += 1
            rec.consider(v, cand)
            if v <= curv or rng.random() < math.exp(-(v - curv) / T):
                cur = cand
                curv = v
                if v < bestv:
                    bestv = v
                    best = cand[:]
            if (s & 15) == 0:
                rec.checkpoint()
        rec.checkpoint()
        chain += 1
    rec.finish(extra={"chains": chain})


def run_ils27c(role, seed, seconds):
    ctx = Ctx27(direct=False)
    base = ctx.base
    rng = random.Random(seed)
    rec = Recorder(role, seed, base, seconds)
    t21 = Counter(ctx.fo21, rec)
    t6 = Counter(ctx.fo6, rec)

    def ev(p):
        r21 = [x for x in p if x < 21]
        r6 = [x - 21 for x in p if x >= 21]
        ctx.nevals += 1
        return t21.rphi(r21) + t6.rphi(r6)

    rec.consider(base, list(range(27)))
    best = list(range(27))
    bestv = base
    iters = 0
    descents = 0
    while rec.time_left() > 0:
        if iters % 4 == 3:
            cand = list(range(27))
            rng.shuffle(cand)
        else:
            cand = best[:]
            for _ in range(rng.randint(1, 6)):
                apply_random_move(cand, rng, 27)
        v = ev(cand)
        rec.consider(v, cand)
        while rec.time_left() > 0:
            bn = None
            bnv = v
            for i in range(26):
                for j in range(i + 1, 27):
                    q = cand[:]
                    q[i], q[j] = q[j], q[i]
                    w = ev(q)
                    rec.consider(w, q)
                    if w < bnv - 1e-13:
                        bnv = w
                        bn = q
            if bn is None:
                break
            cand = bn
            v = bnv
            descents += 1
            if v < bestv - 1e-13:
                bestv = v
                best = cand[:]
            rec.checkpoint()
        iters += 1
        rec.checkpoint()
    rec.finish(extra={"iters": iters, "descent_steps": descents,
                      "composite_order_evals": ctx.nevals})


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--role", required=True)
    ap.add_argument("--seed", type=int, required=True)
    ap.add_argument("--seconds", type=float, default=300.0)
    args = ap.parse_args()
    for d in (OUT / "states", OUT / "logs", OUT / "queue"):
        d.mkdir(parents=True, exist_ok=True)
    role = args.role
    t0 = time.time()
    if role == "sa21":
        run_sa21(role, args.seed, args.seconds)
    elif role == "sa21low":
        run_sa21low(role, args.seed, args.seconds)
    elif role == "ils21":
        run_ils21(role, args.seed, args.seconds)
    elif role == "lahc21":
        run_lahc21(role, args.seed, args.seconds)
    elif role == "evo21":
        run_evo21(role, args.seed, args.seconds)
    elif role == "beam21":
        run_beam21(role, args.seed, args.seconds)
    elif role == "sa27c":
        run_sa27c(role, args.seed, args.seconds)
    elif role == "sa27d":
        run_sa27d(role, args.seed, args.seconds)
    elif role == "ils27c":
        run_ils27c(role, args.seed, args.seconds)
    else:
        raise SystemExit("unknown role " + role)
    log(role, "wall", time.time() - t0)


if __name__ == "__main__":
    main()
