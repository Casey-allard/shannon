#!/usr/bin/env python3
"""p86-w2: fresh-seed multi-strategy search on n12 K12 D153 (rank4,hitting).

State = sign-quotiented ordered 12-tuple of projective columns in F7^4
(sign flip of a column is an exact symmetry: masks[v]==masks[-v] and trie
metrics are unchanged).  Every accepted state is rank4 and hitting
(bad 0 / 2400).  Moves:
  * feasible single-column replacement (uniform over all canonical hitting
    replacements of one column),
  * feasible 2/3/4-column replacement (k-1 random columns + last column
    chosen from the exact covering set of the residual uncovered words),
  * column order moves (swap / insertion / reversal),
  * random-gauge raw-matrix perturbations (gauge invariance checked in tools).
"""
from __future__ import annotations
import argparse
import json
import math
import random
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n12_lib as L

OUT = HERE.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)

BASE = list(L.canon_state(L.baseline_cols()))
rb = L.eval_cols(BASE)
RB = rb["R_phi"]
CACHE = {rb["key"]: (RB, rb["D_size"], rb["R2"], rb["R_J"], rb["R_full"])}


def eig(state):
    key, piv = L.rref_key_from_cols(state)
    if key is None:
        return None, None
    v = CACHE.get(key)
    if v is None:
        D, wt = L.D_from_rref(key)
        r = L.trie_stats(D, wt)
        v = (r["R_phi"], r["D_size"], r["R2"], r["R_J"], r["R_full"])
        CACHE[key] = v
    return key, v


def ev_full(state):
    r = L.eval_cols(state)
    return r


def m_single(state, rng):
    j = rng.randrange(12)
    f = L.feasible_reps(state, j)
    cur = state[j]
    f = [v for v in f if v != cur]
    if not f:
        return None
    s = list(state)
    s[j] = rng.choice(f)
    return tuple(s)


def m_multi(state, rng, k=2):
    js = rng.sample(range(12), k)
    last = js[-1]
    s = list(state)
    newmask = 0
    for j in js[:-1]:
        v = L.REPS[rng.randrange(len(L.REPS))]
        s[j] = v
        newmask |= L.MASKS[v]
    u = newmask
    for j in range(12):
        if j not in js[:-1]:
            u |= L.MASKS[state[j]]
    U = L.ALL & ~u
    cov = L.covering_reps(U)
    if not cov:
        return None
    cov = [v for v in cov if v != state[last]]
    if not cov:
        return None
    v = rng.choice(cov)
    s[last] = v
    return tuple(s)


def m_order(state, rng):
    s = list(state)
    typ = rng.randrange(3)
    i, j = rng.sample(range(12), 2)
    if i > j:
        i, j = j, i
    if typ == 0:
        s[i], s[j] = s[j], s[i]
    elif typ == 1:
        x = s.pop(j)
        s.insert(i, x)
    else:
        s[i:j + 1] = reversed(s[i:j + 1])
    return tuple(s)


def m_kick(state, rng, k=3, wide=False):
    s = state
    for _ in range(k):
        if wide and rng.random() < 0.45:
            t = m_multi(s, rng, rng.choice((2, 2, 3, 4)))
        else:
            t = m_single(s, rng)
        if t is not None:
            s = t
    return s


def m_mix(state, rng, wide=False):
    r = rng.random()
    if r < 0.62:
        return m_single(state, rng) or m_order(state, rng)
    if r < 0.84:
        return m_multi(state, rng, 2) or m_single(state, rng)
    if r < 0.94:
        return m_multi(state, rng, rng.choice((3, 4))) or m_single(state, rng)
    return m_order(state, rng)


class Archive:
    def __init__(self, cap=80):
        self.cap = cap
        self.items = []  # (Rphi, keystr, state, metrics)
        self.keys = set()

    def add(self, state, key, v):
        ks = repr(key)
        if ks in self.keys:
            return
        self.keys.add(ks)
        self.items.append((v[0], ks, state, key, v))
        self.items.sort(key=lambda x: x[0])
        if len(self.items) > self.cap:
            drop = self.items.pop()
            self.keys.discard(drop[1])

    def best_rphi(self):
        return self.items[0][0] if self.items else 1e9

    def to_json(self):
        out = []
        for R, ks, state, key, v in self.items[:30]:
            out.append({"R_phi": R, "D": v[1], "R2": v[2], "R_J": v[3],
                        "R_full": v[4], "state": list(state),
                        "key": [list(row) for row in key]})
        return out


def run_sa(args):
    rng = random.Random(args.seed)
    arch = Archive()
    t0 = time.time()
    end = t0 + args.seconds
    npr = 0
    nev = 0
    nacc = 0
    nrej_hit = 0
    best = RB
    best_state = tuple(BASE)
    cur = tuple(BASE)
    curR = RB
    # a few random feasible kicks to start if requested
    if args.start_kick:
        for _ in range(args.start_kick):
            t = m_kick(cur, rng, 2, wide=args.wide)
            cur = t
        _, v = eig(cur)
        if v is not None:
            curR = v[0]
    T0 = args.T0
    T1 = args.T1
    while time.time() < end:
        frac = min(1.0, (time.time() - t0) / args.seconds)
        T = T0 * (T1 / T0) ** frac
        if args.wide:
            prop = m_mix(cur, rng, wide=True)
        else:
            prop = m_single(cur, rng) if rng.random() < 0.85 else m_order(cur, rng)
        npr += 1
        if prop is None:
            continue
        key, v = eig(prop)
        if key is None or v is None:
            nrej_hit += 1
            continue
        nev += 1
        R = v[0]
        if R < best - 1e-12:
            best = R
            best_state = prop
        if R < RB + 1e-6 or R < best + 0.05:
            arch.add(prop, key, v)
        if R <= curR or rng.random() < math.exp(-(R - curR) / max(T, 1e-9)):
            cur = prop
            curR = R
            nacc += 1
        # periodic restart from an elite
        if args.restart and npr % args.restart == 0 and arch.items:
            k = min(len(arch.items) - 1, int(rng.expovariate(1.0) * 3))
            cur = arch.items[k][2]
            curR = arch.items[k][0]
    return summary(args, arch, t0, npr, nev, nacc, nrej_hit, best, best_state)


def run_ils(args):
    rng = random.Random(args.seed)
    arch = Archive()
    t0 = time.time()
    end = t0 + args.seconds
    npr = nev = nacc = 0
    best = RB
    best_state = tuple(BASE)
    cur = tuple(BASE)
    curR = RB
    while time.time() < end:
        # local descent: first-improvement over sampled feasible single moves
        improved = False
        for _ in range(args.samples):
            if time.time() >= end:
                break
            prop = m_single(cur, rng) if rng.random() < 0.8 else m_mix(cur, rng, wide=True)
            npr += 1
            if prop is None:
                continue
            key, v = eig(prop)
            if key is None:
                continue
            nev += 1
            if v[0] < curR - 1e-12:
                cur = prop
                curR = v[0]
                improved = True
                nacc += 1
                if curR < best - 1e-12:
                    best = curR
                    best_state = cur
                break
            if v[0] < best + 0.04:
                arch.add(prop, key, v)
        if not improved:
            # kick from best (or cur)
            base = best_state if rng.random() < 0.7 else cur
            k = rng.choice((2, 2, 3, 4, 5))
            cur = m_kick(base, rng, k, wide=args.wide)
            key, v = eig(cur)
            nev += 1
            if key is not None:
                curR = v[0]
                if v[0] < best - 1e-12:
                    best = v[0]
                    best_state = cur
                if v[0] < best + 0.05:
                    arch.add(cur, key, v)
            else:
                cur = tuple(BASE)
                curR = RB
    return summary(args, arch, t0, npr, nev, nacc, 0, best, best_state)


def run_evo(args):
    rng = random.Random(args.seed)
    arch = Archive()
    t0 = time.time()
    end = t0 + args.seconds
    npr = nev = nacc = 0
    pop = [(RB, tuple(BASE), rb["key"])]
    # seed population with random feasible walk states
    for _ in range(args.popsize - 1):
        s = tuple(BASE)
        for _ in range(rng.randint(2, 6)):
            t = m_mix(s, rng, wide=True)
            if t is not None:
                s = t
        key, v = eig(s)
        nev += 1
        if key is not None:
            pop.append((v[0], s, key))
    pop.sort(key=lambda x: x[0])
    pop = pop[:args.popsize]
    best = pop[0][0]
    best_state = pop[0][1]
    while time.time() < end:
        # selection: tournament from population
        cand = sorted(rng.sample(pop, min(3, len(pop))), key=lambda x: x[0])
        parent = cand[0]
        # offspring: mutated walk
        s = parent[1]
        k = rng.choice((1, 1, 2, 3, 4))
        if args.wide:
            for _ in range(k):
                t = m_mix(s, rng, wide=True)
                if t is not None:
                    s = t
        else:
            for _ in range(k):
                t = m_single(s, rng) or m_mix(s, rng)
                if t is not None:
                    s = t
        npr += 1
        key, v = eig(s)
        if key is None:
            continue
        nev += 1
        R = v[0]
        if R < best - 1e-12:
            best = R
            best_state = s
            nacc += 1
        if R < RB + 0.04 or R < best + 0.03:
            arch.add(s, key, v)
        # replacement: insert if better than worst or with diversity
        if R < pop[-1][0] or rng.random() < 0.15:
            pop.append((R, s, key))
            pop.sort(key=lambda x: x[0])
            # dedupe by key
            seen = set()
            newpop = []
            for item in pop:
                if item[2] in seen:
                    continue
                seen.add(item[2])
                newpop.append(item)
                if len(newpop) >= args.popsize:
                    break
            pop = newpop
    return summary(args, arch, t0, npr, nev, nacc, 0, best, best_state)


def run_order(args):
    rng = random.Random(args.seed)
    arch = Archive()
    t0 = time.time()
    end = t0 + args.seconds
    npr = nev = nacc = 0
    cur = tuple(BASE)
    curR = RB
    best = RB
    best_state = tuple(BASE)
    # optional start from archive candidates if given
    while time.time() < end:
        prop = m_order(cur, rng)
        npr += 1
        key, v = eig(prop)
        if key is None:
            continue
        nev += 1
        R = v[0]
        if R < best - 1e-12:
            best = R
            best_state = prop
        if R < RB + 0.02 or R < best + 0.05:
            arch.add(prop, key, v)
        if R < curR - 1e-12 or rng.random() < 0.05:
            cur = prop
            curR = R
            nacc += 1
    return summary(args, arch, t0, npr, nev, nacc, 0, best, best_state)


def summary(args, arch, t0, npr, nev, nacc, nrej, best, best_state):
    elapsed = time.time() - t0
    out = {
        "strategy": args.strategy, "seed": args.seed, "seconds": round(elapsed, 2),
        "wide": bool(args.wide), "T0": args.T0, "T1": args.T1,
        "proposals": npr, "exact_evals": nev, "accepted": nacc,
        "rejected": nrej, "unique_cache": len(CACHE),
        "baseline_R_phi": RB, "best_R_phi": best,
        "best_state": list(best_state),
        "archive": arch.to_json(),
    }
    # full metrics + decimal on best if below (or within float noise of) baseline
    if best < RB - 1e-11:
        r = ev_full(best_state)
        D, wt = L.D_from_rref(r["key"])
        dec = L.trie_decimal(D, wt, prec=100)
        db = L.trie_decimal(*L.D_from_rref(rb["key"]), prec=100)
        out["candidate_full"] = {
            "RREF": [list(row) for row in r["key"]],
            "cols": list(best_state),
            "float": {k: float(r[k]) for k in
                      ("R_phi", "R2", "R_J", "R_full", "D_size")},
            "decimal_R_phi": L.dec_str(dec["R_phi"], 100),
            "decimal_R2": L.dec_str(dec["R2"], 100),
            "decimal_R_J": L.dec_str(dec["R_J"], 100),
            "decimal_R_full": L.dec_str(dec["R_full"], 100),
            "strict_decimal_improvement": bool(
                dec["R_phi"] < db["R_phi"]),
            "decimal_delta": str(dec["R_phi"] - db["R_phi"]),
        }
    p = OUT / f"03_search_{args.tag}.json"
    p.write_text(json.dumps(out, indent=1))
    print(json.dumps({k: out[k] for k in
                      ("strategy", "seed", "seconds", "proposals",
                       "exact_evals", "accepted", "unique_cache",
                       "baseline_R_phi", "best_R_phi")}, indent=1))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--strategy", default="sa",
                    choices=["sa", "ils", "evo", "order"])
    ap.add_argument("--seed", type=int, default=860101)
    ap.add_argument("--seconds", type=float, default=45.0)
    ap.add_argument("--tag", default="w")
    ap.add_argument("--T0", type=float, default=0.015)
    ap.add_argument("--T1", type=float, default=0.0003)
    ap.add_argument("--samples", type=int, default=60)
    ap.add_argument("--popsize", type=int, default=12)
    ap.add_argument("--restart", type=int, default=0)
    ap.add_argument("--start_kick", type=int, default=0)
    ap.add_argument("--wide", action="store_true")
    args = ap.parse_args()
    if args.strategy == "sa":
        run_sa(args)
    elif args.strategy == "ils":
        run_ils(args)
    elif args.strategy == "evo":
        run_evo(args)
    elif args.strategy == "order":
        run_order(args)


if __name__ == "__main__":
    main()
