#!/usr/bin/env python3
"""05_search.py -- multi-strategy independent order search for n21 D7721.

Strategies: ls (multistart first-improvement local search), ils, sa, evo,
subset (exact random k-coordinate-subset reordering).  All use the C++ ternary
evaluator; values compared with tolerance 1e-9 (float summation noise ~1e-12).
Any candidate with value < baseline-1e-9 is appended to outputs/search/candidates.jsonl.
"""
from __future__ import annotations
import argparse, json, math, os, random, sys, time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
SDIR = OUT / "search"
SDIR.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(HERE))
import n21_lib as L
import ordereval as OE

K21 = np.array([
[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,2],
[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],
[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,1,0,0,0,0,5],
[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],
[0,0,0,0,1,0,0,0,0,5,0,0,4,0,0,5,6,1,0,0,0],
[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,2,0,0,0,0,0],
[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]], dtype=np.int64)
N = 21
TOL_TIE = 1e-11
TOL_IMP = 1e-9


def get_model():
    D, wt = L.buildD(K21)
    fe = OE.FastEval(D, wt)
    base = fe(list(range(N)))
    return fe, base


def canon(order, depth):
    return tuple(order[:depth]) + tuple(sorted(order[depth:]))


# move generators -----------------------------------------------------------
def gen_single_moves(n=N):
    mv = []
    for i in range(n):
        for j in range(i + 1, n):
            mv.append(("sw", i, j))
    for i in range(n):
        for j in range(n):
            if i != j:
                mv.append(("in", i, j))
    for i in range(n):
        for j in range(i + 2, n):
            mv.append(("rv", i, j))
    return mv


SINGLE = gen_single_moves()


def apply_move(o, m):
    typ, i, j = m
    if typ == "sw":
        o[i], o[j] = o[j], o[i]
    elif typ == "in":
        x = o.pop(i)
        o.insert(j, x)
    elif typ == "rv":
        o[i:j + 1] = o[i:j + 1][::-1]


def apply_move_copy(o, m):
    typ, i, j = m
    if typ == "sw":
        o[i], o[j] = o[j], o[i]
    elif typ == "in":
        x = o.pop(i)
        o.insert(j, x)
    elif typ == "rv":
        o[i:j + 1] = o[i:j + 1][::-1]


def eval_order(fe, order, depth=False):
    if depth:
        v, d = fe.eval_depth(order)
        return v, d
    return fe(order)


def random_move(rng, n=N):
    k = rng.randint(0, 5)
    if k in (0, 1):
        i, j = rng.sample(range(n), 2)
        return ("sw", i, j)
    if k == 2:
        i = rng.randrange(n)
        j = rng.randrange(n - 1)
        if j >= i:
            j += 1
        return ("in", i, j)
    if k == 3:
        i, j = sorted(rng.sample(range(n), 2))
        if j - i < 2:
            j = min(n - 1, i + 2)
        return ("rv", i, j)
    if k == 4:
        i, j, kk = sorted(rng.sample(range(n), 3))
        return ("cy", i, j, kk)
    i = rng.randrange(n - 2)
    j = rng.randrange(i + 1, n - 1)
    kk = rng.randrange(j + 1, n)
    return ("bt", i, j + 1, kk + 1)


def apply_rand_move(o, m):
    typ = m[0]
    if typ == "sw":
        i, j = m[1], m[2]
        o[i], o[j] = o[j], o[i]
    elif typ == "in":
        i, j = m[1], m[2]
        x = o.pop(i)
        o.insert(j, x)
    elif typ == "rv":
        i, j = m[1], m[2]
        o[i:j + 1] = o[i:j + 1][::-1]
    elif typ == "cy":
        i, j, kk = m[1], m[2], m[3]
        o[i], o[j], o[kk] = o[j], o[kk], o[i]
    elif typ == "bt":
        i, j, kk = m[1], m[2], m[3]
        o[i:kk] = o[j:kk] + o[i:j]


class Engine:
    def __init__(self, role, seed, seconds):
        self.role = role
        self.seed = int(seed)
        self.rng = random.Random(seed)
        self.fe, self.base = get_model()
        self.start = time.time()
        self.deadline = self.start + float(seconds)
        self.evals = 0
        self.local_opts = []
        self.n_improve = 0
        self.best = (0.0, list(range(N)), 21)
        self.logf = open(SDIR / f"{role}_{seed}.jsonl", "a")
        self.nonzero_ties = 0

    def remaining(self):
        return self.deadline - time.time()

    def ev(self, o, want_depth=False):
        self.evals += 1
        if want_depth:
            v, d = self.fe.eval_depth(o)
            return v, d
        return self.fe(o)

    def note_local(self, v, o, d, tag, extra=None):
        delta = v - self.base
        rec = {"k": "local", "tag": tag, "value": float(v), "delta": float(delta),
               "depth": int(d), "order": [int(x) for x in o], "evals": self.evals,
               "t": round(time.time() - self.start, 2)}
        if extra:
            rec.update(extra)
        self.logf.write(json.dumps(rec) + "\n")
        self.logf.flush()
        self.local_opts.append((delta, tuple(o)))
        if delta < -TOL_IMP:
            self.n_improve += 1
            with open(SDIR / "candidates.jsonl", "a") as f:
                f.write(json.dumps({"role": self.role, "seed": self.seed, "tag": tag,
                                    "value": float(v), "delta": float(delta),
                                    "order": [int(x) for x in o],
                                    "evals": self.evals, "ts": time.time()}) + "\n")
        if delta < self.best[0]:
            self.best = (delta, list(o), d)

    def local_descent(self, o, move_set=None, tag=None, plateau_steps=0):
        """First-improvement descent over single moves. Returns (v, o, depth)."""
        if move_set is None:
            move_set = SINGLE
        # evaluate current
        v, d = self.ev(o, want_depth=True)
        while self.remaining() > 0:
            improved = False
            # shuffle move order for first-improvement diversity
            ml = list(move_set)
            self.rng.shuffle(ml)
            for m in ml:
                if self.remaining() <= 0:
                    break
                oo = list(o)
                apply_move(oo, m)
                vv, dd = self.ev(oo, want_depth=True)
                if vv < v - 1e-13:
                    o, v, d = oo, vv, dd
                    improved = True
                    break
            if not improved:
                break
        # plateau walk: sample ties that change canonical state
        if plateau_steps > 0:
            seen = {canon(o, d)}
            for _ in range(plateau_steps):
                if self.remaining() <= 0:
                    break
                found = False
                ml = list(move_set)
                self.rng.shuffle(ml)
                for m in ml[:120]:
                    oo = list(o)
                    apply_move(oo, m)
                    vv, dd = self.ev(oo, want_depth=True)
                    cc = canon(oo, dd)
                    if abs(vv - v) <= TOL_TIE and cc not in seen:
                        seen.add(cc)
                        o, v, d = oo, vv, dd
                        found = True
                        break
                if not found:
                    break
            # try descend again from plateau endpoint
            while self.remaining() > 0:
                improved = False
                ml = list(move_set)
                self.rng.shuffle(ml)
                for m in ml:
                    oo = list(o)
                    apply_move(oo, m)
                    vv, dd = self.ev(oo, want_depth=True)
                    if vv < v - 1e-13:
                        o, v, d = oo, vv, dd
                        improved = True
                        break
                if not improved:
                    break
        if tag:
            self.note_local(v, o, d, tag)
        return v, o, d

    def close(self):
        rec = {"role": self.role, "seed": self.seed, "evals": self.evals,
               "n_local_opts": len(self.local_opts),
               "n_distinct_local_vals": len(set(round(x[0], 10) for x in self.local_opts)),
               "n_improve": self.n_improve,
               "best_delta": float(self.best[0]), "best_value": float(self.base + self.best[0]),
               "best_order": self.best[1], "best_depth": self.best[2],
               "elapsed": round(time.time() - self.start, 2)}
        with open(SDIR / f"{self.role}_{self.seed}_summary.json", "w") as f:
            json.dump(rec, f, indent=1)
        self.logf.close()
        return rec


# strategies -----------------------------------------------------------------
def strat_ls(e: Engine):
    """Multistart local descent with mixture of random and near-identity starts."""
    k = 0
    while e.remaining() > 0:
        k += 1
        mode = e.rng.random()
        if mode < 0.45:
            o = list(range(N)); e.rng.shuffle(o)
        elif mode < 0.75:
            # mild perturbation of identity / current best
            src = list(e.best[1]) if e.rng.random() < 0.5 else list(range(N))
            o = src[:]
            for _ in range(e.rng.randint(1, 6)):
                apply_rand_move(o, random_move(e.rng))
        else:
            # stronger perturbation
            src = list(e.best[1]) if e.rng.random() < 0.7 else list(range(N))
            o = src[:]
            for _ in range(e.rng.randint(4, 14)):
                apply_rand_move(o, random_move(e.rng))
        e.local_descent(o, tag=f"ls{k}", plateau_steps=e.rng.choice([0, 0, 3, 8]))
        # occasionally explore plateau from identity
        if k % 7 == 0 and e.remaining() > 0:
            e.local_descent(list(range(N)), tag=f"ls_plateau{k}",
                            plateau_steps=e.rng.randint(5, 30))
    return e.close()


def strat_ils(e: Engine):
    k = 0
    archive = [list(range(N))]
    while e.remaining() > 0:
        k += 1
        if k == 1:
            o = list(range(N))
            v, o, d = e.local_descent(o, tag="ils_base", plateau_steps=10)
            archive.append(list(o))
            continue
        if e.rng.random() < 0.55:
            src = list(archive[e.rng.randrange(len(archive))])
        elif e.rng.random() < 0.7:
            src = list(e.best[1])
        else:
            src = list(range(N)); e.rng.shuffle(src)
        o = src[:]
        nk = e.rng.randint(2, 10)
        for _ in range(nk):
            apply_rand_move(o, random_move(e.rng))
        v, o, d = e.local_descent(o, tag=f"ils{k}", plateau_steps=e.rng.choice([0, 0, 2, 5]))
        cc = tuple(o)
        if cc not in archive:
            archive.append(list(o))
            if len(archive) > 80:
                archive.pop(1)
    return e.close()


def strat_sa(e: Engine):
    import math as _m
    k = 0
    base_order = list(range(N))
    while e.remaining() > 0:
        k += 1
        if e.rng.random() < 0.35:
            o = list(range(N)); e.rng.shuffle(o)
        elif e.rng.random() < 0.7:
            o = list(e.best[1])
        else:
            o = base_order[:]
        v = e.ev(o)
        T0 = e.rng.choice([0.02, 0.05, 0.1, 0.2])
        nsteps = e.rng.choice([4000, 8000, 15000])
        for step in range(nsteps):
            if (step & 63) == 0 and e.remaining() <= 0:
                break
            T = T0 * (0.0005 / T0) ** (step / nsteps)
            oo = list(o)
            apply_rand_move(oo, random_move(e.rng))
            vv = e.ev(oo)
            dlt = vv - v
            if dlt <= 0 or e.rng.random() < _m.exp(-dlt / max(T, 1e-12)):
                o, v = oo, vv
                if v < e.best[0] + e.base:
                    # track candidate but only log local at end
                    pass
        if v - e.base < e.best[0]:
            e.best = (v - e.base, list(o), 21)
        e.note_local(v, o, 21, f"sa{k}")
    return e.close()


def strat_evo(e: Engine):
    popsize = 48
    pop = []
    for _ in range(popsize):
        o = list(range(N)); e.rng.shuffle(o)
        v = e.ev(o)
        pop.append((v, o))
    pop.sort(key=lambda x: x[0])
    gen = 0
    while e.remaining() > 0:
        gen += 1
        newpop = []
        # elitism: local polish top 4 every few gens
        if gen % 3 == 0:
            for idx in range(min(4, len(pop))):
                v, o = pop[idx]
                v2, o2, d = e.local_descent(list(o), tag=f"evo_g{gen}_p{idx}", plateau_steps=0)
                newpop.append((v2, o2))
        while len(newpop) < popsize:
            if e.rng.random() < 0.12:
                o = list(range(N)); e.rng.shuffle(o)
                v = e.ev(o)
                newpop.append((v, o)); continue
            # tournament
            p1 = min(e.rng.sample(pop, 4), key=lambda x: x[0])[1]
            p2 = min(e.rng.sample(pop, 4), key=lambda x: x[0])[1]
            # order crossover
            a, b = sorted(e.rng.sample(range(N + 1), 2))
            if e.rng.random() < 0.5 and b - a >= 1:
                child = [None] * N
                child[a:b] = p1[a:b]
                fill = [x for x in p2 if x not in set(child[a:b])]
                it = iter(fill)
                for i in range(N):
                    if child[i] is None:
                        child[i] = next(it)
                o = child
            else:
                o = list(p1)
                # position-based: copy random positions from p2
                pos = e.rng.sample(range(N), e.rng.randint(2, 10))
                vals = [p2[i] for i in pos]
                # insert values in p2 order into those slots
                vv = [x for x in p2 if x in set(vals)]
                for i, val in zip(pos, vv):
                    o[i] = val
                # repair duplicates by swapping from p1? simple fallback: p1
                if len(set(o)) != N:
                    o = list(p1)
            # mutation
            nm = e.rng.choice([0, 1, 1, 1, 2, 3])
            for _ in range(nm):
                apply_rand_move(o, random_move(e.rng))
            v = e.ev(o)
            newpop.append((v, o))
        newpop.sort(key=lambda x: x[0])
        pop = newpop[:popsize]
        if gen % 5 == 0 and pop[0][0] - e.base < e.best[0]:
            e.best = (pop[0][0] - e.base, list(pop[0][1]), 21)
        if gen % 10 == 0:
            e.note_local(pop[0][0], pop[0][1], 21, f"evo_gen{gen}",
                         extra={"pop_min": float(pop[0][0]), "pop_max": float(pop[-1][0])})
    return e.close()


def strat_subset(e: Engine, k=5, eq=False):
    import itertools
    cnt = 0
    # start from identity and best; repeatedly optimize random k-coordinate subsets
    cur = list(range(N))
    v = e.ev(cur)
    best_o = cur[:]
    while e.remaining() > 0:
        cnt += 1
        kk = k if not eq else e.rng.choice([4, 5, 6])
        pos = sorted(e.rng.sample(range(N), kk))
        # choose subset of positions; optimize assignment of their current values
        vals = [cur[p] for p in pos]
        bestv = None
        bestperm = None
        for perm in itertools.permutations(vals):
            if (kk & 1) == 0 and perm > perm[::-1]:
                # symmetry of phase? no, don't prune
                pass
            oo = cur[:]
            for p, val in zip(pos, perm):
                oo[p] = val
            if list(perm) == vals:
                vv = v
            else:
                vv = e.ev(oo)
            if bestv is None or vv < bestv - 1e-13:
                bestv = vv; bestperm = list(perm); bestoo = oo
        if bestv < v - 1e-13:
            cur = bestoo; v = bestv
            # log occasional improvements in state
            if v - e.base < e.best[0]:
                e.best = (v - e.base, list(cur), 21)
        # occasionally restart from random/identity/best
        if cnt % 25 == 0:
            r = e.rng.random()
            if r < 0.4:
                cur = list(range(N)); e.rng.shuffle(cur)
            elif r < 0.7:
                cur = list(range(N))
            else:
                cur = list(e.best[1])
            v = e.ev(cur)
    e.note_local(v, cur, 21, f"subset_k{k}")
    return e.close()


def strat_depth_ls(e: Engine):
    """Exhaustive variable-neighbourhood descent over prefix permutations:
    repeatedly try all permutations of a random window of k coords inside the
    order (k=4,5) exhaustively; accept best. Starts from random/identity."""
    import itertools
    cnt = 0
    cur = list(range(N))
    v = e.ev(cur)
    while e.remaining() > 0:
        cnt += 1
        src = e.rng.random()
        if cnt % 20 == 0:
            if src < 0.4:
                cur = list(range(N))
            elif src < 0.7:
                cur = list(e.best[1])
            else:
                cur = list(range(N)); e.rng.shuffle(cur)
            v = e.ev(cur)
        kk = e.rng.choice([4, 5])
        pos = sorted(e.rng.sample(range(min(N, 16)), kk))
        vals = [cur[p] for p in pos]
        bestv = v; bestoo = cur
        for perm in itertools.permutations(vals):
            oo = cur[:]
            for p, val in zip(pos, perm):
                oo[p] = val
            if oo == cur:
                continue
            vv = e.ev(oo)
            if vv < bestv - 1e-13:
                bestv = vv; bestoo = oo
        if bestv < v - 1e-13:
            cur = bestoo; v = bestv
            if v - e.base < e.best[0]:
                e.best = (v - e.base, list(cur), 21)
    e.note_local(v, cur, 21, "depth_ls")
    return e.close()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--role", default="ls")
    ap.add_argument("--strategy", default="ls")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--seconds", type=float, default=60.0)
    ap.add_argument("--k", type=int, default=5)
    args = ap.parse_args()
    e = Engine(args.role, args.seed, args.seconds)
    strategies = {"ls": strat_ls, "ils": strat_ils, "sa": strat_sa, "evo": strat_evo,
                  "subset": strat_subset, "depth": strat_depth_ls}
    st = strategies[args.strategy]
    if args.strategy == "subset":
        rec = st(e, k=args.k)
    else:
        rec = st(e)
    print(json.dumps({k: rec[k] for k in ("role", "seed", "evals", "n_local_opts",
                                         "n_distinct_local_vals", "n_improve",
                                         "best_delta", "best_value", "best_depth", "elapsed")}),
          flush=True)


if __name__ == "__main__":
    main()
