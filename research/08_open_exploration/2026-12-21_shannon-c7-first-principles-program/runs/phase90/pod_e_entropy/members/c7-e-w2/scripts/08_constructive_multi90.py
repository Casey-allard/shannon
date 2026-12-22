#!/usr/bin/env python3
"""p90-w2: constructive multi-column + deeper random-gauge structural probes
around K_ORDER (and optional peer best / start files), fresh seed block 9006xx.

Independent of the 05_search90 engine (only shares the n9 evaluator library).

Stages (counts configurable via --count3/--count4/--count5/--countstruct):
  * constructive 3-column, 4-column, 5-column replacements: pick k columns,
    set k-1 to uniformly random canonical reps (or individually feasible reps),
    set the last exactly from the residual covering reps (so every accepted
    state hits by construction).  RREF key evaluated exactly with D/trie.
    --count3/4/5 are the number of HITTING STATES EVALUATED per stage
    (failed construction attempts are additionally counted as attempts).
  * deeper structural random-gauge edits: random GL(3,7) gauge followed by
    3-entry edits, 2-row sparse rewrites, row-replace + entry edit, or two
    row replacements; RREF -> D -> trie exact float eval.
All start states must hit; D is free to change on every move.  Any state with
float R_phi <= baseline + 1e-9 (or a new best) gets a convergent Decimal80
check; any strict Decimal decrease is reported as new_best_found.
"""
from __future__ import annotations
import argparse, json, random, sys, time
from collections import Counter
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n9_lib89 as L

OUT = HERE.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
M = L.MASKS
ALL = L.ALL
N = L.N
R = L.R
REPS = L.REPS
CANON = L.CANON
VECDIG = L.VECDIG


def state_to_mat(state):
    Mx = [[0] * N for _ in range(R)]
    for j in range(N):
        d = VECDIG[state[j]]
        for i in range(R):
            Mx[i][j] = int(d[i])
    return Mx


def mat_to_state(Mx):
    out = []
    for j in range(N):
        code = 0
        p = 1
        for i in range(R):
            code += int(Mx[i][j]) % 7 * p
            p *= 7
        out.append(int(CANON[code]))
    return tuple(out)


def random_gl3(rng):
    while True:
        G = [[rng.randrange(7) for _ in range(R)] for _ in range(R)]
        det = (G[0][0] * (G[1][1] * G[2][2] - G[1][2] * G[2][1])
               - G[0][1] * (G[1][0] * G[2][2] - G[1][2] * G[2][0])
               + G[0][2] * (G[1][0] * G[2][1] - G[1][1] * G[2][0])) % 7
        if det:
            return G


def mat_mul3(G, Mx):
    return [[(G[i][0] * Mx[0][j] + G[i][1] * Mx[1][j]
              + G[i][2] * Mx[2][j]) % 7 for j in range(N)] for i in range(R)]


class Evaluator:
    def __init__(self):
        self.cache = {}
        self.D_hist = Counter()
        self.dec_base = {}
        self.base_key = None

    def base_dec(self, prec):
        if prec not in self.dec_base:
            D, wt = L.D_from_rref(self.base_key)
            self.dec_base[prec] = L.trie_decimal(D, wt, prec=prec)
        return self.dec_base[prec]

    def eval_state(self, state):
        u = 0
        for c in state:
            u |= M[int(c)]
        if u != ALL:
            return None
        key, piv = L.rref_key_from_cols(state)
        if key is None:
            return None
        v = self.cache.get(key)
        if v is None:
            D, wt = L.D_from_rref(key)
            r = L.trie_stats(D, wt)
            v = {"R_phi": r["R_phi"], "D": int(r["D_size"]), "R2": r["R2"],
                 "R_J": r["R_J"], "R_full": r["R_full"], "key": key}
            self.cache[key] = v
            self.D_hist[int(r["D_size"])] += 1
        return v


def feasible_reps(state, j):
    o = 0
    for k in range(N):
        if k != j:
            o |= M[state[k]]
    U = ALL & ~o
    if U == 0:
        return REPS
    return [v for v in REPS if (M[v] & U) == U]


def covering_reps(U):
    if U == 0:
        return REPS
    return [v for v in REPS if (M[v] & U) == U]


def load_starts(paths):
    starts = []
    for p in paths:
        try:
            d = json.loads(Path(p).read_text())
        except Exception:
            continue
        cands = []
        if isinstance(d, dict):
            for k in ("best_state", "state", "canonical_state"):
                if isinstance(d.get(k), list) and len(d[k]) == N:
                    cands.append(d[k])
            for k in ("best_key", "key", "RREF", "best_RREF"):
                if isinstance(d.get(k), list) and len(d[k]) == R:
                    cands.append([int(x) for x in L.mat_to_cols(d[k])])
        for c in cands:
            try:
                st = tuple(int(CANON[int(x)]) for x in c)
                if len(st) == N:
                    starts.append(st)
            except Exception:
                pass
    return starts


class Stats:
    def __init__(self, name, rb, rb_key):
        self.name = name
        self.rb = rb
        self.rb_key = rb_key
        self.n_prop = 0
        self.n_hit = 0
        self.n_eval = 0
        self.n_unique = 0
        self.n_below = 0
        self.n_ties = 0
        self.n_dec_checked = 0
        self.n_dec_lower = 0
        self.best = None
        self.best_key = None
        self.under = []
        self.top = []
        self.D_hist = Counter()
        self.t0 = time.time()

    def record(self, st, v, ev):
        self.n_eval += 1
        rv = v["R_phi"]
        if rv < self.rb - 1e-11:
            self.n_below += 1
            if len(self.under) < 30:
                self.under.append({"R_phi": rv, "D": v["D"],
                                   "state": [int(x) for x in st],
                                   "key": [list(r) for r in v["key"]]})
        if abs(rv - self.rb) <= 1e-12:
            self.n_ties += 1
        if rv <= self.rb + 1e-9:
            # exact Decimal80 check (convergent to ~1e-80)
            D, wt = L.D_from_rref(v["key"])
            dd = L.trie_decimal(D, wt, prec=80)
            self.n_dec_checked += 1
            if dd["R_phi"] < ev.base_dec(80)["R_phi"]:
                self.n_dec_lower += 1
                v = dict(v)
                v["decimal_lower"] = True
                v["decimal_R_phi"] = L.dec_str(dd["R_phi"], 70)
            if rv < (self.best["R_phi"] if self.best else 1e9):
                self.best = {"R_phi": rv, "D": v["D"], "R2": v["R2"],
                             "R_J": v["R_J"], "R_full": v["R_full"],
                             "state": [int(x) for x in st],
                             "key": [list(r) for r in v["key"]]}
                self.best_key = v["key"]
        self.top.append((rv, v["D"], st, v["key"]))
        self.top.sort(key=lambda x: x[0])
        self.top = self.top[:20]

    def out(self):
        return {
            "stage": self.name, "proposals": self.n_prop, "hitting_rank3": self.n_hit,
            "eval_calls": self.n_eval, "unique_new_evals": self.n_unique,
            "float_below_baseline_1e-11": self.n_below,
            "exact_ties_within_1e-12": self.n_ties,
            "decimal_near_band_checked": self.n_dec_checked,
            "decimal_near_band_strict_lower": self.n_dec_lower,
            "best": self.best,
            "under": self.under,
            "D_min": min(self.D_hist) if self.D_hist else None,
            "D_max": max(self.D_hist) if self.D_hist else None,
            "D_hist_top": self.D_hist.most_common(12),
            "seconds": round(time.time() - self.t0, 2),
        }


BASE = None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed", type=int, default=900601)
    ap.add_argument("--count3", type=int, default=20000)
    ap.add_argument("--count4", type=int, default=20000)
    ap.add_argument("--count5", type=int, default=20000)
    ap.add_argument("--countstruct", type=int, default=300000)
    ap.add_argument("--start-file", action="append", default=[])
    ap.add_argument("--out", default=str(OUT / "08_constructive_multi90.json"))
    args = ap.parse_args()
    t0 = time.time()
    rng = random.Random(args.seed)
    ev = Evaluator()
    base_state = tuple(int(x) for x in L.canon_state(L.mat_to_cols(L.K9)))
    rb = ev.eval_state(base_state)
    ev.base_key = rb["key"]
    rb_key = rb["key"]
    starts = [base_state] + load_starts(args.start_file)
    # choose lowest evaluated start as starting states
    stat_starts = []
    for st in starts:
        v = ev.eval_state(st)
        if v is not None:
            stat_starts.append((v["R_phi"], st))
    stat_starts.sort(key=lambda x: x[0])
    if stat_starts:
        base_state = stat_starts[0][1]
        rb = ev.eval_state(base_state)
        ev.base_key = rb["key"]
        ev.dec_base = {}
    all_out = {"label": "p90-w2 constructive multi-column + deeper structural probes",
               "seed": args.seed, "start_state": [int(x) for x in base_state],
               "start_R_phi": rb["R_phi"], "start_D": rb["D"],
               "start_key": [list(r) for r in rb["key"]],
               "stages": []}
    overall_best = {"R_phi": rb["R_phi"], "D": rb["D"],
                    "state": [int(x) for x in base_state],
                    "key": [list(r) for r in rb["key"]]}
    overall_dec_lower = False

    def save():
        all_out["seconds"] = round(time.time() - t0, 2)
        all_out["overall_best"] = overall_best
        all_out["overall_new_best_found"] = bool(overall_dec_lower or
                                                 overall_best["R_phi"] < rb["R_phi"] - 1e-11)
        all_out["overall_decimal_lower"] = bool(overall_dec_lower)
        p = Path(args.out)
        tmp = p.with_suffix(".tmp")
        tmp.write_text(json.dumps(all_out, indent=1))
        tmp.replace(p)

    # ---------------- constructive k-column stages ----------------
    def run_constructive(k, count):
        nonlocal overall_best, overall_dec_lower
        S = Stats(f"constructive_{k}col", rb["R_phi"], rb_key)
        attempts = 0
        evaluated = 0
        max_attempts = count * 80 + 2000
        _seen = set()
        while evaluated < count and attempts < max_attempts:
            attempts += 1
            js = rng.sample(range(N), k)
            last = js[-1]
            s = list(base_state)
            # k-1 columns: half uniformly random reps, half individually feasible
            # (from the current state; feasible check happens against fixed cols)
            for j in js[:-1]:
                if rng.random() < 0.5:
                    f = feasible_reps(tuple(s), j)
                    if f:
                        s[j] = f[rng.randrange(len(f))]
                    else:
                        s[j] = REPS[rng.randrange(len(REPS))]
                else:
                    s[j] = REPS[rng.randrange(len(REPS))]
            o = 0
            for idx in range(N):
                if idx not in js[:-1] and idx != last:
                    o |= M[s[idx]]
            o2 = o
            for j in js[:-1]:
                o2 |= M[s[j]]
            Um = ALL & ~o2
            cov = covering_reps(Um)
            if not cov:
                continue
            s[last] = cov[rng.randrange(len(cov))]
            st = tuple(s)
            v = ev.eval_state(st)
            if v is None:
                continue
            S.n_prop += 1
            evaluated += 1
            S.n_hit += 1
            key = v["key"]
            if key in _seen:
                S.record(st, v, ev)
            else:
                _seen.add(key)
                S.n_unique += 1
                S.D_hist[v["D"]] += 1
                S.record(st, v, ev)
            if v["R_phi"] < overall_best["R_phi"] - 1e-11:
                overall_best = {"R_phi": v["R_phi"], "D": v["D"],
                                "state": [int(x) for x in st],
                                "key": [list(r) for r in key]}
            if S.n_dec_lower > 0:
                overall_dec_lower = True
            if evaluated % 1000 == 0:
                save()
        S.n_attempts = attempts
        out = S.out()
        out["attempts"] = attempts
        all_out["stages"].append(out)
        print("stage", out["stage"], {kk: out[kk] for kk in
              ("proposals", "eval_calls", "unique_new_evals", "float_below_baseline_1e-11",
               "decimal_near_band_checked", "decimal_near_band_strict_lower", "D_min", "D_max", "seconds")})
        save()

    for k, cnt in ((3, args.count3), (4, args.count4), (5, args.count5)):
        if cnt > 0:
            run_constructive(k, cnt)

    # ---------------- deeper structural random-gauge stage ----------------
    if args.countstruct > 0:
        S = Stats("deeper_structural_gauge", rb["R_phi"], rb_key)
        seen = set()
        for it in range(args.countstruct):
            S.n_prop += 1
            Mx = state_to_mat(base_state)
            G = random_gl3(rng)
            Mg = mat_mul3(G, Mx)
            typ = rng.randrange(4)
            if typ == 0:
                for _ in range(3):
                    i = rng.randrange(R); j = rng.randrange(N)
                    Mg[i][j] = (Mg[i][j] + rng.randrange(1, 7)) % 7
            elif typ == 1:
                for _ in rng.sample(range(R), 2):
                    w = rng.choice((1, 2, 2, 3, 3, 4, 5, 6))
                    for j in rng.sample(range(N), w):
                        Mg[_][j] = (Mg[_][j] + rng.randrange(1, 7)) % 7
            elif typ == 2:
                i = rng.randrange(R)
                w = rng.choice((1, 2, 2, 3, 3, 4, 5, 6, 9))
                row = [0] * N
                for j in rng.sample(range(N), w):
                    row[j] = rng.randrange(1, 7)
                Mg[i] = row
                i2 = rng.randrange(R); j2 = rng.randrange(N)
                Mg[i2][j2] = (Mg[i2][j2] + rng.randrange(1, 7)) % 7
            else:
                for _ in rng.sample(range(R), 2):
                    r = rng.random()
                    if r < 0.5:
                        w = rng.choice((1, 2, 2, 3, 4, 5, 6))
                        row = [0] * N
                        for j in rng.sample(range(N), w):
                            row[j] = rng.randrange(1, 7)
                        Mg[_] = row
                    else:
                        Mg[_] = [rng.randrange(7) for _ in range(N)]
            st = mat_to_state(Mg)
            key, piv = L.rref_key_from_cols(st)
            if key is None:
                continue
            v = ev.eval_state(st)
            if v is None:
                continue
            S.n_hit += 1
            if key not in seen:
                seen.add(key)
                S.n_unique += 1
                S.D_hist[v["D"]] += 1
            S.record(st, v, ev)
            if v["R_phi"] < overall_best["R_phi"] - 1e-11:
                overall_best = {"R_phi": v["R_phi"], "D": v["D"],
                                "state": [int(x) for x in st],
                                "key": [list(r) for r in key]}
            if S.n_dec_lower > 0:
                overall_dec_lower = True
            if it % 2000 == 1999:
                save()
        out = S.out()
        all_out["stages"].append(out)
        print("stage", out["stage"], {kk: out[kk] for kk in
              ("proposals", "eval_calls", "unique_new_evals", "float_below_baseline_1e-11",
               "decimal_near_band_checked", "decimal_near_band_strict_lower", "D_min", "D_max", "seconds")})
        save()

    all_out["D_hist_all"] = ev.D_hist.most_common(30)
    all_out["total_unique_keys_evaluated"] = len(ev.cache)
    save()
    print("overall_new_best_found:", all_out["overall_new_best_found"],
          "seconds:", all_out["seconds"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
