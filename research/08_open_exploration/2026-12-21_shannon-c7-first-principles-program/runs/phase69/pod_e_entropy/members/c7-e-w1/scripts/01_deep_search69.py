#!/usr/bin/env python3
"""Phase 69 w1: deep multi-start anneal/evolution around the n15 D563 record.

Starts from the Phase 67 final n15 rank-5 record R_phi = 0.6874849560509868
(canonical identity RREF rows from PHASE69_BRIEF, plus its raw search
representation/order) and seeks R_phi below 0.68748495605098631939...
or <= 0.  Reuses exact evaluators n15eval/fast15 from phase67 w1.

Global state = (canonical RREF key K <= F7^15, rank 5, hitting; coordinate order).
Moves:
  * key: single-entry RREF edits, multi-entry edits (k=2..8), WIDE edits
    (k=10..30), column shears, multi-shears, block shears (one source into
    2..6 target columns), column swaps, sparse row additions, row replacements,
    multi-row replacements, crossover (incl. wide row-table crossover over an
    archive parent pool including phase67 plateau keys), random-repair /
    kicked-repair / wide-kick-repair (greedy bad-count hillclimb via masks).
  * order: swap / insertion / segment reversal / block rotation / segment
    shuffle / full random permutation, SA + all-swap polish.
Deterministic polish on the baseline: ALL single-entry edits (450),
ALL column shears (1260), ALL column swaps (105).
Exact evaluator: fast15 (validated against phase65 n15eval to ~1e-15).
Checkpoint/resume, archive of top candidates, per-move counts.
"""
from __future__ import annotations
import argparse, json, math, os, sys, time
from collections import defaultdict
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n15eval as E
import fast15 as F

OUT = HERE.parent / "outputs"
OUT.mkdir(exist_ok=True)
RUNS = HERE.parents[4]
P67_OUT = RUNS / "phase67" / "pod_e_entropy" / "members" / "c7-e-w1" / "outputs"

# Phase 69 baseline: the Phase 67 final n15 D563 rank-5 record, canonical
# identity-order RREF over F7 (PHASE69_BRIEF / PHASE67_SYNTHESIS).
K15_D563 = [
    [1, 0, 0, 3, 4, 0, 0, 1, 0, 0, 2, 0, 1, 0, 0],
    [0, 1, 0, 2, 0, 0, 0, 3, 0, 0, 0, 0, 6, 0, 3],
    [0, 0, 1, 0, 0, 0, 2, 0, 0, 0, 0, 5, 0, 3, 0],
    [0, 0, 0, 0, 0, 1, 0, 0, 5, 0, 5, 3, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 5, 0, 3],
]
# raw phase67 search representation (non-identity coordinate order)
K15_D563_RAW = [
    [1, 0, 3, 0, 4, 0, 1, 0, 2, 1, 0, 0, 0, 0, 0],
    [0, 1, 2, 0, 0, 0, 3, 0, 0, 1, 0, 0, 0, 0, 6],
    [0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 2, 0, 5, 3, 0],
    [0, 0, 0, 0, 0, 1, 0, 0, 0, 4, 0, 0, 0, 0, 5],
    [0, 0, 0, 0, 0, 0, 0, 1, 5, 0, 0, 5, 3, 0, 0],
]
ORDER_PI = [0, 1, 3, 2, 4, 7, 10, 6, 11, 14, 8, 12, 9, 13, 5]

K15 = [[1,0,0,3,0,0,3,6,0,1,0,4,0,2,5],
       [0,1,0,0,0,0,0,3,0,0,0,2,0,1,0],
       [0,0,1,0,0,0,6,2,2,5,0,6,0,3,0],
       [0,0,0,0,1,0,0,0,0,0,5,2,3,0,0],
       [0,0,0,0,0,1,2,0,0,3,0,0,0,0,0]]
D153 = [[1,0,0,0,2,2,0,0,0,3,0,0],
        [0,1,0,0,0,0,2,5,4,0,0,4],
        [0,0,1,0,0,0,4,0,5,0,0,0],
        [0,0,0,1,0,4,6,5,6,0,2,0]]
LINE123 = [[1,2,3]]
K6MIN = [[1,0,3,4,6,2],[0,1,0,3,2,0]]
N9C1 = [[1,0,4,3,5,1,0,6,0],
        [0,1,2,0,0,4,0,5,3],
        [0,0,0,0,0,0,1,2,3]]
# brief float value; exact Decimal is .68748495605098631939137398114887...
BASELINE_RPHI = 0.6874849560509868
BASELINE_RPHI_EXACT = "0.687484956050986319391373981148873460695794098531819743712886993026237"
# a candidate counts as "below baseline" only with margin >> float noise
BASELINE_MARGIN = 1e-10


def block_diag(A, B):
    ra, ca = len(A), len(A[0])
    rb, cb = len(B), len(B[0])
    return [list(r) + [0] * cb for r in A] + [[0] * ca + list(r) for r in B]


def clean(o):
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, (np.floating, np.integer)):
        return o.item()
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, float) and (math.isnan(o) or math.isinf(o)):
        return str(o)
    return o


def build_seeds(with_p67_archive=True):
    """Ordered list of (key, order, tag) seeds for chain starts."""
    seeds = []
    k563 = E.rref_key(K15_D563, 15, 5)
    assert k563 is not None
    seeds.append((k563, list(range(15)), "seed_D563_identity"))
    k563raw = E.rref_key(K15_D563_RAW, 15, 5)
    assert k563raw is not None
    seeds.append((k563raw, list(ORDER_PI), "seed_D563_raw_order"))
    for tag, K in [
        ("seed_old_D539", K15),
        ("seed_old_D459", block_diag(D153, LINE123)),
        ("seed_n9C1_n6min", block_diag(N9C1, K6MIN)),
    ]:
        k = E.rref_key(K, 15, 5)
        if k is not None:
            seeds.append((k, list(range(15)), tag))
    # warm-start from the Phase 67 w1 archive (distinct plateau keys at
    # R_phi ~= .6874849560509868) and its coordinate orders.
    if with_p67_archive:
        ck = P67_OUT / "02_checkpoint.json"
        if ck.exists():
            try:
                arch = json.loads(ck.read_text()).get("archive", [])
                seen = {tuple(tuple(r) for r in k) for k, o, t in seeds}
                for ent in arch:
                    k = E.rref_key(ent["key"], 15, 5)
                    if k is None or k in seen:
                        continue
                    seen.add(k)
                    seeds.append((k, [int(x) for x in ent["order"]],
                                  "seed_p67archive_" + str(len(seeds))))
            except Exception:
                pass
    return seeds


class Searcher:
    def __init__(self, seconds, seed=69001, resume=False, lam_tunnel=0.0, focus=False,
                 prefix="01", load_p67=True, n_archive=120):
        self.fe = F.FastEval()
        self.hm = F.HittingMasks()
        self.rng = np.random.default_rng(seed)
        self.seeds = build_seeds(with_p67_archive=load_p67)
        self.seed = int(seed)
        self.prefix = prefix
        self.n_archive = int(n_archive)
        self.CKPT = OUT / f"{prefix}_checkpoint.json"
        self.RESULTS = OUT / f"{prefix}_deep_search_results.json"
        self.ARCHIVE = OUT / f"{prefix}_archive.json"
        self.seconds = float(seconds)
        self.lam = lam_tunnel
        self.focus = focus
        self.counts = defaultdict(float)
        self.move_stats = {}
        self.archive = []          # list of dicts sorted by R_phi
        self.parents = []          # extra keys for crossover (archive/seed keys)
        for k, o, t in self.seeds:
            kk = tuple(tuple(int(x) for x in r) for r in k)
            if kk not in self.parents:
                self.parents.append(kk)
        self.best = None
        self.best_history = []
        self.chain_log = []
        self.restart_index = 0
        self.cum_wall_s = 0.0
        self.started = time.time()
        self.deadline = self.started + self.seconds
        self.last_ckpt = 0.0
        self.polish_calls = 0
        self.tag = "main"
        if resume and self.CKPT.exists():
            self.load_ckpt()

    # ------------------------------------------------------------------ io
    def load_ckpt(self):
        c = json.loads(self.CKPT.read_text())
        self.counts = defaultdict(float, c.get("counts", {}))
        self.move_stats = c.get("move_stats", {})
        self.archive = c.get("archive", [])
        self.parents = [tuple(tuple(r) for r in k) for k in c.get("parents", [])]
        self.best = c.get("best")
        self.best_history = c.get("best_history", [])
        self.chain_log = c.get("chain_log", [])
        self.restart_index = c.get("restart_index", 0)
        self.cum_wall_s = c.get("cum_wall_s", 0.0)
        self.polish_calls = c.get("polish_calls", 0)
        try:
            self.rng.bit_generator.state = c["rng_state"]
        except Exception:
            pass
        self.tag = c.get("tag", "resume")

    def snapshot(self):
        return {
            "counts": clean(dict(self.counts)),
            "move_stats": clean(self.move_stats),
            "archive": clean(self.archive[:max(60, self.n_archive)]),
            "parents": clean([[list(r) for r in k] for k in self.parents[:140]]),
            "best": clean(self.best),
            "best_history": clean(self.best_history),
            "chain_log": clean(self.chain_log),
            "restart_index": self.restart_index,
            "cum_wall_s": self.cum_wall_s + (time.time() - self.started),
            "polish_calls": self.polish_calls,
            "rng_state": clean(self.rng.bit_generator.state),
            "tag": self.tag,
        }

    def save_ckpt(self):
        tmp = self.CKPT.with_suffix(".tmp")
        tmp.write_text(json.dumps(self.snapshot(), separators=(",", ":")))
        tmp.replace(self.CKPT)
        self.last_ckpt = time.time()

    def maybe_ckpt(self, force=False):
        if force or time.time() - self.last_ckpt > 8.0:
            self.save_ckpt()

    # ------------------------------------------------------------ bookkeeping
    def ms(self, name):
        d = self.move_stats.get(name)
        if d is None:
            d = {"attempts": 0, "feasible": 0, "accepted": 0, "eval": 0,
                 "best": None, "sum_best_delta": 0.0}
            self.move_stats[name] = d
        return d

    def note_attempt(self, name):
        self.counts["proposals"] += 1
        self.ms(name)["attempts"] += 1

    def note_eval(self, name, val):
        d = self.ms(name)
        d["feasible"] += 1
        d["eval"] += 1
        self.counts["evals"] += 1
        if val < BASELINE_RPHI - BASELINE_MARGIN:
            self.counts["below_baseline_evals"] += 1
            d["below_baseline"] = d.get("below_baseline", 0) + 1
        b = d["best"]
        if b is None or val < b:
            d["best"] = val

    def consider(self, key, order, r, tag):
        """Update archive & best. Returns is_new_best."""
        rp = r["R_phi"]
        kk = tuple(tuple(int(x) for x in row) for row in key)
        oo = tuple(int(x) for x in order)
        # archive insert (distinct key, keep best order per key)
        for ent in self.archive:
            if tuple(tuple(row) for row in ent["key"]) == kk:
                if rp < ent["R_phi"] - 1e-13:
                    ent.update({"key": [list(x) for x in key], "order": list(oo),
                                "R_phi": rp, "R2": r["R2"], "D": r["D_size"],
                                "R_J": r["R_J"], "tag": tag})
                    self.archive.sort(key=lambda e: e["R_phi"])
                return self._maybe_best(key, oo, r, tag)
        if len(self.archive) < self.n_archive or rp < self.archive[-1]["R_phi"]:
            self.archive.append({"key": [list(x) for x in key], "order": list(oo),
                                 "R_phi": rp, "R2": r["R2"], "D": r["D_size"],
                                 "R_J": r["R_J"], "tag": tag})
            self.archive.sort(key=lambda e: e["R_phi"])
            self.archive = self.archive[:self.n_archive]
            if len(self.parents) < 140 and kk not in self.parents:
                self.parents.append(kk)
        return self._maybe_best(key, oo, r, tag)

    def _maybe_best(self, key, order, r, tag):
        rp = r["R_phi"]
        if self.best is None or rp < self.best["R_phi"] - 1e-11:
            entry = {"key": [list(x) for x in key], "order": list(order),
                     "R_phi": rp, "R2": r["R2"], "R_J": r["R_J"],
                     "R_full": r["R_full"], "HminusL": r["HminusL"],
                     "D": r["D_size"], "Ea": r["Ea"], "target": r["target"],
                     "tag": tag, "restart": self.restart_index,
                     "t_wall": self.cum_wall_s + (time.time() - self.started)}
            self.best = entry
            self.best_history.append({k: entry[k] for k in
                                      ("R_phi", "R2", "D", "tag", "restart", "t_wall")})
            self.save_ckpt()
            return True
        return False

    # ---------------------------------------------------------------- eval
    def eval_key(self, key, order):
        D, wt = F.build_D_rref(key, 15)
        r = self.fe.stats(D, wt, order=order)
        return r, D, wt

    def eval_order(self, D, wt, order):
        return self.fe.stats(D, wt, order=order)

    # -------------------------------------------------------------- repairs
    def _rand_matrix(self, mode="uniform"):
        if mode == "uniform":
            return self.rng.integers(0, 7, size=(5, 15)).tolist()
        G = [list(r) for r in self.rng.integers(0, 7, size=(5, 15)).tolist()]
        return G

    def repair(self, G, max_steps=80, n_cand=16, p_explore=0.15):
        """Greedy bad-count hillclimb with exact mask bad counts."""
        rng = self.rng
        hm = self.hm
        G = [[int(x) % 7 for x in row] for row in G]
        bad = hm.bad_count(G)
        steps = 0
        best_bad = bad
        bestG = [row[:] for row in G]
        stalls = 0
        while bad != 0 and steps < max_steps:
            steps += 1
            best_c = None
            best_b = bad
            # at least try single-entry edits; occasionally shears/row adds
            for _ in range(n_cand):
                K = [row[:] for row in G]
                u = rng.random()
                if u < 0.78:
                    ri = int(rng.integers(0, 5)); ci = int(rng.integers(0, 15))
                    old = K[ri][ci]
                    nv = int(rng.integers(0, 6))
                    if nv >= old:
                        nv += 1
                    K[ri][ci] = nv
                elif u < 0.90:
                    ri = int(rng.integers(0, 5))
                    k = int(rng.integers(1, 4))
                    for _ in range(k):
                        ci = int(rng.integers(0, 15))
                        K[ri][ci] = (K[ri][ci] + int(rng.integers(1, 7))) % 7
                else:
                    j = int(rng.integers(0, 15)); k = int(rng.integers(0, 14))
                    k += k >= j
                    a = int(rng.integers(1, 7))
                    for i in range(5):
                        K[i][j] = (K[i][j] + a * K[i][k]) % 7
                b = hm.bad_count(K)
                if b < best_b:
                    best_b = b
                    best_c = K
                    if b == 0:
                        break
            if best_c is not None:
                G = best_c
                bad = best_b
                if bad < best_bad:
                    best_bad = bad
                    bestG = [row[:] for row in G]
                stalls = 0
            else:
                stalls += 1
                # random kick from best-seen G to escape
                if rng.random() < 0.5 or stalls > 2:
                    G = [row[:] for row in bestG]
                    k = int(rng.integers(1, 4))
                    for _ in range(k):
                        ri = int(rng.integers(0, 5)); ci = int(rng.integers(0, 15))
                        G[ri][ci] = int(rng.integers(0, 7))
                    bad = hm.bad_count(G)
                    stalls = 0
            self.counts["repair_steps"] += 1
        return G if bad == 0 else None

    # -------------------------------------------------------------- moves
    def key_move(self, name, key, order, rng):
        """Return (G, add_name) candidate matrix before hitting check/rref."""
        K = [list(r) for r in key]
        if name == "single_edit":
            ri = int(rng.integers(0, 5))
            ci = int(rng.integers(0, 15))
            old = K[ri][ci]
            nv = int(rng.integers(0, 6))
            if nv >= old:
                nv += 1
            K[ri][ci] = nv
            return K
        if name == "multi_edit":
            k = int(rng.choice([2, 3, 4, 5, 6, 8], p=[0.30, 0.25, 0.18, 0.11, 0.10, 0.06]))
            pos = rng.choice(75, size=k, replace=False)
            for p in pos:
                ri, ci = divmod(int(p), 15)
                old = K[ri][ci]
                nv = int(rng.integers(0, 6))
                if nv >= old:
                    nv += 1
                K[ri][ci] = nv
            return K
        if name == "col_shear":
            j = int(rng.integers(0, 15))
            k = int(rng.integers(0, 14))
            if k >= j:
                k += 1
            a = int(rng.integers(1, 7))
            for i in range(5):
                K[i][j] = (K[i][j] + a * K[i][k]) % 7
            return K
        if name == "multi_shear":
            kk = int(rng.choice([2, 3, 4]))
            for _ in range(kk):
                j = int(rng.integers(0, 15))
                k = int(rng.integers(0, 14))
                if k >= j:
                    k += 1
                a = int(rng.integers(1, 7))
                for i in range(5):
                    K[i][j] = (K[i][j] + a * K[i][k]) % 7
            return K
        if name == "col_swap":
            i, j = map(int, rng.choice(15, size=2, replace=False))
            for r in range(5):
                K[r][i], K[r][j] = K[r][j], K[r][i]
            return K
        if name == "row_sparse_add":
            ri = int(rng.integers(0, 5))
            k = int(rng.choice([1, 2, 3, 4, 6], p=[0.32, 0.26, 0.20, 0.14, 0.08]))
            pos = rng.choice(15, size=k, replace=False)
            for p in pos:
                K[ri][int(p)] = (K[ri][int(p)] + int(rng.integers(1, 7))) % 7
            return K
        if name == "row_replace":
            ri = int(rng.integers(0, 5))
            mode = rng.random()
            if mode < 0.45:
                K[ri] = [int(x) for x in rng.integers(0, 7, size=15)]
            elif mode < 0.8:
                # sparse replacement
                K[ri] = [0] * 15
                k = int(rng.choice([2, 3, 4, 6]))
                pos = rng.choice(15, size=k, replace=False)
                for p in pos:
                    K[ri][int(p)] = int(rng.integers(1, 7))
            else:
                # reuse a random archive/parent row and add noise
                pool = self.parents if self.parents else [tuple(tuple(r) for r in key)]
                pk = pool[int(rng.integers(0, len(pool)))]
                K[ri] = [int(x) for x in pk[int(rng.integers(0, 5))]]
                for _ in range(int(rng.integers(1, 4))):
                    ci = int(rng.integers(0, 15))
                    K[ri][ci] = (K[ri][ci] + int(rng.integers(1, 7))) % 7
            return K
        if name == "crossover":
            pool = list(self.parents)
            if len(pool) < 2:
                pool += [tuple(tuple(r) for r in key)]
            a = pool[int(rng.integers(0, len(pool)))]
            b = pool[int(rng.integers(0, len(pool)))]
            mode = rng.random()
            if mode < 0.4:
                rows = [list(r) for r in a] + [list(r) for r in b]
                idx = rng.choice(10, size=5, replace=False)
                K = [rows[int(i)] for i in idx]
            elif mode < 0.75:
                ia = rng.choice(5, size=3, replace=False)
                ib = rng.choice(5, size=2, replace=False)
                K = [list(a[int(i)]) for i in ia] + [list(b[int(i)]) for i in ib]
            else:
                K = [list(a[r]) if rng.random() < 0.5 else list(b[r]) for r in range(5)]
            if rng.random() < 0.6:
                k = int(rng.choice([1, 1, 2, 3]))
                for _ in range(k):
                    ri = int(rng.integers(0, 5)); ci = int(rng.integers(0, 15))
                    K[ri][ci] = (K[ri][ci] + int(rng.integers(1, 7))) % 7
            return K
        if name == "wide_edit":
            k = int(rng.choice([10, 12, 16, 20, 24, 30]))
            pos = rng.choice(75, size=k, replace=False)
            for p in pos:
                ri, ci = divmod(int(p), 15)
                K[ri][ci] = int(rng.integers(0, 7))
            return K
        if name == "block_shear":
            nsrc = int(rng.choice([1, 2]))
            srcs = [int(x) for x in rng.choice(15, size=nsrc, replace=False)]
            nt = int(rng.choice([2, 3, 4, 5, 6]))
            tgts = [int(x) for x in rng.choice(15, size=nt, replace=False)]
            for j in tgts:
                for k in srcs:
                    if k == j:
                        continue
                    a = int(rng.integers(1, 7))
                    for i in range(5):
                        K[i][j] = (K[i][j] + a * K[i][k]) % 7
            return K
        if name == "multi_row_replace":
            nr = int(rng.choice([2, 3]))
            rows = [int(x) for x in rng.choice(5, size=nr, replace=False)]
            for ri in rows:
                if rng.random() < 0.5:
                    K[ri] = [int(x) for x in rng.integers(0, 7, size=15)]
                else:
                    K[ri] = [0] * 15
                    k = int(rng.choice([2, 3, 4, 6, 8]))
                    pos = rng.choice(15, size=k, replace=False)
                    for p in pos:
                        K[ri][int(p)] = int(rng.integers(1, 7))
            return K
        if name == "wide_crossover":
            pool = list(self.parents)
            if len(pool) < 2:
                pool += [tuple(tuple(r) for r in key)]
            npar = int(rng.choice([2, 3, 4]))
            pars = [pool[int(rng.integers(0, len(pool)))] for _ in range(npar)]
            rows = [list(r) for p in pars for r in p]
            idx = rng.choice(len(rows), size=5, replace=False)
            K = [rows[int(i)] for i in idx]
            if rng.random() < 0.75:
                k = int(rng.choice([1, 2, 3, 4, 6, 8]))
                for _ in range(k):
                    ri = int(rng.integers(0, 5)); ci = int(rng.integers(0, 15))
                    K[ri][ci] = (K[ri][ci] + int(rng.integers(1, 7))) % 7
            return K
        raise ValueError(name)

    def order_move(self, order, rng, kind=None):
        o = list(order)
        u = rng.random() if kind is None else kind
        if u < 0.42:
            i, j = map(int, rng.choice(15, size=2, replace=False))
            o[i], o[j] = o[j], o[i]
        elif u < 0.62:
            i, j = sorted(map(int, rng.choice(15, size=2, replace=False)))
            x = o[i]
            del o[i]
            o.insert(j, x)
        elif u < 0.78:
            i, j = sorted(map(int, rng.choice(15, size=2, replace=False)))
            o[i:j + 1] = reversed(o[i:j + 1])
        elif u < 0.88:
            i, j = sorted(map(int, rng.choice(15, size=2, replace=False)))
            o = o[:i] + o[j:] + o[i:j]
        elif u < 0.94:
            i, j = sorted(map(int, rng.choice(15, size=2, replace=False)))
            seg = o[i:j + 1]
            rng.shuffle(seg)
            o[i:j + 1] = seg
        else:
            rng.shuffle(o)
        return o

    # -------------------------------------------------------------- polish
    def polish(self, key, order, tag, do_shears=True):
        """Deterministic ALL single-entry edits + ALL shears + ALL swaps."""
        self.polish_calls += 1
        fe = self.fe
        hm = self.hm
        best_key, best_order = tuple(tuple(r) for r in key), tuple(order)
        r0, D0, wt0 = self.eval_key(best_key, best_order)
        best_r = r0
        stats = {"single_attempts": 0, "single_feasible": 0, "single_below": 0,
                 "single_best": None, "shear_attempts": 0, "shear_feasible": 0,
                 "shear_below": 0, "shear_best": None,
                 "swap_best": None, "swap_below": 0}
        # all single-entry edits
        for ri in range(5):
            for ci in range(15):
                old = best_key[ri][ci]
                for nv in range(7):
                    if nv == old:
                        continue
                    K = [list(r) for r in best_key]
                    K[ri][ci] = nv
                    stats["single_attempts"] += 1
                    self.counts["proposals"] += 1
                    if hm.bad_count(K) != 0:
                        continue
                    kk = E.rref_key(K, 15, 5)
                    if kk is None or kk == best_key:
                        continue
                    stats["single_feasible"] += 1
                    self.counts["evals"] += 1
                    self.counts["polish_evals"] += 1
                    r = fe.stats(*F.build_D_rref(kk, 15), order=best_order)
                    if stats["single_best"] is None or r["R_phi"] < stats["single_best"]:
                        stats["single_best"] = r["R_phi"]
                    if r["R_phi"] < BASELINE_RPHI - 1e-10:
                        stats["single_below"] += 1
                    self.consider(kk, best_order, r, tag + "|single")
                    if r["R_phi"] < best_r["R_phi"] - 1e-12:
                        best_r = r; best_key = kk
        # all shears (on original key; plus on improved best key if changed)
        shear_base = tuple(tuple(r) for r in key)
        for j in range(15):
            for k in range(15):
                if j == k:
                    continue
                for a in range(1, 7):
                    K = [list(r) for r in shear_base]
                    for i in range(5):
                        K[i][j] = (K[i][j] + a * K[i][k]) % 7
                    stats["shear_attempts"] += 1
                    self.counts["proposals"] += 1
                    if hm.bad_count(K) != 0:
                        continue
                    kk = E.rref_key(K, 15, 5)
                    if kk is None or kk == shear_base:
                        continue
                    stats["shear_feasible"] += 1
                    self.counts["evals"] += 1
                    self.counts["polish_evals"] += 1
                    r = fe.stats(*F.build_D_rref(kk, 15), order=best_order)
                    if stats["shear_best"] is None or r["R_phi"] < stats["shear_best"]:
                        stats["shear_best"] = r["R_phi"]
                    if r["R_phi"] < BASELINE_RPHI - 1e-10:
                        stats["shear_below"] += 1
                    self.consider(kk, best_order, r, tag + "|shear")
                    if r["R_phi"] < best_r["R_phi"] - 1e-12:
                        best_r = r; best_key = kk
        # all swaps on final best key (order sweep)
        D, wt = F.build_D_rref(best_key, 15)
        stats["swap_best"] = best_r["R_phi"]
        for i in range(15):
            for j in range(i + 1, 15):
                o = list(best_order); o[i], o[j] = o[j], o[i]
                self.counts["evals"] += 1
                self.counts["polish_evals"] += 1
                r = fe.stats(D, wt, order=o)
                if r["R_phi"] < stats["swap_best"] - 1e-12:
                    stats["swap_best"] = r["R_phi"]
                    best_order = tuple(o); best_r = r
                if r["R_phi"] < BASELINE_RPHI - 1e-10:
                    stats["swap_below"] += 1
        stats["best_before"] = r0["R_phi"]
        stats["best_after"] = best_r["R_phi"]
        stats["improved"] = best_r["R_phi"] < r0["R_phi"] - 1e-12
        stats["wall_s"] = None
        self.consider(best_key, best_order, best_r, tag + "|polish")
        return best_key, best_order, best_r, D, wt, stats

    # ------------------------------------------------------------ chain
    def pick_seed(self, ri):
        rng = self.rng
        base_k, base_o, _ = self.seeds[0]
        fb_k = tuple(tuple(int(x) for x in row) for row in base_k)
        fb_o = [int(x) for x in base_o]
        if self.focus and self.best is not None and ri > 0:
            u = rng.random()
            if u < 0.50:
                return (tuple(tuple(int(x) for x in row) for row in self.best["key"]),
                        [int(x) for x in self.best["order"]], "focus_best")
            if u < 0.84:
                K = [list(r) for r in self.best["key"]]
                for _ in range(int(rng.choice([1, 1, 2, 2, 3, 4]))):
                    if rng.random() < 0.65:
                        ri2 = int(rng.integers(0, 5)); ci = int(rng.integers(0, 15))
                        old = K[ri2][ci]
                        nv = int(rng.integers(0, 6))
                        if nv >= old:
                            nv += 1
                        K[ri2][ci] = nv
                    else:
                        j = int(rng.integers(0, 15)); k = int(rng.integers(0, 14))
                        if k >= j:
                            k += 1
                        a = int(rng.integers(1, 7))
                        for i in range(5):
                            K[i][j] = (K[i][j] + a * K[i][k]) % 7
                if self.hm.bad_count(K) == 0:
                    kk = E.rref_key(K, 15, 5)
                    if kk is not None:
                        return kk, [int(x) for x in self.best["order"]], "focus_perturb"
                # fall through to generic seeds below
        if ri < len(self.seeds):
            k, o, tag = self.seeds[ri]
            return (tuple(tuple(int(x) for x in row) for row in k),
                    [int(x) for x in o], tag)
        u = rng.random()
        if u < 0.42 and self.best is not None:
            # kick best key (small or wide) then repair
            bk = [list(r) for r in self.best["key"]]
            mode = rng.random()
            if mode < 0.55:
                nkick = int(rng.choice([2, 3, 4, 6, 8]))
            else:
                nkick = int(rng.choice([10, 12, 16, 20, 24]))
            for _ in range(nkick):
                ri2 = int(rng.integers(0, 5)); ci = int(rng.integers(0, 15))
                bk[ri2][ci] = int(rng.integers(0, 7))
            G = self.repair(bk, max_steps=40 if nkick < 10 else 90,
                            n_cand=12 if nkick < 10 else 18)
            if G is not None:
                k = E.rref_key(G, 15, 5)
                if k is not None:
                    o = list(self.best["order"])
                    if rng.random() < 0.4:
                        for _ in range(int(rng.integers(1, 5))):
                            o = self.order_move(o, rng)
                    return k, o, "seed_kicked_best"
            return fb_k, fb_o, "seed_fallback"
        if u < 0.72:
            G = self.repair(self._rand_matrix(), max_steps=80, n_cand=14)
            if G is not None:
                k = E.rref_key(G, 15, 5)
                if k is not None:
                    return k, list(range(15)), "seed_random_repaired"
            return fb_k, fb_o, "seed_fallback"
        if u < 0.88 and self.archive:
            ent = self.archive[int(rng.integers(0, min(24, len(self.archive))))]
            k = tuple(tuple(r) for r in ent["key"]); o = list(ent["order"])
            tag = "seed_archive"
            for _ in range(int(rng.integers(0, 4))):
                o = self.order_move(o, rng)
            return k, o, tag
        # crossover of two parents, repair if needed
        pool = list(self.parents)
        if len(pool) >= 2:
            a = pool[int(rng.integers(0, len(pool)))]
            b = pool[int(rng.integers(0, len(pool)))]
            rows = [list(r) for r in a] + [list(r) for r in b]
            idx = rng.choice(10, size=5, replace=False)
            G = [rows[int(i)] for i in idx]
            if rng.random() < 0.3:
                for _ in range(int(rng.choice([2, 4, 8]))):
                    ri2 = int(rng.integers(0, 5)); ci = int(rng.integers(0, 15))
                    G[ri2][ci] = int(rng.integers(0, 7))
            if self.hm.bad_count(G) != 0:
                G = self.repair(G, max_steps=60, n_cand=14)
            if G is not None:
                kk = E.rref_key(G, 15, 5)
                if kk is not None:
                    return kk, list(range(15)), "seed_cross_repaired"
        return fb_k, fb_o, "seed_fallback"

    def process_candidate(self, name, G, cur_order, temperature, cur_key, cur_val, cur_D, cur_wt):
        """Check hitting, rref, eval, Metropolis accept. Returns updated state tuple or None."""
        rng = self.rng
        hm = self.hm
        bad = hm.bad_count(G)
        if bad != 0:
            self.counts["infeasible"] += 1
            if self.lam > 0 and self.counts.get("tunnel_mode", 0) > 0:
                pass
            return None
        kk = E.rref_key(G, 15, 5)
        if kk is None:
            self.counts["rankfail"] += 1
            return None
        if kk == cur_key:
            self.counts["same_key"] += 1
            return None
        r, D, wt = self.eval_key(kk, cur_order)
        self.note_eval(name, r["R_phi"])
        self.consider(kk, cur_order, r, name)
        delta = r["R_phi"] - cur_val
        temp = max(temperature, 1e-12)
        if delta < 0 or rng.random() < math.exp(-min(delta / temp, 50.0)):
            self.ms(name)["accepted"] += 1
            self.counts["accepted"] += 1
            return (kk, list(cur_order), r, D, wt)
        return None

    def run_chain(self, ri, iters, T0, T1, lam=0.0, order_opt=False):
        rng = self.rng
        fe = self.fe
        hm = self.hm
        key, order, seedtag = self.pick_seed(ri)
        cur_key = key; cur_order = order
        cur_D, cur_wt = F.build_D_rref(cur_key, 15)
        cur_r = fe.stats(cur_D, cur_wt, order=cur_order)
        self.counts["evals"] += 1
        self.counts["chains"] += 1
        self.consider(cur_key, cur_order, cur_r, seedtag)
        chain_start = cur_r["R_phi"]
        chain_best = cur_r["R_phi"]
        chain_best_key = cur_key; chain_best_order = list(cur_order)
        self.counts["chain_seed_evals"] = self.counts.get("chain_seed_evals", 0) + 1
        acc0 = self.counts["accepted"]
        prop0 = self.counts["proposals"]

        # move name weights
        key_names = ["single_edit", "multi_edit", "wide_edit", "col_shear",
                     "multi_shear", "block_shear", "col_swap", "row_sparse_add",
                     "row_replace", "multi_row_replace", "crossover", "wide_crossover"]
        probs = np.array([0.14, 0.18, 0.07, 0.10, 0.05, 0.07, 0.03, 0.09,
                          0.08, 0.07, 0.07, 0.05])
        probs = probs / probs.sum()
        ORDER_FRAC = 0.15
        REPAIR_FRAC = 0.07

        for it in range(iters):
            if time.time() > self.deadline:
                break
            frac = (it + 1) / max(iters, 1)
            temp = T0 * (T1 / T0) ** frac
            u = rng.random()
            if u < ORDER_FRAC:
                # order-only move using cached D
                name = "order_move"
                self.note_attempt(name)
                o2 = self.order_move(cur_order, rng)
                self.counts["evals"] += 1
                r = fe.stats(cur_D, cur_wt, order=o2)
                self.ms(name)["feasible"] += 1
                self.ms(name)["eval"] += 1
                b = self.ms(name)["best"]
                if b is None or r["R_phi"] < b:
                    self.ms(name)["best"] = r["R_phi"]
                if r["R_phi"] < BASELINE_RPHI - BASELINE_MARGIN:
                    self.counts["below_baseline_evals"] += 1
                    dms = self.ms(name)
                    dms["below_baseline"] = dms.get("below_baseline", 0) + 1
                delta = r["R_phi"] - cur_r["R_phi"]
                if delta < 0 or rng.random() < math.exp(-min(delta / max(temp, 1e-12), 50.0)):
                    cur_order = o2
                    cur_r = r
                    self.ms(name)["accepted"] += 1
                    self.counts["accepted"] += 1
                    if r["R_phi"] < chain_best - 1e-13:
                        chain_best = r["R_phi"]; chain_best_key = cur_key; chain_best_order = list(cur_order)
                    self.consider(cur_key, cur_order, r, name)
            elif u < ORDER_FRAC + REPAIR_FRAC:
                # random-repair / kick-repair / wide-kick-repair proposal
                name = "random_repair"
                self.note_attempt(name)
                v = rng.random()
                wide_kick = False
                if v < 0.32:
                    G = self._rand_matrix()
                elif v < 0.64:
                    bk = [list(r) for r in cur_key]
                    nkick = int(rng.choice([2, 3, 4, 5, 6]))
                    for _ in range(nkick):
                        ri2 = int(rng.integers(0, 5)); ci = int(rng.integers(0, 15))
                        bk[ri2][ci] = int(rng.integers(0, 7))
                    G = bk
                elif v < 0.82:
                    bk = [list(r) for r in cur_key]
                    nkick = int(rng.choice([8, 10, 12, 16, 20]))
                    wide_kick = True
                    for _ in range(nkick):
                        ri2 = int(rng.integers(0, 5)); ci = int(rng.integers(0, 15))
                        bk[ri2][ci] = int(rng.integers(0, 7))
                    G = bk
                else:
                    pool = list(self.parents)
                    a = pool[int(rng.integers(0, len(pool)))] if pool else cur_key
                    G = [list(r) for r in a]
                    for _ in range(int(rng.choice([1, 2, 3, 6, 10]))):
                        ri2 = int(rng.integers(0, 5)); ci = int(rng.integers(0, 15))
                        G[ri2][ci] = int(rng.integers(0, 7))
                G = self.repair(G, max_steps=90 if wide_kick else (70 if v < 0.32 else 35),
                                n_cand=18 if wide_kick else 12)
                self.counts["repairs_attempted"] += 1
                if G is not None:
                    self.counts["repairs_succeeded"] += 1
                    res = self.process_candidate(name, G, cur_order, temp,
                                                 cur_key, cur_r["R_phi"], cur_D, cur_wt)
                    if res is not None:
                        cur_key, cur_order, cur_r, cur_D, cur_wt = res
                else:
                    self.counts["repair_failed"] += 1
            else:
                name = key_names[int(rng.choice(len(key_names), p=probs))]
                self.note_attempt(name)
                G = self.key_move(name, cur_key, cur_order, rng)
                res = self.process_candidate(name, G, cur_order, temp,
                                             cur_key, cur_r["R_phi"], cur_D, cur_wt)
                if res is not None:
                    cur_key, cur_order, cur_r, cur_D, cur_wt = res
                    if cur_r["R_phi"] < chain_best - 1e-13:
                        chain_best = cur_r["R_phi"]; chain_best_key = cur_key; chain_best_order = list(cur_order)
            if it % 200 == 0:
                self.maybe_ckpt()
        # end chain: ensure archive contains chain best order
        if chain_best < chain_start - 1e-12:
            rbest, Db, wb = self.eval_key(chain_best_key, chain_best_order)
            self.counts["evals"] += 1
            self.consider(chain_best_key, chain_best_order, rbest, "chain_best")
        # order polish on chain best: all swaps + short order SA
        D, wt = F.build_D_rref(chain_best_key, 15)
        rbest = fe.stats(D, wt, order=chain_best_order)
        besto = list(chain_best_order); bestv = rbest["R_phi"]
        for i in range(15):
            for j in range(i + 1, 15):
                o = list(besto); o[i], o[j] = o[j], o[i]
                self.counts["evals"] += 1
                self.counts["order_polish_evals"] += 1
                r = fe.stats(D, wt, order=o)
                if r["R_phi"] < bestv - 1e-13:
                    bestv = r["R_phi"]; besto = o; rbest = r
        self.consider(chain_best_key, besto, rbest, "chain_best_orderp")
        self.chain_log.append({
            "restart": ri, "seed_tag": seedtag, "iters": it + 1,
            "start_R_phi": chain_start, "chain_best_R_phi": bestv,
            "chain_best_after_order_polish": rbest["R_phi"],
            "accepted": int(self.counts["accepted"] - acc0),
            "proposals": int(self.counts["proposals"] - prop0),
            "best_D": rbest["D_size"],
            "wall_s": round(self.cum_wall_s + time.time() - self.started, 2),
        })
        self.restart_index = ri + 1
        self.maybe_ckpt(force=True)
        return bestv

    # ------------------------------------------------------------- driver
    def run(self, max_chains=1000, iters_per_chain=1400, T0=0.03, T1=2e-4):
        t0 = time.time()
        # deterministic polish at start (on baseline) if first run
        if self.best is None:
            bk = self.seeds[0][0]
            bo = list(self.seeds[0][1])
            t = time.time()
            bk, bo, br, D, wt, pst = self.polish(bk, bo, "baseline", do_shears=True)
            pst["wall_s"] = time.time() - t
            self.counts["polish_calls"] = 1
            self.initial_polish = pst
            self.consider(bk, bo, br, "baseline_polish")
            self.save_ckpt()
            print("initial polish:", pst, flush=True)
        ri = self.restart_index
        while time.time() < self.deadline and (ri - self.restart_index) < max_chains:
            # vary schedule per chain; every 7th chain uses longer high-T SA
            variant = ri % 7
            if self.focus:
                if variant == 0:
                    iters, t0v, t1v = iters_per_chain + 300, T0 * 1.8, T1
                elif variant == 4:
                    iters, t0v, t1v = iters_per_chain, T0 * 0.35, T1 * 0.35
                else:
                    iters, t0v, t1v = iters_per_chain, T0, T1
            elif variant == 0:
                iters, t0v, t1v = iters_per_chain + 600, T0 * 1.5, T1
            elif variant == 3:
                iters, t0v, t1v = iters_per_chain + 400, T0 * 2.5, T1 * 5
            elif variant == 5:
                iters, t0v, t1v = iters_per_chain, T0 * 0.3, T1 * 0.3
            else:
                iters, t0v, t1v = iters_per_chain, T0, T1
            self.run_chain(ri, iters, t0v, t1v)
            ri = self.restart_index
            print(f"chain {ri-1} done: best_global={self.best['R_phi']:.12f} "
                  f"counts evals={int(self.counts['evals'])} proposals={int(self.counts['proposals'])} "
                  f"wall={time.time()-t0:.1f}s", flush=True)
            self.maybe_ckpt(force=True)
        # final deterministic polish on global best if new best found
        if self.best is not None and self.best.get("tag") != "final_polish":
            bk = tuple(tuple(r) for r in self.best["key"])
            bo = list(self.best["order"])
            t = time.time()
            bk, bo, br, D, wt, pst = self.polish(bk, bo, "final", do_shears=True)
            pst["wall_s"] = time.time() - t
            self.final_polish = pst
            self.consider(bk, bo, br, "final_polish")
            print("final polish:", pst, flush=True)
        self.finish(t0)

    def finish(self, t0):
        wall = self.cum_wall_s + (time.time() - self.started)
        try:
            self.save_ckpt()
        except Exception:
            pass
        self.cum_wall_s = wall
        # detailed metrics for best via both fast and reference evaluator
        best = self.best
        detailed = None
        if best is not None:
            key = tuple(tuple(r) for r in best["key"])
            order = list(best["order"])
            D, wt = F.build_D_rref(key, 15)
            rf = self.fe.stats(D, wt, order=order, want_levels=True)
            Dn, wtn, wn = E.build_D_fast(np.asarray(key, dtype=np.int16), 15, (7, 8), return_weights=True)
            rn = E.stats_from_D(Dn, wtn, 15, order=order, weights=wn)
            # bad count brute
            bad_brute = E.bad_count([list(r) for r in key])
            rank = E.rank_mod7([list(r) for r in key])
            detailed = {"fast": rf, "ref_n15eval": {k: rn[k] for k in
                        ("D_size", "Z", "Ea", "target", "C_full", "R2", "R_phi", "R_J", "R_full", "HminusL")},
                        "D_equal_random_split": set(map(tuple, D.tolist())) == set(map(tuple, Dn.tolist())),
                        "bad_brute": int(bad_brute), "rank": int(rank),
                        "max_abs_diff_fast_vs_ref": max(abs(rf[k] - rn[k]) for k in
                        ("R2", "R_phi", "R_J", "R_full", "HminusL", "Ea", "target", "C_full"))}
        res = {
            "phase": 69, "worker": "c7-pod-e/p69-w1", "task": "n15 rank5 deep multi-start anneal/evolution from D563 baseline",
            "baseline_R_phi": BASELINE_RPHI,
            "best": best,
            "improved_vs_baseline": bool(best is not None and best["R_phi"] < BASELINE_RPHI - 1e-9),
            "improvement": None if best is None else BASELINE_RPHI - best["R_phi"],
            "best_detailed": detailed,
            "counts": clean(dict(self.counts)),
            "move_stats": clean(self.move_stats),
            "archive_top30": clean(self.archive[:30]),
            "archive_size": len(self.archive),
            "parent_pool_size": len(self.parents),
            "chain_log": clean(self.chain_log),
            "best_history": clean(self.best_history),
            "restart_index": self.restart_index,
            "wall_s": wall,
            "evals_per_s": int(self.counts.get("evals", 0)) / max(wall, 1e-9),
            "initial_polish": clean(getattr(self, "initial_polish", None)),
            "final_polish": clean(getattr(self, "final_polish", None)),
            "seed": 67001,
            "deterministic": True,
            "conclusion": None,
        }
        if best is not None:
            if best["R_phi"] < BASELINE_RPHI - 1e-9 and best["R_phi"] > 0:
                res["conclusion"] = (f"IMPROVED n15 record: R_phi {best['R_phi']:.15f} < "
                                     f"{BASELINE_RPHI:.15f} (improvement {res['improvement']:.3e}); "
                                     f"D={best['D']}; rank/bad/hitting validated")
            elif best["R_phi"] <= 0:
                res["conclusion"] = f"R_phi <= 0 FOUND: {best['R_phi']:.15f}"
            else:
                res["conclusion"] = (f"NO improvement below baseline {BASELINE_RPHI:.15f}; "
                                     f"best R_phi {best['R_phi']:.15f} equals baseline within float noise; "
                                     f"stochastic search only, not a global proof")
        res["prefix"] = self.prefix
        res["baseline_R_phi_exact_decimal"] = BASELINE_RPHI_EXACT
        res["below_baseline_evals"] = int(self.counts.get("below_baseline_evals", 0))
        res["seed"] = self.seed
        res["n_seeds_available"] = len(self.seeds)
        self.RESULTS.write_text(json.dumps(clean(res), indent=1))
        self.ARCHIVE.write_text(json.dumps(clean({"prefix": self.prefix,
            "archive": self.archive[:self.n_archive], "wall_s": wall,
            "best": best}), indent=1))
        if best is not None and best["R_phi"] < BASELINE_RPHI - 1e-9:
            (OUT / f"{self.prefix}_new_best.json").write_text(json.dumps(clean({
                "prefix": self.prefix, "best": best, "best_detailed": detailed,
                "baseline_R_phi": BASELINE_RPHI, "seed": self.seed,
                "chain_log": self.chain_log[:], "best_history": self.best_history[:]}), indent=1))
        print("RESULTS written. best R_phi", best["R_phi"] if best else None,
              "wall", round(wall, 2), "evals", int(self.counts.get("evals", 0)),
              "proposals", int(self.counts.get("proposals", 0)), flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seconds", type=float, default=420.0)
    ap.add_argument("--seed", type=int, default=69001)
    ap.add_argument("--resume", action="store_true")
    ap.add_argument("--iters", type=int, default=1100)
    ap.add_argument("--T0", type=float, default=0.03)
    ap.add_argument("--T1", type=float, default=2e-4)
    ap.add_argument("--fresh", action="store_true")
    ap.add_argument("--focus", action="store_true")
    ap.add_argument("--prefix", type=str, default="01")
    ap.add_argument("--no-p67-archive", action="store_true")
    ap.add_argument("--n-archive", type=int, default=120)
    args = ap.parse_args()
    ck = OUT / f"{args.prefix}_checkpoint.json"
    rs = OUT / f"{args.prefix}_deep_search_results.json"
    if args.fresh:
        for p in (ck, rs):
            if p.exists():
                p.unlink()
    s = Searcher(args.seconds, seed=args.seed, resume=args.resume, focus=args.focus,
                 prefix=args.prefix, load_p67=not args.no_p67_archive,
                 n_archive=args.n_archive)
    s.run(iters_per_chain=args.iters, T0=args.T0, T1=args.T1)


if __name__ == "__main__":
    main()
