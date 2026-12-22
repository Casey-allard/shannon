#!/usr/bin/env python3
"""Phase 69 w1 wave 2: GL(5,7)-scrambled-basis moves on top of the wave-1 search.

A new move class: take the RREF key K, multiply on the left by a uniformly
random invertible 5x5 matrix A over F7 (G = A K has the same row space), apply
an ordinary key move to the scrambled generator G (single entry edit, multi
edit, wide edit, row replacement, block shear, multi shear, crossover), then
hit-check and RREF-canonicalize the result.  In the RREF chart this corresponds
to rank-1 / rank-k perturbations of the row space that single RREF entries
cannot reach directly; it broadens the neighbourhood beyond phase67's moves.
Everything else (order SA, repair, checkpoint, archive, exact fast15 eval)
is inherited unchanged from 01_deep_search69.py.
"""
from __future__ import annotations
import argparse, importlib.util, json, math, sys, time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
_spec = importlib.util.spec_from_file_location("ds69", HERE / "01_deep_search69.py")
ds69 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(ds69)
E = ds69.E
F = ds69.F
OUT = ds69.OUT
BASELINE_RPHI = ds69.BASELINE_RPHI
BASELINE_MARGIN = ds69.BASELINE_MARGIN


class GLSearcher(ds69.Searcher):
    def key_move(self, name, key, order, rng):
        if name.startswith("gl_"):
            base_name = name[3:]
            while True:
                A = rng.integers(0, 7, size=(5, 5))
                if E.rank_mod7(A.tolist()) == 5:
                    break
            K = np.array(key, dtype=np.int64)
            G = ((A @ K) % 7).tolist()
            return super().key_move(base_name, G, order, rng)
        return super().key_move(name, key, order, rng)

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
                     "row_replace", "multi_row_replace", "crossover", "wide_crossover",
                     "gl_single_edit", "gl_multi_edit", "gl_wide_edit",
                     "gl_row_replace", "gl_block_shear", "gl_multi_shear",
                     "gl_crossover"]
        probs = np.array([0.10, 0.13, 0.05, 0.08, 0.04, 0.05, 0.02, 0.07,
                          0.06, 0.05, 0.05, 0.04,
                          0.07, 0.07, 0.03, 0.04, 0.03, 0.01, 0.01])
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



def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seconds", type=float, default=300.0)
    ap.add_argument("--seed", type=int, default=69011)
    ap.add_argument("--resume", action="store_true")
    ap.add_argument("--iters", type=int, default=1100)
    ap.add_argument("--T0", type=float, default=0.03)
    ap.add_argument("--T1", type=float, default=2e-4)
    ap.add_argument("--fresh", action="store_true")
    ap.add_argument("--focus", action="store_true")
    ap.add_argument("--prefix", type=str, default="04a")
    ap.add_argument("--no-p67-archive", action="store_true")
    ap.add_argument("--n-archive", type=int, default=120)
    args = ap.parse_args()
    ck = OUT / f"{args.prefix}_checkpoint.json"
    rs = OUT / f"{args.prefix}_deep_search_results.json"
    if args.fresh:
        for p in (ck, rs):
            if p.exists():
                p.unlink()
    s = GLSearcher(args.seconds, seed=args.seed, resume=args.resume, focus=args.focus,
                   prefix=args.prefix, load_p67=not args.no_p67_archive,
                   n_archive=args.n_archive)
    s.run(iters_per_chain=args.iters, T0=args.T0, T1=args.T1)


if __name__ == "__main__":
    main()
