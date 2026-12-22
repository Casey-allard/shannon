#!/usr/bin/env python3
r"""02_search.py -- Phase73 Pod E w2 independent urgent deep search on n21
rank-7 hitting subspaces around D7317 (baseline .9694505041325705) and the
Phase73 Pod S w1 ordered peer record K_peer = K_base[:, PEER_ORDER]
(.96770503963216, revalidated here).

Roles:
  colsa      : SA chains of hitting-preserving single-column replacements
               (exact feasible structure over E_j), multi-step column walks,
               column shears and rank-1 lifts, all screened with the
               incremental CodeState/Overlay engine (O(823542) exact updates).
  anneal     : mixed rank-1 sparse edits (+repair of near-feasible states),
               column replacements, row sparse adds, lifts, restarts.
  order      : coordinate-order greedy all-swap descent + iterated local
               search / SA kicks on D7317, peer ordered K and archived codes
               (uses queue candidates from other roles).
  colfull    : complete enumeration + exact evaluation of all feasible
               single-column replacements for selected columns of peer K.
All roles poll peer/own state files (Phase73 Pod E w1, Pod S outputs) and log
every feasible evaluation to outputs/queue/<role>.jsonl; checkpoints every ~5 s.
"""
from __future__ import annotations

import argparse
import itertools
import json
import math
import os
import sys
import time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import p73_lib as P  # noqa: E402
import n21_lib as L  # noqa: E402
import search_util as U  # noqa: E402

OUT = P.OUT
STATE_DIR = P.STATES
QUEUE_DIR = P.QUEUE
TOL = 1e-12


def base_state(role, seed, seconds):
    return {"member": "c7-pod-e/p73-w2", "role": role, "seed": seed,
            "seconds_budget": seconds,
            "started": time.strftime("%Y-%m-%d %H:%M:%S"),
            "started_epoch": time.time(), "deadline_epoch": time.time() + seconds,
            "complete": False, "counts": {}, "best": None, "archive": [],
            "baseline_R_phi": P.BASE_RPHI, "peer_seed_R_phi": P.PEER_RPHI}


class Ctx:
    def __init__(self, role, args, state, start, deadline):
        self.role = role
        self.args = args
        self.state = state
        self.start = start
        self.deadline = deadline
        self.counts = {"proposals": 0, "feasible_evals": 0, "rejected": 0,
                       "order_evals": 0, "peer_imported": 0, "chains": 0}
        self.archive = []
        self.best = None
        self.seen = set()
        self.queue_fp = open(QUEUE_DIR / f"{role}.jsonl", "a")
        self.last_ck = time.time()
        self.last_poll = 0.0
        self.last_queue_scan = 0.0
        self.queue_pos = {}

    def close(self):
        try:
            self.queue_fp.close()
        except Exception:
            pass

    def append_queue(self, rec, src):
        try:
            q = P.compact(rec)
            q["src"] = src
            q["role"] = self.role
            q["ts"] = time.time()
            self.queue_fp.write(json.dumps(q) + "\n")
            self.queue_fp.flush()
        except Exception:
            pass

    def note(self, rec, src="search", add_queue=True):
        """Register an exactly evaluated feasible record (hitting invariant)."""
        if rec is None:
            return
        self.counts["feasible_evals"] += 1
        self.archive = P.add_archive(self.archive, rec)
        if self.best is None or rec["R_phi"] < self.best["R_phi"] - TOL:
            # verify hitting independently before accepting a new best
            rr = L.rref_mod7(np.array(rec["K"], dtype=np.int64))
            bad = L.hitting_bad(rr[0]) if rr is not None else 1
            self.counts["best_hitting_checks"] = self.counts.get("best_hitting_checks", 0) + 1
            if rr is not None and bad == 0:
                self.best = P.compact(rec)
                self.counts["improved"] = self.counts.get("improved", 0) + 1
                P.log(self.role, "*** NEW BEST ***", "Rphi", repr(rec["R_phi"]),
                      "R2", repr(rec["R2"]), "D", rec["D"], "pivots", rec["pivots"])
        if add_queue:
            self.append_queue(rec, src)

    def checkpoint(self, force=False, extra=None):
        now = time.time()
        if force or now - self.last_ck > 5.0:
            self.last_ck = now
            ex = {"queue_len": None}
            if extra:
                ex.update(extra)
            P.write_state(self.role, self.state, self.archive, self.best,
                          self.counts, self.start, self.deadline, extra=ex)

    def poll(self, max_new=3):
        now = time.time()
        if now - self.last_poll < 12.0:
            return
        self.last_poll = now
        try:
            new = P.poll_peer_records(self.seen)[:max_new]
        except Exception as e:
            P.log(self.role, "poll error", repr(e))
            return
        for src, K in new:
            self.counts["peer_candidates"] = self.counts.get("peer_candidates", 0) + 1
            rec = P.record_from_K_full(K, check_hitting=True)
            if rec is None:
                continue
            self.counts["peer_imported"] = self.counts.get("peer_imported", 0) + 1
            self.note(rec, src="peer:" + src)
            P.log(self.role, "peer import", src, "Rphi", repr(rec["R_phi"]),
                  "D", rec["D"], "best", repr(self.best["R_phi"]))

    def pick_base(self, rng, allow_peer=True, prefer_top=20):
        """Pick a starting generator from archive / peer seeds."""
        u = rng.random()
        if allow_peer and u < 0.35:
            return P.PEER_K.copy()
        if allow_peer and u < 0.50:
            return P.BASE_K.copy()
        if self.archive:
            top = min(len(self.archive), prefer_top)
            rec = self.archive[int(rng.integers(0, top))]
            return np.array(rec["K"], dtype=np.int64)
        return P.PEER_K.copy()


def seed_ctx(ctx):
    for nm, K in [("BASE", P.BASE_K), ("PEER", P.PEER_K)]:
        rec = P.record_from_K_full(K)
        if rec is None:
            raise SystemExit("seed evaluation failed " + nm)
        key, _, _ = P.key_of_rows(K)
        ctx.seen.add(key)
        ctx.note(rec, src="seed:" + nm, add_queue=False)
        P.log(ctx.role, "seed", nm, "D", rec["D"], "Rphi", repr(rec["R_phi"]),
              "R2", repr(rec["R2"]), "pivots", rec["pivots"])
    # avoid re-evaluating our own seed queue lines in order role
    ctx.last_poll = time.time()


def eval_state_candidate(ctx, st, src="search", verify_best=True):
    """Exact D/stats evaluation of an overlay-validated CodeState."""
    key, R, piv = P.key_of_rows(st.K)
    if key is None:
        return None
    if key in ctx.seen:
        return None
    ctx.seen.add(key)
    rec = P.record_from_R(R, piv, hit_bad=0)
    ctx.note(rec, src=src)
    return rec


# --------------------------------- colsa role -------------------------------
def role_colsa(ctx, args):
    rng = np.random.default_rng(args.seed)
    movable_groups = [[0, 9, 14], [3, 11, 15], [8, 10, 16],
                      [2, 4, 6, 7, 17, 18], [12, 13, 19]]
    last_log = time.time()
    while time.time() < ctx.deadline:
        ctx.counts["chains"] = ctx.counts.get("chains", 0) + 1
        K0 = ctx.pick_base(rng)
        cur = P.CodeState(K0)
        if cur.bad != 0:
            continue
        rr = L.rref_mod7(cur.K)
        rec0 = P.record_from_R(rr[0], rr[1], hit_bad=0)
        key0, _, _ = P.key_of_rows(cur.K)
        ctx.seen.add(key0)
        cur_val = rec0["R_phi"]
        T0 = float(rng.choice([0.002, 0.004, 0.008, 0.015, 0.03, 0.06]))
        Lsteps = int(rng.choice([120, 180, 260, 360]))
        prof = rng.random()
        est_cache = {}
        chain_acc = 0
        for step in range(Lsteps):
            if time.time() >= ctx.deadline:
                break
            ctx.counts["proposals"] += 1
            ov = cur.overlay()
            kind = rng.random()
            trial_state = None
            if kind < 0.55:
                # single feasible column replacement
                j = int(rng.integers(0, 21))
                est = est_cache.get(j)
                if est is None:
                    est = ov.estruct(j)
                    est_cache[j] = est
                if len(est["Y"]) * 7 ** (7 - est["r"]) <= 1:
                    ctx.counts["noop_col"] = ctx.counts.get("noop_col", 0) + 1
                    continue
                v = ov.sample_feasible(j, rng, est)
                if not np.any(v):
                    continue
                tr = ov.trial_rank1(v, np.eye(21, dtype=np.int64)[j])
                if tr is None:
                    ctx.counts["rejected"] += 1
                    continue
                ov.commit(tr)
                trial_state = ov
            elif kind < 0.80:
                # multi-step column walk (k=2,3), each step feasible
                ksteps = 2 if rng.random() < 0.65 else 3
                ok = True
                for _ in range(ksteps):
                    j = int(rng.integers(0, 21))
                    est = ov.estruct(j)
                    if len(est["Y"]) * 7 ** (7 - est["r"]) <= 1:
                        ok = False
                        break
                    v = ov.sample_feasible(j, rng, est)
                    if not np.any(v) or not ov.apply_col(j, v):
                        ok = False
                        break
                if not ok:
                    ctx.counts["rejected"] += 1
                    continue
                trial_state = ov
            elif kind < 0.90:
                # shear K[:,j] += a K[:,k]
                j, k = rng.choice(21, size=2, replace=False)
                a = int(rng.integers(1, 7))
                u = (a * cur.K[:, int(k)]) % 7
                w = np.zeros(21, dtype=np.int64)
                w[int(j)] = 1
                if not ov.apply_rank1(u, w):
                    ctx.counts["rejected"] += 1
                    continue
                trial_state = ov
            else:
                # rank-1 lift K += u w^T with sparse support 2..4
                u = rng.integers(0, 7, size=7)
                if not np.any(u):
                    continue
                supp = int(rng.integers(2, 5))
                cols = rng.choice(21, size=supp, replace=False)
                w = np.zeros(21, dtype=np.int64)
                w[cols] = rng.integers(1, 7, size=supp)
                if not ov.apply_rank1(u, w):
                    ctx.counts["rejected"] += 1
                    continue
                trial_state = ov
            # finalize trial to CodeState
            if isinstance(trial_state, P.Overlay):
                st2 = trial_state.to_state()
                if st2 is None:
                    ctx.counts["rejected"] += 1
                    continue
            else:
                continue
            rec = eval_state_candidate(ctx, st2, src="colsa")
            if rec is None:
                continue
            d = rec["R_phi"] - cur_val
            T = T0 * (1.0 - step / max(1, Lsteps)) + 2e-4
            if d < 0 or rng.random() < math.exp(-min(d / T, 50.0)):
                cur = st2
                cur_val = rec["R_phi"]
                est_cache = {}
                chain_acc += 1
                ctx.counts["accepted"] = ctx.counts.get("accepted", 0) + 1
            now = time.time()
            ctx.checkpoint()
            if now - last_log > 15.0:
                last_log = now
                P.log(ctx.role, "chain", ctx.counts["chains"], "step", step,
                      "cur", round(cur_val, 9), "best", round(ctx.best["R_phi"], 9),
                      "chain_acc", chain_acc, "counts", ctx.counts)
            ctx.poll(max_new=2)
        P.log(ctx.role, "chain end", ctx.counts["chains"], "chain_acc", chain_acc,
              "best", repr(ctx.best["R_phi"]), "D", ctx.best["D"])
        ctx.checkpoint(force=True)


# -------------------------------- anneal role --------------------------------
def repair_overlay(ctx, ov, rng, maxsteps=4, tries=4):
    """Try to repair a non-hitting overlay by greedy random column edits."""
    for _ in range(maxsteps):
        bad0 = ov.bad_count()
        if bad0 == 0:
            return True
        best_tr = None
        for _t in range(tries):
            j = int(rng.integers(0, 21))
            mode = rng.random()
            if mode < 0.5:
                v = rng.integers(0, 7, size=7)
            elif mode < 0.8:
                k = int(rng.integers(0, 21))
                v = (int(rng.integers(1, 7)) * ov.Kmod[:, k]) % 7
            else:
                v = rng.integers(0, 7, size=7)
            if not np.any(v):
                continue
            w = np.zeros(21, dtype=np.int64)
            w[j] = 1
            tr = ov.trial_rank1(v, w, require_bad0=False)
            if tr is None:
                continue
            if tr["newbad"] < bad0 and (best_tr is None or tr["newbad"] < best_tr["newbad"]):
                best_tr = tr
                if tr["newbad"] == 0:
                    break
        if best_tr is None:
            return False
        ov.commit(best_tr)
    return ov.bad_count() == 0


def role_anneal(ctx, args):
    rng = np.random.default_rng(args.seed)
    last_log = time.time()
    while time.time() < ctx.deadline:
        ctx.counts["chains"] = ctx.counts.get("chains", 0) + 1
        cur = P.CodeState(ctx.pick_base(rng))
        if cur.bad != 0:
            continue
        rr = L.rref_mod7(cur.K)
        rec0 = P.record_from_R(rr[0], rr[1], hit_bad=0)
        cur_val = rec0["R_phi"]
        T0 = float(rng.choice([0.004, 0.008, 0.015, 0.03, 0.06, 0.1]))
        Lsteps = int(rng.choice([100, 160, 240]))
        for step in range(Lsteps):
            if time.time() >= ctx.deadline:
                break
            ctx.counts["proposals"] += 1
            ov = cur.overlay()
            kind = rng.random()
            if kind < 0.38:
                # single-entry edit K[i,j]+=d
                i = int(rng.integers(0, 7)); j = int(rng.integers(0, 21))
                d = int(rng.integers(1, 7))
                u = np.zeros(7, dtype=np.int64); u[i] = d
                w = np.zeros(21, dtype=np.int64); w[j] = 1
                tr = ov.trial_rank1(u, w, require_bad0=False)
            elif kind < 0.55:
                # row sparse add
                i = int(rng.integers(0, 7))
                kk = int(rng.choice([1, 2, 3, 4]))
                cols = rng.choice(21, size=kk, replace=False)
                u = np.zeros(7, dtype=np.int64); u[i] = int(rng.integers(1, 7))
                w = np.zeros(21, dtype=np.int64)
                w[cols] = rng.integers(1, 7, size=kk)
                tr = ov.trial_rank1(u, w, require_bad0=False)
            elif kind < 0.72:
                # rank-1 lift u random, w sparse 2..4
                u = rng.integers(0, 7, size=7)
                supp = int(rng.integers(2, 5))
                cols = rng.choice(21, size=supp, replace=False)
                w = np.zeros(21, dtype=np.int64); w[cols] = rng.integers(1, 7, size=supp)
                tr = ov.trial_rank1(u, w, require_bad0=False)
            elif kind < 0.88:
                # feasible column replacement
                j = int(rng.integers(0, 21))
                est = ov.estruct(j)
                if len(est["Y"]) * 7 ** (7 - est["r"]) <= 1:
                    continue
                v = ov.sample_feasible(j, rng, est)
                w = np.zeros(21, dtype=np.int64); w[j] = 1
                tr = ov.trial_rank1(v, w, require_bad0=False)
            else:
                # double entry edit
                i1 = int(rng.integers(0, 7)); j1 = int(rng.integers(0, 21))
                i2 = int(rng.integers(0, 7)); j2 = int(rng.integers(0, 21))
                d1 = int(rng.integers(1, 7)); d2 = int(rng.integers(1, 7))
                u1 = np.zeros(7, dtype=np.int64); u1[i1] = d1
                w1 = np.zeros(21, dtype=np.int64); w1[j1] = 1
                tr = ov.trial_rank1(u1, w1, require_bad0=False)
                if tr is None:
                    continue
                if tr["newbad"] == 0:
                    ov.commit(tr)
                else:
                    if tr["newbad"] <= 800 and rng.random() < 0.15:
                        ov.commit(tr)
                        p = repair_overlay(ctx, ov, rng, maxsteps=2, tries=3)
                        ctx.counts["repairs"] = ctx.counts.get("repairs", 0) + 1
                        if not p:
                            continue
                    else:
                        continue
                u2 = np.zeros(7, dtype=np.int64); u2[i2] = d2
                w2 = np.zeros(21, dtype=np.int64); w2[j2] = 1
                tr2 = ov.trial_rank1(u2, w2, require_bad0=False)
                if tr2 is None:
                    continue
                tr = tr2
            if tr is None:
                ctx.counts["rejected"] += 1
                continue
            if tr["newbad"] != 0:
                # near-feasible repair attempt
                if tr["newbad"] <= 600 and rng.random() < 0.30:
                    ctx.counts["repairs"] = ctx.counts.get("repairs", 0) + 1
                    ov.commit(tr)
                    ok = repair_overlay(ctx, ov, rng, maxsteps=4, tries=4)
                    if not ok:
                        ctx.counts["repair_failed"] = ctx.counts.get("repair_failed", 0) + 1
                        ctx.counts["rejected"] += 1
                        continue
                    ctx.counts["repair_ok"] = ctx.counts.get("repair_ok", 0) + 1
                else:
                    ctx.counts["rejected"] += 1
                    continue
            else:
                ov.commit(tr)
            st2 = ov.to_state()
            if st2 is None:
                ctx.counts["rejected"] += 1
                continue
            rec = eval_state_candidate(ctx, st2, src="anneal")
            if rec is None:
                continue
            d = rec["R_phi"] - cur_val
            T = T0 * (1.0 - step / max(1, Lsteps)) + 2e-4
            if d < 0 or rng.random() < math.exp(-min(d / T, 50.0)):
                cur = st2
                cur_val = rec["R_phi"]
                ctx.counts["accepted"] = ctx.counts.get("accepted", 0) + 1
            now = time.time()
            ctx.checkpoint()
            if now - last_log > 15.0:
                last_log = now
                P.log(ctx.role, "chain", ctx.counts["chains"], "step", step,
                      "cur", round(cur_val, 9), "best", round(ctx.best["R_phi"], 9),
                      "counts", ctx.counts)
            ctx.poll(max_new=2)
        P.log(ctx.role, "chain end", ctx.counts["chains"], "best",
              repr(ctx.best["R_phi"]), "D", ctx.best["D"])
        ctx.checkpoint(force=True)


# --------------------------------- order role -------------------------------
def swap_descent(oe, perm, ctx, max_iter=12, allow_insert=True):
    """Greedy best-improvement descent: all 210 swaps, then all 420 insertions
    (and optionally reversals). Returns (best_perm, best_val, improved)."""
    perm = list(perm)
    cur = oe.rphi(perm)
    ctx.counts["order_evals"] = ctx.counts.get("order_evals", 0) + 1
    for it in range(max_iter):
        best_v = cur
        best_q = None
        for i in range(21):
            for j in range(i + 1, 21):
                q = perm[:]
                q[i], q[j] = q[j], q[i]
                v = oe.rphi(q)
                ctx.counts["order_evals"] = ctx.counts.get("order_evals", 0) + 1
                if v < best_v - 1e-13:
                    best_v = v; best_q = q
        if best_q is None and allow_insert:
            for i in range(21):
                for j in range(21):
                    if i == j:
                        continue
                    q = perm[:]
                    x = q.pop(i); q.insert(j, x)
                    v = oe.rphi(q)
                    ctx.counts["order_evals"] = ctx.counts.get("order_evals", 0) + 1
                    if v < best_v - 1e-13:
                        best_v = v; best_q = q
        if best_q is None:
            break
        perm = best_q
        cur = best_v
    return perm, cur, cur < oe.rphi(list(range(21))) - 1e-13


def order_candidate(ctx, Kbase, perm_or_eval, src):
    """Record ordered K = Kbase[:, perm] as full exact candidate."""
    Kord = np.asarray(Kbase, dtype=np.int64)[:, perm_or_eval]
    rec = P.record_from_K_full(Kord, check_hitting=True)
    if rec is None:
        return False
    key, _, _ = P.key_of_rows(Kord)
    if key in ctx.seen:
        return False
    ctx.seen.add(key)
    ctx.note(rec, src=src)
    return True


def role_order(ctx, args):
    rng = np.random.default_rng(args.seed)
    # start with greedy full descent on PEER_K and BASE_K
    bases = [("PEER", P.PEER_K), ("BASE", P.BASE_K)]
    best_orders = {}
    for nm, K in bases:
        D, wt = L.buildD(K)
        oe = P.OrderEvaluator(D, wt)
        perm, val, improved = swap_descent(oe, list(range(21)), ctx)
        best_orders[nm] = (perm, val)
        P.log(ctx.role, "greedy descent", nm, "val", repr(val), "perm", perm)
        order_candidate(ctx, K, perm, src="order:greedy:" + nm)
        ctx.checkpoint(force=True)
    # iterate: ILS kicks + queue candidates + peer seeds
    last_qscan = 0.0
    last_log = time.time()
    iteration = 0
    while time.time() < ctx.deadline:
        iteration += 1
        ctx.poll(max_new=2)
        # refresh bases from archive best (may include new codes from others)
        cand_pool = []
        for r in ctx.archive[:12]:
            cand_pool.append((r["R_phi"], np.array(r["K"], dtype=np.int64), "arch"))
        if not cand_pool:
            cand_pool = [(ctx.best["R_phi"], P.PEER_K, "peer")]
        # pick base: lowest-Rphi archive record with some randomness among top 6
        cand_pool.sort(key=lambda x: x[0])
        idx = int(rng.integers(0, min(6, len(cand_pool))))
        rphi_b, Kb, tag = cand_pool[idx]
        keyb, Rb, pivb = P.key_of_rows(Kb)
        D, wt = L.buildD(Rb)
        oe = P.OrderEvaluator(D, wt)
        if tag == "arch" and rng.random() < 0.55 and rphi_b > ctx.best["R_phi"] - 1e-9:
            # maybe random-kick best order first
            pass
        if rng.random() < 0.45:
            # ILS: kick current natural order with 2-4 random swaps then descend
            perm = list(range(21))
            for _ in range(int(rng.integers(2, 5))):
                i, j = rng.choice(21, size=2, replace=False)
                perm[int(i)], perm[int(j)] = perm[int(j)], perm[int(i)]
            perm, val, _ = swap_descent(oe, perm, ctx, max_iter=8)
        else:
            # SA chain on orders of this base
            perm = list(range(21))
            cur = oe.rphi(perm)
            ctx.counts["order_evals"] += 1
            bp = perm[:]; bv = cur
            T0 = float(rng.choice([0.003, 0.006, 0.012, 0.02]))
            for stp in range(int(rng.choice([150, 250, 350]))):
                if time.time() >= ctx.deadline:
                    break
                q = perm[:]
                typ = rng.random()
                if typ < 0.45:
                    i, j = rng.choice(21, size=2, replace=False)
                    q[int(i)], q[int(j)] = q[int(j)], q[int(i)]
                elif typ < 0.75:
                    i = int(rng.integers(0, 21)); j = int(rng.integers(0, 21))
                    x = q.pop(i); q.insert(j, x)
                elif typ < 0.9:
                    i, j = sorted(rng.choice(21, size=2, replace=False))
                    q[i:int(j) + 1] = reversed(q[i:int(j) + 1])
                else:
                    i = int(rng.integers(0, 21)); j = int(rng.integers(0, 21))
                    k = int(rng.integers(1, 6)); x = q[i:i + k]; del q[i:i + k]
                    j = min(j, len(q)); q[j:j] = x
                v = oe.rphi(q)
                ctx.counts["order_evals"] += 1
                T = T0 * (1.0 - stp / 350.0) + 1e-5
                if v < cur or rng.random() < math.exp(-min((v - cur) / T, 50.0)):
                    perm = q; cur = v
                    if v < bv - 1e-13:
                        bv = v; bp = q[:]
            perm, val = bp, bv
            if val < rphi_b - 1e-10:
                # polish with descent
                perm, val, _ = swap_descent(oe, perm, ctx, max_iter=5)
        if val < rphi_b - 1e-10:
            order_candidate(ctx, Rb, perm, src="order:" + tag)
            P.log(ctx.role, "order improved", tag, repr(rphi_b), "->", repr(val),
                  "best", repr(ctx.best["R_phi"]), "D", ctx.best["D"])
        ctx.checkpoint()
        now = time.time()
        if now - last_log > 15.0:
            last_log = now
            P.log(ctx.role, "iter", iteration, "evals", ctx.counts["order_evals"],
                  "best", repr(ctx.best["R_phi"]), "D", ctx.best["D"], "counts", ctx.counts)
    P.log(ctx.role, "DONE best", repr(ctx.best["R_phi"]), "D", ctx.best["D"],
          "counts", ctx.counts)


# -------------------------------- colfull role ------------------------------
def enumerate_feasible(st):
    r = st["r"]
    if r == 0:
        return
    Y = st["Y"]; free = st["free"]; R = st["R"]; pb = st["pb"]; inv = st["inv"]
    for y in Y:
        for fv in itertools.product(range(7), repeat=len(free)):
            v = np.zeros(7, dtype=np.int64)
            if free:
                v[free] = fv
            z = (inv @ y) % 7
            if free:
                v[list(pb)] = (z - (R[:, free] @ v[free])) % 7
            else:
                v[list(pb)] = z % 7
            yield v


def role_colfull(ctx, args):
    cols = [int(x) for x in args.cols.split(",")] if args.cols else [0, 9, 8, 10, 16]
    base_K = P.PEER_K.copy()
    ov0 = P.CodeState(base_K).overlay()
    last_log = time.time()
    for j in cols:
        est = ov0.estruct(j)
        nsol = len(est["Y"]) * 7 ** (7 - est["r"])
        cj = {"E": int(len(np.flatnonzero((ov0.total == 1) & ov0.get_hit(j)))),
              "r": est["r"], "nsol": nsol, "tested": 0, "feasible": 0,
              "best_R_phi": None, "best_K": None}
        ctx.state.setdefault("colfull", {})[str(j)] = cj
        for v in enumerate_feasible(est):
            if time.time() >= ctx.deadline:
                break
            if not np.any(v):
                continue
            ctx.counts["proposals"] += 1
            tr = ov0.trial_rank1(v, np.eye(21, dtype=np.int64)[j])
            if tr is None:
                continue
            cj["tested"] += 1
            ctx.counts["colfull_tested"] = ctx.counts.get("colfull_tested", 0) + 1
            key, R, piv = P.key_of_rows(tr["Kmod"])
            if key is None:
                continue
            cj["feasible"] += 1
            if key in ctx.seen:
                continue
            ctx.seen.add(key)
            rec = P.record_from_R(R, piv, hit_bad=0)
            if cj["best_R_phi"] is None or rec["R_phi"] < cj["best_R_phi"]:
                cj["best_R_phi"] = rec["R_phi"]
            ctx.note(rec, src="colfull")
            now = time.time()
            ctx.checkpoint()
            if now - last_log > 15.0:
                last_log = now
                P.log(ctx.role, "col", j, "tested", cj["tested"], "feas",
                      cj["feasible"], "bestcol", cj["best_R_phi"],
                      "globalbest", ctx.best["R_phi"], ctx.best["D"])
                ctx.poll(max_new=1)
        P.log(ctx.role, "column", j, "done E", cj["E"], "r", cj["r"],
              "nsol", nsol, "tested", cj["tested"], "feasible", cj["feasible"],
              "bestcol", cj["best_R_phi"], "globalbest", repr(ctx.best["R_phi"]))
        ctx.checkpoint(force=True)
        if time.time() >= ctx.deadline:
            break
    P.log(ctx.role, "DONE best", repr(ctx.best["R_phi"]), "D", ctx.best["D"],
          "counts", ctx.counts)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--role", required=True)
    ap.add_argument("--seconds", type=float, default=90.0)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--cols", default=None)
    args = ap.parse_args()
    role = args.role
    start = time.time()
    deadline = start + args.seconds
    state = base_state(role, args.seed, args.seconds)
    ctx = Ctx(role, args, state, start, deadline)
    seed_ctx(ctx)
    P.log(role, "START seconds", args.seconds, "seed", args.seed,
          "best", repr(ctx.best["R_phi"]), "D", ctx.best["D"])
    ctx.checkpoint(force=True)
    try:
        if role.startswith("colsa"):
            role_colsa(ctx, args)
        elif role.startswith("anneal"):
            role_anneal(ctx, args)
        elif role.startswith("order"):
            role_order(ctx, args)
        elif role.startswith("colfull"):
            role_colfull(ctx, args)
        else:
            raise SystemExit("unknown role " + role)
    except Exception as e:
        import traceback
        traceback.print_exc()
        ctx.state["error"] = repr(e)
        ctx.checkpoint(force=True)
        raise
    ctx.checkpoint(force=True)
    state["complete"] = True
    P.write_state(role, state, ctx.archive, ctx.best, ctx.counts, start,
                  deadline, extra={"complete_true": True})
    ctx.close()
    P.log(role, "DONE elapsed", round(time.time() - start, 2), "best",
          repr(ctx.best["R_phi"]), "D", ctx.best["D"], "archive_len",
          len(ctx.archive), "counts", ctx.counts)
    P.log(role, "FINAL_COUNTS " + json.dumps(ctx.counts, sort_keys=True))


if __name__ == "__main__":
    main()
