#!/usr/bin/env python3
r"""03_search_p74.py -- Phase74 Pod E w1 deep multi-start search from the
ORDERED n21 D7317 record (R_phi .9677050396321487, D 7317, rank7, bad0/823542).

Roles:
  order1 : exhaustive full-neighbourhood greedy descent (210 swaps + 420
           insertions) from best-biased ILS kicks and random permutations;
           fast C++ order evaluator (liborder_eval.dylib), exact Python stats
           on every new order best.
  order2 : long simulated-annealing chains in coordinate-permutation space
           (swap / insertion / reversal / block moves) + descent polish.
  order3 : hybrid wide multi-start (SA rounds + full descent + block moves),
           and order optimisation of top archived codes from peer workers.
  colsa1/colsa2 : SA chains of hitting-preserving column replacements
           (corrected exact feasible structure), multi-step column walks,
           column shears, rank-1 sparse lifts, row sparse adds; incremental
           exact CodeState/OverlayFast screening; fast exact D/stats.
  colorder1 : column-replacement SA with adjacent-swap/insertion order polish
           of promising candidates (fast C++ order evaluator).
  colfull1/colfull2 : complete enumeration + exact evaluation of every
           nonzero feasible single-column replacement of the ordered record
           for the low-count columns (total 5966 candidates split ~3k each).
  anneal1 : mixed wide SA / evolution (single/double entry edits, row sparse
           adds, rank-1 lifts, shears, feasible column replacements, archive
           row/column crossover, wide kicks) with greedy bad-count repair.

All exact evaluations: RREF rank 7, overlay exact hitting invariant (rechecked
via staged hitting_bad on new bests), D via 10+11 MITM (buildD_fast), prefix
trie stats via n21_lib.stats_from_D (phi_fast exact on [1/3,1]).
Every feasible evaluation is appended to outputs/queue/<role>.jsonl;
checkpoints every ~5-10 s to outputs/states/state_<role>.json.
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
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import n21_lib as L  # noqa: E402
import search_util as U  # noqa: E402
import p73_lib as P  # noqa: E402
import p76_lib as M  # noqa: E402
import p74_search_util as SU  # noqa: E402

log = M.log
OUT = M.OUT
STATES = M.STATES
HIST = OUT / "history"
HIST.mkdir(parents=True, exist_ok=True)


def full_gauge(K0, rng, full=False):
    """Random-gauge restart: column permutation, plus (full=True) random
    sign flips diag(s), s_j in {+1,-1} (mod 7: 1 or 6).  Together with the
    RREF that CodeState/eval_K apply (row GL(7,7) canonicalisation) this
    samples the GL(7,7) row-basis x sign x column-permutation gauge orbit of the code.
    Column permutations relabel coordinate order (a fresh wide-order start);
    sign flips map D coordinatewise by +-1 and preserve the trie R_phi/R2
    exactly.  Non-sign scalars are NOT used: they move codeword values
    3,4 out of the hitting set."""
    A0 = np.array(K0, dtype=np.int64) % 7
    K = A0[:, rng.permutation(A0.shape[1])]
    if full:
        # random GL(7,7) row basis built from elementary row operations
        G = np.eye(7, dtype=np.int64)
        for _ in range(24):
            op = int(rng.integers(0, 3))
            if op == 0:
                i, j = rng.choice(7, size=2, replace=False)
                d = int(rng.integers(1, 7))
                G[i] = (G[i] + d * G[j]) % 7
            elif op == 1:
                i = int(rng.integers(0, 7))
                d = int(rng.integers(2, 7))
                G[i] = (G[i] * d) % 7
            else:
                i, j = rng.choice(7, size=2, replace=False)
                G[[i, j]] = G[[j, i]]
        K = (G @ K) % 7
        # random sign flips of coordinates (the full sign subgroup of the gauge)
        sgn = rng.choice(np.array([1, 6], dtype=np.int64), size=K.shape[1])
        K = (K * sgn[None, :]) % 7
    return K


def base_state(role, seed, seconds, extra=None):
    st = {"member": "c7-pod-e/p80-w1", "role": role, "seed": int(seed),
          "seconds_budget": float(seconds),
          "started": time.strftime("%Y-%m-%d %H:%M:%S"),
          "started_epoch": time.time(),
          "deadline_epoch": time.time() + float(seconds),
          "complete": False, "best": None, "archive": []}
    if extra:
        st.update(extra)
    return st


def write_hist(role, rec, tag):
    try:
        with open(HIST / f"{role}.jsonl", "a") as f:
            q = L.compact(rec)
            q["tag"] = tag
            q["ts"] = time.time()
            f.write(json.dumps(q) + "\n")
    except Exception:
        pass


def consider(role, rec, archive, best, counts, queue, src="search"):
    """Archive a fresh exact record and update best (strict float improvement)."""
    if rec is None:
        return best
    archive.add(rec)
    if best is None or rec["R_phi"] < best["R_phi"] - 1e-15:
        # independent staged hitting recheck on a new best
        rr = L.rref_mod7(np.array(rec["K"], dtype=np.int64))
        bad = L.hitting_bad(rr[0]) if rr is not None else -1
        counts["best_hitting_checks"] = counts.get("best_hitting_checks", 0) + 1
        if rr is not None and bad == 0 and tuple(rr[1]) == tuple(rec["pivots"]):
            best = L.compact(rec)
            counts["improved"] = counts.get("improved", 0) + 1
            log(role, "*** NEW BEST ***", "Rphi", repr(best["R_phi"]),
                "R2", repr(best["R2"]), "D", best["D"], "pivots", best["pivots"],
                "K", best["K"])
            write_hist(role, best, "new_best_" + src)
    return best


def poll_peers(role, archive, best, counts, queue):
    """Import top archive records from peer worker states; exact-check a
    peer record that would improve our best."""
    n_imp = 0
    recs = M.read_peer_records(role, max_per_file=12)
    for r in recs:
        if not isinstance(r, dict) or "K" not in r:
            continue
        kk = M.key_of_rec(r)
        if kk in archive.keys:
            continue
        archive.add_raw(r)
        n_imp += 1
        if best is None or float(r.get("R_phi", 1e9)) < best["R_phi"] - 1e-15:
            rec2 = M.eval_K(np.array(r["K"], dtype=np.int64), check_hitting=True)
            if rec2 is not None and rec2["R_phi"] < best["R_phi"] - 1e-15:
                best = L.compact(rec2)
                counts["improved"] = counts.get("improved", 0) + 1
                log(role, "*** PEER NEW BEST ***", "Rphi", repr(best["R_phi"]),
                    "R2", repr(best["R2"]), "D", best["D"])
                write_hist(role, best, "peer_new_best")
    counts["peer_imports"] = counts.get("peer_imports", 0) + n_imp
    return best


def pick_base(role, rng, archive, best, baseline_rec, first=False):
    r = rng.random()
    if first or r < 0.10:
        return M.ORDERED_BASELINE.copy()
    if best is not None and r < 0.45:
        return np.array(best["K"], dtype=np.int64)
    if archive.items:
        top = min(len(archive.items), 25)
        idx = int(rng.integers(0, top))
        if rng.random() < 0.3:
            idx = int(rng.integers(0, len(archive.items)))
        return np.array(archive.items[idx]["K"], dtype=np.int64)
    return np.array(baseline_rec["K"], dtype=np.int64)


# =============================== order workers ==============================
def order_moves(rng, typ=None):
    """Return a single random permutation move as a function on a list."""
    if typ is None:
        typ = rng.random()
    if typ < 0.45:
        i, j = rng.choice(21, size=2, replace=False)
        i = int(i); j = int(j)
        def f(q):
            q[i], q[j] = q[j], q[i]
    elif typ < 0.75:
        i = int(rng.integers(0, 21)); j = int(rng.integers(0, 21))
        def f(q):
            x = q.pop(i); q.insert(j, x)
    elif typ < 0.90:
        i, j = sorted(int(x) for x in rng.choice(21, size=2, replace=False))
        def f(q):
            q[i:j + 1] = reversed(q[i:j + 1])
    else:
        i = int(rng.integers(0, 21)); j = int(rng.integers(0, 21))
        k = int(rng.integers(1, 6))
        def f(q):
            x = q[i:i + k]; del q[i:i + k]
            jj = min(j, len(q)); q[jj:jj] = x
    return f


def full_descent(fo, perm, counts, deadline, max_steps=60, min_impr=1e-13):
    """Best-improvement descent: all 210 swaps, then all 420 insertions."""
    perm = list(perm)
    cur = fo.rphi(perm)
    counts["order_evals"] = counts.get("order_evals", 0) + 1
    for _ in range(max_steps):
        if time.time() >= deadline:
            break
        best_v = cur
        best_q = None
        for i in range(21):
            for j in range(i + 1, 21):
                q = perm[:]
                q[i], q[j] = q[j], q[i]
                v = fo.rphi(q)
                counts["order_evals"] = counts.get("order_evals", 0) + 1
                if v < best_v - min_impr:
                    best_v = v; best_q = q
        if best_q is None:
            for i in range(21):
                for j in range(21):
                    if i == j:
                        continue
                    q = perm[:]
                    x = q.pop(i); q.insert(j, x)
                    v = fo.rphi(q)
                    counts["order_evals"] = counts.get("order_evals", 0) + 1
                    if v < best_v - min_impr:
                        best_v = v; best_q = q
        if best_q is None:
            break
        perm = best_q
        cur = best_v
    return perm, cur


def adj_descent(fo, perm, counts, max_steps=10, min_impr=1e-13):
    """Greedy adjacent-swap descent on a coordinate order (20 evals/step)."""
    perm = list(perm)
    cur = fo.rphi(perm)
    counts["order_evals"] = counts.get("order_evals", 0) + 1
    for _ in range(max_steps):
        best_v = cur; best_q = None
        for i in range(20):
            q = perm[:]
            q[i], q[i + 1] = q[i + 1], q[i]
            v = fo.rphi(q)
            counts["order_evals"] = counts.get("order_evals", 0) + 1
            if v < best_v - min_impr:
                best_v = v; best_q = q
        if best_q is None:
            break
        perm = best_q; cur = best_v
    return perm, cur


def wide_descent_t(fo, perm, counts, deadline, max_sweeps=2, tol=1e-12):
    """Best-improvement descent over all 820 wide order neighbours with deadline."""
    o = list(perm)
    cur = fo.rphi(o)
    counts["order_evals"] = counts.get("order_evals", 0) + 1
    for _ in range(max_sweeps):
        if time.time() >= deadline:
            break
        best_v = cur
        best_o = None
        for q in SU.wide_neighbors(o):
            if time.time() >= deadline:
                break
            v = fo.rphi(q)
            counts["order_evals"] = counts.get("order_evals", 0) + 1
            if v < best_v - tol:
                best_v = v
                best_o = q
        if best_o is None:
            break
        o = best_o
        cur = best_v
    return o, cur


class OrderCtx:
    def __init__(self, K, archive, counts, queue, role, best, deadline):
        rr = L.rref_mod7(K)
        self.K = rr[0]
        self.D, self.wt = M.buildD_fast(self.K)
        self.fo = M.FastOrderEval(self.D, self.wt)
        self.best_perm = list(range(21))
        self.best_val = self.fo.rphi(self.best_perm)
        counts["order_evals"] = counts.get("order_evals", 0) + 1
        self.role = role
        self.archive = archive
        self.counts = counts
        self.queue = queue
        self.best = best
        self.deadline = deadline
        self.base_key = tuple(tuple(int(x) for x in row) for row in self.K.tolist())
        self.last_exact = self.best_val
        self.n_impr = 0

    def note_fast(self, perm, val, src):
        """If fast val beats best_perm, record exact candidate."""
        if val < self.best_val - 1e-12:
            self.best_val = val
            self.best_perm = list(perm)
            self.n_impr += 1
            rec = M.order_record(self.K, perm)
            if rec is None:
                return
            self.counts["feasible_evals"] = self.counts.get("feasible_evals", 0) + 1
            self.queue.write(rec, src + ":order")
            self.archive.add(rec)
            self.best = consider(self.role, rec, self.archive, self.best,
                                 self.counts, self.queue, src=src)
            log(self.role, "order improved", src, "fast", repr(val),
                "exact", repr(rec["R_phi"]), "D", rec["D"],
                "perm", list(perm))


def role_order(role, args, deadline, start, state, archive, best, counts, queue):
    rng = np.random.default_rng(args.seed)
    variant = role  # order1 / order2 / order3
    ctx = None
    peer_ctx = {}
    last_ck = time.time(); last_poll = time.time(); last_log = time.time()
    it = 0
    cur_best_exact = best["R_phi"] if best else 1e9
    while time.time() < deadline:
        it += 1
        # refresh baseline context (rebuild occasionally so fresh archive bases work)
        if ctx is None:
            ctx = OrderCtx(M.ORDERED_BASELINE, archive, counts, queue, role, best, deadline)
            # if global best came from an ordered form already, try it as start too
            if best is not None:
                bo = best.get("order_perm")
                if bo and tuple(best["pivots"]) == tuple(M.BASELINE_PIVOTS) and len(bo) == 21:
                    v = ctx.fo.rphi(bo)
                    counts["order_evals"] += 1
                    if v < ctx.best_val - 1e-12:
                        ctx.best_val = v; ctx.best_perm = list(bo)
        # choose base: mostly the ordered baseline; sometimes a top archive code
        use_peer = False
        if archive.items and rng.random() < 0.22:
            top = min(len(archive.items), 8)
            cand = archive.items[int(rng.integers(0, top))]
            if np.array(cand["K"]) is not None:
                keyc = M.key_of_rec(cand)
                base_key0 = tuple(tuple(int(x) for x in row) for row in ctx.K.tolist())
                if keyc != base_key0 and tuple(cand["pivots"]) is not None:
                    if keyc not in peer_ctx:
                        Kb = np.array(cand["K"], dtype=np.int64)
                        try:
                            peer_ctx[keyc] = OrderCtx(Kb, archive, counts, queue, role,
                                                      best, deadline)
                        except Exception:
                            peer_ctx[keyc] = None
                    if peer_ctx.get(keyc) is not None:
                        o = peer_ctx[keyc]
                        o.best = best
                        o.archive = archive
                        o.best_val = o.fo.rphi(o.best_perm)
                        o.deadline = deadline
                        use_peer = True
                        octx = o
        if not use_peer:
            octx = ctx
            octx.best = best
            octx.archive = archive
            octx.deadline = deadline
        fo = octx.fo
        bp = octx.best_perm
        if variant == "order1":
            # ILS: 70% kick from best, 30% random start; full descent
            if rng.random() < 0.70:
                perm = list(bp)
                k = int(rng.choice([1, 2, 2, 3, 4, 5]))
                for _ in range(k):
                    f = order_moves(rng)
                    f(perm)
            else:
                perm = rng.permutation(21).tolist()
            counts["order_restarts"] = counts.get("order_restarts", 0) + 1
            perm, val = full_descent(fo, perm, counts, deadline, max_steps=50)
            octx.note_fast(perm, val, "ils_full")
        elif variant == "order2":
            # long SA chain
            if rng.random() < 0.55:
                perm = list(bp)
            elif rng.random() < 0.35:
                perm = rng.permutation(21).tolist()
            else:
                perm = list(range(21))
            cur = fo.rphi(perm); counts["order_evals"] += 1
            bv = cur; bperm = perm[:]
            steps = int(rng.choice([1500, 2500, 3500, 5000]))
            T0 = float(rng.choice([0.001, 0.002, 0.004, 0.008, 0.015, 0.03]))
            for stp in range(steps):
                if time.time() >= deadline:
                    break
                q = perm[:]
                f = order_moves(rng)
                f(q)
                v = fo.rphi(q)
                counts["order_evals"] += 1
                T = T0 * (1.0 - stp / max(1, steps)) + 1e-5
                if v < cur or rng.random() < math.exp(-min((v - cur) / T, 60.0)):
                    perm = q; cur = v
                    if v < bv - 1e-13:
                        bv = v; bperm = q[:]
            counts["order_evals"] += 1
            octx.note_fast(bperm, bv, "sa_long")
            # polish if promising
            if bv < octx.best_val + 2e-4:
                perm2, val2 = adj_descent(fo, bperm, counts, max_steps=12)
                octx.note_fast(perm2, val2, "sa_adj")
        else:
            # order3 hybrid: alternate SA short chains and full descents
            u = rng.random()
            if u < 0.55:
                perm = list(bp) if rng.random() < 0.5 else rng.permutation(21).tolist()
                cur = fo.rphi(perm); counts["order_evals"] += 1
                bv = cur; bperm = perm[:]
                steps = int(rng.choice([400, 800, 1200, 2000]))
                T0 = float(rng.choice([0.002, 0.005, 0.01, 0.02]))
                for stp in range(steps):
                    if time.time() >= deadline:
                        break
                    q = perm[:]
                    f = order_moves(rng)
                    f(q)
                    v = fo.rphi(q)
                    counts["order_evals"] += 1
                    T = T0 * (1.0 - stp / max(1, steps)) + 1e-5
                    if v < cur or rng.random() < math.exp(-min((v - cur) / T, 60.0)):
                        perm = q; cur = v
                        if v < bv - 1e-13:
                            bv = v; bperm = q[:]
                counts["order_evals"] += 1
                octx.note_fast(bperm, bv, "hybrid_sa")
                if bv < octx.best_val + 3e-4:
                    p2, v2 = adj_descent(fo, bperm, counts, max_steps=12)
                    octx.note_fast(p2, v2, "hybrid_adj")
                    if v2 < octx.best_val:
                        p3, v3 = full_descent(fo, p2, counts, deadline, max_steps=15)
                        octx.note_fast(p3, v3, "hybrid_full")
            else:
                # full descent from kicked best or random
                if rng.random() < 0.6:
                    perm = list(bp)
                    for _ in range(int(rng.integers(1, 6))):
                        order_moves(rng)(perm)
                else:
                    perm = rng.permutation(21).tolist()
                counts["order_restarts"] = counts.get("order_restarts", 0) + 1
                perm, val = full_descent(fo, perm, counts, deadline, max_steps=40)
                octx.note_fast(perm, val, "hybrid_full2")
        # background housekeeping
        now = time.time()
        if now - last_poll > 12.0:
            last_poll = now
            best = poll_peers(role, archive, octx.best, counts, queue)
            ctx.best = best; octx.best = best
        if now - last_ck > 8.0:
            last_ck = now
            b = octx.best
            M.save_state(role, state, archive, b, counts, start, deadline,
                         extra={"order_evals": counts.get("order_evals", 0),
                                "base_key": octx.base_key, "best_perm": octx.best_perm})
        if now - last_log > 20.0:
            last_log = now
            log(role, "iter", it, "base_rphi", round(octx.fo.rphi(list(range(21))), 9),
                "ctx_best", repr(octx.best_val), "global", repr(octx.best["R_phi"]),
                "order_evals", counts.get("order_evals", 0), "arch", len(archive.items))
        best = octx.best
        if best["R_phi"] < cur_best_exact - 1e-15:
            cur_best_exact = best["R_phi"]
    return archive, best, counts


# ============================ colsa / colorder ==============================
def build_ov_proposal(role, rng, cur, ov, est_cache, kind_u, counts):
    """Apply one proposal to overlay ov. Returns True on feasible (bad0)."""
    if kind_u < 0.50:
        # single feasible column replacement
        j = int(rng.integers(0, 21))
        if rng.random() < 0.45:
            j = int(rng.choice([0, 2, 3, 4, 8, 9, 10, 11, 14, 15, 16, 20]))
        est = est_cache.get(j)
        if est is None:
            est = ov.estruct(j)
            est_cache[j] = est
        if len(est["Y"]) * 7 ** (7 - est["r"]) <= 1:
            return False
        v = ov.sample_feasible(j, rng, est)
        if not np.any(v):
            return False
        tr = ov.trial_col(j, v, require_bad0=True)
        if tr is None:
            return False
        ov.commit(tr)
        # total changed -> cached structures invalid
        est_cache.clear()
        return True
    elif kind_u < 0.68:
        # multi-step column walk (k=2,3)
        ksteps = 2 if rng.random() < 0.65 else 3
        for _ in range(ksteps):
            j = int(rng.integers(0, 21))
            est = ov.estruct(j)
            if len(est["Y"]) * 7 ** (7 - est["r"]) <= 1:
                return False
            v = ov.sample_feasible(j, rng, est)
            if not np.any(v):
                return False
            tr = ov.trial_col(j, v, require_bad0=True)
            if tr is None:
                return False
            ov.commit(tr)
        return True
    elif kind_u < 0.82:
        # column shear K[:,j] += a K[:,k]
        j, k = [int(x) for x in rng.choice(21, size=2, replace=False)]
        a = int(rng.integers(1, 7))
        tr = ov.trial_shear(j, k, a, require_bad0=True)
        if tr is None:
            return False
        ov.commit(tr)
        return True
    elif kind_u < 0.91:
        # rank-1 lift u random, w sparse 2..4
        u = rng.integers(0, 7, size=7)
        if not np.any(u):
            return False
        supp = int(rng.integers(2, 5))
        cols = rng.choice(21, size=supp, replace=False)
        w = np.zeros(21, dtype=np.int64)
        w[cols] = rng.integers(1, 7, size=supp)
        au = np.rint(L._COF @ u.astype(np.float32)).astype(np.int16) % 7
        tr = ov.trial_au(au, u, w, require_bad0=True)
        if tr is None:
            return False
        ov.commit(tr)
        return True
    else:
        # row sparse add via au = d * CO[:, i]
        i = int(rng.integers(0, 7))
        d = int(rng.integers(1, 7))
        kk = int(rng.choice([1, 2, 3, 4]))
        cols = rng.choice(21, size=kk, replace=False)
        u = np.zeros(7, dtype=np.int64); u[i] = d
        au = (L._CO[:, i].astype(np.int16) * d) % 7
        w = np.zeros(21, dtype=np.int64)
        w[cols] = rng.integers(1, 7, size=kk)
        tr = ov.trial_au(au, u, w, require_bad0=True)
        if tr is None:
            return False
        ov.commit(tr)
        return True


def role_colsa(role, args, deadline, start, state, archive, best, counts, queue):
    rng = np.random.default_rng(args.seed)
    baseline_rec = M.eval_K(M.ORDERED_BASELINE)
    polish = (role.startswith("colorder") or role.startswith("colsag"))
    gauge = bool(getattr(args, "gauge", False)) or ("g" in role[len("colorder"):] if role.startswith("colorder") else ("g" in role[len("colsa"):] if role.startswith("colsa") else False))
    last_ck = time.time(); last_poll = time.time(); last_log = time.time()
    chain = 0
    while time.time() < deadline:
        chain += 1
        K0 = pick_base(role, rng, archive, best, baseline_rec, first=(chain == 1))
        if gauge and rng.random() < 0.70:
            K0 = full_gauge(K0, rng, bool(getattr(args, "fullgauge", False)))
        try:
            cur = P.CodeState(K0)
        except Exception:
            continue
        if cur.bad != 0:
            K0 = np.array(P.CodeState(archive.best()["K"]).K)
            cur = P.CodeState(K0)
        rec0 = M.eval_K(cur.K, check_hitting=False)
        if rec0 is None:
            continue
        cur_val = rec0["R_phi"]
        T0 = float(rng.choice([0.0003, 0.0008, 0.002, 0.004, 0.008, 0.015]))
        Lsteps = int(rng.choice([120, 200, 300, 420]))
        est_cache = {}
        chain_acc = 0
        counts["chains"] = counts.get("chains", 0) + 1
        for step in range(Lsteps):
            if time.time() >= deadline:
                break
            counts["proposals"] = counts.get("proposals", 0) + 1
            ov = M.OverlayFast(cur)
            ok = build_ov_proposal(role, rng, cur, ov, est_cache, rng.random(), counts)
            if not ok:
                counts["rejected"] = counts.get("rejected", 0) + 1
                continue
            if ov.bad_count() != 0:
                counts["rejected"] = counts.get("rejected", 0) + 1
                continue
            K2 = ov.Kmod
            rr = L.rref_mod7(K2)
            if rr is None:
                counts["rankfail"] = counts.get("rankfail", 0) + 1
                continue
            R2, piv2 = rr
            rec = M.eval_from_R(R2, piv2, 0)
            counts["feasible_evals"] = counts.get("feasible_evals", 0) + 1
            queue.write(rec, role)
            archive.add(rec)
            best_prev = best
            best = consider(role, rec, archive, best, counts, queue, src=role)
            # optional order polish of promising structural candidates
            opt_val = None
            if polish:
                if rec["R_phi"] < best["R_phi"] + 0.02:
                    try:
                        D2, wt2 = M.buildD_fast(R2)
                        fo2 = M.FastOrderEval(D2, wt2)
                        p2, v2 = adj_descent(fo2, list(range(21)), counts, max_steps=8)
                        if v2 < rec["R_phi"] - 1e-12:
                            recc = M.order_record(R2, p2)
                            if recc is not None:
                                counts["feasible_evals"] += 1
                                queue.write(recc, role + ":order")
                                archive.add(recc)
                                best = consider(role, recc, archive, best, counts,
                                                queue, src=role + ":order")
                                opt_val = recc["R_phi"]
                    except Exception as e:
                        counts["polish_err"] = counts.get("polish_err", 0) + 1
            d = rec["R_phi"] - cur_val
            T = T0 * (1.0 - step / max(1, Lsteps)) + 2e-5
            if d < 0 or rng.random() < math.exp(-min(d / T, 50.0)):
                st2 = ov.to_state()
                if st2 is not None:
                    cur = st2
                    cur_val = rec["R_phi"]
                    est_cache = {}
                    counts["accepted"] = counts.get("accepted", 0) + 1
                    chain_acc += 1
            now = time.time()
            if now - last_poll > 12.0:
                last_poll = now
                best = poll_peers(role, archive, best, counts, queue)
            if now - last_ck > 6.0:
                last_ck = now
                M.save_state(role, state, archive, best, counts, start, deadline,
                             extra={"chain": chain, "cur_val": cur_val})
            if now - last_log > 20.0:
                last_log = now
                log(role, "chain", chain, "step", step, "cur", round(cur_val, 9),
                    "best", repr(best["R_phi"]), "D", best["D"],
                    "arch", len(archive.items), "counts", counts)
        log(role, "chain end", chain, "acc", chain_acc, "cur", round(cur_val, 9),
            "best", repr(best["R_phi"]), "D", best["D"])
        M.save_state(role, state, archive, best, counts, start, deadline,
                     extra={"chain": chain, "cur_val": cur_val})
    return archive, best, counts


# ================================ colfull ===================================
COLFULL_SPLIT = {
    "colfull1": [0, 2, 15, 16, 10, 4],
    "colfull2": [14, 9, 11, 8, 3, 20],
}


def role_colfull(role, args, deadline, start, state, archive, best, counts, queue):
    rng = np.random.default_rng(args.seed)
    K = M.ORDERED_BASELINE.copy()
    E = L.near_bad_sets(K)
    cols = COLFULL_SPLIT[role]
    state["colfull"] = {}
    last_ck = time.time(); last_poll = time.time(); last_log = time.time()
    for j in cols:
        stj = U.feasible_structure(E[j])
        good = np.array(U.enumerate_feasible_columns(stj), dtype=np.int64)
        # independent feasibility check of a sample (all if small)
        if len(good) <= 4000:
            okmask = L.bool_ok_column(E[j], good.astype(np.int16))
            assert bool(np.all(okmask)), f"feasible enumeration mismatch col {j}"
        state["colfull"][str(j)] = {"feasible": int(len(good)), "tested": 0,
                                     "nonzero_eval": 0, "best_R_phi": None}
        for v in good:
            if time.time() >= deadline:
                break
            if not np.any(v):
                state["colfull"][str(j)]["tested"] += 1
                continue
            K2 = K.copy()
            K2[:, j] = (K2[:, j] + v.astype(np.int64)) % 7
            rr = L.rref_mod7(K2)
            counts["proposals"] = counts.get("proposals", 0) + 1
            state["colfull"][str(j)]["tested"] += 1
            if rr is None:
                counts["rankfail"] = counts.get("rankfail", 0) + 1
                continue
            R2, piv2 = rr
            rec = M.eval_from_R(R2, piv2, 0)
            counts["feasible_evals"] = counts.get("feasible_evals", 0) + 1
            state["colfull"][str(j)]["nonzero_eval"] += 1
            queue.write(rec, role)
            archive.add(rec)
            bj = state["colfull"][str(j)]["best_R_phi"]
            if bj is None or rec["R_phi"] < bj:
                state["colfull"][str(j)]["best_R_phi"] = rec["R_phi"]
            best = consider(role, rec, archive, best, counts, queue, src=role)
            now = time.time()
            if now - last_poll > 12.0:
                last_poll = now
                best = poll_peers(role, archive, best, counts, queue)
            if now - last_ck > 8.0:
                last_ck = now
                M.save_state(role, state, archive, best, counts, start, deadline,
                             extra={"colfull": state["colfull"]})
        log(role, "column", j, "feasible", int(len(good)),
            "tested", state["colfull"][str(j)]["tested"],
            "nonzero_eval", state["colfull"][str(j)]["nonzero_eval"],
            "best", state["colfull"][str(j)]["best_R_phi"],
            "global", repr(best["R_phi"]), "elapsed", round(time.time() - start, 1))
        M.save_state(role, state, archive, best, counts, start, deadline,
                     extra={"colfull": state["colfull"]})
        if time.time() >= deadline:
            break
    state["colfull_complete"] = all(
        state["colfull"].get(str(j), {}).get("tested", 0) ==
        state["colfull"].get(str(j), {}).get("feasible", -1) for j in cols)
    # leftover time: continue with light colsa-style random feasible replacement
    # sampling from the archive best / baseline
    while time.time() < deadline:
        counts["proposals"] = counts.get("proposals", 0) + 1
        K0 = pick_base(role, rng, archive, best, M.eval_K(M.ORDERED_BASELINE))
        cur = P.CodeState(K0)
        if cur.bad != 0:
            continue
        rec0 = M.eval_K(cur.K, check_hitting=False)
        cur_val = rec0["R_phi"]
        T0 = float(rng.choice([0.001, 0.003, 0.008]))
        est_cache = {}
        for step in range(120):
            if time.time() >= deadline:
                break
            ov = M.OverlayFast(cur)
            ok = build_ov_proposal(role, rng, cur, ov, est_cache, rng.random(), counts)
            if not ok or ov.bad_count() != 0:
                counts["rejected"] = counts.get("rejected", 0) + 1
                continue
            rr = L.rref_mod7(ov.Kmod)
            if rr is None:
                continue
            rec = M.eval_from_R(rr[0], rr[1], 0)
            counts["feasible_evals"] += 1
            queue.write(rec, role + ":leftover")
            archive.add(rec)
            best = consider(role, rec, archive, best, counts, queue, src=role + ":leftover")
            d = rec["R_phi"] - cur_val
            T = T0 * (1.0 - step / 120.0) + 2e-5
            if d < 0 or rng.random() < math.exp(-min(d / T, 50.0)):
                st2 = ov.to_state()
                if st2 is not None:
                    cur = st2; cur_val = rec["R_phi"]; est_cache = {}
                    counts["accepted"] = counts.get("accepted", 0) + 1
            now = time.time()
            if now - last_poll > 12.0:
                last_poll = now
                best = poll_peers(role, archive, best, counts, queue)
            if now - last_ck > 8.0:
                last_ck = now
                M.save_state(role, state, archive, best, counts, start, deadline,
                             extra={"colfull": state["colfull"]})
    return archive, best, counts


# ================================= anneal ===================================
def role_anneal(role, args, deadline, start, state, archive, best, counts, queue):
    rng = np.random.default_rng(args.seed)
    baseline_rec = M.eval_K(M.ORDERED_BASELINE)
    _tag = role[len("anneal"):]
    gauge = bool(getattr(args, "gauge", False)) or _tag.startswith("r") or _tag.startswith("g") or _tag.endswith("r")
    wpol = bool(getattr(args, "widepolish", False)) or _tag.startswith("w") or _tag.endswith("w") or _tag.startswith("rw")
    big = bool(getattr(args, "bigkick", False)) or _tag.startswith("k")
    polish_t = 0.02 if wpol else 0.004
    wide_t = float(getattr(args, "wide_thresh", 0.003))
    last_ck = time.time(); last_poll = time.time(); last_log = time.time()
    chain = 0
    while time.time() < deadline:
        chain += 1
        K0 = pick_base(role, rng, archive, best, baseline_rec, first=(chain == 1))
        if gauge and rng.random() < 0.70:
            K0 = full_gauge(K0, rng, bool(getattr(args, "fullgauge", False)))
        try:
            cur = P.CodeState(K0)
        except Exception:
            continue
        if cur.bad != 0:
            continue
        rec0 = M.eval_K(cur.K, check_hitting=False)
        cur_val = rec0["R_phi"]
        T0 = float(rng.choice([0.001, 0.002, 0.005, 0.012, 0.025]))
        Lsteps = int(rng.choice([120, 200, 300]))
        chain_acc = 0
        counts["chains"] = counts.get("chains", 0) + 1
        for step in range(Lsteps):
            if time.time() >= deadline:
                break
            counts["proposals"] = counts.get("proposals", 0) + 1
            ov = M.OverlayFast(cur)
            kind = rng.random()
            if big:
                # larger wide-kick fraction: remap kind so that [0.70,1) is kick
                kind = kind * (0.70 / 0.88) if kind < 0.88 else 0.70 + (kind - 0.88) * (0.30 / 0.12)
            tr = None
            precommitted = False
            if kind < 0.30:
                i = int(rng.integers(0, 7)); j = int(rng.integers(0, 21))
                d = int(rng.integers(1, 7))
                tr = ov.trial_single(i, j, d, require_bad0=False)
            elif kind < 0.48:
                i = int(rng.integers(0, 7))
                d = int(rng.integers(1, 7))
                kk = int(rng.choice([1, 2, 3, 4]))
                cols = rng.choice(21, size=kk, replace=False)
                u = np.zeros(7, dtype=np.int64); u[i] = d
                au = (L._CO[:, i].astype(np.int16) * d) % 7
                w = np.zeros(21, dtype=np.int64)
                w[cols] = rng.integers(1, 7, size=kk)
                tr = ov.trial_au(au, u, w, require_bad0=False)
            elif kind < 0.64:
                u = rng.integers(0, 7, size=7)
                if not np.any(u):
                    continue
                supp = int(rng.integers(2, 5))
                cols = rng.choice(21, size=supp, replace=False)
                w = np.zeros(21, dtype=np.int64)
                w[cols] = rng.integers(1, 7, size=supp)
                au = np.rint(L._COF @ u.astype(np.float32)).astype(np.int16) % 7
                tr = ov.trial_au(au, u, w, require_bad0=False)
            elif kind < 0.76:
                j = int(rng.integers(0, 21))
                est = ov.estruct(j)
                if len(est["Y"]) * 7 ** (7 - est["r"]) <= 1:
                    continue
                v = ov.sample_feasible(j, rng, est)
                tr = ov.trial_col(j, v, require_bad0=False)
            elif kind < 0.88:
                j, k = [int(x) for x in rng.choice(21, size=2, replace=False)]
                a = int(rng.integers(1, 7))
                tr = ov.trial_shear(j, k, a, require_bad0=False)
            else:
                # wide kick: 2-4 random entries on top of overlay (bigger if big)
                okk = True
                for _ in range(int(rng.integers(3, 8) if big else rng.integers(2, 5))):
                    i = int(rng.integers(0, 7)); j = int(rng.integers(0, 21))
                    d = int(rng.integers(1, 7))
                    t2 = ov.trial_single(i, j, d, require_bad0=False)
                    if t2 is None:
                        okk = False; break
                    ov.commit(t2)
                if not okk:
                    counts["rejected"] = counts.get("rejected", 0) + 1
                    continue
                if ov.bad_count() == 0:
                    pass
                else:
                    counts["repairs"] = counts.get("repairs", 0) + 1
                    if M.repair_overlay_fast(ov, rng, maxsteps=(7 if big else 4), tries=(7 if big else 5)):
                        counts["repair_ok"] = counts.get("repair_ok", 0) + 1
                    else:
                        counts["repair_failed"] = counts.get("repair_failed", 0) + 1
                        counts["rejected"] = counts.get("rejected", 0) + 1
                        continue
                tr = {"newbad": 0}
                precommitted = True
            if tr is None:
                counts["rejected"] = counts.get("rejected", 0) + 1
                continue
            if not precommitted:
                if tr["newbad"] != 0:
                    if tr["newbad"] <= 400 and rng.random() < 0.25:
                        counts["repairs"] = counts.get("repairs", 0) + 1
                        ov.commit(tr)
                        if M.repair_overlay_fast(ov, rng, maxsteps=4, tries=5):
                            counts["repair_ok"] = counts.get("repair_ok", 0) + 1
                        else:
                            counts["repair_failed"] = counts.get("repair_failed", 0) + 1
                            counts["rejected"] = counts.get("rejected", 0) + 1
                            continue
                    else:
                        counts["rejected"] = counts.get("rejected", 0) + 1
                        continue
                else:
                    ov.commit(tr)
            rr = L.rref_mod7(ov.Kmod)
            if rr is None:
                counts["rankfail"] = counts.get("rankfail", 0) + 1
                continue
            R2, piv2 = rr
            rec = M.eval_from_R(R2, piv2, 0)
            counts["feasible_evals"] = counts.get("feasible_evals", 0) + 1
            queue.write(rec, role)
            archive.add(rec)
            best = consider(role, rec, archive, best, counts, queue, src=role)
            # Phase76: C++ adjacent order-polish of structural candidates that
            # are close to the current best (re-optimizes coordinate order
            # after the matrix edit; helps recover/revisit order improvements).
            if rec["R_phi"] < best["R_phi"] + polish_t and time.time() < deadline:
                try:
                    D2, wt2 = M.buildD_fast(R2)
                    fo2 = M.FastOrderEval(D2, wt2)
                    p2, v2 = SU.adj_descent(fo2, list(range(21)), tol=1e-12,
                                            max_sweeps=8, counts=counts)
                    if v2 < rec["R_phi"] - 1e-12:
                        recc = M.order_record(R2, p2)
                        if recc is not None:
                            counts["feasible_evals"] = counts.get("feasible_evals", 0) + 1
                            queue.write(recc, role + ":order")
                            archive.add(recc)
                            best = consider(role, recc, archive, best, counts,
                                            queue, src=role + ":order")
                    # Phase77: optional wider order polish (all 820 wide
                    # neighbours, up to 2 sweeps) for close structural children
                    if wpol and rec["R_phi"] < best["R_phi"] + wide_t and time.time() < deadline:
                        p3, v3 = wide_descent_t(fo2, p2, counts, deadline,
                                                max_sweeps=2, tol=1e-12)
                        if v3 < rec["R_phi"] - 1e-12 and v3 < v2 - 1e-13:
                            recc = M.order_record(R2, p3)
                            if recc is not None:
                                counts["feasible_evals"] = counts.get("feasible_evals", 0) + 1
                                queue.write(recc, role + ":wideorder")
                                archive.add(recc)
                                best = consider(role, recc, archive, best, counts,
                                                queue, src=role + ":wideorder")
                except Exception:
                    counts["order_polish_err"] = counts.get("order_polish_err", 0) + 1
            d = rec["R_phi"] - cur_val
            T = T0 * (1.0 - step / max(1, Lsteps)) + 2e-5
            if d < 0 or rng.random() < math.exp(-min(d / T, 50.0)):
                st2 = ov.to_state()
                if st2 is not None:
                    cur = st2; cur_val = rec["R_phi"]
                    counts["accepted"] = counts.get("accepted", 0) + 1
                    chain_acc += 1
            now = time.time()
            if now - last_poll > 12.0:
                last_poll = now
                best = poll_peers(role, archive, best, counts, queue)
            if now - last_ck > 6.0:
                last_ck = now
                M.save_state(role, state, archive, best, counts, start, deadline,
                             extra={"chain": chain, "cur_val": cur_val})
            if now - last_log > 20.0:
                last_log = now
                log(role, "chain", chain, "step", step, "cur", round(cur_val, 9),
                    "best", repr(best["R_phi"]), "D", best["D"],
                    "arch", len(archive.items), "counts", counts)
        # evolution step: crossover from top archive + repair
        if archive.items and time.time() < deadline:
            P1 = np.array(archive.items[int(rng.integers(0, min(15, len(archive.items))))]["K"], dtype=np.int64)
            P2 = np.array(archive.items[int(rng.integers(0, len(archive.items)))]["K"], dtype=np.int64)
            if rng.random() < 0.5:
                k = int(rng.integers(1, 7))
                rowsP = rng.choice(7, size=k, replace=False).tolist()
                rowsQ = [x for x in range(7) if x not in rowsP]
                K2 = np.vstack([P1[sorted(rowsP)], P2[rowsQ]])
            else:
                mask = rng.random(21) < rng.uniform(0.1, 0.9)
                K2 = P1.copy(); K2[:, mask] = P2[:, mask]
            counts["proposals"] += 1
            counts["crossover"] = counts.get("crossover", 0) + 1
            rr = L.rref_mod7(K2)
            if rr is None:
                continue
            try:
                cs2 = P.CodeState(rr[0])
            except Exception:
                continue
            if cs2.bad != 0:
                ov2 = M.OverlayFast(cs2)
                counts["repairs"] += 1
                if not M.repair_overlay_fast(ov2, rng, maxsteps=5, tries=5):
                    counts["repair_failed"] = counts.get("repair_failed", 0) + 1
                    continue
                counts["repair_ok"] = counts.get("repair_ok", 0) + 1
                rr = L.rref_mod7(ov2.Kmod)
                if rr is None:
                    continue
            rec = M.eval_from_R(rr[0], rr[1], 0)
            counts["feasible_evals"] += 1
            queue.write(rec, role + ":xover")
            archive.add(rec)
            best = consider(role, rec, archive, best, counts, queue, src=role + ":xover")
        M.save_state(role, state, archive, best, counts, start, deadline,
                     extra={"chain": chain, "cur_val": cur_val})
        log(role, "chain end", chain, "acc", chain_acc, "cur", round(cur_val, 9),
            "best", repr(best["R_phi"]), "D", best["D"])
    return archive, best, counts


# ================================== main ====================================
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--role", required=True)
    ap.add_argument("--seconds", type=float, default=360.0)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--gauge", action="store_true",
                    help="randomize column gauge per chain")
    ap.add_argument("--fullgauge", action="store_true",
                    help="with --gauge: also randomize sign flips (GL x sign x perm gauge orbit)")
    ap.add_argument("--widepolish", action="store_true",
                    help="wider order polish of structural children")
    ap.add_argument("--bigkick", action="store_true",
                    help="larger wide-kick fraction and repair radius")
    ap.add_argument("--init-candidate", default=None,
                    help="optional candidate JSON whose K replaces ORDERED_BASELINE")
    ap.add_argument("--wide-thresh", type=float, default=0.003,
                    help="width above best for the wide order polish in anneal roles")
    args = ap.parse_args()
    if args.init_candidate:
        with open(args.init_candidate) as _f:
            _o = json.load(_f)

        def _ek(o):
            if isinstance(o, list):
                return o
            if isinstance(o, dict):
                if "K" in o:
                    return o["K"]
                for _k in ("best", "candidate"):
                    if _k in o and isinstance(o[_k], dict):
                        return _ek(o[_k])
            raise SystemExit("no K in init candidate")

        _Kinit = np.array(_ek(_o), dtype=np.int64) % 7
        _rr = L.rref_mod7(_Kinit)
        M.ORDERED_BASELINE = _rr[0] if _rr is not None else _Kinit
        M.BASELINE_PIVOTS = tuple(int(x) for x in _rr[1]) if _rr is not None else M.BASELINE_PIVOTS
    role = args.role
    start = time.time()
    deadline = start + args.seconds
    M.install_fast_buildD()
    state = base_state(role, args.seed, args.seconds)
    rec0 = M.eval_K(M.ORDERED_BASELINE)
    assert rec0 is not None
    if abs(rec0["R_phi"] - M.BASE_RPHI) >= 2e-15:
        log(role, "NOTE init candidate differs from module BASE_RPHI",
            repr(rec0["R_phi"]), "vs", repr(M.BASE_RPHI), "D", rec0["D"])
    archive = M.Archive(cap=3, maxlen=140)
    archive.add(rec0)
    best = rec0
    counts = {"proposals": 0, "feasible_evals": 0, "rejected": 0,
              "order_evals": 0, "chains": 0}
    queue = M.QueueWriter(role)
    log(role, "START seconds", args.seconds, "seed", args.seed,
        "baseline", repr(best["R_phi"]), "D", best["D"])
    M.save_state(role, state, archive, best, counts, start, deadline)
    try:
        if role.startswith("order"):
            archive, best, counts = role_order(role, args, deadline, start, state,
                                               archive, best, counts, queue)
        elif role.startswith("colorder") or role.startswith("colsa"):
            archive, best, counts = role_colsa(role, args, deadline, start, state,
                                               archive, best, counts, queue)
        elif role.startswith("colfull"):
            archive, best, counts = role_colfull(role, args, deadline, start, state,
                                                 archive, best, counts, queue)
        elif role.startswith("anneal"):
            archive, best, counts = role_anneal(role, args, deadline, start, state,
                                                archive, best, counts, queue)
        else:
            raise SystemExit("unknown role " + role)
    except Exception as e:
        import traceback
        traceback.print_exc()
        state["error"] = repr(e)
        M.save_state(role, state, archive, best, counts, start, deadline)
        raise
    finally:
        queue.close()
    M.save_state(role, state, archive, best, counts, start, deadline,
                 extra={"complete": True})
    log(role, "DONE elapsed", round(time.time() - start, 2),
        "best", repr(best["R_phi"]), "R2", repr(best["R2"]), "D", best["D"],
        "pivots", best["pivots"], "archive", len(archive.items),
        "counts", counts)
    return 0


if __name__ == "__main__":
    sys.exit(main())
