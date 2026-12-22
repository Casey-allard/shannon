#!/usr/bin/env python3
r"""03_search_p73.py -- Phase73 Pod E w1 deep multi-start search on the n21
rank-7 hitting CURRENT record D7317 (R_phi 0.9694505041325705, pivots
[0,1,2,3,4,8,12]) from Phase72 w1.

Roles (--role):
  anneal1 / anneal2 : mixed SA on RREF generators (single/double/triple/multi
      entry edits, column shears, swaps/permutations, row sparse adds, row
      replacement, archive crossover, random column replacements); local
      (anneal1) / wide (anneal2) proposal profiles; limited near-feasible
      repair; restarts from archive; checkpointing.
  colsa1 / colsa2   : chains of hitting-preserving single-column replacements
      sampled from the exact feasible structure of the near-bad constraints
      (col vectors v in F7^7 with a.v in {0, 3-cj(a)} for all a in E_j);
      simulated-annealing acceptance.
  order             : coordinate-order (permutation) SA on the D7317 code and
      on archived codes (swap/insertion/reversal/block moves).
  colfull           : complete enumeration + exact evaluation of every feasible
      single-column replacement for the low-count columns of D7317.  True
      feasible counts (Phase73 corrected feasible_structure):
      [20:2, 5:6, 1:8, 10:14, 8:28, 16:28, 11:98, 15:392, 3:588, 9:686,
       0:2058, 14:2058].
  sweep1            : exhaustive single-entry edit neighbourhood of D7317
      (7*21*6 = 882 edits; RREF, rank, full hitting, exact stats if feasible).
  evolve            : population/evolution search over the archive (row and
      column crossover, re-RREF, wide kicks, annealed repair, mutation).

Every worker writes outputs/states/state_<role>.json every ~10 s and imports
other workers' state files for cross-pollination.  All evaluations exact:
rank 7 via RREF, full hitting via staged column chunks, exact D via 10+11 MITM,
exact prefix-trie stats (phi_fast == tensor_lib.phi on reachable [1/3,1]).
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

OUT = MEMBER / "outputs"
STATES = OUT / "states"
STATES.mkdir(parents=True, exist_ok=True)
BASE_RPHI = 0.9694505041325705
P72_BASE_RPHI = 0.972639366613679
TOL = 1e-11


def log(role, *args):
    print(f"[{time.strftime('%H:%M:%S')}][{role}]", *args, flush=True)


def base_state(role, seed, seconds):
    return {
        "role": role, "seed": seed, "seconds_budget": seconds,
        "started": time.strftime("%Y-%m-%d %H:%M:%S"),
        "started_epoch": time.time(), "deadline_epoch": time.time() + seconds,
        "complete": False, "counts": {}, "best": None, "archive": [],
        "best_equals_baseline": True, "improved_over_baseline": False,
    }


def initial_archive(role, seed):
    """Current D7317 record + diverse product/old-record seeds, all exact."""
    rng = np.random.default_rng(seed)
    arch = []
    best = None
    seeds = [("n21_D7317_CURRENT", U.baseline_matrix()),
             ("n21_D6207_OLD", U.old_baseline_matrix())]
    try:
        seeds += [
            ("n15_D563_plus_K6min", U.block_diag([U.K15, U.K6MIN])),
            ("n12_D153_plus_n9_C1", U.block_diag([U.K12, U.K9])),
            ("n9_C1_sq_plus_line3", U.block_diag([U.K9, U.K9, U.K_LINE])),
            ("n9_C1_plus_K6min_sq", U.block_diag([U.K9, U.K6MIN, U.K6MIN])),
            ("n12_D153_plus_K6min_plus_line3", U.block_diag([U.K12, U.K6MIN, U.K_LINE])),
        ]
    except Exception as e:  # pragma: no cover
        log(role, "seed construction error", repr(e))
    for nm, K in seeds:
        rr = L.rref_mod7(K)
        if rr is None:
            log(role, "seed rankfail", nm)
            continue
        R, piv = rr
        bad = L.hitting_bad(R)
        if bad != 0:
            log(role, "seed not hitting", nm, bad)
            continue
        rec = U.eval_R(R, piv)
        arch = U.add_archive(arch, rec)
        if best is None or rec["R_phi"] < best["R_phi"]:
            best = rec
        log(role, "seed", nm, "D", rec["D"], "Rphi", repr(rec["R_phi"]))
    return arch, L.compact(best)


def write_state(role, state, arch, best, counts, start, deadline, extra=None):
    state["counts"] = counts
    state["best"] = best
    state["archive"] = arch[:60]
    state["archive_len"] = len(arch)
    state["elapsed_sec"] = round(time.time() - start, 2)
    state["complete"] = time.time() >= deadline
    state["improved_over_baseline"] = bool(best and best["R_phi"] < BASE_RPHI - TOL)
    if extra:
        state.update(extra)
    U.save_state(STATES / f"state_{role}.json", state)


def check_new_best(role, rec, best, counts):
    if best is None or rec["R_phi"] < best["R_phi"] - 1e-12:
        best = L.compact(rec)
        counts["improved"] = counts.get("improved", 0) + 1
        log(role, "*** NEW BEST ***",
            "Rphi", repr(best["R_phi"]), "R2", repr(best["R2"]),
            "D", best["D"], "pivots", best["pivots"], "K", best["K"])
    return best


def peer_and_checkpoint(role, state, arch, best, counts, start, deadline,
                        now, last_peer, last_ck, force=False):
    if force or now - last_peer > 20.0:
        arch, best2, n_imp = U.merge_peer_states(arch, best, role)
        if best2 is not None and (best is None or best2["R_phi"] < best["R_phi"] - 1e-12):
            best = L.compact(U.eval_R(np.array(best2["K"], dtype=np.int64)))
        counts["peer_imports"] = counts.get("peer_imports", 0) + n_imp
        write_state(role, state, arch, best, counts, start, deadline)
        last_peer = now
        last_ck = now
    elif force or now - last_ck > 10.0:
        last_ck = now
        write_state(role, state, arch, best, counts, start, deadline)
    return arch, best, last_peer, last_ck


# --------------------------------- role: anneal -----------------------------
def role_anneal(role, args, deadline, start, state, arch, best, counts):
    rng = np.random.default_rng(args.seed)
    profile = "local" if role == "anneal1" else "wide"
    cur = None
    cval = None
    chain = 0
    last_ck = time.time()
    last_peer = time.time()
    while time.time() < deadline:
        chain += 1
        if chain == 1:
            sk = U.baseline_matrix()
        elif arch and rng.random() < 0.8:
            top = min(len(arch), 30)
            idx = int(min(top - 1, rng.integers(0, top)))
            if rng.random() < 0.4:
                idx = int(rng.integers(0, len(arch)))
            sk = U.compact_to_np(arch[idx])
        else:
            sk = U.baseline_matrix()
        rr = L.rref_mod7(sk)
        if rr is None:
            continue
        R0 = rr[0]
        if R0.astype(np.uint8).tobytes() in L._infeasible:
            continue
        if L.hitting_bad(R0) != 0:
            continue
        rec = U.eval_R(R0, rr[1])
        cur = np.array(rec["K"], dtype=np.int64)
        cval = rec["R_phi"]
        T0 = float(rng.choice([0.004, 0.008, 0.015, 0.03, 0.05, 0.09, 0.15]))
        Lsteps = int(rng.choice([120, 180, 260, 360, 500]))
        counts["chains"] = counts.get("chains", 0) + 1
        for st in range(Lsteps):
            if time.time() >= deadline:
                break
            K2, safe, name = U.propose_mixed(cur, arch, rng, profile)
            counts["proposals"] = counts.get("proposals", 0) + 1
            counts["prop_" + name] = counts.get("prop_" + name, 0) + 1
            rr = L.rref_mod7(K2)
            if rr is None:
                counts["rankfail"] = counts.get("rankfail", 0) + 1
                continue
            R2, piv2 = rr
            bad = L.hitting_bad(R2)
            counts["hit_checks"] = counts.get("hit_checks", 0) + 1
            if bad != 0:
                counts["infeasible"] = counts.get("infeasible", 0) + 1
                if bad <= 30 and rng.random() < 0.35:
                    counts["repairs"] = counts.get("repairs", 0) + 1
                    R3 = U.repair_rref(R2, bad, rng, maxsteps=4)
                    if R3 is None:
                        counts["repair_failed"] = counts.get("repair_failed", 0) + 1
                        continue
                    rr = L.rref_mod7(R3)
                    if rr is None:
                        continue
                    R2, piv2 = rr
                    counts["repair_ok"] = counts.get("repair_ok", 0) + 1
                else:
                    continue
            rec = U.eval_R(R2, piv2)
            counts["feasible_evals"] = counts.get("feasible_evals", 0) + 1
            arch = U.add_archive(arch, rec)
            best = check_new_best(role, rec, best, counts)
            d = rec["R_phi"] - cval
            T = T0 * (1.0 - st / max(1, Lsteps)) + 1e-4
            if d < 0 or rng.random() < math.exp(-d / T):
                cur = np.array(rec["K"], dtype=np.int64)
                cval = rec["R_phi"]
                counts["accepted"] = counts.get("accepted", 0) + 1
            now = time.time()
            arch, best, last_peer, last_ck = peer_and_checkpoint(
                role, state, arch, best, counts, start, deadline, now,
                last_peer, last_ck)
        log(role, "chain", chain, "end chainbest", round(cval, 9),
            "globalbest", round(best["R_phi"], 9), "D", best["D"],
            "arch", len(arch), "counts", counts)
    return arch, best, counts


# ------------------------------ role: column SA -----------------------------
def role_colsa(role, args, deadline, start, state, arch, best, counts):
    rng = np.random.default_rng(args.seed)
    cur = None
    cval = None
    E = None
    est = None
    chain = 0
    last_ck = time.time()
    last_peer = time.time()
    while time.time() < deadline:
        chain += 1
        if chain == 1:
            sk = U.baseline_matrix()
        elif arch and rng.random() < 0.7:
            top = min(len(arch), 25)
            sk = U.compact_to_np(arch[int(rng.integers(0, top))])
        else:
            sk = U.baseline_matrix()
        rr = L.rref_mod7(sk)
        if rr is None:
            continue
        R0 = rr[0]
        if R0.astype(np.uint8).tobytes() in L._infeasible:
            continue
        if L.hitting_bad(R0) != 0:
            continue
        rec0 = U.eval_R(R0, rr[1])
        cur = np.array(rec0["K"], dtype=np.int64)
        cval = rec0["R_phi"]
        E = L.near_bad_sets(cur)
        est = [None] * 21
        T0 = float(rng.choice([0.008, 0.015, 0.025, 0.04, 0.07, 0.12]))
        Lsteps = int(rng.choice([100, 150, 220, 300]))
        counts["chains"] = counts.get("chains", 0) + 1
        for st in range(Lsteps):
            if time.time() >= deadline:
                break
            # choose column: bias toward low-feasible / all columns equally
            if rng.random() < 0.5:
                low = [0, 1, 3, 5, 8, 9, 10, 11, 14, 15, 16, 20]
                j = int(rng.choice(low))
            else:
                j = int(rng.integers(0, 21))
            counts["proposals"] = counts.get("proposals", 0) + 1
            if est[j] is None:
                est[j] = U.feasible_structure(E[j])
                counts["estructs"] = counts.get("estructs", 0) + 1
            # mixture: uniform feasible column sample, or scale/shear-like v
            if rng.random() < 0.12:
                a = int(rng.integers(1, 7))
                v = (a * cur[:, j]) % 7
            else:
                v = U.sample_feasible_column(est[j], rng)
            counts["prop_colreplace"] = counts.get("prop_colreplace", 0) + 1
            if not np.any(v):
                continue
            bad = L.column_replace_bad(E[j], v)
            if bad != 0:
                counts["infeasible"] = counts.get("infeasible", 0) + 1
                continue
            K2 = cur.copy()
            K2[:, j] = (K2[:, j] + v) % 7
            rr = L.rref_mod7(K2)
            if rr is None:
                counts["rankfail"] = counts.get("rankfail", 0) + 1
                continue
            R2, piv2 = rr
            rec = U.eval_R(R2, piv2)
            counts["feasible_evals"] = counts.get("feasible_evals", 0) + 1
            arch = U.add_archive(arch, rec)
            best = check_new_best(role, rec, best, counts)
            d = rec["R_phi"] - cval
            T = T0 * (1.0 - st / max(1, Lsteps)) + 1e-4
            if d < 0 or rng.random() < math.exp(-d / T):
                cur = np.array(rec["K"], dtype=np.int64)
                cval = rec["R_phi"]
                E = L.near_bad_sets(cur)
                est = [None] * 21
                counts["accepted"] = counts.get("accepted", 0) + 1
            now = time.time()
            arch, best, last_peer, last_ck = peer_and_checkpoint(
                role, state, arch, best, counts, start, deadline, now,
                last_peer, last_ck)
        log(role, "chain", chain, "end chainbest", round(cval, 9),
            "globalbest", round(best["R_phi"], 9), "D", best["D"],
            "arch", len(arch), "counts", counts)
    return arch, best, counts


# ------------------------------- role: order --------------------------------
def order_eval(D, wt, perm):
    return L.stats_from_D(D[:, perm], wt)["R_phi"]


def order_chain(role, rng, K0, deadline, counts, T0, Lsteps):
    rr = L.rref_mod7(K0)
    if rr is None:
        return None, None, 0
    R, piv = rr
    D, wt = L.buildD(R)
    base = L.stats_from_D(D, wt)["R_phi"]
    p = list(range(21))
    cur = order_eval(D, wt, p)
    bestp = p[:]
    bestv = cur
    steps = 0
    for st in range(Lsteps):
        if time.time() >= deadline:
            break
        q = p[:]
        typ = rng.random()
        if typ < 0.45:
            i, j = rng.choice(21, size=2, replace=False)
            q[int(i)], q[int(j)] = q[int(j)], q[int(i)]
        elif typ < 0.75:
            i = int(rng.integers(0, 21)); j = int(rng.integers(0, 21))
            x = q.pop(i); q.insert(j, x)
        elif typ < 0.9:
            i, j = sorted(rng.choice(21, size=2, replace=False))
            q[i:j + 1] = reversed(q[i:j + 1])
        else:
            i = int(rng.integers(0, 21)); j = int(rng.integers(0, 21))
            k = int(rng.integers(1, 6))
            x = q[i:i + k]; del q[i:i + k]
            j = min(j, len(q))
            q[j:j] = x
        v = order_eval(D, wt, q)
        steps += 1
        counts["order_evals"] = counts.get("order_evals", 0) + 1
        T = T0 * (1.0 - st / max(1, Lsteps)) + 1e-5
        if v < cur or rng.random() < math.exp(-(v - cur) / T):
            p = q; cur = v
            if v < bestv - 1e-13:
                bestv = v; bestp = q[:]
                log(role, "order improved", repr(bestv), "base", repr(base))
    return bestp, bestv, steps


def role_order(role, args, deadline, start, state, arch, best, counts):
    rng = np.random.default_rng(args.seed)
    last_ck = time.time()
    last_peer = time.time()
    round_no = 0
    while time.time() < deadline:
        round_no += 1
        # Phase73: strongly favour the current best code / global best record
        if best is not None and rng.random() < 0.45:
            K0 = U.compact_to_np(best)
        elif rng.random() < 0.50:
            K0 = U.baseline_matrix()
        elif arch:
            top = min(len(arch), 12)
            K0 = U.compact_to_np(arch[int(rng.integers(0, top))])
        else:
            K0 = U.baseline_matrix()
        rr = L.rref_mod7(K0)
        if rr is None:
            continue
        R0 = rr[0]
        key = R0.astype(np.uint8).tobytes()
        if key in L._infeasible:
            continue
        if L.hitting_bad(R0) != 0:
            continue
        rec0 = U.eval_R(R0, rr[1])
        base_rphi = rec0["R_phi"]
        T0 = float(rng.choice([0.004, 0.008, 0.015, 0.03]))
        Lsteps = int(rng.choice([600, 1000, 1600, 2500]))
        bestp, bestv, steps = order_chain(role, rng, R0, deadline, counts, T0, Lsteps)
        counts["order_rounds"] = counts.get("order_rounds", 0) + 1
        if bestp is not None and bestv < base_rphi - 1e-13:
            Knew = R0[:, bestp]
            rr2 = L.rref_mod7(Knew)
            if rr2 is not None:
                # order perm preserves hitting; verify cheaply and evaluate
                recn = U.eval_R(rr2[0], rr2[1])
                log(role, "*** ORDER IMPROVED CANDIDATE ***", repr(recn["R_phi"]),
                    "from base", repr(base_rphi), "D", recn["D"])
                arch = U.add_archive(arch, recn)
                best = check_new_best(role, recn, best, counts)
        now = time.time()
        if now - last_peer > 15.0:
            last_peer = now
            arch, best2, n_imp = U.merge_peer_states(arch, best, role)
            if best2 is not None and (best is None or best2["R_phi"] < best["R_phi"] - 1e-12):
                best = L.compact(U.eval_R(np.array(best2["K"], dtype=np.int64)))
            counts["peer_imports"] = counts.get("peer_imports", 0) + n_imp
        if now - last_ck > 10.0:
            last_ck = now
            state["order_round_info"] = {"round": round_no, "base_D": rec0["D"],
                                         "base_Rphi": base_rphi,
                                         "chain_best_Rphi": bestv, "steps": steps}
            write_state(role, state, arch, best, counts, start, deadline)
        log(role, "order round", round_no, "base", round(base_rphi, 9),
            "bestv", round(bestv, 9) if bestv is not None else None,
            "steps", steps, "arch", len(arch), "counts", counts)
    return arch, best, counts


# ------------------------------ role: colfull -------------------------------
def role_colfull(role, args, deadline, start, state, arch, best, counts):
    """Complete enumeration of all feasible single-column replacements for
    low-count columns of D7317."""
    R = U.baseline_matrix()
    E = L.near_bad_sets(R)
    cols = [20, 5, 1, 10, 8, 16, 11, 15, 3, 9, 0, 14]
    if args.cols:
        cols = [int(x) for x in args.cols.split(",")]
    total = 0
    last_ck = time.time()
    for j in cols:
        stj = U.feasible_structure(E[j])
        good = np.array(U.enumerate_feasible_columns(stj), dtype=np.int64)
        # exactness of enumeration: every v passes the independent bool check
        if len(good) <= 4000:
            okmask = L.bool_ok_column(E[j], good.astype(np.int16))
            assert bool(np.all(okmask)), f"feasible enumeration mismatch col {j}"
        state.setdefault("colfull", {})[str(j)] = {
            "E": int(len(E[j]["cj"])), "feasible": int(len(good)),
            "tested": 0, "best_Rphe": None}
        for v in good:
            if time.time() >= deadline:
                break
            K2 = R.copy()
            K2[:, j] = (K2[:, j] + v.astype(np.int64)) % 7
            rr = L.rref_mod7(K2)
            counts["proposals"] = counts.get("proposals", 0) + 1
            if rr is None:
                counts["rankfail"] = counts.get("rankfail", 0) + 1
                continue
            rec = U.eval_R(rr[0], rr[1])
            counts["feasible_evals"] = counts.get("feasible_evals", 0) + 1
            total += 1
            state["colfull"][str(j)]["tested"] += 1
            bj = state["colfull"][str(j)]["best_Rphe"]
            if bj is None or rec["R_phi"] < bj:
                state["colfull"][str(j)]["best_Rphe"] = rec["R_phi"]
            if bj is not None and rec["R_phi"] < bj - 1e-12:
                log(role, "column", j, "improved over earlier col best",
                    repr(rec["R_phi"]), "prev", repr(bj), "D", rec["D"], "K", rec["K"])
            arch = U.add_archive(arch, rec)
            best = check_new_best(role, rec, best, counts)
            now = time.time()
            if now - last_ck > 10.0:
                last_ck = now
                write_state(role, state, arch, best, counts, start, deadline,
                            extra={"colfull": state["colfull"], "tested_total": total})
        log(role, "column", j, "feasible", int(len(good)),
            "tested", state["colfull"][str(j)]["tested"],
            "best_Rphi", state["colfull"][str(j)]["best_Rphe"],
            "globalbest", best["R_phi"], "elapsed", round(time.time() - start, 1))
        write_state(role, state, arch, best, counts, start, deadline,
                    extra={"colfull": state["colfull"], "tested_total": total})
        if time.time() >= deadline:
            break
    state["colfull_complete"] = all(
        state["colfull"].get(str(j), {}).get("tested", 0) ==
        state["colfull"].get(str(j), {}).get("feasible", -1) for j in cols)
    return arch, best, counts


# ------------------------------ role: sweep1 --------------------------------
def role_sweep1(role, args, deadline, start, state, arch, best, counts):
    """Exhaustive single-entry edit neighbourhood of D7317 (882 edits)."""
    rr = L.rref_mod7(U.baseline_matrix())
    R0, piv0 = rr
    rows = list(range(7))
    if args.rows:
        rows = [int(x) for x in args.rows.split(",")]
    edits = [(i, j, d) for i in rows for j in range(21) for d in range(1, 7)]
    rng = np.random.default_rng(args.seed)
    rng.shuffle(edits)
    state["sweep1"] = {"planned": len(edits), "tested": 0, "rankfail": 0,
                       "infeasible": 0, "feasible": 0, "best_Rphe": None,
                       "best_edit": None}
    last_ck = time.time()
    for (i, j, d) in edits:
        if time.time() >= deadline:
            break
        K2 = R0.copy()
        K2[i, j] = (int(K2[i, j]) + d) % 7
        counts["proposals"] = counts.get("proposals", 0) + 1
        rr = L.rref_mod7(K2)
        state["sweep1"]["tested"] += 1
        if rr is None:
            state["sweep1"]["rankfail"] += 1
            counts["rankfail"] = counts.get("rankfail", 0) + 1
            continue
        R2, piv2 = rr
        bad = L.hitting_bad(R2)
        counts["hit_checks"] = counts.get("hit_checks", 0) + 1
        if bad != 0:
            state["sweep1"]["infeasible"] += 1
            counts["infeasible"] = counts.get("infeasible", 0) + 1
            continue
        rec = U.eval_R(R2, piv2)
        counts["feasible_evals"] = counts.get("feasible_evals", 0) + 1
        state["sweep1"]["feasible"] += 1
        b = state["sweep1"]["best_Rphe"]
        if b is None or rec["R_phi"] < b - 1e-15:
            state["sweep1"]["best_Rphe"] = rec["R_phi"]
            state["sweep1"]["best_edit"] = [i, j, d]
            state["sweep1"]["best_D"] = rec["D"]
            state["sweep1"]["best_pivots"] = rec["pivots"]
            state["sweep1"]["best_K"] = rec["K"]
        arch = U.add_archive(arch, rec)
        best = check_new_best(role, rec, best, counts)
        now = time.time()
        if now - last_ck > 10.0:
            last_ck = now
            write_state(role, state, arch, best, counts, start, deadline,
                        extra={"sweep1": state["sweep1"]})
    state["sweep1_complete"] = (state["sweep1"]["tested"] == len(edits))
    log(role, "sweep1 done", state["sweep1"]["tested"], "of", len(edits),
        "feasible", state["sweep1"]["feasible"],
        "best_Rphe", state["sweep1"]["best_Rphe"],
        "globalbest", best["R_phi"])
    return arch, best, counts


# ----------------------------- role: colorder -------------------------------
def role_colorder(role, args, deadline, start, state, arch, best, counts):
    """Feasible column-replacement chains with a short order-SA polish of every
    feasible candidate (the Phase72 win came from order-optimising a D7317
    column-replacement candidate)."""
    rng = np.random.default_rng(args.seed)
    cur = None; cval = None; E = None; est = None
    chain = 0
    last_ck = time.time(); last_peer = time.time()
    while time.time() < deadline:
        chain += 1
        if chain == 1 or rng.random() < 0.35:
            sk = U.baseline_matrix()
        elif best is not None and rng.random() < 0.5:
            sk = U.compact_to_np(best)
        elif arch:
            sk = U.compact_to_np(arch[int(rng.integers(0, min(len(arch), 15)))])
        else:
            sk = U.baseline_matrix()
        rr = L.rref_mod7(sk)
        if rr is None:
            continue
        R0 = rr[0]
        if R0.astype(np.uint8).tobytes() in L._infeasible:
            continue
        if L.hitting_bad(R0) != 0:
            continue
        rec0 = U.eval_R(R0, rr[1])
        cur = np.array(rec0["K"], dtype=np.int64)
        cval = rec0["R_phi"]
        E = L.near_bad_sets(cur)
        est = [None] * 21
        T0 = float(rng.choice([0.006, 0.012, 0.025, 0.05]))
        Lsteps = int(rng.choice([30, 50, 80, 120]))
        counts["chains"] = counts.get("chains", 0) + 1
        for st in range(Lsteps):
            if time.time() >= deadline:
                break
            if rng.random() < 0.5:
                low = [0, 1, 3, 5, 8, 9, 10, 11, 14, 15, 16, 20]
                j = int(rng.choice(low))
            else:
                j = int(rng.integers(0, 21))
            if est[j] is None:
                est[j] = U.feasible_structure(E[j])
                counts["estructs"] = counts.get("estructs", 0) + 1
            v = U.sample_feasible_column(est[j], rng)
            counts["proposals"] = counts.get("proposals", 0) + 1
            if not np.any(v):
                continue
            bad = L.column_replace_bad(E[j], v)
            if bad != 0:
                counts["infeasible"] = counts.get("infeasible", 0) + 1
                continue
            K2 = cur.copy()
            K2[:, j] = (K2[:, j] + v) % 7
            rr = L.rref_mod7(K2)
            if rr is None:
                counts["rankfail"] = counts.get("rankfail", 0) + 1
                continue
            R2, piv2 = rr
            D2, wt2 = L.buildD(R2)
            st0 = L.stats_from_D(D2, wt2)
            base = st0["R_phi"]
            counts["feasible_evals"] = counts.get("feasible_evals", 0) + 1
            rec = {"K": R2.tolist(), "rank": 7, "pivots": list(piv2), "hit_bad": 0}
            rec.update(st0)
            arch = U.add_archive(arch, rec)
            best = check_new_best(role, rec, best, counts)
            # short order-SA polish on the same D
            Osteps = int(rng.choice([40, 80, 120]))
            OT0 = float(rng.choice([0.004, 0.008, 0.015]))
            p = list(range(21)); oc = base; obp = p[:]; obv = base
            for ost in range(Osteps):
                if time.time() >= deadline:
                    break
                q = p[:]
                typ = rng.random()
                if typ < 0.55:
                    a, b = rng.choice(21, size=2, replace=False)
                    q[int(a)], q[int(b)] = q[int(b)], q[int(a)]
                elif typ < 0.85:
                    a = int(rng.integers(0, 21)); b = int(rng.integers(0, 21))
                    x = q.pop(a); q.insert(b, x)
                else:
                    a, b = sorted(rng.choice(21, size=2, replace=False))
                    q[a:b + 1] = reversed(q[a:b + 1])
                vv = L.stats_from_D(D2[:, q], wt2)["R_phi"]
                counts["order_evals"] = counts.get("order_evals", 0) + 1
                TT = OT0 * (1.0 - ost / max(1, Osteps)) + 1e-5
                if vv < oc or rng.random() < math.exp(-(vv - oc) / TT):
                    p = q; oc = vv
                    if vv < obv - 1e-13:
                        obv = vv; obp = q[:]
            if obv < base - 1e-13:
                st3 = L.stats_from_D(D2[:, obp], wt2)
                R3, piv3 = L.rref_mod7(R2[:, obp])
                if R3 is not None:
                    recn = {"K": R3.tolist(), "rank": 7, "pivots": list(piv3), "hit_bad": 0}
                    recn.update(st3)
                    log(role, "order-polished candidate", repr(st3["R_phi"]),
                        "natural", repr(base), "D", st3["D"])
                    arch = U.add_archive(arch, recn)
                    best = check_new_best(role, recn, best, counts)
            d = base - cval
            T = T0 * (1.0 - st / max(1, Lsteps)) + 1e-4
            if d < 0 or rng.random() < math.exp(-d / T):
                cur = np.array(R2, dtype=np.int64)
                cval = base
                E = L.near_bad_sets(cur)
                est = [None] * 21
                counts["accepted"] = counts.get("accepted", 0) + 1
            now = time.time()
            arch, best, last_peer, last_ck = peer_and_checkpoint(
                role, state, arch, best, counts, start, deadline, now,
                last_peer, last_ck)
        log(role, "chain", chain, "end chainbest", round(cval, 9),
            "globalbest", round(best["R_phi"], 9), "D", best["D"],
            "arch", len(arch), "counts", counts)
    return arch, best, counts


# ------------------------------ role: evolve --------------------------------
def role_evolve(role, args, deadline, start, state, arch, best, counts):
    rng = np.random.default_rng(args.seed)
    last_ck = time.time()
    last_peer = time.time()
    gen = 0
    while time.time() < deadline:
        gen += 1
        if arch and rng.random() < 0.85:
            top = min(len(arch), 25)
            P = U.compact_to_np(arch[int(rng.integers(0, top))])
        else:
            P = U.baseline_matrix()
        u = rng.random()
        name = "crossover_rows"
        if u < 0.30 and arch:
            Q = U.compact_to_np(arch[int(rng.integers(0, len(arch)))])
            k = int(rng.integers(1, 7))
            rowsP = rng.choice(7, size=k, replace=False).tolist()
            rowsQ = [x for x in range(7) if x not in rowsP]
            K2 = np.vstack([P[sorted(rowsP)], Q[rowsQ]])
        elif u < 0.48 and arch:
            name = "crossover_cols"
            Q = U.compact_to_np(arch[int(rng.integers(0, len(arch)))])
            mask = rng.random(21) < rng.uniform(0.15, 0.85)
            K2 = P.copy()
            K2[:, mask] = Q[:, mask]
        elif u < 0.62:
            name = "row_replace_archive"
            Q = U.compact_to_np(arch[int(rng.integers(0, len(arch)))]) if arch else U.baseline_matrix()
            K2 = P.copy()
            i = int(rng.integers(0, 7))
            K2[i] = Q[int(rng.integers(0, 7))]
        elif u < 0.80:
            name = "wide_kick"
            K2 = P.copy()
            k = int(rng.choice([2, 3, 4, 6, 8, 10, 12]))
            for _ in range(k):
                i = int(rng.integers(0, 7)); j = int(rng.integers(0, 21))
                K2[i, j] = int(rng.integers(0, 7))
        elif u < 0.90:
            name = "shear_mix"
            K2 = P.copy()
            for _ in range(int(rng.choice([1, 2, 3]))):
                j = int(rng.integers(0, 21)); k = int(rng.integers(0, 20))
                if k >= j:
                    k += 1
                K2[:, j] = (K2[:, j] + int(rng.integers(1, 7)) * K2[:, k]) % 7
        else:
            name = "sparse_multi"
            K2 = P.copy()
            for _ in range(int(rng.choice([1, 2, 3, 4]))):
                i = int(rng.integers(0, 7)); j = int(rng.integers(0, 21))
                K2[i, j] = (int(K2[i, j]) + int(rng.integers(1, 7))) % 7
        # light mutation on crossover products
        if name.startswith("crossover") and rng.random() < 0.6:
            for _ in range(int(rng.choice([1, 1, 2, 3]))):
                i = int(rng.integers(0, 7)); j = int(rng.integers(0, 21))
                K2[i, j] = (int(K2[i, j]) + int(rng.integers(1, 7))) % 7
        counts["proposals"] = counts.get("proposals", 0) + 1
        counts["prop_" + name] = counts.get("prop_" + name, 0) + 1
        rr = L.rref_mod7(K2)
        if rr is None:
            counts["rankfail"] = counts.get("rankfail", 0) + 1
            continue
        R2, piv2 = rr
        bad = L.hitting_bad(R2)
        counts["hit_checks"] = counts.get("hit_checks", 0) + 1
        if bad != 0:
            counts["infeasible"] = counts.get("infeasible", 0) + 1
            if bad <= 40 and rng.random() < 0.4:
                counts["repairs"] = counts.get("repairs", 0) + 1
                R3 = U.repair_rref(R2, bad, rng, maxsteps=4)
                if R3 is None:
                    counts["repair_failed"] = counts.get("repair_failed", 0) + 1
                    continue
                rr = L.rref_mod7(R3)
                if rr is None:
                    continue
                R2, piv2 = rr
                counts["repair_ok"] = counts.get("repair_ok", 0) + 1
            else:
                continue
        rec = U.eval_R(R2, piv2)
        counts["feasible_evals"] = counts.get("feasible_evals", 0) + 1
        arch = U.add_archive(arch, rec)
        best = check_new_best(role, rec, best, counts)
        now = time.time()
        arch, best, last_peer, last_ck = peer_and_checkpoint(
            role, state, arch, best, counts, start, deadline, now,
            last_peer, last_ck)
        if gen % 10 == 0:
            log(role, "gen", gen, "globalbest", round(best["R_phi"], 9),
                "D", best["D"], "arch", len(arch), "counts", counts)
    return arch, best, counts


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--role", required=True)
    ap.add_argument("--seconds", type=float, default=300.0)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--cols", default=None)
    ap.add_argument("--rows", default=None)
    args = ap.parse_args()
    role = args.role
    start = time.time()
    deadline = start + args.seconds
    state = base_state(role, args.seed, args.seconds)
    arch, best = initial_archive(role, args.seed)
    counts = {"proposals": 0, "feasible_evals": 0, "infeasible": 0}
    log(role, "START seconds", args.seconds, "seed", args.seed,
        "baseline best", repr(best["R_phi"]), "D", best["D"])
    write_state(role, state, arch, best, counts, start, deadline)
    try:
        if role.startswith("anneal"):
            arch, best, counts = role_anneal(role, args, deadline, start, state, arch, best, counts)
        elif role.startswith("colsa"):
            arch, best, counts = role_colsa(role, args, deadline, start, state, arch, best, counts)
        elif role.startswith("order"):
            arch, best, counts = role_order(role, args, deadline, start, state, arch, best, counts)
        elif role.startswith("colorder"):
            arch, best, counts = role_colorder(role, args, deadline, start, state, arch, best, counts)
        elif role.startswith("colfull"):
            arch, best, counts = role_colfull(role, args, deadline, start, state, arch, best, counts)
        elif role.startswith("sweep"):
            arch, best, counts = role_sweep1(role, args, deadline, start, state, arch, best, counts)
        elif role.startswith("evolve"):
            arch, best, counts = role_evolve(role, args, deadline, start, state, arch, best, counts)
        else:
            raise SystemExit("unknown role " + role)
    except Exception as e:
        import traceback
        traceback.print_exc()
        state["error"] = repr(e)
        write_state(role, state, arch, best, counts, start, deadline)
        raise
    write_state(role, state, arch, best, counts, start, deadline,
                extra={"complete": True, "forced_complete": True})
    state["complete"] = True
    state["counts"] = counts
    state["best"] = best
    state["archive"] = arch[:60]
    state["archive_len"] = len(arch)
    state["elapsed_sec"] = round(time.time() - start, 2)
    state["improved_over_baseline"] = bool(best and best["R_phi"] < BASE_RPHI - TOL)
    U.save_state(STATES / f"state_{role}.json", state)
    log(role, "DONE elapsed", round(time.time() - start, 2), "best", repr(best["R_phi"]),
        "D", best["D"], "archive_len", len(arch), "counts", counts)


if __name__ == "__main__":
    main()
