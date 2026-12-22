#!/usr/bin/env python3
r"""03_search_n21.py -- Phase72 Pod E w1 deep multi-start search on the n21
rank-7 hitting baseline K21 = block_diag(K18(D2069), [1,2,3]), R_phi
0.972639366613679 (brief .9726393666136968).

Roles (--role):
  anneal1 / anneal2 : mixed single/multi entry edits, column shears, column
      replacements, row sparse adds, row replacements, crossover, permutation
      moves; simulated annealing chains, restarts from archive; checkpointing.
  colsa1 / colsa2   : chains of hitting-preserving single-column replacements
      (includes all column shears) sampled from the exact feasible structure
      {v : a.v in {0, 3-cj} for all a in E_j} (near_bad_sets), SA acceptance.
  order             : coordinate-order (permutation) SA on baseline and on
      peer/own archived codes; pure order moves do not change D/hitting.
  colfull           : complete enumeration+evaluation of all feasible
      single-column replacements for selected low-count columns of baseline.
Every worker writes outputs/states/state_<role>.json every ~10 s and imports
other workers' state files for cross-pollination.  All evaluations are exact:
rank 7 via RREF, full hitting via staged column chunks, exact D via 10+11 MITM,
exact prefix-trie stats (phi_fast == tensor_lib.phi on the reachable [1/3,1]).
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
BRIEF_RPHI = 0.9726393666136968
BASE_RPHI = 0.972639366613679


def log(role, *args):
    print(f"[{time.strftime('%H:%M:%S')}][{role}]", *args, flush=True)


def base_state(role, seed, seconds):
    return {
        "role": role, "seed": seed, "seconds_budget": seconds,
        "started": time.strftime("%Y-%m-%d %H:%M:%S"),
        "started_epoch": time.time(), "deadline_epoch": time.time() + seconds,
        "complete": False, "counts": {}, "best": None, "archive": [],
        "best_equals_baseline": True, "improved_over_baseline": False,
        "improved_over_brief": False,
    }


def initial_archive(role, seed):
    """Baseline + a few product seeds; all evaluated exactly."""
    rng = np.random.default_rng(seed)
    arch = []
    best = None
    seeds = [("n21_baseline", U.baseline_matrix())]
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
    state["improved_over_baseline"] = bool(best and best["R_phi"] < BASE_RPHI - 1e-11)
    state["improved_over_brief"] = bool(best and best["R_phi"] < BRIEF_RPHI - 1e-11)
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
        # start a new SA chain
        chain += 1
        if chain == 1:
            sk = U.baseline_matrix()
        elif arch and rng.random() < 0.75:
            # sample from top archive (bias top)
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
        hit = L.hitting_bad(R0)
        if hit != 0:
            continue
        rec = U.eval_R(R0, rr[1])
        cur = np.array(rec["K"], dtype=np.int64)
        cval = rec["R_phi"]
        T0 = float(rng.choice([0.008, 0.015, 0.03, 0.05, 0.09, 0.15]))
        Lsteps = int(rng.choice([140, 220, 320, 450]))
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
                # limited annealed repair for near-feasible proposals
                if bad <= 24 and rng.random() < 0.30:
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
            if now - last_peer > 20.0:
                last_peer = now
                arch, best2, n_imp = U.merge_peer_states(arch, best, role)
                if best2 is not None and (best is None or best2["R_phi"] < best["R_phi"] - 1e-12):
                    best = L.compact(U.eval_R(np.array(best2["K"], dtype=np.int64)))
                counts["peer_imports"] = counts.get("peer_imports", 0) + n_imp
                write_state(role, state, arch, best, counts, start, deadline)
                last_ck = now
            elif now - last_ck > 10.0:
                last_ck = now
                write_state(role, state, arch, best, counts, start, deadline)
        log(role, "chain", chain, "end chainbest", round(cval, 9),
            "globalbest", round(best["R_phi"], 9), "D", best["D"],
            "arch", len(arch), "counts", counts)
    return arch, best, counts


# ------------------------------ role: column SA -----------------------------
def role_colsa(role, args, deadline, start, state, arch, best, counts):
    rng = np.random.default_rng(args.seed)
    shear_w = 0.55 if role == "colsa1" else 0.25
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
        T0 = float(rng.choice([0.01, 0.02, 0.04, 0.07, 0.12]))
        Lsteps = int(rng.choice([120, 200, 320]))
        counts["chains"] = counts.get("chains", 0) + 1
        for st in range(Lsteps):
            if time.time() >= deadline:
                break
            u = rng.random()
            counts["proposals"] = counts.get("proposals", 0) + 1
            if u < shear_w:
                i, j = rng.choice(21, size=2, replace=False)
                i, j = int(i), int(j)
                a = int(rng.integers(1, 7))
                v = (a * cur[:, j]) % 7
                name = "shear"
            else:
                j = int(rng.integers(0, 21))
                if est[j] is None:
                    est[j] = U.feasible_structure(E[j])
                    counts["estructs"] = counts.get("estructs", 0) + 1
                v = U.sample_feasible_column(est[j], rng)
                name = "colreplace"
            counts["prop_" + name] = counts.get("prop_" + name, 0) + 1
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
            if now - last_peer > 20.0:
                last_peer = now
                arch, best2, n_imp = U.merge_peer_states(arch, best, role)
                if best2 is not None and (best is None or best2["R_phi"] < best["R_phi"] - 1e-12):
                    best = L.compact(U.eval_R(np.array(best2["K"], dtype=np.int64)))
                counts["peer_imports"] = counts.get("peer_imports", 0) + n_imp
                write_state(role, state, arch, best, counts, start, deadline)
                last_ck = now
            elif now - last_ck > 10.0:
                last_ck = now
                write_state(role, state, arch, best, counts, start, deadline)
        log(role, "chain", chain, "end chainbest", round(cval, 9),
            "globalbest", round(best["R_phi"], 9), "D", best["D"],
            "arch", len(arch), "counts", counts)
    return arch, best, counts


# ------------------------------- role: order --------------------------------
def order_eval(D, wt, perm):
    return L.stats_from_D(D[:, perm], wt)["R_phi"]


def order_chain(role, rng, K0, deadline, counts, T0, Lsteps):
    """Order SA on a fixed code K0; returns (best_perm, best_Rphi, steps)."""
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
    seen_bases = set()
    round_no = 0
    while time.time() < deadline:
        round_no += 1
        # choose a base: baseline or a peer/own archive record (prefer codes
        # whose Rphi is closest to / below current best)
        bases = [U.baseline_matrix()]
        cand_arch = list(arch[:12])
        if cand_arch:
            for r in cand_arch:
                if rng.random() < 0.35:
                    bases.append(U.compact_to_np(r))
        K0 = bases[int(rng.integers(0, len(bases)))]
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
        D, wt = L.buildD(R0)
        base_rphi = rec0["R_phi"]
        T0 = float(rng.choice([0.005, 0.01, 0.02, 0.04]))
        Lsteps = int(rng.choice([700, 1200, 2000]))
        bestp, bestv, steps = order_chain(role, rng, R0, deadline, counts, T0, Lsteps)
        counts["order_rounds"] = counts.get("order_rounds", 0) + 1
        if bestp is not None and bestv < base_rphi - 1e-13:
            Knew = R0[:, bestp]
            rr2 = L.rref_mod7(Knew)
            if rr2 is not None:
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
    small-count columns of baseline: j=8 (686), 17 (98), 16 (392), 5 (588),
    10 (14), 3 (28), 7 (28).  total 1834 candidates (incl. v=0)."""
    R = U.baseline_matrix()
    E = L.near_bad_sets(R)
    allv = np.array(np.meshgrid(*[np.arange(7)] * 7, indexing="ij")).reshape(7, -1).T.astype(np.int16)
    cols = [17, 10, 3, 7, 8, 16, 5]
    if args.cols:
        cols = [int(x) for x in args.cols.split(",")]
    total = 0
    last_ck = time.time()
    for j in cols:
        good = np.flatnonzero(L.bool_ok_column(E[j], allv))
        state.setdefault("colfull", {})[str(j)] = {
            "E": int(len(E[j]["cj"])), "feasible": int(len(good)),
            "tested": 0, "best_Rphe": None}
        for ii in good:
            if time.time() >= deadline:
                break
            v = allv[ii]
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
    return arch, best, counts


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--role", required=True)
    ap.add_argument("--seconds", type=float, default=120.0)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--cols", default=None)
    args = ap.parse_args()
    role = args.role
    start = time.time()
    deadline = start + args.seconds
    state = base_state(role, args.seed, args.seconds)
    arch, best = initial_archive(role, args.seed)
    counts = {"proposals": 0, "feasible_evals": 0, "infeasible": 0}
    log(role, "START seconds", args.seconds, "seed", args.seed, "baseline best",
        best["R_phi"], "D", best["D"])
    write_state(role, state, arch, best, counts, start, deadline)
    try:
        if role.startswith("anneal"):
            arch, best, counts = role_anneal(role, args, deadline, start, state, arch, best, counts)
        elif role.startswith("colsa"):
            arch, best, counts = role_colsa(role, args, deadline, start, state, arch, best, counts)
        elif role.startswith("order"):
            arch, best, counts = role_order(role, args, deadline, start, state, arch, best, counts)
        elif role.startswith("colfull"):
            arch, best, counts = role_colfull(role, args, deadline, start, state, arch, best, counts)
        else:
            raise SystemExit("unknown role " + role)
    except Exception as e:  # keep partial state on any failure
        import traceback
        traceback.print_exc()
        state["error"] = repr(e)
        write_state(role, state, arch, best, counts, start, deadline)
        raise
    write_state(role, state, arch, best, counts, start, deadline, extra={"complete": True})
    state["complete"] = True
    state["counts"] = counts
    state["best"] = best
    state["archive"] = arch[:60]
    state["archive_len"] = len(arch)
    state["elapsed_sec"] = round(time.time() - start, 2)
    state["improved_over_baseline"] = bool(best["R_phi"] < BASE_RPHI - 1e-11)
    state["improved_over_brief"] = bool(best["R_phi"] < BRIEF_RPHI - 1e-11)
    U.save_state(STATES / f"state_{role}.json", state)
    log(role, "DONE elapsed", round(time.time() - start, 2), "best", repr(best["R_phi"]),
        "D", best["D"], "archive_len", len(arch), "counts", counts)


if __name__ == "__main__":
    main()
