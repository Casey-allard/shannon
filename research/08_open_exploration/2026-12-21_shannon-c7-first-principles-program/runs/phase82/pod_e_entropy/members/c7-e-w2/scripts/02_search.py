#!/usr/bin/env python3
"""02_search.py -- Phase82 Pod E w2 independent deep structural search on n24 K24.

Roles: sa (Metropolis single-step feasible column replacement + shears +
random coordinate/gauge moves), ils (batched column-neighborhood descent +
kicks), beam (population beam over feasible column replacements), colfull
(systematic full/sampled single-column feasible sweeps).

All candidates preserve rank 8 + hitting bad0 by construction (exact
near_bad_sets feasible column structure) and are exact-evaluated (MITM D +
C++ exact R_phi).  States checkpointed to outputs/states/state_<role>.json;
new best / top candidates also written to outputs/queue/<role>.jsonl.
"""
from __future__ import annotations
import argparse, json, math, os, sys, time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n24_lib as L
import n24_search_lib as S
import n24_fast as F
import search_common as C


def init_point(args, rng, st, counts):
    """Start from baseline (or peer best), optionally fresh random gauge."""
    K0 = C.BASE_K.copy()
    cands = C.poll_peer_candidates(max_age=600)
    peer = [(rp, K) for rp, K in cands if rp is not None and rp < 1.0938]
    if peer:
        peer.sort(key=lambda x: x[0])
        rp, Kp = peer[0]
        pt = C.prepare(np.array(Kp, dtype=np.int64), with_structs=False)
        if pt is not None and pt["rphi"] < 1.0938:
            K0 = pt["K"].copy()
            counts["peer_seed"] = float(rp)
            C.log(args.role, "peer seed adopted reported", rp, "rphi_cpp", pt["rphi"], "D", len(pt["D"]))
    if args.gauge_start:
        K0 = F.gauge_restart(K0, rng)
        counts["gauge_start"] = 1
    pt = C.prepare(K0, with_structs=True)
    if pt is None:
        pt = C.prepare(C.BASE_K.copy(), with_structs=True)
    return pt


def note_best(st, pt, role, counts, tag="", do_record=True):
    """If pt beats state best, update best/top and append queue."""
    b = st.get("best")
    improved = (b is None) or (pt["rphi"] < b["R_phi_cpp"] - 1e-10)
    if not improved:
        return False
    rec = C.full_record(pt, extra={"tag": tag, "role": role, "ts": time.time()})
    # stats R_phi is float64 numpy; keep provenance of both values
    st["best"] = rec
    C.update_archive(st, rec)
    st["updated"] = C.now(); st["updated_epoch"] = time.time()
    with open(C.QUEUE / f"{role}.jsonl", "a") as f:
        f.write(json.dumps(rec) + "\n")
    counts["improvements"] = counts.get("improvements", 0) + 1
    C.log(role, f"NEW BEST rphi_cpp={pt['rphi']:.15f} stats={rec['R_phi']:.15f} D={len(pt['D'])} tag={tag}")
    return True


def maybe_archive_top(st, pt, role, counts, tag=""):
    """Keep a rolling top archive of evaluated candidates (cheap, no full stats unless top)."""
    top = st.get("top", [])
    if len(top) >= 8 and pt["rphi"] >= top[-1]["R_phi_cpp"] - 1e-12:
        return
    rec = C.full_record(pt, extra={"tag": tag, "role": role, "ts": time.time()})
    C.update_archive(st, rec)


def try_peer_poll(st, role, counts, rng, pt, seen):
    """Poll sibling/peer states; adopt any better K as new base."""
    best = st.get("best")
    threshold = (best["R_phi_cpp"] if best else 1e9) - 1e-9
    cands = C.poll_peer_candidates()
    bestc = None
    for rp, Klist in cands:
        K = np.array(Klist, dtype=np.int64)
        kk = C.key_of(K)
        if kk in seen:
            continue
        seen.add(kk)
        if rp is not None and rp > threshold:
            continue
        p2 = C.prepare(K, with_structs=False)
        if p2 is None:
            continue
        counts["poll_evals"] = counts.get("poll_evals", 0) + 1
        if p2["rphi"] < threshold:
            if bestc is None or p2["rphi"] < bestc["rphi"]:
                bestc = p2
    if bestc is not None:
        counts["peer_improvements"] = counts.get("peer_improvements", 0) + 1
        C.log(role, "poll adopted rphi_cpp", bestc["rphi"], "D", len(bestc["D"]))
        C.ensure_structs(bestc)
        return bestc
    return None


def role_sa(args, rng, st):
    counts = st["counts"]; role = args.role
    pt = init_point(args, rng, st, counts)
    st["best"] = C.full_record(pt, extra={"tag": "init", "role": role, "ts": time.time()})
    C.update_archive(st, st["best"])
    C.log(role, "start", pt["rphi"], "D", len(pt["D"]), "seed", args.seed)
    seen = set()
    n = [0]
    T0, T1 = args.t0, args.t1
    cycle = args.cycle
    t_start = time.time(); last_poll = time.time()
    while time.time() < st["deadline_epoch"]:
        elapsed = time.time() - t_start
        frac = (elapsed % cycle) / cycle
        T = T0 * (T1 / T0) ** frac
        n[0] += 1
        u = rng.random()
        counts["proposals"] = counts.get("proposals", 0) + 1
        cand = None
        if u < 0.88:
            # feasible single-column replacement
            j = int(rng.integers(0, 24))
            v = F.sample_nonzero(pt["structs"][j], rng)
            if v is None:
                continue
            cand = C.propose(pt, j, v, counts)
            counts["col_proposals"] = counts.get("col_proposals", 0) + 1
        elif u < 0.94:
            # structured sparse proposal: single entry edit / column shear
            j = int(rng.integers(0, 24)); Ej = pt["E"][j]
            if rng.random() < 0.5:
                i = int(rng.integers(0, 8)); d = int(rng.integers(1, 7))
                v = np.zeros(8, dtype=np.int64); v[i] = d
            else:
                k = int(rng.integers(0, 23))
                if k >= j:
                    k += 1
                a = int(rng.integers(1, 7))
                v = (a * pt["K"][:, k]) % 7
            if not np.any(v) or F.column_replace_bad(Ej, v) != 0:
                counts["shear_infeasible"] = counts.get("shear_infeasible", 0) + 1
                continue
            cand = C.propose(pt, j, v, counts)
            counts["shear_proposals"] = counts.get("shear_proposals", 0) + 1
        else:
            # random coordinate permutation/gauge move (order-changing)
            if rng.random() < 0.6:
                a, b = rng.choice(24, size=2, replace=False)
                perm = list(range(24)); perm[int(a)], perm[int(b)] = perm[int(b)], perm[int(a)]
            else:
                perm = rng.permutation(24).tolist()
            K2 = pt["K"][:, perm]
            cand = C.prepare(K2, with_structs=False)
            counts["perm_proposals"] = counts.get("perm_proposals", 0) + 1
        if cand is None:
            if time.time() - last_poll > 15:
                p2 = try_peer_poll(st, role, counts, rng, pt, seen)
                last_poll = time.time()
                if p2 is not None:
                    pt = p2
            continue
        counts["feasible_evals"] = counts.get("feasible_evals", 0) + 1
        delta = cand["rphi"] - pt["rphi"]
        accept = (delta < 0) or (rng.random() < math.exp(-min(delta / max(T, 1e-9), 50.0)))
        if accept:
            counts["accepted"] = counts.get("accepted", 0) + 1
            # adopt candidate: rebuild cache+structs from canonical K
            pt = C.adopt(cand, with_structs=True)
            counts["structs_builds"] = counts.get("structs_builds", 0) + 1
            note_best(st, pt, role, counts, tag=f"sa_best")
            maybe_archive_top(st, pt, role, counts, tag="sa_top")
        # checkpoint every ~2s and poll peer
        if time.time() - st.get("last_save", 0) > 2.0 or counts.get("improvements", 0) != st.get("saved_impr", -1):
            st["updated"] = C.now(); st["updated_epoch"] = time.time()
            st["last_save"] = time.time(); st["saved_impr"] = counts.get("improvements", 0)
            st["current_rphi"] = pt["rphi"]; st["current_D"] = int(len(pt["D"]))
            st["temperature"] = T
            C.save_json(C.STATES / f"state_{role}.json", st)
        if time.time() - last_poll > 20:
            last_poll = time.time()
            p2 = try_peer_poll(st, role, counts, rng, pt, seen)
            if p2 is not None:
                pt = p2
                note_best(st, pt, role, counts, tag="poll")
        # cycle end: refresh from best / neighbor best / gauge restart
        if elapsed > 0 and (int(elapsed / cycle) != int((elapsed - 0.2) / cycle)):
            st["restarts"] = st.get("restarts", 0) + 1
            best = st.get("best")
            Kb = np.array(best["K"], dtype=np.int64)
            # occasionally restart from top-2/top-3 distinct
            top = st.get("top", [best])
            src = top[min(len(top) - 1, int(rng.integers(0, min(3, len(top)))))]
            Kb = np.array(src["K"], dtype=np.int64)
            if rng.random() < 0.5:
                Kb = F.gauge_restart(Kb, rng)
            pt2 = C.prepare(Kb, with_structs=True)
            if pt2 is not None:
                pt = pt2
                counts["restarts"] = counts.get("restarts", 0) + 1
    st["complete"] = True
    st["counts"] = counts
    st["updated"] = C.now(); st["updated_epoch"] = time.time()
    C.save_json(C.STATES / f"state_{role}.json", st)
    C.log(role, "DONE", C.summarise_state(st))


def role_ils(args, rng, st):
    counts = st["counts"]; role = args.role
    pt = init_point(args, rng, st, counts)
    st["best"] = C.full_record(pt, extra={"tag": "init", "role": role, "ts": time.time()})
    C.update_archive(st, st["best"])
    C.log(role, "start", pt["rphi"], "D", len(pt["D"]), "seed", args.seed)
    seen = set()
    N = args.batch
    last_poll = time.time()
    while time.time() < st["deadline_epoch"]:
        pts = []
        # choose one column for systematic small enumeration / sampled batch
        cols = rng.permutation(24).tolist()
        for j in cols:
            stj = pt["structs"][int(j)]
            if stj["nviz"] <= 64:
                # enumerate all feasible nonzero v for this column
                vs = [v for v in S.enumerate_feasible(stj) if np.any(v)]
                for v in vs:
                    cand = C.propose(pt, int(j), v, counts)
                    counts["proposals"] = counts.get("proposals", 0) + 1
                    if cand is None:
                        continue
                    counts["feasible_evals"] = counts.get("feasible_evals", 0) + 1
                    pts.append(cand)
                if len(pts) >= N:
                    break
            else:
                m = 3 if len(pts) < N - 6 else 1
                for _ in range(m):
                    v = F.sample_nonzero(stj, rng)
                    counts["proposals"] = counts.get("proposals", 0) + 1
                    if v is None:
                        continue
                    cand = C.propose(pt, int(j), v, counts)
                    if cand is None:
                        continue
                    counts["feasible_evals"] = counts.get("feasible_evals", 0) + 1
                    pts.append(cand)
                if len(pts) >= N:
                    break
        if not pts:
            # gross fallback: peer poll or gauge restart
            p2 = try_peer_poll(st, role, counts, rng, pt, seen)
            pt = p2 if p2 is not None else C.prepare(F.gauge_restart(C.BASE_K, rng), with_structs=True)
            counts["restarts"] = counts.get("restarts", 0) + 1
            continue
        pts.sort(key=lambda c: c["rphi"])
        bestc = pts[0]
        if bestc["rphi"] < pt["rphi"] - 1e-10:
            pt = C.adopt(bestc, with_structs=True)
            counts["structs_builds"] = counts.get("structs_builds", 1) + 1
            counts["descent_moves"] = counts.get("descent_moves", 0) + 1
            note_best(st, pt, role, counts, tag="ils_descent")
            maybe_archive_top(st, pt, role, counts, tag="ils_top")
        else:
            # ILS kick: move to one of the top-3 evaluated neighbours (bounded uphill)
            kk = int(rng.integers(0, min(3, len(pts))))
            kickc = pts[kk]
            if kickc["rphi"] <= pt["rphi"] + 0.15:
                pt = C.adopt(kickc, with_structs=True)
                counts["structs_builds"] = counts.get("structs_builds", 1) + 1
                counts["kicks"] = counts.get("kicks", 0) + 1
            else:
                # restart from best of top archive (with gauge sometimes) or peer
                p2 = try_peer_poll(st, role, counts, rng, pt, seen) if time.time() - last_poll > 12 else None
                if p2 is not None:
                    pt = p2
                    note_best(st, pt, role, counts, tag="poll")
                else:
                    best = st.get("best")
                    Kb = np.array(best["K"], dtype=np.int64)
                    if rng.random() < 0.5:
                        Kb = F.gauge_restart(Kb, rng)
                    pt2 = C.prepare(Kb, with_structs=True)
                    if pt2 is not None:
                        pt = pt2
                    counts["restarts"] = counts.get("restarts", 0) + 1
                last_poll = time.time()
        st["updated"] = C.now(); st["updated_epoch"] = time.time()
        st["current_rphi"] = pt["rphi"]; st["current_D"] = int(len(pt["D"]))
        st["updated"] = C.now()
        C.save_json(C.STATES / f"state_{role}.json", st)
        if time.time() - last_poll > 20:
            last_poll = time.time()
            p2 = try_peer_poll(st, role, counts, rng, pt, seen)
            if p2 is not None:
                pt = p2
                note_best(st, pt, role, counts, tag="poll")
    st["complete"] = True
    st["counts"] = counts
    st["updated"] = C.now(); st["updated_epoch"] = time.time()
    C.save_json(C.STATES / f"state_{role}.json", st)
    C.log(role, "DONE", C.summarise_state(st))


def role_beam(args, rng, st):
    counts = st["counts"]; role = args.role
    pt = init_point(args, rng, st, counts)
    st["best"] = C.full_record(pt, extra={"tag": "init", "role": role, "ts": time.time()})
    C.update_archive(st, st["best"])
    C.log(role, "start", pt["rphi"], "D", len(pt["D"]), "seed", args.seed)
    B = args.beam
    beam = [pt]
    visited = {C.key_of(pt["K"])}
    seen = set()
    while time.time() < st["deadline_epoch"]:
        pool = []
        for bp in beam:
            cols = rng.permutation(24).tolist()
            made = 0
            for j in cols:
                stj = bp["structs"][int(j)]
                if stj["nviz"] <= 64:
                    vs = [v for v in S.enumerate_feasible(stj) if np.any(v)]
                    take = vs if len(vs) <= 12 else [vs[int(rng.integers(0, len(vs)))] for _ in range(12)]
                else:
                    take = []
                    for _ in range(args.expand):
                        v = F.sample_nonzero(stj, rng)
                        if v is not None:
                            take.append(v)
                for v in take:
                    counts["proposals"] = counts.get("proposals", 0) + 1
                    cand = C.propose(bp, int(j), v, counts)
                    if cand is None:
                        continue
                    counts["feasible_evals"] = counts.get("feasible_evals", 0) + 1
                    pool.append(cand)
                    made += 1
                if len(pool) >= 32 * len(beam):
                    break
            if time.time() > st["deadline_epoch"]:
                break
        if not pool:
            pt2 = C.prepare(F.gauge_restart(C.BASE_K, rng), with_structs=True)
            if pt2 is not None and pt2["rphi"] < 1.2:
                beam = [pt2]; visited.add(C.key_of(pt2["K"]))
            continue
        pool.sort(key=lambda c: c["rphi"])
        newbeam = []
        for cand in pool:
            kk = C.key_of(cand["K"])
            if kk in visited:
                continue
            visited.add(kk)
            newbeam.append(C.adopt(cand, with_structs=True))
            counts["structs_builds"] = counts.get("structs_builds", 0) + 1
            if len(newbeam) >= B:
                break
            if time.time() > st["deadline_epoch"]:
                break
        # always keep global best point if not already
        for bpt in newbeam:
            note_best(st, bpt, role, counts, tag="beam_best")
            maybe_archive_top(st, bpt, role, counts, tag="beam_top")
        if newbeam:
            # keep best incumbent in beam to preserve elitism
            bestK = C.key_of(np.array(st["best"]["K"], dtype=np.int64))
            if bestK not in {C.key_of(b["K"]) for b in newbeam}:
                bpt = C.prepare(np.array(st["best"]["K"], dtype=np.int64), with_structs=True)
                if bpt is not None:
                    newbeam[-1] = bpt
            beam = newbeam
        else:
            # exhausted local neighborhoods -> restart from gauge-perturbed best or peer
            best = st["best"]
            Kb = np.array(best["K"], dtype=np.int64)
            if rng.random() < 0.7:
                Kb = F.gauge_restart(Kb, rng)
            pt2 = C.prepare(Kb, with_structs=True)
            if pt2 is not None:
                beam = [pt2]; visited = {C.key_of(pt2["K"])}
            counts["restarts"] = counts.get("restarts", 0) + 1
            p2 = try_peer_poll(st, role, counts, rng, pt, seen)
            if p2 is not None:
                note_best(st, p2, role, counts, tag="poll")
                beam = [p2] + beam[:B - 1]
        st["updated"] = C.now(); st["updated_epoch"] = time.time()
        st["beam_size"] = len(beam)
        st["beam_best_rphi"] = beam[0]["rphi"] if beam else None
        st["current_rphi"] = beam[0]["rphi"] if beam else None
        C.save_json(C.STATES / f"state_{role}.json", st)
    st["complete"] = True
    st["counts"] = counts
    st["updated"] = C.now(); st["updated_epoch"] = time.time()
    C.save_json(C.STATES / f"state_{role}.json", st)
    C.log(role, "DONE", C.summarise_state(st))


def role_colfull(args, rng, st):
    counts = st["counts"]; role = args.role
    pt = init_point(args, rng, st, counts)
    st["best"] = C.full_record(pt, extra={"tag": "init", "role": role, "ts": time.time()})
    C.update_archive(st, st["best"])
    C.log(role, "start", pt["rphi"], "D", len(pt["D"]), "seed", args.seed)
    seen = set(); last_poll = time.time()
    while time.time() < st["deadline_epoch"]:
        order = rng.permutation(24).tolist()
        pass_best = None
        for j in order:
            if time.time() >= st["deadline_epoch"]:
                break
            stj = pt["structs"][int(j)]
            if stj["nviz"] - 1 <= args.full_cap:
                vs = [v for v in S.enumerate_feasible(stj) if np.any(v)]
                counts["full_cols"] = counts.get("full_cols", 0) + 1
            else:
                vs = []
                for _ in range(args.samples):
                    v = F.sample_nonzero(stj, rng)
                    if v is not None:
                        vs.append(v)
            colbest = None
            for v in vs:
                counts["proposals"] = counts.get("proposals", 0) + 1
                cand = C.propose(pt, int(j), v, counts)
                if cand is None:
                    continue
                counts["feasible_evals"] = counts.get("feasible_evals", 0) + 1
                if colbest is None or cand["rphi"] < colbest["rphi"]:
                    colbest = cand
            # also single-entry and shear feasible sparse moves
            Ej = pt["E"][int(j)]
            sparse = []
            for i in range(8):
                for d in range(1, 7):
                    v = np.zeros(8, dtype=np.int64); v[i] = d
                    if F.column_replace_bad(Ej, v) == 0:
                        sparse.append(v)
            for k in range(24):
                if k == int(j):
                    continue
                for a in range(1, 7):
                    v = (a * pt["K"][:, k]) % 7
                    if F.column_replace_bad(Ej, v) == 0:
                        sparse.append(v)
            counts["sparse_checked"] = counts.get("sparse_checked", 0) + len(sparse)
            # evaluate up to args.sparse_cap sparse candidates
            if len(sparse) > args.sparse_cap:
                idx = rng.choice(len(sparse), size=args.sparse_cap, replace=False)
                sparse = [sparse[int(t)] for t in idx]
            for v in sparse:
                counts["proposals"] = counts.get("proposals", 0) + 1
                cand = C.propose(pt, int(j), v, counts)
                if cand is None:
                    continue
                counts["feasible_evals"] = counts.get("feasible_evals", 0) + 1
                if colbest is None or cand["rphi"] < colbest["rphi"]:
                    colbest = cand
            if colbest is not None and colbest["rphi"] < pt["rphi"] - 1e-10:
                pt = C.adopt(colbest, with_structs=True)
                counts["structs_builds"] = counts.get("structs_builds", 0) + 1
                counts["descent_moves"] = counts.get("descent_moves", 0) + 1
                note_best(st, pt, role, counts, tag="colfull")
                maybe_archive_top(st, pt, role, counts, tag="colfull_top")
                pass_best = pt
            st["updated"] = C.now(); st["updated_epoch"] = time.time()
            st["current_rphi"] = pt["rphi"]; st["current_D"] = int(len(pt["D"]))
            C.save_json(C.STATES / f"state_{role}.json", st)
        if pass_best is None:
            # pass had no improvement: kick or gauge-restart from best
            if rng.random() < 0.5:
                best = st["best"]
                Kb = F.gauge_restart(np.array(best["K"], dtype=np.int64), rng)
                pt2 = C.prepare(Kb, with_structs=True)
                if pt2 is not None:
                    pt = pt2
                counts["restarts"] = counts.get("restarts", 0) + 1
            else:
                p2 = try_peer_poll(st, role, counts, rng, pt, seen)
                if p2 is not None:
                    pt = p2
                    note_best(st, pt, role, counts, tag="poll")
            last_poll = time.time()
        st["passes"] = st.get("passes", 0) + 1
    st["complete"] = True
    st["counts"] = counts
    st["updated"] = C.now(); st["updated_epoch"] = time.time()
    C.save_json(C.STATES / f"state_{role}.json", st)
    C.log(role, "DONE", C.summarise_state(st))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--role", required=True)
    ap.add_argument("--kind", required=True, choices=["sa", "ils", "beam", "colfull"])
    ap.add_argument("--seed", type=int, required=True)
    ap.add_argument("--seconds", type=float, default=240.0)
    ap.add_argument("--gauge-start", action="store_true")
    ap.add_argument("--t0", type=float, default=0.02)
    ap.add_argument("--t1", type=float, default=0.0003)
    ap.add_argument("--cycle", type=float, default=40.0)
    ap.add_argument("--batch", type=int, default=28)
    ap.add_argument("--beam", type=int, default=2)
    ap.add_argument("--expand", type=int, default=8)
    ap.add_argument("--full-cap", type=int, default=100)
    ap.add_argument("--samples", type=int, default=8)
    ap.add_argument("--sparse-cap", type=int, default=16)
    args = ap.parse_args()
    rng = np.random.default_rng(args.seed)
    st = C.make_state(args.role, args.seed, args.seconds, extra={
        "kind": args.kind, "args": vars(args), "counts": {}})
    # save initial state
    C.save_json(C.STATES / f"state_{args.role}.json", st)
    try:
        if args.kind == "sa":
            role_sa(args, rng, st)
        elif args.kind == "ils":
            role_ils(args, rng, st)
        elif args.kind == "beam":
            role_beam(args, rng, st)
        elif args.kind == "colfull":
            role_colfull(args, rng, st)
    except Exception as e:
        st["error"] = repr(e)
        st["updated"] = C.now(); st["updated_epoch"] = time.time()
        C.save_json(C.STATES / f"state_{args.role}.json", st)
        raise


if __name__ == "__main__":
    main()
