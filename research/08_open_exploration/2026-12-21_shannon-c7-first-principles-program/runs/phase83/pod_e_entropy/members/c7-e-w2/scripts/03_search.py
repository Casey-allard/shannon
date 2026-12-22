#!/usr/bin/env python3
"""03_search.py -- Phase83 Pod E w2 independent deep fresh structural search on n27 K27.

Roles (all exact: rank9 + hitting bad0 by construction / exact check; D exact
via nonpivot MITM; R_phi exact C++ evaluator):
  sa      : Metropolis over feasible column replacements, shears, sparse edits
  ils     : batched column-neighbourhood evaluation + kicks/restarts
  sweep   : exhaustive feasible single-column replacement for small-nviz columns
  shear   : full column-shear scan (j,k,a) with exact feasibility, then SA
  kick    : multi-column feasible kicks + exact hitting repair
  poll    : peer-poll + local SA
Seeds from the fresh 83xxxx block:
  sa1 830001, sa2 830002, sa3 830003, ils1 830004, ils2 830005,
  sweep1 830006, shear1 830007, kick1 830008
"""
from __future__ import annotations
import argparse, json, math, os, sys, time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n27_lib as L
import n27_search_lib as S
import search_common as C


def init_point(args, rng, st, counts):
    K0 = C.BASE_K.copy()
    # fresh random GL(9,7) row mixing as gauge (RREF invariant; recorded)
    M = np.eye(9, dtype=np.int64)
    for _ in range(40):
        i, j = rng.choice(9, size=2, replace=False)
        a = int(rng.integers(1, 7))
        M[i] = (M[i] + a * M[j]) % 7
    K0 = (M @ K0) % 7
    counts["gauge_row_mix_det"] = int(round(abs(np.linalg.det(M.astype(float))) % 7))
    # poll peers
    try:
        cands = C.poll_peer_candidates(max_age=900)
        thr = (C.BASE_FLOAT - 1e-9)
        bestp = None
        seen = set()
        for rp, Kp in cands:
            kk = C.key_of(Kp)
            if kk in seen:
                continue
            seen.add(kk)
            if rp is not None and rp > thr + 0.02:
                continue
            p2 = C.prepare(Kp, with_structs=False)
            if p2 is None:
                continue
            counts["init_poll_evals"] = counts.get("init_poll_evals", 0) + 1
            if p2["rphi"] < thr - 1e-9 and (bestp is None or p2["rphi"] < bestp["rphi"]):
                bestp = p2
        if bestp is not None:
            K0 = bestp["K"].copy()
            counts["peer_seed_used"] = True
            counts["peer_seed_rphi"] = bestp["rphi"]
            C.log(args.role, "adopted peer seed", bestp["rphi"], "D", len(bestp["D"]))
    except Exception as e:
        counts["init_poll_error"] = repr(e)
    pt = C.prepare(K0, with_structs=True, rng=rng)
    if pt is None:
        pt = C.prepare(C.BASE_K.copy(), with_structs=True, rng=rng)
    return pt


def sample_col(pt, rng, mode):
    if mode == "boundary":
        # prefer boundary columns 18..26 and critical small-nviz columns
        if rng.random() < 0.55:
            return int(rng.integers(18, 27))
        small = [4, 7, 8, 9, 12, 13, 15]
        if rng.random() < 0.4:
            return int(small[int(rng.integers(0, len(small)))])
        return int(rng.integers(0, 27))
    if mode == "critical":
        small = [4, 7, 8, 9, 12, 13, 15]
        if rng.random() < 0.45:
            return int(small[int(rng.integers(0, len(small)))])
        return int(rng.integers(0, 27))
    return int(rng.integers(0, 27))


def propose_multi(pt, changes, counts=None):
    K2 = pt["K"].copy()
    for j, v in changes:
        K2[:, j] = (K2[:, j] + np.asarray(v, dtype=np.int64)) % 7
    rr = L.canonical(K2)
    if rr is None:
        if counts is not None:
            counts["rank_fail"] = counts.get("rank_fail", 0) + 1
        return None
    R, piv = rr
    if L.hitting_bad(R) != 0:
        if counts is not None:
            counts["hit_fail"] = counts.get("hit_fail", 0) + 1
        return None
    D, wt = L.build_D(R, piv)
    if D is None or len(D) == 0:
        return None
    fo = L.FastOrder(D, wt)
    return {"K": R, "piv": piv, "D": D, "wt": wt, "fo": fo,
            "rphi": float(fo.rphi(C.IDENT)), "changed_col": [int(j) for j, _ in changes],
            "delta_v": [[int(x) for x in np.asarray(v).tolist()] for _, v in changes]}


def candidate_column(pt, j, rng, counts, mode="feasible", do_hit=False):
    """One proposal touching column j (feasible replacement/shear/sparse)."""
    stj = pt["structs"][int(j)]
    u = rng.random()
    if mode == "shear" or (mode == "mixed" and u < 0.22):
        k = int(rng.integers(0, 26))
        if k >= j:
            k += 1
        a = int(rng.integers(1, 7))
        v = (a * pt["K"][:, k]) % 7
        if not np.any(v):
            return None
        if S.feasible_delta_check(pt["E"][int(j)], v) != 0:
            counts["shear_infeasible"] = counts.get("shear_infeasible", 0) + 1
            return None
        counts["shear_proposals"] = counts.get("shear_proposals", 0) + 1
        return C.propose(pt, int(j), v, counts, do_hit=do_hit)
    if mode == "mixed" and u < 0.34:
        # sparse single/double entry edit
        v = np.zeros(9, dtype=np.int64)
        kk = 1 if rng.random() < 0.7 else 2
        for i in rng.choice(9, size=kk, replace=False):
            v[int(i)] = int(rng.integers(1, 7))
        if S.feasible_delta_check(pt["E"][int(j)], v) != 0:
            counts["sparse_infeasible"] = counts.get("sparse_infeasible", 0) + 1
            return None
        counts["sparse_proposals"] = counts.get("sparse_proposals", 0) + 1
        return C.propose(pt, int(j), v, counts, do_hit=do_hit)
    # random feasible delta
    v = S.sample_feasible_nonzero(stj, rng)
    if v is None:
        return None
    counts["col_proposals"] = counts.get("col_proposals", 0) + 1
    return C.propose(pt, int(j), v, counts, do_hit=do_hit)


def save_state(st, role, pt, counts, extra=None):
    st["counts"] = counts
    st["updated"] = C.now(); st["updated_epoch"] = time.time()
    st["current_rphi"] = None if pt is None else float(pt["rphi"])
    st["current_D"] = None if pt is None else int(len(pt["D"]))
    if extra:
        st.update(extra)
    C.save_json(C.STATES / f"state_{role}.json", st)


def maybe_accept_sa(pt, cand, rng, T):
    delta = cand["rphi"] - pt["rphi"]
    if delta < 0:
        return True
    return rng.random() < math.exp(-min(delta / max(T, 1e-12), 60.0))


# ------------------------------ roles ---------------------------------------
def role_sa(args, rng, st):
    role = args.role; counts = st["counts"]
    pt = init_point(args, rng, st, counts)
    st["best"] = C.full_record(pt, extra={"tag": "init", "role": role, "ts": time.time()})
    C.update_archive(st, st["best"])
    C.log(role, "start rphi", pt["rphi"], "D", len(pt["D"]), "seed", args.seed, "T", args.t0, args.t1)
    seen = set(); t_start = time.time(); last_poll = time.time(); last_save = 0.0
    T0, T1, cycle = args.t0, args.t1, args.cycle
    while time.time() < st["deadline_epoch"]:
        elapsed = time.time() - t_start
        frac = (elapsed % cycle) / cycle
        T = T0 * (T1 / T0) ** frac
        j = sample_col(pt, rng, args.colmode)
        counts["proposals"] = counts.get("proposals", 0) + 1
        cand = candidate_column(pt, j, rng, counts, mode="mixed")
        if cand is None:
            if time.time() - last_poll > 15:
                p2 = C.try_peer_poll(st, role, counts, rng, pt, seen)
                last_poll = time.time()
                if p2 is not None:
                    C.ensure_structs(p2, rng); pt = p2
                    C.note_best(st, pt, role, counts, tag="poll")
            continue
        counts["feasible_evals"] = counts.get("feasible_evals", 0) + 1
        if maybe_accept_sa(pt, cand, rng, T):
            counts["accepted"] = counts.get("accepted", 0) + 1
            pt = C.adopt(cand, with_structs=True, rng=rng)
            counts["structs_builds"] = counts.get("structs_builds", 0) + 1
            C.note_best(st, pt, role, counts, tag="sa_best")
            C.note_top(st, pt, role, counts, tag="sa_top")
        if time.time() - last_poll > 18:
            last_poll = time.time()
            p2 = C.try_peer_poll(st, role, counts, rng, pt, seen)
            if p2 is not None and p2["rphi"] < pt["rphi"] - 1e-9:
                C.ensure_structs(p2, rng); pt = p2
                C.note_best(st, pt, role, counts, tag="poll")
        if time.time() - last_save > 2.0:
            last_save = time.time(); save_state(st, role, pt, counts)
        if elapsed > 0 and (int(elapsed / cycle) != int((elapsed - 0.15) / cycle)):
            st["restarts"] = st.get("restarts", 0) + 1
            top = st.get("top", [st["best"]])
            src = top[min(len(top) - 1, int(rng.integers(0, min(3, len(top)))))]
            Kb = np.array(src["K"], dtype=np.int64)
            try:
                M = np.eye(9, dtype=np.int64)
                for _ in range(15):
                    i, j2 = rng.choice(9, size=2, replace=False)
                    M[i] = (M[i] + int(rng.integers(1, 7)) * M[j2]) % 7
                Kb = (M @ Kb) % 7
            except Exception:
                pass
            p2 = C.prepare(Kb, with_structs=True, rng=rng)
            if p2 is not None:
                pt = p2
    st["complete"] = True
    save_state(st, role, pt, counts)
    C.log(role, "DONE", "best", None if not st["best"] else st["best"]["R_phi_cpp"], "counts", counts)


def role_ils(args, rng, st):
    role = args.role; counts = st["counts"]
    pt = init_point(args, rng, st, counts)
    st["best"] = C.full_record(pt, extra={"tag": "init", "role": role, "ts": time.time()})
    C.update_archive(st, st["best"])
    C.log(role, "start rphi", pt["rphi"], "D", len(pt["D"]), "seed", args.seed)
    seen = set(); last_poll = time.time(); last_save = 0.0
    batchN = args.batch
    while time.time() < st["deadline_epoch"]:
        pts = []
        cols = rng.permutation(27).tolist()
        # prioritize small-nviz columns
        cols.sort(key=lambda j: (pt["structs"][j]["nviz"] > args.cap, rng.random()))
        for j in cols:
            if time.time() >= st["deadline_epoch"]:
                break
            stj = pt["structs"][int(j)]
            nv = stj["nviz"]
            if nv <= 1:
                continue
            if nv <= args.cap:
                vs = [v for v in S.enumerate_feasible(stj) if np.any(v)]
            else:
                vs = []
                msample = max(1, min(6, batchN - len(pts)))
                for _ in range(msample):
                    v = S.sample_feasible_nonzero(stj, rng)
                    if v is not None:
                        vs.append(v)
            for v in vs:
                if len(pts) >= batchN:
                    break
                counts["proposals"] = counts.get("proposals", 0) + 1
                cand = C.propose(pt, int(j), v, counts)
                if cand is None:
                    continue
                counts["feasible_evals"] = counts.get("feasible_evals", 0) + 1
                cand["_j"] = int(j); cand["_v"] = v
                pts.append(cand)
            if len(pts) >= batchN:
                break
        if not pts:
            p2 = C.try_peer_poll(st, role, counts, rng, pt, seen)
            if p2 is None:
                p2 = C.prepare(C.BASE_K, with_structs=True, rng=rng)
            if p2 is not None:
                pt = p2
            counts["restarts"] = counts.get("restarts", 0) + 1
            continue
        pts.sort(key=lambda c: c["rphi"])
        bestc = pts[0]
        counts["batches"] = counts.get("batches", 0) + 1
        if bestc["rphi"] < pt["rphi"] - 3e-10:
            counts["ils_improved"] = counts.get("ils_improved", 0) + 1
            pt = C.adopt(bestc, with_structs=True, rng=rng)
            counts["structs_builds"] = counts.get("structs_builds", 0) + 1
            C.note_best(st, pt, role, counts, tag="ils_best")
            C.note_top(st, pt, role, counts, tag="ils_top")
        else:
            # kick: take 2nd best or best with a random tie-break, or multi-column kick
            counts["kicks"] = counts.get("kicks", 0) + 1
            if rng.random() < 0.75:
                src = pts[min(len(pts) - 1, int(rng.integers(0, min(3, len(pts)))))]
                delta = src["rphi"] - pt["rphi"]
                if delta < 0.06 or rng.random() < 0.08:
                    pt = C.adopt(src, with_structs=True, rng=rng)
                    counts["structs_builds"] = counts.get("structs_builds", 0) + 1
            else:
                # multi-column kick then exact hitting test
                changes = []
                used = set()
                for _ in range(int(rng.integers(2, 5))):
                    j = int(rng.integers(0, 27))
                    if j in used:
                        continue
                    used.add(j)
                    v = S.sample_feasible_nonzero(pt["structs"][j], rng)
                    if v is not None:
                        changes.append((j, v))
                kc = propose_multi(pt, changes, counts)
                if kc is not None:
                    counts["multi_kick_evals"] = counts.get("multi_kick_evals", 0) + 1
                    if kc["rphi"] < pt["rphi"] - 3e-10:
                        pt = C.adopt(kc, with_structs=True, rng=rng)
                        counts["structs_builds"] = counts.get("structs_builds", 0) + 1
                        C.note_best(st, pt, role, counts, tag="multi_best")
                        C.note_top(st, pt, role, counts, tag="multi_top")
        if time.time() - last_poll > 18:
            last_poll = time.time()
            p2 = C.try_peer_poll(st, role, counts, rng, pt, seen)
            if p2 is not None and p2["rphi"] < pt["rphi"] - 1e-9:
                C.ensure_structs(p2, rng); pt = p2
                C.note_best(st, pt, role, counts, tag="poll")
        if time.time() - last_save > 2.0:
            last_save = time.time(); save_state(st, role, pt, counts)
    st["complete"] = True
    save_state(st, role, pt, counts)
    C.log(role, "DONE", "best", None if not st["best"] else st["best"]["R_phi_cpp"], "counts", counts)


def role_sweep(args, rng, st):
    role = args.role; counts = st["counts"]
    pt = init_point(args, rng, st, counts)
    st["best"] = C.full_record(pt, extra={"tag": "init", "role": role, "ts": time.time()})
    C.update_archive(st, st["best"])
    cols = [int(x) for x in args.cols.split(",") if x.strip() != ""]
    C.log(role, "start rphi", pt["rphi"], "D", len(pt["D"]), "seed", args.seed, "cols", cols)
    all_res = {}
    last_save = 0.0
    for j in cols:
        if time.time() >= st["deadline_epoch"]:
            break
        stj = pt["structs"][j]
        nv = stj["nviz"]
        tcol = time.time()
        rows = []
        n = 0
        for v in S.enumerate_feasible(stj):
            if not np.any(v):
                continue
            if time.time() >= st["deadline_epoch"]:
                break
            counts["proposals"] = counts.get("proposals", 0) + 1
            cand = C.propose(pt, j, v, counts)
            if cand is None:
                continue
            n += 1
            counts["feasible_evals"] = counts.get("feasible_evals", 0) + 1
            rows.append((cand["rphi"], v, cand))
            if cand["rphi"] < pt["rphi"] - 1e-9:
                C.note_best(st, C.adopt(cand, with_structs=False), role, counts, tag=f"sweep_col{j}")
            if cand["rphi"] < C.BASE_FLOAT + 0.02:
                C.note_top(st, cand, role, counts, tag=f"sweep_col{j}")
            if time.time() - last_save > 2.0:
                last_save = time.time(); save_state(st, role, pt, counts)
        if rows:
            rows.sort(key=lambda x: x[0])
            all_res[str(j)] = {
                "nviz": int(nv), "evaluated": int(n), "complete": bool(n == nv - 1),
                "min_rphi": float(rows[0][0]), "delta_vs_baseline": float(rows[0][0] - pt["rphi"]),
                "min_delta_v": [int(x) for x in rows[0][1].tolist()],
                "top5": [{"rphi": float(r[0]), "v": [int(x) for x in r[1].tolist()]} for r in rows[:5]],
                "n_below_pt_minus_1e9": int(sum(1 for r in rows if r[0] < pt["rphi"] - 1e-9)),
                "n_ties_within_1e8": int(sum(1 for r in rows if abs(r[0] - C.BASE_FLOAT) < 1e-8)),
                "sec": round(time.time() - tcol, 1),
            }
            C.log(role, f"sweep col {j}: n={n}/{nv-1} min={rows[0][0]:.15f} delta={rows[0][0]-pt['rphi']:.3e} sec={time.time()-tcol:.1f}")
            C.save_json(C.OUT / f"sweep_{role}.json", {"cols": cols, "base_rphi": pt["rphi"], "results": all_res})
        save_state(st, role, pt, counts, extra={"sweep": all_res})
    st["complete"] = True
    save_state(st, role, pt, counts, extra={"sweep": all_res})
    C.log(role, "DONE best", None if not st["best"] else st["best"]["R_phi_cpp"], "counts", counts)


def role_shear(args, rng, st):
    role = args.role; counts = st["counts"]
    pt = init_point(args, rng, st, counts)
    st["best"] = C.full_record(pt, extra={"tag": "init", "role": role, "ts": time.time()})
    C.update_archive(st, st["best"])
    C.log(role, "start rphi", pt["rphi"], "D", len(pt["D"]), "seed", args.seed)
    # full shear scan on current pt
    feas = 0; evals = 0; best_shear = None
    last_save = time.time()
    for j in range(27):
        for k in range(27):
            if k == j:
                continue
            for a in range(1, 7):
                if time.time() >= st["deadline_epoch"]:
                    break
                v = (a * pt["K"][:, k]) % 7
                if not np.any(v):
                    continue
                counts["shear_checks"] = counts.get("shear_checks", 0) + 1
                if S.feasible_delta_check(pt["E"][j], v) != 0:
                    continue
                feas += 1
                cand = C.propose(pt, j, v, counts)
                if cand is None:
                    continue
                evals += 1
                counts["feasible_evals"] = counts.get("feasible_evals", 0) + 1
                rec = (cand["rphi"], j, k, a)
                if best_shear is None or rec[0] < best_shear[0]:
                    best_shear = rec
                if cand["rphi"] < pt["rphi"] - 1e-9:
                    C.note_best(st, C.adopt(cand, with_structs=False), role, counts, tag=f"shear j{j} k{k} a{a}")
                if cand["rphi"] < C.BASE_FLOAT + 0.02:
                    C.note_top(st, cand, role, counts, tag=f"shear j{j} k{k} a{a}")
                if time.time() - last_save > 2.0:
                    last_save = time.time(); save_state(st, role, pt, counts)
            if time.time() >= st["deadline_epoch"]:
                break
        if time.time() >= st["deadline_epoch"]:
            break
    C.save_json(C.OUT / f"shear_{role}.json", {"base_rphi": pt["rphi"], "feasible_shears": feas,
        "evaluated": evals, "best_shear": None if best_shear is None else {
            "rphi": float(best_shear[0]), "j": int(best_shear[1]), "k": int(best_shear[2]), "a": int(best_shear[3])}})
    C.log(role, "shear scan done", "feasible", feas, "evals", evals, "best", best_shear)
    # then SA continuation with fresh moves from pt
    args.colmode = "mixed"
    seen = set(); last_poll = time.time()
    while time.time() < st["deadline_epoch"]:
        j = sample_col(pt, rng, "critical")
        counts["proposals"] = counts.get("proposals", 0) + 1
        cand = candidate_column(pt, j, rng, counts, mode="mixed")
        if cand is None:
            continue
        counts["feasible_evals"] = counts.get("feasible_evals", 0) + 1
        T = 0.0008
        if maybe_accept_sa(pt, cand, rng, T):
            counts["accepted"] = counts.get("accepted", 0) + 1
            pt = C.adopt(cand, with_structs=True, rng=rng)
            counts["structs_builds"] = counts.get("structs_builds", 0) + 1
            C.note_best(st, pt, role, counts, tag="shear_sa")
            C.note_top(st, pt, role, counts, tag="shear_sa")
        if time.time() - last_poll > 18:
            last_poll = time.time()
            p2 = C.try_peer_poll(st, role, counts, rng, pt, seen)
            if p2 is not None and p2["rphi"] < pt["rphi"] - 1e-9:
                C.ensure_structs(p2, rng); pt = p2
                C.note_best(st, pt, role, counts, tag="poll")
        if time.time() - last_save > 2.0:
            last_save = time.time(); save_state(st, role, pt, counts)
    st["complete"] = True
    save_state(st, role, pt, counts)
    C.log(role, "DONE best", None if not st["best"] else st["best"]["R_phi_cpp"], "counts", counts)


def role_kick(args, rng, st):
    role = args.role; counts = st["counts"]
    pt = init_point(args, rng, st, counts)
    st["best"] = C.full_record(pt, extra={"tag": "init", "role": role, "ts": time.time()})
    C.update_archive(st, st["best"])
    C.log(role, "start rphi", pt["rphi"], "D", len(pt["D"]), "seed", args.seed)
    seen = set(); last_poll = time.time(); last_save = 0.0
    while time.time() < st["deadline_epoch"]:
        ncol = int(rng.integers(2, 6))
        used = set(); changes = []
        while len(changes) < ncol:
            j = int(rng.integers(0, 27))
            if j in used:
                continue
            used.add(j)
            v = S.sample_feasible_nonzero(pt["structs"][j], rng)
            if v is not None:
                changes.append((j, v))
        counts["kick_proposals"] = counts.get("kick_proposals", 0) + 1
        cand = propose_multi(pt, changes, counts)
        if cand is None:
            continue
        counts["kick_hitting_evals"] = counts.get("kick_hitting_evals", 0) + 1
        counts["feasible_evals"] = counts.get("feasible_evals", 0) + 1
        if cand["rphi"] < pt["rphi"] - 1e-9 or (cand["rphi"] < pt["rphi"] + 0.03 and rng.random() < 0.25):
            pt = C.adopt(cand, with_structs=True, rng=rng)
            counts["accepted"] = counts.get("accepted", 0) + 1
            counts["structs_builds"] = counts.get("structs_builds", 0) + 1
            C.note_best(st, pt, role, counts, tag="kick")
            C.note_top(st, pt, role, counts, tag="kick")
        if rng.random() < 0.03:
            p2 = C.try_peer_poll(st, role, counts, rng, pt, seen)
            if p2 is not None and p2["rphi"] < pt["rphi"] - 1e-9:
                C.ensure_structs(p2, rng); pt = p2
                C.note_best(st, pt, role, counts, tag="poll")
        if time.time() - last_poll > 20:
            last_poll = time.time()
            p2 = C.try_peer_poll(st, role, counts, rng, pt, seen)
            if p2 is not None and p2["rphi"] < pt["rphi"] - 1e-9:
                C.ensure_structs(p2, rng); pt = p2
                C.note_best(st, pt, role, counts, tag="poll")
        if time.time() - last_save > 2.0:
            last_save = time.time(); save_state(st, role, pt, counts)
    st["complete"] = True
    save_state(st, role, pt, counts)
    C.log(role, "DONE best", None if not st["best"] else st["best"]["R_phi_cpp"], "counts", counts)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--role", required=True)
    ap.add_argument("--kind", default="sa", choices=["sa", "ils", "sweep", "shear", "kick"])
    ap.add_argument("--seed", type=int, required=True)
    ap.add_argument("--seconds", type=float, default=360.0)
    ap.add_argument("--t0", type=float, default=0.004)
    ap.add_argument("--t1", type=float, default=0.0002)
    ap.add_argument("--cycle", type=float, default=90.0)
    ap.add_argument("--batch", type=int, default=36)
    ap.add_argument("--cap", type=int, default=700)
    ap.add_argument("--cols", default="4,9,12,15")
    ap.add_argument("--colmode", default="uniform", choices=["uniform", "boundary", "critical"])
    args = ap.parse_args()
    rng = np.random.default_rng(args.seed)
    st = C.make_state(args.role, args.seed, args.seconds)
    st["kind"] = args.kind; st["args"] = vars(args)
    C.save_json(C.STATES / f"state_{args.role}.json", st)
    try:
        if args.kind == "sa":
            role_sa(args, rng, st)
        elif args.kind == "ils":
            role_ils(args, rng, st)
        elif args.kind == "sweep":
            role_sweep(args, rng, st)
        elif args.kind == "shear":
            role_shear(args, rng, st)
        elif args.kind == "kick":
            role_kick(args, rng, st)
    except Exception as e:
        import traceback
        traceback.print_exc()
        st["error"] = repr(e); st["complete"] = True
        save_state(st, args.role, None, st.get("counts", {}))
        raise
    return 0


if __name__ == "__main__":
    sys.exit(main())
