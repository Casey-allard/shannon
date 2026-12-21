#!/usr/bin/env python3
"""Step 2: restricted full-pool exchange MILP around d=6 M=1120.

For k = 1..4:
  pool P_k = { v not in S : blocker_count_S(v) <= k }
  (blocker_count = number of s in S whose closed C7^6 neighbourhood contains v)
Variables: drop_s in {0,1} for s in S; add_v in {0,1} for v in P_k.
Constraints:
  add_v <= drop_s                 for every s in B(v)   (add_v - drop_s <= 0)
  add_i + add_j <= 1              for every pool-pool conflict edge
  sum_s drop_s - sum_v add_v <= -1                         (target > 1120; optional)
Objective: minimize  sum_s drop_s - sum_v add_v   (removals - additions).
Blocker sets were computed relative to the original S (restricted pool):
vertices with >k blockers are never added even if some blockers are dropped.

HiGHS is called through scipy.optimize.milp with an explicit time_limit.
"""
import argparse
import json
import os
import subprocess
import sys
import time
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import coo_matrix
import d6lib

HERE = os.path.dirname(os.path.abspath(__file__))


def build_instance(k, S_idx, pool_idx, blockers, edges):
    M = len(S_idx)
    npool = len(pool_idx)
    n = M + npool
    rows = []
    cols = []
    vals = []
    ub = []
    lb = []
    r = 0
    # add_v <= drop_s
    for v in range(npool):
        for s in blockers[v]:
            rows.append(r); cols.append(M + v); vals.append(1.0)
            rows.append(r); cols.append(s); vals.append(-1.0)
            lb.append(-np.inf); ub.append(0.0)
            r += 1
    # pool-pool conflict
    for a, b in edges:
        rows.append(r); cols.append(M + int(a)); vals.append(1.0)
        rows.append(r); cols.append(M + int(b)); vals.append(1.0)
        lb.append(-np.inf); ub.append(1.0)
        r += 1
    meta = {"M": M, "pool_size": npool, "n_vars": n,
            "n_blocker_rows": sum(len(b) for b in blockers),
            "n_pool_conflict_rows": len(edges)}
    return rows, cols, vals, lb, ub, n, meta



def restrict_pool(pool_idx, blockers, edges, max_blockers):
    """keep only pool vertices whose blocker set size <= max_blockers."""
    keep = np.array([v for v in range(len(pool_idx)) if len(blockers[v]) <= max_blockers], dtype=np.int64)
    newpos = {int(v): i for i, v in enumerate(keep)}
    new_pool = pool_idx[keep]
    new_blockers = [blockers[int(v)] for v in keep]
    e2 = [(newpos[int(a)], newpos[int(b)]) for a, b in edges if int(a) in newpos and int(b) in newpos]
    new_edges = np.array(e2, dtype=np.int32).reshape(-1, 2)
    return new_pool, new_blockers, new_edges


def solve_milp(k, S_idx, pool_idx, blockers, edges, time_limit, target_constraint=True,
               drop_cap=None, random_seed=0):
    t0 = time.time()
    M = len(S_idx)
    npool = len(pool_idx)
    rows, cols, vals, lb, ub, n, meta = build_instance(k, S_idx, pool_idx, blockers, edges)
    r = len(lb)
    # objective: drop (+1), add (-1)
    c = np.concatenate([np.ones(M), -np.ones(npool)])
    if target_constraint:
        for s in range(M):
            rows.append(r); cols.append(s); vals.append(1.0)
        for v in range(npool):
            rows.append(r); cols.append(M + v); vals.append(-1.0)
        lb.append(-np.inf); ub.append(-1.0)
        r += 1
    if drop_cap is not None:
        for s in range(M):
            rows.append(r); cols.append(s); vals.append(1.0)
        lb.append(-np.inf); ub.append(float(drop_cap))
        r += 1
    A = coo_matrix((vals, (rows, cols)), shape=(r, n)).tocsr()
    build_s = time.time() - t0

    t1 = time.time()
    res = milp(c=c, integrality=np.ones(n), bounds=Bounds(0, 1),
               constraints=LinearConstraint(A, np.array(lb), np.array(ub)),
               options={"time_limit": float(time_limit), "mip_rel_gap": 0.0,
                        "presolve": True, "disp": False})
    solve_s = time.time() - t1
    out = {
        "k": k, "meta": meta, "target_constraint": bool(target_constraint),
        "drop_cap": drop_cap, "time_limit": float(time_limit),
        "build_seconds": round(build_s, 2), "solve_seconds": round(solve_s, 2),
        "status": int(res.status), "success": bool(res.success), "message": str(res.message),
        "fun": None if res.fun is None else float(res.fun),
        "mip_dual_bound": None if getattr(res, "mip_dual_bound", None) is None else float(res.mip_dual_bound),
        "mip_gap": None if getattr(res, "mip_gap", None) is None else float(res.mip_gap),
        "mip_node_count": None if getattr(res, "mip_node_count", None) is None else int(res.mip_node_count),
        "dropped": [], "added": [], "new_M": None,
    }
    if res.x is not None:
        x = np.asarray(res.x).round().astype(int)
        dropped = [int(s) for s in range(M) if x[s] == 1]
        added = [int(v) for v in range(npool) if x[M + v] == 1]
        out["dropped"] = dropped
        out["added_local"] = added
        out["added_global_indices"] = [int(pool_idx[v]) for v in added]
        out["n_dropped"] = len(dropped)
        out["n_added"] = len(added)
        out["new_M"] = M - len(dropped) + len(added)
        out["objective_check"] = len(dropped) - len(added)
        out["incumbent_is_feasible_target"] = out["new_M"] > M
    return out


def greedy_exchange_heuristic(S_idx, pool_idx, blockers, edges, seeds=(0, 1, 2, 3, 4), rounds=200):
    """Randomised exchange heuristic inside the pool, used as a warm-start incumbent.
    State: dropped set D, added set A. Candidate v can be added if B(v) subset D and
    no pool edge between v and A."""
    M = len(S_idx)
    npool = len(pool_idx)
    # adjacency of pool graph
    adj = [[] for _ in range(npool)]
    for a, b in edges:
        adj[int(a)].append(int(b))
        adj[int(b)].append(int(a))
    best = {"gain": 0, "dropped": [], "added": []}
    for seed in seeds:
        rng = np.random.default_rng(seed)
        D = set()
        A = set()
        Aset = np.zeros(npool, dtype=bool)
        for rnd in range(rounds):
            # candidates whose blockers are already dropped and not conflicting with A
            progressed = False
            order = rng.permutation(npool)
            for v in order:
                v = int(v)
                if Aset[v]:
                    continue
                need = [s for s in blockers[v] if s not in D]
                # net gain of adding v and its needed drops (ignore that drops may enable others)
                if len(need) == 1 and len(A) > 0:
                    pass
                if len(need) > 1:
                    continue
                # conflict check with A
                if any(Aset[u] for u in adj[v]):
                    continue
                if len(need) == 0:
                    A.add(v); Aset[v] = True; progressed = True
                elif len(need) == 1 and (len(need) - 1) <= 0:
                    # neutral/positive: accept with probability to escape
                    s = need[0]
                    if rng.random() < 0.35:
                        D.add(s); A.add(v); Aset[v] = True; progressed = True
            # pruning: remove dropped points that no added vertex needs
            needed_D = set()
            for v in A:
                for s in blockers[v]:
                    if s in D:
                        needed_D.add(s)
            # D may contain drops not needed? cannot undrop if used; recompute used
            D = needed_D
            if not progressed:
                break
        gain = len(A) - len(D)
        if gain > best["gain"]:
            best = {"gain": gain, "dropped": sorted(D), "added": sorted(A), "seed": seed}
    return best


def extract_and_verify(res, S_idx, pool_idx, pts, weight=None):
    if res.get("new_M") is None:
        return None
    M = len(S_idx)
    dropped = set(res["dropped"])
    added_glob = set(res["added_global_indices"])
    pts_new = [pts[s] for s in range(M) if s not in dropped]
    pts_new += [tuple(int(x) for x in d6lib.decode(np.array([g]))[0]) for g in added_glob]
    assert len(pts_new) == len(set(pts_new))
    ver = d6lib.verify_two_methods(pts_new)
    return pts_new, ver


def write_witness(res, pts_new, ver, k, tag="exchange"):
    M = len(pts_new)
    wid = f"lq-p3-w13-d6-M{M}-{tag}-k{k}-v1"
    wpath = os.path.join(HERE, f"lq-p3-w13-discrete_z7-d6-M{M}-{tag}-k{k}-v1.json")
    wobj = {
        "witness_id": wid, "kind": "discrete_z7", "d": 6, "claimed_M": M,
        "points": [list(map(int, p)) for p in pts_new],
        "source": {"pod": "pod3_d6_support", "agent": "lq-p3-w13",
                   "method": f"restricted full-pool blocker-count exchange MILP around base d6 M=1120 (pool k={k})"},
        "notes": f"Base witness common/base/witness_d6_M1120.json; exchange pool k={k}; "
                 f"{res['n_dropped']} drops, {res['n_added']} adds, new M={M}; two exact methods pass: {ver['ok']}.",
    }
    with open(wpath, "w") as f:
        json.dump(wobj, f)
    return wpath, wobj


def run_shared_verifier(wpath):
    out_json = wpath.replace(".json", ".shared_verifier.json")
    log_path = wpath.replace(".json", ".shared_verifier.log")
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    t0 = time.time()
    cp = subprocess.run([sys.executable, "-B", "-W", "error", d6lib.VERIFIER,
                         "--witness", wpath, "--json-out", out_json],
                        capture_output=True, text=True, env=env)
    with open(log_path, "w") as f:
        f.write("CMD: %s --witness %s --json-out %s\n" % (d6lib.VERIFIER, wpath, out_json))
        f.write("EXIT: %d\nSTDOUT:\n%s\nSTDERR:\n%s\n" % (cp.returncode, cp.stdout, cp.stderr))
    return {"returncode": cp.returncode, "out_json": os.path.basename(out_json) if os.path.exists(out_json) else None,
            "log": os.path.basename(log_path), "seconds": round(time.time() - t0, 1)}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ks", type=int, nargs="+", default=[1, 2, 3, 4])
    ap.add_argument("--time-limit", type=float, default=60.0)
    ap.add_argument("--target", type=int, default=1)
    ap.add_argument("--drop-cap", type=int, default=None)
    ap.add_argument("--tag", default="exchange")
    ap.add_argument("--out", default="milp_summary.json")
    ap.add_argument("--no-heuristic", action="store_true")
    a = ap.parse_args()

    w, pts = d6lib.load_points()
    S_idx = d6lib.encode(pts)
    bcnt, nbr = d6lib.blocker_counts(S_idx)
    summary_path = os.path.join(HERE, a.out)
    summary = {"base_witness_id": w["witness_id"], "base_M": len(pts),
               "time_limit": a.time_limit, "target_constraint": bool(a.target),
               "drop_cap": a.drop_cap, "results": {}}
    if os.path.exists(summary_path):
        try:
            with open(summary_path) as f:
                summary = json.load(f)
        except Exception:
            pass
    for k in a.ks:
        print(f"=== k={k} ===", flush=True)
        pool_idx = d6lib.pool_for_k(S_idx, bcnt, k)
        pool_id, blockers, edges = d6lib.build_pool_data(S_idx, pool_idx, nbr)
        if a.drop_cap is not None:
            pool_idx, blockers, edges = restrict_pool(pool_idx, blockers, edges, a.drop_cap)
        print(f"pool_used={len(pool_idx)} edges={len(edges)}", flush=True)
        # heuristic warm start incumbent
        t = time.time()
        if a.no_heuristic:
            heur = {"gain": 0, "dropped": [], "added": [], "seed": None}
        else:
            heur = greedy_exchange_heuristic(S_idx, pool_idx, blockers, edges, seeds=(0, 1), rounds=60)
        print("heuristic:", {kk: vv if kk != 'added' and kk != 'dropped' else len(vv) for kk, vv in heur.items()},
              "t=%.1f" % (time.time() - t), flush=True)
        res = solve_milp(k, S_idx, pool_idx, blockers, edges, a.time_limit,
                         target_constraint=bool(a.target), drop_cap=a.drop_cap)
        res["heuristic_warm_start"] = {kk: (vv if kk not in ("dropped", "added") else len(vv)) for kk, vv in heur.items()}
        res["heuristic_new_M"] = 1120 + heur["gain"]
        print(f"status={res['status']} msg={res['message']} fun={res['fun']} dual={res['mip_dual_bound']} "
              f"gap={res['mip_gap']} nodes={res['mip_node_count']} new_M={res['new_M']} "
              f"drops={res.get('n_dropped')} adds={res.get('n_added')} solve_s={res['solve_seconds']}", flush=True)
        # verify extracted solution and write witness if improved
        if res.get("new_M") is not None and res["new_M"] > 1120:
            pts_new, ver = extract_and_verify(res, S_idx, pool_idx, pts)
            res["verification"] = ver
            res["beats_baseline"] = d6lib.beats_baseline(res["new_M"])
            if ver["ok"]:
                wpath, _ = write_witness(res, pts_new, ver, k, tag=a.tag)
                res["witness_path"] = os.path.basename(wpath)
                res["shared_verifier"] = run_shared_verifier(wpath)
                print("WROTE WITNESS", res["witness_path"], "shared:", res["shared_verifier"], flush=True)
            else:
                print("EXTRACTED SOLUTION FAILED VERIFICATION!", ver, flush=True)
        # also verify heuristic solution if improving
        if heur["gain"] > 0:
            D = set(heur["dropped"]); A = set(heur["added"])
            pts_h = [pts[s] for s in range(1120) if s not in D] + [tuple(int(x) for x in d6lib.decode(np.array([g]))[0]) for g in pool_idx[heur["added"]]]
            vh = d6lib.verify_two_methods(pts_h)
            res["heuristic_verification"] = vh
            print("heuristic verification ok:", vh["ok"], "M:", vh["M"], flush=True)
            if vh["ok"] and vh["M"] > 1120:
                wh, _ = write_witness({"n_dropped": len(D), "n_added": len(A)}, pts_h, vh, k, tag=a.tag + "-heur")
                res["heuristic_witness_path"] = os.path.basename(wh)
                res["heuristic_shared_verifier"] = run_shared_verifier(wh)
        summary["results"][f"k{k}"] = res
        with open(summary_path, "w") as f:
            json.dump(summary, f, indent=1)
        print("saved", summary_path, flush=True)


if __name__ == "__main__":
    main()
