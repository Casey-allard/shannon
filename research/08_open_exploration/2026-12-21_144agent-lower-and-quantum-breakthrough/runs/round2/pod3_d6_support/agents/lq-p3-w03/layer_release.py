"""Exact single 5D-layer releases around d6 M=1120.

For each coordinate j in 0..5 and each value c in 0..6, freeze all witness
points with x_j != c, allow only vertices in the 5D layer x_j=c that are not
in the closed 3^5-neighbourhood of any frozen point, and solve the exact
maximum independent set (MIS) of that induced conflict graph on Z7^5 via
SciPy/HiGHS MILP (integrality binary, all conflict edges x_u+x_v <= 1,
mip_rel_gap=0, status Optimal required).

If opt > current layer size, build and save a full verified d=6 witness.
"""
from __future__ import annotations

import itertools
import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import coo_matrix

from exact_utils import (BASE_WITNESS, HERE, load_witness, verify_two_methods,
                         sha256_file, sha256_points, make_witness_dict, beats_certified_baseline)

OFFS = np.array(list(itertools.product((-1, 0, 1), repeat=6)), dtype=np.int64)
RESULTS_FILE = HERE / "layer_results.json"


def candidate_graph(rest_arr):
    """All upper-triangle conflict pairs (cyclic L_inf <= 1 in all 5 coords)."""
    n = len(rest_arr)
    ii = []
    jj = []
    for i in range(n):
        diff = np.abs(rest_arr[i] - rest_arr[i + 1:])
        dc = np.minimum(diff, 7 - diff)
        conflict = np.all(dc <= 1, axis=1)
        js = np.nonzero(conflict)[0] + (i + 1)
        if len(js):
            ii.extend([i] * len(js))
            jj.extend(js.tolist())
    return np.asarray(ii, dtype=np.int64), np.asarray(jj, dtype=np.int64)


def solve_mis_milp(n, ii, jj, time_limit=180.0):
    if n == 0:
        return {"opt": 0, "sel": [], "status": "empty", "optimal": True, "time": 0.0}
    rows = np.arange(len(ii))
    A = coo_matrix((np.ones(2 * len(ii), dtype=np.float64),
                    (np.concatenate([rows, rows]), np.concatenate([ii, jj]))),
                   shape=(len(ii), n)).tocsr()
    c = -np.ones(n, dtype=np.float64)
    t0 = time.time()
    res = milp(c=c, integrality=np.ones(n), bounds=Bounds(0, 1),
               constraints=LinearConstraint(A, -np.inf, 1.0),
               options={"time_limit": time_limit, "presolve": True,
                        "mip_rel_gap": 0.0, "disp": False})
    dt = time.time() - t0
    optimal = bool(res.status == 0 and res.x is not None and "Optimal" in str(res.message))
    out = {"status": f"{res.status}:{res.message}", "optimal": optimal, "time": round(dt, 3)}
    for attr in ("mip_dual_bound", "mip_gap", "mip_node_count"):
        if hasattr(res, attr):
            val = getattr(res, attr)
            try:
                out[attr] = float(val) if val is not None else None
            except Exception:
                out[attr] = str(val)
    if res.x is not None:
        sel = np.nonzero(res.x > 0.5)[0].tolist()
        out["sel"] = sel
        out["opt"] = int(round(-res.fun)) if np.isfinite(res.fun) else None
        out["selected_sum_x"] = round(float(res.x[sel].sum()), 9) if sel else 0.0
    else:
        out["sel"] = []
        out["opt"] = None
    return out


def main():
    resume = "--resume" in sys.argv
    time_limit = 180.0
    for a in sys.argv[1:]:
        if a.startswith("--time-limit="):
            time_limit = float(a.split("=", 1)[1])
    base_w, pts_list = load_witness(BASE_WITNESS)
    pts = np.asarray(pts_list, dtype=np.int64)
    M = len(pts)
    assert M == 1120
    vbase = verify_two_methods(pts_list, 6)
    assert vbase["both_ok"]
    print(f"base M={M} verified both methods; sha256_points={vbase['sha256_points']} "
          f"file_sha={sha256_file(BASE_WITNESS)}", flush=True)

    if resume and RESULTS_FILE.exists():
        with open(RESULTS_FILE, "r", encoding="utf-8") as fh:
            state = json.load(fh)
        existing = {f"{r['coord']},{r['value']}": r for r in state.get("layers", [])
                    if r.get("optimal")}
    else:
        state = {}
        existing = {}
    layers_done = dict(existing)

    # count[x] = number of witness points p with x in N[p] (closed 3^6 box).
    N = 7 ** 6
    count = np.zeros((7,) * 6, dtype=np.int16)
    allpos = (pts[:, None, :] + OFFS[None, :, :]) % 7
    flat = np.ravel_multi_index(tuple(allpos.reshape(-1, 6).T), (7,) * 6)
    np.add.at(count.reshape(-1), flat, 1)

    layers = []
    improvements = []
    for j in range(6):
        for c in range(7):
            key = f"{j},{c}"
            cur = int((pts[:, j] == c).sum())
            if key in layers_done:
                rec = layers_done[key]
                assert rec["cur"] == cur
                layers.append(rec)
                if rec.get("improved"):
                    improvements.append(rec)
                print(f"[resume] j={j} c={c} cur={cur} cand={rec['cand']} opt={rec['opt']} "
                      f"status={rec['status']}", flush=True)
                continue
            cpts = pts[pts[:, j] == c]
            # temporarily subtract this layer's points from count
            if len(cpts):
                pos = (cpts[:, None, :] + OFFS[None, :, :]) % 7
                fl = np.ravel_multi_index(tuple(pos.reshape(-1, 6).T), (7,) * 6)
                np.add.at(count.reshape(-1), fl, -1)
            idx = [np.array([c]) if k == j else np.arange(7) for k in range(6)]
            sub = count[np.ix_(*idx)]
            cand = np.argwhere(sub == 0)
            if len(cpts):
                np.add.at(count.reshape(-1), fl, 1)
            rest = [k for k in range(6) if k != j]
            rest_arr = cand[:, rest].astype(np.int64)
            # sanity: all current layer points are candidates
            cur_set = {tuple(int(x) for x in p) for p in cpts[:, rest]}
            cand_set = {tuple(int(x) for x in row) for row in rest_arr}
            assert cur_set <= cand_set, (j, c, len(cur_set - cand_set))
            ii, jj = candidate_graph(rest_arr)
            t0 = time.time()
            sol = solve_mis_milp(len(rest_arr), ii, jj, time_limit=time_limit)
            sel = sol["sel"]
            # exact verification of the selected layer independent set
            sel_pts = [tuple(int(x) for x in rest_arr[i]) for i in sel]
            sel_ok = True
            if len(sel_pts) != len(set(sel_pts)):
                sel_ok = False
            for a in range(len(sel_pts)):
                for b in range(a + 1, len(sel_pts)):
                    if max(min((sel_pts[a][k] - sel_pts[b][k]) % 7,
                               7 - (sel_pts[a][k] - sel_pts[b][k]) % 7) for k in range(5)) <= 1:
                        sel_ok = False
                        break
                if not sel_ok:
                    break
            rec = {
                "coord": j, "value": c, "cur": cur, "cand": int(len(rest_arr)),
                "edges": int(len(ii)), "opt": sol["opt"],
                "status": sol["status"], "optimal": sol["optimal"],
                "time": sol["time"], "selected_verified_independent": sel_ok,
                "selected_sum_x": sol.get("selected_sum_x"),
                "mip_dual_bound": sol.get("mip_dual_bound"),
                "mip_gap": sol.get("mip_gap"),
                "mip_node_count": sol.get("mip_node_count"),
                "improved": False,
            }
            assert sel_ok, (j, c)
            if sol["optimal"]:
                # Independent lower bound cur <= opt by current layer;
                # independent check of selected size == opt.
                assert len(sel) == sol["opt"], (len(sel), sol["opt"])
                assert sol["opt"] >= cur, (j, c, sol["opt"], cur)
            if sol["optimal"] and sol["opt"] > cur:
                frozen = pts[pts[:, j] != c]
                newpts = []
                for row in rest_arr[sel]:
                    p = [0] * 6
                    for k, ax in enumerate(rest):
                        p[ax] = int(row[k])
                    p[j] = c
                    newpts.append(p)
                full = [tuple(int(x) for x in row) for row in frozen] + \
                       [tuple(int(x) for x in p) for p in newpts]
                vfull = verify_two_methods(full, 6)
                assert vfull["both_ok"]
                rec["improved"] = True
                rec["full_M"] = len(full)
                rec["full_sha256_points"] = vfull["sha256_points"]
                rec["beats_certified_baseline"] = beats_certified_baseline(len(full), 6)
                wid = f"lq-p3-w03-d6-M{len(full)}-layer-j{j}c{c}-v1"
                wd = make_witness_dict(
                    full, 6, wid,
                    f"exact single 5D-layer release from d6 M1120, coord {j} value {c} optimum {sol['opt']} > {cur}",
                    {"base_witness_sha256": sha256_file(BASE_WITNESS),
                     "coord": j, "value": c, "layer_opt": sol["opt"], "layer_cur": cur})
                wpath = HERE / f"witness_d6_M{len(full)}_layer_j{j}c{c}.json"
                wpath.write_text(json.dumps(wd, indent=1) + "\n")
                rec["witness_path"] = wpath.name
                rec["witness_file_sha256"] = sha256_file(wpath)
                improvements.append(rec)
                print(f"  *** IMPROVEMENT j={j} c={c}: {cur} -> {sol['opt']} full M={len(full)} "
                      f"sha={vfull['sha256_points'][:16]} ***", flush=True)
            layers.append(rec)
            layers_done[key] = rec
            # checkpoint after every layer
            state = {
                "agent": "lq-p3-w03",
                "task": "exact_single_5D_layer_release_d6_M1120",
                "base_witness": str(BASE_WITNESS),
                "base_witness_file_sha256": sha256_file(BASE_WITNESS),
                "base_M": M,
                "base_sha256_points": vbase["sha256_points"],
                "base_two_methods_ok": vbase["both_ok"],
                "layers": layers,
                "num_layers_optimal": sum(1 for r in layers if r.get("optimal")),
                "num_improvements": len(improvements),
            }
            tmp = RESULTS_FILE.with_suffix(".json.tmp")
            tmp.write_text(json.dumps(state, indent=2) + "\n")
            tmp.replace(RESULTS_FILE)
            print(f"j={j} c={c}: cur={cur:3d} cand={len(rest_arr):4d} edges={len(ii):6d} "
                  f"opt={sol['opt']} optimal={sol['optimal']} time={sol['time']:.2f}s "
                  f"status={str(sol['status'])[:42]}", flush=True)

    all_layers = sorted(layers, key=lambda r: (r["coord"], r["value"]))
    unresolved = [r for r in all_layers if not r.get("optimal")]
    summary = {
        "num_layers_total": 42,
        "num_layers_optimal": sum(1 for r in all_layers if r.get("optimal")),
        "num_unresolved": len(unresolved),
        "sum_cur": sum(r["cur"] for r in all_layers),
        "sum_opt": sum(r["opt"] for r in all_layers if r.get("optimal")),
        "num_improvements": len(improvements),
        "improvements": improvements,
        "all_opt_equals_cur": all(r.get("opt") == r["cur"] for r in all_layers if r.get("optimal")),
    }
    final = {
        "agent": "lq-p3-w03",
        "task": "exact_single_5D_layer_release_d6_M1120",
        "base_witness": str(BASE_WITNESS),
        "base_witness_file_sha256": sha256_file(BASE_WITNESS),
        "base_M": M,
        "base_sha256_points": vbase["sha256_points"],
        "base_two_methods_ok": vbase["both_ok"],
        "solver": "scipy.optimize.milp (HiGHS), binary vars, all conflict edge constraints x_u+x_v<=1, mip_rel_gap=0",
        "layers": all_layers,
        "summary": summary,
    }
    RESULTS_FILE.write_text(json.dumps(final, indent=2) + "\n")
    print("SUMMARY", json.dumps(summary, indent=2)[:2000], flush=True)
    print("wrote", RESULTS_FILE.name, flush=True)


if __name__ == "__main__":
    main()
