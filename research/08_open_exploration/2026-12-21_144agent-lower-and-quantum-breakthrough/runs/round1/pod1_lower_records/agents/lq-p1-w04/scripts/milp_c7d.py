#!/usr/bin/env python3
"""Full dense 0-1 MILP for maximum independent set in C7^strong d (SciPy/HiGHS).

Model (maximize sum_v x_v):
  x_v in {0,1}, v in Z_7^d.
  Clique rows: for every t in Z_7^d, sum_{s in {0,1}^d} x_{t+s mod 7} <= 1.
  Optional WLOG symmetry break x_0 = 1 (any nonempty independent set can be
  translated to contain 0), with the 3^d-1 other points of 0's closed conflict
  neighbourhood fixed to 0.
  Optional valid fiber-alpha inequalities: for every coordinate fiber of
  dimension k (k fixed coordinates), sum over the fiber <= alpha(C7^strong k).
  alpha values used: k=1 -> 3 (trivial), k=2 -> 10, k=3 -> 33 (classical exact
  values, re-checked by exact HiGHS solves where available), k=4 -> 121
  (floor(vartheta(C7)^4), unconditional Lovasz floor = valid upper bound).

Usage example:
  python3 -B -W error milp_c7d.py --d 4 --cuts 1,2,3,4 --time-limit 120 \
      --tag d4_allcuts
"""
import argparse
import datetime
import hashlib
import itertools
import json
import os
import platform
import sys
import time

import numpy as np
from scipy import sparse
from scipy.optimize import Bounds, LinearConstraint, milp

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import c7common as C  # noqa: E402

# alpha(C7^strong j) upper bounds used for j-dimensional coordinate fibers.
# j=1: 3 (trivial); j=2: 10 exact; j=3: 33 exact; j=4: 121 = floor(vartheta^4)
# (valid Lovasz floor). For a whole d-dimensional space (j=d) the same values
# apply up to d=4; d=5 uses 401 = floor(vartheta^5).
ALPHA_FIBER = {1: 3, 2: 10, 3: 33, 4: 121}
GLOBAL_ALPHA = {1: 3, 2: 10, 3: 33, 4: 121, 5: 401}


def build_model(d, cuts, fix_origin, target_feas):
    n = 7 ** d
    coords = np.array(list(itertools.product(range(7), repeat=d)), dtype=np.int16)
    assert coords.shape == (n, d)
    powers = np.array([7 ** (d - 1 - i) for i in range(d)], dtype=np.int64)

    rows_parts = []
    cols_parts = []
    data_parts = []
    ub_parts = []
    lb_parts = []
    row_groups = {}

    def add_group(name, row_idx_lists, col_idx_lists, ub_val):
        # row_idx_lists: list of 1D arrays (one per row), col_idx_lists same lengths
        start = sum(len(a) for a in ub_parts)
        for r, c in zip(row_idx_lists, col_idx_lists):
            if np.ndim(r) == 0:
                rows_parts.append(np.full(len(c), start + int(r), dtype=np.int64))
            else:
                rows_parts.append(np.asarray(r, dtype=np.int64) + start)
            cols_parts.append(np.asarray(c, dtype=np.int64))
            data_parts.append(np.ones(len(c), dtype=np.float64))
        if row_idx_lists and np.ndim(row_idx_lists[0]) > 0:
            # vectorised group: local row indices are consecutive 0..nr-1
            nr = int(np.max(row_idx_lists[0])) + 1
        else:
            nr = len(row_idx_lists)
        ub_parts.append(np.full(nr, float(ub_val)))
        lb_parts.append(np.full(nr, -np.inf))
        row_groups[name] = {"start_row": start, "n_rows": nr}

    # --- maximum-clique inequalities (all 7^d cliques t+{0,1}^d) ---
    cr = []
    cc = []
    base = np.arange(n, dtype=np.int64)
    for off in itertools.product((0, 1), repeat=d):
        shifted = (coords + np.array(off, dtype=np.int16)) % 7
        cidx = shifted.astype(np.int64) @ powers
        cr.append(base)
        cc.append(cidx)
    add_group("cliques", cr, cc, 1.0)
    n_rows_cliques = n
    del cr, cc

    # --- valid fiber-alpha cuts ---
    # cuts lists the dimension j of the varying coordinate fiber:
    # choose j varying coordinates, fix the other d-j coordinates to any values,
    # and bound the sum over that 7^j-point fiber by alpha(C7^strong j).
    for j in sorted(cuts):
        if j > d:
            continue
        if j == d:
            alpha = GLOBAL_ALPHA[d]
            add_group(f"fiber{j}_global_alpha{alpha}", [0],
                      [np.arange(n, dtype=np.int64)], float(alpha))
            continue
        if j not in ALPHA_FIBER:
            continue
        alpha = ALPHA_FIBER[j]
        rl = []
        cl = []
        for vary in itertools.combinations(range(d), j):
            fixed = tuple(c for c in range(d) if c not in vary)
            for vals in itertools.product(range(7), repeat=len(fixed)):
                mask = np.ones(n, dtype=bool)
                for c, v in zip(fixed, vals):
                    mask &= (coords[:, c] == v)
                idx = np.nonzero(mask)[0]
                rl.append(len(rl))
                cl.append(idx)
        add_group(f"fiber{j}_alpha{alpha}", rl, cl, float(alpha))

    # --- optional feasibility target row sum x >= target_feas ---
    if target_feas is not None:
        start = sum(len(a) for a in ub_parts)
        rl = [0]
        cl = [np.arange(n, dtype=np.int64)]
        rows_parts.append(np.full(n, start, dtype=np.int64))
        cols_parts.append(np.arange(n, dtype=np.int64))
        data_parts.append(np.ones(n, dtype=np.float64))
        ub_parts.append(np.full(1, np.inf))
        lb_parts.append(np.array([float(target_feas)]))
        row_groups["feasibility_target"] = {"start_row": start, "n_rows": 1,
                                            "lower_bound": float(target_feas)}

    rows = np.concatenate(rows_parts)
    cols = np.concatenate(cols_parts)
    data = np.concatenate(data_parts)
    ub_rows = np.concatenate(ub_parts)
    lb_rows = np.concatenate(lb_parts)
    A = sparse.coo_array((data, (rows, cols)), shape=(len(ub_rows), n)).tocsc()

    lb = np.zeros(n, dtype=np.float64)
    ub = np.ones(n, dtype=np.float64)
    n_forced_zero = 0
    if fix_origin:
        lb[0] = 1.0
        ub[0] = 1.0
        for off in itertools.product((-1, 0, 1), repeat=d):
            if all(v == 0 for v in off):
                continue
            q = tuple(v % 7 for v in off)
            idx = C.encode(q, d)
            ub[idx] = 0.0
            n_forced_zero += 1
    bounds = Bounds(lb, ub)

    model_digest = hashlib.sha256()
    model_digest.update(A.indices.tobytes())
    model_digest.update(A.indptr.tobytes())
    model_digest.update(A.data.tobytes())
    model_digest.update(ub_rows.tobytes())
    model_digest.update(lb_rows.tobytes())
    model_digest.update(lb.tobytes())
    model_digest.update(ub.tobytes())

    stats = {
        "d": d,
        "n_vars": n,
        "n_rows": int(len(ub_rows)),
        "n_nonzeros": int(A.nnz),
        "row_groups": row_groups,
        "fix_origin": bool(fix_origin),
        "n_forced_zero_besides_origin": int(n_forced_zero),
        "cuts": sorted(int(k) for k in cuts),
        "cut_dimension_semantics": "j = number of varying coordinates; sum over 7^j fiber <= alpha_j",
        "alpha_fiber_values": {str(k): (GLOBAL_ALPHA[d] if k == d else ALPHA_FIBER.get(k))
                               for k in sorted(cuts) if k <= d},
        "target_feas": target_feas,
        "model_sha256": model_digest.hexdigest(),
    }
    return coords, A, lb_rows, ub_rows, bounds, stats


def evaluate_seed(seed_path, d, coords, A, lb_rows, ub_rows, fix_origin, stats):
    pts = C.parse_seed(seed_path, d)
    v, pts = C.verify_discrete([list(p) for p in pts], d, claimed_M=len(pts))
    if not v["pass"]:
        raise RuntimeError(f"seed {seed_path} failed exact verification")
    # translate seed so that its first point becomes origin (WLOG symmetry)
    shift = pts[0]
    tr = [tuple((p[i] - shift[i]) % 7 for i in range(d)) for p in pts]
    vtr, tr = C.verify_discrete([list(p) for p in tr], d, claimed_M=len(tr))
    assert vtr["pass"]
    x = np.zeros(coords.shape[0], dtype=np.float64)
    for p in tr:
        x[C.encode(p, d)] = 1.0
    occupancy = A @ x
    viol = np.nonzero((occupancy < lb_rows - 1e-9) | (occupancy > ub_rows + 1e-9))[0]
    out = {
        "seed_path": seed_path,
        "seed_M": len(pts),
        "seed_exact_verification": v["pass"],
        "translated_by_first_point_for_origin_fix": list(shift),
        "translated_M": len(tr),
        "constraint_rows_violated": int(len(viol)),
        "first_violated_rows": [int(i) for i in viol[:10]],
        "max_clique_row_occupancy": float(np.max(occupancy[: stats["row_groups"]["cliques"]["n_rows"]])),
        "origin_included_after_translation": bool(
            np.any(np.all(np.array(tr) == 0, axis=1))
        ),
        "origin_x": float(x[0]),
    }
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--d", type=int, required=True)
    ap.add_argument("--cuts", default="")
    ap.add_argument("--fix-origin", type=int, default=1)
    ap.add_argument("--target-feas", type=int, default=None)
    ap.add_argument("--objective", choices=["max", "zero"], default="max")
    ap.add_argument("--time-limit", type=float, default=60.0)
    ap.add_argument("--node-limit", type=int, default=None)
    ap.add_argument("--mip-rel-gap", type=float, default=0.0)
    ap.add_argument("--presolve", type=int, default=1)
    ap.add_argument("--no-disp", action="store_true")
    ap.add_argument("--tag", required=True)
    ap.add_argument("--out-dir", default=os.path.join(HERE, "..", "outputs"))
    ap.add_argument("--seed-file", default=None)
    ap.add_argument("--allow-empty", action="store_true")
    args = ap.parse_args()

    cuts = set()
    if args.cuts.strip():
        for tok in args.cuts.split(","):
            tok = tok.strip()
            if tok:
                cuts.add(int(tok))
    d = args.d
    t0 = time.perf_counter()
    coords, A, lb_rows, ub_rows, bounds, stats = build_model(
        d, cuts, bool(args.fix_origin), args.target_feas
    )
    build_secs = time.perf_counter() - t0
    n = stats["n_vars"]

    seed_report = None
    if args.seed_file:
        seed_report = evaluate_seed(args.seed_file, d, coords, A, lb_rows, ub_rows,
                                    bool(args.fix_origin), stats)

    if args.objective == "max":
        c = -np.ones(n, dtype=np.float64)
    else:
        c = np.zeros(n, dtype=np.float64)
    integrality = np.ones(n, dtype=np.uint8)
    options = {
        "disp": not args.no_disp,
        "presolve": bool(args.presolve),
        "time_limit": float(args.time_limit),
        "mip_rel_gap": float(args.mip_rel_gap),
    }
    if args.node_limit is not None:
        options["node_limit"] = int(args.node_limit)

    header = {
        "tag": args.tag,
        "stage": "milp_call",
        "started_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "python": sys.version.split()[0],
        "platform": platform.platform(),
        "numpy": np.__version__,
        "scipy": __import__("scipy").__version__,
        "args": vars(args),
        "model": stats,
        "model_build_seconds": build_secs,
        "seed_report": seed_report,
    }
    print("MODEL_HEADER_JSON " + json.dumps(header, sort_keys=True), flush=True)

    t1 = time.perf_counter()
    res = milp(
        c=c,
        integrality=integrality,
        bounds=bounds,
        constraints=LinearConstraint(A, lb_rows, ub_rows),
        options=options,
    )
    solve_secs = time.perf_counter() - t1

    res_fields = {}
    for k in ["status", "success", "message", "fun", "mip_node_count",
              "mip_dual_bound", "mip_gap", "nit", "nfev", "njev", "maxcv"]:
        v = getattr(res, k, None)
        if v is not None and isinstance(v, (np.floating, np.integer)):
            v = float(v) if isinstance(v, np.floating) else int(v)
        res_fields[k] = v

    x = getattr(res, "x", None)
    solution = None
    points = []
    if x is not None:
        points, diag = C.points_from_x(x, coords)
        ver, npts = C.verify_discrete([list(p) for p in points], d, claimed_M=len(points))
        solution = {
            "tag": args.tag,
            "d": d,
            "points": [list(p) for p in points],
            "claimed_M": len(points),
            "milp_recovery": diag,
            "exact_verification": ver,
        }
        # objective recomputed on 0/1-recovered points
        solution["milp_objective_on_recovered_points"] = (
            -float(len(points)) if args.objective == "max" else 0.0
        )

    # Cardinality bounds from the dual bound (only meaningful when maximizing sum x)
    card = {"objective": args.objective}
    if args.objective == "max" and res_fields.get("mip_dual_bound") is not None:
        card["dual_bound_on_neg_sum_x"] = float(res_fields["mip_dual_bound"])
        card["valid_upper_bound_on_M"] = float(-res_fields["mip_dual_bound"])
        card["floor_upper_bound_on_M"] = int(np.floor(-res_fields["mip_dual_bound"] + 1e-6))
    if solution is not None:
        card["recovered_M"] = len(points)

    result = {
        "tag": args.tag,
        "d": d,
        "header": header,
        "solve_seconds": solve_secs,
        "result_fields": res_fields,
        "cardinality_from_solver": card,
        "solution_recovered": solution is not None,
    }
    out_dir = os.path.abspath(args.out_dir)
    os.makedirs(out_dir, exist_ok=True)
    result_path = os.path.join(out_dir, f"{args.tag}_result.json")
    with open(result_path, "w", encoding="utf-8") as f:
        json.dump(result, f, indent=2, sort_keys=True)
        f.write("\n")
    if solution is not None:
        sol_path = os.path.join(out_dir, f"{args.tag}_solution.json")
        with open(sol_path, "w", encoding="utf-8") as f:
            json.dump(solution, f, indent=2, sort_keys=True)
            f.write("\n")
    else:
        sol_path = None

    summary = {
        "tag": args.tag,
        "d": d,
        "model": {k: stats[k] for k in ["n_vars", "n_rows", "n_nonzeros", "fix_origin",
                                        "n_forced_zero_besides_origin", "cuts"]},
        "build_seconds": build_secs,
        "solve_seconds": solve_secs,
        "result_fields": res_fields,
        "cardinality_from_solver": card,
        "seed_report": seed_report,
        "result_path": result_path,
        "solution_path": sol_path,
        "recovered_points_verified": (
            solution["exact_verification"]["pass"] if solution is not None else None
        ),
        "recovered_points_M": len(points) if solution is not None else None,
    }
    print("SUMMARY_JSON " + json.dumps(summary, sort_keys=True), flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
