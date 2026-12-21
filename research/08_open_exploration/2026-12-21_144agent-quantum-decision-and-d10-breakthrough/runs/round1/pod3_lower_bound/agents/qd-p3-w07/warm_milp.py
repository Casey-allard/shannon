#!/usr/bin/env python3
"""Same exact outer-layer set-packing MILP as outer_milp.py, solved with the
scipy-bundled HiGHS 1.12 through its internal _core binding so that the known
seed solution (M=134705) can be supplied as a warm-start incumbent.

Run:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error warm_milp.py --preset seed5 --time-limit 120
"""
from __future__ import annotations

import argparse
import json
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.sparse import csc_matrix
from scipy.optimize._highspy._core import (
    _Highs, HighsLp, HighsSparseMatrix, HighsModelStatus, HighsVarType,
)

from outerlib import (
    closed_neighborhood_mask, popcount, points_from_mask, baseline_report,
)
import outer_milp as om

HERE = Path(__file__).resolve().parent


def build_model(preset):
    pts, slices, L, Lidx, edges, g, namedbits = om.load_data()
    lib = om.build_library(preset, g, namedbits)
    K = len(lib)
    masks = [m for _, m in lib]
    labels = [lab for lab, _ in lib]
    weights = [popcount(m) for m in masks]
    Nm = [closed_neighborhood_mask(m) for m in masks]
    incompat = [(i, j) for i in range(K) for j in range(K)
                if (Nm[i] & masks[j]) != 0]
    ncos = len(L)
    nvar = ncos * K
    rows = []
    cols = []
    data = []
    ub = []
    row = 0
    for c in range(ncos):
        for o in range(K):
            rows.append(row); cols.append(c * K + o); data.append(1.0)
        ub.append(1.0); row += 1
    for (ci, cj) in edges:
        for (o, op) in incompat:
            rows.append(row); cols.append(ci * K + o); data.append(1.0)
            rows.append(row); cols.append(cj * K + op); data.append(1.0)
            ub.append(1.0); row += 1
    A = csc_matrix((np.array(data, dtype=np.float64), (rows, cols)), shape=(row, nvar))
    cvec = np.zeros(nvar)
    for ci in range(ncos):
        for o in range(K):
            cvec[ci * K + o] = -float(weights[o])
    # warm start vector from the seed slices
    x0 = np.zeros(nvar)
    seed_slice_to_opt = {}
    for o, m in enumerate(masks):
        seed_slice_to_opt.setdefault(m, o)
    missing = 0
    for ci, c in enumerate(L):
        sb = om.bitmask(slices[c])
        if sb in seed_slice_to_opt:
            x0[ci * K + seed_slice_to_opt[sb]] = 1.0
        else:
            missing += 1
    return dict(pts=pts, slices=slices, L=L, edges=edges, lib=lib, K=K,
                masks=masks, labels=labels, weights=weights,
                A=A, cvec=cvec, ub=np.array(ub), nvar=nvar, nrow=row,
                x0=x0, missing=missing)


def solve(args):
    t0 = time.time()
    md = build_model(args.preset)
    K = md["K"]; nvar = md["nvar"]; nrow = md["nrow"]
    masks = md["masks"]; weights = md["weights"]; labels = md["labels"]
    x0 = md["x0"]
    obj0 = int(round(sum(weights[o] for ci in range(len(md["L"]))
                        for o in range(K) if x0[ci * K + o] > 0.5)))
    print(f"preset={args.preset} vars={nvar} rows={nrow} lib={K} "
          f"warm_start_obj={obj0} missing_cosets={md['missing']}", flush=True)

    h = _Highs()
    h.setOptionValue("output_flag", args.highs_log)
    h.setOptionValue("time_limit", float(args.time_limit))
    h.setOptionValue("mip_rel_gap", 0.0)
    h.setOptionValue("threads", 1)
    lp = HighsLp()
    lp.num_col_ = nvar
    lp.num_row_ = nrow
    lp.col_cost_ = md["cvec"]
    lp.col_lower_ = np.zeros(nvar)
    lp.col_upper_ = np.ones(nvar)
    lp.row_lower_ = np.full(nrow, -1e30)
    lp.row_upper_ = md["ub"]
    lp.integrality_ = [HighsVarType.kInteger] * nvar
    Amat = HighsSparseMatrix()
    Acsc = md["A"].tocsc()
    Amat.num_col_ = nvar
    Amat.num_row_ = nrow
    Amat.start_ = Acsc.indptr.astype(np.int32)
    Amat.index_ = Acsc.indices.astype(np.int32)
    Amat.value_ = Acsc.data.astype(np.float64)
    lp.a_matrix_ = Amat
    st = h.passModel(lp)
    print("passModel status", st, flush=True)
    nz = np.nonzero(x0)[0].astype(np.int32)
    print("setSolution status", h.setSolution(0, nz, x0[nz]), flush=True)
    t1 = time.time()
    h.run()
    solve_s = time.time() - t1
    info = h.getInfo()
    status = h.getModelStatus()
    sol = h.getSolution()
    x = np.array(sol.col_value)
    chosen = []
    total = 0
    usage = {}
    for ci in range(len(md["L"])):
        opts = [o for o in range(K) if x[ci * K + o] > 0.5]
        if len(opts) > 1:
            raise RuntimeError(f"coset {ci} multiple options {opts}")
        if opts:
            o = opts[0]
            chosen.append((ci, o))
            total += weights[o]
            if masks[o] != 0:
                usage[labels[o]] = usage.get(labels[o], 0) + 1
    msg = getattr(status, "name", str(status))
    out = {
        "preset": args.preset,
        "time_limit": args.time_limit,
        "variables": int(nvar),
        "constraints": int(nrow),
        "library_size": K,
        "warm_start_obj": obj0,
        "missing_cosets": md["missing"],
        "solve_seconds": round(solve_s, 2),
        "model_status": str(msg),
        "hiGHS_objective": float(info.objective_function_value),
        "mip_dual_bound": float(info.mip_dual_bound),
        "mip_gap": float(info.mip_gap),
        "mip_node_count": int(info.mip_node_count),
        "incumbent_total": int(total),
        "incumbent_nonempty_cosets": len([1 for ci, o in chosen if masks[o] != 0]),
        "option_usage": usage,
        "seed_total": 134705,
        "total_seconds": round(time.time() - t0, 2),
    }
    print(json.dumps({k: v for k, v in out.items() if k != "option_usage"}, indent=1))
    print("usage", usage[:20] if isinstance(usage, list) else usage, flush=True)
    if total > 134705:
        cand_pts = []
        for ci, o in chosen:
            c = md["L"][ci]
            for y in points_from_mask(masks[o]):
                cand_pts.append(list(c) + list(y))
        out["candidate_M"] = len(cand_pts)
        assert len(set(map(tuple, cand_pts))) == len(cand_pts) == total
        # exact verification of the materialized set
        ns = defaultdict(set)
        for p in cand_pts:
            ns[tuple(p[:5])].add(tuple(p[5:]))
        from outerlib import bitmask, is_independent_bits, OFFS5
        for cc, S in ns.items():
            assert is_independent_bits(bitmask(S)), cc
        NL = sorted(ns)
        for ci in NL:
            nb = closed_neighborhood_mask(bitmask(ns[ci]))
            for d in OFFS5:
                cj = tuple((ci[k] + d[k]) % 7 for k in range(5))
                if cj in ns and cj > ci:
                    assert (nb & bitmask(ns[cj])) == 0, (ci, cj)
        out["materialized_exact_slice_check"] = True
        out["candidate_beats_baseline"] = bool(baseline_report(total)["beats_baseline"])
        if args.write_witness:
            import hashlib
            wname = f"qd-p3-w07-outer-warm-{args.preset}-d10-M{total}.json"
            wit = {
                "witness_id": f"qd-p3-w07-outer-warm-{args.preset}-d10-M{total}",
                "kind": "discrete_z7",
                "d": 10,
                "claimed_M": total,
                "points": cand_pts,
                "representation": "outer_layer_milp_coset_slices",
                "source": {"agent": "qd-p3-w07", "preset": args.preset,
                           "method": "exact set-packing MILP over (coset, inner-slice option)"},
            }
            s = json.dumps(wit, separators=(",", ":")) + "\n"
            with open(HERE / wname, "w") as f:
                f.write(s)
            out["witness_file"] = wname
            out["witness_sha256"] = hashlib.sha256(s.encode()).hexdigest()
            print("WROTE WITNESS", wname, out["witness_sha256"], flush=True)
    outfile = HERE / f"warm_milp_{args.preset}_results.json"
    with open(outfile, "w") as f:
        json.dump(out, f, indent=1)
    print("wrote", outfile.name, flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--preset", default="seed5", choices=["seed5", "named"])
    ap.add_argument("--time-limit", type=float, default=120.0)
    ap.add_argument("--write-witness", action="store_true")
    ap.add_argument("--highs-log", action="store_true")
    args = ap.parse_args()
    solve(args)
