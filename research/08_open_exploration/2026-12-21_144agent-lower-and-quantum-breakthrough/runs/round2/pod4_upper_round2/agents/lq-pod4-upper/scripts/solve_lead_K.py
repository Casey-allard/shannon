#!/usr/bin/env python3
"""Lead Round-2 direct-CLARABEL driver for the minimal degree-4 K lift.
Saves raw primal/dual vectors + compact receipt so independent manifests can be built.
"""
from __future__ import annotations
import argparse, json, time, hashlib
from pathlib import Path
import numpy as np

import clique_data
from direct_sdp import (
    solve, settings_dict, column_norm_scale, block_scale_frobenius,
    row_scale_equalities, row_scale_inequalities,
)

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--m", type=int, default=11)
    ap.add_argument("--mode", default="K")
    ap.add_argument("--tag", default="")
    ap.add_argument("--objective", default="max_p")
    ap.add_argument("--scaling", default="none", choices=["none", "column"])
    ap.add_argument("--settings", default="default")
    ap.add_argument("--p-fixed", type=float, default=None)
    ap.add_argument("--max-iter", type=int, default=None)
    ap.add_argument("--time-limit", type=float, default=None)
    args = ap.parse_args()
    tag = args.tag or f"{args.mode}_m{args.m}_{args.objective}_{args.scaling}_{args.settings}"
    t0 = time.time()
    print(f"[lead] build start mode={args.mode} m={args.m}", flush=True)
    data, aux = clique_data.build_clique_data(args.m, args.mode)
    print(f"[lead] build done {time.time()-t0:.1f}s n={data.n} blocks={[b.size for b in data.blocks]}", flush=True)
    skw = {}
    if args.max_iter is not None:
        skw["max_iter"] = int(args.max_iter)
    if args.time_limit is not None:
        skw["time_limit"] = float(args.time_limit)
    if args.settings == "tight":
        skw.update(tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    sv = settings_dict(**skw)
    kw = dict(settings=sv, objective=args.objective)
    if args.scaling == "column":
        kw["var_scale"] = column_norm_scale(data, include_rows=True)
    if args.p_fixed is not None:
        kw["p_fixed"] = float(args.p_fixed)
    t1 = time.time()
    rec = solve(data, **kw)
    print(f"[lead] solve done {time.time()-t1:.1f}s status={rec.get('status')}", flush=True)
    # save raw arrays
    arrays = {}
    for k in ("x", "y", "s", "z"):
        if isinstance(rec.get(k), np.ndarray):
            arrays[k] = rec[k]
    jpath = OUT / f"{tag}.json"
    npath = OUT / f"{tag}_raw.npz"
    json_rec = {k: v for k, v in rec.items() if k not in ("x", "y", "s", "z")}
    with open(jpath, "w") as f:
        json.dump(json_rec, f, indent=1, default=str)
    if arrays:
        np.savez_compressed(str(npath), **arrays)
        with open(npath, "rb") as f:
            h = hashlib.sha256(f.read()).hexdigest()
        print(f"[lead] saved {jpath.name}, {npath.name} sha256={h}", flush=True)
    # also save equality/inequality matrices + block metadata (CSR) for verification/manifest
    import scipy.sparse as sp
    model = {
        "n": int(data.n), "p_idx": int(data.p_idx),
        "block_names": [b.name for b in data.blocks],
        "block_sizes": [int(b.size) for b in data.blocks],
        "eq_shape": list(data.eq_rows.shape), "eq_rhs": np.asarray(data.eq_rhs).tolist() if hasattr(data, "eq_rhs") else None,
        "ineq_shape": list(data.ineq_rows.shape),
    }
    with open(OUT / f"{tag}_modelmeta.json", "w") as f:
        json.dump(model, f, indent=1)
    print(f"[lead] total {time.time()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
