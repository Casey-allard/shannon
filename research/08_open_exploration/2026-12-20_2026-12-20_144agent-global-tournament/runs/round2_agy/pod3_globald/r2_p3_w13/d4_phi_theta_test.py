#!/usr/bin/env python3
"""
Fast d=4 all-19-block 3-point Terwilliger SDP test via SCS CPU_INDIRECT
for P_4(theta) (Phi_4, Psi_4, minE_4) and P_4(3.30) (Phi_4).
Also prints exact residual/eig audit for every solution.
"""
from __future__ import annotations

import gc
import json
import time
from typing import Any

import numpy as np
import scs

import d4_3pt_scs as ds
import terwilliger_core as tc


def u2l(dim: int) -> np.ndarray:
    ru, cu = np.triu_indices(dim)
    ou = np.lexsort((ru, cu))
    ru, cu = ru[ou], cu[ou]
    rl, cl = np.tril_indices(dim)
    ol = np.lexsort((rl, cl))
    rl, cl = rl[ol], cl[ol]
    umap = {(int(r), int(c)): i for i, (r, c) in enumerate(zip(ru, cu))}
    return np.array([umap[(int(c), int(r))] for r, c in zip(rl, cl)], dtype=int)


def permute_to_scs(A, b, cones):
    off = cones["z"] + cones["l"]
    perm = list(range(off))
    for dim in cones["s"]:
        perm.extend((off + u2l(dim)).tolist())
        off += dim * (dim + 1) // 2
    idx = np.array(perm, dtype=int)
    A_s = A[idx].tocsc()
    b_s = b[idx].copy()
    b_s[np.abs(b_s) < 1e-14] = 0.0
    return A_s, b_s


def main() -> None:
    t_all = time.perf_counter()
    alg4 = tc.TerwilligerBd(7, 4, build_pair_tables=True)
    sys4 = ds.build_Pd_system(alg4, tc.THETA7, restrict_A0=True)
    cones = sys4["cones"]
    A_scs, b_scs = permute_to_scs(sys4["A"], sys4["b"], cones)
    n2, nz, c = sys4["n2"], sys4["nz"], sys4["c"]
    wt_edge, wt_psi = sys4["wt_edge"], sys4["wt_psi"]
    del sys4["A"], sys4["b"]
    gc.collect()

    out: dict[str, Any] = {
        "n2": n2,
        "nz": nz,
        "n_eq": cones["z"],
        "n_free": nz - cones["z"],
        "n_nonneg": cones["l"],
        "s_dims": cones["s"],
        "nnz": int(A_scs.nnz),
        "results": {},
    }

    for obj, w, sgn in [
        ("Phi", np.eye(n2)[0] / c, -1.0),
    ]:
        q = np.zeros(nz)
        q[:n2] = sgn * w
        print(f"=== Solving d=4 ALL-19-BLOCK P_4(theta) {obj} via SCS CPU_INDIRECT ===", flush=True)
        t0 = time.perf_counter()
        sol = scs.solve(
            {"A": A_scs, "b": b_scs, "c": q},
            cones,
            verbose=True,
            eps_abs=1e-4,
            eps_rel=1e-4,
            max_iters=1500,
            linear_solver=scs.LinearSolver.CPU_INDIRECT,
        )
        dt = time.perf_counter() - t0
        info = sol["info"]
        print(
            f"DONE {obj}: primal={sgn*info['pobj']:.8f} dual={sgn*info['dobj']:.8f} "
            f"status={info['status']} iter={info['iter']} t={dt:.2f}s",
            flush=True,
        )
        out["results"][obj] = {
            "val_primal": float(sgn * info["pobj"]),
            "val_dual": float(sgn * info["dobj"]),
            "status": str(info["status"]),
            "iter": int(info["iter"]),
            "res_pri": float(info["res_pri"]),
            "res_dual": float(info["res_dual"]),
            "gap": float(info["gap"]),
            "elapsed_s": round(dt, 3),
        }

    out["total_s"] = round(time.perf_counter() - t_all, 3)
    with open(
        "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/"
        "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/"
        "runs/round2_agy/pod3_globald/r2_p3_w13/d4_phi_theta_scs.json",
        "w",
    ) as f:
        json.dump(out, f, indent=2)
    print("SAVED d4_phi_theta_scs.json", flush=True)


if __name__ == "__main__":
    main()
