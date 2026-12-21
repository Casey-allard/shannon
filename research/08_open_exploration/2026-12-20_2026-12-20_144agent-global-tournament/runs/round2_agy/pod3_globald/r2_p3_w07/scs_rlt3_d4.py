#!/opt/homebrew/opt/python@3.15/bin/python3
"""High-precision SCS solver + exact RLT-3 cutting-plane loop on FULL 19-block C_7^4."""
from __future__ import annotations

import itertools
import json
import math
import pickle
import sys
import time
from pathlib import Path

import numpy as np
import scipy.sparse as sp
import scs

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import script as sc
import scs_preview_d4 as sp4


def run_scs(m, label, eps=1e-8, max_iters=15000, verbose=False, **kw):
    q_obj, sign, A, b, z_dim, l_dim, s_dims, psd_meta, A_eq, b_eq = sp4.build_conic_data(m, scs_lower=True, **kw)
    data = {"P": None, "A": A, "b": b, "c": q_obj}
    cone = {"z": z_dim, "l": l_dim, "s": s_dims}
    t0 = time.perf_counter()
    sol = scs.solve(data, cone, eps_abs=eps, eps_rel=eps, max_iters=max_iters, verbose=verbose)
    dt = time.perf_counter() - t0
    x = sol["x"]
    s = sol["s"]
    y = sol["y"]
    a_val = x[: m.n_a]
    z_val = x[m.n_a :]
    phi = float(a_val[0] / m.c)
    edge = float((m.edge_weights @ a_val) / m.c)
    p_obj = float(sign * sol["info"]["pobj"])
    d_obj = float(sign * sol["info"]["dobj"])
    eq_res = float(np.max(np.abs(A_eq @ x - b_eq)))
    # Check non-zero primal/dual PSD violations
    min_peig = min(
        float(np.min(np.linalg.eigvalsh(0.5 * (M + M.T))))
        for _, _, rk, lo, hi in psd_meta
        for M in (sp4.unsvec_lower(s[lo:hi], rk),)
    )
    min_deig = min(
        float(np.min(np.linalg.eigvalsh(0.5 * (M + M.T))))
        for _, _, rk, lo, hi in psd_meta
        for M in (sp4.unsvec_lower(y[lo:hi], rk),)
    )
    info = sol["info"]
    print(
        f"[{label}] {info['status']} it={info['iter']} t={dt:.2f}s "
        f"pobj={p_obj:.8f} dobj={d_obj:.8f} gap={abs(p_obj-d_obj):.2e} "
        f"phi={phi:.8f} edge={edge:.8f} psi={phi+edge:.8f} "
        f"peig={min_peig:.2e} deig={min_deig:.2e} eq={eq_res:.2e} "
        f"pres={info['res_pri']:.2e} dres={info['res_dual']:.2e}",
        flush=True,
    )
    return {
        "label": label, "status": info["status"], "iter": int(info["iter"]), "t": dt,
        "pobj": p_obj, "dobj": d_obj, "gap": abs(p_obj - d_obj),
        "phi": phi, "edge": edge, "psi": phi + edge,
        "min_peig": min_peig, "min_deig": min_deig, "eq_res": eq_res,
        "pres": float(info["res_pri"]), "dres": float(info["res_dual"]),
        "a": a_val, "z": z_val,
    }


def main():
    cache = HERE / "_cache_c7_d4.pkl"
    with open(cache, "rb") as fh:
        m = pickle.load(fh)
    print(f"Loaded C_7^4: n_a={m.n_a} n_vars={m.n_vars} blocks={len(m.blocks)}", flush=True)

    print("\n=== 1. Base C_7^4 P_4(vartheta) at eps=1e-8 (no RLT-3 cuts) ===", flush=True)
    r_01 = run_scs(m, "M0+M1 (phi)", use_M1=True, use_MQ=False, objective="phi", eps=1e-8, max_iters=15000)
    r_q = run_scs(m, "M0+M1+MQ (phi)", use_M1=True, use_MQ=True, objective="phi", eps=1e-8, max_iters=15000)
    r_e = run_scs(m, "M0+M1+MQ (min edge)", use_M1=True, use_MQ=True, objective="edge", eps=1e-8, max_iters=15000)

    print("\n=== 2. Check RLT-3 violations & cutting planes on M0+M1+MQ ===", flush=True)
    cuts = []
    cur = r_q
    hist = []
    for rnd in range(8):
        nc, st = m.find_rlt3_cuts(cur["a"], cur["z"], max_neg=35, max_ub=20, max_clique=40, tol=1e-5)
        print(f"  round {rnd} RLT-3 stats: {st}, added {len(nc)} cuts (total {len(cuts)+len(nc)})", flush=True)
        hist.append({"round": rnd, "phi": cur["phi"], "edge": cur["edge"], "psi": cur["psi"],
                     "rlt3_stats": st, "n_cuts_before": len(cuts), "added": len(nc)})
        if not nc:
            break
        cuts.extend(nc)
        cur = run_scs(m, f"M0+M1+MQ+RLT3({len(cuts)}) (phi)", use_M1=True, use_MQ=True,
                      extra_cuts=cuts, objective="phi", eps=1e-7, max_iters=15000)
        if cur["phi"] < 0.99999 and rnd >= 2:
            # Keep going to see how low it goes!
            pass

    print("\n=== 3. Final min E_edge with all RLT-3 cuts ===", flush=True)
    r_ec = run_scs(m, f"M0+M1+MQ+RLT3({len(cuts)}) (min edge)", use_M1=True, use_MQ=True,
                   extra_cuts=cuts, objective="edge", eps=1e-7, max_iters=15000)

    out = {
        "base_M0_M1": {k: v for k, v in r_01.items() if k not in ("a", "z")},
        "base_M0_M1_MQ": {k: v for k, v in r_q.items() if k not in ("a", "z")},
        "base_min_edge": {k: v for k, v in r_e.items() if k not in ("a", "z")},
        "rlt3_rounds": hist,
        "final_phi": {k: v for k, v in cur.items() if k not in ("a", "z")},
        "final_min_edge": {k: v for k, v in r_ec.items() if k not in ("a", "z")},
        "total_cuts": len(cuts),
    }
    (HERE / "scs_rlt3_d4.json").write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    # Save cuts so CLARABEL can use exact same cuts!
    with open(HERE / "_cuts_c7_d4.pkl", "wb") as fh:
        pickle.dump(cuts, fh)
    print(f"Wrote scs_rlt3_d4.json and _cuts_c7_d4.pkl ({len(cuts)} cuts)", flush=True)


if __name__ == "__main__":
    main()
