#!/usr/bin/env python3
"""Track M — batch driver: certified theta for a list of vertex files.
CLI: python m_theta_batch.py <outdir> <time_limit_s_per_graph> <tol> <maxit> <verts1> [<verts2> ...]
Writes <outdir>/<stem>_theta.json, <stem>_cert.npz (for v_cert_check.py), <stem>_admm.log."""
import json, os, sys, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from m_theta_admm import theta_of_vertex_set, save_cert

outdir, tl, tol, maxit = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4])
os.makedirs(outdir, exist_ok=True)
for path in sys.argv[5:]:
    stem = os.path.splitext(os.path.basename(path))[0]
    P = np.loadtxt(path, dtype=np.int64)
    t0 = time.time()
    with open(os.path.join(outdir, stem + "_admm.log"), "w") as log:
        res = theta_of_vertex_set(P, tol=tol, maxit=maxit, log=log, time_limit=tl)
    save_cert(os.path.join(outdir, stem), P, res)
    summ = {"file": path, "n": res["n"], "m": res["m"], "ncomp": res["ncomp"], "theta_lb": res["lb"],
            "theta_ub": res["ub"], "rate_lb": res["lb"] ** 0.2, "rate_ub": res["ub"] ** 0.2, "secs": time.time() - t0,
            "iters": [c["iters"] for c in res["comps"]], "comp_sizes": [len(c["idx"]) for c in res["comps"]]}
    with open(os.path.join(outdir, stem + "_theta.json"), "w") as f:
        json.dump(summ, f, indent=1)
    print(json.dumps(summ), flush=True)
