#!/usr/bin/env python3
"""Build a feasible m=10 control witness (classical Hales-style independent-set
frame) in the exact `povm_code` manifest format of the shared Pod-6 verifier,
then invoke the shared verifier on it.

Run from lower/:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
      agents/lq-pod4-lower/scripts/make_m10_control.py
"""
import hashlib
import json
import os
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
AGENT = os.path.dirname(HERE)
LOWER = os.path.dirname(os.path.dirname(AGENT))
sys.path.insert(0, os.path.join(LOWER, "common"))
sys.path.insert(0, HERE)
import c7sq  # noqa: E402
import lead_constraints_and_baseline as base  # noqa: E402

OUT = os.path.join(AGENT, "outputs", "m10_control")
os.makedirs(OUT, exist_ok=True)
CAMPAIGN = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(LOWER))))
VERIFIER = os.path.join(CAMPAIGN, "checks", "verify_lower_and_quantum.py")


def main():
    _, indep = base.alpha_and_set()
    m, r = 10, 4
    W = base.m10_frame(indep, r, m=m)  # (m,49,r), rho = I_r/r
    rho = np.eye(r, dtype=np.complex128) / r
    # shared verifier `povm_code` uses the beta-ensemble: sum_u effects_i^u = rho,
    # effects_i^u @ effects_j^v = 0 across confusable sites (i != j).
    # Here effects = beta = w w^*, vectors = w, rho = I_r/r.
    vectors = W  # (m,49,r)
    effects = np.einsum("iuk,iul->iukl", vectors, vectors.conj())
    # checks
    comp = max(float(np.max(np.abs(effects[i].sum(axis=0) - rho))) for i in range(m))
    orth = 0.0
    for i in range(m):
        for j in range(i + 1, m):
            for u in range(c7sq.NV):
                for v in range(c7sq.NV):
                    if c7sq.M[u, v] > 0:
                        orth = max(orth, float(np.max(np.abs(effects[i, u] @ effects[j, v]))))
    npz = os.path.join(OUT, "arrays.npz")
    np.savez(npz, rho=rho, effects=effects, vectors=vectors)
    with open(npz, "rb") as _f:
        sha = hashlib.sha256(_f.read()).hexdigest()
    manifest = {
        "manifest_kind": "povm_code",
        "claim_id": "lead-m10-control-r4",
        "claim_type": "povm_control",
        "graph": "C7 strong C7",
        "m": m,
        "rank": r,
        "local_dimension": r,
        "sites": [[int(a), int(b)] for (a, b) in c7sq.VERT],
        "data": {"path": "arrays.npz", "sha256": sha,
                 "rho_key": "rho", "effects_key": "effects", "vectors_key": "vectors"},
    }
    manpath = os.path.join(OUT, "manifest.json")
    with open(manpath, "w") as f:
        json.dump(manifest, f, indent=2)
    print(json.dumps({"completeness_residual_before_verifier": comp,
                      "orthogonality_residual_before_verifier": orth,
                      "sha256": sha, "manifest": manpath}, indent=2))
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    jsonout = os.path.join(OUT, "verifier_report.json")
    p = subprocess.run([sys.executable, "-B", "-W", "error", VERIFIER,
                        "--manifest", manpath, "--json-out", jsonout],
                       capture_output=True, text=True, env=env)
    print("verifier exit", p.returncode)
    print("stdout tail:", p.stdout[-3000:])
    if p.stderr:
        print("stderr:", p.stderr[-2000:])
    with open(os.path.join(OUT, "verifier_stdout.txt"), "w") as f:
        f.write(p.stdout)
    with open(os.path.join(OUT, "verifier_stderr.txt"), "w") as f:
        f.write(p.stderr)


if __name__ == "__main__":
    main()
