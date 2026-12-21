#!/usr/bin/env python3
"""Save Q/lam frames for the warm-start probe runs (r=5..12) so that every
rank has an explicit best-frame file even before/without the full sweep.
Writes outputs/best_frames/rXX_probe.npz + manifest and appends records to
outputs/sweep_records_probe.jsonl.  Does NOT overwrite rXX_best.npz."""
import hashlib
import json
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import w01lib as W

AGENT_DIR = os.path.dirname(HERE)
OUT = os.path.join(AGENT_DIR, "outputs")
BEST_DIR = os.path.join(OUT, "best_frames")


def save_probe(r, Q, lam, meta):
    path = os.path.join(BEST_DIR, "r%02d_probe.npz" % r)
    Qa = np.asarray(Q, dtype=np.complex128)
    la = np.asarray(lam, dtype=np.float64)
    np.savez(path, Q=Qa, lam=la, W=Qa * la[None, None, :], rho=np.diag(la ** 2))
    man = {"npz": os.path.basename(path), "meta": meta, "arrays": {}}
    z = np.load(path)
    for key in z.files:
        a = np.ascontiguousarray(z[key])
        man["arrays"][key] = {"shape": list(a.shape), "dtype": str(a.dtype),
                              "sha256": hashlib.sha256(a.tobytes()).hexdigest()}
    W.json_dump(path + ".manifest.json", man)
    return path


def main():
    os.makedirs(BEST_DIR, exist_ok=True)
    rec_path = os.path.join(OUT, "sweep_records_probe.jsonl")
    # expected values from warm_check_r5_12.json (recomputed anyway)
    targets = [5, 8, 11, 12]
    for r in targets:
        seed = 20261220 + 1000 * r + 77
        Q10 = W.classical_Q(r, indep=W.MILP_INDEP, indep2=W.MILP_INDEP2)
        Q11 = W.init_Q(1, r, seed)[0]
        Q0 = np.stack(Q10 + [Q11])
        lam0 = np.ones(r) / math.sqrt(r)
        init_Fo = float(W.objective_pairs_q(Q0, lam0))
        t0 = time.time()
        res = W.adam_stiefel_v2(Q0, lam0, steps=700, lr=0.01)
        dt = time.time() - t0
        Qb = res["best_Q"]
        lb = np.asarray(res["best_lam"], dtype=np.float64)
        Fo = float(W.objective_pairs_q(Qb, lb))
        meta = {"rank": int(r), "m": 11, "Fo": Fo, "run_id": "r%02d_warm_probe_s%d" % (r, seed),
                "optimizer": "adam", "start": "warm_probe", "seed": seed,
                "steps": 700, "lr": 0.01, "source": "warm_check_r5_12 seed 20261220+1000*r+77",
                "lam_sorted_abs": [float(x) for x in np.sort(np.abs(lb))[::-1]],
                "orthogonality_error": W.overall_orth_err(Qb)}
        path = save_probe(r, Qb, lb, meta)
        rec = {"run_id": "r%02d_warm_probe_s%d" % (r, seed), "rank": r,
               "optimizer": "adam", "start": "warm_probe", "seed": seed,
               "steps": 700, "lr": 0.01, "initial_Fo": init_Fo,
               "best_Fo": Fo, "Fo_recomputed": Fo, "best_lam": [float(x) for x in lb],
               "lam_sorted_abs": meta["lam_sorted_abs"],
               "rho_eigs_sorted": [float(x) for x in np.sort(lb ** 2)[::-1]],
               "orthogonality_error": meta["orthogonality_error"],
               "runtime_sec": dt, "timestamp": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
               "saved_as_rank_best": False, "probe_frames": os.path.basename(path)}
        with open(rec_path, "a") as fh:
            fh.write(json.dumps(rec) + "\n")
        print("probe r=%d seed=%d Fo=%.12g time=%.1fs -> %s" % (r, seed, Fo, dt, path), flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
