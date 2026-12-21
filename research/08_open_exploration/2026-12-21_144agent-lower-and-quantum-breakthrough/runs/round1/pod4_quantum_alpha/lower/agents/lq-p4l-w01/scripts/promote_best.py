#!/usr/bin/env python3
"""Ensure every rank 3..12 has outputs/best_frames/rXX_best.npz (+manifest):
promote rXX_probe.npz when no sweep-best exists or the probe is better."""
import hashlib
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import w01lib as W

AGENT_DIR = os.path.dirname(HERE)
OUT = os.path.join(AGENT_DIR, "outputs")
BEST_DIR = os.path.join(OUT, "best_frames")


def load_fo(path):
    z = np.load(path)
    Q = np.asarray(z["Q"], dtype=np.complex128)
    lam = np.asarray(z["lam"], dtype=np.float64)
    return float(W.objective_pairs_q(Q, lam)), Q, lam


def write_best(r, Q, lam, meta):
    path = os.path.join(BEST_DIR, "r%02d_best.npz" % r)
    Qa = np.asarray(Q, dtype=np.complex128)
    la = np.asarray(lam, dtype=np.float64)
    tmp = path + ".tmp.npz"
    np.savez(tmp, Q=Qa, lam=la, W=Qa * la[None, None, :], rho=np.diag(la ** 2))
    os.replace(tmp, path)
    man = {"npz": os.path.basename(path), "meta": meta, "arrays": {}}
    z = np.load(path)
    for key in z.files:
        a = np.ascontiguousarray(z[key])
        man["arrays"][key] = {"shape": list(a.shape), "dtype": str(a.dtype),
                              "sha256": hashlib.sha256(a.tobytes()).hexdigest()}
    W.json_dump(path + ".manifest.json", man)


def main():
    table = []
    for r in range(3, 13):
        bp = os.path.join(BEST_DIR, "r%02d_best.npz" % r)
        pp = os.path.join(BEST_DIR, "r%02d_probe.npz" % r)
        cand = []
        if os.path.exists(bp):
            fo, Q, lam = load_fo(bp)
            cand.append((fo, "sweep_best", bp, Q, lam))
        if os.path.exists(pp):
            fo, Q, lam = load_fo(pp)
            cand.append((fo, "probe", pp, Q, lam))
        if not cand:
            print("NO FRAME for r=%d" % r)
            continue
        cand.sort(key=lambda x: x[0])
        fo, src, path, Q, lam = cand[0]
        mpath = os.path.join(BEST_DIR, "r%02d_best.npz.manifest.json" % r)
        cur_meta = {}
        if os.path.exists(mpath):
            with open(mpath) as fh:
                cur_meta = json.load(fh).get("meta", {})
        do_write = (src == "probe") or (not os.path.exists(bp))
        if do_write:
            meta = dict(cur_meta)
            meta.update({
                "rank": int(r), "m": 11, "Fo": fo,
                "promoted_from_probe": bool(src == "probe"),
                "source_file": os.path.basename(path),
                "lam_sorted_abs": [float(x) for x in np.sort(np.abs(lam))[::-1]],
                "rho_eigs_sorted": [float(x) for x in np.sort(np.asarray(lam) ** 2)[::-1]],
                "orthogonality_error": W.overall_orth_err(Q),
            })
            write_best(r, Q, lam, meta)
        table.append({"r": r, "best_Fo": fo, "source": src})
        print("r=%2d best Fo=%.12g source=%s %s" % (r, fo, src, "(promoted)" if do_write else ""))
    W.json_dump(os.path.join(OUT, "promote_best.json"), {"table": table})
    return 0


if __name__ == "__main__":
    sys.exit(main())
