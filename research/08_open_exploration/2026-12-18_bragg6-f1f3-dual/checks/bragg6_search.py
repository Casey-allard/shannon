#!/usr/bin/env python3
"""Side A: coupled 6D 3I+S Bragg search on C7^6.

Uses the old Stage-4 lattice enumeration/CP-SAT helpers for the exact
site--candidate structure.  Two tracks:
  --toeplitz : phase sweep and CP-SAT for the best old Stage-4 Toeplitz matrix
               (det=1296, r_min=1.944444), K=2 then K=4, then optional C repair.
  --random   : sample genuinely coupled 3I+S matrices with 1220 <= |det| <= 1450
               and test the best-r_min few.

Outputs `bragg6_search_results.json` and witnesses as `.npy` files.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
sys.path.insert(0, str(ROOT / "research/01_spectral_and_upper_atlas/c7_frontier_v2/stage4/track2_bragg"))
from run_lb_q1_calib import (  # noqa: E402
    enumerate_lattice_points, build_phason_candidates, solve_phason_cpsat, lattice_r_min,
)

OUT = HERE / "bragg6_search_results.json"


def toeplitz_b6():
    sub = [0, 1, 0, 1, 1]
    sup = [0, -1, 0, -1, 0]
    B = 3 * np.eye(6, dtype=int)
    for k in range(5):
        for i in range(5 - k):
            B[i + k + 1, i] = sub[k]
            B[i, i + k + 1] = sup[k]
    return B


def edges_of_round(pts_real, phi):
    X = (pts_real + np.asarray(phi)) % 7.0
    q = np.rint(X).astype(np.int64) % 7
    diff = np.minimum((q[:, None, :] - q[None, :, :]) % 7, (q[None, :, :] - q[:, None, :]) % 7)
    adj = (diff <= 1).all(2)
    np.fill_diagonal(adj, False)
    return int(adj.sum() // 2), q


def phase_sweep(pts_real, nph=200, seed=123):
    rng = np.random.default_rng(seed)
    best = (10 ** 9, None)
    vals = []
    for _ in range(nph):
        phi = rng.random(6)
        e, _ = edges_of_round(pts_real, phi)
        vals.append(e)
        if e < best[0]:
            best = (e, phi)
    return best[1], best[0], int(np.median(vals))


def save_result(rec, name, witness):
    rec = dict(rec)
    p = HERE / f"witness_{name}.npy"
    if witness is not None:
        W = np.asarray(witness, dtype=np.int8)
        np.save(p, W)
        rec["witness_file"] = p.name
        rec["witness_size"] = int(len(W))
        # independent self-check
        if len(W) > 1:
            diff = np.abs(W[:, None, :] - W[None, :, :]); dist = np.minimum(diff, 7 - diff)
            bad = int(((dist <= 1).all(2) & ~np.eye(len(W), dtype=bool)).sum() // 2)
            rec["witness_edges"] = bad
    old = json.loads(OUT.read_text()) if OUT.exists() else {}
    r = old.setdefault("results", {})
    r[name] = rec
    OUT.write_text(json.dumps(old, indent=1) + "\n")
    print("RESULT", name, json.dumps(rec), flush=True)


def run_repair(B, phi, K, tlim, workers=32, tag="toeplitz"):
    det, ptsi, pts = enumerate_lattice_points(B)
    rmin, nlt2, _ = lattice_r_min(pts)
    site_cands, verts = build_phason_candidates(pts, K=K, mode="closest_box", phi=phi)
    rec = {"det": int(det), "r_min": float(rmin), "n_lt2": int(nlt2),
           "phi": np.asarray(phi).tolist(), "K": int(K), "num_sites": int(len(pts))}
    t0 = time.time()
    res = solve_phason_cpsat(verts, site_cands, target=0, max_time_s=tlim,
                             lin_level=0, workers=workers, enforce_site_amo=True)
    w = res.pop("witness", None)
    rec.update(res)
    rec["wall_s"] = round(time.time() - t0, 2)
    save_result(rec, f"{tag}_K{K}", w if res.get("best_obj", 0) > 0 else None)
    return rec


def do_toeplitz(args):
    B = toeplitz_b6()
    det, ptsi, pts = enumerate_lattice_points(B)
    rmin, nlt2, _ = lattice_r_min(pts)
    print("Toeplitz det", det, "rmin", rmin, "nlt2", nlt2, flush=True)
    phi, e, med = phase_sweep(pts, nph=args.nph, seed=12345)
    save_result({"det": int(det), "r_min": float(rmin), "phase_best_edges": int(e),
                 "phase_median_edges": int(med)}, "toeplitz_phase", None)
    print("best phase", e, phi, flush=True)
    if args.run_cpsat:
        run_repair(B, phi, 2, args.tlim2, workers=args.workers, tag="toeplitz")
        if args.K4:
            run_repair(B, phi, 4, args.tlim4, workers=args.workers, tag="toeplitz")


def enum_and_rmin(B):
    det, ptsi, pts = enumerate_lattice_points(B)
    rmin, nlt2, _ = lattice_r_min(pts)
    return det, pts, float(rmin), int(nlt2)


def random_b(seed):
    rng = np.random.default_rng(seed)
    while True:
        B = 3 * np.eye(6, dtype=int)
        for i in range(6):
            js = [j for j in range(6) if j != i]
            z = int(rng.choice(js))
            vals = rng.choice([-1, 1], size=4)
            for j, v in zip([j for j in js if j != z], vals):
                B[i, j] = int(v)
        det = int(round(float(np.linalg.det(B))))
        if 1220 <= abs(det) <= 1450 and abs(det) % 7:
            return B, det


def do_random(args):
    best = []
    t0 = time.time()
    for s in range(args.nsamples):
        B, det = random_b(1000000 + s)
        det, pts, rmin, nlt2 = enum_and_rmin(B)
        if len(best) < args.top or rmin > best[-1][0]:
            best.append((rmin, B.copy(), det, nlt2))
            best.sort(key=lambda t: -t[0])
            best = best[:args.top]
    print("random sweep done", time.time() - t0, "top", [(round(r,4), d) for r,_,d,_ in best], flush=True)
    for j, (rmin, B, det, nlt2) in enumerate(best[:args.top]):
        det, ptsi, pts = enumerate_lattice_points(B)
        phi, e, med = phase_sweep(pts, nph=args.nph, seed=9000 + j)
        rec = {"rank": j + 1, "det": int(det), "r_min": float(rmin), "n_lt2": int(nlt2),
               "B": B.tolist(), "phase_best_edges": int(e), "phase_median_edges": int(med),
               "phi": phi.tolist()}
        save_result(rec, f"random_top{j+1}", None)
        if args.run_cpsat:
            run_repair(B, phi, 2, args.tlim2, workers=args.workers, tag=f"random_top{j+1}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--toeplitz", action="store_true")
    ap.add_argument("--random", action="store_true")
    ap.add_argument("--run-cpsat", action="store_true")
    ap.add_argument("--nph", type=int, default=200)
    ap.add_argument("--nsamples", type=int, default=2500)
    ap.add_argument("--top", type=int, default=8)
    ap.add_argument("--tlim2", type=float, default=120.0)
    ap.add_argument("--tlim4", type=float, default=300.0)
    ap.add_argument("--workers", type=int, default=32)
    ap.add_argument("--K4", action="store_true")
    args = ap.parse_args()
    if args.toeplitz:
        do_toeplitz(args)
    if args.random:
        do_random(args)


if __name__ == "__main__":
    main()
