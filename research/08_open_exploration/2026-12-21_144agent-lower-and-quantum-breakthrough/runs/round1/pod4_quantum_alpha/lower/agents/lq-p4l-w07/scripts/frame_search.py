#!/usr/bin/env python3
"""W07 prong 1: frame-exact rank-one-per-site m=11 search on C7^2, r=9..16.

Parametrisation (one vector per site; strict restriction of general PSD beta):
    W_i = Q_i diag(lam),   Q_i^* Q_i = I_r,   lam in R_{>0}^r, ||lam||=1
    beta_i^u = w_i^u (w_i^u)^*,   W_i rows (w_i^u)^*
    rho = W_i^* W_i = diag(lam^2) for every message i
    Fo = 2 sum_{i<j} || M o (W_i W_j^*) ||_F^2 ;  Fo = 0 <=> feasible.

Deterministic multi-start Adam on (Stiefel)^m x positive sphere with polar
retraction and exact Euclidean->Riemannian gradients.  All CPU only.

Run (from anywhere; mandated interpreter):
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
      scripts/frame_search.py --ranks 9-16 --steps 800 --seeds 4 --workers 8
"""
from __future__ import annotations

import argparse
import json
import math
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import graphutil as gu  # noqa: E402

OUT_DIR = HERE.parent / "outputs"
RNG_BASE = 2026122100


# --------------------------------------------------------------------------
# initialisations
# --------------------------------------------------------------------------

def _random_Q(rng, r, real=False):
    if real:
        Z = rng.normal(size=(gu.NV, r))
    else:
        Z = rng.normal(size=(gu.NV, r)) + 1j * rng.normal(size=(gu.NV, r))
    return gu.polar(Z)


def init_haar(m, r, seed, real=False):
    rng = np.random.default_rng(seed)
    return [_random_Q(rng, r, real=real) for _ in range(m)], np.ones(r) / math.sqrt(r)


def init_dft(m, r, seed):
    """Rows from a 49-point DFT frame with random column subset / phases."""
    rng = np.random.default_rng(seed)
    u = np.arange(gu.NV)
    F = np.exp(2j * np.pi * np.outer(u, np.arange(gu.NV)) / gu.NV) / math.sqrt(gu.NV)
    Q = []
    for _ in range(m):
        cols = rng.choice(gu.NV, size=r, replace=False)
        ph = np.exp(2j * np.pi * rng.uniform(size=r))
        Q.append(F[:, cols] * ph[None, :])
    return Q, np.ones(r) / math.sqrt(r)


def init_basis_orthogonal(m, r, seed):
    """Basis-diagonal 'orthogonal vector packing' start (diagonal residual 0).

    At every vertex the m messages use m distinct basis directions
    d(u,i) = (f(u)+i) mod r for a deterministic pseudo-random f(u); row
    amplitudes are normalised so Q_i^*Q_i = I_r.  This is a commuting
    (basis-diagonal beta) configuration satisfying all same-vertex
    orthogonality constraints; edge constraints are only partly satisfied.
    """
    rng = np.random.default_rng(seed)
    f = rng.integers(0, r, size=gu.NV)
    Q = []
    for i in range(m):
        dirs = np.array([(f[u] + i) % r for u in range(gu.NV)])
        counts = np.bincount(dirs, minlength=r).astype(float)
        Qi = np.zeros((gu.NV, r), dtype=np.complex128)
        for u in range(gu.NV):
            a = dirs[u]
            if counts[a] > 0:
                Qi[u, a] = 1.0 / math.sqrt(counts[a])
        Q.append(Qi)
    return Q, np.ones(r) / math.sqrt(r)


def _pad_lam(lam, eps=0.01):
    """Replace zero weights of a rank-deficient classical m=10 frame by eps."""
    z = lam <= 1e-14
    out = lam.copy()
    if np.any(z):
        out[z] = eps
    out = out / np.linalg.norm(out)
    return out


def init_warm_m10_random(m, r, seed, eps=0.01):
    """Feasible m=10 frame at rank r + random orthonormal 11th frame."""
    assert m == 11
    Q10, lam10 = gu.classical_m10_frame(r)
    rng = np.random.default_rng(seed)
    Q11 = _random_Q(rng, r, real=False)
    return Q10 + [Q11], _pad_lam(lam10, eps)


def init_warm_m10_dup(m, r, seed, eps=0.01):
    assert m == 11
    Q10, lam10 = gu.classical_m10_frame(r)
    return Q10 + [Q10[0].copy()], _pad_lam(lam10, eps)


def init_warm_m10_dft(m, r, seed, eps=0.01):
    assert m == 11
    Q10, lam10 = gu.classical_m10_frame(r)
    rng = np.random.default_rng(seed)
    u = np.arange(gu.NV)
    F = np.exp(2j * np.pi * np.outer(u, np.arange(gu.NV)) / gu.NV) / math.sqrt(gu.NV)
    cols = rng.choice(gu.NV, size=r, replace=False)
    ph = np.exp(2j * np.pi * rng.uniform(size=r))
    return Q10 + [F[:, cols] * ph[None, :]], _pad_lam(lam10, eps)


def make_init(name, m, r, seed):
    if name == "haar":
        return init_haar(m, r, seed, real=False)
    if name == "real":
        return init_haar(m, r, seed, real=True)
    if name == "dft":
        return init_dft(m, r, seed)
    if name == "basis_orthogonal":
        return init_basis_orthogonal(m, r, seed)
    if name == "warm_m10_random":
        return init_warm_m10_random(m, r, seed)
    if name == "warm_m10_dup":
        return init_warm_m10_dup(m, r, seed)
    if name == "warm_m10_dft":
        return init_warm_m10_dft(m, r, seed)
    raise ValueError("unknown init %s" % name)


# --------------------------------------------------------------------------
# optimiser
# --------------------------------------------------------------------------

def stiefel_tangent_images(Q, GQ):
    return [gu.stiefel_tangent(q, g) for q, g in zip(Q, GQ)]


def _retract_qr(q):
    """QR retraction with positive real diagonal of R (deterministic)."""
    qq, rr = np.linalg.qr(q, mode="reduced")
    d = np.diag(rr)
    ph = d / np.maximum(np.abs(d), 1e-300)
    return qq * ph.conj()[None, :]


def _retract_polar(q):
    return gu.polar(q)


def adam_run(Q0, lam0, steps=800, lr=0.01, lr_final_ratio=0.1,
             beta1=0.9, beta2=0.999, eps=1e-12, track_every=None,
             retraction="qr"):
    """Adam on (Stiefel_C(49,r))^m x unit positive sphere with polar retraction."""
    Q = [np.array(q, dtype=np.complex128, copy=True) for q in Q0]
    lam = np.array(lam0, dtype=float, copy=True)
    lam = np.maximum(lam, 1e-12)
    lam /= np.linalg.norm(lam)
    m = len(Q)
    r = lam.size
    mQ = [np.zeros_like(q) for q in Q]
    vQ = [np.zeros_like(q) for q in Q]
    ml = np.zeros(r)
    vl = np.zeros(r)
    best_Fo = float("inf")
    best_Q = None
    best_lam = None
    initial_Fo = None
    history = []
    t0 = time.time()
    for t in range(1, steps + 1):
        Fo, GQ, gl = gu.frame_obj_grad(Q, lam)
        if initial_Fo is None:
            initial_Fo = float(Fo)
        if Fo < best_Fo:
            best_Fo = float(Fo)
            best_Q = [q.copy() for q in Q]
            best_lam = lam.copy()
        if track_every and (t == 1 or t % track_every == 0 or t == steps):
            history.append([t, float(Fo)])
        # project to Riemannian tangent spaces
        GQ = stiefel_tangent_images(Q, GQ)
        gl = gl - float(np.dot(gl, lam)) * lam
        # exponential lr decay from lr to lr*lr_final_ratio
        frac = (t - 1) / max(steps - 1, 1)
        lr_t = lr * (lr_final_ratio ** frac)
        b1t = 1.0 - beta1 ** t
        b2t = 1.0 - beta2 ** t
        retract = _retract_qr if retraction == "qr" else _retract_polar
        for i in range(m):
            mQ[i] = beta1 * mQ[i] + (1.0 - beta1) * GQ[i]
            vQ[i] = beta2 * vQ[i] + (1.0 - beta2) * (np.abs(GQ[i]) ** 2)
            upd = (mQ[i] / b1t) / (np.sqrt(vQ[i] / b2t) + eps)
            Q[i] = retract(Q[i] - lr_t * upd)
        ml = beta1 * ml + (1.0 - beta1) * gl
        vl = beta2 * vl + (1.0 - beta2) * (gl ** 2)
        lam = lam - lr_t * (ml / b1t) / (np.sqrt(vl / b2t) + eps)
        lam = np.maximum(lam, 1e-12)
        lam = lam / np.linalg.norm(lam)
    # recompute exact residuals at the best point
    Wb = [best_Q[i] * best_lam[None, :] for i in range(m)]
    Fo_best, _ = gu.frame_objective(Wb)
    diag_b, edge_b = gu.frame_diag_edge_residuals(Wb)
    orth_err = max(float(np.max(np.abs(q.conj().T @ q - np.eye(r)))) for q in best_Q)
    # final tangent gradient norm (scaled relative)
    _, GQb, glb = gu.frame_obj_grad(best_Q, best_lam)
    GQb = stiefel_tangent_images(best_Q, GQb)
    glb = glb - float(np.dot(glb, best_lam)) * best_lam
    gnorm = math.sqrt(sum(float(np.sum(np.abs(g) ** 2)) for g in GQb) + float(np.sum(glb ** 2)))
    return {
        "best_Fo": float(best_Fo),
        "Fo_recomputed": float(Fo_best),
        "initial_Fo": float(initial_Fo),
        "Fo_diagonal": float(diag_b),
        "Fo_distinct_edges": float(edge_b),
        "best_lam": [float(x) for x in best_lam],
        "stiefel_orthogonality_error": orth_err,
        "frame_operator_consistency_error": float(max(
            np.max(np.abs(Wb[i].conj().T @ Wb[i] - Wb[0].conj().T @ Wb[0]))
            for i in range(1, m))),
        "final_tangent_grad_norm": float(gnorm),
        "history": history,
        "runtime_sec": float(time.time() - t0),
        "_Q": best_Q,
        "_lam": best_lam,
    }


def worker(task):
    """Top-level worker for ProcessPoolExecutor."""
    idx, r, m, init_name, seed, steps, lr, retraction = task
    t0 = time.time()
    Q0, lam0 = make_init(init_name, m, r, seed)
    # initial residuals
    W0 = [Q0[i] * lam0[None, :] for i in range(m)]
    Fo0, _ = gu.frame_objective(W0)
    d0, e0 = gu.frame_diag_edge_residuals(W0)
    res = adam_run(Q0, lam0, steps=steps, lr=lr, retraction=retraction)
    rec = {
        "idx": idx, "r": int(r), "m": int(m), "init": init_name, "seed": int(seed),
        "steps": int(steps), "lr": float(lr), "retraction": retraction,
        "initial_Fo": float(Fo0), "initial_diag": float(d0), "initial_edge": float(e0),
        "best_Fo": res["best_Fo"], "Fo_recomputed": res["Fo_recomputed"],
        "Fo_diagonal": res["Fo_diagonal"], "Fo_distinct_edges": res["Fo_distinct_edges"],
        "best_lam": res["best_lam"],
        "stiefel_orthogonality_error": res["stiefel_orthogonality_error"],
        "frame_operator_consistency_error": res["frame_operator_consistency_error"],
        "final_tangent_grad_norm": res["final_tangent_grad_norm"],
        "runtime_sec": res["runtime_sec"], "wall_sec": float(time.time() - t0),
        "history": res["history"],
    }
    return rec, res["_Q"], res["_lam"]


# --------------------------------------------------------------------------
# main / reporting
# --------------------------------------------------------------------------

def parse_ranks(spec):
    out = []
    for part in spec.split(","):
        part = part.strip()
        if "-" in part:
            a, b = part.split("-")
            out.extend(range(int(a), int(b) + 1))
        elif part:
            out.append(int(part))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ranks", default="9-16")
    ap.add_argument("--m", type=int, default=11)
    ap.add_argument("--steps", type=int, default=800)
    ap.add_argument("--seeds", type=int, default=3)
    ap.add_argument("--lr", type=float, default=0.01)
    ap.add_argument("--inits", default="haar,real,dft,basis_orthogonal,warm_m10_random,warm_m10_dup,warm_m10_dft")
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--retraction", default="qr", choices=["qr", "polar"])
    ap.add_argument("--out", default=str(OUT_DIR / "frame_search.json"))
    ap.add_argument("--best-dir", default=str(OUT_DIR / "frame_best"))
    ap.add_argument("--tag", default="")
    args = ap.parse_args()

    ranks = parse_ranks(args.ranks)
    inits = [s.strip() for s in args.inits.split(",") if s.strip()]
    out_path = Path(args.out)
    best_dir = Path(args.best_dir)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    best_dir.mkdir(parents=True, exist_ok=True)

    # Build deterministic task list.  Per-init seed = RNG_BASE + 1000*r + 100*init_idx + seed_idx.
    tasks = []
    idx = 0
    for r in ranks:
        if r < args.m:
            # still allow, but mark; lower ranks have unavoidable diagonal residual
            pass
        for ii, init_name in enumerate(inits):
            nseeds = args.seeds
            if init_name in ("warm_m10_dup",):
                nseeds = 1
            for s in range(nseeds):
                seed = RNG_BASE + 1000 * r + 100 * ii + s
                tasks.append((idx, r, args.m, init_name, seed, args.steps, args.lr, args.retraction))
                idx += 1

    print("tasks:", len(tasks), "ranks:", ranks, "inits:", inits,
          "steps:", args.steps, "workers:", args.workers, flush=True)

    t_start = time.time()
    records = []
    best = {}  # r -> (Fo, record, Q, lam)
    if args.workers <= 1:
        results = []
        for task in tasks:
            results.append(worker(task))
    else:
        results = []
        with ProcessPoolExecutor(max_workers=args.workers) as ex:
            futs = [ex.submit(worker, t) for t in tasks]
            for fut in as_completed(futs):
                results.append(fut.result())
    for rec, Q, lam in results:
        records.append(rec)
        r = rec["r"]
        if r not in best or rec["best_Fo"] < best[r][0]:
            best[r] = (rec["best_Fo"], rec, Q, lam)
        print("r=%2d %-18s seed=%d initFo=%.5g bestFo=%.6g diag=%.3g edge=%.3g lam~%.3f t=%.1fs" %
              (r, rec["init"], rec["seed"], rec["initial_Fo"], rec["best_Fo"],
               rec["Fo_diagonal"], rec["Fo_distinct_edges"],
               float(np.mean(rec["best_lam"])), rec["runtime_sec"]), flush=True)
    records.sort(key=lambda x: (x["r"], x["best_Fo"]))
    elapsed = time.time() - t_start

    # save best arrays per rank + manifests
    best_summary = {}
    for r in sorted(best):
        Fo, rec, Q, lam = best[r]
        Qa = np.stack(Q, axis=0)  # (m, 49, r) complex128
        npz = best_dir / ("best_frame_r%d.npz" % r)
        np.savez(npz, Q=Qa, lam=lam.astype(np.float64), Fo=np.float64(Fo),
                 r=np.int64(r), m=np.int64(args.m))
        man = {
            "file": npz.name,
            "r": int(r), "m": int(args.m),
            "best_Fo": float(Fo),
            "init": rec["init"], "seed": rec["seed"],
            "Q": gu.hash_array(Qa), "lam": gu.hash_array(lam.astype(np.float64)),
            "note": "best frame-exact rank-one-per-site arrays for this r; W_i = Q_i diag(lam). Not a witness unless Fo=0.",
        }
        with open(best_dir / ("best_frame_r%d.manifest.json" % r), "w") as fh:
            json.dump(man, fh, indent=2)
        best_summary[str(r)] = {
            "best_Fo": float(Fo), "init": rec["init"], "seed": rec["seed"],
            "Fo_diagonal": rec["Fo_diagonal"], "Fo_distinct_edges": rec["Fo_distinct_edges"],
            "best_lam": rec["best_lam"], "npz": os.path.relpath(str(npz), str(HERE.parent)),
            "Q_hash": man["Q"], "lam_hash": man["lam"],
        }

    # clean oversized history from records? keep coarse history only
    clean_records = []
    for rec in records:
        rc = dict(rec)
        if rc.get("history") and len(rc["history"]) > 20:
            rc["history"] = rc["history"][::max(1, len(rc["history"]) // 20)]
        clean_records.append(rc)

    summary = {
        "agent": "lq-p4l-w07", "prong": "frame_exact_rank_one_per_site",
        "graph": "C7 strong-product C7 (49 vertices, closed-neighborhood mask M with 441 ones)",
        "parametrisation": "W_i = Q_i diag(lam), Q_i^* Q_i = I_r, lam>0, ||lam||=1; beta_i^u = w_i^u (w_i^u)^*; rho=diag(lam^2)",
        "objective": "Fo = 2 sum_{i<j} || M o (W_i W_j^*) ||_F^2; Fo=0 iff feasible inside the ansatz",
        "optimizer": "Adam (beta1=0.9,beta2=0.999,eps=1e-12) with %s retraction on Stiefel and sphere normalisation; exponential lr decay to 0.1*lr" % args.retraction,
        "ranks": ranks, "inits": inits, "steps": args.steps, "seeds": args.seeds,
        "lr": args.lr, "m": args.m, "retraction": args.retraction,
        "best_by_r": best_summary,
        "witness_found": bool(any(v[0] < 1e-12 for v in best.values())),
        "min_Fo_by_r": {str(r): float(best[r][0]) for r in sorted(best)},
        "overall_min_Fo": float(min(v[0] for v in best.values())),
        "runtime_sec": float(elapsed),
        "n_runs": len(records),
        "tag": args.tag,
        "runs": clean_records,
        "notes": [
            "Rank-one-per-site is a strict restriction of general PSD beta (a site may need several orthogonal vectors).",
            "For r<11 the same-vertex diagonal constraint gives at most r nonzero messages per vertex; stated residuals not excluded.",
            "Nonzero Fo is local nonconvex numerical evidence only, not an exclusion proof.",
        ],
    }
    with open(out_path, "w") as fh:
        json.dump(summary, fh, indent=2)
    print(json.dumps({"min_Fo_by_r": summary["min_Fo_by_r"],
                      "overall_min_Fo": summary["overall_min_Fo"],
                      "witness_found": summary["witness_found"],
                      "runtime_sec": summary["runtime_sec"]}, indent=2), flush=True)


if __name__ == "__main__":
    main()
