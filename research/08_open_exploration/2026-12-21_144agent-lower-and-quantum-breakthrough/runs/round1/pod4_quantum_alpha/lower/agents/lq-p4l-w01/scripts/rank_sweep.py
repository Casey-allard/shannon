#!/usr/bin/env python3
"""W01 task 2: systematic multi-start rank sweep r=3..12 (complex) for m=11
in the frame-exact rank-one-per-site ansatz W_i = Q_i diag(lam), Q_i^*Q_i=I_r.

Optimisers: Adam (several lrs, random + warm m=10+random-11th starts),
Riemannian conjugate gradient (PR+, Armijo, polar retraction), Riemannian
gradient descent with Barzilai-Borwein steps, and L-BFGS-B on penalised
Euclidean coordinates.  Deterministic seeds.  Best frames per rank are saved
continuously as .npz + manifest; all run records go to a JSONL shard.

Usage:
  CUDA_VISIBLE_DEVICES="" python3 -B -W error scripts/rank_sweep.py \
      --ranks 3,4,5 --tag A
"""
import argparse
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
LOG_DIR = os.path.join(OUT, "logs")
BEST_DIR = os.path.join(OUT, "best_frames")
COMMON_DIR = os.path.abspath(os.path.join(AGENT_DIR, "..", "..", "common"))


def now_iso():
    return time.strftime("%Y-%m-%dT%H:%M:%S%z")


# ---------------------------------------------------------------------------
# initialisers
# ---------------------------------------------------------------------------

def init_random(r, seed):
    Q = np.stack(W.init_Q(11, r, seed))
    lam = np.ones(r) / math.sqrt(r)
    return Q, lam


def init_warm(r, seed, mode="haar", eps=0.05, nonuniform=False):
    """Feasible m=10 code (MILP independent set) + 11th frame.

    mode='haar'     : random Haar complex 11th frame (baseline warm start).
    mode='dup_pert' : 11th frame = orthonormalize(Q_j + eps * random Haar)
                      for a deterministic message j (near-duplicate stationary
                      point of the m=10 code).
    """
    Q10 = W.classical_Q(r, indep=W.MILP_INDEP, indep2=W.MILP_INDEP2)
    rng = np.random.default_rng(seed)
    if mode == "haar":
        Q11 = W.init_Q(1, r, seed + 17)[0]
    elif mode == "dup_pert":
        j = int(rng.integers(0, 10))
        G = W.init_Q(1, r, seed + 23)[0]
        Q11 = W.orthonormalize(Q10[j] + eps * G)
    else:
        raise ValueError(mode)
    if nonuniform:
        z = rng.normal(size=r) * 0.5
        lam = np.exp(z)
        lam = lam / np.linalg.norm(lam)
    else:
        lam = np.ones(r) / math.sqrt(r)
    return np.stack(Q10 + [Q11]), lam


# ---------------------------------------------------------------------------
# candidate handling (only triggered if Fo is at machine-zero level)
# ---------------------------------------------------------------------------

def try_common_verify_and_save(r, Q, lam, meta):
    """Use the shared common/c7sq.py helpers to save and verify a candidate
    only when a run approaches feasibility."""
    if COMMON_DIR not in sys.path:
        sys.path.insert(0, COMMON_DIR)
    import c7sq as C

    Qa = np.asarray(Q, dtype=np.complex128)
    la = np.asarray(lam, dtype=np.float64)
    Wm = Qa * la[None, None, :]        # rows are (w_i^u)^*
    betas = []
    for i in range(11):
        # frame_to_betas expects rows w_i^u; our rows are (w_i^u)^*
        rho_i, bi = C.frame_to_betas(np.conj(Wm[i])[None, :, :])
        betas.append(bi[0])
    betas = np.stack(betas)
    rho = betas[0].sum(axis=0)
    ver = C.verify_ensemble(rho, betas, tol=1e-12)
    cdir = os.path.join(BEST_DIR, "candidate_r%02d" % r)
    man = C.save_candidate(cdir, rho, betas, meta=dict(meta, verify=ver),
                           prefix="w01_candidate_r%02d" % r)
    flag = {
        "found": True, "r": int(r), "timestamp": now_iso(),
        "verification": ver, "manifest": man,
        "candidate_dir": cdir,
        "Fo": float(W.objective_pairs_q(Qa, la)),
        "note": "frame ansatz candidate; explicit rho/betas saved via common.save_candidate",
    }
    W.json_dump(os.path.join(OUT, "CANDIDATE_FLAG.json"), flag)
    return ver, man


# ---------------------------------------------------------------------------
# main sweep
# ---------------------------------------------------------------------------

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ranks", default="3,4,5,6,7,8,9,10,11,12")
    ap.add_argument("--tag", default="all")
    args = ap.parse_args()
    ranks = [int(x) for x in args.ranks.split(",") if x.strip()]

    os.makedirs(LOG_DIR, exist_ok=True)
    os.makedirs(BEST_DIR, exist_ok=True)
    rec_path = os.path.join(OUT, "sweep_records_%s.jsonl" % args.tag)
    summary_path = os.path.join(OUT, "sweep_summary_%s.json" % args.tag)

    # resume: load existing records
    done_ids = set()
    records = []
    if os.path.exists(rec_path):
        with open(rec_path) as fh:
            for line in fh:
                line = line.strip()
                if not line:
                    continue
                try:
                    rec = json.loads(line)
                except Exception:
                    continue
                records.append(rec)
                done_ids.add(rec.get("run_id"))
    summary = {
        "tag": args.tag, "ranks": ranks,
        "started": now_iso(),
        "best_by_rank": {},
        "runs_by_rank": {},
        "total_records": len(records),
    }
    if os.path.exists(summary_path):
        try:
            with open(summary_path) as fh:
                old = json.load(fh)
            summary["best_by_rank"] = old.get("best_by_rank", {})
            summary["runs_by_rank"] = old.get("runs_by_rank", {})
        except Exception:
            pass

    # in-memory best per rank (reload from saved best frames if present)
    rank_best = {}
    for r in ranks:
        bp = os.path.join(BEST_DIR, "r%02d_best.npz" % r)
        if os.path.exists(bp):
            try:
                Qb, lb = W.load_frames_npz(bp)
                rank_best[r] = {"Fo": float(W.objective_pairs_q(Qb, lb)),
                                "Q": Qb, "lam": lb}
            except Exception:
                pass
        for rec in records:
            if rec.get("rank") == r:
                prev = rank_best.get(r)
                if prev is None or rec["best_Fo"] < prev["Fo"]:
                    # Q not in record; only remember Fo/meta; actual best frame
                    # arrives from the saving path when improved in this run
                    pass

    rec_fh = open(rec_path, "a")

    def write_summary():
        summary["total_records"] = len(records)
        summary["updated"] = now_iso()
        W.json_dump(summary_path, summary)

    def consider_best(r, Q, lam, meta):
        Fo = float(W.objective_pairs_q(Q, lam))
        prev = rank_best.get(r)
        improved = prev is None or Fo < prev["Fo"]
        if improved:
            rank_best[r] = {"Fo": Fo, "Q": np.array(Q, copy=True), "lam": np.array(lam, copy=True)}
            # save frames (.npz + manifest with shape/dtype/sha256)
            path = os.path.join(BEST_DIR, "r%02d_best.npz" % r)
            man_meta = dict(meta)
            man_meta.update({
                "rank": int(r), "m": 11,
                "Fo": Fo,
                "lam_sorted_abs": [float(x) for x in np.sort(np.abs(lam))[::-1]],
                "rho_eigs_sorted": [float(x) for x in np.sort(np.asarray(lam) ** 2)[::-1]],
                "orthogonality_error": W.overall_orth_err(Q),
                "ansatz": "rank-one-per-site frame: W_i = Q_i diag(lam), rho = diag(lam^2), beta_i^u = w_i^u (w_i^u)^* with row u of W_i = (w_i^u)^*",
            })
            # also store derived W and rho for convenience
            Qa = np.asarray(Q, dtype=np.complex128)
            la = np.asarray(lam, dtype=np.float64)
            nz_path = path + ".tmp.npz"
            np.savez(nz_path, Q=Qa, lam=la,
                     W=Qa * la[None, None, :],
                     rho=np.diag(la ** 2))
            os.replace(nz_path, path)
            import hashlib
            man = {"npz": os.path.basename(path), "meta": man_meta, "arrays": {}}
            z = np.load(path)
            for key in z.files:
                a = np.ascontiguousarray(z[key])
                man["arrays"][key] = {
                    "shape": list(a.shape), "dtype": str(a.dtype),
                    "sha256": hashlib.sha256(a.tobytes()).hexdigest()}
            W.json_dump(path + ".manifest.json", man)
            summary["best_by_rank"][str(r)] = {
                "rank": int(r), "Fo": Fo, "run_id": meta.get("run_id"),
                "optimizer": meta.get("optimizer"), "start": meta.get("start"),
                "seed": meta.get("seed"), "lr": meta.get("lr"),
                "steps": meta.get("steps"),
                "lam_sorted_abs": man_meta["lam_sorted_abs"],
                "rho_eigs_sorted": man_meta["rho_eigs_sorted"],
                "orthogonality_error": man_meta["orthogonality_error"],
                "frame_manifest": os.path.basename(path + ".manifest.json"),
            }
            print("  *** NEW BEST r=%d Fo=%.12g (%s %s seed=%s) ***" %
                  (r, Fo, meta.get("optimizer"), meta.get("start"), meta.get("seed")), flush=True)
        return Fo, improved

    def run_one(r, optimizer, start, seed, **kw):
        run_id = "r%02d_%s_%s_s%s" % (r, optimizer, start, seed)
        if "lr" in kw and kw["lr"] is not None:
            run_id += "_lr%s" % kw["lr"]
        if run_id in done_ids:
            return None
        t0 = time.time()
        start_meta = {}
        if start == "random":
            Q0, lam0 = init_random(r, seed)
        elif start == "warm":
            wm = kw.pop("warm_mode", "haar")
            eps = kw.pop("eps", 0.05)
            nonu = kw.pop("nonuniform", False)
            start_meta = {"warm_mode": wm, "eps": eps, "nonuniform": bool(nonu)}
            Q0, lam0 = init_warm(r, seed, mode=wm, eps=eps, nonuniform=nonu)
        else:
            raise ValueError(start)
        init_Fo = float(W.objective_pairs_q(Q0, lam0))
        rec = {"run_id": run_id, "rank": int(r), "optimizer": optimizer,
               "start": start, "seed": int(seed), "initial_Fo": init_Fo}
        rec.update(start_meta)
        try:
            if optimizer == "adam":
                res = W.adam_stiefel_v2(Q0, lam0, steps=kw.get("steps", 700),
                                        lr=kw.get("lr", 0.01))
            elif optimizer == "rcg":
                res = W.riemannian_cg_v2(Q0, lam0, max_iter=kw.get("iters", 350),
                                         tol=kw.get("tol", 1e-12))
            elif optimizer == "gdbb":
                res = W.riemannian_gd_bb_v2(Q0, lam0, max_iter=kw.get("iters", 350),
                                            tol=kw.get("tol", 1e-12))
            elif optimizer == "lbfgsb":
                res = W.lbfgsb_penalised_v2(Q0, lam0, maxiter=kw.get("iters", 300),
                                            mu_st=kw.get("mu_st", 10.0),
                                            mu_lam=kw.get("mu_lam", 10.0))
                # short manifold polish with CG from the projected result
                if res.get("best_Q") is not None:
                    pol = W.riemannian_cg_v2(res["best_Q"], np.asarray(res["best_lam"]),
                                             max_iter=kw.get("polish_iters", 150),
                                             tol=1e-12)
                    rec["lbfgsb_Fo_before_polish"] = float(res["best_Fo"])
                    rec["lbfgsb_raw_penalised_value"] = float(res.get("raw_penalised_value", float("nan")))
                    rec["lbfgsb_lam_norm_raw"] = float(res.get("lam_norm_raw", float("nan")))
                    rec["lbfgsb_iterations"] = int(res.get("iterations", -1))
                    rec["lbfgsb_success"] = bool(res.get("success", False))
                    if pol["best_Fo"] <= res["best_Fo"]:
                        res = pol
                    rec["polish_Fo"] = float(pol["best_Fo"])
            else:
                raise ValueError(optimizer)
        except Exception as exc:  # record and continue
            rec.update({"error": repr(exc), "runtime_sec": time.time() - t0,
                        "best_Fo": float("inf"), "timestamp": now_iso()})
            records.append(rec)
            rec_fh.write(json.dumps(rec) + "\n")
            rec_fh.flush()
            print("  ERROR", run_id, repr(exc), flush=True)
            write_summary()
            return rec
        dt = time.time() - t0
        Qb = np.asarray(res["best_Q"])
        lb = np.asarray(res["best_lam"], dtype=np.float64)
        # record everything except the large Q array
        for k, v in res.items():
            if k == "best_Q":
                continue
            rec[k] = v
        rec["rank"] = int(r)
        rec["optimizer"] = optimizer
        rec["start"] = start
        rec["seed"] = int(seed)
        rec["runtime_sec"] = dt
        rec["timestamp"] = now_iso()
        rec["lam_sorted_abs"] = [float(x) for x in np.sort(np.abs(lb))[::-1]]
        rec["rho_eigs_sorted"] = [float(x) for x in np.sort(lb ** 2)[::-1]]
        rec["best_Fo"] = float(res["best_Fo"])
        rec["Fo_recomputed"] = float(W.objective_pairs_q(Qb, lb))
        rec["orthogonality_error"] = W.overall_orth_err(Qb)
        # candidate trigger: near machine zero Fo
        if rec["best_Fo"] < 1e-10 or rec["Fo_recomputed"] < 1e-10:
            try:
                ver, man = try_common_verify_and_save(r, Qb, lb, meta=dict(rec))
                rec["common_verify"] = ver
                rec["candidate_saved"] = True
                print("  !!! CANDIDATE r=%d Fo=%.3g verified=%s !!!" %
                      (r, rec["best_Fo"], ver.get("feasible_numeric_1e-12")), flush=True)
            except Exception as exc:
                rec["candidate_verify_error"] = repr(exc)
        # save/update best frames for the rank
        Fo_chk, improved = consider_best(r, Qb, lb, meta=dict(rec))
        rec["saved_as_rank_best"] = bool(improved)
        records.append(rec)
        rec_fh.write(json.dumps(rec) + "\n")
        rec_fh.flush()
        done_ids.add(run_id)
        rb = summary["runs_by_rank"].setdefault(str(r), {"count": 0, "optimizers": {}})
        rb["count"] = rb.get("count", 0) + 1
        rb["optimizers"][optimizer] = rb.get("optimizers", {}).get(optimizer, 0) + 1
        write_summary()
        print("r=%2d %-6s %-12s seed=%-10d Fo=%.9g (init %.4g) %.1fs" %
              (r, optimizer, start, seed, rec["best_Fo"], init_Fo, dt), flush=True)
        return rec

    t_start = time.time()
    for r in ranks:
        print("=== rank r=%d ===" % r, flush=True)
        # ---- Family 1: Adam random Haar, several seeds and step sizes
        for idx, (seed_off, lr) in enumerate([(0, 0.01), (1, 0.01), (2, 0.01),
                                              (3, 0.03), (4, 0.003)]):
            seed = 20261221 + 1000 * r + 100 + idx
            run_one(r, "adam", "random", seed, lr=lr, steps=700)
        # ---- Family 2: Adam warm m=10 + random 11th, several seeds / lr
        for idx, (seed_off, lr) in enumerate([(0, 0.01), (1, 0.01), (2, 0.03), (3, 0.01)]):
            seed = 20261221 + 1000 * r + 500 + 10 * idx
            run_one(r, "adam", "warm", seed, lr=lr, steps=700,
                    warm_mode=("haar" if idx != 3 else "haar"), nonuniform=(idx == 3))
        # ---- Family 3: Adam warm m=10 + perturbed duplicate of a message
        for idx, eps in enumerate([0.05, 0.2]):
            seed = 20261221 + 1000 * r + 600 + 10 * idx
            run_one(r, "adam", "warm", seed, lr=0.01, steps=700,
                    warm_mode="dup_pert", eps=eps)
        # ---- Family 4: Riemannian CG, random and warm
        for idx in range(2):
            seed = 20261221 + 1000 * r + 700 + idx
            run_one(r, "rcg", "random", seed, iters=350)
        for idx in range(2):
            seed = 20261221 + 1000 * r + 750 + 10 * idx
            run_one(r, "rcg", "warm", seed, iters=350)
        # ---- Family 5: Riemannian gradient descent with BB step
        run_one(r, "gdbb", "random", 20261221 + 1000 * r + 800, iters=350)
        run_one(r, "gdbb", "warm", 20261221 + 1000 * r + 810, iters=350)
        # ---- Family 6: L-BFGS-B penalised + CG polish
        run_one(r, "lbfgsb", "random", 20261221 + 1000 * r + 900, iters=300)
        run_one(r, "lbfgsb", "warm", 20261221 + 1000 * r + 910, iters=300)
        # ---- Family 7: restart polish from the current rank best
        cur = rank_best.get(r)
        if cur is not None:
            Qb, lb = cur["Q"], cur["lam"]
            # Adam restart (fresh moments, 400 steps)
            res = W.adam_stiefel_v2(Qb, lb, steps=400, lr=0.01)
            rec = {"run_id": "r%02d_restart_adam_s0" % r, "rank": r,
                   "optimizer": "adam_restart", "start": "rank_best",
                   "seed": 0, "lr": 0.01, "steps": 400, "best_Fo": float(res["best_Fo"]),
                   "Fo_recomputed": float(W.objective_pairs_q(res["best_Q"], np.asarray(res["best_lam"]))),
                   "initial_Fo": float(W.objective_pairs_q(Qb, lb)),
                   "best_lam": res["best_lam"],
                   "lam_sorted_abs": [float(x) for x in np.sort(np.abs(res["best_lam"]))[::-1]],
                   "rho_eigs_sorted": [float(x) for x in np.sort(np.asarray(res["best_lam"]) ** 2)[::-1]],
                   "orthogonality_error": W.overall_orth_err(res["best_Q"]),
                   "runtime_sec": 0.0, "timestamp": now_iso()}
            t0 = time.time()
            Fo_chk, improved = consider_best(r, res["best_Q"], np.asarray(res["best_lam"]),
                                             meta=dict(rec))
            rec["runtime_sec"] = time.time() - t0
            rec["saved_as_rank_best"] = bool(improved)
            records.append(rec); rec_fh.write(json.dumps(rec) + "\n"); rec_fh.flush()
            print("r=%2d %-6s %-12s Fo=%.9g" % (r, "adamR", "rank_best", rec["best_Fo"]), flush=True)
            write_summary()
            cur = rank_best.get(r)
            # R-CG restart
            res = W.riemannian_cg_v2(cur["Q"], cur["lam"], max_iter=400, tol=1e-12)
            rec = {"run_id": "r%02d_restart_rcg_s0" % r, "rank": r,
                   "optimizer": "rcg_restart", "start": "rank_best",
                   "seed": 0, "max_iter": 400, "iterations": int(res["iterations"]),
                   "best_Fo": float(res["best_Fo"]),
                   "Fo_recomputed": float(res["Fo_recomputed"]),
                   "stationarity_grad_norm": float(res["stationarity_grad_norm"]),
                   "initial_Fo": float(W.objective_pairs_q(cur["Q"], cur["lam"])),
                   "best_lam": res["best_lam"],
                   "lam_sorted_abs": [float(x) for x in np.sort(np.abs(res["best_lam"]))[::-1]],
                   "rho_eigs_sorted": [float(x) for x in np.sort(np.asarray(res["best_lam"]) ** 2)[::-1]],
                   "orthogonality_error": float(res["orthogonality_error"]),
                   "runtime_sec": 0.0, "timestamp": now_iso()}
            t0 = time.time()
            Fo_chk, improved = consider_best(r, res["best_Q"], np.asarray(res["best_lam"]),
                                             meta=dict(rec))
            rec["runtime_sec"] = time.time() - t0
            rec["saved_as_rank_best"] = bool(improved)
            records.append(rec); rec_fh.write(json.dumps(rec) + "\n"); rec_fh.flush()
            print("r=%2d %-6s %-12s Fo=%.9g |g|=%.2e" %
                  (r, "rcgR", "rank_best", rec["best_Fo"], rec["stationarity_grad_norm"]), flush=True)
            write_summary()
        print("=== rank r=%d done; best=%.9g ===" %
              (r, rank_best.get(r, {"Fo": float("nan")})["Fo"]), flush=True)

    rec_fh.close()
    summary["finished"] = now_iso()
    summary["elapsed_sec"] = time.time() - t_start
    write_summary()
    print("DONE tag=%s elapsed=%.1fs" % (args.tag, summary["elapsed_sec"]), flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
