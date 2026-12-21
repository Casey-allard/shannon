#!/usr/bin/env python3
"""Dedicated basin-hopping perturbations around the best candidate of every
(d,r) cell found by run_screen.py (and a second chain around top-5 global
runner-ups).  Writes outputs/basinhop_restarts.jsonl and
outputs/leaderboard_basinhop.json; saves improved candidates as .npz."""
from __future__ import annotations

import argparse
import json
import time

import numpy as np

import searchlib as S


def read_jsonl(path):
    recs = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line:
                try:
                    recs.append(json.loads(line))
                except Exception:
                    pass
    return recs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--base-leaderboard", default="leaderboard.json")
    ap.add_argument("--hops", type=int, default=5)
    ap.add_argument("--hop-steps", type=int, default=40)
    ap.add_argument("--second-chain-cells", type=int, default=5)
    args = ap.parse_args()

    base_path = S.OUT / args.base_leaderboard
    with open(base_path) as f:
        lb = json.load(f)
    cells = lb["cells"]
    t0 = time.time()
    out_jsonl = S.OUT / "basinhop_restarts.jsonl"
    fh = open(out_jsonl, "w")
    results = {}
    cell_order = sorted(cells.keys(),
                        key=lambda k: cells[k]["top3_official"][0]["official_residual"]["residual_metric"])

    def run_chain(ctag, d, r, start_npz, chain_id, hops, hop_steps, seed):
        z = S.load_npz_arrays(str(S.ARRAYS / start_npz))
        Q = np.asarray(z["Q"], dtype=np.complex128)
        lam = np.asarray(z["lam"], dtype=np.float64)
        rho, betas = S.ensemble_from_Q(Q, lam)
        off0 = S.official_residual(rho, betas)
        Fo0 = S.f2_objective_grad(Q, lam, need_grad=False)[0]
        best = {"Fo": float(Fo0), "Q": Q.copy(), "lam": lam.copy(),
                "official": off0, "accepted_hops": 0, "tag": "start"}
        rng = np.random.default_rng(seed)
        chain_records = []
        noises = [0.25, 0.15, 0.10, 0.06, 0.035, 0.02, 0.012]
        for h in range(hops):
            noise = noises[h % len(noises)]
            lam_noise = min(0.5, noise * 1.5)
            Qp, lp = S.perturb_state(best["Q"], best["lam"], rng,
                                     noise=noise, lam_noise=lam_noise)
            tt = time.time()
            res = S.adam_run_f2(Qp, lp, steps=hop_steps, lr=0.018,
                             lr_decay="cosine", min_lr_ratio=0.05)
            dt = time.time() - tt
            accepted = bool(res["best_Fo"] < best["Fo"])
            if accepted:
                rho, betas = S.ensemble_from_Q(res["Q"], res["lam"])
                off = S.official_residual(rho, betas)
                best = {"Fo": float(res["best_Fo"]), "Q": res["Q"].copy(),
                        "lam": res["lam"].copy(), "official": off,
                        "accepted_hops": best["accepted_hops"] + 1,
                        "tag": f"hop{h}"}
            rec = {
                "agent": "qd-p2-w19", "phase": "basinhop2", "chain": chain_id,
                "cell": ctag, "d": d, "r": r, "hop": h,
                "start_npz": start_npz, "K": int(best["Q"].shape[2]),
                "noise": noise, "lam_noise": lam_noise,
                "Fo_start": float(Fo0), "Fo_chain_current_before": float(best["Fo"]),
                "Fo_best_hop": float(res["best_Fo"]),
                "accepted": accepted, "seconds": dt,
            }
            fh.write(json.dumps(rec) + "\n")
            fh.flush()
            chain_records.append(rec)
            print(f"  {ctag} {chain_id} hop{h} noise={noise:.3f} "
                  f"Fo {res['Fo0']:.4e}->{res['best_Fo']:.4e} "
                  f"accepted={accepted} ({dt:.2f}s)", flush=True)
        return best, chain_records

    for ci, ctag in enumerate(cell_order):
        c = cells[ctag]
        d, r = int(c["d"]), int(c["r"])
        top = c["top3_official"]
        start_npz = top[0]["npz"]
        print(f"\n=== basinhop {ctag} start={start_npz} "
              f"official={top[0]['official_residual']['residual_metric']:.4e} ===",
              flush=True)
        seed = 20261221 + 1000 * d + 100 * r
        best, recs = run_chain(ctag, d, r, start_npz, "primary", args.hops,
                               args.hop_steps, seed)
        npz_out = f"basinhop_{ctag}_primary.npz"
        S.save_state_npz(S.ARRAYS / npz_out, best["Q"], best["lam"])
        res_cell = {
            "d": d, "r": r, "start_npz": start_npz,
            "start_Fo": recs[0]["Fo_start"],
            "start_official": top[0]["official_residual"],
            "best_Fo": best["Fo"], "best_official": best["official"],
            "accepted_hops": best["accepted_hops"], "best_tag": best["tag"],
            "npz": npz_out,
            "chains": {"primary": recs},
        }
        if ci < args.second_chain_cells and len(top) > 1:
            start2 = top[1]["npz"]
            print(f"  second chain from {start2}", flush=True)
            best2, recs2 = run_chain(ctag, d, r, start2, "secondary",
                                     max(2, args.hops - 1), args.hop_steps,
                                     seed + 5000)
            npz2 = f"basinhop_{ctag}_secondary.npz"
            S.save_state_npz(S.ARRAYS / npz2, best2["Q"], best2["lam"])
            res_cell["chains"]["secondary"] = {
                "start_npz": start2, "start_official": top[1]["official_residual"],
                "best_Fo": best2["Fo"], "best_official": best2["official"],
                "accepted_hops": best2["accepted_hops"], "npz": npz2,
                "records": recs2,
            }
        results[ctag] = res_cell

    fh.close()
    # rank all basin-hop outputs by official residual
    ranking = []
    for ctag, rc in results.items():
        ranking.append({
            "cell": ctag, "d": rc["d"], "r": rc["r"],
            "stage": "basinhop_primary",
            "Fo_best": rc["best_Fo"],
            "residual_metric": rc["best_official"]["residual_metric"],
            "cross_product_fro_max": rc["best_official"]["cross_product_fro_max"],
            "sum_residual": rc["best_official"]["sum_residual"],
            "min_eig_beta": rc["best_official"]["min_eig_beta"],
            "min_eig_rho": rc["best_official"]["min_eig_rho"],
            "feasible_numeric_1e-12": rc["best_official"]["feasible_numeric_1e-12"],
            "accepted_hops": rc["accepted_hops"], "npz": rc["npz"],
        })
        if "secondary" in rc["chains"]:
            sc = rc["chains"]["secondary"]
            ranking.append({
                "cell": ctag, "d": rc["d"], "r": rc["r"],
                "stage": "basinhop_secondary",
                "Fo_best": sc["best_Fo"],
                "residual_metric": sc["best_official"]["residual_metric"],
                "cross_product_fro_max": sc["best_official"]["cross_product_fro_max"],
                "sum_residual": sc["best_official"]["sum_residual"],
                "min_eig_beta": sc["best_official"]["min_eig_beta"],
                "min_eig_rho": sc["best_official"]["min_eig_rho"],
                "feasible_numeric_1e-12": sc["best_official"]["feasible_numeric_1e-12"],
                "accepted_hops": sc["accepted_hops"], "npz": sc["npz"],
            })
    ranking.sort(key=lambda x: x["residual_metric"])
    out = {
        "agent": "qd-p2-w19", "pod": "pod2_quantum_lower",
        "phase": "basin-hopping perturbations around screen bests (F2 squared-Frobenius objective; Fo_* keys are F2 values)",
        "args": vars(args), "base_leaderboard": args.base_leaderboard,
        "seconds": time.time() - t0,
        "cells": results,
        "ranking_top20": ranking[:20],
        "n_ranking_rows": len(ranking),
        "best_residual_overall": ranking[0]["residual_metric"] if ranking else None,
        "best_candidate": ranking[0] if ranking else None,
        "claim_status": "numerical only; no candidate < 1e-12; no m=11 code claimed",
    }
    S.write_json(S.OUT / "leaderboard_basinhop.json", out)
    print("\nbasinhop done in %.1fs; best official=%s" %
          (time.time() - t0, out["best_residual_overall"]), flush=True)


if __name__ == "__main__":
    main()
