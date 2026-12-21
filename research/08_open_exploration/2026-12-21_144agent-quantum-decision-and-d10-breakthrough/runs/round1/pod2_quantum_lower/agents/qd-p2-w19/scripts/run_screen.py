#!/usr/bin/env python3
"""Global multi-start Adam screen + basin hopping for m=11 PSD beta ensembles
on C7 strong C7, across d=7..11 and r=3..min(d,12).

Grid: d in {7,8,9,10,11}; r in {3,...,min(d,12)} => 35 cells.
Seed families:
  (a) Lovasz-theta optimal Gram (CLARABEL theta SDP, value 11.00691572) and
      top-d spectral PSD Gram of M, lifted through translation / dihedral
      automorphisms and random diagonal phases (K=1 frames);
  (b) random orthonormal Gaussian frames; Z7^2 Fourier character frames;
      d x d DFT/Hadamard row frames (K=1) and full-rank random Stiefel
      seeds (K=r, complete general PSD) and K=2 factor seeds;
  (c) clique/classical-code inspired: maximum independent set (m=10
      classical code) + duplicated or outside-vertex 11th message; C7
      umbrella/theta vectors on the 7 diagonal-line embeddings;
  (d) prior round-2 best arrays per rank (PRIOR/agents/*/outputs,
      converted exactly to K=r block frame) and a rank-r compression of the
      best prior r=36 polished GNS array for r=9,10,11.

Every restart runs short cosine-decayed Adam on the Stiefel product with the
block-frame objective Fo (squared-trace, see searchlib.py).  Top-2 per cell
are polished, then basin-hopping perturbations around the best state are
tested.  All restarts are logged in outputs/screen_restarts.jsonl; top states
are saved as .npz and audited with common/c7sq.verify_ensemble.
"""
from __future__ import annotations

import argparse
import json
import os
import time
from pathlib import Path

import numpy as np

import searchlib as S

PRIOR_TABLE = None
PRIOR_CACHE = {}
GNS_COMPRESS_CACHE = {}


def _load_table():
    global PRIOR_TABLE
    if PRIOR_TABLE is None:
        PRIOR_TABLE = S.load_prior_best_table()
    return PRIOR_TABLE


def _prior_seeds(r):
    """Convert the best prior round-2 arrays at rank r to block-frame seeds."""
    if r in PRIOR_CACHE:
        return PRIOR_CACHE[r]
    tab = _load_table()
    out = []
    rec = tab[str(r)]
    top = rec["top"][:2]
    for j, item in enumerate(top):
        z = S.load_npz_arrays(item["path"])
        rho = np.asarray(z["rho"], dtype=np.complex128)
        betas = np.asarray(z["betas"], dtype=np.complex128)
        try:
            Q, lam = S.state_from_betas(rho, betas, r)
            out.append(("prior_best" if j == 0 else "prior_second",
                        f"prior_r{r}_{j}", Q, lam,
                        {"prior_source": item["relpath"],
                         "prior_source_residual": item["residual_metric"]}))
        except Exception as exc:  # noqa: BLE001
            print("prior conversion failed", r, item["relpath"], exc)
    if r in (9, 10, 11):
        # rank-r compression of the best prior overall array (r=36 polished GNS)
        if r not in GNS_COMPRESS_CACHE:
            path = (S.PRIOR / "agents" / "lq-p4l-w06" / "outputs" / "arrays" /
                    "polished_d6.npz")
            z = S.load_npz_arrays(str(path))
            rho = np.asarray(z["rho"], dtype=np.complex128)
            betas = np.asarray(z["betas"], dtype=np.complex128)
            ev, U = np.linalg.eigh(0.5 * (rho + rho.conj().T))
            idx = np.argsort(ev)[::-1]
            U = U[:, idx]
            GNS_COMPRESS_CACHE[r] = (rho, betas, U)
        rho, betas, U = GNS_COMPRESS_CACHE[r]
        Vr = U[:, :r]
        rho_r = Vr.conj().T @ rho @ Vr
        betas_r = np.einsum("ab,iubc,cd->iuad", Vr.conj().T, betas, Vr)
        tr = float(np.trace(rho_r).real)
        if tr > 0:
            rho_r = rho_r / tr
            betas_r = betas_r / tr
        Q, lam = S.state_from_betas(rho_r, betas_r, r, eps=1e-12)
        out.append(("prior_gns_compress", f"gns36_to_r{r}", Q, lam,
                    {"prior_source": "lq-p4l-w06/outputs/arrays/polished_d6.npz",
                     "compression": f"top-{r} eigenvectors of rho"}))
    PRIOR_CACHE[r] = out
    return out


def build_seeds(d, r, rng):
    """Return list of (family, tag, Q0, lam0, extra)."""
    seeds = []

    def add(family, tag, Q, lam, extra=None):
        Q = np.asarray(Q, dtype=np.complex128)
        lam = np.asarray(lam, dtype=np.float64)
        assert Q.ndim == 4 and Q.shape[0] == 11 and Q.shape[1] == 49 and Q.shape[3] == r
        assert lam.shape == (r,)
        seeds.append((family, tag, Q, lam, extra or {}))

    # (a1) Lovasz-theta optimal Gram in ambient dimension d
    G = S.base_matrix_theta(d, r, rng, variant="theta")
    for kind in ("translation", "random_aut"):
        W = S._frames_from_base(G, rng, kind, phases=True)
        Q, lam = S.state_from_W(W, r, eps=1e-4)
        add("lovasz_theta", f"theta_{kind}", Q, lam)
    # (a2) top-d spectral PSD Gram of M
    G = S.base_matrix_theta(d, r, rng, variant="spectral")
    for kind in ("translation", "random_aut"):
        W = S._frames_from_base(G, rng, kind, phases=True)
        Q, lam = S.state_from_W(W, r, eps=1e-4)
        add("spectral_M", f"spec_{kind}", Q, lam)
    # (b1) Fourier characters on Z7^2
    for variant, tag in (("random_chars", "fourier_random"),
                         ("line_chars", "fourier_line")):
        G = S.base_matrix_fourier(d, r, rng, variant=variant)
        W = S._frames_from_base(G, rng, "random_aut", phases=True)
        Q, lam = S.state_from_W(W, r, eps=1e-4)
        add("fourier", tag, Q, lam)
    # (b2) complex Hadamard / d x d DFT row frames
    G = S.base_matrix_hadamard(d, r, rng, variant="dft_rows")
    for kind in ("translation", "random_aut"):
        W = S._frames_from_base(G, rng, kind, phases=True)
        Q, lam = S.state_from_W(W, r, eps=1e-4)
        add("hadamard_dft", f"hadamard_{kind}", Q, lam)
    # (c1) classical m=10 maximum independent set, duplicated 11th message
    W = S.base_matrix_classical(r)
    Q, lam = S.state_from_W(W, r, eps=1e-3)
    add("classical_code", "classical_dup", Q, lam)
    # (c2) classical m=10 code + outside-vertex 11th message
    W = S.base_matrix_classical(r)
    W[10] = 0.0
    outside = [u for u in range(S.NV) if u not in set(S.INDEP10)]
    uout = int(rng.choice(outside))
    z = rng.normal(size=r) + 1j * rng.normal(size=r)
    z = z / np.linalg.norm(z)
    W[10, uout, :] = z
    Q, lam = S.state_from_W(W, r, eps=1e-3)
    add("classical_code", f"classical_outside_{uout}", Q, lam)
    # (c3) C7 umbrella/theta representation on diagonal-line embeddings
    W = S.base_matrix_c7_umbrella(r, rng)
    Q, lam = S.state_from_W(W, r, eps=1e-4)
    add("c7_umbrella_lines", "umbrella_lines", Q, lam)
    # (b3) random orthonormal frames
    for kind in ("gaussian", "sparse"):
        Q, lam = S.random_frame_seed(r, rng, kind=kind)
        add("random_frame", f"rand_frame_{kind}", Q, lam)
    # (b4) K=2 factor seed (general PSD, rank <=2 per site)
    Z = (rng.normal(size=(11, 49, 2, r)) + 1j * rng.normal(size=(11, 49, 2, r)))
    Q = S.orthonormalize_batch(Z)
    lam = np.sqrt(rng.dirichlet(np.ones(r)))
    add("random_k2", "rand_k2", Q, lam)
    # (b5) full-rank random Stiefel seed K=r (complete general PSD chart)
    Q, lam = S.random_stiefel_seed(r, rng, sparse_blocks=r)
    add("random_stiefel_Kr", "rand_full_Kr", Q, lam)
    # (d) prior best arrays at this rank + GNS compression for r=9..11
    for fam, tag, Q, lam, extra in _prior_seeds(r):
        add(fam, tag, Q, lam, extra)
    return seeds


def summarize_cell(records):
    fos = np.array([rec["Fo_best"] for rec in records], dtype=float)
    return {
        "n_restarts": int(len(records)),
        "Fo_best": float(np.min(fos)),
        "Fo_median": float(np.median(fos)),
        "Fo_mean": float(np.mean(fos)),
        "Fo_q25": float(np.quantile(fos, 0.25)),
        "Fo_q75": float(np.quantile(fos, 0.75)),
        "Fo_worst": float(np.max(fos)),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--screen-steps", type=int, default=35)
    ap.add_argument("--polish-steps", type=int, default=55)
    ap.add_argument("--polish-lr", type=float, default=0.012)
    ap.add_argument("--hops", type=int, default=2)
    ap.add_argument("--hop-steps", type=int, default=35)
    ap.add_argument("--only", type=str, default="")
    ap.add_argument("--tag", type=str, default="screen")
    ap.add_argument("--budget-seconds", type=float, default=0.0)
    args = ap.parse_args()

    jsonl_path = S.OUT / ("screen_restarts.jsonl" if args.tag == "screen" else f"screen_restarts_{args.tag}.jsonl")
    out_leader = S.OUT / ("leaderboard.json" if args.tag == "screen"
                          else f"leaderboard_{args.tag}.json")
    global_t0 = time.time()
    rng_master = np.random.default_rng(20261221)

    cells = [(d, r) for d in (7, 8, 9, 10, 11) for r in range(3, min(d, 12) + 1)]
    if args.only:
        wanted = set(args.only.split(","))
        cells = [(d, r) for (d, r) in cells if f"d{d}_r{r}" in wanted]
    print("cells:", len(cells), flush=True)

    jsonl = open(jsonl_path, "a")
    leader_cells = {}
    global_candidates = []

    prior_records = []
    if jsonl_path.exists() and jsonl_path.stat().st_size > 0:
        with open(jsonl_path) as f:
            for line in f:
                line = line.strip()
                if line:
                    try:
                        prior_records.append(json.loads(line))
                    except Exception:
                        pass

    for (d, r) in cells:
        ctag = f"d{d}_r{r}"
        tc0 = time.time()
        print(f"\n=== cell {ctag} ===", flush=True)
        cell_rng = np.random.default_rng(
            int(rng_master.integers(0, 2**31 - 1)))
        seeds = build_seeds(d, r, cell_rng)
        print(f"  {len(seeds)} seeds", flush=True)
        cell_records = []
        # keep top-3 states (Fo_best) for saving / official residual audit
        top_states = []  # list of dicts {Fo, Q, lam, family, tag, K, phase}

        def register(rec, Q, lam):
            cell_records.append(rec)
            jsonl.write(json.dumps(rec) + "\n")
            jsonl.flush()
            top_states.append({"Fo": rec["Fo_best"], "Q": np.asarray(Q).copy(),
                               "lam": np.asarray(lam).copy(),
                               "family": rec["family"], "tag": rec["tag"],
                               "K": int(Q.shape[2]), "phase": rec["phase"]})
            top_states.sort(key=lambda x: x["Fo"])
            if len(top_states) > 3:
                top_states.pop()

        # ---- screening ----------------------------------------------------
        seed_results = []
        for (family, tag, Q0, lam0, extra) in seeds:
            t0 = time.time()
            steps = args.screen_steps
            res = S.adam_run_f2(Q0, lam0, steps=steps, lr=0.03,
                             lr_decay="cosine", min_lr_ratio=0.05)
            dt = time.time() - t0
            rec = S.summary_record(
                "qd-p2-w19", d, r, family, tag, res, steps, 0.03, dt,
                extra={"phase": "screen", "K": int(Q0.shape[2])})
            rec.update(extra)
            register(rec, res["Q"], res["lam"])
            seed_results.append((res["best_Fo"], family, tag, res["Q"], res["lam"]))
            print(f"    screen {family:18s} {tag:24s} K={Q0.shape[2]:2d} "
                  f"Fo0={res['Fo0']:.4e} -> {res['best_Fo']:.4e} ({dt:.2f}s)",
                  flush=True)

        # ---- polish top-2 by Fo -------------------------------------------
        seed_results.sort(key=lambda x: x[0])
        polished = []
        for pj, (fob, family, tag, Q, lam) in enumerate(seed_results[:2]):
            t0 = time.time()
            res = S.adam_run_f2(Q, lam, steps=args.polish_steps, lr=args.polish_lr,
                             lr_decay="cosine", min_lr_ratio=0.02)
            dt = time.time() - t0
            rec = S.summary_record(
                "qd-p2-w19", d, r, family, tag + "_polish", res,
                args.polish_steps, args.polish_lr, dt,
                extra={"phase": "polish", "K": int(Q.shape[2]),
                       "parent_tag": tag, "parent_Fo": float(fob)})
            register(rec, res["Q"], res["lam"])
            polished.append((res["best_Fo"], family, tag, res["Q"], res["lam"]))
            print(f"    polish[{pj}] {family:18s} {tag:24s} "
                  f"Fo0={res['Fo0']:.4e} -> {res['best_Fo']:.4e} ({dt:.2f}s)",
                  flush=True)

        # ---- basin hopping around the best polished state -----------------
        polished.sort(key=lambda x: x[0])
        best_Fo, best_family, best_tag, best_Q, best_lam = polished[0]
        hop_rng = np.random.default_rng(int(cell_rng.integers(0, 2**31 - 1)))
        for h in range(args.hops):
            noise = 0.20 * (0.55 ** h)
            lam_noise = 0.30 * (0.65 ** h)
            Qp, lp = S.perturb_state(best_Q, best_lam, hop_rng, noise=noise,
                                     lam_noise=lam_noise)
            t0 = time.time()
            res = S.adam_run_f2(Qp, lp, steps=args.hop_steps, lr=0.02,
                             lr_decay="cosine", min_lr_ratio=0.05)
            dt = time.time() - t0
            accepted = bool(res["best_Fo"] < best_Fo)
            rec = S.summary_record(
                "qd-p2-w19", d, r, best_family, f"hop{h}_{best_tag}", res,
                args.hop_steps, 0.02, dt,
                extra={"phase": "basinhop", "hop": int(h),
                       "noise": float(noise), "lam_noise": float(lam_noise),
                       "accepted": accepted, "K": int(best_Q.shape[2]),
                       "parent_Fo": float(best_Fo)})
            register(rec, res["Q"], res["lam"]) if not accepted else None
            if accepted:
                # also register accepted state in the top-state list
                cell_records.append(rec)
                jsonl.write(json.dumps(rec) + "\n")
                jsonl.flush()
                top_states.append({"Fo": rec["Fo_best"], "Q": res["Q"].copy(),
                                   "lam": res["lam"].copy(),
                                   "family": best_family,
                                   "tag": f"hop{h}_{best_tag}",
                                   "K": int(best_Q.shape[2]),
                                   "phase": "basinhop"})
                top_states.sort(key=lambda x: x["Fo"])
                if len(top_states) > 3:
                    top_states.pop()
                best_Fo, best_Q, best_lam = res["best_Fo"], res["Q"], res["lam"]
                best_tag = f"hop{h}_{best_tag}"
            print(f"    hop{h} noise={noise:.3f} Fo0={res['Fo0']:.4e} -> "
                  f"{res['best_Fo']:.4e} accepted={accepted} ({dt:.2f}s)",
                  flush=True)

        # ---- audit top-3 states with common/c7sq.verify_ensemble ----------
        top_audit = []
        for idx, st in enumerate(top_states):
            rho, betas = S.ensemble_from_Q(st["Q"], st["lam"])
            off = S.official_residual(rho, betas)
            npz_name = f"cell_{ctag}_top{idx}.npz"
            S.save_state_npz(S.ARRAYS / npz_name, st["Q"], st["lam"])
            rec_audit = {
                "rank_index": idx, "family": st["family"], "tag": st["tag"],
                "phase": st["phase"], "K": st["K"], "Fo_best": st["Fo"],
                "official_residual": off, "npz": npz_name,
            }
            top_audit.append(rec_audit)
            global_candidates.append({
                "cell": ctag, "d": d, "r": r,
                "family": st["family"], "tag": st["tag"], "phase": st["phase"],
                "K": st["K"], "Fo_best": st["Fo"],
                "residual_metric": off["residual_metric"],
                "cross_product_fro_max": off["cross_product_fro_max"],
                "sum_residual": off["sum_residual"],
                "min_eig_rho": off["min_eig_rho"],
                "min_eig_beta": off["min_eig_beta"],
                "feasible_numeric_1e-12": off["feasible_numeric_1e-12"],
                "npz": npz_name,
            })
            print(f"    audit top{idx}: Fo={st['Fo']:.4e} official="
                  f"{off['residual_metric']:.4e} min_eig_beta="
                  f"{off['min_eig_beta']:.2e} npz={npz_name}", flush=True)

        # family summary for this cell
        by_family = {}
        for rec in cell_records:
            fam = rec["family"]
            if fam not in by_family or rec["Fo_best"] < by_family[fam]["Fo_best"]:
                by_family[fam] = {"Fo_best": rec["Fo_best"], "tag": rec["tag"]}
        cell_summary = summarize_cell(cell_records)
        cell_summary.update({
            "d": d, "r": r, "seconds": time.time() - tc0,
            "best_by_family": by_family,
            "top3_official": top_audit,
            "basinhop_accepts": int(sum(1 for rec in cell_records
                                        if rec.get("phase") == "basinhop"
                                        and rec.get("accepted"))),
        })
        leader_cells[ctag] = cell_summary
        # write partial leaderboard
        partial = {
            "agent": "qd-p2-w19", "tag": args.tag,
            "engine": "block-frame F2-Adam (K=1 frames / K=2 / K=r complete PSD)",
            "args": vars(args),
            "cells_done": sorted(leader_cells.keys()),
            "cells": leader_cells,
            "global_candidates": sorted(
                global_candidates, key=lambda x: x["residual_metric"]),
            "seconds_elapsed": time.time() - global_t0,
        }
        S.write_json(out_leader, partial)
        print(f"  cell done in {time.time()-tc0:.1f}s; best Fo="
              f"{cell_summary['Fo_best']:.4e}; best official="
              f"{min(x['official_residual']['residual_metric'] for x in top_audit):.4e}", flush=True)

    jsonl.close()
    # final leaderboard
    global_candidates.sort(key=lambda x: x["residual_metric"])
    all_fos = [c["Fo_best"] for c in leader_cells.values()]
    leaderboard = {
        "agent": "qd-p2-w19", "pod": "pod2_quantum_lower",
        "assignment": "Global multi-start basin-hopping screen across d=7..11",
        "tag": args.tag,
        "engine": {
            "objective": "F2 = sum_{i<j} sum_{u~v} ||beta_i^u beta_j^v||_F^2 = sum Tr((beta_i^u)^2 (beta_j^v)^2) (squared-Frobenius block-frame objective; Fo_* keys store F2 values)",
            "optimizer": "cosine-decayed Adam on (Stiefel)^11 x positive unit sphere, polar/eigh retraction",
            "K_semantics": "Q shape (11,49,K,r); K=r complete general-PSD chart, K=1 rank-one-per-site frame ansatz, K=2 rank<=2 per-site ansatz",
            "verifier": "PRIOR/common/c7sq.verify_ensemble (residual_metric = max(sum_residual, cross_product_fro_max))",
        },
        "args": vars(args),
        "grid": {"d": [7, 8, 9, 10, 11], "r": "3..min(d,12)", "n_cells": len(cells)},
        "total_seconds": time.time() - global_t0,
        "n_cells_done": len(leader_cells),
        "best_Fo_overall": float(min(all_fos)),
        "prior_baseline_by_rank": {
            k: {"best_residual": v["best"]["residual_metric"],
                "best_relpath": v["best"]["relpath"],
                "n_candidates": v.get("n_candidates")}
            for k, v in _load_table().items()
        },
        "cells": leader_cells,
        "global_candidates_top20": global_candidates[:20],
        "n_global_candidates": len(global_candidates),
        "best_official_candidate": (global_candidates[0] if global_candidates else None),
        "claim_status": "numerical screen only; no candidate with all residuals < 1e-12; no m=11 code claimed",
        "honesty_note": ("All residuals are float64 numerical screens. A residual <1e-12 "
                         "would only be a numerical survivor and would still require an exact "
                         "algebraic/Q(zeta7) lift. The K=1/K=2 seeds are restricted ansatze "
                         "unless lifted to K=r; K=r seeds/prior warm starts sample the general "
                         "PSD beta chart."),
    }
    S.write_json(out_leader, leaderboard)
    print("\nFINAL leaderboard written:", out_leader, flush=True)
    print("best Fo overall:", leaderboard["best_Fo_overall"], flush=True)
    if global_candidates:
        b = global_candidates[0]
        print("best official:", b["residual_metric"], b["cell"], b["family"],
              b["tag"], b["npz"], flush=True)


if __name__ == "__main__":
    main()
