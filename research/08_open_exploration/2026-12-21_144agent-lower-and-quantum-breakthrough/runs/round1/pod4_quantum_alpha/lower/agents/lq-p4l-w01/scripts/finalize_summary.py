#!/usr/bin/env python3
"""Assemble the captured headline summary JSON from existing outputs."""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "outputs")


def load(path):
    with open(path) as fh:
        return json.load(fh)


def main():
    summ = load(os.path.join(OUT, "rank_sweep_summary.json"))
    ana = load(os.path.join(OUT, "best_analysis.json"))
    base = load(os.path.join(OUT, "baseline_replication.json"))
    rows = []
    for r in range(3, 13):
        e = summ["by_rank"][str(r)]
        a = ana["by_rank"][str(r)]["audit"]
        s = ana["by_rank"][str(r)]["structure"]
        lm = ana["by_rank"][str(r)]["local_min_test"]
        formula = (r + 1.0) / (r * r)
        rows.append({
            "r": r,
            "best_Fo": e["best_Fo"],
            "best_run_id": e["best_run_id"],
            "best_optimizer": e["best_optimizer"],
            "best_start": e["best_start"],
            "best_seed": e["best_seed"],
            "n_runs": e["n_runs"],
            "max_pair_fro": a["max_pair_fro"],
            "max_pair_maxabs": a["max_pair_maxabs"],
            "stationarity_grad_norm": a["stationarity_grad_norm"],
            "local_min_sampled": lm["is_local_min_sampled"],
            "rho_eigs_sorted": a["rho_eigs_sorted"],
            "lam_sorted_abs": a["lam_sorted_abs"],
            "participation_rank_rho": s["effective_participation_rank_rho"],
            "max_frame_overlap_abs_Tr": s["max_frame_overlap_abs_Tr"],
            "fo_diagonal_fraction": s["fo_diagonal_fraction"],
            "best_frames_npz": "outputs/best_frames/r%02d_best.npz" % r,
            "best_frames_manifest": "outputs/best_frames/r%02d_best.npz.manifest.json" % r,
            "observed_1_over_r_family_value_(r+1)/r^2": formula,
            "difference_best_minus_(r+1)/r^2": e["best_Fo"] - formula,
        })
    out = {
        "agent": "lq-p4l-w01",
        "pod": "pod4_lower",
        "tree": "tree-cf3b9aaf4be9b9c1",
        "claim": "No m=11 zero-error POVM code was found in the rank-one-per-site complex frame ansatz W_i=Q_i diag(lam) for ranks r=3..12. Best Fo per rank decreases from 4/9 at r=3 to 0.0976849589 at r=12; smallest residual over the whole search is 0.0976849589217 (r=12). No run reached Fo < 1e-12; no candidate saved.",
        "status": "numerical",
        "total_records": summ["n_records"],
        "candidate_flag_exists": summ["candidate_flag_exists"],
        "baseline_replication": base["summary"],
        "best_by_rank": rows,
        "notes": [
            "rank-one-per-site frame ansatz is NOT WLOG for general beta: a general beta_i^u can be a sum of several rank-one terms at one site.",
            "r=5, r=8 and r=12 best points come from the 700-step Adam warm probe (not fully stationary; see stationarity_grad_norm and local_min_sampled=false).",
            "r=3..10 best values track the empirical family (r+1)/r^2 (exact to 5.5e-13 at r=3; near-exact at r=4,6,9,10), suggesting a rank-dependent local-minimum family decaying like 1/r rather than a positive rank-independent gap.",
            "Sweep was frozen at lead wrap-up directive; coverage is 148 records total (r=5: 5 runs, r=8: 1, r=12: 1; remaining ranks 14-22 runs).",
            "Duplicate-message stationary calibration: [classical m=10, duplicate message 0] gives Fo=2/r exactly with gradient norm 0 for every r=3..12.",
        ],
        "artifacts": {
            "baseline_replication": "outputs/baseline_replication.json",
            "sweep_summary": "outputs/rank_sweep_summary.json",
            "sweep_records_all": "outputs/sweep_records_all.jsonl",
            "best_analysis": "outputs/best_analysis.json",
            "best_analysis_md": "outputs/best_analysis.md",
            "warm_probe": "outputs/warm_check_r5_12.json",
            "logs_dir": "outputs/logs/",
            "best_frames_dir": "outputs/best_frames/",
        },
    }
    path = os.path.join(OUT, "final_summary.json")
    with open(path + ".tmp", "w") as fh:
        json.dump(out, fh, indent=2)
    os.replace(path + ".tmp", path)
    print("wrote", path)
    for row in rows:
        print("r=%2d Fo=%.12g (r+1)/r^2=%.12g diff=%.3g n_runs=%d" %
              (row["r"], row["best_Fo"], row["observed_1_over_r_family_value_(r+1)/r^2"],
               row["difference_best_minus_(r+1)/r^2"], row["n_runs"]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
