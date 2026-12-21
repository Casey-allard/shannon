#!/usr/bin/env python3
"""Summarise sweep_summary.json / runs.jsonl: floors per (d,s), comparison of
s>=2 general PSD factor ranks against the s=1 rank-one-per-site frame floor."""
from __future__ import annotations
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"


def main():
    with open(OUT / "sweep_summary.json") as f:
        summary = json.load(f)
    runs = summary["runs"]
    best = summary["best"]
    ds = sorted({int(k.split("_")[0]) for k in best})
    tables = {}
    lines = []
    lines.append("# qd-p2-w14 factor-rank s / block-frame K sweep summary\n")
    for d in ds:
        lines.append(f"## d = {d}\n")
        lines.append("| s | best Fo | best residual_metric | cross_product_fro_max | sum_residual | min_eig_beta | best run | runs | median Fo |")
        lines.append("|---:|---:|---:|---:|---:|---:|---|---:|---:|")
        rows = []
        s_vals = sorted(int(k.split("_")[1]) for k in best if int(k.split("_")[0]) == d)
        for s in s_vals:
            b = best[f"{d}_{s}"]
            rr = [r for r in runs if r.get("d") == d and r.get("s") == s and "error" not in r]
            fos = sorted(r["best_Fo"] for r in rr)
            med = float(np.median(fos)) if fos else float("nan")
            row = {"s": s, "best_Fo": b["best_Fo"],
                   "residual_metric": b["residual_metric"],
                   "cross_product_fro_max": b["cross_product_fro_max"],
                   "sum_residual": b["sum_residual"],
                   "min_eig_beta": b["min_eig_beta"],
                   "min_eig_rho": b["min_eig_rho"],
                   "verify_metric": b.get("verify_metric"),
                   "best_run": f"{b['kind']}:{b['tag']}",
                   "n_runs": len(rr), "median_Fo": med,
                   "min_Fo_all_runs": min(fos) if fos else None}
            rows.append(row)
            lines.append(f"| {s} | {b['best_Fo']:.8f} | {b['residual_metric']:.6e} | "
                         f"{b['cross_product_fro_max']:.6e} | {b['sum_residual']:.2e} | "
                         f"{b['min_eig_beta']:.2e} | {row['best_run']} | {len(rr)} | {med:.6f} |")
        base = next(r for r in rows if r["s"] == 1)
        lines.append("\nRelative to rank-one s=1 floor:")
        lines.append("| s | best_Fo / s1_Fo | best_metric / s1_metric | lowers Fo? | lowers metric? |")
        lines.append("|---:|---:|---:|---|---|")
        for r in rows:
            fr = r["best_Fo"] / base["best_Fo"]
            mr = r["residual_metric"] / base["residual_metric"]
            lines.append(f"| {r['s']} | {fr:.6f} | {mr:.6f} | {fr < 1} | {mr < 1} |")
        tables[str(d)] = rows
        lines.append("")
        # best per initialization family
        lines.append("Best Fo per initialization family (each family uses the same schedule for every s):\n")
        lines.append("| s | prior_warm | m10_warm | random | continue_sminus1 |")
        lines.append("|---:|---:|---:|---:|---:|")
        for s in s_vals:
            vals = []
            for kind in ("prior_warm", "m10_warm", "random", "continue_sminus1"):
                rr = [r["best_Fo"] for r in runs
                      if r.get("d") == d and r.get("s") == s and r.get("kind") == kind
                      and "error" not in r]
                vals.append(f"{min(rr):.6f}" if rr else "-")
            lines.append(f"| {s} | " + " | ".join(vals) + " |")
        lines.append("")
    text = "\n".join(lines)
    with open(OUT / "tables.md", "w") as f:
        f.write(text + "\n")
    with open(OUT / "analysis_summary.json", "w") as f:
        json.dump({"tables": tables, "n_runs_total": len(runs)}, f, indent=2)
    print(text)


if __name__ == "__main__":
    main()
