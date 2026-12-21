#!/usr/bin/env python3
"""Product of top ceil(7d/2) singular values for Phase-2 sampled rank strata (d=2)."""
from __future__ import annotations

import json
import math
from pathlib import Path

OUT = Path(__file__).resolve().parent.parent / "outputs"
CAMPAIGN = Path(__file__).resolve().parents[6]
PHASE2 = CAMPAIGN / "runs/phase2/pod_a_algebraic/agents/c7-a-w1/outputs/03_rank_r_and_01_search.json"


def top_product(sv, k=7):
    top = sorted(sv, reverse=True)[:k]
    if any(x <= 1e-12 for x in top):
        return 0.0
    return float(math.exp(sum(math.log(x) for x in top)))


def gp(sv, p, d=2):
    return float(sum((x ** p if x > 1e-10 else 0.0) for x in sv) / d)


def main():
    data = json.loads(PHASE2.read_text())
    out = {}
    for r, rec in data["rank_r_sampling"].items():
        bg = rec.get("best_good")
        if not bg:
            out[r] = {"status": "no good sample"}
            continue
        sv = bg["singular_values"]
        out[r] = {
            "min_over_p_score": bg.get("min_score"),
            "scores": bg.get("scores"),
            "P_top7": top_product(sv, 7),
            "singular_values": sv,
            "G_p_0.02_from_sv": gp(sv, 0.02),
            "G_p_0.12_from_sv": gp(sv, 0.12),
        }
        print("rank", r, "P_top7", out[r]["P_top7"], "G_.02", out[r]["G_p_0.02_from_sv"], flush=True)
    # rank7 sampled from phase2 01_rank7_manifold? use structural singular values near2x7
    out["rank7_N7"] = {"P_top7": 2.0 ** 7, "G_p": "3.5*2^p"}
    out["identity_d2"] = {"P_top7": 1.0, "G_p": 7.0}
    (OUT / "03_rank_strata_products.json").write_text(json.dumps(out, indent=2))
    print("wrote", OUT / "03_rank_strata_products.json")


if __name__ == "__main__":
    main()
