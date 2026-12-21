"""Consolidate saved logs into output.json / output.txt (no new search)."""
import json
from decimal import Decimal, getcontext
from pathlib import Path

HERE = Path(__file__).resolve().parent
CAMP = HERE.parents[4]
SEED = CAMP / "seeds" / "d6_M1118.txt"
getcontext().prec = 60


def read(p):
    return json.loads((HERE / p).read_text(encoding="utf-8"))


def main():
    seed = read("logs/analyze_seed.json")
    p12 = read("logs/probe_1to2.json")
    pmv = read("logs/probe_moves.json")
    lns_lines = [json.loads(x) for x in (HERE / "logs" / "lns_seed1.jsonl").read_text().splitlines() if x.strip()]
    lns_start = next(x for x in lns_lines if x["event"] == "start")
    lns_done = next(x for x in lns_lines if x["event"] == "done")
    improves = [x for x in lns_lines if x["event"] == "improve"]
    baseline = Decimal("3.2588407547461085")
    rate_seed = Decimal(seed["M"]) ** (Decimal(1) / Decimal(seed["d"]))
    threshold = int(baseline ** seed["d"]) + 1
    out = {
        "agent": "lq-p1-w08",
        "pod": "pod1_lower_records",
        "d": 6,
        "best_verified_M": int(seed["M"]),
        "best_verified_source": "read-only seed seeds/d6_M1118.txt (re-verified; no M>1118 found)",
        "new_improvement_witness": None,
        "claim": ("Re-verified the d=6 M=1118 seed has 0 pairwise conflicts by two exact methods; "
                  "guided ruin-and-recreate LNS + SA acceptance (24,576 iterations, 20.1 s, seed 1) "
                  "found no zero-conflict witness with M>1118 (best_M=1118, no improvement events); "
                  "best verified M remains 1118."),
        "status": "numerical",
        "certified_baseline": "3.2588407547461085",
        "minimal_M_to_beat_certified_baseline": threshold,
        "seed_rate_M_pow_1_over_d": str(+rate_seed),
        "seed_beats_certified_baseline": bool(seed["M"] > threshold),
        "classification": ("M=1118 is an intermediate record only; NOT beating the certified "
                           "baseline (needs M>=1198 at d=6)."),
        "seed_verification": seed,
        "probe_1to2": p12,
        "probe_moves": pmv,
        "lns_trial": {
            "script": "lns_d6.py",
            "rng_seed": lns_done["rng_seed"],
            "seconds": lns_done["seconds"],
            "iters": lns_done["iters"],
            "rate_iters_per_sec": lns_done["rate"],
            "M0": lns_done["M0"],
            "final_M": lns_done["final_M"],
            "best_M": lns_done["best_M"],
            "acc_improve": lns_done["acc_improve"],
            "acc_equal": lns_done["acc_equal"],
            "acc_worse": lns_done["acc_worse"],
            "rejects": lns_done["rejects"],
            "improvements": lns_done["improvements"],
            "delta_hist": lns_done["delta_hist"],
            "best_pot": lns_done["best_pot"],
            "args": lns_done["args"],
            "note": ("acc_improve counts accepted net +1 moves relative to a drifted current size; "
                     "no move raised best_M above the M=1118 starting seed (zero 'improve' events).")
        },
        "files": sorted(str(p.relative_to(HERE)) for p in HERE.rglob("*")
                        if p.is_file() and "tmp" not in p.parts),
    }
    (HERE / "output.json").write_text(json.dumps(out, indent=2))
    lines = [
        "lq-p1-w08 d=6 lower-bound search summary",
        "=" * 46,
        f"best verified M: {out['best_verified_M']} (read-only seed, re-verified)",
        f"new improvement witness: none (best_M never exceeded 1118)",
        f"seed zero-conflict methods: direct={seed['pairwise_conflicts_method1_direct_cyclic']}, "
        f"bigint={seed['pairwise_conflicts_method2_bigint']}, min_max_cyclic_dist={seed['min_cyclic_max_distance']}",
        f"seed rate M^(1/6)={rate_seed} ; beats baseline({baseline})? {out['seed_beats_certified_baseline']}",
        f"minimal M to beat certified baseline: {threshold} (M=1118 is NOT a baseline improvement)",
        f"1->2 exchange exhaustive probe: compatible exchanges={p12['compatible_1to2_exchanges']} / pairs={p12['one_to_two_pairs_checked']}",
        f"LNS trial: {lns_done['iters']} iters, {lns_done['seconds']} s, {lns_done['rate']} iter/s, "
        f"M0={lns_done['M0']}, final_M={lns_done['final_M']}, best_M={lns_done['best_M']}, "
        f"improvements={len(lns_done['improvements'])}, delta_hist={lns_done['delta_hist']}",
    ]
    (HERE / "output.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
