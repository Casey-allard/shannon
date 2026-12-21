#!/usr/bin/env python3
"""Reconstruct the d=8 M=12143 seed from public Stage21 sources and verify it.

Deterministic pipeline:
  1. parse the seven baseR5 tries from ShannonC7/TandonDataLower.lean;
  2. form the five zero-split fibres F(0..4) of Stage21C1:
         F0=B(359), F1=H(8), F2=A u N(341), F3=D(26), F4=V(8);
  3. verify the base embedding {(t,v): v in F(t)} is independent in
     C5 (strong) C7^5;
  4. load the 70-vertex catalyst from the public Stage21C1 witness
     witness_wa_c1_c5_c7_d3_pow8_12143.json and verify it is independent
     in C5 (strong) C7^3;
  5. apply the heterogeneous lift with tau(h)=2h mod 5;
  6. compare the resulting 12143-set with seeds/d8_M12143.txt (exact set
     equality, intersection, canonical SHA-256);
  7. verify independence by two independent exact methods:
       (i) big-integer bitset of the closed-neighbourhood union (all
           3^8 delta translations), and
       (ii) direct cyclic-coordinate Chebyshev all-pairs loop;
  8. write the materialized WITNESS_FORMAT JSON and reconstruction report.
"""
from __future__ import annotations

import datetime
import json
import sys
import time
from pathlib import Path

from stage21_lift import (
    AGENT_DIR, CAMPAIGN_DIR, CATALYST_C1_D8, SEED_D8, TANDON_DATA_LOWER,
    baseline_gap_exact, beats_baseline_exact, canonical_points_sha256,
    check_independent_c5_c7k, check_lift_block_lemma, lift_catalyst,
    load_baseR5, load_catalyst_json, make_tau_multiplier,
    parse_seed_coordinates, sha256_file, verify_two_methods,
    write_witness_json,
)


def main():
    t_start = time.time()
    out_dir = AGENT_DIR
    out_dir.mkdir(parents=True, exist_ok=True)
    report = {
        "agent": "lq-p3-w10",
        "pod": "pod3_blowup",
        "generated_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "task": "reconstruct d=8 M=12143 baseR5 C5-catalytic lift from public sources",
    }
    report["python"] = sys.version

    # --- 1-2. baseR5 from public Lean source -------------------------------
    base = load_baseR5(TANDON_DATA_LOWER)
    fibres = base["fibers"]
    report["sources"] = {
        "TandonDataLower_lean": {"path": str(TANDON_DATA_LOWER),
                                 "sha256": base["sha256_file"]},
        "catalyst_public_json": {"path": str(CATALYST_C1_D8),
                                 "sha256": sha256_file(CATALYST_C1_D8)},
        "seed_d8": {"path": str(SEED_D8),
                    "sha256": sha256_file(SEED_D8)},
    }
    report["baseR5"] = {
        "letter_cards": {k: len(v) for k, v in base["named"].items()},
        "fibre_definition": {"0": "B=tB5", "1": "H=tPH5",
                             "2": "A u N = tXV5 u tX05",
                             "3": "D=tXH5", "4": "V=tPV5"},
        "fibre_counts": base["counts"],
        "total": base["total"],
        "unused_letter_O_size": len(base["named"]["O"]),
    }
    base_pts = [(t, v) for t in range(5) for v in fibres[t]]
    ok_base, bad_base = check_independent_c5_c7k(base_pts, 5)
    report["baseR5"]["independent_in_C5_x_C7_5"] = ok_base
    report["baseR5"]["first_conflict"] = bad_base
    report["baseR5"]["pairs_checked"] = len(base_pts) * (len(base_pts) - 1) // 2

    # --- 4. public catalyst -------------------------------------------------
    cat_doc, catalyst = load_catalyst_json(CATALYST_C1_D8)
    ok_cat, bad_cat = check_independent_c5_c7k(catalyst, 3)
    counts = [sum(1 for h, _ in catalyst if h == t) for t in range(5)]
    report["catalyst"] = {
        "public_record_id": cat_doc.get("record_id"),
        "target_graph": cat_doc.get("target_graph"),
        "catalyst_graph": cat_doc.get("catalyst_graph"),
        "size": len(catalyst),
        "h_counts": counts,
        "h_counts_match_public": counts == cat_doc.get("h_counts") == [28, 5, 10, 22, 5],
        "independent_in_C5_x_C7_3": ok_cat,
        "first_conflict": bad_cat,
        "points_checked": len(catalyst),
    }
    # Normalized local copy of the catalyst (deterministic, sorted).
    local_cat = {
        "catalyst_id": "stage21c1-c5-c7d3-M70",
        "kind": "catalyst_c5_x_c7k",
        "k": 3,
        "size": len(catalyst),
        "vertices": [[h, list(u)] for h, u in catalyst],
        "source": {
            "public_path": str(CATALYST_C1_D8),
            "public_sha256": sha256_file(CATALYST_C1_D8),
            "record_id": cat_doc.get("record_id"),
            "extraction": "vertices field, normalized/sorted; coordinates unchanged",
        },
    }
    local_cat_path = out_dir / "catalyst_c5_c7d3_M70.json"
    with open(local_cat_path, "w", encoding="utf-8") as fh:
        json.dump(local_cat, fh, separators=(",", ":"))
        fh.write("\n")
    report["catalyst"]["normalized_local_path"] = str(local_cat_path)
    report["catalyst"]["normalized_local_sha256"] = sha256_file(local_cat_path)

    # --- 5. exact lift ------------------------------------------------------
    tau = make_tau_multiplier(2)  # tau(h)=2h mod 5
    lemma = check_lift_block_lemma(catalyst, 3, fibres, tau)
    report["lift_block_lemma"] = lemma
    t0 = time.time()
    lifted = lift_catalyst(catalyst, fibres, tau, base_dim=5)
    t_lift = time.time() - t0
    points = lifted["points"]
    d = lifted["dim"]
    formula = (
        f"{counts[0]}*{len(fibres[0])} + {counts[1]}*{len(fibres[2])} + "
        f"{counts[2]}*{len(fibres[4])} + {counts[3]}*{len(fibres[1])} + "
        f"{counts[4]}*{len(fibres[3])} = "
        f"{counts[0]*len(fibres[0])} + {counts[1]*len(fibres[2])} + "
        f"{counts[2]*len(fibres[4])} + {counts[3]*len(fibres[1])} + "
        f"{counts[4]*len(fibres[3])} = {lifted['weighted_size']}"
    )
    report["lift"] = {
        "tau": "tau(h)=2h mod 5",
        "tau_map": {str(k): v for k, v in tau.items()},
        "coordinate_rule": "catalyst point (h,u in C7^3) and base v in F(2h mod 5) give lifted point (u0,u1,u2,v0,v1,v2,v3,v4) in Z7^8",
        "formula": formula,
        "size": lifted["size"],
        "weighted_size": lifted["weighted_size"],
        "duplicates": lifted["duplicates"],
        "dim": d,
        "lift_seconds": t_lift,
    }

    # --- 6. compare with seed ----------------------------------------------
    seed = parse_seed_coordinates(SEED_D8)
    set_lift = set(points)
    set_seed = set(seed)
    inter = set_lift & set_seed
    only_lift = set_lift - set_seed
    only_seed = set_seed - set_lift
    seed_canon_sha = canonical_points_sha256(seed, 8)
    lift_canon_sha = canonical_points_sha256(points, 8)
    report["seed_comparison"] = {
        "seed_size": len(seed),
        "seed_unique": len(set_seed),
        "reconstructed_size": len(points),
        "reconstructed_unique": len(set_lift),
        "exact_set_equality": set_lift == set_seed,
        "intersection_size": len(inter),
        "only_reconstructed": len(only_lift),
        "only_seed": len(only_seed),
        "seed_canonical_sha256": seed_canon_sha,
        "reconstructed_canonical_sha256": lift_canon_sha,
        "canonical_hashes_equal": seed_canon_sha == lift_canon_sha,
        "coordinate_order_note": "seed coordinates are used verbatim in first 3 catalyst coords + last 5 base coords; exact equality (not only isometry)",
    }

    # --- 7. exact two-method verification ---------------------------------
    t0 = time.time()
    verification = verify_two_methods(points, 8, run_bitset=True,
                                      run_chebyshev=True, chunk=512)
    verification["total_elapsed_s"] = time.time() - t0
    report["verification"] = verification

    # --- 8. baseline + witness JSON ----------------------------------------
    gap = baseline_gap_exact(len(points), 8)
    report["baseline"] = {
        "baseline_exact": "32588407547461085/10^16 = 3.2588407547461085",
        "dimension": 8,
        "size": len(points),
        "rate_float_context_only": len(points) ** (1.0 / 8),
        "exact_integer_check_beats_baseline": beats_baseline_exact(len(points), 8),
        "threshold_M_to_beat_baseline_in_d8": 12721,
        "gap_to_threshold": 12721 - len(points),
        "exact_integer_comparison": gap,
    }

    witness_path = out_dir / "lq-p3-w10-discrete_z7-d8-M12143-v1.json"
    wmeta = write_witness_json(
        witness_path,
        "lq-p3-w10-discrete_z7-d8-M12143-v1",
        8,
        points,
        source={
            "pod": "pod3_blowup",
            "agent": "lq-p3-w10",
            "method": "Stage21C1 zero-split baseR5 heterogeneous C5-catalytic lift, reconstructed deterministically from public ShannonC7/TandonDataLower.lean + public Stage21C1 70-vertex catalyst",
            "tau": "2*h mod 5",
            "base_source": str(TANDON_DATA_LOWER),
            "base_source_sha256": base["sha256_file"],
            "catalyst_source": str(CATALYST_C1_D8),
            "catalyst_source_sha256": sha256_file(CATALYST_C1_D8),
            "seed_compared": str(SEED_D8),
            "seed_sha256": sha256_file(SEED_D8),
        },
        notes=(
            "Reconstruction of the campaign seed d=8 M=12143. Exact set equality "
            "with seeds/d8_M12143.txt (intersection 12143/12143). Independence "
            "verified by big-integer closed-neighbour bitset and direct cyclic "
            "Chebyshev all-pairs check. Does NOT beat the certified baseline: "
            "12143 < 12721 threshold."
        ),
    )
    # Re-read the written witness and independently check its format fields.
    with open(witness_path, "r", encoding="utf-8") as fh:
        wdoc = json.load(fh)
    wpts = [tuple(int(x) for x in p) for p in wdoc["points"]]
    report["witness_output"] = {
        **wmeta,
        "witness_id": wdoc["witness_id"],
        "kind": wdoc["kind"],
        "claimed_M_equals_len": wdoc["claimed_M"] == len(wpts) == 12143,
        "all_coords_0_to_6": all(0 <= x <= 6 for p in wpts for x in p),
        "reloaded_set_equals_lift": set(wpts) == set_lift,
        "beats_baseline": beats_baseline_exact(len(wpts), 8),
    }

    report["elapsed_total_s"] = time.time() - t_start
    report["all_exact_checks_passed"] = bool(
        ok_base and ok_cat and lemma["ok"] and set_lift == set_seed
        and verification["all_ok"] and report["witness_output"]["reloaded_set_equals_lift"]
        and not report["baseline"]["exact_integer_check_beats_baseline"]
    )
    report_path = out_dir / "reconstruction_report.json"
    with open(report_path, "w", encoding="utf-8") as fh:
        json.dump(report, fh, indent=1, sort_keys=True)
        fh.write("\n")
    print(json.dumps({
        "status": "ok" if report["all_exact_checks_passed"] else "FAILED",
        "reconstruction_size": len(points),
        "seed_size": len(seed),
        "exact_set_equality": set_lift == set_seed,
        "intersection": len(inter),
        "canonical_sha256": lift_canon_sha,
        "seed_canonical_sha256": seed_canon_sha,
        "witness_sha256": wmeta["sha256"],
        "method_i_ok": verification["method_i_bitset"]["ok"],
        "method_i_elapsed_s": verification["method_i_bitset"]["elapsed_s"],
        "method_ii_ok": verification["method_ii_chebyshev"]["ok"],
        "method_ii_elapsed_s": verification["method_ii_chebyshev"]["elapsed_s"],
        "beats_baseline": report["baseline"]["exact_integer_check_beats_baseline"],
        "report": str(report_path),
    }, indent=2))


if __name__ == "__main__":
    main()
