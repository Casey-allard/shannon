#!/usr/bin/env python3
"""Fast materialization/verification of the d=9 Gao product d4 x d5 (M=39644),
using exact numpy dilation for cross-independence block checks, plus final
summary json combining d8 and d9 Gao products.

Run (pinned):
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error materialize_d9_fast.py
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

import z7lib
import build_gao_products as B

AGENT_DIR = Path(__file__).resolve().parent


def cross_indep_fast(A, Bp, d):
    shape = (7,) * d
    grid = np.zeros(shape, dtype=np.int32)
    for a in A:
        grid[tuple(a)] = 1
    dil = z7lib.box_sum(grid, d) > 0
    flat = dil.reshape(-1)
    for b in Bp:
        if flat[np.ravel_multi_index(tuple(b), shape)]:
            return False
    return True


def main():
    I4 = z7lib.load_points(AGENT_DIR / "d4_M108_seed.txt", 4)
    pairs4, _, _ = z7lib.private_pairs(I4, 4)
    I5 = z7lib.load_points(AGENT_DIR / "d5_M367_seed.txt", 5)
    pairs5, _, _ = z7lib.private_pairs(I5, 5)
    d5s = json.loads((AGENT_DIR / "d5_gadget_search_results.json").read_text())
    # w07-style d5 gadget: state [1,0,0,1,1,0,1], translate [0,0,0,6,0]
    target = [1, 0, 0, 1, 1, 0, 1]
    rec5 = None
    for r in d5s["records"]:
        if r["state"] == target and r["t"] == 4 and r["best_profile"][2] == 367 \
                and r["best_translate"] == [0, 0, 0, 6, 0]:
            rec5 = r
            break
    assert rec5 is not None
    # d4 gadget matching d8 left gadget
    rec4 = {"state": [0, 1, 0, 0, 0, 1], "best_translate": [0, 0, 1, 0], "t": 2,
            "best_profile": [108, 2, 108, 102, 2, 4]}
    g4 = B.build_gadget(I4, pairs4, 4, rec4["state"], rec4["best_translate"])
    g5 = B.build_gadget(I5, pairs5, 5, rec5["state"], rec5["best_translate"])
    print("g4 profile", g4["profile"], "g5 profile", g5["profile"])

    blocks = B.gao_blocks(g4, g5)
    factor_ok = {name: bool(z7lib.independent_direct(A)[0] and z7lib.independent_direct(C)[0])
                 for name, A, C in blocks}
    pc = []
    for i in range(len(blocks)):
        for j in range(i + 1, len(blocks)):
            ni, Ai, Ci = blocks[i]
            nj, Aj, Cj = blocks[j]
            ok1 = cross_indep_fast(Ai, Aj, 4)
            ok2 = cross_indep_fast(Ci, Cj, 5)
            pc.append({"block1": ni, "block2": nj, "separated_in_first": ok1,
                       "separated_in_second": ok2, "ok": bool(ok1 or ok2)})
    ok9 = all(factor_ok.values()) and all(p["ok"] for p in pc)
    print("factor_ok", factor_ok)
    print("failed pairs", [p for p in pc if not p["ok"]])
    assert ok9, "block checks failed"

    pts = B.materialize(blocks)
    assert len(pts) == 39644 and len(set(pts)) == 39644, (len(pts), len(set(pts)))
    w9 = AGENT_DIR / "witness_d9_M39644_gao_d4xd5.json"
    sha9 = z7lib.write_witness(
        w9, "qd-p3-w22-gao-d4xd5-d9-M39644-v1", 9, pts,
        source={"pod": "pod3_lower_bound", "agent": "qd-p3-w22",
                "method": "Gao binary product of d=4 M=108 gadget (t=2, s=108) and d=5 M=367 gadget (t=4, s=367) in Z7^9"},
        notes="Best constructed d=9 witness from the d4 x d5 Gao product family; beats pure Cartesian 108*367=39636 by +8; below baseline beat threshold 41455.",
        representation="materialized_gao_product_blocks",
    )
    gen9 = {
        "witness_id": "qd-p3-w22-gao-d4xd5-d9-M39644-v1",
        "kind": "gao_product_compact_generator", "d": 9, "claimed_M": 39644,
        "witness_sha256": sha9,
        "left_profile": g4["profile"], "right_profile": g5["profile"],
        "left_state": g4["state"], "right_state": g5["state"],
        "left_translate": rec4["best_translate"], "right_translate": rec5["best_translate"],
        "left_checks": g4["checks"], "right_checks": g5["checks"],
        "blocks": [{"name": n, "first_size": len(A), "second_size": len(C), "size": len(A) * len(C)}
                   for n, A, C in blocks],
        "factor_ok": factor_ok, "block_pair_checks": pc, "all_block_checks_ok": ok9,
        "materialized_size": len(pts), "materialized_unique": len(set(pts)),
        "baseline_relation": z7lib.baseline_relation(39644, 9),
    }
    (AGENT_DIR / "gao_d9_generator.json").write_text(json.dumps(gen9, indent=1) + "\n")
    print("wrote", w9.name, sha9)

    # combine results summary
    gen8 = json.loads((AGENT_DIR / "gao_d8_generator.json").read_text())
    results = {
        "seed_files": {"d4": "d4_M108_seed.txt", "d5": "d5_M367_seed.txt"},
        "seed_sha256": {"d4": z7lib.sha256_file(AGENT_DIR / "d4_M108_seed.txt"),
                        "d5": z7lib.sha256_file(AGENT_DIR / "d5_M367_seed.txt")},
        "gao_best_from_scanned_profiles": {
            "d8_d4xd4": {"M": 11668, "left_t": 2, "right_t": 2,
                         "left_profile": [108, 2, 108, 102, 4, 2],
                         "right_profile": [108, 2, 108, 102, 4, 2]},
            "d9_d4xd5": {"M": 39644, "left_t": 2, "right_t": 4,
                         "left_profile": [108, 2, 108, 102, 4, 2],
                         "right_profile": [367, 4, 367, 349, 10, 8]},
            "d10_d5xd5": {"M": 134705, "left_t": 4, "right_t": 4},
        },
        "d8": {
            "witness_file": "witness_d8_M11668_gao_d4xd4.json",
            "witness_sha256": gen8["witness_sha256"], "M": 11668, "d": 8,
            "pure_product_108_sq": 11664, "gain_over_pure": 4,
            "left_profile": gen8["left_profile"], "right_profile": gen8["right_profile"],
            "left_state": gen8["left_state"], "right_state": gen8["right_state"],
            "left_translate": gen8["left_translate"], "right_translate": gen8["right_translate"],
            "all_block_checks_ok": gen8["all_block_checks_ok"],
            "baseline_relation": z7lib.baseline_relation(11668, 8),
            "d8_prior_seed_M": 12143,
            "d8_threshold_to_beat_baseline": z7lib.baseline_relation(12143, 8)["minimal_M_to_beat"],
        },
        "d9": {
            "witness_file": w9.name, "witness_sha256": sha9, "M": 39644, "d": 9,
            "pure_product_108_times_367": 39636, "gain_over_pure": 8,
            "left_profile": g4["profile"], "right_profile": g5["profile"],
            "left_state": g4["state"], "right_state": g5["state"],
            "left_translate": rec4["best_translate"], "right_translate": rec5["best_translate"],
            "all_block_checks_ok": ok9,
            "baseline_relation": z7lib.baseline_relation(39644, 9),
            "d9_threshold_to_beat_baseline": z7lib.baseline_relation(39644, 9)["minimal_M_to_beat"],
        },
    }
    (AGENT_DIR / "gao_products_results.json").write_text(json.dumps(results, indent=1) + "\n")
    print("wrote gao_products_results.json")


if __name__ == "__main__":
    main()
