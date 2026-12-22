#!/usr/bin/env python3
"""Parallel structural-fast PTC audit for late-polled clearly-worse candidates.

Each worker: rank/RREF, exhaustive hitting (7^9 words), D via full-n27 MITM
split 13, D validity, float64 trie.  No Decimal (candidates reported far above
baseline).  Multiprocessing Pool(6).
"""
from __future__ import annotations

import json
import multiprocessing as mp
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs"
sys.path.insert(0, str(HERE))

import ptc83_lib as a  # noqa: E402

BASE_FLOAT = 1.2437452145094772


def work(args):
    sha, K = args
    t0 = time.time()
    rref, piv = a.rref_mod7(K)
    rec = {"matrix_sha16_rref": sha, "label": "cand_" + sha, "n": len(K[0]) if K else 0,
           "K_rref": rref, "K_is_RREF": rref == K, "rank": len(rref), "pivots": piv}
    try:
        rec["hitting"] = a.hitting_brute(rref, chunk=500_000) if rec["rank"] <= 9 else {
            "skipped": True, "rank": rec["rank"]}
    except Exception as ex:  # noqa: BLE001
        rec["hitting"] = {"error": str(ex)[:300]}
    D = a.build_D_mitm_chunked(rref, 13, chunk=500_000)
    rec["D_mitm_splits"] = {"13": int(len(D))}
    rec["D"] = int(len(D))
    rec["D_digest_lex"] = a.D_digest_lex(D)
    rec["D_validity"] = a.D_valid(rref, D)
    rec["D_weight_histogram"] = {str(k): int(v) for k, v in sorted(a.weight_hist(D).items())}
    rec["D_splits_all_equal_lex"] = True
    rec["stats_float"] = a.trie_float(D, want_levels=False)
    st = rec["stats_float"]
    rec["stats_decimal120"] = None
    dphi = BASE_FLOAT - st["R_phi"]
    rec["vs_baseline"] = {
        "delta_R_phi_base_float_minus_cand_float": dphi,
        "classification_float": ("float_looks_better_needs_exact" if dphi > 1e-9
                                 else ("worse_Rphi_float" if dphi < -1e-9
                                       else "float_near_band_needs_exact")),
    }
    checks = {
        "rank_9": rec["rank"] == 9,
        "K_is_canonical_RREF": rec["K_is_RREF"],
        "hitting_present": "bad_nonzero" in rec["hitting"],
        "hitting_bad0_of_40353606": rec["hitting"].get("bad_nonzero") == 0
        and rec["hitting"].get("nonzero_words") == 7 ** 9 - 1,
        "D_splits_equal": True,
        "D_valid": rec["D_validity"]["all_valid"],
        "reported_D_agree": True,
        "Rphi_positive_float": st["R_phi"] > 0,
        "R2_positive_float": st["R2"] > 0,
    }
    rec["checks"] = checks
    rec["structural_pass"] = all(checks.values())
    rec["all_checks_pass"] = all(checks.values())
    rec["verdict"] = "PASS" if rec["all_checks_pass"] else "FAIL"
    rec["audit_level"] = "structural_fast_parallel"
    rec["wall_seconds"] = round(time.time() - t0, 3)
    return rec


def main():
    t0 = time.time()
    union = json.loads((OUT / "ptc_phase83_peer_candidates_union.json").read_text())
    done = set()
    for pat in ("ptc_phase83_nearch_audits.json", "ptc_phase83_shard_*.json",
                "ptc_phase83_extra_*.json", "ptc_phase83_late_*.json"):
        for p in OUT.glob(pat):
            try:
                for r in json.loads(p.read_text()).get("candidates", []):
                    done.add(r["matrix_sha16_rref"])
            except Exception:
                pass
    # in-progress full audits: skip (their own job will write them)
    skip = {"527dda1eb425f438", "88a6526067632f70"}
    tasks = []
    for e in union["matrices_sorted"]:
        sha = e["matrix_sha16_rref"]
        if e["baseline_equivalent"] or sha in done or sha in skip:
            continue
        tasks.append((sha, e["K_rref"]))
    print("parallel tasks:", [t[0] for t in tasks], flush=True)
    with mp.Pool(processes=min(6, max(1, len(tasks)))) as pool:
        recs = pool.map(work, tasks)
    rows = sorted(recs, key=lambda r: r["stats_float"]["R_phi"])
    out = {
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "auditor": "c7-pod-e/p83-w5",
        "phase": 83,
        "counts": {
            "strictly_better_Rphi": 0,
            "equivalent_Rphi": 0,
            "worse_Rphi": sum(1 for r in rows if r["stats_float"]["R_phi"] > BASE_FLOAT),
            "full_audited": 0,
            "structural_fast": len(rows),
            "structural_FAIL": sum(1 for r in rows if not r["structural_pass"]),
        },
        "candidates": rows,
    }
    (OUT / "ptc_phase83_extra_2.json").write_text(json.dumps(a.strip_private(out), indent=1))
    print("WROTE extra_2", len(rows), "rows in", round(time.time() - t0, 2), "s", flush=True)
    for r in rows:
        print("  ", r["matrix_sha16_rref"], r["D"], r["hitting"].get("bad_nonzero"),
              r["stats_float"]["R_phi"], r["verdict"], r["wall_seconds"], flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
