#!/usr/bin/env python3
"""c7-e-w5 Phase 77: independent DP weight-histogram + high-precision checks
for the priority new-best peer candidates (w1 D7015 and D7721 discoveries).

For each priority candidate (already structurally audited in
ptc_phase77_candidate_audits.json):
  * independent full-syndrome dense DP weight histogram over F_7^7, compared
    to the MITM histogram;
  * for the lowest-R_phi candidate: extra MITM splits (8, 13, 14),
    box/syndrome validity, and a Decimal100 trie rendering.

Writes outputs/ptc_phase77_dp_check.json.
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(HERE))
import audit_lib as al  # noqa: E402

PRIORITY = ["61df7b3f3aced81b", "53a1c26914e6c241", "41930af5d4ce42b3", "84a780b175796561"]
KEYS100 = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full"]


def main():
    t0 = time.time()
    aud = json.loads((OUT / "ptc_phase77_candidate_audits.json").read_text())
    by = {r["sha16"]: r for r in aud["results"]}
    rep = {
        "auditor": "c7-e-w5 (p77-w5)", "phase": 77,
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "priority_shas": PRIORITY, "results": {},
    }
    for sha in PRIORITY:
        if sha not in by:
            print("MISSING priority sha in candidate audits:", sha, flush=True)
            rep["results"][sha] = {"error": "missing from candidate audits"}
            continue
        a = by[sha]["audit"]
        K = a["K_rref"]
        t = time.time()
        dp = al.weight_hist_dp_dense(K)
        hist_mitm = {str(k): int(v) for k, v in a["D_weight_histogram"].items()}
        dp_s = {str(k): int(v) for k, v in dp.items()}
        rec = {
            "sha16": sha, "n": a["n"], "rank": a["rank"], "pivots": a["pivots"],
            "D": a["D"], "D_dp_size": int(sum(dp.values())),
            "D_dp_size_matches_mitm": bool(sum(dp.values()) == a["D"]),
            "D_dp_histogram_matches_mitm": bool(dp_s == hist_mitm),
            "D_weight_histogram_dp": dp_s,
            "D_weight_histogram_mitm": hist_mitm,
            "wall_seconds": round(time.time() - t, 3),
        }
        print(f"{sha}: D={a['D']} DP_size={rec['D_dp_size']} "
              f"hist_match={rec['D_dp_histogram_matches_mitm']} wall={rec['wall_seconds']}s",
              flush=True)
        if sha == PRIORITY[0]:
            t2 = time.time()
            extra = {}
            D10 = None
            for sp in (8, 13, 14):
                Dsp = al.build_D_mitm(K, split_left=sp)
                extra[str(sp)] = {"size": int(len(Dsp))}
                if D10 is None:
                    D10 = al.build_D_mitm(K, split_left=10)
                extra[str(sp)]["equal_lex_to_split10"] = bool(al.D_sets_equal_lex(D10, Dsp))
            rec["extra_mitm_splits"] = extra
            rec["extra_mitm_all_equal_lex"] = bool(all(v["equal_lex_to_split10"] for v in extra.values()))
            rec["D_validity_split10"] = al.D_valid(K, D10)
            td100 = al.trie_decimal(D10, prec=100)
            rec["decimal100"] = {k: al.dec_to_str(td100[k]) for k in KEYS100}
            rec["extra_wall_seconds"] = round(time.time() - t2, 3)
            print(f"  extra splits {extra} all_equal={rec['extra_mitm_all_equal_lex']}", flush=True)
            print(f"  decimal100 R_phi={rec['decimal100']['R_phi']}", flush=True)
            print(f"  decimal100 R2={rec['decimal100']['R2']}", flush=True)
            print(f"  decimal100 R_J={rec['decimal100']['R_J']}", flush=True)
            print(f"  decimal100 R_full={rec['decimal100']['R_full']}", flush=True)
        rep["results"][sha] = rec
    rep["wall_seconds"] = round(time.time() - t0, 3)
    outp = OUT / "ptc_phase77_dp_check.json"
    outp.write_text(json.dumps(rep, indent=1))
    print("wrote", outp, "wall", rep["wall_seconds"], "s", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
