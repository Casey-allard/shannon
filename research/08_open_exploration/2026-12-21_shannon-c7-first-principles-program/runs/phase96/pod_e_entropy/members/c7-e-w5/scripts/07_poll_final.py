#!/usr/bin/env python3
"""Phase 96 c7-e-w5 final peer poll (read-only snapshot + candidate claims)."""
from __future__ import annotations

import json
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
MEMBERS = ROOT.parent
OUT = ROOT / "outputs"


def load(rel):
    p = MEMBERS / rel
    try:
        return json.loads(p.read_text())
    except Exception:
        return None


def main():
    files = []
    for who in ("c7-e-w1", "c7-e-w2", "c7-e-w3", "c7-pod-e"):
        d = MEMBERS / who
        if not d.exists():
            continue
        for p in sorted(d.rglob("*")):
            if not p.is_file() or "_dcache" in p.parts or p.suffix == ".npz":
                continue
            st = p.stat()
            files.append({"who": who, "file": str(p.relative_to(MEMBERS)),
                          "size": st.st_size,
                          "mtime_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ",
                                                     time.gmtime(st.st_mtime))})
    w1n = load("c7-e-w1/outputs/02_nested_coord.json") or {}
    w1c = load("c7-e-w1/outputs/05_nested_closure.json") or {}
    w1sa = load("c7-e-w1/outputs/03_sa_ils.json") or {}
    w1rel = load("c7-e-w1/outputs/04_exact_relaxed.json") or {}
    w2p = load("c7-e-w2/outputs/03_nested_predict.json") or {}
    w2b = load("c7-e-w2/outputs/04_bounds.json") or {}
    w3r = load("c7-e-w3/outputs/03_rank1_analysis.json") or {}

    closure = w1c.get("closure", [])
    closure_improved = w1c.get("improved", [])
    closure69_72 = [x for x in closure if x.get("n") in (69, 72, 75)]
    my_nested = json.loads((OUT / "ptc_phase96_nested_audit.json").read_text())
    own_by_n = {}
    for c in my_nested["candidates"]:
        n = int(c["n"])
        own_by_n.setdefault(n, []).append(
            {"Rphi": c["R_phi_decimal"], "delta_vs_current": c["delta_vs_Phase95_record"]})
    nested_claim = []
    for e in w1n.get("improvements", []):
        nested_claim.append({"n": e["n"], "A": e["A"], "B_tag": e["B_tag"],
                             "B_j": e["B_j"], "Rphi_pred": e["Rphi_pred"],
                             "pnz": e["pnz"], "improves": e["improves"]})
    out = {
        "label": "ptc_phase96_peer_poll_final",
        "generated_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "n_peer_files": len(files),
        "peer_files": files,
        "w1": {
            "exact_small": "rank1 exhaustive for n3,n6,n9,n12,n15; "
                           "no rank1 optimum beats Phase95 records",
            "nested_coord_improvements": nested_claim,
            "nested_closure": {
                "n_improved": len(closure_improved),
                "n_closure_rows": len(closure),
                "exact_replay": "all errors: float+Decimal TypeError; "
                                "closure claims are floating only",
                "note": "recursive-F2 closure produces additional/lower "
                        "candidates beyond the 9 audited one-step nested "
                        "records (e.g. n66 comp f2 n21 B=45 j13 R=2.9924254); "
                        "NOT audited here",
                "examples": closure69_72,
            },
            "sa_ils": "no improvement beyond rank1/one-step nested",
            "exact_relaxed": "S_max == pnz_best for all B (n3..n15); "
                             "rank>=2/multi-column gain bounded by pnz",
        },
        "w2": {
            "nested_predict_best": w2p.get("best_improving_by_len"),
            "max_abs_diff_vs_w1": w2p.get("max_abs_diff_vs_w1"),
            "bounds": "rank2+ excluded vs coordinate for all B except "
                      "(A=n12,B=n21) where bound still above coord; "
                      "no multi-column U beats Phase95 record found",
        },
        "w3": {
            "rank1_pairs": len(w3r.get("pairs", [])) if isinstance(
                w3r.get("pairs"), list) else str(type(w3r.get("pairs"))),
            "rank1_verdict": "all pairs beats_coord False, beats_record False "
                             "(from 03_rank1_analysis.log)",
            "f2_multi_column_exact": "hitting-A formula cases pass; non-hitting "
                                     "A pB formula fails as expected; "
                                     "tiny 4e-119 diffs are precision noise",
            "nested_verify": "05_nested_verify.log shows Rphi/pnz match w5, "
                             "but its own R_full/C_full comparisons fail vs "
                             "w5 Phase95 audit and then materialize_D crashes; "
                             "Rphi candidate claims unaffected",
        },
        "own_audited_nested_by_n": own_by_n,
        "additional_peer_candidates_beyond_own_audit": [
            "w1 05_nested_closure recursive F2 closure (floating only; exact "
            "replay errored). Pod-e finalize instruction: keep nested audit "
            "PASS134/134; report these as pending/unverified."],
    }
    (OUT / "ptc_phase96_peer_poll_final.json").write_text(json.dumps(out, indent=1))
    print("wrote ptc_phase96_peer_poll_final.json files=", len(files))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
