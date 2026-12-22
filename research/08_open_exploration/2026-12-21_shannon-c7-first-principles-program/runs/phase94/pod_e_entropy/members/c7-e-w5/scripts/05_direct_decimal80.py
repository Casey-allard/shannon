#!/usr/bin/env python3
"""Phase 94 c7-e-w5: direct Decimal80 trie over the full D30 (362,887 rows),
independent of additivity, compared with additive Decimal180 factors.

Also computes the per-level concat check at Decimal80 and the Direct
Decimal80 positivity of R_phi/R2.  Writes
outputs/ptc_phase94_direct_decimal80.json.
"""
from __future__ import annotations

import json
import sys
import time
from decimal import Decimal, getcontext
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs"
sys.path.insert(0, str(HERE))
import audit_lib as L  # noqa: E402
import p94_lib as P94  # noqa: E402

CHECKS = []
DEC_KEYS = ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full")
ADD_KEYS = ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target")
T0 = time.time()


def chk(name, ok, detail=""):
    CHECKS.append({"check": name, "pass": bool(ok), "detail": str(detail)[:700]})
    print(("PASS " if ok else "FAIL ") + name
          + ((" | " + str(detail)[:300]) if detail else ""), flush=True)


def fmt(d):
    return L.dec_to_str(d)


def main():
    getcontext().prec = 220
    print("=" * 100)
    print("Phase 94 c7-e-w5 direct Decimal80 trie over full D30")
    print(f"started {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())}", flush=True)
    print("=" * 100, flush=True)
    t0 = time.time()
    D21 = L.build_D_mitm(P94.K21_ROWS, split_left=10)
    D9 = L.build_D_mitm(P94.K9_KORDER_ROWS, split_left=4)
    Dp = np.empty((len(D21) * len(D9), 30), dtype=np.int8)
    Dp[:, :21] = np.repeat(D21, len(D9), axis=0)
    Dp[:, 21:] = np.tile(D9, (len(D21), 1))
    print(f"D30 rows={len(Dp)} built in {time.time()-t0:.2f}s", flush=True)

    t0 = time.time()
    td80 = L.trie_decimal(Dp, prec=80, want_levels=True)
    print(f"direct Decimal80 trie wall {time.time()-t0:.1f}s", flush=True)
    d80 = {k: (fmt(v) if isinstance(v, Decimal) else v)
           for k, v in td80.items() if k != "levels"}

    # additive Decimal180 prediction from audited factor tries
    td21 = L.trie_decimal(D21, prec=180, want_levels=True)
    td9 = L.trie_decimal(D9, prec=180, want_levels=True)
    pred = {k: td21[k] + td9[k] for k in ADD_KEYS}
    pred["Z"] = td21["Z"] * td9["Z"]
    pred["C_full"] = td21["C_full"] * td9["C_full"]
    pred["H"] = td21["H"] + td9["H"]
    pred["lnZ"] = pred["Z"].ln()

    res80 = {}
    maxres = Decimal(0)
    for k in ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full", "H"):
        if k in d80 and k in pred:
            r = abs(Decimal(d80[k]) - pred[k])
            res80[k] = fmt(r)
            if r > maxres:
                maxres = r
    print(f"direct Decimal80 vs additive Decimal180: max abs residual = {fmt(maxres)}",
          flush=True)
    for k, r in res80.items():
        chk(f"n30_direct_decimal80_matches_additive_{k}",
            Decimal(r) < Decimal("1e-55"), f"|residual|={r[:55]}")
    chk("n30_direct_decimal80_Rphi_positive", td80["R_phi"] > 0,
        fmt(td80["R_phi"])[:70])
    chk("n30_direct_decimal80_R2_positive", td80["R2"] > 0,
        fmt(td80["R2"])[:70])
    chk("n30_direct_decimal80_Rphi_matches_record_prefix",
        d80["R_phi"].startswith(P94.CLAIMS["R_phi_prefix"][:70]),
        d80["R_phi"][:100])

    td21_80 = L.trie_decimal(D21, prec=80, want_levels=True)
    td9_80 = L.trie_decimal(D9, prec=80, want_levels=True)
    lvl_res = {}
    for key in ("EP", "EL", "EC", "EH"):
        concat = list(td21_80["levels"][key]) + list(td9_80["levels"][key])
        prod = list(td80["levels"][key])
        mr = max(abs(a - b) for a, b in zip(concat, prod))
        lvl_res[key] = fmt(mr)
        chk(f"n30_direct_decimal80_levels_{key}_concat_factors",
            mr < Decimal("1e-60"), f"max|residual|={fmt(mr)[:55]}")
    print("level-concat max residuals:", lvl_res, flush=True)

    fail = [c for c in CHECKS if not c["pass"]]
    out = {
        "label": "ptc_phase94_direct_decimal80",
        "generated_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "wall_seconds": round(time.time() - T0, 1),
        "verdict": "PASS" if not fail else "FAIL",
        "checks_total": len(CHECKS),
        "checks_passed": len(CHECKS) - len(fail),
        "checks_failed": len(fail),
        "checks": CHECKS,
        "D_size": int(len(Dp)),
        "direct_decimal80": d80,
        "additive_decimal180": {k: fmt(pred[k]) for k in DEC_KEYS if k in pred},
        "direct_decimal80_vs_additive_residuals": res80,
        "direct_decimal80_max_residual": fmt(maxres),
        "level_concat_residuals": lvl_res,
    }
    (OUT / "ptc_phase94_direct_decimal80.json").write_text(
        json.dumps(L.strip_private(out), indent=1))
    print("\n" + "=" * 100)
    print(f"DIRECT DECIMAL80 AUDIT: {out['verdict']} checks "
          f"{out['checks_passed']}/{out['checks_total']} wall={out['wall_seconds']}s")
    print("Rphi =", d80["R_phi"])
    print("R2   =", d80["R2"])
    print("=" * 100)
    return 0 if not fail else 1


if __name__ == "__main__":
    sys.exit(main())
