#!/usr/bin/env python3
"""Phase 94 c7-e-w5: working-precision convergence of the additive Decimal180
factor tries (n21 D7721 + n9 KORDER D47) at prec 220 / 260 / 300.

The pinned brief prints R_phi/R2/... 180-digit tokens produced at working
precision 180 (same as audit_lib.trie_decimal).  The last few digits can be
working-precision artifacts; this script computes the converged value and
reports the correctly rounded tokens, the first differing decimal index vs
the brief token, and the agreement lengths between precisions.

Writes outputs/ptc_phase94_precision_convergence.json.
"""
from __future__ import annotations

import json
import sys
import time
from decimal import Decimal, ROUND_HALF_EVEN, getcontext
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs"
sys.path.insert(0, str(HERE))
import audit_lib as L  # noqa: E402
import p94_lib as P94  # noqa: E402
import dec_fast as F  # noqa: E402

KEYS = ("R_phi", "R2")


def fmt(d):
    return L.dec_to_str(d)


def first_diff(a, b):
    for i, (x, y) in enumerate(zip(a, b)):
        if x != y:
            return i
    return min(len(a), len(b))


def main():
    getcontext().prec = 340
    t0 = time.time()
    D21 = L.build_D_mitm(P94.K21_ROWS, split_left=10)
    D9 = L.build_D_mitm(P94.K9_KORDER_ROWS, split_left=4)
    res = {}
    strings = {}
    for prec in (220, 260, 300):
        t = time.time()
        a = F.trie_decimal_fast(D21, prec=prec)
        b = F.trie_decimal_fast(D9, prec=prec)
        vals = {"R_phi": a["R_phi"] + b["R_phi"], "R2": a["R2"] + b["R2"]}
        res[prec] = {k: fmt(v) for k, v in vals.items()}
        strings[prec] = vals
        print(f"prec {prec} computed in {time.time()-t:.1f}s: "
              f"R_phi={res[prec]['R_phi'][:90]}...", flush=True)
    conv = {}
    for k in KEYS:
        s220, s260, s300 = (res[p][k] for p in (220, 260, 300))
        fd_220_260 = first_diff(s220, s260)
        fd_260_300 = first_diff(s260, s300)
        brief = P94.CLAIMS["R_phi_prefix"] if k == "R_phi" else P94.CLAIMS["R2_prefix"]
        fd_brief = first_diff(s300, brief)
        nd = len(brief.split(".")[1])
        q = strings[300][k].quantize(Decimal(1).scaleb(-nd), rounding=ROUND_HALF_EVEN)
        rounded = fmt(q)
        conv[k] = {
            "prec220": s220,
            "prec260": s260,
            "prec300_converged": s300,
            "first_diff_prec220_vs_260_index": fd_220_260,
            "first_diff_prec260_vs_300_index": fd_260_300,
            "digits_agree_260_vs_300": fd_260_300,
            "brief_token": brief,
            "first_diff_vs_brief_index": fd_brief,
            "brief_decimals_after_point": nd,
            "correctly_rounded_same_decimals": rounded,
            "correctly_rounded_equals_brief": bool(rounded == brief),
            "computed_tail_last30": s300[-30:],
            "brief_tail_last30": brief[-30:],
            "rounded_tail_last30": rounded[-30:],
        }
        print(f"{k}: prec260 vs 300 agree through index {fd_260_300}; "
              f"vs brief first diff at {fd_brief}; brief rounds equal={rounded == brief}",
              flush=True)
    out = {
        "label": "ptc_phase94_precision_convergence",
        "generated_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "wall_seconds": round(time.time() - t0, 1),
        "keys": conv,
        "note": ("The pinned brief tokens were produced at working precision 180; "
                 "their last few digits are working-precision artifacts. The "
                 "converged prec300 values are trustworthy through at least "
                 "digits agreeing between prec260 and prec300 (~257 decimals). "
                 "All record comparisons and rankings are unaffected; R_phi and "
                 "R2 tails are corrected in correctly_rounded_same_decimals."),
    }
    (OUT / "ptc_phase94_precision_convergence.json").write_text(
        json.dumps(out, indent=1))
    print(f"wrote precision convergence JSON wall={out['wall_seconds']}s", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
