#!/usr/bin/env python3
"""Phase 93 c7-e-w5 supplementary high-precision Decimal check.

The main baseline audit (01_audit_baseline.py) reproduces the pinned
Phase-93 brief Decimal180 R_phi/R2 tokens and agrees with the factor
Decimal180 tries.  Since Decimal180 arithmetic kept at prec=180 rounds at
the last printed digit, we independently recompute the additive factor
tries at prec=240 (n18, n9) and also verify the exact tail against w3's
fresh Decimal220/280 tokens.

Reads nothing from peers for its own values; peer comparison is reported
separately as provenance only.
"""
from __future__ import annotations

import json
import sys
import time
from decimal import Decimal, getcontext
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs"
sys.path.insert(0, str(HERE))
import audit_lib as L  # noqa: E402
import p93_lib as P93  # noqa: E402
import numpy as np  # noqa: E402

PREC = 240
PREC_DIRECT = 200


def fmt(d):
    return format(d, "f")


def main():
    getcontext().prec = PREC + 20
    t0 = time.time()
    res = {"label": "ptc_phase93_highprec_check", "prec": PREC,
           "prec_direct": PREC_DIRECT,
           "generated_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}

    K18 = P93.K18_D2069_ROWS
    K9 = P93.K9_KORDER_ROWS
    D18 = L.build_D_mitm(np.array(K18, dtype=np.int64), split_left=9)
    D9 = L.build_D_mitm(np.array(K9, dtype=np.int64), split_left=4)
    td18 = L.trie_decimal(D18, prec=PREC)
    td9 = L.trie_decimal(D9, prec=PREC)
    add = {}
    for k in ("R_phi", "R2", "R_J", "R_full", "Ea", "target", "HminusL"):
        add[k] = fmt(td18[k] + td9[k])
    add["Z"] = fmt(td18["Z"] * td9["Z"])
    add["C_full"] = fmt(td18["C_full"] * td9["C_full"])
    res["factor_n18_decimal240"] = {k: fmt(td18[k]) for k in
                                    ("R_phi", "R2", "R_J", "R_full", "Ea",
                                     "target", "HminusL", "Z", "C_full")}
    res["factor_n9_decimal240"] = {k: fmt(td9[k]) for k in
                                   ("R_phi", "R2", "R_J", "R_full", "Ea",
                                    "target", "HminusL", "Z", "C_full")}
    res["additive_n27_decimal240"] = add
    print("additive n27 R_phi (240 significant digits):")
    print(add["R_phi"])
    print("additive n27 R2 (240 significant digits):")
    print(add["R2"])
    print(f"factor decks wall {time.time()-t0:.2f}s", flush=True)

    # full direct D27 = Cartesian product of independently built D18 x D9
    D27 = np.empty((len(D18) * len(D9), 27), dtype=np.int8)
    D27[:, :18] = np.repeat(D18, len(D9), axis=0)
    D27[:, 18:] = np.tile(D9, (len(D18), 1))
    res["D27_size"] = int(len(D27))
    res["D27_digest_lex"] = L.D_digest_lex(D27)
    t1 = time.time()
    td27 = L.trie_decimal(D27, prec=PREC_DIRECT)
    res["direct_D27_decimal200"] = {k: fmt(td27[k]) for k in
                                    ("R_phi", "R2", "R_J", "R_full", "Ea",
                                     "target", "HminusL", "Z", "C_full")}
    res["direct_decimal200_seconds"] = round(time.time() - t1, 2)
    print(f"direct D27 Decimal{PREC_DIRECT} trie wall {time.time()-t1:.2f}s:")
    print(res["direct_D27_decimal200"]["R_phi"], flush=True)

    # agreement between direct D27 Decimal200 and additive Decimal240
    diffs = {}
    for k in ("R_phi", "R2", "R_J", "R_full"):
        diffs[k] = abs(Decimal(res["direct_D27_decimal200"][k]) - Decimal(add[k]))
    res["direct200_vs_additive240_absdiff"] = {k: fmt(v) for k, v in diffs.items()}
    res["direct200_vs_additive240_all_lt_1e190"] = all(
        v < Decimal(10) ** -190 for v in diffs.values())

    # compare with phase-91 Decimal180 token (same as brief token)
    old = {
        "R_phi": "1.23911399087673914426274184135993288820436368936666614206829564647499359169266428902904371873090347634032322146689181108880061221287344795640826222399906062200307579236643454621345",
        "R2": "0.66376492229732290138057619914217757984469497476335338874899238088768703048239967527634930868396302576676180607230223890919692263134457803544645521194075071046535959142270629126524",
    }
    exact = {"R_phi": Decimal(add["R_phi"]), "R2": Decimal(add["R2"])}
    tail = {}
    for k, tok in old.items():
        nd = len(tok.split(".")[1])
        q = Decimal(1).scaleb(-nd)
        rounded = exact[k].quantize(q)
        truncated = exact[k].quantize(q, rounding="ROUND_DOWN")
        tail[k] = {
            "phase91_token": tok,
            "phase91_digits": nd,
            "correctly_rounded_same_digits": fmt(rounded),
            "truncated_same_digits": fmt(truncated),
            "phase91_equals_truncated": tok == fmt(truncated),
            "phase91_equals_rounded": tok == fmt(rounded),
            "rounded_minus_phase91": fmt(rounded - Decimal(tok)),
            "prefix_up_to_last_digit_matches":
                tok[:-1] == fmt(rounded)[:-1],
        }
    res["tail_analysis_of_phase91_180digit_tokens"] = tail

    # peer w3 fresh Decimal220 value (provenance only; independently computed
    # here at Decimal240 -> compare the leading 220 digits)
    w3val = ("1.239113990876739144262741841359932888204363689366666142068295646474993591692664289029043718730903476340323221466891811088800612212873447956408262223999060622003075792366434546213463684080357130566441357012394029340620051")
    res["w3_decimal220_value_prefix"] = w3val
    res["my_decimal240_startswith_w3_220"] = add["R_phi"].startswith(w3val)
    res["my_decimal240_first_220_digits"] = add["R_phi"][:len(w3val)]
    res["w3_220_prefix_matches_my_240"] = (add["R_phi"][:len(w3val)] == w3val)
    res["phase91_token_matches_exact_rounded_180"] = (
        tail["R_phi"]["phase91_equals_rounded"])
    res["R2_phase91_token_matches_exact_rounded_180"] = (
        tail["R2"]["phase91_equals_rounded"])

    res["verdict"] = "PASS" if res["direct200_vs_additive240_all_lt_1e190"] else "FAIL"
    (OUT / "ptc_phase93_highprec_check.json").write_text(
        json.dumps(res, indent=1))
    print(json.dumps({k: res[k] for k in
                      ("verdict", "direct_decimal200_seconds",
                       "direct200_vs_additive240_all_lt_1e190",
                       "phase91_token_matches_exact_rounded_180",
                       "R2_phase91_token_matches_exact_rounded_180",
                       "w3_220_prefix_matches_my_240")}, indent=1))
    print("tail analysis:")
    for k, v in tail.items():
        print(" ", k, {kk: vv for kk, vv in v.items()
                       if kk not in ("phase91_token",)})
    return 0 if res["verdict"] == "PASS" else 1


if __name__ == "__main__":
    sys.exit(main())
