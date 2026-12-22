#!/usr/bin/env python3
"""04b_independent_crosscheck_p76.py -- zero-shared-code crosscheck of a
Phase76 n21 candidate using the copied Phase73 w3 independent library
(audit/own_lib.py: different RREF/MITM/trie/Decimal implementations)."""
import argparse
import json
import sys
import time
from decimal import getcontext
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE / "audit"))
import n21_lib as L  # noqa: E402
import own_lib as OL  # noqa: E402


def extract_K(obj):
    if isinstance(obj, list):
        return obj
    if "best" in obj and isinstance(obj["best"], dict):
        return extract_K(obj["best"])
    if "candidate" in obj and isinstance(obj["candidate"], dict):
        return extract_K(obj["candidate"])
    for key in ("K", "rows", "best_rows"):
        if key in obj:
            return obj[key]
    raise SystemExit("no K found")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--candidate", required=True)
    ap.add_argument("--out", default=str(OUT / "04_independent_crosscheck.json"))
    args = ap.parse_args()
    t0 = time.time()
    with open(args.candidate) as _f:
        obj = json.load(_f)
    K = np.array(extract_K(obj), dtype=np.int64) % 7
    checks = []

    def chk(name, ok, detail=""):
        checks.append({"name": name, "ok": bool(ok), "detail": str(detail)})
        print(("PASS " if ok else "FAIL ") + name + " " + str(detail), flush=True)

    rr = OL.rref_gf7(K)
    chk("own_rref_rank7_and_is_rref",
        rr is not None and OL.is_rref(K),
        str(rr[1] if isinstance(rr, tuple) else rr))
    hb = OL.hitting_brute(K)
    chk("own_hitting_brute_bad0_of_823542",
        hb["bad"] == 0 and hb["n_nonzero_codewords"] == 823542,
        json.dumps({k: int(hb[k]) for k in
                    ("n_nonzero_codewords", "bad", "hit_min", "hit_max")}))
    hp = OL.hitting_projective(K)
    chk("own_hitting_projective_all_lines_cover",
        hp["lines_missing_a_class"] == 0 and
        hp["formula_matches_brute_per_line"], json.dumps(hp)[:240])
    Dold, wtold = OL.mitm_D(K, return_weights=True)
    Dn, wtn = L.buildD(K)
    Do = np.where(Dold == -1, 6, Dold).astype(np.int8)
    set_o = set(map(tuple, Do.tolist()))
    set_n = set(map(tuple, Dn.tolist()))
    chk("own_mitm_D_set_equals_n21_mitm", set_o == set_n,
        f"|own|={len(set_o)} |n21|={len(set_n)} symdiff={len(set_o ^ set_n)}")
    chk("own_mitm_weights_match",
        {tuple(d): int(w) for d, w in zip(Do.tolist(), wtold.tolist())} ==
        {tuple(d): int(w) for d, w in zip(Dn.tolist(), wtn.tolist())})
    chk("D_positive", len(set_o) > 0, str(len(set_o)))
    tf = OL.trie_float(Dold)
    Ds = np.where(Dn == 6, -1, Dn).astype(np.int8)
    stn = L.stats_from_D(Dn, wtn)
    md = max(abs(tf["R_phi"] - stn["R_phi"]), abs(tf["R2"] - stn["R2"]),
             abs(tf["R_J"] - stn["R_J"]), abs(tf["R_full"] - stn["R_full"]),
             abs(tf["Ea"] - stn["E_a"]), abs(tf["target"] - stn["target"]),
             abs(tf["Z"] - stn["Z"]), abs(tf["C_full"] - stn["C_full"]))
    chk("own_trie_float_equals_n21_stats_within_1e-10", md < 1e-10,
        f"maxdiff={md:.3e} own_Rphi={tf['R_phi']!r}")
    getcontext().prec = 85
    td = OL.trie_decimal(Dold, order=list(range(21)), prec=85)
    dec = {k: format(td[k], ".70g") for k in
           ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z",
            "C_full")}
    chk("own_decimal80_Rphi_agrees_with_float",
        abs(float(td["R_phi"]) - stn["R_phi"]) < 1e-12,
        f"{dec['R_phi']} vs {stn['R_phi']!r}")
    chk("own_decimal80_R2_agrees_with_float",
        abs(float(td["R2"]) - stn["R2"]) < 1e-12, dec["R2"])
    out = {"candidate": args.candidate, "checks": checks,
           "all_pass": all(c["ok"] for c in checks),
           "n_checks": len(checks),
           "n_pass": sum(1 for c in checks if c["ok"]),
           "D": len(set_o),
           "stats_decimal80": dec,
           "elapsed_sec": round(time.time() - t0, 2)}
    L.save_json(Path(args.out), out)
    print(f"ALL {out['all_pass']} {out['n_pass']}/{out['n_checks']} "
          f"elapsed={out['elapsed_sec']}s", flush=True)
    return 0 if out["all_pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
