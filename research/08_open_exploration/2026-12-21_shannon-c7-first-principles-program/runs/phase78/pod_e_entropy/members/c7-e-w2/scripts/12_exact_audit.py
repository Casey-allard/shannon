#!/usr/bin/env python3
"""12_exact_audit.py -- exact Decimal80 audit of all near-baseline candidates
found in this member's outputs. Distinguishes true strict improvements from
float-summation ties: every distinct kernel D (7761 etc) is re-evaluated in
80-digit Decimal arithmetic with the zero-shared Phase73 w3 trie.

Usage: python -B -W error scripts/12_exact_audit.py [--baseline 0.9468978101681209]
Writes outputs/exact_audit.json.
"""
from __future__ import annotations
import argparse, glob, hashlib, json, sys, time
from decimal import getcontext
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
sys.path.insert(0, str(HERE)); sys.path.insert(0, str(HERE / "audit"))
import p77_lib as M, own_lib as OL

def scan_jsonl(fn, bound, dest):
    with open(fn) as f:
        for line in f:
            try: o = json.loads(line)
            except Exception: continue
            K = o.get("K"); r = o.get("R_phi")
            if K is not None and isinstance(r, (int, float)) and r <= bound:
                dest.append({"R_phi": r, "K": K, "src": fn})

def collect(o, fn, bound, dest):
    if isinstance(o, dict):
        K = o.get("K"); r = o.get("R_phi")
        if K is not None and isinstance(r, (int, float)) and r <= bound and len(K) == 7:
            dest.append({"R_phi": r, "K": K, "src": fn})
        for v in o.values():
            if isinstance(v, (dict, list)): collect(v, fn, bound, dest)
    elif isinstance(o, list):
        for v in o:
            if isinstance(v, (dict, list)): collect(v, fn, bound, dest)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--baseline", type=float, default=0.9468978101681209)
    ap.add_argument("--slack", type=float, default=1e-11)
    ap.add_argument("--out", default=str(OUT / "exact_audit.json"))
    ap.add_argument("--prec", type=int, default=160)
    args = ap.parse_args()
    t0 = time.time(); bound = args.baseline + args.slack
    recs = []
    for fn in sorted(glob.glob(str(OUT / "queue" / "*.jsonl"))): scan_jsonl(fn, bound, recs)
    for fn in [OUT / "top_candidates.json", OUT / "best_overall.json"] + sorted(OUT.glob("colfull_*.json")) + \
              [OUT / "peer_poll" / "top_candidates.json", OUT / "peer_poll" / "best_peer_candidate.json"] + \
              sorted((OUT / "states").glob("*.json")):
        if not fn.exists(): continue
        try:
            with open(fn) as f: collect(json.load(f), str(fn), bound, recs)
        except Exception:
            continue
    # baseline canonical
    Kb = M.ORDERED_BASELINE
    Db, wtb = M.buildD_fast(Kb)
    def signed(D): return np.where(D == 6, -1, D).astype(np.int64)
    def dkey(D): return hashlib.sha1(D.astype(np.int8).tobytes()).hexdigest()
    def evaluate(D, signconv=False):
        Ds = signed(D)
        td = OL.trie_decimal(Ds, order=list(range(21)), prec=args.prec)
        return td
    getcontext().prec = args.prec
    tb = evaluate(Db)
    base_r = tb["R_phi"]; base_r2 = tb["R2"]
    from decimal import Decimal
    tol = Decimal(10) ** (-(args.prec // 2))
    groups = {}
    for r in recs:
        K = np.array(r["K"], dtype=np.int64) % 7
        rr = M.L.rref_mod7(K)
        if rr is None: continue
        D, wt = M.buildD_fast(rr[0])
        key = dkey(D)
        g = groups.setdefault(key, {"D": D, "wt": wt, "records": 0, "K": [[int(x) for x in row] for row in rr[0].tolist()],
                                    "pivots": [int(x) for x in rr[1]], "floats": set(), "srcs": set()})
        g["records"] += 1
        g["floats"].add(float(r["R_phi"]))
        g["srcs"].add(Path(r["src"]).name)
    outg = []
    n_strict = 0; n_tie = 0; n_worse = 0
    for key, g in groups.items():
        td = evaluate(g["D"])
        cmp_r = td["R_phi"] - base_r
        dr = td["R_phi"] - base_r
        dr2 = td["R2"] - base_r2
        if dr < -tol:
            status = "STRICT_RPHI_LOWER"
        elif abs(dr) <= tol:
            if dr2 < -tol: status = "RPHI_TIE_R2_LOWER"
            elif abs(dr2) <= tol: status = "EXACT_TIE_RPHI_R2"
            else: status = "RPHI_TIE_R2_HIGHER"
        else:
            status = "WORSE_RPHI"
        if status == "STRICT_RPHI_LOWER": n_strict += 1
        elif status in ("EXACT_TIE_RPHI_R2", "RPHI_TIE_R2_LOWER"): n_tie += 1
        else: n_worse += 1
        outg.append({
            "D_key": key[:16], "D": int(len(g["D"])), "records": g["records"],
            "floats": sorted(g["floats"]),
            "R_phi_float": float(td["R_phi"]), "R2_float": float(td["R2"]),
            "R_phi_dec70": OL.dec_str(td["R_phi"], 70),
            "R_phi_dec_prec": OL.dec_str(td["R_phi"], args.prec - 5),
            "R2_dec70": OL.dec_str(td["R2"], 70),
            "R2_dec_prec": OL.dec_str(td["R2"], args.prec - 5),
            "delta_Rphi_dec": OL.dec_str(dr, min(100, args.prec - 5)),
            "delta_R2_dec": OL.dec_str(dr2, min(100, args.prec - 5)),
            "status": status, "K": g["K"], "pivots": g["pivots"],
            "srcs": sorted(g["srcs"]),
        })
    outg.sort(key=lambda x: x["delta_Rphi_dec"])
    with open(args.out, "w") as f:
        json.dump({
            "generated": time.strftime("%Y-%m-%d %H:%M:%S"),
            "baseline_R_phi_float": args.baseline,
            "baseline_R_phi_dec70": OL.dec_str(base_r, 70),
            "baseline_R2_dec70": OL.dec_str(base_r2, 70),
            "n_near_records": len(recs), "n_unique_D": len(outg), "precision": args.prec,
            "counts": {"strictly_better": n_strict, "exact_tie": n_tie, "worse": n_worse},
            "groups": outg, "elapsed_sec": round(time.time() - t0, 2),
        }, f, indent=1)
    print(f"EXACT AUDIT near_recs={len(recs)} unique_D={len(outg)} strict={n_strict} ties={n_tie} worse={n_worse} elapsed={time.time()-t0:.1f}s")
    for g in outg[:40]:
        print(g["status"], "D", g["D"], "nrec", g["records"], "Rphi", g["R_phi_float"], "dRphi", g["delta_Rphi_dec"][:30], "dR2", g["delta_R2_dec"][:30], "srcs", g["srcs"][:4])
    return 0

if __name__ == "__main__":
    sys.exit(main())
