#!/usr/bin/env python3
"""18_order_candidates_exact.py -- Decimal160 exact classification of the
coordinate-order candidates found by the pure order workers (whose state
archives store only an order, not a K) and by the wide 820-neighbour audit.
Order candidates are turned into an explicit code K_ord = K_base[:, order],
canonical RREF, exact D via 10+11 MITM, then evaluated with the zero-shared
Phase73 w3 Decimal trie (own_lib.trie_decimal).  Distinguishes true strict
R_phi decreases from float rounding (e.g. .94689781016812 vs .9468978101681209)."""
from __future__ import annotations
import hashlib, json, sys, time
from decimal import Decimal, getcontext
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent; MEMBER = HERE.parent; OUT = MEMBER / "outputs"
sys.path.insert(0, str(HERE)); sys.path.insert(0, str(HERE / "audit"))
import p77_lib as M, own_lib as OL

PREC = 160

def main():
    getcontext().prec = PREC
    t0 = time.time()
    cands = []
    osc = OUT / "order_state_exact_check.json"
    if osc.exists():
        d = json.load(open(osc))
        for it in d.get("order_only_state_checks", []):
            for t in it.get("archive_top_exact", []):
                cands.append({"src": f"{it['tag']}:archive", "order": t["order"],
                              "reported_fast": t["fast_R_phi"],
                              "reported_exact_float": t["exact_R_phi"]})
            if it.get("best_order"):
                cands.append({"src": f"{it['tag']}:best", "order": it["best_order"],
                              "reported_fast": it.get("fast_best_R_phi"),
                              "reported_exact_float": it.get("exact_R_phi")})
    wa = OUT / "order_neighborhood_audit_D7721.json"
    if wa.exists():
        d = json.load(open(wa))
        bn = (d.get("best_neighbour") or {}).get("order")
        if bn:
            cands.append({"src": "wide820:best_neighbour", "order": bn,
                          "reported_fast": d["best_neighbour"].get("fast_R_phi"),
                          "reported_exact_float": None})
    # baseline D / decimal values
    Kb = M.ORDERED_BASELINE
    Db, wtb = M.buildD_fast(Kb)
    def signed(D): return np.where(D == 6, -1, D).astype(np.int64)
    def dkey(D): return hashlib.sha1(D.astype(np.int8).tobytes()).hexdigest()
    tb = OL.trie_decimal(signed(Db), order=list(range(21)), prec=PREC)
    base_r, base_r2 = tb["R_phi"], tb["R2"]
    tol = Decimal(10) ** (-(PREC // 2))
    groups = {}
    for c in cands:
        o = [int(x) for x in c["order"]]
        Kord = Kb[:, o]
        rr = M.L.rref_mod7(Kord)
        if rr is None:
            continue
        R2, piv = rr
        D, wt = M.buildD_fast(R2)
        key = dkey(D)
        g = groups.setdefault(key, {"D": D, "pivots": [int(x) for x in piv],
                                     "orders": [], "srcs": set()})
        g["orders"].append(o); g["srcs"].add(c["src"])
    outg = []
    for key, g in groups.items():
        td = OL.trie_decimal(signed(g["D"]), order=list(range(21)), prec=PREC)
        dr = td["R_phi"] - base_r; dr2 = td["R2"] - base_r2
        if dr < -tol: status = "STRICT_RPHI_LOWER"
        elif abs(dr) <= tol:
            if dr2 < -tol: status = "RPHI_TIE_R2_LOWER"
            elif abs(dr2) <= tol: status = "EXACT_TIE_RPHI_R2"
            else: status = "RPHI_TIE_R2_HIGHER"
        else: status = "WORSE_RPHI"
        outg.append({"D_key": key[:16], "D": int(len(g["D"])), "pivots": g["pivots"],
                     "n_orders": len(g["orders"]), "srcs": sorted(g["srcs"]),
                     "R_phi_float": float(td["R_phi"]), "R2_float": float(td["R2"]),
                     "R_phi_dec70": OL.dec_str(td["R_phi"], 70),
                     "R2_dec70": OL.dec_str(td["R2"], 70),
                     "delta_Rphi_dec": OL.dec_str(dr, min(100, PREC - 5)),
                     "delta_R2_dec": OL.dec_str(dr2, min(100, PREC - 5)),
                     "status": status, "orders": g["orders"][:3]})
    outg.sort(key=lambda x: x["delta_Rphi_dec"])
    cls = {}
    for g in outg: cls[g["status"]] = cls.get(g["status"], 0) + 1
    out = {"generated": time.strftime("%Y-%m-%d %H:%M:%S"), "precision": PREC,
           "n_order_candidates": len(cands), "n_unique_D": len(outg),
           "baseline_R_phi_dec70": OL.dec_str(base_r, 70),
           "baseline_R2_dec70": OL.dec_str(base_r2, 70),
           "class_counts": cls, "n_strict": cls.get("STRICT_RPHI_LOWER", 0),
           "groups": outg, "elapsed_sec": round(time.time() - t0, 2)}
    with open(OUT / "order_exact_audit.json", "w") as f:
        json.dump(out, f, indent=1)
    print("ORDER EXACT AUDIT cands", len(cands), "unique_D", len(outg), "class", cls,
          "elapsed", out["elapsed_sec"])
    for g in outg:
        print(g["status"], "Dkey", g["D_key"], "D", g["D"], "piv", g["pivots"],
              "floats", g["R_phi_float"], g["R2_float"], "srcs", g["srcs"][:3])
    return 0

if __name__ == "__main__":
    sys.exit(main())
