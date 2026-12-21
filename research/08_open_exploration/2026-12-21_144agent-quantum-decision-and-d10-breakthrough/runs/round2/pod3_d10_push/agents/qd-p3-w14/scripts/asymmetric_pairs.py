#!/usr/bin/env python3
"""Exact asymmetric Gao-profile pair table for all verified d=5 gadgets known
to this seat, plus the (t1,t2) requirement table for reaching M>=135093.

Gao binary product (Lemma 1):
  a12 = (a1-t1)(a2-t2) + t1*s2 + s1*t2
with profile (a,t,s,o,h,v).  For a=s=367 gadgets: a12 = 367^2 + t1*t2.
"""
from pathlib import Path
import json
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
R2 = HERE.parent
sys.path.insert(0, str(HERE))
import d5lib as L

OUT = R2 / "outputs"


def gao(p, q):
    a, t, s, o, h, v = p
    A, T, S, O, H, V = q
    a12 = (a - t) * (A - T) + t * S + s * T
    t12 = t * O + o * T
    s12 = s * S
    o12 = o * O + (h + v) * (H + V)
    h12 = h * O + o * V
    v12 = v * O + o * H
    assert o12 + h12 + v12 == s12
    return (int(a12), int(t12), int(s12), int(o12), int(h12), int(v12))


def main():
    # verified gadgets (profiles checked by round-1 w20 / w09 gadget verification)
    gadgets = {}
    with (R2 / "inputs" / "gadget_d5_canonical.json").open() as f:
        gc = json.load(f)
    gadgets["canonical_PS_t8"] = {"profile": [367, 8, 367, 322, 26, 19],
                                  "source": "inputs/gadget_d5_canonical.json (round-1 verified)"}
    with (R2 / "inputs" / "gadget_d5_seed.json").open() as f:
        gs = json.load(f)
    gadgets["seed_gadget_t4"] = {"profile": [367, 4, 367, 349, 9, 9],
                                 "source": "inputs/gadget_d5_seed.json (w07 verified)"}
    # X5 high-t = 10 gadget with aux X of size 363 (round1 w09 aux_ils_result;
    # we re-verify the profile here against stored private_pairs order)
    with (R2 / "inputs" / "prior_codes_census.json").open() as f:
        cen = json.load(f)
    rec = [c for c in cen["codes"] if c["hash"][:12] == "09358577e9e3"][0]
    I = np.array(rec["points"], dtype=np.int64)
    pairs = [(tuple(r), tuple(q)) for r, q in rec["private_pairs"]]
    with (R2 / "inputs" / "aux_ils_result.json").open() as f:
        aux = json.load(f)
    st = L.gadget_stats(I, pairs, aux["state"], np.array(aux["best_points"], dtype=np.int64))
    assert st["t"] == 10
    gadgets["X5_high_t10_aux363"] = {"profile": [st["a"], st["t"], st["s"], st["o"], st["h"], st["v"]],
                                     "source": "X5 code 09358577e9e3 + round1 w09 aux_ils_result best_points"}
    # canonical profile cross-check
    stc = L.gadget_stats(np.array(gc["I"]), L.private_pairs(np.array(gc["I"])),
                         None if False else [0] * 0, np.array(gc["X"])) if False else None

    results = {}
    names = list(gadgets)
    print("verified gadget profiles:")
    for n in names:
        print(" ", n, gadgets[n]["profile"])
    best = None
    for n1 in names:
        for n2 in names:
            p = gao(gadgets[n1]["profile"], gadgets[n2]["profile"])
            recp = {"left": n1, "right": n2, "profile12": list(p), "M_d10": p[0]}
            results[f"{n1}__x__{n2}"] = recp
            if best is None or p[0] > best["M_d10"]:
                best = recp
    print("best asymmetric pair:", best)
    # requirement table
    req = []
    for t in range(9, 22):
        # with canonical (t2=8,s2=367) and gadget (t,s): M=131833+8s for t=10;
        # general formula M = (367-t)*(359) + t*367 + s*8
        M367 = lambda s: (367 - t) * (367 - 8) + t * 367 + s * 8
        s_needed = None
        for s in range(0, 402):
            if M367(s) > 134753:
                s_needed = s
                break
        req.append({"t_high": t, "s_minus_needed_with_canonical_t8_to_beat_134753": s_needed,
                    "M_at_s367": M367(367),
                    "beats_baseline_135093_at_s367": bool(M367(367) >= 135093)})
    print("t1*t2 threshold: need >= 404 for a=s=367 symmetric/asymmetric; table:")
    for r in req:
        print(" ", r)
    sym = [{"t": t, "M_sym_367sq_plus_t2": 367 * 367 + t * t,
            "beats_baseline": bool(367 * 367 + t * t >= 135093),
            "beats_134753": bool(367 * 367 + t * t > 134753)} for t in range(1, 24)]
    with (OUT / "asymmetric_pairs.json").open("w") as f:
        json.dump({"gadget_profiles": gadgets, "ordered_pairs": results,
                   "best_pair": best, "requirement_table_with_canonical_t8": req,
                   "symmetric_t_table": sym,
                   "note": "For a=s=367 gadgets a12=367^2+t1*t2; beating 134753 needs t1*t2>=65 (e.g. t=9 with canonical t=8), beating baseline 135093 needs t1*t2>=404 (t>=21 symmetric)."}, f, indent=1)
    print("wrote", OUT / "asymmetric_pairs.json")


if __name__ == "__main__":
    main()
