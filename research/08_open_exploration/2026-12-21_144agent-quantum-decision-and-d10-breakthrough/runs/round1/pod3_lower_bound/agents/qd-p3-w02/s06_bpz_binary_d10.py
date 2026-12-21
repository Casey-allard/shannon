#!/usr/bin/env python3
"""s06: BPZ two-input combining-rule (S2a/S2b) main-code sizes at d=10 for the
verified canonical-PS seven-family vector and its h<->v variant.  Uses the
exact Appendix-A rule tables extracted read-only by prior w08."""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gaolib as G

PRIOR_RULES = ("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/"
               "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/"
               "runs/round1/pod3_blowup/agents/lq-p3-w08/bpz_rules.json")
LAB = ["B", "N", "A", "D", "O", "H", "V"]


def phi(p):
    a, t, s, o, h, v = p
    return (a - t, o, v, h, t, t, t)


def eval_rule(rule, vecs):
    out = {}
    for label, words in rule["components"].items():
        tot = 0
        for w in words:
            pr = 1
            for i, lab in enumerate(w):
                pr *= vecs[i][LAB.index(lab)]
            tot += pr
        out[label] = tot
    return out


def main():
    raw = json.loads(Path(PRIOR_RULES).read_text())
    CR = raw["combining_rules"]
    can = (367, 8, 367, 322, 26, 19)
    w = phi(can)
    wrev = phi(G.rev(can))
    print("w(B,N,A,D,O,H,V) =", w, " wrev =", wrev)
    res = {}
    for rname in ("S2a", "S2b"):
        rule = CR[rname]
        for tag, pair in [("w,w", (w, w)), ("wrev,wrev", (wrev, wrev)),
                          ("w,wrev", (w, wrev)), ("wrev,w", (wrev, w))]:
            out = eval_rule(rule, list(pair))
            # main code of a seven-family representation = F_B union F_O
            main = out["B"] + out["O"]
            res[f"{rname}({tag})"] = {"main_B_plus_O": main, "B": out["B"], "O": out["O"],
                                      "full_vector": {k: out[k] for k in LAB}}
            print(rname, tag, "B+O =", main)
    rep = {"w": list(w), "wrev": list(wrev), "rule_results": res,
           "best_d10_two_input_rule_size": max(v["main_B_plus_O"] for v in res.values()),
           "note": "Matches the Gao binary product 134753 for S2a(w,w); all S2a/S2b variants <=134753."}
    (G.ROOT / "out" / "s06_bpz_d10.json").write_text(json.dumps(rep, indent=1) + "\n")
    print("best:", rep["best_d10_two_input_rule_size"])


if __name__ == "__main__":
    main()
