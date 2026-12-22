#!/usr/bin/env python3
"""Convergence of the n21 D7721 identity R_phi in Decimal precision."""
import json, os, sys, time
from decimal import Decimal, getcontext
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import lib92 as L
OUT = os.path.join(os.path.dirname(HERE), "outputs")
BRIEF = "0.94689781016811920848407990385664738689239968677828002732162022375246240552089736375890386750241387223362468166858027971389032610141557753502405732584"
K = np.array(L.K21, dtype=np.int64)
D, wt = L.mitm_D(K, split=10)
res = {"brief": BRIEF, "values": {}}
for prec in [80, 120, 160, 220, 320]:
    t = time.time()
    d = L.trie_decimal(D, wt, order=np.arange(21), prec=prec)
    v = d["R_phi"]
    res["values"][str(prec)] = {"R_phi": str(v), "R2": str(d["R2"]),
                                 "R_J": str(d["R_J"]), "R_full": str(d["R_full"]),
                                 "seconds": round(time.time()-t, 2)}
    print(prec, round(time.time()-t,2), str(v)[:160], flush=True)
a = Decimal(res["values"]["320"]["R_phi"])
for prec in ["80","120","160","220","320"]:
    x = Decimal(res["values"][prec]["R_phi"])
    res["values"][prec]["diff_to_320"] = str(x - a)
# first differing fractional digit vs brief, for highest precision value
fr = res["values"]["320"]["R_phi"].split(".")[1]
bf = BRIEF.split(".")[1]
i = 0
while i < min(len(fr), len(bf)) and fr[i] == bf[i]:
    i += 1
res["first_brief_diff_index_0based"] = i
res["digits_agree"] = i
res["our_tail_after_agreement"] = fr[i:i+12]
res["brief_tail_after_agreement"] = bf[i:i+12]
print("first brief diff at", i, "ours", fr[i:i+12], "brief", bf[i:i+12], flush=True)
with open(os.path.join(OUT, "01b_decimal_convergence.json"), "w") as f:
    json.dump(res, f, indent=1)
