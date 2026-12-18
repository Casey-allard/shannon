"""07_estd_dims.py -- character-level size of the E=std frame-profile problem at n=2."""
import numpy as np, io, contextlib, importlib.util, json

HERE = "/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/coding_hierarchy"
spec = importlib.util.spec_from_file_location("m04", HERE + "/04_n2_graph.py")
buf = io.StringIO()
with contextlib.redirect_stdout(buf):
    g = importlib.util.module_from_spec(spec); spec.loader.exec_module(g)

BR = g.m.BR
om = [gn for gn in g.GNAMES if BR["std"][gn] > 0]
momega = {gn: BR["std"][gn] for gn in om}
print("E=std |Omega| =", len(om), " sum m =", sum(momega.values()))
print("m distribution:", {k: v for k, v in momega.items()})
CHI = g.CHI; chiW = g.chiW
GNAMES = g.GNAMES
idx = {gn: i for i, gn in enumerate(GNAMES)}
M = {}
for w in om:
    for v in om:
        val = float(np.mean(CHI[idx[v]].conj() * chiW * CHI[idx[w]]).real)
        M[(w, v)] = int(round(val))
nd = sum(1 for val in M.values() if val > 0)
print("nonzero (w,v) edges pairs:", nd, "of", len(om) ** 2)
print("multiplicity histogram:", {k: list(M.values()).count(k) for k in sorted(set(M.values()))})
for w in om:
    row = [(v, M[(w, v)]) for v in om if M[(w, v)] > 0]
    print(f"  {w:18s} m={momega[w]} -> {row}")
json.dump({"om": om, "momega": momega, "M": {f"{w}|{v}": M[(w, v)] for w in om for v in om}},
          open(HERE + "/estd_dims.json", "w"), indent=1)
print("saved estd_dims.json")