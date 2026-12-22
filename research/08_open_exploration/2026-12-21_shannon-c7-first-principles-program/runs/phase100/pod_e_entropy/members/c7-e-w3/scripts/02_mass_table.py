import json
from pathlib import Path
from decimal import Decimal, getcontext
import math
OUT=Path(__file__).resolve().parent.parent/"outputs"
S=json.loads((OUT/"01_B_stats.json").read_text())
u=float(S["constants"]["u_float"])
for name in ["n21","n24new","n30new"]:
    o=S[name]; Z=o["Z_float"]; cw=o["cw"]; n=o["n"]
    print("===",name,"Z",Z)
    cum=0.0; tot=0.0
    for w in range(n+1):
        if cw[w]==0: continue
        pm=2*u**w/Z
        tot+=pm*(cw[w]//2)+ (cw[w]%2)*(u**w/Z)
        print(f" w={w:2d} pairs={cw[w]//2:5d} q_pair={pm:.8f} pairmass_total={pm*(cw[w]//2):.6f} tail_after={1-(tot):.6f}")
    print("total mass check",tot)
# thresholds
getcontext().prec=80
from decimal import Decimal as D
uD=D(S["constants"]["u"])
delta21=D("0.000595336259903839194249886735766955966240627310743850445339189710004103286499")
loss21=D("0.05588606702367638")
delta12=D("0.0035518952554371985")
loss12=D("0.04854721834766851")
c21=delta21/(delta21+loss21); c12=delta12/(delta12+loss12)
print("c21",c21,"H21",1-c21)
print("c12",c12,"H12",1-c12)
print("Hthr21",loss21/(delta21+loss21),"Hthr12",loss12/(delta12+loss12))
# also Hmax Phase99 .909081 -> outside .090919
