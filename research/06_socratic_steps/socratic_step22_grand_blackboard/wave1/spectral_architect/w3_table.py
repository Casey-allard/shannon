import json, os, math
TH=3.3176672073940954; TL=3.2588407547461085
RES="results"
rows=[]
for fn in sorted(os.listdir(RES)):
    if fn.startswith("w3_best_") and fn.endswith(".json"):
        j=json.load(open(os.path.join(RES,fn))); d=j["d"]; k=j["k"]; psi=j["psi"]
        C=TH**(d-k)*TL**k
        rows.append((d,k,k/d,psi,psi**(1/d),C**(1/d),psi/C,j.get("source","")[:28]))
for r in sorted(rows):
    print("d=%d k=%d th=%.3f psi=%.6f root=%.6f chordr=%.6f ratio=%.5f  %s"%r)
# chord at (6,3)
print("chord(6,3) =", TH**3*TL**3, "root", (TH**3*TL**3)**(1/6))
