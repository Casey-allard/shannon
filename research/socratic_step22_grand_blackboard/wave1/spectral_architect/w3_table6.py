import json, os
TH=3.3176672073940954; TL=3.2588407547461085
RES="results"
for fn in sorted(os.listdir(RES)):
    if fn.startswith("w3_best_") and fn.endswith(".json"):
        j=json.load(open(os.path.join(RES,fn))); d=j["d"]; k=j["k"]; psi=j["psi"]
        C=TH**(d-k)*TL**k
        if d==6:
            print("d=%d k=%d th=%.3f psi=%.4f root=%.6f chordr=%.6f ratio=%.5f"%(d,k,k/d,psi,psi**(1/d),C**(1/d),psi/C))
