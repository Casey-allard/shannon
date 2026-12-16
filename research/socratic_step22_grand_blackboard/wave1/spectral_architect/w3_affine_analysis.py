import json, os, math
TH=3.3176672073940954; TL=3.2588407547461085
RES="results"
rows=[]
for fn in os.listdir(RES):
    if fn.startswith("w3_best_") and fn.endswith(".json"):
        j=json.load(open(os.path.join(RES,fn))); rows.append((j["d"],j["k"],j["psi"]))
rows=sorted(rows)
print("theta  d k   root      chord_r   ratio     b_obs")
for d,k,psi in rows:
    th=k/d
    if th==0: continue
    r=math.log(psi)/d
    bo=(r-math.log(TH))/th
    C=TH**(d-k)*TL**k
    print("%.3f  %d %d  %.6f  %.6f  %.5f  %.5f"%(th,d,k,math.exp(r),C**(1/d),psi/C,bo))
bobs=[(math.log(psi)/d-math.log(TH))/(k/d) for d,k,psi in rows if k>0]
print("max b_obs =",max(bobs),"argmax:")
for (d,k,psi),bo in zip([r for r in rows if r[1]>0],bobs):
    if abs(bo-max(bobs))<1e-9: print(d,k,psi,bo)
print("b_min from Theta_lo =", math.log(TL/TH))
