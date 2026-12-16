import json, os, math
TH=3.3176672073940954; TL=3.2588407547461085
vals={}
for fn in os.listdir("results"):
    if fn.startswith("w3_best_") and fn.endswith(".json"):
        j=json.load(open("results/"+fn)); vals[(j["d"],j["k"])]=j["psi"]
vals[(2,1)]=7+TH
print("=== after (6,5) update to", vals[(6,5)], "===")
for d in (4,5,6):
    ks=sorted(k for (dd,k) in vals if dd==d)
    logs=[math.log(vals[(d,k)]) for k in ks]
    sl=[logs[i+1]-logs[i] for i in range(len(logs)-1)]
    print("d",d,"slopes",["%.5f"%s for s in sl], "all inc?",all(sl[i+1]>=sl[i]-1e-9 for i in range(len(sl)-1)))
    print("   second diffs",["%.5f"%(logs[i]-2*logs[i+1]+logs[i+2]) for i in range(len(logs)-2)])
print()
print("needed Psi66 for full convexity: %.3f"% (vals[(6,5)]**2/vals[(6,4)]))
print("Psi66 currently", vals[(6,6)], "gap ratio", vals[(6,6)]/(vals[(6,5)]**2/vals[(6,4)]))
# b_obs updated
bobs=[]
for (d,k),v in vals.items():
    if k==0: continue
    th=k/d; r=math.log(v)/d; bobs.append(((r-math.log(TH))/th,d,k,v))
bobs.sort(); print("max b_obs",bobs[-1]); print("floor",math.log(TL/TH))
for b,d,k,v in bobs[-5:]: print("  ",round(b,6),d,k,round(v,3))
# implied Theta from affine: max
imp=[(math.exp((math.log(v)/d-math.log(TH))/(k/d)+math.log(TH)),d,k) for (d,k),v in vals.items() if k>0]
imp.sort(); print("max implied Theta", imp[-1])
