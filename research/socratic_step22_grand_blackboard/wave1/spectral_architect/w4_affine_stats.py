import json, os, math
TH=3.3176672073940954; TL=3.2588407547461085
RES="results"
vals={}
for fn in os.listdir(RES):
    if fn.startswith("w3_best_") and fn.endswith(".json"):
        j=json.load(open(os.path.join(RES,fn))); vals[(j["d"],j["k"])]=j["psi"]
# also use exact anchors for (2,1)
vals[(2,1)]=7+TH
print("== convexity in k: slopes of log Psi ==")
for d in [4,5,6]:
    ks=sorted(k for (dd,k) in vals if dd==d)
    logs=[math.log(vals[(d,k)]) for k in ks]
    sl=[logs[i+1]-logs[i] for i in range(len(logs)-1)]
    print("d",d,"k range",ks[0],ks[-1],"slopes",["%.5f"%s for s in sl], "monotone?",all(sl[i+1]>=sl[i]-1e-9 for i in range(len(sl)-1)))
    print("   logPsi",["%.5f"%x for x in logs])
# d=4,5 complete convexity
for d in [4,5]:
    ks=sorted(k for (dd,k) in vals if dd==d)
    logs=[math.log(vals[(d,k)]) for k in ks]
    ok=all(logs[i]-2*logs[i+1]+logs[i+2] <= 1e-9 for i in range(len(logs)-2))
    print("d",d,"convex second diff check:",ok)
# b_obs
print()
bobs=[]
for (d,k),v in vals.items():
    if k==0: continue
    th=k/d; r=math.log(v)/d
    bobs.append(((r-math.log(TH))/th,d,k,v))
bobs.sort()
for b,d,k,v in bobs[-12:]: print("b_obs %.6f d=%d k=%d psi %.6f"%(b,d,k,v))
print("max b_obs", bobs[-1][0], " b_floor", math.log(TL/TH))
