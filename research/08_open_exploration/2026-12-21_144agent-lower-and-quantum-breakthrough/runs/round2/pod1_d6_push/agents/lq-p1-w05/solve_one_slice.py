import json, os, time
import probe_d6 as lib, d6_milp
HERE=os.path.dirname(os.path.abspath(__file__))
pts=lib.load_points(os.path.abspath(os.path.join(HERE,"..","..","START_d6_M1120.json")))
with open(os.path.join(HERE,"cavities.json")) as f:
    cav=json.load(f)["slices"]
s=cav[168]
print("slice", {k:s[k] for k in ("c1","c2","a1","a2","removed","cavity","greedy_ub","greedy_lb")}, flush=True)
coords=[lib.vid_to_pt(x,6) for x in s["cav_ids"]]
t0=time.time()
a,ch,exact,msg=d6_milp.alpha_milp(coords, time_limit=120.0, verbose=False)
print("MILP alpha",a,"exact",exact,"msg",msg,"time",time.time()-t0, flush=True)
# direct check of chosen
conf=0
for i in range(len(ch)):
    for j in range(i+1,len(ch)):
        if lib.conflicts(ch[i],ch[j]): conf+=1
print("chosen conflicts",conf, flush=True)
print("gain", None if a is None else a-s["removed"], flush=True)
if a is not None and a>s["removed"]:
    print("IMPROVEMENT gain",a-s["removed"], flush=True)
    remove=set(s["removed_ids"])
    newpts=[tuple(p) for i,p in enumerate(pts) if i not in remove]+[tuple(x) for x in ch]
    print("new M",len(newpts), flush=True)
    with open(os.path.join(HERE,"improved_slice168.json"),"w") as f:
        json.dump([[int(x) for x in p] for p in newpts],f)
