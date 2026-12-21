#!/usr/bin/env python3
"""Independently verify Pod L/W5/W3 m4 alpha witnesses (conflict-free) and read exact upper statuses."""
import itertools, json, os
P=7; D4=[d for d in itertools.product((-1,0,1),repeat=4) if any(d)]
V=list(itertools.product(range(7),repeat=3)); idx={v:i for i,v in enumerate(V)}
def graph(v):
    # v first nonzero 1 in reps used; general inverse pivot handled
    piv=next(i for i,x in enumerate(v) if x%7!=0); inv=pow(v[piv]%7,-1,P); others=[i for i in range(4) if i!=piv]
    def pi(x):
        c=x[piv]*inv%P
        return tuple((x[k]-c*v[k])%7 for k in others)
    S={pi(d) for d in D4}
    return S
def check(H,pts):
    S=graph(tuple(H)); n=len(pts); bad=0
    for a in range(n):
        for b in range(a+1,n):
            d=tuple((pts[b][t]-pts[a][t])%7 for t in range(3))
            if d in S: bad+=1
    return {"H":list(H),"n":n,"conflicts":bad,"ok":bad==0 and len(set(map(tuple,pts)))==n,"unique":len(set(map(tuple,pts)))==n}
base="/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase13/pod_l_lower"
out={"witness_checks":[]}
# w5 phase13 witness files for 1113/1112
for name in ["p13_witness_0.json","p13_witness_1.json"]:
    d=json.load(open(base+"/members/c7-l-w5/outputs/"+name)); out["witness_checks"].append({"file":name,**check(d["H"],d["witness_Z7_3"]),"reported_size":d["best_size"]})
# w3 current alpha_quotients result (1122)
d=json.load(open(base+"/members/c7-l-w3/outputs/alpha_quotients.json"))
for r in d["results"]:
    if r.get("incumbent")==r.get("upper_bound"):
        out["witness_checks"].append({"file":"w3 alpha_quotients3312",**check(r["rep"],r["solution_indices"]),"reported_status":r["status"],"inc":r["incumbent"],"ub":r["upper_bound"]})
# w3 phase13_final includes both 0123 and1122; check both solution lists
d=json.load(open(base+"/members/c7-l-w3/outputs/phase13_final.json"))
for r in d["results"]:
    if "solution_indices" in r:
        out["witness_checks"].append({"file":"w3 phase13_final rep"+str(r["rep"]),**check(r["rep"],r["solution_indices"]),"reported_status":r["status"],"inc":r["incumbent"],"ub":r["upper_bound"]})
    else:
        out["witness_checks"].append({"file":"w3 phase13_final rep"+str(r["rep"]),"reported_status":r["status"],"inc":r["incumbent"],"ub":r["upper_bound"],"note":"solution list in log/overwritten; not checked here"})
# w2/w3 earlier (1,1,2,3) 15-set from w3 alpha_quotients old? phase13 file not; use w2 verification report
# no16 statuses
for name in ["no16_1113.json","no16_1112.json"]:
    p=base+"/members/c7-l-w1/outputs/"+name
    if os.path.exists(p):
        d=json.load(open(p)); out[name]={"status":d["status"],"has_x":d["has_x"],"degree":d["degree"]}
out["all_ok"]=all(x.get("ok",True) for x in out["witness_checks"])
print(json.dumps(out,indent=2))
