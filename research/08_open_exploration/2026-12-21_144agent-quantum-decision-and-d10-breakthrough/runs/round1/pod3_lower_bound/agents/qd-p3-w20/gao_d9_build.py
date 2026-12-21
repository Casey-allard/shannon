#!/usr/bin/env python3
"""Heterogeneous Gao binary product of the d=4 M=108 gadget (profile
(108,2,108,102,2,4)) with d=5 M=367 gadgets:
  seed profile (367,4,367,349,9,9) -> d=9 M=39644
  canonical PS profile (367,8,367,322,26,19) -> d=9 M=39652
Checks every factor-independent set and every cross-block separation exactly,
materializes explicit Z7^9 witness JSONs, and reports exact baseline comparison.
"""
import json, os, itertools, hashlib, sys
sys.set_int_max_str_digits(0)
W=os.path.dirname(os.path.abspath(__file__))
BASE_NUM=32588407547461085
def cyc(a,b):
    d=abs(a-b); return min(d,7-d)
def conf(a,b): return all(cyc(a[i],b[i])<=1 for i in range(len(a)))
def independent(ps):
    ps=list(ps)
    for i in range(len(ps)):
        for j in range(i+1,len(ps)):
            if conf(ps[i],ps[j]): return False
    return True
def cross_ind(P,Q):
    for a in P:
        for b in Q:
            if conf(a,b): return False
    return True
def load_gadget(path):
    with open(path) as f: g=json.load(f)
    out={k:[tuple(x) for x in g[k]] for k in ["I","R","Q","P_H","P_V","X","X0","XH","XV"]}
    out["profile"]=g["profile"]; out["name"]=g.get("name",os.path.basename(path))
    return out
def blocks_for(g1,g2):
    return [
        ("B1xB2", [x for x in g1["I"] if x not in set(g1["R"])], [x for x in g2["I"] if x not in set(g2["R"])]),
        ("R1xX2_0", g1["R"], g2["X0"]),
        ("PH1xX2_H", g1["P_H"], g2["XH"]),
        ("PV1xX2_V", g1["P_V"], g2["XV"]),
        ("X1_0xR2", g1["X0"], g2["R"]),
        ("X1_HxP2_V", g1["XH"], g2["P_V"]),
        ("X1_VxP2_H", g1["XV"], g2["P_H"]),
    ]
def build(g1,g2,label):
    a1,t1,s1,o1,h1,v1=g1["profile"]; a2,t2,s2,o2,h2,v2=g2["profile"]
    formula=(a1-t1)*(a2-t2)+t1*s2+s1*t2
    bl=blocks_for(g1,g2)
    dims=(len(g1["I"][0]),len(g2["I"][0]))
    for name,A,C in bl:
        assert independent(A),(label,name,"first factor not independent")
        assert independent(C),(label,name,"second factor not independent")
    pchecks=[]
    for i in range(len(bl)):
        for j in range(i+1,len(bl)):
            n1,A1,C1=bl[i]; n2,A2,C2=bl[j]
            ok1=cross_ind(A1,A2)
            ok2=True if ok1 else cross_ind(C1,C2)
            assert ok1 or ok2,(label,n1,n2,"not separated")
            pchecks.append(dict(block1=n1,block2=n2,separated_first=ok1,separated_second=bool(ok2 and not ok1)))
    pts=[]
    for name,A,C in bl:
        assert all(len(x)==dims[0] for x in A) and all(len(x)==dims[1] for x in C)
        for a in A:
            for c in C: pts.append(tuple(a)+tuple(c))
    assert len(pts)==formula,(len(pts),formula)
    assert len(set(pts))==len(pts),"duplicate points"
    pts_sorted=sorted(pts)
    M=len(pts_sorted)
    lhs=M*(10**(16*9)); rhs=BASE_NUM**9
    rel=dict(M=M,d=9,pure_product=108*367,threshold=41455,
             beats_certified_baseline=bool(lhs>rhs),exact_difference=str(lhs-rhs))
    print(label,"profile product",formula,"materialized",M,"blocks",[(n,len(A)*len(C)) for n,A,C in bl],"beats_B",rel["beats_certified_baseline"],flush=True)
    return pts_sorted,rel,pchecks
def main():
    g4=load_gadget(W+"/gadget_d4.json")
    print("g4 profile",g4["profile"],flush=True)
    assert g4["profile"]==[108,2,108,102,2,4]
    results=[]
    for fn,label in [("gadget_d5_seed.json","seed"),("gadget_d5_canonical.json","canonicalPS")]:
        g5=load_gadget(W+"/"+fn)
        pts,rel,pchecks=build(g4,g5,label)
        wid="qd-p3-w20-hetero-Gao-d9-M%d-%s"%(rel["M"],label)
        wit=dict(witness_id=wid,kind="discrete_z7",d=9,claimed_M=rel["M"],points=[list(p) for p in pts],
                 source=dict(pod="pod3_lower_bound",agent="qd-p3-w20",
                   method="heterogeneous Gao binary product of d4 M108 gadget profile (108,2,108,102,2,4) with d5 M367 %s gadget profile %s"%(label,g5["profile"])),
                 notes="Explicit materialized Z7^9 code. All 7 Cartesian blocks and all 21 cross-block separations verified exactly in gao_d9_build.py. Beats pure Cartesian product 108*367=39636 by %d, remains far below d9 baseline threshold 41455."%(rel["M"]-39636))
        path=W+"/witness_%s.json"%wid
        raw=json.dumps(wit,separators=(",",":"))+"\n"
        with open(path,"w") as f: f.write(raw)
        sha=hashlib.sha256(raw.encode()).hexdigest()
        rel.update(witness_path=path,witness_sha256=sha,witness_id=wid,
                   block_sizes=[dict(name=n,size=len(A)*len(C)) for n,A,C in blocks_for(g4,g5)],
                   block_pair_checks=pchecks,formula=rel["M"])
        results.append(rel)
    with open(W+"/gao_d9_report.json","w") as f:
        json.dump({"description":"Heterogeneous Gao d9 products from d4 M108 gadget x d5 M367 gadget","results":results},f,indent=1)
if __name__=="__main__":
    main()
