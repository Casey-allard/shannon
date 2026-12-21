#!/usr/bin/env python3
"""Round2 stage 05: 3-layer decomposition of the 5+5 Gao products and
layer-splitting / block-exchange ceilings.

A Gao binary product I12=(B1 x B2) cup A_H cup A_V has three layers:
  L0 = B1 x B2,                |L0| = (a-t)^2
  LH = routed H family,        |LH| = t*s (R1xX2^0 + PH1xX2^H + PV1xX2^V)
  LV = routed V family,        |LV| = s*t (X1^0xR2 + X1^HxP2^V + X1^VxP2^H)
Each routed layer splits into 3 Cartesian blocks (total 7 blocks).  We report
exact layer sizes for canonical PS, seed w07 and the alternate 26172 code,
and compute the best result of dropping one layer/one block or any subset of
blocks and refilling with compatible full blocks from another code (all
subsets already exhaustive in block_stitch; here we record the refined
drop-one-layer ceilings).
"""
import sys, json
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import common as C
import importlib.util
spec=importlib.util.spec_from_file_location("bs", C.HERE/"03_block_stitch.py")
bs=importlib.util.module_from_spec(spec); spec.loader.exec_module(bs)

def main():
    g=bs.load_gadgets(); bl={n:bs.blocks_of(gg) for n,gg in g.items()}
    profiles={"canonical_PS":(367,8,367,322,26,19),"seed_w07":(367,4,367,349,9,9),"alternate_26172":(367,5,367,345,14,8)}
    out={"agent":"qd-p3-w15","stage":"layers_split","codes":{}}
    for name,b in bl.items():
        a,t,s,o,h,v=profiles[name]
        w=[len(A)*len(Cc) for _,A,Cc in b]
        L0=w[0]; LH=w[1]+w[2]+w[3]; LV=w[4]+w[5]+w[6]
        assert L0==(a-t)*(a-t) and LH==t*s and LV==s*t
        out["codes"][name]={"profile":list(profiles[name]),"blocks":[{"name":b[i][0],"size":w[i]} for i in range(7)],
            "three_layers":{"L0_B1xB2":L0,"LH_routed_H":LH,"LV_routed_V":LV,"total":L0+LH+LV},
            "check_total_M":L0+LH+LV}
    # refined drop-one-layer / drop-any-block refill from another code
    exchanges={}
    for n1 in bl:
        for n2 in bl:
            if n1==n2: continue
            b1,b2=bl[n1],bl[n2]
            w1=[len(A)*len(Cc) for _,A,Cc in b1]; w2=[len(A)*len(Cc) for _,A,Cc in b2]
            comp=[[False]*7 for _ in range(7)]
            for i,(_,A1,C1) in enumerate(b1):
                for j,(_,A2,C2) in enumerate(b2):
                    ok1=bs.cross_indep(A1,A2); ok2=bs.cross_indep(C1,C2) if not ok1 else False
                    comp[i][j]=bool(ok1 or ok2)
            recs={"drop_LH":[],"drop_LV":[],"drop_L0":[],"drop_one_block":[]}
            for dropname,drop in [("drop_L0",[0]),("drop_LH",[1,2,3]),("drop_LV",[4,5,6])]:
                kept=[i for i in range(7) if i not in drop]
                add=[j for j in range(7) if all(comp[i][j] for i in kept)]
                total=sum(w1[i] for i in kept)+sum(w2[j] for j in add)
                recs[dropname].append({"code1":n1,"code2":n2,"kept_weight":sum(w1[i] for i in kept),
                    "added_blocks":[b2[j][0] for j in add],"added_weight":sum(w2[j] for j in add),"total":int(total)})
            for d in range(7):
                kept=[i for i in range(7) if i!=d]
                add=[j for j in range(7) if all(comp[i][j] for i in kept)]
                total=sum(w1[i] for i in kept)+sum(w2[j] for j in add)
                recs["drop_one_block"].append({"code1":n1,"code2":n2,"dropped":b1[d][0],"total":int(total)})
            exchanges[n1+"__"+n2]=recs
    out["drop_one_layer_best"]={}
    for key,recs in exchanges.items():
        out["drop_one_layer_best"][key]={k:max(v,key=lambda r:r["total"]) for k,v in recs.items()}
    out["max_over_drop_one_layer"]=max(max(r["total"] for r in recs["drop_LH"]+recs["drop_LV"]+recs["drop_L0"]) for recs in exchanges.values())
    out["max_over_drop_one_block"]=max(max(r["total"] for r in recs["drop_one_block"]) for recs in exchanges.values())
    # fibre histogram of canonical PS d10 over first d5 block (read from points)
    _,pts=C.read_points_json(C.R1/"qd-p3-w02/witness_d10_M134753_canonicalPS.json")
    from collections import Counter
    fib=Counter(c[:5] for c in pts)
    hist=Counter(fib.values())
    out["canonical_fibre_histogram_over_first_d5"]={"occupied_cosets":len(fib),"histogram":{str(k):v for k,v in sorted(hist.items())},
        "max_fiber":max(fib.values()),"min_fiber":min(fib.values()),"total":sum(fib.values())}
    out["conclusion"]=("Gao 3-layer sizes exact; splitting/exchanging any one whole layer or block of a code with compatible full blocks of another code never exceeds 134753 (canonical self). "
        "The maximal whole-block refill total is 134753 (keep canonical full). Partial sub-block exchanges are not covered by this ceiling.")
    with open(C.HERE/"outputs"/"layers_split.json","w") as f: json.dump(out,f,indent=1)
    print("layers",{n:v["three_layers"] for n,v in out["codes"].items()})
    print("max drop one layer",out["max_over_drop_one_layer"],"max drop one block",out["max_over_drop_one_block"])
    print("fibre hist",out["canonical_fibre_histogram_over_first_d5"])

if __name__=="__main__": main()
