#!/usr/bin/env python3
import json,os,sys
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import d6_lns as D
HERE=os.path.dirname(os.path.abspath(__file__))
with open(os.path.join(HERE,"witness_d6_M1120_basecopy.json"),encoding="utf-8") as fh:
    o=json.load(fh)
idxs=set(D.encode_pts(o["points"]))
ok,info,pts=D.verify_two_methods(idxs)
out={"path":"witness_d6_M1120_basecopy.json","d":6,"M":len(idxs),"method_A_box_center":"N[x] cap S = {x} for all x in S","method_B_direct_cyclic_pairwise":"passed" if ok else "failed","both_ok":bool(ok),"info":info}
with open(os.path.join(HERE,"best_verification.json"),"w",encoding="utf-8") as fh:
    json.dump(out,fh,indent=1)
print(json.dumps(out))
assert ok
