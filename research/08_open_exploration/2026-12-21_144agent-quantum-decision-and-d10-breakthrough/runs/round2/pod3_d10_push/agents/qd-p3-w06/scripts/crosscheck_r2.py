"""Exact within-fibre independence (distinct fibre classes) and
cross-independence for every confusable occupied coset pair of a witness."""
import json, sys, argparse, time
from pathlib import Path
HERE = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(HERE / "scripts"))
from r2_common import build_struct
def conf(a,b):
    return all(min((a[k]-b[k])%7,(b[k]-a[k])%7)<=1 for k in range(5))
def independent(P):
    P=list(P)
    for i in range(len(P)):
        for j in range(i+1,len(P)):
            if conf(P[i],P[j]): return False
    return True
def cross(A,B):
    for a in A:
        for b in B:
            if conf(a,b): return False
    return True
def main():
    ap=argparse.ArgumentParser(); ap.add_argument("--witness",required=True); ap.add_argument("--tag",required=True)
    args=ap.parse_args(); t=time.time()
    raw=Path(args.witness).read_text(); pts=[tuple(x) for x in json.loads(raw)["points"]]
    S=build_struct(pts)
    for k,F in enumerate(S["classes"]):
        assert independent(F), ("class not independent",k)
    bad=0; pairs=0
    for c in S["occ"]:
        for cp in S["adj"][c]:
            if c<cp:
                pairs+=1
                if not cross(S["fibers"][c],S["fibers"][cp]): bad+=1
    out={"tag":args.tag,"M":len(pts),"distinct_classes":len(S["classes"]),"class_sizes":S["sizes"],
         "confusable_pairs":pairs,"bad_pairs":bad,"within_fibre_classes_independent":True,"elapsed_s":round(time.time()-t,1)}
    (HERE/"outputs"/f"crosscheck_{args.tag}.json").write_text(json.dumps(out,indent=1))
    print(out)
if __name__=="__main__": main()
