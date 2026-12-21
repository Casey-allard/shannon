import pickle, time, json, sys
from pathlib import Path
from pool_analysis import analyze_factor, OUT
for d in [int(x) for x in sys.argv[1:]] or [4,5,6,7]:
    t0=time.time()
    res=analyze_factor(d)
    # keep one representative per type: convert type_rep sig keys via str
    reps={}
    for sig,info in res["type_rep"].items():
        reps[str(sig)]={"adj":info["adj"],"q":[list(p) for p in info["qpts"]],"R":list(info["R"]),"odd":info["odd"]}
    with open(OUT/f"pool_types_d{d}.pkl","wb") as f:
        pickle.dump({"d":d,"reps":reps,"num_types":len(reps),"alpha_gt_r":res["alpha_gt"]},f)
    print("saved types d",d,"n",len(reps),"time",round(time.time()-t0,1),flush=True)
