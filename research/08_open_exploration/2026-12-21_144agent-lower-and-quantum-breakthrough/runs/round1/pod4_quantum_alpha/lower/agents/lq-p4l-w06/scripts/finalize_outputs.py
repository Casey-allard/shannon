#!/usr/bin/env python3
"""Merge the r=7 cyclic-covariant run into hcovariant.json (the second run
overwrote the JSON with r=6,8,9,10 but the r=7 arrays and log survived), verify
saved arrays against residuals, and write outputs/MANIFEST.json with sha256."""
import hashlib, json, os, re
from pathlib import Path
import numpy as np
import structlib as S

def sha(path):
    h=hashlib.sha256()
    with open(path,'rb') as f:
        for b in iter(lambda: f.read(1<<20), b''): h.update(b)
    return h.hexdigest()

def main():
    out=S.OUTDIR
    hp=out/"hcovariant.json"
    with open(hp) as f: H=json.load(f)
    have=set((r["r"],tuple(r["dir"]),r.get("restart",0)) for r in H["runs"])
    # parse r7 log
    pat=re.compile(r"r=7 dir=\((\d), (\d)\) rs=(\d+) best_Fo=([0-9.eE+-]+) cross_max=([0-9.eE+-]+) frame_max=([0-9.eE+-]+)")
    text=(out/"hcovariant_r7.log").read_text()
    r7_by_dir={}
    for m in pat.finditer(text):
        d=(int(m.group(1)),int(m.group(2))); rec={"r":7,"dir":list(d),"restart":int(m.group(3)),
            "steps_logged":200,"lr":0.02,"best_Fo":float(m.group(4)),
            "cross_max_logged":float(m.group(5)),"frame_max_logged":float(m.group(6)),
            "source":"reconstructed from outputs/hcovariant_r7.log after JSON overwrite; arrays preserved"}
        r7_by_dir[d]=rec
    # attach recomputed residual diagnostics from preserved npz arrays
    added=0
    for d,rec in sorted(r7_by_dir.items()):
        if (7,d,0) in have: continue
        tag=f"r7_d{d[0]}{d[1]}_s0"
        npz=out/f"hcov_best_{tag}.npz"
        if not npz.exists(): raise SystemExit(f"missing {npz}")
        z=np.load(npz); W=z["W"]
        rr=S.residuals([W[i] for i in range(W.shape[0])])
        rec.update({"residuals_best_W":rr,"best_W_npz":npz.name,
                    "best_W_hash":S.c7sq.hash_array(W),"recomputed_Fo":rr["Fo"]})
        H["runs"].append(rec); added+=1
    H["runs"].sort(key=lambda x:(x["r"],tuple(x["dir"]),x.get("restart",0)))
    H["best_Fo"]=float(min(x["best_Fo"] for x in H["runs"]))
    H["r7_log_reconstruction_added"]=added
    with open(hp,'w') as f: json.dump(H,f,indent=2)
    # manifest
    files=[]
    for p in sorted(out.iterdir()):
        if p.name=="MANIFEST.json": continue
        files.append({"name":p.name,"bytes":p.stat().st_size,"sha256":sha(p)})
    scripts=[]
    for p in sorted((S.AGENT_DIR/"scripts").iterdir()):
        if p.suffix==".py":
            scripts.append({"name":p.name,"sha256":sha(p)})
    man={"agent":"lq-p4l-w06","pod":"pod4_lower",
         "outputs":files,"scripts":scripts,
         "note":"All arrays are best numerical candidates per ansatz; NONE is a feasible witness (all Fo>0)."}
    # summary per family
    def best_by_r(runs,key="r"):
        b={}
        for x in runs:
            r=x[key]; b[r]=min(b.get(r,float("inf")),x["best_Fo"])
        return {str(k):v for k,v in sorted(b.items())}
    with open(out/"translation_covariant.json") as f: TC=json.load(f)
    with open(out/"sparse_orthonormal.json") as f: SP=json.load(f)
    tc_runs=[{"r":x["r"],"best_Fo":x.get("best_Fo",x.get("Fo"))} for x in TC["runs"]]
    summ={"translation_covariant":best_by_r(tc_runs),
          "hcovariant":best_by_r(H["runs"]),
          "sparse_orthonormal":best_by_r(SP["runs"])}
    with open(out/"summary.json",'w') as f: json.dump(summ,f,indent=2)
    files=[]
    for p in sorted(out.iterdir()):
        if p.name=="MANIFEST.json": continue
        files.append({"name":p.name,"bytes":p.stat().st_size,"sha256":sha(p)})
    man["outputs"]=files
    with open(out/"MANIFEST.json",'w') as f: json.dump(man,f,indent=2)
    print(json.dumps(summ,indent=2))
if __name__=="__main__": main()
