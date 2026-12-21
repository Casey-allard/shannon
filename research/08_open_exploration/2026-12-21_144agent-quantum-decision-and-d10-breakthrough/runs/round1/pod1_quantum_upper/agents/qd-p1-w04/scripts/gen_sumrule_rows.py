#!/usr/bin/env python3
"""Generate and save the 188 unique sum-rule candidate rows + zero columns."""
from __future__ import annotations
import sys, json, time
from pathlib import Path
import numpy as np
import scipy.sparse as sp
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import common_clean as CC

def main():
    t0=time.time()
    CL, orb, layout = CC.build_model(11)
    zinfo = CC.zero_columns_info(CL, orb, layout)
    print("zero columns:", zinfo["total_columns"], "time", time.time()-t0, flush=True)
    rows, labels, families, fam_counts = CC.build_sumrule_rows(CL, orb, layout, verbose=True)
    n = layout["npar"]
    # save as COO int32
    rr=[]; cc=[]; vv=[]
    for i,row in enumerate(rows):
        for c,v in row.items():
            rr.append(i); cc.append(int(c)); vv.append(int(v))
    np.savez_compressed(CC.OUT / "sumrule_candidates.npz",
        row=np.array(rr,dtype=np.int32), col=np.array(cc,dtype=np.int32),
        val=np.array(vv,dtype=np.int32), shape=np.array([len(rows), n],dtype=np.int64))
    meta={"n_rows":len(rows),"n_cols":n,"families":fam_counts,"labels":labels,
          "family":families,"zero_columns_info":zinfo}
    (CC.OUT / "sumrule_candidates_meta.json").write_text(json.dumps(meta,indent=1))
    print("saved",len(rows),"rows; nnz",len(vv),"time",time.time()-t0)

if __name__=="__main__":
    main()
