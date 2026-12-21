#!/usr/bin/env python3
"""Phase6 w1 diagnostic symmetric 56-var rank scan for remaining candidates.
Records max distinct-equation rank (40x56) and full maps-only rank (64x84 at
the symmetric lifted point); numeric diagnostics only.
"""
import sys, os, json, time
sys.dont_write_bytecode=True
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
import numpy as np
from scipy.optimize import least_squares
import sym_krawczyk40 as S

def main():
    names=sys.argv[1:] or ["E77_6","E77_13","E77_16","E77_24","E77_28","F567_O34"]
    out_path=os.path.join(HERE,"..","outputs","sym_rank_scan.json")
    out={}
    for name in names:
        T,swap,supp=S.get_candidate(name); rows40=S.sym_rows(swap)
        rng=np.random.default_rng(20261221 + abs(hash(name))%10007)
        hist={}; maxr=0; bestres=1e9; fullmax=0; runs=[]; t0=time.time()
        for s in range(12):
            x0=rng.normal(scale=0.8,size=56)
            try:
                sol=least_squares(lambda x:S.residual(x,T,swap),x0,jac=lambda x:S.jac_float(x,T,swap,supp),
                                  method='trf',max_nfev=250,ftol=1e-13,xtol=1e-13,gtol=1e-13)
            except Exception as e:
                runs.append({"seed":s,"error":str(e)}); continue
            res=float(np.max(np.abs(sol.fun)))
            J=S.jac_float(sol.x,T,swap,supp)
            sv=np.linalg.svd(J[rows40,:],compute_uv=False)
            rk=int(np.sum(sv>1e-7*sv[0])) if sv[0]>0 else 0
            hist[rk]=hist.get(rk,0)+1
            svf=np.linalg.svd(J,compute_uv=False)
            rkf=int(np.sum(svf>1e-7*svf[0])) if svf[0]>0 else 0
            fullmax=max(fullmax,rkf)
            runs.append({"seed":s,"residual":res,"rank40":rk,"full84":rkf})
            if rk>maxr or (rk==maxr and res<bestres): maxr=rk; bestres=res
            print(name,"seed",s,"res",res,"rank40",rk,"full84",rkf,flush=True)
        out[name]={"hist":{str(k):v for k,v in hist.items()},"max_rank40":maxr,"max_full84":fullmax,
                   "best_res_at_max":bestres,"runs":runs,"seconds":time.time()-t0}
        with open(out_path,"w") as fh: json.dump(out,fh,indent=1)
        print("DONE",name,out[name]["max_rank40"],out[name]["max_full84"],flush=True)
if __name__=="__main__": main()
