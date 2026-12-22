#!/usr/bin/env python3
"""Exact exhaustive rank1 functional optimization F(a)=sum p_B(y) w_A(a.y)
for outer A in {n21,n12} and sources B with d_eff<=7 (n3,n6,n9,n12,n21).
w_A(c)=R_A(0)-R_A(c*t_A) (positive at c=+-1)."""
import json, sys, time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent
MEMBER=HERE.parent
P97=MEMBER.parents[3]/"phase97"/"pod_e_entropy"/"members"/"c7-e-w1"/"scripts"
sys.path.insert(0,str(P97))
import lib96 as L
OUT=MEMBER/"resume_outputs"; OUT.mkdir(exist_ok=True)

def main():
    t0=time.time(); res={}
    tabs={A:L.scalar_coset_table(A) for A in ("n21","n12")}
    for A in ("n21","n12"):
        w=(tabs[A][0]-tabs[A]).astype(np.float64)
        res[A]={"tab":[float(x) for x in tabs[A]],"w":[float(x) for x in w]}
        for nm in ("n3","n6","n9","n12","n21"):
            B=L.build_B(nm)
            if B["d_eff"]>7:
                print(A,nm,"skip d",B["d_eff"]); continue
            F=L.rank1_objective_all(B,tabs[A]).real
            N=F.size
            # coordinate values
            digs=np.column_stack([(np.arange(N)//(7**i))%7 for i in range(B["d_eff"])])
            coordv=[]
            for j in range(B["d_eff"]):
                inds=np.flatnonzero(digs[:,j]==1)
                # all coordinate multiples c e_j -> same pnz; F at any c nonzero equal? not necessarily for nonsymmetric w; w even so same
                coordv.append(float(F[inds[0]]))
            k=int(np.argmax(F)); best=F[k]
            a=digs[k].tolist()
            # distribution mu for best a
            zmat=(B["D"][:,B["piv"]].astype(np.int64)%7)
            c=(zmat@np.array(a,dtype=np.int64))%7
            mu=np.array([float(B["p"][c==v].sum()) for v in range(7)])
            coord_best=max(coordv)
            rec=dict(d=B["d_eff"],N=int(N),best_F=float(best),best_a=a,best_mu=mu.tolist(),
                     coord_F=coordv,coord_best=float(coord_best),
                     improved=bool(best>coord_best+1e-15),
                     R_new=float(B["R_phi"]+tabs[A][0]+best),
                     R_coord=float(B["R_phi"]+tabs[A][0]+coord_best))
            res[A][nm]=rec
            print(A,nm,"d",B["d_eff"],"bestF",float(best),"coordF",float(coord_best),
                  "IMPROVED" if rec["improved"] else "coord-best","a",a,"mu",[round(float(x),6) for x in mu],flush=True)
    (OUT/"03_exact_gain.json").write_text(json.dumps(res,indent=1))
    print("elapsed",round(time.time()-t0,2))
if __name__=="__main__": main()
