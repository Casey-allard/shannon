"""Exact MILP over cavity candidates for rectangular domain-wall swaps.
Given two factor deletion pools Q_A, Q_B (induced conflict graphs), the
freed high-d cavity pool is T = Q_A x Q_B (strong product of conflict graphs:
(i,j) conflicts (i',j') iff (i=i' or A-edge) and (j=j' or B-edge)).
We compute alpha(T) exactly with HiGHS and compare to |R_A||R_B|.
"""
import numpy as np, json, sys, time, pickle, ast
from pathlib import Path
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import coo_matrix

HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"

def strong_adj(adjA, adjB, nA, nB):
    """Adjacency bitmasks (Python int) on N=nA*nB vertices."""
    # closed neighborhoods in B as nB-bit masks
    cb=[adjB[j]|(1<<j) for j in range(nB)]
    N=nA*nB
    rows=[0]*N
    # precompute for each A i closed list
    for i in range(nA):
        closeA=[i]
        bits=adjA[i]
        while bits:
            lb=bits&-bits; closeA.append(lb.bit_length()-1); bits^=lb
        for j in range(nB):
            u=i*nB+j
            mask=0
            bj=cb[j]
            for ip in closeA:
                mask |= bj << (ip*nB)
            mask &= ~(1<<u)
            rows[u]=mask
    return rows

def alpha_milp_from_adj(rows, time_limit=30.0):
    N=len(rows)
    if N==0: return {"alpha":0,"status":"empty"}
    # upper-triangle edges
    rs=[]; cs=[]
    for u in range(N):
        bits=rows[u] & ~((1<<(u+1))-1)  # neighbors v>u
        while bits:
            lb=bits&-bits; v=lb.bit_length()-1; bits^=lb
            rs.append(u); cs.append(v)
    if rs:
        E=len(rs)
        rows=np.repeat(np.arange(E),2)
        cols=np.empty(2*E,dtype=np.int64); cols[0::2]=rs; cols[1::2]=cs
        data=np.ones(2*E,dtype=float)
        A=coo_matrix((data,(rows,cols)),shape=(E,N)).tocsr()
    else:
        A=None
    t0=time.time()
    cons=LinearConstraint(A, -np.inf, 1) if A is not None else ()
    res=milp(c=-np.ones(N), integrality=np.ones(N), bounds=Bounds(0,1), constraints=cons,
             options={"time_limit":time_limit,"mip_rel_gap":0.0,"presolve":True})
    dt=time.time()-t0
    return {"alpha":int(round(-res.fun)) if res.x is not None else None,
            "status":int(res.status),"message":str(res.message),"bound":float(res.mip_dual_bound) if hasattr(res,"mip_dual_bound") and res.mip_dual_bound is not None else None,
            "time_s":round(dt,3),"N":N,"edges":len(rs)}

def pool_from_record(rec):
    from pool_analysis import graph_from_pts
    q=[tuple(x) for x in rec["q"]]
    adj=graph_from_pts(q)
    return q,adj

def test_pair(recA,recB,time_limit=30.0):
    qA,adjA=pool_from_record(recA); qB,adjB=pool_from_record(recB)
    nA,nB=len(qA),len(qB)
    rows=strong_adj(adjA,adjB,nA,nB)
    res=alpha_milp_from_adj(rows,time_limit=time_limit)
    base=recA["r"]*recB["r"]
    res.update({"rA":recA["r"],"rB":recB["r"],"nA":nA,"nB":nB,
                "alphaA":recA["alpha"],"alphaB":recB["alpha"],"baseline_R_product":base,
                "gain":(res["alpha"]-base) if res["alpha"] is not None else None})
    return res

def main():
    mode=sys.argv[1] if len(sys.argv)>1 else "jsonl"
    out={}
    if mode=="jsonl":
        # test representative small C5-bearing pools across factors
        recs={}
        for d in [5,6,7]:
            p=OUT/f"c5_small_d{d}.jsonl"
            if p.exists():
                recs[d]=[json.loads(l) for l in p.read_text().splitlines()]
        for dA,dB in [(5,6),(7,5)]:
            if dA not in recs or dB not in recs: continue
            # choose smallest pool per factor (by n) and a couple more
            RA=sorted(recs[dA],key=lambda r:(r["n"],r["r"]))
            RB=sorted(recs[dB],key=lambda r:(r["n"],r["r"]))
            pairs=[(RA[0],RB[0])]
            if len(RA)>1: pairs.append((RA[1],RB[0]))
            if len(RB)>1: pairs.append((RA[0],RB[1]))
            key=f"d{dA}_d{dB}"
            out[key]=[]
            for i,(ra,rb) in enumerate(pairs):
                print("testing pair",key,"rA",ra["r"],"nA",ra["n"],"rB",rb["r"],"nB",rb["n"],flush=True)
                res=test_pair(ra,rb,time_limit=float(sys.argv[2]) if len(sys.argv)>2 else 30.0)
                res["pair_index"]=i
                res["RA"]=ra["R"]; res["RB"]=rb["R"]
                out[key].append(res)
                print(json.dumps(res),flush=True)
        (OUT/"milp_cavity_pairs_jsonl.json").write_text(json.dumps(out,indent=1))
    elif mode=="types":
        types={}
        for d in [4,5,6,7]:
            p=OUT/f"pool_types_d{d}.pkl"
            if not p.exists(): continue
            with open(p,"rb") as f: td=pickle.load(f)
            reps=[]
            for sig,info in td["reps"].items():
                t=ast.literal_eval(sig)
                r=t[0]
                if r>2: continue
                reps.append({"sig":sig,"r":r,"n":len(info["q"]),"alpha":t[-1],"adj":info["adj"],"q":info["q"],"R":info["R"]})
            types[d]=reps
            print("types d",d,len(reps),flush=True)
        out={}
        for dA,dB in [(5,6),(7,5)]:
            if dA not in types or dB not in types: continue
            key=f"types_d{dA}_d{dB}"; out[key]=[]
            for ta in types[dA]:
                for tb in types[dB]:
                    rows=strong_adj(ta["adj"],tb["adj"],ta["n"],tb["n"])
                    res=alpha_milp_from_adj(rows,time_limit=10.0)
                    base=ta["r"]*tb["r"]
                    out[key].append({"sigA":ta["sig"],"sigB":tb["sig"],"rA":ta["r"],"rB":tb["r"],
                                     "nA":ta["n"],"nB":tb["n"],"base":base,"alpha":res["alpha"],
                                     "status":res["status"],"gain":(res["alpha"]-base) if res["alpha"] is not None else None})
            gains=[x["gain"] for x in out[key] if x["gain"] is not None]
            print(key,"pairs",len(out[key]),"max_gain",max(gains) if gains else None,"nonzero",sum(1 for g in gains if g and g>0),flush=True)
        (OUT/"milp_cavity_typepairs.json").write_text(json.dumps(out,indent=1))

if __name__=="__main__":
    main()
