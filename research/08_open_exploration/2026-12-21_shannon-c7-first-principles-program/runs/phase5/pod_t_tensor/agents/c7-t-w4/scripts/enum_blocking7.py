"""Enumerate all size-7 coordinate-blocking supports O in P3 offdiag (56) and
F357 offdiag (70); classify those containing a monomial hyperedge E_D vs
escape-free.  Blocking constraints: for each 4-subset W, O hits B_W (non-diag
P3/F357 triples inside W^3)."""
import sys; sys.dont_write_bytecode=True
import os,json,itertools,time
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
ROOT=os.path.abspath(os.path.join(HERE,'..','..','..','..','..'))
P=7
def setup(which):
    if which=='p3':
        off=[t for t in itertools.product(range(P),repeat=3) if not(t[0]==t[1]==t[2])
             and ((t[1]-t[0])%P in (0,1,6)) and ((t[2]-t[0])%P in (0,1,6))]
        p=os.path.join(ROOT,'phase0','pod_t_tensor','agents','c7-t-w4','outputs','p3_degeneration_matchings.json')
        with open(p) as fh: d=json.load(fh)
        Ds=[[tuple(x) for x in D] for D in d['D']]
    else:
        off=[]
        for a in range(P):
            for b in range(P):
                if (b-a)%P not in (0,1,6): continue
                for c in range(P):
                    if (c-a)%P in (0,1,6) or (c-b)%P in (0,1,6):
                        if not(a==b==c): off.append((a,b,c))
        p=os.path.join(ROOT,'phase1','pod_t_tensor','agents','c7-t-w4','outputs','enum77_F357.json')
        with open(p) as fh: d=json.load(fh)
        Ds=[tuple(tuple(x) for x in D) for D in d['feasible_D']]
    off=sorted(set(off)); idx={t:i for i,t in enumerate(off)}
    he=sorted(set(frozenset(t for t in D if not(t[0]==t[1]==t[2])) for D in Ds),key=lambda e:(len(e),sorted(e)))
    Ws=list(itertools.combinations(range(P),4))
    Brow=[]
    for W in Ws:
        row=np.zeros(len(off))
        for t in off:
            if all(x in W for x in t): row[idx[t]]=1
        Brow.append(row)
    return off,idx,he,np.array(Brow)

def main():
    out={}
    for which in ('p3','77'):
        t0=time.time(); off,idx,he,B=setup(which); n=len(off)
        # base constraints: blocking rows >=1, sum x =7
        Arows=[row for row in B]; lb=[1]*len(B); ub=[np.inf]*len(B)
        Arows.append(np.ones(n)); lb.append(7); ub.append(7)
        cuts=[]; sols=[]
        while True:
            if cuts:
                A=np.vstack([np.array(Arows),np.array(cuts)])
                lb2=np.array(lb+[ -np.inf ]*len(cuts))
                ub2=np.array(ub+[len(c)-1 for c in cuts])
            else:
                A=np.array(Arows); lb2=np.array(lb); ub2=np.array(ub)
            res=milp(c=np.ones(n),integrality=np.ones(n),bounds=Bounds(0,1),
                     constraints=LinearConstraint(A,lb=lb2,ub=ub2),options={'time_limit':30})
            if res.x is None or res.status!=0:
                print(which,'enumeration stop status',res.status,res.message,'count so far',len(sols),flush=True)
                break
            x=(res.x>0.5).astype(int)
            O=frozenset(off[i] for i in range(n) if x[i])
            sols.append(O)
            cuts.append(x)
            if len(sols)%100==0: print(which,'sols',len(sols),'time',round(time.time()-t0,1),flush=True)
            if len(sols)>5000: print('cap reached');break
        # classify
        contain=0; escape=0; contain_list=[]; escape_list=[]
        for O in sols:
            has=any(set(e)<=set(O) for e in he)
            if has: contain+=1; contain_list.append(O)
            else: escape+=1; escape_list.append(O)
        print(which,'total size7 blocking',len(sols),'contain E_D',contain,'escape-free',escape,'time',round(time.time()-t0,1),flush=True)
        out[which]={"offdiag_size":n,"num_size7_blocking":len(sols),"num_containing_E_D":contain,
                    "num_escape_free":escape,
                    "solutions":[{"O":[list(t) for t in sorted(O)],"contains_E_D":any(set(e)<=set(O) for e in he)} for O in sols]}
        with open(os.path.join(HERE,'..','outputs',f'enum_blocking7_{which}.json'),'w') as fh: json.dump(out[which],fh,indent=1)
if __name__=='__main__': main()
