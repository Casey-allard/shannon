"""Enumerate escape-free size-7 coordinate-blocking supports in P3 offdiag and
F357 offdiag via MILP no-good cuts with escape constraints included."""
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
    rows=[]; lb=[]; ub=[]
    for W in Ws:
        row=np.zeros(len(off))
        for t in off:
            if all(x in W for x in t): row[idx[t]]=1
        rows.append(row); lb.append(1); ub.append(np.inf)
    for e in he:
        row=np.zeros(len(off))
        for t in e: row[idx[t]]=1
        rows.append(row); lb.append(-np.inf); ub.append(len(e)-1)
    rows.append(np.ones(len(off))); lb.append(7); ub.append(7)
    return off,he,np.array(rows),np.array(lb),np.array(ub)

def main():
    for which in ('p3','77'):
        t0=time.time(); off,he,A,lb,ub=setup(which); n=len(off); cuts=[]; sols=[]
        while True:
            if cuts:
                AA=np.vstack([A,np.array(cuts)]); ll=np.concatenate([lb,np.full(len(cuts),-np.inf)]); uu=np.concatenate([ub,[7-1]*len(cuts)])
            else:
                AA=A; ll=lb; uu=ub
            res=milp(c=np.ones(n),integrality=np.ones(n),bounds=Bounds(0,1),
                     constraints=LinearConstraint(AA,lb=ll,ub=uu),options={'time_limit':30})
            if res.x is None or res.status!=0:
                print(which,'stop',res.status,res.message,'count',len(sols),'time',round(time.time()-t0,1),flush=True);break
            x=(res.x>0.5).astype(int)
            O=frozenset(off[i] for i in range(n) if x[i])
            sols.append(O); cuts.append(x)
            if len(sols)%25==0: print(which,'count',len(sols),'time',round(time.time()-t0,1),flush=True)
            if len(sols)>=2000: print('cap');break
        out={"which":which,"num_escape_free_size7_blocking":len(sols),
             "solutions":[{"O":[list(t) for t in sorted(O)]} for O in sols]}
        with open(os.path.join(HERE,'..','outputs',f'enum_blocking7_escapefree_{which}.json'),'w') as fh: json.dump(out,fh,indent=1)
        print(which,'final',len(sols),'time',round(time.time()-t0,1),flush=True)
if __name__=='__main__': main()
