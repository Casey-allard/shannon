"""Find small coordinate-blocking P3/77 escape supports:
O subset of offdiag allowed triples such that
 (a) for every 4-subset W of vertices, O contains some non-diagonal t in W^3
     (so coordinate projection onto W is NOT a D4 certificate), and
 (b) O contains no monomial-degeneration hyperedge E_D (escape-free).
We solve ILPs with random weights and collect distinct supports."""
import sys; sys.dont_write_bytecode=True
import os,json,itertools,time
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
ROOT=os.path.abspath(os.path.join(HERE,'..','..','..','..','..'))
P=7
def load_off_he(which):
    if which=='p3':
        off=[t for t in itertools.product(range(P),repeat=3) if not(t[0]==t[1]==t[2])
             and ((t[1]-t[0])%P in (0,1,6)) and ((t[2]-t[0])%P in (0,1,6))]
        p=os.path.join(ROOT,'phase0','pod_t_tensor','agents','c7-t-w4','outputs','p3_degeneration_matchings.json')
        with open(p) as fh: d=json.load(fh)
        Ds=[[tuple(x) for x in D] for D in d['D']]
    else:
        allowed=set()
        for a in range(P):
            for b in [(a-1)%P,a,(a+1)%P]:
                for c in [(a-1)%P,a,(a+1)%P]:
                    t=(a,b,c); allowed.add(t)
                # F357: b closed a and (c closed a or c closed b)
        off=[]
        for a in range(P):
            for b in range(P):
                if (b-a)%P not in (0,1,6): continue
                for c in range(P):
                    if (c-a)%P in (0,1,6) or (c-b)%P in (0,1,6):
                        t=(a,b,c)
                        if not(a==b==c): off.append(t)
        p=os.path.join(ROOT,'phase1','pod_t_tensor','agents','c7-t-w4','outputs','enum77_F357.json')
        with open(p) as fh: d=json.load(fh)
        Ds=[tuple(tuple(x) for x in D) for D in d['feasible_D']]
    off=sorted(set(off))
    he=sorted(set(frozenset(t for t in D if not(t[0]==t[1]==t[2])) for D in Ds),key=lambda e:(len(e),sorted(e)))
    return off,he

def search(which,trials=25,seed=1):
    off,he=load_off_he(which); off=sorted(off); idx={t:i for i,t in enumerate(off)}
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
    A=np.array(rows); lb=np.array(lb); ub=np.array(ub)
    rng=np.random.default_rng(seed)
    found={}
    for trial in range(trials):
        c=np.ones(len(off)) if trial==0 else 0.3+rng.random(len(off))
        res=milp(c=c,integrality=np.ones(len(off)),bounds=Bounds(0,1),
                 constraints=LinearConstraint(A,lb=lb,ub=ub),options={'time_limit':25})
        if res.x is None: continue
        O=frozenset(off[i] for i in range(len(off)) if res.x[i]>0.5)
        # canonicalise under D7 x mode perms? just store distinct
        if O not in found:
            found[O]=(trial,float((c*np.array([1 if off[i] in O else 0 for i in range(len(off))])).sum()))
    return off,he,found

if __name__=='__main__':
    out={}
    for which in ('p3','77'):
        t0=time.time(); off,he,found=search(which,trials=30,seed=20261221 if which=='p3' else 20261222)
        hist={}
        for O in found: hist[len(O)]=hist.get(len(O),0)+1
        print(which,'distinct blocking escape supports',len(found),'sizes',hist,'time',round(time.time()-t0,1),flush=True)
        out[which]={"offdiag_size":len(off),"num_supports":len(found),"size_hist":hist,
                    "supports":[{"size":len(O),"O":[list(t) for t in sorted(O)]} for O in sorted(found,key=lambda x:(-len(x),sorted(x)))]}
        with open(os.path.join(HERE,'..','outputs',f'coord_blocking_{which}.json'),'w') as fh: json.dump(out[which],fh,indent=1)
