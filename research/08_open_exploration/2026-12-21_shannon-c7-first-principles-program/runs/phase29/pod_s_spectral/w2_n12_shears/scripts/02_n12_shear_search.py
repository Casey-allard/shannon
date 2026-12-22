#!/usr/bin/env python3
r"""Phase29: n12 shears K=K9+span{(u,L)}, L=(1,2,3); random sample + hillclimb for min R2/Rphi."""
import itertools,json,math,sys,time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"; sys.path.insert(0,str(HERE)); import trie_lib as T
P=7; L=(1,2,3)
D3=list(itertools.product([0,1,6],repeat=3)); D3by=[[] for _ in range(P)]
for d in D3: D3by[sum(L[i]*d[i] for i in range(3))%P].append(d)
setup=json.load(open(OUT/'01_setup_n9.json'))
out={'construction':'K12=K9x0+span{(u,L)}, L=(1,2,3), all u cosets mod K9 (7^6=117649 per K9) are hitting; sampled/hillclimbed','L':list(L),'D3_counts':[len(x) for x in D3by],'keys':{}}
def make_eval(rows,free):
    D9K=T.D_kernel(rows,9)
    def ev(u):
        D=[]
        for d9 in D9K:
            c=sum(u[i]*d9[i] for i in range(9))%P; tgt=(-c)%P
            for d3 in D3by[tgt]: D.append(tuple(d9)+d3)
        r=T.eval_D(D); return r
    return D9K,ev
rng=np.random.default_rng(20261229)
for nm,rec in setup.items():
    rows=rec['rows']; free=rec['free']; D9K,ev=make_eval(rows,free); t0=time.time()
    def evfree(vals):
        u=[0]*9
        for idx,val in zip(free,vals): u[idx]=int(val)%P
        return u,ev(u)
    u0,r0=evfree([0]*6)
    key={'rows':rows,'free':free,'D9K6size':len(D9K),'n9_direct':rec['n9_direct'],'u0':{'u':u0,'R2':r0['R2'],'R_phi':r0['R_phi'],'R_J':r0['R_J'],'Dsize':r0['Dsize']}}
    best={'R2':(r0['R2'],list(u0),[0]*6),'R_phi':(r0['R_phi'],list(u0),[0]*6),'R_J':(r0['R_J'],list(u0),[0]*6)}
    count_eval=1
    # random samples: full free, first-six-supported, small sparse
    free_first=[k for k,i in enumerate(free) if i<6]
    samples=[]
    for _ in range(800): samples.append(rng.integers(0,P,size=6).tolist())
    for _ in range(400):
        v=[0]*6
        for k in free_first: v[k]=int(rng.integers(0,P))
        samples.append(v)
    for _ in range(400):
        v=[0]*6; k=int(rng.integers(0,6)); v[k]=int(rng.integers(0,P)); samples.append(v)
    for v in samples:
        u,r=evfree(v); count_eval+=1
        for obj in ['R2','R_phi','R_J']:
            if r[obj]<best[obj][0]: best[obj]=(r[obj],u,list(v))
    # hillclimb from best and u0 for R2 and R_phi
    for obj in ['R2','R_phi']:
        for start in [best[obj][2],[0]*6]:
            v=list(start); u,r=evfree(v); cur=r[obj]
            for step in range(40):
                improved=False
                for k in range(6):
                    old=v[k]
                    for val in range(P):
                        if val==old: continue
                        v2=v[:]; v2[k]=val; u2,r2=evfree(v2); count_eval+=1
                        if r2[obj]<cur-1e-15:
                            cur=r2[obj]; v=v2; u=u2; r=r2; improved=True
                            if r2[obj]<best[obj][0]: best[obj]=(r2[obj],u2,list(v2))
                            break
                    if improved: break
                if not improved: break
    key['best']={obj:{'value':best[obj][0],'u':best[obj][1],'free_vals':best[obj][2]} for obj in ['R2','R_phi','R_J']}
    key['evals']=count_eval; key['seconds']=round(time.time()-t0,1)
    out['keys'][nm]=key
    print(nm,'D9K',len(D9K),'u0 R2',r0['R2'],'Rphi',r0['R_phi'],'| best R2',best['R2'][0],'best Rphi',best['R_phi'][0],'best RJ',best['R_J'][0],'evals',count_eval,'sec',key['seconds'],flush=True)
    with open(OUT/'02_n12_shear_search.json','w') as f: json.dump(out,f,indent=2)
print('DONE',flush=True)
