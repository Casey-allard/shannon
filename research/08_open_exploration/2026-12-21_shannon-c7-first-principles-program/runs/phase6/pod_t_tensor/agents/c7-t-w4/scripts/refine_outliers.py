"""Extra-high-budget refinement for outliers and unrefined flags of extended screen."""
import sys; sys.dont_write_bytecode=True
import os,json,time,itertools
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
ROOT=os.path.abspath(os.path.join(HERE,'..','..','..','..','..'))
P2=os.path.join(ROOT,'phase2','pod_t_tensor','agents','c7-t-w4','scripts')
P4=os.path.join(ROOT,'phase4','pod_t_tensor','agents','c7-t-w4')
for q in (P2,os.path.join(P4,'scripts')): sys.path.insert(0,q)
from lib_p2 import P, build_tensor, load_hyperedges, random_max_escape
from d4_fail_lib import solve
OUT=os.path.join(HERE,'..','outputs')
P4OUT=os.path.join(P4,'outputs')
def rebuild_alg(name):
    import re
    m=re.match(r'alg_(p3|77)_(\d+)_(\w+)$',name)
    which,si,kind=m.group(1),int(m.group(2)),m.group(3)
    d=json.load(open(os.path.join(P4OUT,f'coord_blocking_{which}.json')))
    O=[tuple(t) for t in d['supports'][si]['O']]
    def coef(t):
        i,j,k=t
        if kind=='prod_linear': return (i+1)*(j+1)*(k+1)
        if kind=='poly_ijk': return 1+i*j*k
        if kind=='det_moment': return (j-i)*(k-i)*(k-j)
        if kind=='paley_char':
            qr={1,2,4}; chi=lambda x:0 if x%7==0 else (1 if x%7 in qr else -1)
            return chi(j-i)*chi(k-i)
        if kind=='legendre_sum':
            qr={1,2,4}; chi=lambda x:0 if x%7==0 else (1 if x%7 in qr else -1)
            return chi(i+j+k)
        return 1
    T=build_tensor({t:coef(t) for t in O}); A=np.zeros((P,P,P))
    for t,v in T.items(): A[t]=float(v)
    return A
def rebuild_all_candidates():
    rng=np.random.default_rng(20261223); cands={}
    H77=json.load(open(os.path.join(ROOT,'phase1','pod_t_tensor','agents','c7-t-w4','outputs','hitting77.json')))
    O34=[tuple(t) for t in H77['O_max_degeneration_free']]
    off,he,sup=load_hyperedges('p3'); off=list(off)
    m77=json.load(open(os.path.join(ROOT,'phase2','pod_t_tensor','agents','c7-t-w4','outputs','escape77_milp.json')))['supports']
    # replicate RNG calls: coordblock random coeffs
    for which in ('p3','77'):
        d=json.load(open(os.path.join(P4OUT,f'coord_blocking_{which}.json')))
        for si,s in enumerate(d['supports']):
            O=[tuple(t) for t in s['O']]
            for ci in range(3):
                vals=rng.choice([-3,-2,-1,1,2,3],size=len(O))
    for i in range(25):
        O=random_max_escape(off,he,rng)
        _=rng.choice([-2,-1,1,2])
    for i,x in enumerate(m77):
        O=set(tuple(t) for t in x['O'])
        for rep in range(2):
            vals=rng.choice([-2,-1,1,2])
            if i==30 and rep==1:
                T=build_tensor({t:int(v) for t,v in zip(O,vals)})
                A=np.zeros((P,P,P))
                for t,v in T.items(): A[t]=float(v)
                cands['77rec30_rnd1']=A
            elif i==30:
                pass
    return cands
def main():
    screen=json.load(open(os.path.join(OUT,'extend_screen_full.json')))
    ref=json.load(open(os.path.join(OUT,'refine_all.json')))
    names=[]
    # unrefined flags
    for x in screen['flagged']:
        if x['name'] not in ref and x['name'] not in names: names.append(x['name'])
    # outliers from refine_all above 1e-11
    for k,v in ref.items():
        val=v.get('best_rms_10starts',v.get('best_rms_12starts',0))
        if val>1e-11 and k not in names: names.append(k)
    print('names to refine extra',names,flush=True)
    res={}
    for name in names:
        if name.startswith('alg_'):
            A=rebuild_alg(name)
        else:
            cands=rebuild_all_candidates(); A=cands[name]
        t0=time.time(); rms,x=solve(A,starts=20,seed=4242,max_nfev=500)
        res[name]={'best_rms_20starts':rms,'time':round(time.time()-t0,1)}
        print('EXTRA',name,'rms',rms,'time',round(time.time()-t0,1),flush=True)
        json.dump(res,open(os.path.join(OUT,'refine_outliers.json'),'w'),indent=1)
if __name__=='__main__': main()
