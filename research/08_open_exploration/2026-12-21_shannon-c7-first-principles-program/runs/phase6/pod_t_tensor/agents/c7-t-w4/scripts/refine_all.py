"""Refine all provisional flagged candidates from the extended D4 screen with
higher-budget multi-start least squares; reuse any already-refined Phase-5 results."""
import sys; sys.dont_write_bytecode=True
import os,json,re,time
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
ROOT=os.path.abspath(os.path.join(HERE,'..','..','..','..','..'))
P2=os.path.join(ROOT,'phase2','pod_t_tensor','agents','c7-t-w4','scripts')
P4=os.path.join(ROOT,'phase4','pod_t_tensor','agents','c7-t-w4')
P5OUT=os.path.join(ROOT,'phase5','pod_t_tensor','agents','c7-t-w4','outputs')
for q in (P2,os.path.join(P4,'scripts')): sys.path.insert(0,q)
from lib_p2 import P, build_tensor
from d4_fail_lib import solve
OUT=os.path.join(HERE,'..','outputs')
P4OUT=os.path.join(P4,'outputs')
def coef(kind,t):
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
def rebuild(name):
    m=re.match(r'alg_(p3|77)_(\d+)_(\w+)$',name)
    which,si,kind=m.group(1),int(m.group(2)),m.group(3)
    d=json.load(open(os.path.join(P4OUT,f'coord_blocking_{which}.json')))
    O=[tuple(t) for t in d['supports'][si]['O']]
    T=build_tensor({t:coef(kind,t) for t in O})
    A=np.zeros((P,P,P))
    for t,v in T.items(): A[t]=float(v)
    return A
def main():
    names=[]
    for logp in [os.path.join(P5OUT,'extend_screen.log'), os.path.join(OUT,'extend_screen_full.log')]:
        if os.path.exists(logp):
            for n in re.findall(r"'name': '([^']+)'",open(logp).read()):
                if n not in names: names.append(n)
    old={}
    p5ref=os.path.join(P5OUT,'refine_flags.json')
    if os.path.exists(p5ref): old.update(json.load(open(p5ref)))
    print('total flag names',len(names),'already refined phase5',len(old),flush=True)
    res=dict(old)
    outpath=os.path.join(OUT,'refine_all.json')
    todo=[n for n in names if n not in res]
    for ni,name in enumerate(todo):
        A=rebuild(name); t0=time.time(); rms,x=solve(A,starts=10,seed=1234,max_nfev=350)
        res[name]={'best_rms_10starts':rms,'time':round(time.time()-t0,1)}
        print('REFINE',name,'rms',rms,'time',round(time.time()-t0,1),flush=True)
        with open(outpath,'w') as fh: json.dump(res,fh,indent=1)
    print('done todo',len(todo),'total',len(res),'maxrms',max(v.get('best_rms_10starts',v.get('best_rms_12starts',0)) for v in res.values()),flush=True)
if __name__=='__main__': main()
