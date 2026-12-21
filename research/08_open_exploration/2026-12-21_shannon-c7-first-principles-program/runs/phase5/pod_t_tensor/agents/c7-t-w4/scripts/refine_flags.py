"""Refine candidates flagged by extend_screen with many random starts and
higher iteration budget; report best RMS and whether it drops to ~0."""
import sys; sys.dont_write_bytecode=True
import os,json,re,time
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
ROOT=os.path.abspath(os.path.join(HERE,'..','..','..','..','..'))
P2=os.path.join(ROOT,'phase2','pod_t_tensor','agents','c7-t-w4','scripts')
P4=os.path.join(ROOT,'phase4','pod_t_tensor','agents','c7-t-w4')
for q in (P2,os.path.join(P4,'scripts')): sys.path.insert(0,q)
from lib_p2 import P, build_tensor
from d4_fail_lib import solve
OUT=os.path.join(HERE,'..','outputs')
P4OUT=os.path.join(P4,'outputs')
log=open(os.path.join(OUT,'extend_screen.log')).read()
names=re.findall(r"'name': '([^']+)'",log)
# keep unique flagged names
names=list(dict.fromkeys(names))
print('flagged names',names,flush=True)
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
from d4_fail_lib import solve
res={}
for name in names:
    A=rebuild(name)
    t0=time.time(); rms,x=solve(A,starts=12,seed=777,max_nfev=400)
    print(name,'best RMS 12 starts',rms,'time',round(time.time()-t0,1),flush=True)
    res[name]={"best_rms_12starts":rms,"time":round(time.time()-t0,1)}
with open(os.path.join(OUT,'refine_flags.json'),'w') as fh: json.dump(res,fh,indent=1)
