"""Resume exhaustive Aut(Q)-orbit enumeration of size-22 patterns m in {0,1,2}, sum22,
m0=1, clique constraints.  Seed with all known orbits (w3 json + phase5 our log),
add no-good cuts for all full-orbit images with image[0]=1, then iterate MILP until
infeasible or SAT lift found.  Saves incremental state after each orbit."""
import json,time,sys,itertools,os,numpy as np
from scipy.optimize import milp,LinearConstraint,Bounds
from scipy.sparse import lil_matrix,csr_matrix
sys.path.insert(0,'scripts')
from qh_common import *
import csp_general
P5='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase5/pod_l_lower/members'
W3=P5+'/c7-l-w3/outputs/m22_enumerate.json'
OURLOG=P5+'/c7-l-w1/outputs/enum_orbits_m012.txt'
verts=verts2(); idx={v:i for i,v in enumerate(verts)}; S0set=S0(B_LINES[0])
def gl2():
    for a,b,c,d in itertools.product(range(7),repeat=4):
        if (a*d-b*c)%7!=0: yield (a,b,c,d)
def applyM(M,x):
    a,b,c,d=M; return ((a*x[0]+b*x[1])%7,(c*x[0]+d*x[1])%7)
stabs=[M for M in gl2() if {applyM(M,x) for x in S0set if x!=(0,0)}=={x for x in S0set if x!=(0,0)}]
perms=[]
for M in stabs:
    base=[idx[applyM(M,v)] for v in verts]
    for t in itertools.product(range(7),repeat=2):
        perms.append([idx[((verts[base[i]][0]+t[0])%7,(verts[base[i]][1]+t[1])%7)] for i in range(49)])
def canon(m): return min(tuple(m[p[i]] for i in range(49)) for p in perms)
def orbit_images(m):
    return {tuple(m[p[i]] for i in range(49)) for p in perms}
# load known
known={}
try:
    with open(W3) as f: d=json.load(f)
    for rec in d['orbits']:
        m=rec['m']; known[canon(m)]=m
except Exception as e: print('w3 load err',e)
num_w3=len(known); print('w3 unique',num_w3,flush=True)
try:
    for l in open(OURLOG):
        mm=re.match(r'orbit (\d+) m \[([^\]]+)\]',l) if False else None
except Exception: pass
import re
for l in open(OURLOG):
    mm=re.match(r'orbit (\d+) m \[([^\]]+)\]',l)
    if mm:
        m=[int(x) for x in mm.group(2).split(',')]; known.setdefault(canon(m),m)
print('total known unique',len(known),'(w3 had',num_w3,')',flush=True)
# build base model 98 binary vars q_i=[m_i>=1], r_i=[m_i>=2]
with open('outputs/qh_max_cliques.json') as f: cl=json.load(f)['cliques']
nvar=98
rows=[];cols=[];vals=[];ub=[];r=0
def addrow(entries,b):
    global r
    for c,v in entries: rows.append(r);cols.append(c);vals.append(v)
    ub.append(b); r+=1
for i in range(49): addrow([(i,-1.0),(49+i,1.0)],0.0)   # r_i - q_i <=0
for C in cl:
    ent=[]
    for i in C: ent += [(i,1.0),(49+i,1.0)]
    addrow(ent,4.0)
addrow([(i,1.0) for i in range(49)]+[(49+i,1.0) for i in range(49)],22.0); eqidx=r-1
A_base=csr_matrix((np.array(vals),(np.array(rows),np.array(cols))),shape=(r,nvar)).toarray()
ub_base=np.array(ub,dtype=float); lb_base=np.full(r,-np.inf); lb_base[eqidx]=22.0
lb=np.zeros(nvar); ubnd=np.ones(nvar); lb[0]=1.0; ubnd[0]=1.0; lb[49]=0.0; ubnd[49]=0.0
cutrows=[]; cutub=[]
def add_orbit_cuts(m):
    added=0
    for im in orbit_images(m):
        if im[0]!=1: continue
        y=[1 if im[i]>=1 else 0 for i in range(49)]+[1 if im[i]>=2 else 0 for i in range(49)]
        ones=sum(y)
        row=[1.0 if v==1 else -1.0 for v in y]
        cutrows.append(row); cutub.append(ones-1.0); added+=1
    return added
for c,m in known.items(): add_orbit_cuts(m)
print('initial cutrows',len(cutrows),flush=True)
# state file
statepath='outputs/resume_state.json'
def savestate(completed=False,status='',new_orbits=None,sat=None):
    st={'completed':completed,'status':status,'known_total':len(known)+len(new_orbits or []),
        'w3_seed':num_w3,'cutrows':len(cutrows),'new_orbits':new_orbits or [],'sat':sat}
    with open(statepath,'w') as f: json.dump(st,f,indent=1)
new_orbits=[]; log=open('outputs/resume_log.txt','a')
def logp(*a):
    s=' '.join(str(x) for x in a); print(s,flush=True); log.write(s+'\n'); log.flush()
logp('=== resume start known',len(known),'cuts',len(cutrows),'===')
t0=time.time(); TL=float(sys.argv[1]) if len(sys.argv)>1 else 900.0
savestate()
while True:
    if time.time()-t0>TL:
        logp('TIME LIMIT known',len(known)+len(new_orbits),'cuts',len(cutrows),'time',round(time.time()-t0,1)); savestate(False,'time_limit',new_orbits); break
    if cutrows:
        Aall=np.vstack([A_base,np.array(cutrows)])
        lbv=np.r_[lb_base,np.full(len(cutrows),-np.inf)]; ubv=np.r_[ub_base,np.array(cutub)]
    else:
        Aall=A_base; lbv=lb_base; ubv=ub_base
    t=time.time()
    res=milp(c=np.zeros(nvar),integrality=np.ones(nvar),bounds=Bounds(lb,ubnd),
             constraints=LinearConstraint(csr_matrix(Aall),lbv,ubv),options={'mip_rel_gap':0.0,'time_limit':180.0})
    dt=time.time()-t
    if res.status!=0:
        logp('STOP status',res.status,res.message,'time',round(dt,1),'known_total',len(known)+len(new_orbits),'cuts',len(cutrows),'total_time',round(time.time()-t0,1))
        savestate(res.status==2,'infeasible' if res.status==2 else 'milp_status_%d'%res.status,new_orbits); break
    q=[int(round(res.x[i])) for i in range(49)]; rr=[int(round(res.x[49+i])) for i in range(49)]
    m=[q[i]+rr[i] for i in range(49)]
    c=canon(m)
    if c in known:
        logp('BUG known returned',c); savestate(False,'bug_known',new_orbits); break
    # lift test
    tl=time.time(); sol=csp_general.solve_pattern(m); dtl=time.time()-tl
    if isinstance(sol,tuple): sol=sol[0]
    status='SAT' if isinstance(sol,list) else ('LIMIT' if sol=='LIMIT' else 'UNSAT')
    if status=='SAT':
        from csp_general import lift_adj,verify_pattern
        rows2,edges2,nbr2=lift_adj(m); ok,pts=verify_pattern(m,rows2,sol)
        logp('SAT FOUND verified',ok,'m',m,'nodes',csp_general.nodes,'time',round(dtl,2))
        with open('outputs/size22_witness.json','w') as f: json.dump({'m':m,'assignment':sol,'points':pts,'verified':ok},f,indent=1)
        savestate(False,'SAT_FOUND',new_orbits,{'m':m,'verified':ok}); break
    ncut=add_orbit_cuts(m); known[c]=m; new_orbits.append(m)
    logp('new orbit',len(known),'m',m,'lift',status,'nodes',csp_general.nodes,'lift_t',round(dtl,2),'milp_t',round(dt,2),'cuts+',ncut,'total_time',round(time.time()-t0,1))
    savestate(False,'running',new_orbits)
log.close()
