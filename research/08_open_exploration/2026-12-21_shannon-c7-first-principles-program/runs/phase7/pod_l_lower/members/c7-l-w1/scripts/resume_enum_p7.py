"""Phase7 exhaustive orbit enumeration: seed all known reps (known_union_all.json),
cuts for all m0=1 images under Aut(Q), random-objective MILP solves with large
mip_rel_gap to get a feasible new orbit quickly; AC-3+MRV lift test; incremental
state/log. Infeasible status2 completes alpha(Q^2)<=21 (with verified21-set -> exact21)."""
import json,time,sys,itertools,re,os,numpy as np
from scipy.optimize import milp,LinearConstraint,Bounds
from scipy.sparse import csr_matrix, vstack
sys.path.insert(0,'scripts')
from qh_common import *
import csp_general
LEADOUT='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase7/pod_l_lower/members/c7-pod-l/outputs/known_union_all.json'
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
def canon(m): return tuple(min(tuple(m[p[i]] for i in range(49)) for p in perms))
def orbit_images(m): return {tuple(m[p[i]] for i in range(49)) for p in perms}
def valid_pattern(m):
    if len(m)!=49 or m[0]!=1 or sum(m)!=22 or any(v not in (0,1,2) for v in m): return False
    with open('outputs/qh_max_cliques.json') as f: cl=json.load(f)['cliques']
    return all(sum(m[i] for i in C)<=4 for C in cl)
# load known reps
with open(LEADOUT) as f: known_json=json.load(f)
known={}
for raw in known_json['reps']:
    m=[int(x) for x in raw]
    # normalize: ensure m0=1 (should already; if not translate? just check)
    if m[0]!=1:
        # translate a 1-valued vertex to 0
        v=next(i for i,x in enumerate(m) if x==1)
        # compute translation by -verts[v]
        vv=verts[v]
        # find vertex w with w+vv=0 not needed; apply translation map to positions
        # newm[ (i shifted by vv?) ]: use group perms via index mapping
        # simpler: construct translation permutation t(i)=idx[verts[i]-vv]
        pi=[idx[((verts[i][0]-vv[0])%7,(verts[i][1]-vv[1])%7)] for i in range(49)]
        # want new pattern m' with m'[pi[i]]=m[i]? shift vertices by -vv maps v->0
        nm=[0]*49
        for i in range(49): nm[pi[i]]=m[i]
        m=nm
    c=canon(m); known[c]=list(m)
print('loaded reps',len(known_json['reps']),'unique canon',len(known),flush=True)
# base model
with open('outputs/qh_max_cliques.json') as f: cl=json.load(f)['cliques']
nvar=98; rows=[];cols=[];vals=[];ub=[];r=0
def addrow(entries,b):
    global r
    for c,v in entries: rows.append(r);cols.append(c);vals.append(v)
    ub.append(b); r+=1
for i in range(49): addrow([(i,-1.0),(49+i,1.0)],0.0)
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
        # equivalent to full +-1 no-good under fixed total weight 22: sum_{ones} y_j <= ones-1
        row=[(j,1.0) for j,v in enumerate(y) if v==1]
        cutrows.append(row); cutub.append(ones-1.0); added+=1
    return added
for c,m in known.items(): add_orbit_cuts(m)
print('initial cuts',len(cutrows),flush=True)
statepath='outputs/state_p7.json'; logf=open('outputs/log_p7.txt','a')
def logp(*a):
    s=' '.join(str(x) for x in a); print(s,flush=True); logf.write(s+'\n'); logf.flush()
def savestate(completed=False,status='',newlist=None,sat=None):
    st={'completed':completed,'status':status,'known_total':len(known),'seeded':len(known_json['reps']),'new_count':len(newlist or []),'cutrows':len(cutrows),'new_orbits':newlist or [],'sat':sat}
    with open(statepath,'w') as f: json.dump(st,f,indent=1)
newlist=[]; logp('=== phase7 start known',len(known),'cuts',len(cutrows),'===')
t0=time.time(); TL=float(sys.argv[1]) if len(sys.argv)>1 else 1800.0
rng=np.random.default_rng(int(sys.argv[2]) if len(sys.argv)>2 else 20261221)
savestate()
solve_count=0; timeouts=0
while True:
    if time.time()-t0>TL:
        logp('TIME LIMIT known',len(known),'cuts',len(cutrows),'time',round(time.time()-t0,1)); savestate(False,'time_limit',newlist); break
    solve_count+=1
    # random objective; occasionally zero objective
    if solve_count%8==0:
        cvec=np.zeros(nvar); mode='zero'
    else:
        cvec=rng.normal(size=nvar); mode='rand'
    if cutrows:
        rr=[];cc=[];vv=[]
        for i,row in enumerate(cutrows):
            for j,val in row: rr.append(i);cc.append(j);vv.append(val)
        Acut=csr_matrix((np.array(vv),(np.array(rr),np.array(cc))),shape=(len(cutrows),nvar))
        Aall=vstack([csr_matrix(A_base),Acut],format='csr')
    else: Aall=csr_matrix(A_base)
    lbv=np.r_[lb_base,np.full(len(cutrows),-np.inf)]; ubv=np.r_[ub_base,np.array(cutub)]
    tl=float(sys.argv[3]) if len(sys.argv)>3 else 90.0
    t=time.time()
    res=milp(c=cvec,integrality=np.ones(nvar),bounds=Bounds(lb,ubnd),constraints=LinearConstraint(Aall,lbv,ubv),
             options={'mip_rel_gap':1e9,'time_limit':tl,'presolve':True})
    dt=time.time()-t
    if res.status==2:
        logp('INFEASIBLE status2 mode',mode,'solve',solve_count,'time',round(dt,1),'known_total',len(known),'cuts',len(cutrows),'total_time',round(time.time()-t0,1))
        savestate(True,'infeasible_status2',newlist); break
    if res.x is None:
        timeouts+=1
        logp('solve',solve_count,mode,'status',res.status,res.message[:60],'dt',round(dt,1),'timeouts',timeouts,'known',len(known))
        if timeouts>=12:
            logp('too many timeouts; stop'); savestate(False,'timeouts',newlist); break
        continue
    # accept incumbent even on time limit if present
    timeouts=0
    q=[int(round(res.x[i])) for i in range(49)]; rr=[int(round(res.x[49+i])) for i in range(49)]
    m=[q[i]+rr[i] for i in range(49)]
    c=canon(m)
    if c in known:
        logp('BUG known orbit returned',c,'mode',mode,'dt',round(dt,1)); savestate(False,'bug_known',newlist); break
    # validate pattern
    if not valid_pattern(m):
        logp('BUG invalid pattern',m); savestate(False,'bug_invalid',newlist); break
    tl2=time.time(); sol=csp_general.solve_pattern(m); dtl=time.time()-tl2
    if isinstance(sol,tuple): sol=sol[0]
    status='SAT' if isinstance(sol,list) else ('LIMIT' if sol=='LIMIT' else 'UNSAT')
    if status=='SAT':
        from csp_general import lift_adj,verify_pattern
        rows2,edges2,nbr2=lift_adj(m); ok,pts=verify_pattern(m,rows2,sol)
        logp('SAT FOUND verified',ok,'m',m,'nodes',csp_general.nodes,'time',round(dtl,2))
        with open('outputs/size22_witness.json','w') as f: json.dump({'m':m,'assignment':sol,'points':pts,'verified':ok},f,indent=1)
        savestate(False,'SAT_FOUND',newlist,{'m':m,'verified':ok}); break
    ncut=add_orbit_cuts(m); known[c]=m; newlist.append(m)
    logp('new orbit',len(known),'m',m,'lift',status,'nodes',csp_general.nodes,'lift_t',round(dtl,2),'milp_t',round(dt,2),'mode',mode,'cuts+',ncut,'total',round(time.time()-t0,1))
    savestate(False,'running',newlist)
logf.close()
