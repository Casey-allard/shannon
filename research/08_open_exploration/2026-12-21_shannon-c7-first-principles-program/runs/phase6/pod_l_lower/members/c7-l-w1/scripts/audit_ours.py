import re,json,time,sys,itertools
sys.path.insert(0,'scripts')
import csp_general
from qh_common import *
# canon helper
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
with open('outputs/audit_w3_orbits.json') as f: aw=json.load(f)
w3canon=set(tuple(r['canonical']) for r in aw.get('records',[]) if 'canonical' in r)
# our canonical list if compare exists
try:
    with open('outputs/compare_orbits.json') as f: cmp=json.load(f)
except Exception: cmp={}
ours=[]
for l in open('outputs/enum_orbits_m012.txt'):
    mm=re.match(r'orbit (\d+) m \[([^\]]+)\]',l)
    if mm: ours.append([int(x) for x in mm.group(2).split(',')])
extras=[]; seen=[]
for m in ours:
    c=canon(m)
    if c in seen: continue
    seen.append(c)
    if c not in w3canon: extras.append((c,m))
print("our unique",len(seen),"extras beyond w3-audited",len(extras),flush=True)
res=[]; t0=time.time()
for c,m in extras:
    if time.time()-t0>35: print("TIME CAP after",len(res),flush=True); break
    t=time.time(); sol=csp_general.solve_pattern(m); dt=time.time()-t
    if isinstance(sol,tuple): sol=sol[0]
    status="SAT" if isinstance(sol,list) else ("LIMIT" if sol=='LIMIT' else "UNSAT")
    res.append({'m':m,'status':status,'nodes':csp_general.nodes,'time':round(dt,2)})
    print("extra orbit",len(res),"->",status,"nodes",csp_general.nodes,"time",round(dt,2),flush=True)
    if status=="SAT":
        from csp_general import lift_adj,verify_pattern
        rows,edges,nbr=lift_adj(m); ok,pts=verify_pattern(m,rows,sol)
        print("SAT!! verify",ok)
        with open('outputs/size22_witness.json','w') as f: json.dump({'m':m,'assignment':sol,'points':pts,'verified':ok},f,indent=1)
        break
with open('outputs/audit_ours_extras.json','w') as f: json.dump({'our_orbits':len(seen),'extras':len(extras),'tested':res,'all_unsat':all(r['status']=='UNSAT' for r in res)},f,indent=1)
print("done tested",len(res),"all unsat",all(r['status']=='UNSAT' for r in res))
