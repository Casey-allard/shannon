import re,json,sys,time,itertools
from qh_common import *
sys.path.insert(0,'scripts')
import csp_general
# perms group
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
def canon(m):
    best=None
    for p in perms:
        im=tuple(m[p[i]] for i in range(49))
        if best is None or im<best: best=im
    return best
# parse w3 log
lines=open('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase5/pod_l_lower/members/c7-l-w3/outputs/enumerate_m22_log.txt').read().splitlines()
recs=[]
for l in lines:
    mm=re.match(r'orbit (\d+) m \[([^\]]+)\] lift (\w+) nodes (\d+) orbit_size (\d+)',l)
    if mm:
        idx=int(mm.group(1)); m=[int(x) for x in mm.group(2).split(',')]; recs.append((idx,m,bool(mm.group(3)=='True'),int(mm.group(4))))
print("parsed w3 orbits",len(recs),"max index",max(r[0] for r in recs))
seen={}; audit=[]; t0=time.time()
for idx,m,w3sat,w3nodes in recs:
    c=canon(m)
    if c in seen: print("DUPLICATE canon",idx,"same as",seen[c]); audit.append({'idx':idx,'duplicate_of':seen[c]}); continue
    seen[c]=idx
    t=time.time(); sol=csp_general.solve_pattern(m); dt=time.time()-t
    if isinstance(sol,tuple): sol=sol[0]
    status="SAT" if isinstance(sol,list) else ("LIMIT" if sol=='LIMIT' else "UNSAT")
    audit.append({'idx':idx,'m':m,'status':status,'nodes':csp_general.nodes,'time':round(dt,3),'w3_sat':w3sat,'w3_nodes':w3nodes,'canonical':list(c)})
    print("orbit",idx,"our",status,"nodes",csp_general.nodes,"time",round(dt,3),"| w3",w3sat,w3nodes,flush=True)
    if status=="SAT":
        from csp_general import lift_adj,verify_pattern
        rows,edges,nbr=lift_adj(m); ok,pts=verify_pattern(m,rows,sol)
        print("SAT!! verify",ok)
        with open('outputs/size22_witness.json','w') as f: json.dump({'m':m,'assignment':sol,'points':pts,'verified':ok},f,indent=1)
        break
print("audited",len(audit),"unique orbits; all unsat?",all(a.get('status')=='UNSAT' for a in audit if 'status' in a),"time",round(time.time()-t0,1))
with open('outputs/audit_w3_orbits.json','w') as f: json.dump({'num_parsed':len(recs),'audited':len(audit),'unique_orbits':len(seen),'all_unsat':all(a.get('status')=='UNSAT' for a in audit if 'status' in a),'records':audit},f,indent=1)
