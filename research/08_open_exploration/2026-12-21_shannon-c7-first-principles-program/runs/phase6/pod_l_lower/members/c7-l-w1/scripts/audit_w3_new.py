import re,json,sys,time
sys.path.insert(0,'scripts')
import csp_general
W3LOG='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase5/pod_l_lower/members/c7-l-w3/outputs/enumerate_m22_log.txt'
with open('outputs/audit_w3_orbits.json') as f: prev=json.load(f)
records=prev['records']; done={r['idx'] for r in records if 'status' in r}
with open(W3LOG) as f: lines=f.read().splitlines()
recs=[]
for l in lines:
    mm=re.match(r'orbit (\d+) m \[([^\]]+)\] lift (\w+) nodes (\d+)',l)
    if mm: recs.append((int(mm.group(1)),[int(x) for x in mm.group(2).split(',')]))
print("w3 parsed",len(recs),"already audited",len(done),flush=True)
for idx,m in recs:
    if idx in done: continue
    t=time.time(); sol=csp_general.solve_pattern(m); dt=time.time()-t
    if isinstance(sol,tuple): sol=sol[0]
    status="SAT" if isinstance(sol,list) else ("LIMIT" if sol=='LIMIT' else "UNSAT")
    rec={'idx':idx,'m':m,'status':status,'nodes':csp_general.nodes,'time':round(dt,3)}
    records.append(rec); done.add(idx)
    print("audit new orbit",idx,"->",status,"nodes",csp_general.nodes,"time",round(dt,2),flush=True)
    if status=="SAT":
        from csp_general import lift_adj,verify_pattern
        rows,edges,nbr=lift_adj(m); ok,pts=verify_pattern(m,rows,sol)
        print("SAT!!",ok)
        with open('outputs/size22_witness.json','w') as f: json.dump({'m':m,'assignment':sol,'points':pts,'verified':ok},f,indent=1)
        break
prev['records']=records; prev['num_parsed']=len(recs); prev['audited']=len(done)
prev['all_unsat']=all(r.get('status')=='UNSAT' for r in records if 'status' in r)
with open('outputs/audit_w3_orbits.json','w') as f: json.dump(prev,f,indent=1)
print("total audited",len(done),"all UNSAT",prev['all_unsat'])
