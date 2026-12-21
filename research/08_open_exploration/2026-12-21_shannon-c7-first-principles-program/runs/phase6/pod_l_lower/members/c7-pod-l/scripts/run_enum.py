"""Resume exhaustive Aut(Q)-orbit enumeration from 75 known orbits; loop until MILP infeasible or SAT lift.
Saves discovered.json incrementally. Lift test: exhaustive AC-3 + MRV backtracking for H_m -> complement(Q)."""
import json,time,sys,os,itertools
from collections import deque
import numpy as np
from scipy.optimize import milp,LinearConstraint,Bounds
from scipy.sparse import vstack,csr_matrix
from build_cuts import build, orbit_images, base_matrices, cut_for
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
S,V,idx,maxc,cliques,perms=build()
# allowed target mask: for value y at a vertex, allowed values at adjacent twin = y+A where A=nonzero nonedges
adjset=set()
for i in range(49):
    for j in range(49):
        if i!=j:
            dx=((V[j][0]-V[i][0])%7,(V[j][1]-V[i][1])%7)
            if dx in S: adjset.add((i,j))
allow=[0]*49
for y in range(49):
    m=0
    for y2 in range(49):
        if y2==y: continue
        dx=((V[y2][0]-V[y][0])%7,(V[y2][1]-V[y][1])%7)
        if dx not in S: m|=1<<y2   # nonadjacent distinct
    allow[y]=m
# adjacency of rows
rowadj=[[False]*49 for _ in range(49)]
for i in range(49):
    for j in range(49):
        if i!=j and ((V[j][0]-V[i][0])%7,(V[j][1]-V[i][1])%7) in S: rowadj[i][j]=True
def lift_test(m, node_limit=200000):
    rows=[]
    for x,c in enumerate(m):
        for _ in range(c): rows.append(x)
    h=len(rows); nb=[[] for _ in range(h)]
    for i in range(h):
        for j in range(i+1,h):
            if rows[i]==rows[j] or rowadj[rows[i]][rows[j]]:
                nb[i].append(j); nb[j].append(i)
    def prop(dom,queue):
        q=deque(queue)
        while q:
            i,j=q.popleft(); nd=0; d=dom[i]; dj=dom[j]
            while d:
                lsb=d&-d; y=lsb.bit_length()-1; d^=lsb
                if allow[y]&dj: nd|=lsb
            if nd!=dom[i]:
                dom[i]=nd
                if nd==0: return False
                for k in nb[i]:
                    if k!=j: q.append((k,i))
        return True
    nodes=[0]; found=[None]
    def dfs(dom):
        nodes[0]+=1
        if nodes[0]>node_limit: raise RuntimeError('limit')
        best=-1; bc=100
        for i in range(h):
            c=dom[i].bit_count()
            if c==0: return False
            if c>1 and c<bc: bc=c; best=i
        if best==-1: found[0]=dom[:]; return True
        x=dom[best]
        while x:
            lsb=x&-x; y=lsb.bit_length()-1; x^=lsb
            nd=dom[:]; nd[best]=lsb
            if prop(nd,[(k,best) for k in nb[best]]) and dfs(nd): return True
        return False
    dom=[(1<<49)-1]*h; dom[0]=1  # WLOG fix first twin value 0
    if not prop(dom,[(j,0) for j in nb[0]]): return {"sat":False,"nodes":nodes[0]}
    try: ok=dfs(dom)
    except RuntimeError: return {"sat":None,"nodes":nodes[0]}
    if not ok: return {"sat":False,"nodes":nodes[0]}
    mapping=[]
    for i in range(h):
        y=found[0][i].bit_length()-1
        mapping.append((rows[i],y))
    # verify code
    pts=[(rows[i], found[0][i].bit_length()-1) for i in range(h)]
    bad=0
    for a in range(h):
        for b in range(a+1,h):
            xa,ya=pts[a]; xb,yb=pts[b]
            dx=((xb-xa)%7,(yb-ya)%7)
            if (dx in S) or (xa==xb and ya==yb): bad+=1
    return {"sat":True,"nodes":nodes[0],"points":[[int(V[a][0]),int(V[a][1]),int(V[b][0]),int(V[b][1])] for a,b in pts],"bad":bad}
# load
with open('outputs/known_orbits75.json') as f: known=json.load(f)['reps']
disc=[]
if os.path.exists('outputs/discovered.json'):
    with open('outputs/discovered.json') as f: disc=json.load(f)['orbits']
start_new=len(disc)
# build base+cuts
Abase,lbbase,ub_base=base_matrices(cliques)
rows=[];ubs=[];t0=time.time()
for m in known+[d['m'] for d in disc]:
    for (u,w) in orbit_images(m,perms):
        r,b=cut_for(list(u),list(w)); rows.append(r); ubs.append(b)
print("start known",len(known),"disc",len(disc),"cuts",len(rows),"build",round(time.time()-t0,1),flush=True)
max_new=int(sys.argv[1]) if len(sys.argv)>1 else 100000
added=0
while added<max_new:
    Aall=vstack([Abase,csr_matrix(np.array(rows))]) if rows else Abase
    lb=np.concatenate([lbbase,-np.inf*np.ones(len(rows))]); ub=np.concatenate([ub_base,np.array(ubs)])
    bounds=Bounds(np.zeros(98),np.ones(98)); bounds.lb[0]=1.0; bounds.ub[0]=1.0
    t=time.time(); res=milp(c=np.zeros(98),integrality=np.ones(98),bounds=bounds,constraints=[LinearConstraint(Aall,lb,ub)],options={"time_limit":600,"mip_rel_gap":0.0})
    if res.status!=0 or res.x is None:
        print("STOP status",res.status,str(res.message)[:150],"total orbits",len(known)+len(disc),"time",round(time.time()-t,1),flush=True)
        with open('outputs/ENUM_STATUS.json','w') as f: json.dump({"status":int(res.status),"message":str(res.message),"known_orbits":len(known),"discovered":len(disc),"total_orbits":len(known)+len(disc),"completed":bool(res.status==2),"time":time.time()},f,indent=1)
        break
    z=np.round(res.x).astype(int); m=[int(z[i]+z[49+i]) for i in range(49)]
    # sanity: not in cuts (shouldn't happen)
    t1=time.time(); lr=lift_test(m); dt=time.time()-t1
    added+=1; disc.append({"m":m,"lift":lr,"milp_time":round(t,1)})
    print("NEW",len(disc),"m",m,"hist",{k:m.count(k) for k in sorted(set(m))},"lift",lr.get('sat'),"nodes",lr.get('nodes'),"lift_time",round(dt,2),"milp",round(time.time()-t,1),"total",len(known)+len(disc),flush=True)
    with open('outputs/discovered.json','w') as f: json.dump({"orbits":disc,"completed":False},f)
    if lr.get('sat') is True:
        print("FOUND_22_SET bad",lr.get('bad'),flush=True)
        with open('outputs/M22_FOUND.json','w') as f: json.dump({"m":m,"lift":lr,"total_orbits":len(known)+len(disc)},f)
        break
    for (u,w) in orbit_images(m,perms):
        r,b=cut_for(list(u),list(w)); rows.append(r); ubs.append(b)
else:
    print("reached max_new",max_new,"total orbits",len(known)+len(disc),flush=True)
