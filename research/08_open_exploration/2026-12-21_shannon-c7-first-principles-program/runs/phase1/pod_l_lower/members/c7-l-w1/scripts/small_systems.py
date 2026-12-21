import math, random, json, time, sys
from vbp_core import *
theta=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7)); th2=theta*theta
V,A=conflict_matrix(2)
def build(blocks):
    blocks=[list(b) for b in blocks if b]; s=len(blocks); w=[len(b) for b in blocks]
    C=np.zeros((s,s),dtype=bool)
    for i in range(s):
        C[i,i]=True
        for j in range(i+1,s):
            v=any(A[x,y] for x in blocks[i] for y in blocks[j]); C[i,j]=C[j,i]=v
    return blocks,w,C
def random_coloring(s,p,rng):
    blocks=[[] for _ in range(s)]; order=list(range(49)); rng.shuffle(order)
    for v in order:
        if rng.random()>p: continue
        cand=[c for c in range(s) if all(not A[v,u] for u in blocks[c])]
        if cand: blocks[rng.choice(cand)].append(v)
    return [b for b in blocks if b]
rng=random.Random(4242)
rows=[]
for s in [4,5,6,7,8]:
    for rep in range(2):
        blocks=random_coloring(s,0.97,rng); blocks,w,C=build(blocks); ss=len(w)
        e=[(i,j) for i in range(ss) for j in range(i+1,ss) if C[i,j]]
        val,st,_=theta_w(w,e,tol=1e-8)
        n1,_=mwis_milp(ss,w,e)
        t=time.time()
        if ss<=6: v2,r2,_,ne2=strong_mwis(w,C,2,time_limit=60)
        else:
            try: v2,r2,_,ne2=strong_mwis(w,C,2,time_limit=90)
            except Exception as ex: v2,r2,ne2=None,None,None
        dt2=time.time()-t
        row={'s':ss,'w':w,'blocks':blocks,'theta_w':val,'theta_root':math.sqrt(val),'alpha_w':n1,'N1_root':math.sqrt(n1),
             'N2':v2,'N2_root':(v2**(1/4) if v2 else None),'dt2':round(dt2,1),'status2':getattr(r2,'status',None)}
        # N=3 only if ss<=6
        if ss<=6:
            t=time.time(); v3,r3,_,ne3=strong_mwis(w,C,3,time_limit=60); dt3=time.time()-t
            row['N3']=v3; row['N3_root']=(v3**(1/6) if v3 else None); row['dt3']=round(dt3,1); row['status3']=getattr(r3,'status',None)
        rows.append(row)
        print("s",ss,"w",w,"th",round(val,6),"-> root",round(math.sqrt(val),6),"| N1",n1,"| N2",v2,"root",round(row['N2_root'],6) if row['N2_root'] else None,"t",round(dt2,1),"| N3",row.get('N3'),"root",round(row['N3_root'],6) if row.get('N3_root') else None,"t",row.get('dt3'),flush=True)
with open('outputs/small_systems.json','w') as f: json.dump(rows,f,indent=1)
