import math, random, json, itertools, time, numpy as np
from vbp_core import *
V,A=conflict_matrix(2)
idx={v:i for i,v in enumerate(V)}
theta=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7)); th2=theta*theta
def build(blocks):
    blocks=[list(b) for b in blocks if b]; s=len(blocks); w=[len(b) for b in blocks]
    C=np.zeros((s,s),dtype=bool)
    for i in range(s):
        C[i,i]=True
        for j in range(i+1,s):
            v=any(A[x,y] for x in blocks[i] for y in blocks[j]); C[i,j]=C[j,i]=v
    return blocks,w,C
def stats(blocks, Nmax=2, tl=20):
    blocks,w,C=build(blocks); s=len(w)
    e=[(i,j) for i in range(s) for j in range(i+1,s) if C[i,j]]
    val,st,_=theta_w(w,e,tol=1e-7)
    n1,_=mwis_milp(s,w,e)
    rec={'blocks':blocks,'w':w,'s':s,'edges':len(e),'theta_w':val,'theta_root':math.sqrt(val) if val else None,
         'alpha_w':n1,'N1_root':math.sqrt(n1) if n1 else None}
    for N in range(2,Nmax+1):
        v2,res,n,ne=strong_mwis(w,C,N,time_limit=tl)
        rec['N%d'%N]=v2; rec['N%d_root'%N]=(v2**(1/(2*N)) if v2 else None); rec['N%d_status'%N]=getattr(res,'status',None)
    return rec
# ---- line cosets ----
lines=[]
for a,b in itertools.product(range(7),repeat=2):
    if (a,b)==(0,0): continue
    L=[((t*a)%7,(t*b)%7) for t in range(7)]
    if all(not rel(L[i],L[j]) for i in range(7) for j in range(i+1,7)):
        lines.append(((a,b),L))
print("independent line directions:",len(lines),[l[0] for l in lines],flush=True)
line_rows=[]
seen=set()
for d,L in lines[:4]:
    # cosets
    cosets=[]; used=set()
    for t in itertools.product(range(7),repeat=2):
        if t in used: continue
        Cset=sorted({((t[0]+x)%7,(t[1]+y)%7) for x,y in L})
        blocks=[[idx[x] for x in Cset]]
        used.update(Cset); cosets.append(blocks[0])
    rec=stats(cosets,2,20); rec['family']='line_cosets'; rec['direction']=d
    # avoid duplicate
    line_rows.append(rec)
    print("line cosets dir",d,"s",rec['s'],"theta",rec['theta_w'],"root",rec['theta_root'],"alpha_w",rec['alpha_w'],"N2",rec['N2'],flush=True)
# ---- random translation-orbit systems ----
rng=random.Random(999)
orb_rows=[]
nonrel=[(a,b) for a in range(7) for b in range(7) if (a,b)!=(0,0) and ((a%7) not in (0,1,6) or (b%7) not in (0,1,6))]
for trial in range(24):
    r=rng.choice([2,3,4])
    # random independent D of size r (greedy)
    D=[]
    cand=list(range(49)); rng.shuffle(cand)
    for x in cand:
        if all(not A[x,y] for y in D): D.append(x)
        if len(D)==r: break
    if len(D)<r: continue
    # greedily pick shifts giving pairwise disjoint translates
    T=[(0,0)]; Vset=set(D); order=list(itertools.product(range(7),repeat=2)); rng.shuffle(order)
    for sh in order:
        if sh in T: continue
        Ds={(D[i]//7+sh[0])%7*7+(D[i]%7+sh[1])%7 for i in range(r)}
        # only valid if D as pairs: recompute from tuples
        Dt=[((V[x][0]+sh[0])%7,(V[x][1]+sh[1])%7) for x in D]
        ids={idx[t] for t in Dt}
        if len(ids)<r: continue
        cur=set()
        for t in T:
            cur.update(idx[((V[x][0]+t[0])%7,(V[x][1]+t[1])%7)] for x in D)
        if ids & cur: continue
        T.append(sh)
        if len(T)>=12: break
    if len(T)<2: continue
    blocks=[]
    for sh in T:
        blocks.append(sorted({idx[((V[x][0]+sh[0])%7,(V[x][1]+sh[1])%7)] for x in D}))
    rec=stats(blocks,2,15); rec['family']='random_translate_orbit'; rec['r']=r
    orb_rows.append(rec)
    print("orbit trial",trial,"r",r,"s",rec['s'],"theta",round(rec['theta_w'],6),"root",round(rec['theta_root'],6),"alpha_w",rec['alpha_w'],"N2",rec['N2'],"N2root",(round(rec['N2_root'],6) if rec['N2_root'] else None),flush=True)
with open('outputs/structured_orbits.json','w') as f: json.dump({'lines':line_rows,'orbits':orb_rows},f,indent=1)
