#!/usr/bin/env python3
r"""Phase28: 3D hitting K=K6+span{(u,L)} <=F7^9, L=(1,2,3), all u cosets mod K6.
Uniform K^perp, D=K^perp cap {0,+-1}^9; exact prefix DP for R_J,R2,R_phi."""
import itertools,json,math,functools,time
from pathlib import Path
import numpy as np
P=7; U1=1/(2*math.cos(math.pi/7)); LN=math.log(1/U1); C0=0.40488174868787347
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"; OUT.mkdir(exist_ok=True)
P27=HERE.parents[3]/"phase27/pod_s_spectral/w2_scan_n6_planes/outputs"
@functools.lru_cache(maxsize=None)
def phi_round(Cr):
    C=min(1.0,max(1.0/7.0,float(Cr))); best=float('inf')
    for m in range(1,8):
        if abs(C-1.0/m)<1e-12: best=min(best,math.log(m))
        if m==1: continue
        for k in range(1,m):
            pp=k/m; var=C/m-1.0/(m*m)
            if var<-1e-14: continue
            var=max(0.0,var); d=math.sqrt(var/(pp*(1.0-pp))); b=1.0/m+(1.0-pp)*d; a=1.0/m-pp*d
            if a<-1e-12 or b<-1e-12: continue
            a=max(a,0.0); b=max(b,0.0); H=-(k*b*math.log(b) if b>0 else 0.0)
            if a>0: H-=((m-k)*a*math.log(a))
            best=min(best,H)
    return best
def phi(C): return phi_round(round(float(C),11))
D6=list(itertools.product([0,1,6],repeat=6)); D3=list(itertools.product([0,1,6],repeat=3))
L=(1,2,3)
# D3 solutions grouped by L.d
D3by=[[] for _ in range(7)]
for d in D3: D3by[sum(L[i]*d[i] for i in range(3))%P].append(d)
print('D3 counts by L.d',[len(x) for x in D3by],flush=True)
def row_values(D,weights):
    # D ordered tuples length9; weights positive; returns EC,Eneg,Ephi along 0..8
    Z=sum(weights); r=[w/Z for w in weights]; n=9
    EC=[0.0]*n; Eneg=[0.0]*n; Ephi=[0.0]*n
    for i in range(n):
        groups={}
        for d,w in zip(D,r):
            key=(d[:i],d[i]); groups[key]=groups.get(key,0.0)+w
        prefs=set(k[0] for k in groups)
        for pref in prefs:
            mass=sum(v for (pp,a),v in groups.items() if pp==pref)
            if mass<=0: continue
            C=sum((v/mass)**2 for (pp,a),v in groups.items() if pp==pref)
            EC[i]+=mass*C; Eneg[i]+=mass*(-math.log(C)); Ephi[i]+=mass*phi(C)
    return EC,Eneg,Ephi
def target_from_D(D,weights):
    Z=sum(weights); return sum(w*sum(1 for x in d if x!=0) for d,w in zip(D,weights))/Z*LN
def eval_D(D):
    weights=[U1**sum(1 for x in d if x!=0) for d in D]
    EC,Eneg,Ephi=row_values(D,weights); target=target_from_D(D,weights)
    return {'Dsize':len(D),'EC':EC,'E_neg':Eneg,'E_phi':Ephi,'target':target,'R_J':float(-sum(math.log(c) for c in EC)-target),'R2':float(sum(Eneg)-target),'R_phi':float(sum(Ephi)-target)}
# input orbits
d27=json.load(open(P27/'01_plane_orbits.json')); reps=[tuple(tuple(r) for r in o['rep_rows']) for o in d27['orbits']]
# add lead original K rows as extra key
lead_rows=((1,5),(1,3),(2,2),(4,1),(6,5),(4,6))
allkeys=[('orbit%d'%i,r) for i,r in enumerate(reps)]+[('lead_original',lead_rows)]
out={'L':list(L),'n_cosets_expected':7**4,'orbits':{}}
def analyze(name,rows):
    t0=time.time()
    D6K=[d for d in D6 if sum(rows[i][0]*d[i] for i in range(6))%P==0 and sum(rows[i][1]*d[i] for i in range(6))%P==0]
    # find pivot columns p,q where rows independent
    pivot=None
    for p,q in itertools.combinations(range(6),2):
        if (rows[p][0]*rows[q][1]-rows[p][1]*rows[q][0])%P!=0: pivot=(p,q); break
    p,q=pivot; free=[i for i in range(6) if i not in (p,q)]
    # precompute u reps and dot products with D6K
    recs=[]; best={'R_J':(1e9,None),'R2':(1e9,None),'R_phi':(1e9,None)}; worst={k:(-1e9,None) for k in best}
    for vals in itertools.product(range(P),repeat=4):
        u=[0]*6
        for idx,val in zip(free,vals): u[idx]=val
        D=[]
        for d6 in D6K:
            c=sum(u[i]*d6[i] for i in range(6))%P; tgt=(-c)%P
            for d3 in D3by[tgt]: D.append(tuple(d6)+d3)
        r=eval_D(D); key=tuple(u)
        recs.append({'u':list(u),'R_J':r['R_J'],'R2':r['R2'],'R_phi':r['R_phi'],'Dsize':r['Dsize'],'target':r['target']})
        for nm in ['R_J','R2','R_phi']:
            if r[nm]<best[nm][0]: best[nm]=(r[nm],list(u))
            if r[nm]>worst[nm][0]: worst[nm]=(r[nm],list(u))
    # direct u=0 find index
    direct=next(z for z in recs if all(v==0 for v in z['u']))
    out['orbits'][name]={'rows':[list(r) for r in rows],'D6K6':[list(d) for d in D6K],'D6K6_size':len(D6K),'pivot':list(pivot),
      'min':{k:{'value':v[0],'u':v[1]} for k,v in best.items()},'max':{k:{'value':v[0],'u':v[1]} for k,v in worst.items()},'direct_u0':direct,'seconds':round(time.time()-t0,1),'all_recs':recs}
    print(name,'D6K6',len(D6K),'direct',direct,'min',out['orbits'][name]['min'],'sec',round(time.time()-t0,1),flush=True)
for nm,rows in allkeys:
    analyze(nm,rows)
    with open(OUT/'01_shear_scan.json','w') as f: json.dump(out,f,indent=2)
print('DONE',flush=True)
