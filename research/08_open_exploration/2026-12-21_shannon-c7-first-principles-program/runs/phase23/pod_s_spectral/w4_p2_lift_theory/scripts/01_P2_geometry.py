#!/usr/bin/env python3
"""Phase 23 / w4: P2 geometry, symmetry orbit counts, vertex sampling, Q margins."""
import itertools,json,math,pathlib,time
import numpy as np
from scipy.optimize import linprog
ROOT=pathlib.Path(__file__).resolve().parent.parent
OUT=ROOT/'outputs'/'01_P2_geometry.json'
P=7;N=49;U1=1/(2*math.cos(math.pi/7));TH=7/(1+2*U1);M=TH**(-2);LN1U=math.log(1/U1);C0=.40488174868787347
W1=np.zeros((7,7))
for i in range(7): W1[i,i]=1;W1[i,(i+1)%7]=U1;W1[i,(i-1)%7]=U1
W=np.kron(W1,W1)
print('rank W2',np.linalg.matrix_rank(W),'N',N,flush=True)
# adjacency count a(x,y) for n=2
A1=np.zeros((7,7))
for i in range(7): A1[i,(i+1)%7]=A1[i,(i-1)%7]=1.0
A=np.kron(A1,np.ones((7,7)))+np.kron(np.ones((7,7)),A1)
WA=W*A; W2=W*W
def metrics(p):
    C=float(np.sum((p**2)*((W2@p))))/M**2
    T=float(p@WA@p)*LN1U/M
    R=-math.log(C)-T; L=1-math.log(C0)-C/C0-T
    return {'C_full':C,'T':T,'R_full':R,'L_C0star':L}
# known p1,p1sq,p2,uniform
p1=np.array([(1/7)*(1+2*U1*math.cos(2*math.pi*3*x/7)) for x in range(7)],dtype=float);p1=np.maximum(p1,0);p1/=p1.sum()
p1sq=np.kron(p1,p1)
path=ROOT.parents[2]/'phase6/pod_e_entropy/members/c7-e-w1/outputs/n2_minimizers.json'
d=json.loads(path.read_text()); p2=np.array(d[0]['p'],dtype=float);p2=np.maximum(p2,0);p2/=p2.sum()
u=np.ones(N)/N
known={}
for name,p in [('p2_support21',p2),('p1sq_support25',p1sq),('uniform',u)]:
    known[name]=metrics(p); known[name]['support']=int((p>1e-10).sum());known[name]['min_p']=float(p.min());known[name]['sum']=float(p.sum())
print('known',json.dumps(known,indent=1),flush=True)
# random LP vertices over P2: W p = M*1
Aeq=W; beq=M*np.ones(N); rng=np.random.default_rng(20261221)
verts={}; rows=[]
for t in range(300):
    c=rng.standard_normal(N)
    res=linprog(c,A_eq=Aeq,b_eq=beq,bounds=(0,None),method='highs')
    if res.status!=0: continue
    p=np.maximum(res.x,0);p/=p.sum()
    if np.max(np.abs(W@p-M))>1e-7: continue
    key=tuple(np.round(p,8))
    if key in verts: continue
    verts[key]=p
    met=metrics(p); met['support']=int((p>1e-9).sum()); rows.append(met)
print('unique sampled vertices',len(rows),flush=True)
# symmetry orbit counts ambient under G2 translations49 x signed coord perms8 order392
verts2=np.array(list(itertools.product(range(7),repeat=2)),dtype=int); wt=np.array([7,1])
group=[]
for perm in itertools.permutations(range(2)):
    for sg in itertools.product((1,-1),repeat=2): group.append((perm,sg))
types={}
def cyc(pa):
    seen=np.zeros(49,dtype=bool);out=[]
    for i in range(49):
        if not seen[i]:
            j=i;l=0
            while not seen[j]:seen[j]=True;l+=1;j=pa[j]
            out.append(l)
    return tuple(sorted(out))
for perm,sg in group:
    gx=(verts2[:,perm]*np.array(sg)[None,:])%7; gidx=gx@wt
    for tx in range(7):
      for ty in range(7):
        arr=((gx+np.array([tx,ty]))%7)@wt
        ct=cyc(arr);types[ct]=types.get(ct,0)+1
def fixed(ct,D):
    dp=[0]*(D+1);dp[0]=1
    for l in ct:
        if l<=D:
            for d in range(l,D+1):dp[d]+=dp[d-l]
    return dp
orbits={}
for d in range(4):
    tot=sum(mult*fixed(ct,d)[d] for ct,mult in types.items())
    orbits[d]=tot//(49*8*8) if False else tot//392
print('orbits',orbits,'unique cycle types',len(types),flush=True)
Lvals=[r['L_C0star'] for r in rows]
out={'u1':U1,'theta':TH,'m2':M,'N':49,'rank_W2':int(np.linalg.matrix_rank(W)),'face_affine_dim':24,
 'symmetry_group_order':392,'description':'F7^2 translations x signed coordinate perms (C2^2 semidirect S2)',
 'orbit_counts_degree_0_1_2_3':orbits,
 'known_points':known,
 'sample_vertices':{'count':len(rows),'support_min':min(r['support'] for r in rows),'support_max':max(r['support'] for r in rows),
   'support_distribution':{str(s):sum(1 for r in rows if r['support']==s) for s in sorted({r['support'] for r in rows})},
   'min_L_C0star':min(Lvals),'max_L_C0star':max(Lvals),'min_L_vertex':min(rows,key=lambda r:r['L_C0star']),
   'max_L_vertex':max(rows,key=lambda r:r['L_C0star'])},
 'note':'300 random objective LP vertices; vertices support<=25; p2 support21; p1sq support25; uniform interior.'}
OUT.write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2)[:4000]);print('wrote',OUT)
