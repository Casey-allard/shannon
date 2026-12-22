#!/usr/bin/env python3
"""Phase-26: exact arbitrary-p R_J (and R2) evaluator using unnormalized
K_x(y)=p_yW_xy/m; X-slice recursion; universal superadditivity
Delta=R_J(p)-sum_a w_a R_J(p_a) on n1/n2/n3; known faces and random p."""
import sys, os, json, math, time, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from entropy_lib import tensor_W, adj_count_matrix, OUT, U1, THETA, states, pstar_numpy
from bellman_lp import digits_support, row_pairs_vec

_u=U1; _W={}; _A={}
def get_W(n,s=_u):
    key=(n,float(s))
    if key not in _W: _W[key]=tensor_W(s,n)
    return _W[key]
def get_A(n):
    if n not in _A: _A[n]=adj_count_matrix(n).astype(float)
    return _A[n]

def eval_p(p,n,s=_u):
    """Arbitrary p on V_n (not necessarily stationary): exact EC_i, R_J, R2.
    K=p_y W_xy/m unnormalized; q(prefix)=p_x*den(prefix) with den=sum suffix K.
    EC_i=sum_x,p p_x*num/den; EL=sum p_x*den*(-ln C); R_J=sum-ln EC-target."""
    p=np.asarray(p,float); p=p/p.sum(); W=get_W(n,s); A=get_A(n); m=float(p@W@p)
    K=(p[None,:]*W)/m; N=7**n; Kt=K.reshape((N,)+(7,)*n)
    EC=[]; EL=[]
    for i in range(n):
        axes=tuple(range(i+2,n+1))
        counts=Kt.sum(axis=axes) if axes else Kt.copy()
        den=counts.sum(axis=-1); num=(counts*counts).sum(axis=-1)
        mask=den>1e-300
        d=np.where(mask,den,1.0); nn=np.where(mask,num,1.0)
        shape=(N,)+(1,)*i
        pw=p.reshape(shape)
        ECi=float((pw*np.where(mask,num/d,0.0)).sum())
        ELi=float((pw*np.where(mask,den*(-np.log(nn)+2*np.log(d)),0.0)).sum())
        EC.append(ECi); EL.append(ELi)
    E=float((p[:,None]*K*A).sum()); target=E*math.log(1/s)
    return dict(n=n,s=float(s),m=m,E=E,target=target,EC=EC,EL=EL,RJ=float(sum(-math.log(c) for c in EC)-target),R2=float(sum(EL)-target))

def slices_p(p,n):
    p=np.asarray(p,float); p=p/p.sum(); L=7**(n-1); out=[]
    for a in range(7):
        seg=p[a*L:(a+1)*L]; w=float(seg.sum())
        if w>1e-14: out.append((a,w,seg/w))
    return out

def slice_delta(p,n):
    r=eval_p(p,n); sm=0.0; sr=[]; sl=0.0
    for a,w,pa in slices_p(p,n):
        rr=eval_p(pa,n-1) if n-1>=1 else dict(RJ=0.0,R2=0.0)
        sr.append((a,w,rr['RJ'],rr['R2'])); sm+=w*rr['RJ']; sl+=w*rr['R2']
    return dict(parent=r,slice_RJ_weighted=sm,slice_R2_weighted=sl,Delta_RJ=r['RJ']-sm,Delta_R2=r['R2']-sl,slices=sr)

def dirichlet(rng,size,alpha):
    x=rng.dirichlet(np.ones(size)*alpha); return x
def sparse(rng,size,k):
    x=np.zeros(size); idx=rng.choice(size,size=min(k,size),replace=False); vals=rng.dirichlet(np.ones(len(idx))); x[idx]=vals; return x
def near_crystal(rng,size,eps,base='delta'):
    if base=='delta': q=np.zeros(size); q[rng.integers(size)]=1.0
    elif base=='uniform': q=np.ones(size)/size
    else: q=dirichlet(rng,size,0.5)
    return (1-eps)*q+eps*np.ones(size)/size

def main():
    t0=time.time(); out={}; u=U1
    # known face and slice surplus table
    den=5-u-u*u; p1=np.zeros(7); p1[0]=1/den; p1[1]=p1[2]=(1-u)/den; p1[3]=1/den; p1[5]=(1+u-u*u)/den
    with open(OUT/'exact_p2_weights.json') as f: ep=json.load(f); p2=np.zeros(49)
    for rec in ep['weights_exact_Q_u']: p2[rec['index']]=rec['float']
    p2=p2/p2.sum()
    S3=states(3); Hidx=[i for i,x in enumerate(S3) if (x[0]+2*x[1]+3*x[2])%7==0]; pH=np.zeros(343); pH[Hidx]=1/49
    with open(OUT/'n2_minimizers.json') as f: J2=json.load(f); p2s6=np.array([o for o in J2 if abs(o['s']-.6)<1e-12][0]['p'])
    # build S62/S65/p*
    def solve_support(n,s,Sl):
        W=tensor_W(s,n); k=len(Sl); M=np.zeros((k+1,k+1)); b=np.zeros(k+1); M[:k,:k]=W[np.ix_(Sl,Sl)]; M[:k,k]=-1; M[k,:k]=1; b[k]=1
        sol=np.linalg.solve(M,b); pp=np.zeros(7**n); pp[Sl]=sol[:k]; return pp
    S62=[3,18,20,29,30,34,38,39,43,48,54,57,59,64,67,73,74,98,108,117,118,127,131,132,137,139,140,142,143,152,162,171,176,178,193,194,196,205,207,214,216,218,229,231,240,258,266,268,275,276,278,280,290,292,295,300,302,305,307,310,319,337]
    S65=[10,20,22,23,29,30,34,39,43,45,48,54,57,59,61,64,73,74,79,98,108,117,118,127,131,132,137,139,140,142,152,162,171,172,176,178,193,194,196,205,207,214,216,227,229,231,240,258,266,268,275,276,278,280,281,283,290,292,300,301,302,304,306,319,337]
    pS62=solve_support(3,.6,S62); pS65=solve_support(3,.6,S65); pstar=pstar_numpy()
    known=[('H u1',pH,3),('p2',p2,2),('p1^2',np.kron(p1,p1),2),('p1^3',np.kron(p1,np.kron(p1,p1)),3),('p1^4',np.kron(np.kron(p1,p1),np.kron(p1,p1)),4),('p1xp2',np.kron(p1,p2),3),('uniform n2',np.ones(49)/49,2),('uniform n3',np.ones(343)/343,3),('S62',pS62,3),('S65',pS65,3),('p*',pstar,3),('S20 s=.6',p2s6,2)]
    krows=[]
    for name,p,n in known:
        d=slice_delta(p,n); krows.append(dict(name=name,n=n,parent_RJ=d['parent']['RJ'],parent_R2=d['parent']['R2'],weighted_slice_RJ=d['slice_RJ_weighted'],weighted_slice_R2=d['slice_R2_weighted'],Delta_RJ=d['Delta_RJ'],Delta_R2=d['Delta_R2'],slices=d['slices']))
        print('KNOWN',name,'RJ',d['parent']['RJ'],'wslice',d['slice_RJ_weighted'],'Delta',d['Delta_RJ'],flush=True)
    out['known']=krows
    # p2 slice values detailed
    p2det=slice_delta(p2,2); out['p2_detail']=p2det
    print('p2 slices',[(a,round(w,6),round(r,6)) for a,w,r,r2 in p2det['slices']],'weighted',p2det['slice_RJ_weighted'],'Delta',p2det['Delta_RJ'])
    # n1 search (R_J>=0; Delta=R_J)
    rng=np.random.default_rng(2601); n1rows=[]; min1=(1e9,None); neg1=0; eq1=0; eq_examples=[]
    def add1(p,kind):
        nonlocal min1,neg1,eq1
        r=eval_p(p,1)['RJ']; rec=dict(kind=kind,RJ=r,p=[float(x) for x in p])
        if r<min1[0]: min1=(r,rec)
        if r<-1e-10: neg1+=1
        if abs(r)<1e-10:
            eq1+=1
            if len(eq_examples)<8: eq_examples.append(rec)
        return r
    for kind,alpha,count in [('dir.05',.05,4000),('dir.2',.2,4000),('dir.5',.5,4000),('dir1',1,4000),('dir5',5,4000)]:
        for _ in range(count): add1(dirichlet(rng,7,alpha),kind)
    for k in range(1,8):
        for _ in range(500): add1(sparse(rng,7,k),'sparse%d'%k)
    for eps in [1e-1,1e-2,1e-3,1e-4,1e-6,1e-8,1e-10]:
        for _ in range(300): add1(near_crystal(rng,7,eps),'near%.0e'%eps)
    # uniform on edges, point masses, uniform all
    for a in range(7):
        p=np.zeros(7); p[a]=1; add1(p,'point')
        p=np.zeros(7); p[a]=p[(a+1)%7]=.5; add1(p,'edge')
    add1(np.ones(7)/7,'uniform')
    out['n1_search']=dict(min_RJ=min1[0],min_info=min1[1],negative_count=neg1,equality_count=eq1,equality_examples=eq_examples)
    print('N1 min',min1[0],'neg',neg1,'eq',eq1,'examples kinds',[(e['kind'],e['p']) for e in eq_examples[:5]],flush=True)
    # n2 random arbitrary p
    rng=np.random.default_rng(2602); minD2=(1e9,None); negD2=0; negRJ2=0; eqD2=0; minRJ2=(1e9,None); d2top=[]; count2=0
    def add2(p,kind):
        nonlocal minD2,negD2,negRJ2,eqD2,minRJ2,d2top,count2
        d=slice_delta(p,2); count2+=1; rec=dict(kind=kind,RJ=d['parent']['RJ'],wslice=d['slice_RJ_weighted'],Delta=d['Delta_RJ'],p=[float(x) for x in p])
        if rec['Delta']<minD2[0]: minD2=(rec['Delta'],rec)
        if rec['Delta']<-1e-10: negD2+=1
        if rec['RJ']<-1e-10: negRJ2+=1
        if abs(rec['Delta'])<1e-10: eqD2+=1
        if rec['RJ']<minRJ2[0]: minRJ2=(rec['RJ'],rec)
        if len(d2top)<10 or rec['Delta']<max(x[0] for x in d2top):
            d2top.append((rec['Delta'],rec)); d2top=sorted(d2top,key=lambda x:x[0])[:10]
    for alpha,count in [(.05,500),(.2,500),(.5,500),(1,500),(5,500)]:
        for _ in range(count): add2(dirichlet(rng,49,alpha),'dir%.2g'%alpha)
    for k in [2,3,5,10,20,30,40]:
        for _ in range(150): add2(sparse(rng,49,k),'sparse%d'%k)
    for eps in [1e-2,1e-4,1e-6,1e-8]:
        for _ in range(200): add2(near_crystal(rng,49,eps),'near%.0e'%eps)
    # affine-line crystals all directions/cosets in F7^2 (some equalities)
    for dx in range(7):
        for dy in range(7):
            if dx==0 and dy==0: continue
            for off in range(7):
                p=np.zeros(49); pts=set()
                for t in range(7): pts.add(((dx*t+off)%7,(dy*t)%7))
                for x,y in pts: p[x*7+y]+=1/7
                add2(p,'line(%d,%d,%d)'%(dx,dy,off))
    out['n2_search']=dict(count=count2,min_Delta=minD2[0],min_Delta_info=minD2[1],negative_Delta_count=negD2,negative_RJ_count=negRJ2,equality_Delta_count=eqD2,min_RJ=minRJ2[0],min_RJ_info=minRJ2[1],lowest_Delta_examples=[r for _,r in d2top[:5]])
    print('N2 count',count2,'minD',minD2[0],'negD',negD2,'negRJ',negRJ2,'eqD',eqD2,'minRJ',minRJ2[0],'kind',minD2[1]['kind'],flush=True)
    # n3 random arbitrary p
    rng=np.random.default_rng(2603); minD3=(1e9,None); negD3=0; negRJ3=0; eqD3=0; minRJ3=(1e9,None); d3top=[]; count3=0
    def add3(p,kind):
        nonlocal minD3,negD3,negRJ3,eqD3,minRJ3,d3top,count3
        d=slice_delta(p,3); count3+=1; rec=dict(kind=kind,RJ=d['parent']['RJ'],wslice=d['slice_RJ_weighted'],Delta=d['Delta_RJ'])
        if rec['Delta']<minD3[0]: minD3=(rec['Delta'],rec); rec['p']=[float(x) for x in p]
        if rec['Delta']<-1e-10: negD3+=1
        if rec['RJ']<-1e-10: negRJ3+=1
        if abs(rec['Delta'])<1e-10: eqD3+=1
        if rec['RJ']<minRJ3[0]: minRJ3=(rec['RJ'],rec)
        if len(d3top)<10 or rec['Delta']<max(x[0] for x in d3top):
            d3top.append((rec['Delta'],rec)); d3top=sorted(d3top,key=lambda x:x[0])[:10]
    for alpha,count in [(.2,100),(.5,100),(1,100),(5,100)]:
        for _ in range(count): add3(dirichlet(rng,343,alpha),'dir%.2g'%alpha)
    for k,count in [(1,30),(2,30),(3,40),(5,50),(10,70),(20,80),(50,80),(100,70),(200,50)]:
        for _ in range(count): add3(sparse(rng,343,k),'sparse%d'%k)
    for eps in [1e-2,1e-4,1e-6]:
        for _ in range(100): add3(near_crystal(rng,343,eps),'near%.0e'%eps)
    # products / line crystals tensor etc
    for _ in range(50): add3(np.kron(sparse(rng,7,rng.integers(1,8)),p2),'sparse_p2prod')
    out['n3_search']=dict(count=count3,min_Delta=minD3[0],min_Delta_info=minD3[1],negative_Delta_count=negD3,negative_RJ_count=negRJ3,equality_Delta_count=eqD3,min_RJ=minRJ3[0],min_RJ_info=minRJ3[1],lowest_Delta_examples=[r for _,r in d3top[:5]])
    print('N3 count',count3,'minD',minD3[0],'negD',negD3,'negRJ',negRJ3,'eqD',eqD3,'minRJ',minRJ3[0],'kind',minD3[1]['kind'],flush=True)
    # Iteration tests: per-level surplus to n1 leaves for known points
    iterrows=[]
    for name,p,n in known:
        if n not in (2,3): continue
        if n==2:
            d=slice_delta(p,2); leaf=d['slice_RJ_weighted']; deltas=[d['Delta_RJ']]
        else:
            d1=slice_delta(p,3); leaf=0.0; d2sum=0.0
            for a,w,pa in slices_p(p,3):
                dd=slice_delta(pa,2); leaf+=w*dd['slice_RJ_weighted']; d2sum+=w*dd['Delta_RJ']
            deltas=[d1['Delta_RJ'],d2sum]
        iterrows.append(dict(name=name,n=n,parent_RJ=eval_p(p,n)['RJ'],leaf_n1_weighted_RJ=leaf,surplus_by_level=deltas,total_surplus=sum(deltas),identity_residual=eval_p(p,n)['RJ']-(leaf+sum(deltas))))
    out['iteration']=iterrows
    print('ITER',[(r['name'],round(r['parent_RJ'],6),round(r['leaf_n1_weighted_RJ'],6),[round(x,6) for x in r['surplus_by_level']]) for r in iterrows],flush=True)
    out['correction_phase25']='Phase25 w1 rj_r2 leaf weights omitted the unnormalized root row mass sum_y K_xy for nonstationary slices, under-reporting nonface slice R_J/R2. Phase26 evaluator uses unnormalized K and den prefix weights; p2 weighted slice R_J=.120482 (w4/w3 correct), not .110084 (w2). H slice R_J=0 remains 0.'
    out['total_wall']=round(time.time()-t0,1)
    with open(OUT/'rj_slicing.json','w') as f: json.dump(out,f,indent=1)
    print('wrote wall',out['total_wall'])
if __name__=='__main__': main()
