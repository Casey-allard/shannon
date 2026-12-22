#!/usr/bin/env python3
"""Phase38/w4: common-base shear family coset evaluator and pure validation."""
import itertools,json,math,pathlib,time
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
P=7;u=1/(2*math.cos(math.pi/7));LN=math.log(1/u);TH=7/(1+2*u)
D9=np.array(list(itertools.product((0,1,6),repeat=9)),dtype=np.int16);a9=np.sum(D9!=0,axis=1);w9=(u**a9).astype(float)
pw5=np.array([7**i for i in range(5)],dtype=np.int64);pw3=np.array([7**i for i in range(3)],dtype=np.int32)
phi_cache={}
def phi(C):
    if C<=1/7+1e-14:return math.log(7)
    kk=round(C,12)
    if kk in phi_cache:return phi_cache[kk]
    best=1e9
    for m in range(1,8):
        if abs(C-1/m)<1e-12:best=min(best,math.log(m))
        if m==1:continue
        for k in range(1,m):
            var=C/m-1/(m*m)
            if var<-1e-14:continue
            var=max(0,var);d=math.sqrt(var/(k/m*(1-k/m)));b=1/m+(1-k/m)*d;a=1/m-(k/m)*d
            if a<-1e-12 or b<-1e-12:continue
            a=max(0,a);b=max(0,b);H=0
            if b>0:H-=k*b*math.log(b)
            if a>0:H-=(m-k)*a*math.log(a)
            best=min(best,H)
    phi_cache[kk]=best;return best
# n6 fixed base
v1=np.array([4,5,0,2,5,1],dtype=np.int64);v2=np.array([5,3,4,5,5,6],dtype=np.int64)
# B 5x9 label matrix: [v1,0,0,0];[v2,0,0,0]; coord6;coord7;coord8
B=np.zeros((5,9),dtype=np.int64);B[0,:6]=v1;B[1,:6]=v2;B[2,6]=1;B[3,7]=1;B[4,8]=1
# D9 syndromes labels
BL=(D9@B.T)%P
codes=(BL.astype(np.int64)*pw5[None,:]).sum(axis=1)
groups={}
for code,idx in zip(codes.tolist(),range(len(D9))):groups.setdefault(code,[]).append(idx)
gidx={c:np.array(v,dtype=np.int64) for c,v in groups.items()}
gd={c:(D9[idx],w9[idx]) for c,idx in gidx.items()}
print('label groups',len(groups),'max',max(len(v) for v in groups.values()),'zero',len(groups.get(0,[])),flush=True)

def codeadd(a,b):
    # digits base7 addition mod7; a,b ints 0..7^5-1
    aa=[];bb=[];x=a;y=b
    for _ in range(5):aa.append(x%7);x//=7;bb.append(y%7);y//=7
    return sum(((aa[i]+bb[i])%7)*7**i for i in range(5))
def codesub(a,b):
    aa=[];bb=[];x=a;y=b
    for _ in range(5):aa.append(x%7);x//=7;bb.append(y%7);y//=7
    return sum(((aa[i]-bb[i])%7)*7**i for i in range(5))
# nullspace mod7 helper
def nullspace_mod7(M):
    M=np.array(M,dtype=np.int64)%P;m,n=M.shape;rows=0;pivots=[]
    for col in range(n):
        piv=None
        for r in range(rows,m):
            if M[r,col]%P!=0:piv=r;break
        if piv is None:continue
        M[[rows,piv]]=M[[piv,rows]]
        inv=pow(int(M[rows,col]),-1,P);M[rows]=(M[rows]*inv)%P
        for r in range(m):
            if r!=rows and M[r,col]%P!=0:
                M[r]=(M[r]-M[r,col]*M[rows])%P
        pivots.append(col);rows+=1
        if rows==m:break
    free=[c for c in range(n) if c not in pivots];basis=[]
    for f in free:
        x=np.zeros(n,dtype=np.int64);x[f]=1
        for r,pc in enumerate(pivots):x[pc]=(-M[r,f])%P
        basis.append(x)
    return np.array(basis,dtype=np.int64)
class CommonEval:
    def __init__(self):
        self.crystal_labels={}
    def subspace_labels(self,s):
        # K(s) rows: [v1, s1,0,0], [v2,s2,0,0],[0_6,1,2,3]
        K=np.zeros((3,9),dtype=np.int64);K[0,:6]=v1;K[0,6]=s[0];K[1,:6]=v2;K[1,6]=s[1];K[2,6:]=[1,2,3]
        NS=nullspace_mod7(K) # dim6 x9
        # project B NS.T? basis rows x in F7^9; labels Bx (5)
        L=(NS@B.T)%P
        # row space of L in F7^5; enumerate all 49 labels by combinations coefficients; dimension should2
        # get independent rows; simply enumerate all 7^6 combos too much; reduce basis via RREF/null? use row span unique linear combos of up to6 basis rows: enumerate 7^6=117k manageable once per49? too high; do Gaussian basis
        # row reduce L to rank r <=? pick independent rows
        A=L.copy();rows=0
        for col in range(5):
            piv=None
            for r in range(rows,len(A)):
                if A[r,col]%P!=0:piv=r;break
            if piv is None:continue
            A[[rows,piv]]=A[[piv,rows]];inv=pow(int(A[rows,col]),-1,P);A[rows]=(A[rows]*inv)%P
            for r in range(len(A)):
                if r!=rows and A[r,col]%P!=0:A[r]=(A[r]-A[r,col]*A[rows])%P
            rows+=1
        basis=A[:rows]
        assert rows==2,rows
        labels=set()
        for a in range(7):
            for b in range(7):
                vec=(a*basis[0]+b*basis[1])%P
                labels.add(int((vec*pw5).sum()))
        assert len(labels)==49
        return labels
    def make_q(self,crystals,weights):
        # crystals list s tuples; weights list sum1
        q={}
        for s,w in zip(crystals,weights):
            if w<=1e-16:continue
            ls=self.crystal_labels.get(s)
            if ls is None:ls=self.subspace_labels(s);self.crystal_labels[s]=ls
            for c in ls:q[c]=q.get(c,0.0)+w/49.0
        return q
    def evaluate(self,q,tol=1e-16):
        support=[c for c,v in q.items() if v>tol];Q={c:q[c] for c in support};ss=sum(Q.values());Q={c:v/ss for c,v in Q.items()};support=list(Q)
        n=9;avgEC=np.zeros(n);avgElog=np.zeros(n);avgEphi=np.zeros(n);Cfull=0.0;E=0.0
        for a in support:
            dl=[];wl=[]
            for b in support:
                delta=codesub(b,a);res=gd.get(delta)
                if res is None:continue
                ds,ws=res
                for j in range(len(ds)):
                    dl.append(tuple(int(x) for x in ds[j]));wl.append(Q[b]*float(ws[j]))
            if not dl:continue
            tot=sum(wl);prob=[w/tot for w in wl];qa=Q[a]
            ec=np.zeros(n);el=np.zeros(n);ep=np.zeros(n)
            def rec(ids,lev):
                if not ids:return
                by={}
                for ii in ids:
                    sy=dl[ii][lev];by[sy]=by.get(sy,0.0)+prob[ii]
                ts=sum(by.values())
                if ts<=0:return
                Cc=sum((v/ts)**2 for v in by.values());ec[lev]+=ts*Cc;el[lev]+=ts*(-math.log(Cc));ep[lev]+=ts*phi(Cc)
                if lev+1<n:
                    for sy in by:rec([ii for ii in ids if dl[ii][lev]==sy],lev+1)
            rec(list(range(len(dl))),0)
            avgEC+=qa*ec;avgElog+=qa*el;avgEphi+=qa*ep;Cfull+=qa*sum(p*p for p in prob)
            E+=qa*sum(prob[i]*sum(1 for x in dl[i] if x!=0) for i in range(len(dl)))
        target=E*LN
        return {'support_size':len(support),'R2':float(np.sum(avgElog)-target),'R_J':float(-np.sum(np.log(avgEC))-target),'R_phi':float(np.sum(avgEphi)-target),'R_full':-math.log(Cfull)-target,'target':target,'E':E,'C_full':Cfull}

if __name__=='__main__':
    ce=CommonEval();s=(1,6);q=ce.make_q([s],[1.0]);t=time.time();r=ce.evaluate(q);print('pure s1,6 time',time.time()-t,'support',len(q),r)
    # mixture small test
    rng=np.random.default_rng(1);cs=[(1,6),(2,3),(4,5)];w=rng.dirichlet([1,1,1]);q=ce.make_q(cs,w);t=time.time();r=ce.evaluate(q);print('mix3 time',time.time()-t,'support',len(q),r)
