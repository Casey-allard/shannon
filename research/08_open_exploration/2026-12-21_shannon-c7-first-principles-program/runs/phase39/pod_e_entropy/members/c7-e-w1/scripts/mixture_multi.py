#!/usr/bin/env python3
"""Phase-38 w1: exact M>=3 convex-mixture evaluator using common intersection
L=intersection H_k of n9 hitting crystals. Quotient F7^9/L has dimension R;
classes are cosets c in F7^R; each H_k/L is a subspace dim R-3. Row weights
over D9 offsets: sum_k lambda_k W_d 1(K_k d = -K_k x)/Z0; Z0=N theta^-9.
Endpoints/pair slices collapse via active-key caching; full interior loops
over all union cosets."""
import sys, os, json, math, itertools, time, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.optimize import minimize
from phi_collision import phi
from entropy_lib import OUT
u=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u); ln1u=math.log(1/u); N=7**6; Z0=N*theta**(-9)
OFF=np.array(list(itertools.product((0,1,6),repeat=9)),dtype=np.int16)
WT=np.array([u**int(np.sum(row!=0)) for row in OFF],dtype=float)
OFFTUP=[tuple(int(x) for x in row) for row in OFF]

def synd_codes(K):
    Kmod=np.array([[int(x)%7 for x in row] for row in K],dtype=np.int16)
    S=(OFF.astype(np.int32)@Kmod.T.astype(np.int32))%7
    return (S[:,0]*49+S[:,1]*7+S[:,2]).astype(np.int32)

def inv_mod7(A):
    n=len(A); M=[[int(A[i][j])%7 for j in range(n)]+[1 if i==j else 0 for j in range(n)] for i in range(n)]
    for c in range(n):
        p=next((r for r in range(c,n) if M[r][c]),None)
        if p is None: raise ValueError('singular')
        M[c],M[p]=M[p],M[c]; iv=pow(M[c][c],5,7); M[c]=[(x*iv)%7 for x in M[c]]
        for r in range(n):
            if r!=c and M[r][c]:
                f=M[r][c]; M[r]=[(M[r][j]-f*M[c][j])%7 for j in range(2*n)]
    return [[M[i][n+j] for j in range(n)] for i in range(n)]

def row_basis(rows):
    basis={}
    for row in rows:
        v=[int(x)%7 for x in row]
        for p in sorted(basis):
            if v[p]:
                f=v[p]; b=basis[p]; v=[(v[i]-f*b[i])%7 for i in range(len(v))]
        if any(v):
            p=next(i for i,x in enumerate(v) if x); iv=pow(v[p],5,7); v=[(x*iv)%7 for x in v]; basis[p]=v
    return [basis[p] for p in sorted(basis)]

class MultiMixture:
    def __init__(self,Ks,names=None,verbose=False):
        self.Ks=Ks; self.M=len(Ks); self.names=names or [str(i) for i in range(self.M)]
        # combined row basis U (R x 9)
        U=row_basis([row for K in Ks for row in K]); self.R=len(U)
        # pivot columns of U via RREF
        Mred=[[int(x)%7 for x in row] for row in U]; R=self.R; piv=[]; rr=0
        for c in range(9):
            p=next((i for i in range(rr,R) if Mred[i][c]),None)
            if p is None: continue
            Mred[rr],Mred[p]=Mred[p],Mred[rr]; iv=pow(Mred[rr][c],5,7); Mred[rr]=[(x*iv)%7 for x in Mred[rr]]
            for i in range(R):
                if i!=rr and Mred[i][c]:
                    f=Mred[i][c]; Mred[i]=[(Mred[i][j]-f*Mred[rr][j])%7 for j in range(9)]
            piv.append(c); rr+=1
            if rr==R: break
        Up=[[U[i][c] for c in piv] for i in range(R)]; Uinv=inv_mod7(Up)
        self.U=U; self.alpha=[]
        for K in Ks:
            al=[]
            for row in K:
                rp=[int(row[c])%7 for c in piv]
                a=[sum(rp[i]*Uinv[i][j] for i in range(R))%7 for j in range(R)]
                al.append(a)
            self.alpha.append(al)
        # verify alpha U == K
        for k,K in enumerate(Ks):
            for i,row in enumerate(K):
                rec=[sum(self.alpha[k][i][j]*U[j][c] for j in range(R))%7 for c in range(9)]
                assert rec==[int(x)%7 for x in row]
        self.sy=[synd_codes(K) for K in Ks]
        self.by=[]
        for k in range(self.M):
            bk=[[] for _ in range(343)]
            for idx,code in enumerate(self.sy[k]): bk[int(code)].append((idx,float(WT[idx])))
            self.by.append(bk)
        self.coef_const=7**(3-self.R)  # |L|/N = 7^(9-R)/7^6
        # enumerate cosets c in F7^R vectorized
        Nc=7**self.R; cidx=np.arange(Nc,dtype=np.int64); C=np.empty((Nc,R),dtype=np.int16)
        for j in range(R-1,-1,-1): C[:,j]=(cidx//(7**(R-1-j)))%7
        Tks=[]; membs=np.zeros(Nc,dtype=np.int16); cnegs=np.zeros((Nc,self.M),dtype=np.int16)
        for k in range(self.M):
            ak=np.array(self.alpha[k],dtype=np.int32)  # 3xR
            Tk=(C.astype(np.int32)@ak.T)%7
            z=np.all(Tk==0,axis=1); membs+=z.astype(np.int16)
            Tks.append(Tk)
            # neg syndrome code per row
            neg=(-Tk)%7
            cnegs[:,k]=(neg[:,0]*49+neg[:,1]*7+neg[:,2]).astype(np.int16)
        supp=np.where(membs>0)[0]; self.nclasses=len(supp); self.ncosets=Nc
        classes=[]
        for idx in supp:
            memb=int(membs[idx]); mb=0
            for k in range(self.M):
                tk=Tks[k][idx]; 
                if int(tk[0])==0 and int(tk[1])==0 and int(tk[2])==0: mb|=(1<<k)
            d={}
            for k in range(self.M):
                code=int(cnegs[idx,k])
                for offidx,w in self.by[k][code]:
                    if offidx in d: d[offidx][0]|= (1<<k)
                    else: d[offidx]=[1<<k,w]
            items=[(OFFTUP[offidx],w,mask) for offidx,(mask,w) in d.items()]
            classes.append((mb,tuple(int(x) for x in cnegs[idx]),items))
        self.classes=classes
        if verbose: print('MultiMixture R',self.R,'cosets',Nc,'support classes',len(classes),'coef_const',self.coef_const,flush=True)
    def eval(self,lam):
        lam=np.asarray(lam,float); M=self.M; active=[k for k in range(M) if lam[k]>1e-15]
        mask_lam=[0.0]*(1<<M)
        for m in range(1,1<<M):
            low=m & -m; k=low.bit_length()-1; mask_lam[m]=mask_lam[m^low]+lam[k]
        EC=np.zeros(9); EL=np.zeros(9); EH=np.zeros(9); EP=np.zeros(9); Ea=0.0; Cfull=0.0
        phi_cache={}
        def get_phi(C):
            key=round(C,14)
            v=phi_cache.get(key)
            if v is None: v=phi(C); phi_cache[key]=v
            return v
        # group classes if some lambdas zero
        groups=[]
        if len(active)<M:
            actmask=sum(1<<k for k in active); gd={}
            for rec in self.classes:
                mb,cneg,items=rec; am=mb&actmask
                if am==0: continue
                key=(am,tuple(cneg[k] for k in active))
                gd[key]=gd.get(key,0)+1
            for (am,cngs),cnt in gd.items():
                # reconstruct representative items from active k lists
                d={}
                for k in active:
                    for offidx,w in self.by[k][cngs[active.index(k)]]:
                        if offidx in d: d[offidx][0]|= (1<<k)
                        else: d[offidx]=[1<<k,w]
                items=[(OFFTUP[offidx],w,mask) for offidx,(mask,w) in d.items()]
                groups.append((am,items,cnt))
        else:
            for mb,cneg,items in self.classes:
                groups.append((mb,items,1))
        total_mass=0.0
        for mb,items,cnt in groups:
            wc=self.coef_const*sum(lam[k] for k in range(M) if mb&(1<<k))*cnt
            if wc<=0: continue
            its=[]
            for d,W,mask in items:
                ml=mask_lam[mask]
                if ml>1e-300: its.append((d,W*ml))
            if not its: continue
            den=sum(w for d,w in its); total_mass+=wc
            def rec(ps,depth,den2):
                nonlocal Ea,Cfull
                gr={}
                for d,w in ps:
                    z=d[depth]; gr[z]=gr.get(z,0.0)+w
                qv={z:v/den2 for z,v in gr.items()}
                C=sum(v*v for v in qv.values()); H=-sum(v*math.log(v) for v in qv.values() if v>0); ph=get_phi(C)
                nm=wc*den2/den
                EC[depth]+=nm*C; EL[depth]+=nm*(-math.log(C)); EH[depth]+=nm*H; EP[depth]+=nm*ph
                if depth==8: return
                for z,v in gr.items():
                    sub=[(d,w) for d,w in ps if d[depth]==z]
                    rec(sub,depth+1,v)
            rec(its,0,den)
            Ea+=wc*sum(w*sum(1 for x in d if x!=0) for d,w in its)/den
            Cfull+=wc*sum((w/den)**2 for d,w in its)
        target=Ea*ln1u
        return dict(lam=[float(x) for x in lam],total_mass=float(total_mass),Ea=float(Ea),target=float(target),C_full=float(Cfull),
                    R_J=float(np.sum(-np.log(EC))-target),R2=float(EL.sum()-target),R_phi=float(EP.sum()-target),R_full=float(-math.log(Cfull)-target),HminusL=float(EH.sum()-target))

def main():
    t0=time.time()
    K0=[[1,0,1,2,4,1,0,0,6],[0,1,2,3,2,5,0,1,3],[0,0,0,0,0,0,1,2,3]]
    K1=[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]
    K2=[[1,0,6,6,3,5,0,3,5],[0,1,2,5,2,3,0,4,4],[0,0,0,0,0,0,1,2,3]]
    out={}; print('build triple...',flush=True); tb=time.time()
    mm=MultiMixture([K0,K1,K2],['n9best','n9Rphimin','n9localRphi'],verbose=True)
    print('build wall',round(time.time()-tb,2),flush=True)
    out['triple']={'R':mm.R,'ncosets':mm.ncosets,'nclasses':mm.nclasses,'build_wall':round(time.time()-tb,2)}
    # endpoints and pair slices (cached group reduction)
    tests=[('e0',[1,0,0]),('e1',[0,1,0]),('e2',[0,0,1]),('pair01_mid',[.5,.5,0]),('pair02_mid',[.5,0,.5]),('pair12_mid',[0,.5,.5]),('pair01_quarter',[.75,.25,0]),('uniform',[1/3,1/3,1/3]),('w_8_1_1',[.8,.1,.1]),('w_1_8_1',[.1,.8,.1]),('w_1_1_8',[.1,.1,.8])]
    vals={}
    for nm,lam in tests:
        tt=time.time(); r=mm.eval(lam); r['wall']=round(time.time()-tt,3); vals[nm]=r
        print(nm,'R2',round(r['R2'],9),'Rphi',round(r['R_phi'],9),'RJ',round(r['R_J'],9),'Rfull',round(r['R_full'],9),'Ea',round(r['Ea'],9),'mass',round(r['total_mass'],9),'wall',r['wall'],flush=True)
    out['tests']=vals
    samples=[]  # full interior Dirichlet loop disabled: each full-class eval ~39 s
    # bests among all evaluated
    allr=list(vals.values())+samples
    bestR2=min(allr,key=lambda r:r['R2']); bestRphi=min(allr,key=lambda r:r['R_phi'])
    out['best_R2']={k:bestR2[k] for k in ['lam','R2','R_phi','R_J','R_full','Ea','wall'] if k in bestR2}
    out['best_Rphi']={k:bestRphi[k] for k in ['lam','R2','R_phi','R_J','R_full','Ea','wall'] if k in bestRphi}
    out['wall']=round(time.time()-t0,2)
    with open(OUT/'mixture_multi.json','w') as f: json.dump(out,f,indent=1)
    print('BEST R2',out['best_R2'],'BEST Rphi',out['best_Rphi'],'total wall',out['wall'])
if __name__=='__main__': main()
