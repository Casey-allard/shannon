#!/usr/bin/env python3
"""Phase-37 w1: exact convex-mixture evaluator for two distinct n9 hitting
plane crystals p=(1-t)uniform H1 + t uniform H2. Uses x classes by combined
syndrome T=(K1x,K2x) (image size 7^R; R=dim span rows), generic rank6 gives
685 support classes (multiplicity343). Conditional row weights over D9
offsets; trie DP. Verify endpoints, m/Z formula; grid +1D optimize R2/Rphi."""
import sys, os, json, math, itertools, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.optimize import minimize_scalar
from phi_collision import phi
from entropy_lib import OUT
u=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u); ln1u=math.log(1/u); N=7**6
OFF=np.array(list(itertools.product((0,1,6),repeat=9)),dtype=np.int16)
WT=np.array([u**int(np.sum(row!=0)) for row in OFF],dtype=float)
Z0=N*theta**(-9)
OFFTUP=[tuple(int(x) for x in row) for row in OFF]

def synd_code(K):
    # K 3x9; returns codes array 19683
    Kmod=np.array([[int(x)%7 for x in row] for row in K],dtype=np.int16)
    S=(OFF.astype(np.int32)@Kmod.T.astype(np.int32))%7
    return (S[:,0]*49+S[:,1]*7+S[:,2]).astype(np.int32)

def rank_mod7(rows):
    M=[[int(x)%7 for x in row] for row in rows]; R=len(M); C=len(M[0]); rr=0; piv=[]
    for c in range(C):
        p=next((i for i in range(rr,R) if M[i][c]!=0),None)
        if p is None: continue
        M[rr],M[p]=M[p],M[rr]; iv=pow(M[rr][c],5,7); M[rr]=[(x*iv)%7 for x in M[rr]]
        for i in range(R):
            if i!=rr and M[i][c]!=0:
                f=M[i][c]; M[i]=[(M[i][j]-f*M[rr][j])%7 for j in range(C)]
        piv.append(c); rr+=1
        if rr==R: break
    return rr

def image_basis(K1,K2):
    M=np.array(K1+K2,dtype=np.int64)%7  # 6x9
    basis={}
    for col in range(M.shape[1]):
        v=[int(M[i,col]) for i in range(6)]
        for p in sorted(basis):
            if v[p]!=0:
                f=v[p]; b=basis[p]; v=[(v[i]-f*b[i])%7 for i in range(6)]
        if any(v):
            p=next(i for i,x in enumerate(v) if x); iv=pow(v[p],5,7); v=[(x*iv)%7 for x in v]; basis[p]=v
    return [basis[p] for p in sorted(basis)]

class PairMixture:
    def __init__(self,K1,K2,names):
        self.K1=K1; self.K2=K2; self.names=names
        sy1=synd_code(K1); sy2=synd_code(K2)
        self.by1=[[] for _ in range(343)]; self.by2=[[] for _ in range(343)]
        for idx,(c1,c2) in enumerate(zip(sy1,sy2)):
            self.by1[int(c1)].append((idx,float(WT[idx]))); self.by2[int(c2)].append((idx,float(WT[idx])))
        basis=image_basis(K1,K2); self.R=len(basis); self.mult=7**(9-self.R)
        # enumerate image T in F7^6
        classes=[]; pow7=[7**(5-i) for i in range(6)]
        ranges=[range(7)]*self.R
        for coeff in itertools.product(*ranges):
            T=[0]*6
            for a,b in zip(coeff,basis):
                if a:
                    for i in range(6): T[i]=(T[i]+a*b[i])%7
            T=tuple(T); T1=T[:3]; T2=T[3:]
            z1=all(x==0 for x in T1); z2=all(x==0 for x in T2)
            if not (z1 or z2): continue
            # negative syndrome codes
            cneg1=(((-T1[0])%7)*49+((-T1[1])%7)*7+((-T1[2])%7)); cneg2=(((-T2[0])%7)*49+((-T2[1])%7)*7+((-T2[2])%7))
            d={}
            for idx,w in self.by1[cneg1]:
                if idx in d: a,b,ww=d[idx]; d[idx]=(a,w,ww)
                else: d[idx]=(w,0.0,w)
            for idx,w in self.by2[cneg2]:
                if idx in d: a,b,ww=d[idx]; d[idx]=(a,w,ww)
                else: d[idx]=(0.0,w,w)
            items=[(OFFTUP[idx],aW,bW) for idx,(aW,bW,ww) in d.items()]
            c1=(self.mult/N) if z1 else 0.0; c2=(self.mult/N) if z2 else 0.0
            classes.append((c1,c2,items))
        self.classes=classes; self.nclasses=len(classes)
        # sanity Z values for a few classes?
    def eval(self,t):
        lam1=1.0-t; lam2=t
        EC=np.zeros(9); EL=np.zeros(9); EH=np.zeros(9); EP=np.zeros(9); Ea=0.0; Cfull=0.0
        def trie(items,depth,den,Z):
            groups={}
            for d,w in items:
                z=d[depth]; groups[z]=groups.get(z,0.0)+w
            den2=groups; q={z:v/den for z,v in den2.items()}
            C=sum(v*v for v in q.values()); H=-sum(v*math.log(v) for v in q.values() if v>0); ph=phi(C)
            return C,H,ph,q,groups
        total_mass=0.0
        for c1,c2,ab in self.classes:
            wc=lam1*c1+lam2*c2
            if wc<=0: continue
            items=[]
            for d,aW,bW in ab:
                w=lam1*aW+lam2*bW
                if w>1e-300: items.append((d,w))
            den=sum(w for d,w in items); Z=den
            mass=wc
            total_mass+=mass
            # recursive trie
            def rec(its,depth,den2):
                nonlocal Ea,Cfull
                groups={}
                for d,w in its:
                    z=d[depth]; groups[z]=groups.get(z,0.0)+w
                q={z:v/den2 for z,v in groups.items()}
                C=sum(v*v for v in q.values()); H=-sum(v*math.log(v) for v in q.values() if v>0); ph=phi(C)
                node_mass=mass*den2/Z
                EC[depth]+=node_mass*C; EL[depth]+=node_mass*(-math.log(C)); EH[depth]+=node_mass*H; EP[depth]+=node_mass*ph
                if depth==8: return
                for z,v in groups.items():
                    sub=[(d,w) for d,w in its if d[depth]==z]
                    rec(sub,depth+1,v)
            rec(items,0,den)
            # Ea conditional weighted
            Ea+=mass*sum(w*sum(1 for x in d if x!=0) for d,w in items)/den
            Cfull+=mass*sum((w/den)**2 for d,w in items)
        # total_mass should be1; normalize if tiny diff? keep as is
        target=Ea*ln1u
        return dict(t=float(t),total_mass=float(total_mass),Ea=float(Ea),target=float(target),C_full=float(Cfull),
                    R_J=float(np.sum(-np.log(EC))-target),R2=float(EL.sum()-target),R_phi=float(EP.sum()-target),R_full=float(-math.log(Cfull)-target),HminusL=float(EH.sum()-target))

def main():
    # crystals RREF
    K0=[[1,0,1,2,4,1,0,0,6],[0,1,2,3,2,5,0,1,3],[0,0,0,0,0,0,1,2,3]]
    K1=[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]
    K2=[[1,0,6,6,3,5,0,3,5],[0,1,2,5,2,3,0,4,4],[0,0,0,0,0,0,1,2,3]]
    crystals=[('n9best',K0),('n9Rphimin',K1),('n9localRphi',K2)]
    out={'crystals':[{'name':n,'K':K} for n,K in crystals],'Z0':Z0,'N':N,'u':u,'theta':theta}
    pairs_results=[]; t0=time.time()
    pairs=[(0,1,21,True),(0,2,11,False),(1,2,11,False)]
    for i,j,ng,doopt in pairs:
        print('BUILD PAIR',crystals[i][0],crystals[j][0],flush=True); tbuild=time.time()
        pm=PairMixture(crystals[i][1],crystals[j][1],(crystals[i][0],crystals[j][0]))
        print(' built R',pm.R,'classes',pm.nclasses,'build wall',round(time.time()-tbuild,2),flush=True)
        # endpoints
        e0=pm.eval(0.0); e1=pm.eval(1.0); tbench=time.time(); mid=pm.eval(0.5); print(' eval time',round(time.time()-tbench,2),'mid',mid['R2'],mid['R_phi'],flush=True)
        # grid
        ts=[k/ng for k in range(ng+1)] if False else [k/(ng-1) for k in range(ng)]
        grid=[]
        for t in ts:
            r=pm.eval(t); grid.append(r)
        r2min=min(grid,key=lambda r:r['R2']); rpmin=min(grid,key=lambda r:r['R_phi'])
        print('PAIR',crystals[i][0],crystals[j][0],'classes',pm.nclasses,'grid',ng,'R2min grid',r2min['t'],r2min['R2'],'Rphimin grid',rpmin['t'],rpmin['R_phi'],'wallpair',round(time.time()-tbuild,2),flush=True)
        opt={}
        if doopt:
            for obj in ['R2','R_phi']:
                res=minimize_scalar(lambda t: pm.eval(float(t))[obj],bounds=(0.0,1.0),method='bounded',options={'xatol':1e-4,'maxiter':40})
                rr=pm.eval(float(res.x)); opt[obj]=dict(t=float(res.x),value=float(res.fun),full=rr,success=bool(res.success),nfev=int(res.nfev))
                print(' OPT',obj,'t',res.x,'val',res.fun,flush=True)
        pairs_results.append(dict(i=i,j=j,names=[crystals[i][0],crystals[j][0]],rank=pm.R,multiplicity=pm.mult,nclasses=pm.nclasses,endpoint0=e0,endpoint1=e1,grid=grid,grid_min_R2=r2min,grid_min_Rphi=rpmin,opt=opt,wall=round(time.time()-tbuild,2)))
    out['pairs']=pairs_results; out['wall']=round(time.time()-t0,2)
    with open(OUT/'mixture_n9.json','w') as f: json.dump(out,f,indent=1)
    print('wrote wall',out['wall'])
if __name__=='__main__': main()
