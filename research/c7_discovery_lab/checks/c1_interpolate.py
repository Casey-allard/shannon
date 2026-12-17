#!/usr/bin/env python3
# Recover C1(s)=P/Q mod p from sampled values; find minimal max(deg P,deg Q).
import numpy as np, json, pathlib, time
import c1_modular as cm
P=cm.PRIME; HERE=pathlib.Path(__file__).resolve().parent

def rows_for(xs,ys,T):
    xs=np.asarray(xs,dtype=np.int64)%P; ys=np.asarray(ys,dtype=np.int64)%P
    N=len(xs); M=np.empty((N,2*(T+1)),dtype=np.int64)
    xp=np.ones(N,dtype=np.int64)
    for j in range(T+1):
        M[:,j]=xp
        M[:,T+1+j]=(-ys*xp)%P
        xp=(xp*xs)%P
    return M

def rank_mod(A):
    A=A.copy()%P; nr,nc=A.shape; r=0
    for c in range(nc):
        nz=np.flatnonzero(A[r:,c])
        if nz.size==0: continue
        piv=r+int(nz[0])
        if piv!=r: A[[r,piv]]=A[[piv,r]]
        inv=pow(int(A[r,c]),P-2,P); A[r]=(A[r]*inv)%P
        if r+1<nr:
            f=A[r+1:,c].copy(); A[r+1:] = (A[r+1:] - f[:,None]*A[r][None,:])%P
        r+=1
        if r==nr: break
    return r

def nullspace_mod(A):
    A=A.copy()%P; nr,nc=A.shape; piv=[]; r=0
    for c in range(nc):
        nz=np.flatnonzero(A[r:,c])
        if nz.size==0: continue
        pv=r+int(nz[0]); A[[r,pv]]=A[[pv,r]]; inv=pow(int(A[r,c]),P-2,P); A[r]=(A[r]*inv)%P
        for rr in range(nr):
            if rr!=r and A[rr,c]:
                f=int(A[rr,c]); A[rr]=(A[rr]-f*A[r])%P
        piv.append(c); r+=1
        if r==nr: break
    free=[c for c in range(nc) if c not in set(piv)]
    basis=[]
    for fc in free:
        v=np.zeros(nc,dtype=np.int64); v[fc]=1
        for ii in range(len(piv)-1,-1,-1):
            c=piv[ii]; v[c]=(-int(A[ii,c:].astype(object)@v[c:].astype(object)))%P if False else (-int((A[ii,c:].astype(object)@v[c:].astype(object))%P))%P
        basis.append(v)
    return basis

def polyeval(coefs,x):
    # coefs low-to-high, x int mod P
    acc=0
    for a in reversed(coefs): acc=(acc*x+int(a))%P
    return acc

def try_T(xs,ys,T):
    M=rows_for(xs,ys,T); r=rank_mod(M); return M.shape[1]-r, r

if __name__=='__main__':
    for nm in ['S21','S20']:
        z=np.load(HERE/f'c1_mod_samples_{nm}.npy'); xs,ys=z[0],z[1]; N=len(xs)
        print(nm,'N',N,flush=True); t0=time.time()
        lo,hi=0,120; found=None
        for T in range(0,121):
            nu,rr=try_T(xs,ys,T)
            if T%10==0 or nu>0: print(' T',T,'nullity',nu,'rank',rr,'elapsed',round(time.time()-t0,1),flush=True)
            if nu>0: found=T; break
        print(nm,'FOUND T',found,flush=True)
        if found is not None:
            M=rows_for(xs,ys,found); bas=nullspace_mod(M); print('basis',len(bas),flush=True)
            for bi,v in enumerate(bas[:5]):
                Pc=v[:found+1]; Qc=v[found+1:]
                ok=all((polyeval(Pc,int(x))-int(y)*polyeval(Qc,int(x)))%P==0 for x,y in zip(xs,ys))
                # check extra sample points 201..250
                ok2=True; cnt=0
                for sx in range(201,251):
                    y=cm.c1_mod(cm.S21 if nm=='S21' else cm.S20,sx,P)
                    if y is not None:
                        cnt+=1
                        if (polyeval(Pc,sx)-y*polyeval(Qc,sx))%P: ok2=False; break
                print(' basis',bi,'ok',ok,ok2,'cnt',cnt,'degN',max(i for i,a in enumerate(Pc) if a),'degD',max(i for i,a in enumerate(Qc) if a),flush=True)
                np.save(HERE/f'c1_interp_{nm}.npy',np.concatenate([Pc,Qc]))
                break
        print(nm,'done',time.time()-t0,flush=True)