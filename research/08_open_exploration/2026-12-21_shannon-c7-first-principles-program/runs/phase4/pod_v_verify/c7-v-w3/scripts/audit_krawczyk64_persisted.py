#!/usr/bin/env python3
"""Exact-rational interval Krawczyk audit of w3 persisted p4_krawczyk64_certificates
entries E77_8 and E77_30 (and optionally all four) using persisted xstar floats,
free/fixed lists, exact Fraction intervals. No float trust for inclusion.
"""
import sys,os,json,time
from fractions import Fraction as F
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(HERE,'..','outputs')
ROOT=os.path.normpath(os.path.join(HERE,'..','..','..','..','..'))
W3=os.path.join(ROOT,'runs','phase4','pod_t_tensor','agents','c7-t-w3','outputs')
E77=json.load(open(os.path.join(ROOT,'runs','phase2','pod_t_tensor','agents','c7-t-w4','outputs','escape77_milp.json')))

def T_of(idx):
    T=[[[F(0) for _ in range(7)] for _ in range(7)] for _ in range(7)]
    for v in range(7): T[v][v][v]=F(1)
    for (u,a,b) in E77['supports'][idx]['O']: T[int(u)][int(a)][int(b)]=F(1)
    return T
def fa(a,b): return (a[0]+b[0],a[1]+b[1])
def fs(a,b): return (a[0]-b[1],a[1]-b[0])
def fm(a,b):
    c=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]]; return (min(c),max(c))
Z=(F(0),F(0))

def audit(cert_name,idx,R=F(1,10**10)):
    T=T_of(idx); cert=json.load(open(os.path.join(W3,'p4_krawczyk64_certificates.json')))[cert_name]
    free=cert['free_vars']; fixed=cert['fixed_vars']; xstar=cert['xstar_maps_flat_float_84']
    C=[F(float(v)) for v in xstar]
    supp=[(u,a,b,int(T[u][a][b])) for u in range(7) for a in range(7) for b in range(7) if T[u][a][b]!=0]
    # exact Jacobian at center (Fractions), selected columns
    Afree=[]; fixed_set=set(fixed)
    Jsel=[[F(0)]*64 for _ in range(64)]
    # build per column j=0..63
    for j,c in enumerate(free):
        m=c//28; rem=c%28; i0=rem//7; u0=rem%7
        for (u,a,b,t) in supp:
            if m==0:
                if u!=u0: continue
                for jj in range(4):
                    for kk in range(4):
                        Jsel[(i0*4+jj)*4+kk][j]+=C[28+jj*7+a]*C[56+kk*7+b]*t
            elif m==1:
                if a!=u0: continue
                for ii in range(4):
                    for kk in range(4):
                        Jsel[(ii*4+i0)*4+kk][j]+=C[ii*7+u]*C[56+kk*7+b]*t
            else:
                if b!=u0: continue
                for ii in range(4):
                    for jj in range(4):
                        Jsel[(ii*4+jj)*4+i0][j]+=C[ii*7+u]*C[28+jj*7+a]*t
    out={'candidate':cert_name,'index':idx,'T_nnz':len(supp),'T_offdiag':len(supp)-7,'R':float(R)}
    # exact F0 at center
    F0=[F(0)]*64
    for (u,a,b,t) in supp:
        for i in range(4):
            if C[i*7+u]==0: continue
            for j in range(4):
                if C[28+j*7+a]==0: continue
                for k in range(4):
                    if C[56+k*7+b]==0: continue
                    F0[(i*4+j)*4+k]+=C[i*7+u]*C[28+j*7+a]*C[56+k*7+b]*t
    for i in range(4): F0[(i*4+i)*4+i]-=1
    out['F_center_max_float']=float(max(abs(v) for v in F0))
    # exact row rank mod two primes (sanity)
    def rank_mod(M,p):
        A=[[int(x.numerator%p)*pow(int(x.denominator%p),p-2,p)%p for x in row] for row in M]; n=len(A); m=len(A[0]); r=0
        for col in range(m):
            piv=next((i for i in range(r,n) if A[i][col]),None)
            if piv is None: continue
            A[r],A[piv]=A[piv],A[r]; inv=pow(A[r][col],p-2,p); A[r]=[x*inv%p for x in A[r]]
            for i in range(n):
                if i!=r and A[i][col]:
                    f=A[i][col]; A[i]=[(A[i][t]-f*A[r][t])%p for t in range(m)]
            r+=1
            if r==n: break
        return r
    out['Jsel_rank_mod_p']=[rank_mod(Jsel,p) for p in [1000003,1000033]]
    Jnum=np.array([[float(Jsel[i][j]) for j in range(64)] for i in range(64)])
    B=np.linalg.inv(Jnum); Bq=[[F(float(B[i][j])) for j in range(64)] for i in range(64)]
    zq=[sum((Bq[i][j]*F0[j] for j in range(64)),F(0)) for i in range(64)]
    # map intervals
    ivs={}
    for kk in range(84):
        c=C[kk]; ivs[kk]=(c-R,c+R) if kk in set(free) else (c,c)
    Miv=[[[ivs[m*28+i*7+u] for u in range(7)] for i in range(4)] for m in range(3)]
    Aiv,Biv,Civ=Miv
    # interval J columns sparse
    Jcols=[]
    for c in free:
        m=c//28; rem=c%28; i0=rem//7; u0=rem%7; col=[]
        if m==0:
            for jj in range(4):
                for kk in range(4):
                    s=Z
                    for (u,a,b,t) in supp:
                        if u!=u0: continue
                        s=fa(s,fm(fm(Biv[jj][a],Civ[kk][b]),(F(t),F(t))))
                    if s!=(0,0): col.append(((i0,jj,kk),s))
        elif m==1:
            for ii in range(4):
                for kk in range(4):
                    s=Z
                    for (u,a,b,t) in supp:
                        if a!=u0: continue
                        s=fa(s,fm(fm(Aiv[ii][u],Civ[kk][b]),(F(t),F(t))))
                    if s!=(0,0): col.append(((ii,i0,kk),s))
        else:
            for ii in range(4):
                for jj in range(4):
                    s=Z
                    for (u,a,b,t) in supp:
                        if b!=u0: continue
                        s=fa(s,fm(fm(Aiv[ii][u],Biv[jj][a]),(F(t),F(t))))
                    if s!=(0,0): col.append(((ii,jj,i0),s))
        Jcols.append(col)
    # BJ intervals
    BJ=[[[F(0),F(0)] for _ in range(64)] for _ in range(64)]
    for j,col in enumerate(Jcols):
        for (tri,iv) in col:
            k=(tri[0]*4+tri[1])*4+tri[2]
            for i in range(64):
                bij=Bq[i][k]
                if bij==0: continue
                a=fm((bij,bij),iv); cur=BJ[i][j]; cur[0]+=a[0]; cur[1]+=a[1]
    margins=[]
    for t in range(64):
        slo=F(0); shi=F(0)
        for j in range(64):
            mlo=(F(1) if t==j else F(0))-BJ[t][j][1]
            mhi=(F(1) if t==j else F(0))-BJ[t][j][0]
            cands=[mlo*(-R),mlo*R,mhi*(-R),mhi*R]
            slo+=min(cands); shi+=max(cands)
        c=C[free[t]]; xlo=c-R; xhi=c+R
        Klo=c-zq[t]+slo; Khi=c-zq[t]+shi
        margins.append(min(Klo-xlo,xhi-Khi))
    out['inclusion_exact']=all(m>0 for m in margins)
    out['min_margin_exact_float']=float(min(margins)); out['w3_float_margin']=cert.get('min_margin'); out['w3_status']=cert.get('status')
    return out

if __name__=='__main__':
    allout={}; allok=True
    for name,idx in [('E77_8_rank(7, 7, 6)_sz34',8),('E77_30_rank(7, 7, 6)_sz34',30),('E77_9_rank(7, 7, 7)_sz33',9),('E77_20_rank(7, 7, 6)_sz34',20)]:
        t=time.time(); r=audit(name,idx); r['seconds']=round(time.time()-t,2); allout[name]=r; allok=allok and r['inclusion_exact']
        print(name,r['inclusion_exact'],'margin',r['min_margin_exact_float'],'w3',r['w3_float_margin'],'rank',r['Jsel_rank_mod_p'],'sec',r['seconds'],flush=True)
    allout['_all_four_exact_pass']=allok
    with open(os.path.join(OUT,'audit_krawczyk64_persisted.json'),'w') as fh: json.dump(allout,fh,indent=1)
    print('ALL FOUR:',allok)
