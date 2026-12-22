import sys, json, time, os
from pathlib import Path
import numpy as np
R = Path(__file__).resolve().parents[5]
P95W2 = R/'phase95'/'pod_e_entropy'/'members'/'c7-e-w2'/'scripts'
P95W1 = R/'phase95'/'pod_e_entropy'/'members'/'c7-e-w1'/'scripts'
for p in (str(P95W1), str(P95W2)):
    if p not in sys.path: sys.path.insert(0,p)
import lib95 as P95
import lib94_copy as L94
K = {3: np.array([[1,2,3]],dtype=np.int64), 6: P95.K6, 9: P95.K9, 12: P95.K12, 15: P95.K15, 18: P95.K18, 21: P95.K21}
tvec = {21: np.array([0,0,3,0,0,6,0]), 12: np.array([0,0,0,5])}
atoms={}
for n in (3,6,9,12,15,18,21):
    D,wt = L94.build_D_rref(K[n], n, K[n].shape[0])
    st = L94.stats_D(D,wt,n=n)
    w = P95.U1**wt.astype(float); w/=w.sum()
    pmax=max(float(w[D[:,j]!=0].sum()) for j in range(n))
    atoms[n]=dict(R=float(st['R_phi']), pmax=pmax)
eng=P95.CosetEngine(K[21]); T12=P95.ternary_table(12,dtype=np.int8); Tm=np.where(T12==-1,6,T12).astype(np.int64)
cc12=L94.encode_mod7((Tm@K[12].T)%7)
def get_coset_rows(n,c):
    if n==21: return eng.coset(((c*tvec[21])%7).astype(np.int64))
    code=int(L94.encode_mod7(((c*tvec[12])%7)[None,:])[0]); idx=np.flatnonzero(cc12==code); rows=T12[idx]
    return rows,(rows!=0).sum(axis=1).astype(np.int16)
Q={}; DEL={}; RA0={}
SP={n: np.load(R/'phase95'/'pod_e_entropy'/'members'/'c7-e-w1'/'outputs'/f'spectrum_n{n}_Rphi.npy') for n in (12,21)}
for A in (21,12):
    qs=[]
    for c in (0,1):
        rows,wts=get_coset_rows(A,c); w=P95.U1**wts.astype(float); w/=w.sum()
        qs.append(np.array([float(w[rows[:,k]!=0].sum()) for k in range(rows.shape[1])]))
    Q[A]=qs
    vals=[float(SP[A][int(L94.encode_mod7(((c*tvec[A])%7)[None,:])[0])]) for c in range(7)]
    RA0[A]=vals[0]; DEL[A]=vals[0]-vals[1]
def H(A,p):
    v=(1-p)*Q[A][0]+p*Q[A][1]; return max(p,float(v.max()))
def dp_run(N,tol=1e-13,verbose=False):
    dp={}; comp={}
    for n,a in atoms.items():
        if n<=N: dp[n]=[(a['R'],a['pmax'])]; comp[n]=[('atom',n)]
    for n in range(3,N+1,3):
        cand=list(dp.get(n,[])); candc=list(comp.get(n,[]))
        for a in range(3,n//2+1,3):
            b=n-a
            if a not in dp or b not in dp: continue
            for sa in dp[a]:
                for sb in dp[b]:
                    cand.append((sa[0]+sb[0], max(sa[1],sb[1]))); candc.append(('add',a,b,sa,sb))
        for A in (21,12):
            m=n-A
            if m<3 or m not in dp: continue
            for sm in dp[m]:
                pn=H(A,sm[1]); Rn=sm[0]+RA0[A]-DEL[A]*sm[1]
                cand.append((Rn,pn)); candc.append(('f2',A,m,sm))
        order=sorted(range(len(cand)), key=lambda i:(cand[i][0],-cand[i][1]))
        pr=[]; prc=[]; bestp=-1.0
        for i in order:
            r,p=cand[i]
            if p>bestp+tol:
                pr.append((r,p)); prc.append((candc[i],r,p)); bestp=p
        dp[n]=pr; comp[n]=prc
        if verbose and n%3000==0: print('  n',n,'front',len(pr),'R',pr[0][0],'p',pr[0][1],flush=True)
    return dp,comp
N=int(os.environ.get('N','3000')); tol=float(os.environ.get('TOL','1e-13'))
t0=time.time(); dp,comp=dp_run(N,tol,True); print('N',N,'tol',tol,'time',round(time.time()-t0,2),flush=True)
# output best
out={}
for n in range(3,N+1,3):
    best=min(dp[n],key=lambda x:x[0]); out[n]=dict(R=best[0],p=best[1],front=len(dp[n]))
print('first beyond300:')
for n in range(303,min(N,400)+1,3):
    print(n,repr(out[n]['R']),repr(out[n]['p']),'front',out[n]['front'])
print('at N',N,repr(out[N]['R']),repr(out[N]['p']),'R/N',repr(out[N]['R']/N))
print('max front',max(out[n]['front'] for n in out), 'min R/n', min(out[n]['R']/n for n in out), 'at', min(out,key=lambda n:out[n]['R']/n))
np.savez('work/dp_%d_%s.npz'%(N,str(tol).replace('.','p')), ns=np.array(list(out)), Rs=np.array([out[n]['R'] for n in out]), ps=np.array([out[n]['p'] for n in out]), fronts=np.array([out[n]['front'] for n in out]))
