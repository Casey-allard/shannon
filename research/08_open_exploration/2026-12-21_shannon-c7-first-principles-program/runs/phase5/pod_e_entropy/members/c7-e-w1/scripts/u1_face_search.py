#!/usr/bin/env python3
"""Phase-5: directed test of s=u1 stationary face M_n=Delta cap ker(R_n):
known vertices p1,p2, products, plus random LP vertices; TRMI/RENYI(3/2)/RENYI-LP ratios."""
import sys, os, json, math, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.optimize import linprog
from entropy_lib import tensor_W, features, OUT, U1, THETA

def score(name,p,n,s=U1):
    p=np.asarray(p,float); p=p/p.sum(); W=tensor_W(s,n); m=float(p@W@p); f=features(p,s,n)
    t=s**1.5; Et=float(p@tensor_W(t,n)@p); D=(math.log(Et)-1.5*math.log(m))/0.5
    nD=n*f['Delta']; qx=f['qx']; lam=f['Lambda']; eta=1-qx
    if n==1: Fb=qx+eta*math.sqrt(s)
    else: Fb=qx+eta*((1-(n*lam/eta-1)/(n-1))*math.sqrt(s)+((n*lam/eta-1)/(n-1))*(s**(n/2))) if eta>0 else 0.0
    BLP=-math.log(m)+2*math.log(Fb) if Fb>0 else -float('inf')
    return dict(name=name,n=n,s=s,supp=int((p>1e-12).sum()),m=m,H=f['H'],Delta=f['Delta'],Lambda=lam,qx=qx,
                Iq=f['Iq'],TRMI_ratio=f['Delta']/(f['Iq']/n),TRMI_holds=bool(8*nD>=f['Iq']-1e-10),
                D32=D,RENYI32_ratio=8*nD/D if D>1e-12 else None,RENYI32_holds=bool(8*nD>=D-1e-9),
                B_LP=BLP,RENYI_LP_ratio=8*nD/BLP if BLP>1e-12 else None,RENYI_LP_holds=bool(8*nD>=BLP-1e-9))

out={}
# p1,p2 at u1
n1=json.loads((OUT/'n1_exact.json').read_text())
# reconstruct p1 shift1 from branch formula u1
den=5-U1-U1*U1; pb=np.zeros(7); pb[0]=1/den; pb[1]=(1-U1)/den; pb[2]=(1-U1)/den; pb[3]=1/den; pb[5]=(1+U1-U1*U1)/den
p1=np.roll(pb,1)
J2=json.loads((OUT/'n2_minimizers.json').read_text()); o2u=[o for o in J2 if abs(o['s']-U1)<1e-12][0]; p2=np.array(o2u['p'])
known=[]
known.append(score('n2_p2',p2,2))
known.append(score('n2_p1xp1',np.kron(p1,p1),2))
known.append(score('n2_uniform',np.ones(49)/49,2))
p3prod=np.kron(p1,p2)
known.append(score('n3_p1xp2',p3prod,3))
known.append(score('n3_p2xp1',np.kron(p2,p1),3))
known.append(score('n3_p1^3',np.kron(p1,np.kron(p1,p1)),3))
known.append(score('n3_uniform',np.ones(343)/343,3))
out['known']=known
for r in known: print('%-12s n=%d supp=%3d H=%.5f D=%.6f del/l=%.5f TRMIratio=%.6f RENYI32ratio=%.5f RENYILP=%.5f' % (r['name'],r['n'],r['supp'],r['H'],r['Delta'],r['Lambda'],r['TRMI_ratio'],r['RENYI32_ratio'],r['RENYI_LP_ratio']))
# polytope basis for n=2,3
rng=np.random.default_rng(777)
face={}
for n,nverts in [(2,1200),(3,120)]:
    t0=time.time(); N=7**n; W=tensor_W(U1,n); R=W-(THETA**(-n))*np.ones((N,N))
    ev,evec=np.linalg.eigh(R); ker=[evec[:,i] for i in range(N) if abs(ev[i])<1e-8]
    one=np.ones(N)/math.sqrt(N); B=[]
    for v in ker:
        v=v-one*(one@v)
        for b in B: v=v-b*(b@v)
        nv=np.linalg.norm(v)
        if nv>1e-7: B.append(v/nv)
    B=np.array(B).T; p0=np.ones(N)/N; dim=B.shape[1]
    rows=[]; best=None
    for t in range(nverts):
        c=rng.standard_normal(N)
        res=linprog(B.T@c,A_ub=-B,b_ub=p0,bounds=[(None,None)]*dim,method='highs')
        if not res.success: continue
        p=np.maximum(p0+B@res.x,0); p/=p.sum()
        r=score('n%d_LPv%d'%(n,t),p,n); rows.append(r)
        if best is None or r['TRMI_ratio']<best['TRMI_ratio']: best=r
    face['n%d'%n]=dict(n_vertices=len(rows),min_TRMI_ratio=min(r['TRMI_ratio'] for r in rows),min_RENYI32_ratio=min(r['RENYI32_ratio'] for r in rows),min_RENYI_LP_ratio=min(r['RENYI_LP_ratio'] for r in rows),viol_TRMI=sum(not r['TRMI_holds'] for r in rows),viol_RENYI32=sum(not r['RENYI32_holds'] for r in rows),best=best,wall=round(time.time()-t0,1))
    print('face n=%d vertices=%d min TRMI ratio=%.6f at supp %d min R32=%.5f viol TRMI=%d time=%.1fs' % (n,len(rows),face['n%d'%n]['min_TRMI_ratio'],best['supp'],face['n%d'%n]['min_RENYI32_ratio'],face['n%d'%n]['viol_TRMI'],time.time()-t0))
out['face_vertices']=face
(OUT/'u1_face_search.json').write_text(json.dumps(out,indent=1)+'\n')
print('wrote',OUT/'u1_face_search.json')
