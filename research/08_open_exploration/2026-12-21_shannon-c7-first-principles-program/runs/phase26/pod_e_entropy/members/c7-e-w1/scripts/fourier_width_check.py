#!/usr/bin/env python3
"""Phase-12: independent H2(q), sum q^2, q-support for u1-face global minimizers
p1,p2,p1^3,p1xp2,H,uniform and products; confirms Fourier-width lemma failures."""
import sys, os, json, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from entropy_lib import tensor_W, OUT, U1, THETA, states
ln7=math.log(7)
def face_check(p,n,s=U1):
    p=np.asarray(p,float); p=p/p.sum(); W=tensor_W(s,n)
    m=float(p@W@p); Wp=W@p; res=float(np.max(np.abs(Wp-(THETA**(-n))*np.ones(7**n))))
    return m,res
def metrics(name,p,n,check=True,kind=''):
    p=np.asarray(p,float); p=p/p.sum(); G=7**n
    if check: m,res=face_check(p,n)
    else: m=float(p@tensor_W(U1,n)@p); res=None
    hat=np.fft.fftn(p.reshape((7,)*n)).reshape(-1)  # unnormalized sum, magnitudes invariant
    abs2=np.abs(hat)**2; norm2hat=float(abs2.sum()); parseval_err=abs(norm2hat-G*float((p*p).sum()))
    q=abs2/norm2hat; sumq2=float((q*q).sum()); H2q=-math.log(sumq2)
    H2p=-math.log(float((p*p).sum())); target=n/3*ln7; coll_target=7**(-n/3)
    # q support count relative threshold
    qsupp=int((abs2>1e-14*abs2.max()).sum())
    quartic_ratio=sumq2/coll_target  # = sum|hat|^4/(G^{5/3}||p||^4) since sumq2=sum|hat|^4/norm2hat^2
    return dict(name=name,n=n,kind=kind,support=int((p>1e-14).sum()),m=m,Wp_residual=res,
                norm2_p=float((p*p).sum()),H2p=H2p,hat_norm2=norm2hat,parseval_err=parseval_err,
                q_support=qsupp,sum_q2=sumq2,H2q=H2q,target_H2q=target,FAIL_H2q=bool(H2q>target+1e-12),margin_H2q=H2q-target,
                Renyi2_sum=H2p+H2q,Renyi2_required=n*ln7,Renyi2_holds=bool(H2p+H2q>=n*ln7-1e-10),
                collision_target=coll_target,collision_norm2_ratio=float((p*p).sum())/coll_target,
                quartic_ratio_vs_threshold=quartic_ratio,quartic_holds=bool(sumq2>=coll_target-1e-12),
                H2p_above_floor=bool(H2p>=coll_target*0+2/3*n*ln7-1e-12)) # H2p vs (2/3)nln7 floor for reference
# p1 n1 exact
u=U1; den=5-u-u*u
p1=np.zeros(7); p1[0]=1/den; p1[1]=p1[2]=(1-u)/den; p1[3]=1/den; p1[5]=(1+u-u*u)/den
# p2 n2 stored
with open(OUT/'n2_minimizers.json') as f: J2=json.load(f)
p2=np.array([o for o in J2 if abs(o['s']-U1)<1e-12][0]['p']); p2=p2/p2.sum()
# H n3
S=states(3); Hidx=[i for i,x in enumerate(S) if (x[0]+2*x[1]+3*x[2])%7==0]; pH=np.zeros(343); pH[Hidx]=1/49
rows=[]
rows.append(metrics('p1',p1,1,True,'u1 face vertex support5'))
rows.append(metrics('uniform n1',np.ones(7)/7,1,True,'u1 face interior'))
rows.append(metrics('p1 x p1',np.kron(p1,p1),2,True,'product u1 global'))
rows.append(metrics('p2',p2,2,True,'u1 face nonlinear vertex support21'))
rows.append(metrics('uniform n2',np.ones(49)/49,2,True,'u1 face interior'))
rows.append(metrics('p1^3',np.kron(p1,np.kron(p1,p1)),3,True,'product u1 global'))
rows.append(metrics('p1 x p2',np.kron(p1,p2),3,True,'product u1 global'))
rows.append(metrics('p2 x p1',np.kron(p2,p1),3,True,'product u1 global'))
rows.append(metrics('H hyperplane',pH,3,True,'u1 global support49'))
rows.append(metrics('uniform n3',np.ones(343)/343,3,True,'u1 face interior'))
rows.append(metrics('p1^4',np.kron(p1,np.kron(p1,np.kron(p1,p1))),4,False,'product u1 global (no full W check)'))
rows.append(metrics('p2^2',np.kron(p2,p2),4,False,'product u1 global (no full W check)'))
rows.append(metrics('p1 x p2 x p1',np.kron(np.kron(p1,p2),p1),4,False,'product u1 global (no full W check)'))
out=dict(rows=rows,note='Unnormalized DFT hat p(xi)=sum_x p_x zeta^{xi.x}; q=abs2/sum abs2; Parseval sum abs2=7^n sum p^2. H2(q)>=(n/3)ln7 target fails iff sum q^2<7^{-n/3} (quartic inequality fails).')
with open(OUT/'fourier_width_check.json','w') as f: json.dump(out,f,indent=1)
for r in rows:
 print('%-14s n%d supp%4d H2p=%.6f qsupp=%4d sumq2=%.6f H2q=%.6f target=%.6f FAIL=%s R2sum=%.4f req=%.4f H2p_floor=%s res=%s'%(r['name'],r['n'],r['support'],r['H2p'],r['q_support'],r['sum_q2'],r['H2q'],r['target_H2q'],r['FAIL_H2q'],r['Renyi2_sum'],r['Renyi2_required'],r['H2p_above_floor'],r['Wp_residual']))
