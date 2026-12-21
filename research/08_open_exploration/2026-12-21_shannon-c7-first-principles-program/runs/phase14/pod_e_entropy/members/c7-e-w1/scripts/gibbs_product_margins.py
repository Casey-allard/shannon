#!/usr/bin/env python3
"""Phase-11: Gibbs binary-entropy margins for product minimizers at u1 (global at u1)
using factorization p=otimes, m=prod m_i, E=sum E_i, H=sum H_i."""
import sys, os, json, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from entropy_lib import OUT, U1, THETA, states, features
def hbin(t):
    if t<=0 or t>=1: return 0.0
    return -t*math.log(t)-(1-t)*math.log(1-t)
rng=np.random.default_rng(0)
# factor definitions at u1
den=5-U1-U1*U1; p1=np.zeros(7); p1[0]=1/den; p1[1]=p1[2]=(1-U1)/den; p1[3]=1/den; p1[5]=(1+U1-U1*U1)/den; m1=THETA**-1
S=states(3); Hidx=[i for i,x in enumerate(S) if (x[0]+2*x[1]+3*x[2])%7==0]; pH=np.zeros(343); pH[Hidx]=1/49; mH=THETA**-3
with open(OUT/'n2_minimizers.json') as f: J2=json.load(f)
p2=np.array([o for o in J2 if abs(o['s']-U1)<1e-12][0]['p']); m2=float([o for o in J2 if abs(o['s']-U1)<1e-12][0]['m'])
# features per factor for E,H
facts={'p1':(p1,1,m1,features(p1,U1,1)),'p2':(p2,2,m2,features(p2,U1,2)),'H':(pH,3,mH,features(pH,U1,3))}
# precomputed to avoid recompute features pH maybe fine
rows=[]
for name,seq in [('p1^4',['p1']*4),('Hxp1',['H','p1']),('Hxp1xp1',['H','p1','p1']),('p2xp2',['p2','p2']),('Hxp2',['H','p2'])]:
    n=0; m=1.0; E=0.0; H=0.0; p=np.array([1.0])
    for key in seq:
        pp,nn,mm,ff=facts[key]; p=np.kron(p,pp); n+=nn; m*=mm; E+=ff['E']; H+=ff['H']
    # note kron order aligns coordinate factor order; p support product
    r=p/m; mask=p>1e-300; Mbin=float((p[mask]*np.array([hbin(t) for t in r[mask]])).sum()); M1=float((p[mask]*np.array([-t*math.log(t) if t>0 else 0 for t in r[mask]])).sum())
    Lam=E/n; term=n*Lam*math.log(1/U1)
    row=dict(name=name,n=n,kind='product global at u1',m=m,E=E,Lam=Lam,H=H,L=-math.log(m),Delta=(H+math.log(m))/n,
             sum_phbin=Mbin,sum_ph1=M1,nLamln=term,M_bin=Mbin-term,M_h1=M1-term,c_bin=(Mbin-term)/n,c_h1=(M1-term)/n,
             holds_M_positive=bool(Mbin-term>0),r_min=float(r[mask].min()),r_max=float(r[mask].max()),support=int(mask.sum()))
    rows.append(row); print('%-8s n%d supp%5d Mbin=%+.6f c=%+.6f Mh1=%+.6f rmax=%.4f'%(name,n,mask.sum(),row['M_bin'],row['c_bin'],row['M_h1'],row['r_max']))
with open(OUT/'gibbs_product_margins.json','w') as f: json.dump({'rows':rows,'note':'Product minimizers at u1 are global at u1 (m=theta^-n). Hxp1 etc still pass M>0; H^m powers fail from m=2 onward.'},f,indent=1)
