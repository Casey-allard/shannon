#!/usr/bin/env python3
"""Phase-11: compute M(p)=sum_x p_x h_bin(p_x/m)-n Lambda ln(1/s) and c_p=M/n
on all known candidates (H, HxH, Hdef, S62,S65,p*,p1,p2,p1xp2,n2S20,n1 branch,
uniform, refined s=.56-.60, n4 products). Also h1=-t ln t alternative."""
import sys, os, json, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as F
import numpy as np
from entropy_lib import tensor_W, features, OUT, U1, THETA, pstar_numpy, states
ln7=math.log(7)
def hbin(t):
    if t<=0 or t>=1: return 0.0
    return -t*math.log(t)-(1-t)*math.log(1-t)
def h1(t): return -t*math.log(t) if t>0 else 0.0
def stats(name,p,s,n,m=None,kind=''):
    p=np.asarray(p,float); p=p/p.sum(); W=tensor_W(s,n); m=float(p@W@p) if m is None else float(m)
    r=p/m; mask=p>1e-300; Mbin=float((p[mask]*np.array([hbin(t) for t in r[mask]])).sum()); M1=float((p[mask]*np.array([h1(t) for t in r[mask]])).sum())
    f=features(p,s,n); Lam=f['Lambda']
    term=n*Lam*math.log(1/s)
    return dict(name=name,n=n,s=float(s),kind=kind,m=m,H=f['H'],L=-math.log(m),Lambda=Lam,Iq=f['Iq'],Delta=f['Delta'],
                sum_phbin=Mbin,sum_ph1=M1,nLamln=Mbin*0+term,
                M_bin=Mbin-term,M_h1=M1-term,c_bin=Mbin*0+(Mbin-term)/n,c_h1=(M1-term)/n,
                Mbin_minus_gap17=Mbin-17/16*(-math.log(m)),
                holds_M_positive=bool(Mbin>0),r_min=float(r[mask].min()),r_max=float(r[mask].max())) if False else \
           dict(name=name,n=n,s=float(s),kind=kind,m=m,H=f['H'],L=-math.log(m),Lambda=Lam,Iq=f['Iq'],Delta=f['Delta'],
                sum_phbin=Mbin,sum_ph1=M1,nLamln=term,
                M_bin=Mbin-term,M_h1=M1-term,c_bin=(Mbin-term)/n,c_h1=(M1-term)/n,
                holds_M_positive=bool(Mbin>0),r_min=float(r[mask].min()),r_max=float(r[mask].max()))
def solve_support(n,s,S):
 W=tensor_W(s,n); k=len(S); M=np.zeros((k+1,k+1)); b=np.zeros(k+1); M[:k,:k]=W[np.ix_(S,S)]; M[:k,k]=-1; M[k,:k]=1; b[k]=1
 sol=np.linalg.solve(M,b); p=np.zeros(7**n); p[S]=sol[:k]; return p
S=states(3); Hidx=[i for i,x in enumerate(S) if (x[0]+2*x[1]+3*x[2])%7==0]; pH=np.zeros(343); pH[Hidx]=1/49
S62=[3,18,20,29,30,34,38,39,43,48,54,57,59,64,67,73,74,98,108,117,118,127,131,132,137,139,140,142,143,152,162,171,176,178,193,194,196,205,207,214,216,218,229,231,240,258,266,268,275,276,278,280,290,292,295,300,302,305,307,310,319,337]
S65=[10,20,22,23,29,30,34,39,43,45,48,54,57,59,61,64,73,74,79,98,108,117,118,127,131,132,137,139,140,142,152,162,171,172,176,178,193,194,196,205,207,214,216,227,229,231,240,258,266,268,275,276,278,280,281,283,290,292,300,301,302,304,306,319,337]
with open(OUT/'n2_minimizers.json') as f: J2=json.load(f)
with open(OUT/'n3_minimizers.json') as f: J3=json.load(f)
with open(OUT/'n1_exact.json') as f: J1=json.load(f)
p2u1=np.array([o for o in J2 if abs(o['s']-U1)<1e-12][0]['p']); p2s6=np.array([o for o in J2 if abs(o['s']-.6)<1e-12][0]['p'])
den=5-U1-U1*U1; pb=np.zeros(7); pb[0]=1/den; pb[1]=(1-U1)/den; pb[2]=(1-U1)/den; pb[3]=1/den; pb[5]=(1+U1-U1*U1)/den; p1u1=np.roll(pb,1)
rows=[]
# main points
for name,n,s,p,kind in [
 ('u1 hyperplane H',3,U1,pH,'global u1'),('H deformation s=.6',3,.6,pH,'non-global KKT/SOSC'),
 ('S62',3,.6,solve_support(3,.6,S62),'local KKT'),('S65',3,.6,solve_support(3,.6,S65),'local KKT'),
 ('p* candidate',3,.6,pstar_numpy(),'global candidate'),('n2 S20',2,.6,p2s6,'global candidate'),
 ('p1 u1',1,U1,p1u1,'global u1'),('p2 u1',2,U1,p2u1,'global u1'),('p1xp2 u1',3,U1,np.kron(p1u1,p2u1),'global u1'),
 ('p2xp2 n4 s=.6',4,.6,np.kron(p2s6,p2s6),'product n4'),('uniform n3 s=.6',3,.6,np.ones(343)/343,'stationary')]:
    rows.append(stats(name,p,s,n,kind=kind))
# HxH and H^3 analytic products at u1 (constant r)
LamH=.25474932103706677; r1=THETA**3/49
for m in (2,3):
    n=3*m; r=r1**m; Mbin=hbin(r); term=n*LamH*math.log(1/U1); L=n*math.log(THETA); H=m*math.log(49)
    rows.append(dict(name='H^%d (n=%d) u1'%(m,n),n=n,s=float(U1),kind='global product u1',m=THETA**(-n),H=H,L=L,Lambda=LamH,Iq=None,Delta=(H-L)/n,
                     sum_phbin=Mbin,sum_ph1=h1(r),nLamln=term,M_bin=Mbin-term,M_h1=h1(r)-term,c_bin=(Mbin-term)/n,c_h1=(h1(r)-term)/n,
                     holds_M_positive=bool(Mbin-term>0),r_min=r,r_max=r))
# n1 branch rational grid
for rec in J1['rational_grid']:
    if rec['s']>0.625: continue
    p=np.zeros(7)
    for kk,frac in rec['weights'].items(): p[int(kk)]=float(F(frac[0],frac[1]))
    rows.append(stats('n1_branch_s'+rec['s_exact'],p,rec['s'],1,m=rec['m'],kind='n1 exact branch'))
# n2 minimizers rows s .555-.65 (within/near window) all
for rec in J2:
    if rec['s']<=.65: rows.append(stats('n2_s%.4f'%rec['s'],np.array(rec['p']),rec['s'],2,m=rec['m'],kind='n2 candidate'))
# n3 grid s .56-.625
for rec in J3['grid']:
    if rec['s']<=.625: rows.append(stats('n3_s%.4f'%rec['s'],np.array(rec['p']),rec['s'],3,m=rec['m'],kind='n3 candidate'))
out=dict(rows=rows,n_rows=len(rows),note='M_bin=sum p_x h_bin(p_x/m)-nLambda ln(1/s); target M_bin>=c n>0. h1=-t ln t alternative. Negative M_bin at HxH/H^3 refutes uniform c>0 for binary Gibbs-merging lower bound; H(Y|X) is larger than sum p h_bin(r).')
neg=[r for r in rows if r['M_bin']<=0]; out['negative_M_rows']=[r['name'] for r in neg]; out['min_M_bin']=min(rows,key=lambda r:r['M_bin']); out['min_c_bin']=min(rows,key=lambda r:r['c_bin']); out['min_M_h1']=min(rows,key=lambda r:r['M_h1'])
with open(OUT/'gibbs_margin_table.json','w') as f: json.dump(out,f,indent=1)
for r in rows:
 if r['name'] in ('u1 hyperplane H','H^2 (n=6) u1','H^3 (n=9) u1','H deformation s=.6','S62','S65','p* candidate','n2 S20','p2xp2 n4 s=.6','p1 u1','p2 u1','p1xp2 u1') or r['M_bin']<=0:
  print('%-22s n%d Mbin=%+.6f c=%+.6f Mh1=%+.6f r=%.4f'%(r['name'],r['n'],r['M_bin'],r['c_bin'],r['M_h1'],r['r_max']))
print('rows',len(rows),'negative M_bin:',out['negative_M_rows'])
print('min M_bin',out['min_M_bin']['name'],out['min_M_bin']['M_bin'],'min c',out['min_c_bin']['c_bin'])
