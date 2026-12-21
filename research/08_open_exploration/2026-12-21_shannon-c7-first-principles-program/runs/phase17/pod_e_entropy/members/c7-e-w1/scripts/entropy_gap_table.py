#!/usr/bin/env python3
"""Phase-8: exact/numeric entropy-gap margins H-(17/16)L, H2-(17/16)L, H-(2/3)nln7,
H2-(2/3)nln7, norm/m^{17/16}, qx/m^{1/16} for all known window candidates."""
import sys, os, json, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from entropy_lib import tensor_W, features, OUT, U1, THETA, pstar_numpy, states
ln7=math.log(7); Lreq_theta=math.log(THETA); c_req=Lreq_theta/16
S62=[3,18,20,29,30,34,38,39,43,48,54,57,59,64,67,73,74,98,108,117,118,127,131,132,137,139,140,142,143,152,162,171,176,178,193,194,196,205,207,214,216,218,229,231,240,258,266,268,275,276,278,280,290,292,295,300,302,305,307,310,319,337]
S65=[10,20,22,23,29,30,34,39,43,45,48,54,57,59,61,64,73,74,79,98,108,117,118,127,131,132,137,139,140,142,152,162,171,172,176,178,193,194,196,205,207,214,216,227,229,231,240,258,266,268,275,276,278,280,281,283,290,292,300,301,302,304,306,319,337]
def solve_support(n,s,S):
 W=tensor_W(s,n); k=len(S); M=np.zeros((k+1,k+1)); b=np.zeros(k+1); M[:k,:k]=W[np.ix_(S,S)]; M[:k,k]=-1; M[k,:k]=1; b[k]=1
 sol=np.linalg.solve(M,b); p=np.zeros(7**n); p[S]=sol[:k]; return p
def p_uniform_H():
 S=states(3); H=[i for i,x in enumerate(S) if (x[0]+2*x[1]+3*x[2])%7==0]; p=np.zeros(343); p[H]=1/49; return p
# build points
J2=json.loads((OUT/'n2_minimizers.json').read_text()); p2u1=np.array([o for o in J2 if abs(o['s']-U1)<1e-12][0]['p']); p2s6=np.array([o for o in J2 if abs(o['s']-.6)<1e-12][0]['p'])
den=5-U1-U1*U1; pb=np.zeros(7); pb[0]=1/den; pb[1]=(1-U1)/den; pb[2]=(1-U1)/den; pb[3]=1/den; pb[5]=(1+U1-U1*U1)/den; p1u1=np.roll(pb,1)
pH=p_uniform_H()
pts=[
 ('u1 hyperplane H',3,U1,pH,'global at u1 (certified)'),
 ('H deformation s=.6',3,.6,pH,'boundary KKT/SOSC non-global'),
 ('S62',3,.6,solve_support(3,.6,S62),'exact strict-local KKT/SOSC'),
 ('S65',3,.6,solve_support(3,.6,S65),'exact strict-local KKT/SOSC'),
 ('p* candidate',3,.6,pstar_numpy(),'global candidate'),
 ('n2 S20',2,.6,p2s6,'global candidate/KKT+bracket'),
 ('p1 u1',1,U1,p1u1,'global at u1'),
 ('p2 u1',2,U1,p2u1,'global at u1'),
 ('p1xp2 u1',3,U1,np.kron(p1u1,p2u1),'global at u1'),
 ('p2xp2 n4',4,.6,np.kron(p2s6,p2s6),'product candidate n4'),
 ('uniform n3 s=.6',3,.6,np.ones(343)/343,'stationary uniform'),
]
rows=[]
for name,n,s,p,kind in pts:
 f=features(p,s,n); H=f['H']; m=f['m']; L=-math.log(m); norm2=float((p*p).sum()); H2=-math.log(norm2); qx=norm2/m
 req=Lreq_theta/16 # per n? condition H>=17/16 L_n; c requirement c=H/n-L/n >= ln theta/16
 row=dict(name=name,n=n,s=round(s,6),kind=kind,H=H,H2=H2,L=L,m=m,qx=qx,norm2=norm2,
   H_minus_17_16L=H-17/16*L,H2_minus_17_16L=H2-17/16*L,
   H_minus_2_3nln7=H-2/3*n*ln7,H2_minus_2_3nln7=H2-2/3*n*ln7,
   c_actual=H/n-L/n,c_required_beta16=req,c_margin=H/n-L/n-req,
   norm_over_m17_16=norm2/(m**(17/16)),qx_over_m1_16=qx/(m**(1/16)),
   H_over_L=H/L if L>0 else None,
   passes_17_16=bool(H>=17/16*L-1e-10),passes_H2_17_16=bool(H2>=17/16*L-1e-10),
   passes_2_3=bool(H>=2/3*n*ln7-1e-10),passes_H2_2_3=bool(H2>=2/3*n*ln7-1e-10))
 rows.append(row)
 print('%-22s n%d H=%.6f H2=%.6f L=%.6f | H17m=%.6f H2_17m=%.6f | H23m=%.6f H2_23m=%.6f | c=%.6f req=%.6f pass17=%s pass23=%s' % (name,n,H,H2,L,row['H_minus_17_16L'],row['H2_minus_17_16L'],row['H_minus_2_3nln7'],row['H2_minus_2_3nln7'],row['c_actual'],req,row['passes_17_16'],row['passes_2_3']))
window=[r for r in rows if r['name'] not in ('uniform n3 s=.6',) and (r['name'] not in ('p2xp2 n4',) or True)]
tightH=min(window,key=lambda r:r['H_minus_17_16L']); tightH2=min(window,key=lambda r:r['H2_minus_17_16L']); tightC=min(window,key=lambda r:r['c_margin'])
out=dict(c_required_ln_theta_over16=req,rows=rows,tightest_H_gap=tightH['name'] if tightH['name']!='H deformation s=.6' else tightH['name'],tightest_H2_gap=tightH2['name'],tightest_c_margin=tightC['name'],
 note='H>=H2 always. H2>=17/16L iff norm2<=m^(17/16); qx<=m^(1/16). Uniform is not a minimizer candidate; H deformation is non-global KKT/SOSC. Tightest global H-gap known is u1 hyperplane .06917; H2 floor (2/3)nln7 equality at u1 hyperplane and H deformation.')
(OUT/'entropy_gap_table.json').write_text(json.dumps(out,indent=1)+'\n')
print('c_required',req,'tightest H gap',tightH['name'],tightH['H_minus_17_16L'],'tightest H2 gap',tightH2['name'],tightH2['H2_minus_17_16L'])
print('wrote',OUT/'entropy_gap_table.json')
