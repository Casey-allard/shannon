#!/usr/bin/env python3
"""Phase-11 NEW MECHANISM: row entropy cap phi_s(r). For K_x diag r, offdiag atoms <=s:
phi_s(r)=h_bin(r) if r>=1-s else -rlnr-slns-(1-r-s)ln(1-r-s).
Psi(p)=sum p_x phi_s(r_x)-nLambda ln(1/s) <= H-L. Test on all candidates."""
import sys, os, json, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from entropy_lib import tensor_W, features, OUT, U1, THETA, pstar_numpy, states
def hbin(t):
    if t<=0 or t>=1: return 0.0
    return -t*math.log(t)-(1-t)*math.log(1-t)
def phi(r,s):
    if r<=0: return 0.0
    if r>=1-s: return hbin(r)
    q=1-r-s
    if q<=0: return hbin(r)
    return -r*math.log(r)-s*math.log(s)-q*math.log(q)
def stats(name,p,s,n,Lam=None,m=None,kind=''):
    p=np.asarray(p,float); p=p/p.sum(); W=tensor_W(s,n); m=float(p@W@p) if m is None else float(m)
    r=p/m; mask=p>1e-300; Mphi=float((p[mask]*np.array([phi(t,s) for t in r[mask]])).sum())
    if Lam is None:
        f=features(p,s,n); Lam=f['Lambda']
    term=n*Lam*math.log(1/s)
    return dict(name=name,n=n,s=float(s),kind=kind,m=m,Lambda=Lam,sum_pphi=Mphi,nLamln=term,Psi=Mphi-term,c_psi=(Mphi-term)/n,
                holds_positive=bool(Mphi-term>0),r_min=float(r[mask].min()),r_max=float(r[mask].max()),frac_r_lt_1ms=float((r[mask]<1-s).mean()))
def solve_support(n,s,S):
 W=tensor_W(s,n); k=len(S); M=np.zeros((k+1,k+1)); b=np.zeros(k+1); M[:k,:k]=W[np.ix_(S,S)]; M[:k,k]=-1; M[k,:k]=1; b[k]=1
 sol=np.linalg.solve(M,b); p=np.zeros(7**n); p[S]=sol[:k]; return p
S=states(3); Hidx=[i for i,x in enumerate(S) if (x[0]+2*x[1]+3*x[2])%7==0]; pH=np.zeros(343); pH[Hidx]=1/49
S62=[3,18,20,29,30,34,38,39,43,48,54,57,59,64,67,73,74,98,108,117,118,127,131,132,137,139,140,142,143,152,162,171,176,178,193,194,196,205,207,214,216,218,229,231,240,258,266,268,275,276,278,280,290,292,295,300,302,305,307,310,319,337]
S65=[10,20,22,23,29,30,34,39,43,45,48,54,57,59,61,64,73,74,79,98,108,117,118,127,131,132,137,139,140,142,152,162,171,172,176,178,193,194,196,205,207,214,216,227,229,231,240,258,266,268,275,276,278,280,281,283,290,292,300,301,302,304,306,319,337]
with open(OUT/'n2_minimizers.json') as f: J2=json.load(f)
p2u1=np.array([o for o in J2 if abs(o['s']-U1)<1e-12][0]['p']); p2s6=np.array([o for o in J2 if abs(o['s']-.6)<1e-12][0]['p'])
den=5-U1-U1*U1; pb=np.zeros(7); pb[0]=1/den; pb[1]=pb[2]=(1-U1)/den; pb[3]=1/den; pb[5]=(1+U1-U1*U1)/den; p1u1=np.roll(pb,1)
rows=[]
for name,n,s,p,kind in [('u1 hyperplane H',3,U1,pH,'global u1'),('Hdef s=.6',3,.6,pH,'non-global KKT'),('S62',3,.6,solve_support(3,.6,S62),'local KKT'),('S65',3,.6,solve_support(3,.6,S65),'local KKT'),('p* candidate',3,.6,pstar_numpy(),'global candidate'),('n2 S20',2,.6,p2s6,'global candidate'),('p1 u1',1,U1,p1u1,'global u1'),('p2 u1',2,U1,p2u1,'global u1'),('p1xp2 u1',3,U1,np.kron(p1u1,p2u1),'global u1'),('p2xp2 s=.6',4,.6,np.kron(p2s6,p2s6),'product n4')]:
    rows.append(stats(name,p,s,n,kind=kind))
# uniform u1 all n analytic
term_u=0.3097697262193707
for n in range(1,9):
    r=(THETA/7)**n; Mphi=phi(r,U1); term=n*term_u
    rows.append(dict(name='uniform u1 n%d'%n,n=n,s=float(U1),kind='global u1' if n>=1 else '',m=THETA**(-n),Lambda=term_u/math.log(1/U1),sum_pphi=Mphi,nLamln=term,Psi=Mphi-term,c_psi=(Mphi-term)/n,holds_positive=bool(Mphi-term>0),r_min=r,r_max=r,frac_r_lt_1ms=float(r<1-U1)))
# products H^m, p1^4 etc analytic from previous factors
with open(OUT/'n2_minimizers.json') as f: J2=json.load(f)
for name,seq in [('p1^4',['p1']*4),('Hxp1',['H','p1']),('Hxp1xp1',['H','p1','p1']),('p2xp2 u1',['p2','p2']),('Hxp2',['H','p2'])]:
    n=0; m=1.0; E=0.0; p=np.array([1.0]); fs={'p1':(p1u1,1,THETA**-1,.23411318061389405),'p2':(p2u1,2,float([o for o in J2 if abs(o['s']-U1)<1e-12][0]['m']),.38806821153857496),'H':(pH,3,THETA**-3,3*.25474932103706677)}
    for key in seq:
        pp,nn,mm,EE=fs[key]; p=np.kron(p,pp); n+=nn; m*=mm; E+=EE
    r=p/m; mask=p>1e-300; Mphi=float((p[mask]*np.array([phi(t,U1) for t in r[mask]])).sum()); term=E*math.log(1/U1)
    rows.append(dict(name=name,n=n,s=float(U1),kind='global product u1',m=m,Lambda=E/n,sum_pphi=Mphi,nLamln=term,Psi=Mphi-term,c_psi=(Mphi-term)/n,holds_positive=bool(Mphi-term>0),r_min=float(r[mask].min()),r_max=float(r[mask].max()),frac_r_lt_1ms=float((r[mask]<1-U1).mean())))
out=dict(rows=rows,n_rows=len(rows),note='phi_s(r) row entropy bound with diag r and offdiag atoms<=s. Psi=sum p phi - nLambda ln(1/s) <= H-L. Values negative at HxH (r=.555>=1-s=.445 so phi=h_bin), p1^4,uniform u1 n>=2,etc.')
neg=[r['name'] for r in rows if r['Psi']<=0]; out['negative_rows']=neg; out['min_Psi']=min(rows,key=lambda r:r['Psi']); out['min_cpsi']=min(rows,key=lambda r:r['c_psi'])
with open(OUT/'phi_row_bound_table.json','w') as f: json.dump(out,f,indent=1)
for r in rows:
 if 'uniform' in r['name'] or r['name'] in ('u1 hyperplane H','Hdef s=.6','S62','S65','p* candidate','n2 S20','p1xp2 u1','p2xp2 s=.6','p1^4','Hxp1','Hxp1xp1','p2xp2 u1','Hxp2'): print('%-18s n%d Psi=%+.6f c=%+.6f phi=%+.6f frac_lt=%s rmax=%.4f'%(r['name'],r['n'],r['Psi'],r['c_psi'],r['sum_pphi'],r.get('frac_r_lt_1ms'),r['r_max']))
print('neg rows',neg); print('min Psi',out['min_Psi']['name'],out['min_Psi']['Psi'])
