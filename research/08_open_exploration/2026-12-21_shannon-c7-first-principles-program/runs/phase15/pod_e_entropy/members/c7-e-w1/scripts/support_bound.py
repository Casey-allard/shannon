#!/usr/bin/env python3
"""Phase-15: a-distribution under q and support bound
L(a)=log C(n,a)+a ln2; Sgap=E L(a)-mu ln(1/s), mu=E[a]=n Lambda.
Also compares Sgap to kappa mu, Rphi/R2 from sequential chain."""
import sys, os, json, math, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from entropy_lib import tensor_W, features, OUT, U1, THETA, states, pstar_numpy
from sequential_chain import sequential_stats
ln2=math.log(2.0)
kappa=ln2-math.log(1/U1)

def adist_direct(p,s,n,m):
    p=np.asarray(p,float); p=p/p.sum(); st=states(n); qa=np.zeros(n+1); S=[i for i,v in enumerate(p) if v>1e-14]
    for x in S:
        xd=st[x]; px=p[x]
        for off in itertools.product((0,1,-1),repeat=n):
            yd=tuple((xd[i]+off[i])%7 for i in range(n)); y=0
            for v in yd: y=y*7+v
            py=p[y]
            if py<=1e-14: continue
            a=sum(1 for o in off if o!=0); qa[a]+=px*py*(s**a)/m
    return qa

def conv_qa(qa1,qa2):
    return np.convolve(qa1,qa2)

def support_stats(name,p,s,n,m=None,qa=None,kind=''):
    if qa is None: qa=adist_direct(p,s,n,m)
    qa=np.asarray(qa,float); qa=qa/qa.sum()
    mu=float(sum(a*qa[a] for a in range(n+1))); Lam=mu/n
    EL=float(sum(qa[a]*(math.log(math.comb(n,a))+a*ln2) for a in range(n+1)))
    target=mu*math.log(1/s); Sgap=EL-target
    # Eq L>=a ln2; equality if qa mass only on a=0,n
    interior=float(sum(qa[a] for a in range(1,n)))
    return dict(name=name,n=n,s=float(s),kind=kind,qa=[float(x) for x in qa],mu=mu,Lambda=Lam,EL=EL,target=target,Sgap=Sgap,
                kappa=kappa,kappa_mu=kappa*mu,Sgap_minus_kappa_mu=Sgap-kappa*mu,Sgap_over_kappa_mu=(Sgap/(kappa*mu) if mu>0 else None),
                interior_mass=interior,equality_a0n=bool(interior<1e-13),Sgap_per_n=Sgap/n,mu_over_n=Lam)

def main():
    with open(OUT/'n2_minimizers.json') as f: J2=json.load(f)
    with open(OUT/'n1_exact.json') as f: J1=json.load(f)
    u=U1; den=5-u-u*u; p1=np.zeros(7); p1[0]=1/den; p1[1]=p1[2]=(1-u)/den; p1[3]=1/den; p1[5]=(1+u-u*u)/den
    p2=np.array([o for o in J2 if abs(o['s']-u)<1e-12][0]['p']); m2=[o for o in J2 if abs(o['s']-u)<1e-12][0]['m']
    p2s6=np.array([o for o in J2 if abs(o['s']-.6)<1e-12][0]['p']); m2s6=[o for o in J2 if abs(o['s']-.6)<1e-12][0]['m']
    S=states(3); Hidx=[i for i,x in enumerate(S) if (x[0]+2*x[1]+3*x[2])%7==0]; pH=np.zeros(343); pH[Hidx]=1/49
    S62=[3,18,20,29,30,34,38,39,43,48,54,57,59,64,67,73,74,98,108,117,118,127,131,132,137,139,140,142,143,152,162,171,176,178,193,194,196,205,207,214,216,218,229,231,240,258,266,268,275,276,278,280,290,292,295,300,302,305,307,310,319,337]
    S65=[10,20,22,23,29,30,34,39,43,45,48,54,57,59,61,64,73,74,79,98,108,117,118,127,131,132,137,139,140,142,152,162,171,172,176,178,193,194,196,205,207,214,216,227,229,231,240,258,266,268,275,276,278,280,281,283,290,292,300,301,302,304,306,319,337]
    def solve_support(n,s,Sl):
        W=tensor_W(s,n); k=len(Sl); M=np.zeros((k+1,k+1)); b=np.zeros(k+1); M[:k,:k]=W[np.ix_(Sl,Sl)]; M[:k,k]=-1; M[k,:k]=1; b[k]=1
        sol=np.linalg.solve(M,b); pp=np.zeros(7**n); pp[Sl]=sol[:k]; return pp,float(sol[k])
    pS62,mS62=solve_support(3,.6,S62); pS65,mS65=solve_support(3,.6,S65)
    rows=[]
    def add(name,p,s,n,m,kind): rows.append(support_stats(name,p,s,n,m,kind=kind))
    # direct candidates
    for name,p,s,n,m,kind in [
      ('p1',p1,u,1,THETA**-1,'face vertex'),
      ('uniform n1',np.ones(7)/7,u,1,(1+2*u)/7,'u1 uniform global'),
      ('p1^2',np.kron(p1,p1),u,2,THETA**-2,'product u1'),
      ('p2',p2,u,2,m2,'face vertex'),
      ('uniform n2',np.ones(49)/49,u,2,((1+2*u)/7)**2,'u1 uniform global'),
      ('p1^3',np.kron(p1,np.kron(p1,p1)),u,3,THETA**-3,'product u1'),
      ('p1xp2',np.kron(p1,p2),u,3,(THETA**-1)*m2,'product u1'),
      ('H u1',pH,u,3,THETA**-3,'global u1 hyperplane'),
      ('H s=.6',pH,.6,3,179/6125,'KKT/SOSC non-global'),
      ('uniform n3',np.ones(343)/343,u,3,((1+2*u)/7)**3,'u1 uniform global'),
      ('S62',pS62,.6,3,mS62,'local KKT'),('S65',pS65,.6,3,mS65,'local KKT'),
      ('p*',pstar_numpy(),.6,3,2218112/77998197,'global candidate'),
      ('n2 S20 s=.6',p2s6,.6,2,m2s6,'global candidate'),
      ('p1^4',np.kron(np.kron(p1,p1),np.kron(p1,p1)),u,4,THETA**-4,'product u1'),
      ('p2^2',np.kron(p2,p2),u,4,m2*m2,'product u1'),
      ('p1^2 x p2',np.kron(np.kron(p1,p1),p2),u,4,(THETA**-2)*m2,'product u1'),
      ('p1 x p2 x p1',np.kron(np.kron(p1,p2),p1),u,4,(THETA**-1)*m2*(THETA**-1),'product u1')]:
        add(name,p,s,n,m,kind)
    # BranchA n1 at s=.58 and .6 via exact rational grid
    for rec in J1['rational_grid']:
        if abs(rec['s']-.58)<1e-9 or abs(rec['s']-.6)<1e-9:
            p=np.zeros(7)
            for kk,frac in rec['weights'].items(): p[int(kk)]=float(frac[0])/float(frac[1])
            add('n1 branchA s=%.2f'%rec['s'],p,rec['s'],1,rec['m'],'exact n1 branch')
    # factorization data
    by={r['name']:r for r in rows}; qa1=np.array(by['p1']['qa']); qa2=np.array(by['p2']['qa']); qaH=np.array(by['H u1']['qa']); qaUs=[np.array(by['uniform n%d'%n]['qa']) for n in (1,2,3)]
    def add_prod(name,factor_names):
        n=0; s=u; qa=np.array([1.0])
        for fn in factor_names:
            r=by[fn]; n+=r['n']; qa=conv_qa(qa,np.array(r['qa']))
        rows.append(support_stats(name,None,s,n,None,qa=qa,kind='product u1'))
    add_prod('p1^5 n5',['p1']*5); add_prod('p1^6 n6',['p1']*6); add_prod('p2^3 n6',['p2']*3)
    add_prod('H^2 n6',['H u1']*2); add_prod('H^3 n9',['H u1']*3)
    add_prod('p1^2 x p2^2 n6',['p1','p1','p2','p2']); add_prod('H x p1 n4',['H u1','p1']); add_prod('H x p2 n5',['H u1','p2'])
    # verify convolution vs direct for p1^2/p1xp2/H^2? HxH too big direct; p1^2 direct check
    # comparisons Rphi/R2
    with open(OUT/'sequential_chain.json') as f: seq=json.load(f)
    sr={r['name']:r for r in seq['rows']}
    with open(OUT/'product_scaling.json') as f: prod=json.load(f)
    psr={r['name']:r for r in prod['scaled']}
    for r in rows:
        Rphi=None; R2=None
        if r['name'] in sr: Rphi=sr[r['name']]['Rphi']; R2=sr[r['name']].get('R2')
        elif r['name'] in psr: Rphi=psr[r['name']]['Rphi']; R2=None
        r['Rphi']=Rphi; r['R2']=R2
        r['Sgap_minus_Rphi']=(r['Sgap']-Rphi if Rphi is not None else None)
        r['Sgap_minus_R2']=(r['Sgap']-R2 if R2 is not None else None)
        r['gap_HminusL']=(sr[r['name']]['gap'] if r['name'] in sr else None)
    minS=min(rows,key=lambda r:r['Sgap']); min_per=min(rows,key=lambda r:r['Sgap_per_n']); minLam=min(rows,key=lambda r:r['Lambda'])
    neg=[r['name'] for r in rows if r['Sgap']<=0]; fails_k=[r['name'] for r in rows if r['Sgap_minus_kappa_mu']<-1e-12]
    out=dict(rows=rows,kappa=kappa,min_Sgap=minS['name'],min_Sgap_value=minS['Sgap'],min_Sgap_per_n_at=min_per['name'],min_Sgap_per_n=min_per['Sgap_per_n'],
             min_Lambda_at=minLam['name'],min_Lambda=minLam['Lambda'],negative_Sgap=neg,kappa_mu_failures=fails_k,
             note='Sgap=E[log C(n,a)+a ln2]-mu ln(1/s); mu=E_q[a]=nLambda; kappa=ln2-ln(1/u1)=%.12f. Sgap>=kappa*mu always; equality iff a in {0,n} a.s. (C(n,a)=1).'%kappa)
    with open(OUT/'support_bound.json','w') as f: json.dump(out,f,indent=1)
    print('kappa',kappa)
    for r in rows:
        print('%-20s n%d s%.3f mu=%.6f Lam=%.6f EL=%.6f target=%.6f Sgap=%+.6f kappa*mu=%.6f diff%+.2e eq=%s Rphi=%s R2=%s'%(r['name'],r['n'],r['s'],r['mu'],r['Lambda'],r['EL'],r['target'],r['Sgap'],r['kappa_mu'],r['Sgap_minus_kappa_mu'],r['equality_a0n'],('%.6f'%r['Rphi'] if r['Rphi'] is not None else '-'),('%.6f'%r['R2'] if r['R2'] is not None else '-')))
    print('min Sgap',minS['name'],minS['Sgap'],'min per n',min_per['name'],min_per['Sgap_per_n'],'min Lambda',minLam['name'],minLam['Lambda'],'neg',neg,'kappa fail',fails_k)
if __name__=='__main__': main()
