#!/usr/bin/env python3
"""Independent Phase-12 audit of wildcard Fourier-width lemma.
DFT unnormalized: Fp(xi)=sum_x p_x exp(2pi i xi.x/7); q=|Fp|^2/||Fp||_2^2.
Target H2(q)<=n/3 ln7. Rényi-2: H2(p)+H2(q)>=n ln7.
Quartic: ||Fp||_4^4 >= 7^{5n/3} ||p||_2^4.
Counterexamples: p1 n1, p2 n2, p1^2 n2, p1^3 n3, p1 tensor p2 n3 (exact
u1-face global minimizers). Own computation from exact p1 weights and stored p2.
"""
import numpy as np, math, json, sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]; RUNS=ROOT.parents[2]
u1=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u1); ln=math.log
# p1 exact formula weights on Pod E ordering support {0,1,2,3,5}: a,b,b,a,0,c,0
den=5-u1-u1*u1
a=1/den; b=(1-u1)/den; c=(1+u1-u1*u1)/den
p1=np.zeros(7); p1[[0,1,2,3,5]]=[a,b,b,a,c]
# stored p2 at u1
n2=json.load(open(RUNS/'phase9/pod_e_entropy/members/c7-e-w1/outputs/n2_minimizers.json'))
p2=np.array(n2[0]['p'],dtype=float); p2=np.where(p2<0,0,p2); p2/=p2.sum()  # tiny negative roundoff
def F(p,n): return np.fft.fftn(np.asarray(p,dtype=float).reshape([7]*n))
def metrics(p,n):
 p=np.asarray(p,dtype=float); Fp=F(p,n); abs2=np.abs(Fp)**2; norm2=np.sum(abs2); q=abs2/norm2
 H2p=-ln(np.sum(p*p)); H2q=-ln(np.sum(q*q)); sumq2=float(np.sum(q*q))
 quartic=float(np.sum(np.abs(Fp)**4)); rhs=7**(5*n/3)*float(np.sum(p*p)**2)
 return {'n':n,'sum_p':float(p.sum()),'H2p':H2p,'H2q':H2q,'H2sum':H2p+H2q,'n_ln7':n*ln(7),'target_n3_ln7':n/3*ln(7),'H2q_le_target':H2q<=n/3*ln(7)+1e-12,'H2q_minus_target':H2q-n/3*ln(7),'renyi2_uncertainty_holds':H2p+H2q>=n*ln(7)-1e-9,'sum_q2':sumq2,'normF2':float(norm2),'normp2':float(np.sum(p*p)),'quartic_lhs_sum_absF4':quartic,'quartic_rhs_7_5n_over3_normp4':rhs,'quartic_holds_lhs_ge_rhs':quartic>=rhs*(1-1e-12),'quartic_ratio_lhs_over_rhs':quartic/rhs}
def tensor(a,na,b,nb):
 return np.tensordot(a,b,axes=0).reshape((7**na,7**nb)) if False else (a.reshape([7]*na)[...,None*0] if False else None)
# easier use outer products via np.kron? states a index x, b index y: p(x,y)=a_x b_y => np.multiply.outer(a,b).reshape(-1)
def prod(a,b):
 return np.multiply.outer(a,b).reshape(-1)
# uniform and H for checks
uni1=np.ones(7)/7
# n3 hyperplane H={x0+2x1+3x2=0}
H3=np.zeros(343)
for x0 in range(7):
 for x1 in range(7):
  for x2 in range(7):
   if (x0+2*x1+3*x2)%7==0:H3[x0*49+x1*7+x2]=1/49
rows={}
rows['p1_n1']=metrics(p1,1)
rows['p2_n2']=metrics(p2,2)
rows['p1^2_n2']=metrics(prod(p1,p1),2)
rows['p1^3_n3']=metrics(prod(prod(p1,p1),p1),3)
rows['p1xp2_n3']=metrics(prod(p1,p2),3)
rows['p2^2_n4']=metrics(prod(p2,p2),4)
rows['H_n3']=metrics(H3,3)
rows['uniform_n1']=metrics(uni1,1)
# membership checks Fourier forbidden B^n\{0} for p1,p2, products; and Wp=theta^-n1
B=[0,1,2,5,6]
def forb_res(p,n):
 Fp=F(p,n).reshape([7]*n); mx=0.0
 import itertools
 for xi in itertools.product(B,repeat=n):
  if all(t==0 for t in xi):continue
  mx=max(mx,float(abs(Fp[xi])))
 return mx
# W matrix for membership: W1=I+u1 A(C7)
W1=np.eye(7)
for i in range(7): W1[i,i]=1.0; W1[i,(i+1)%7]+=u1; W1[i,(i-1)%7]+=u1
def Wres(p,n):
 v=p.reshape([7]*n)
 for ax in range(n): v=np.tensordot(W1,v,axes=(1,ax)) if False else np.moveaxis(np.tensordot(W1,v,axes=(1,ax)),0,ax)
 return float(np.max(np.abs(v-theta**(-n))))
checks={}
for name,p,n in [('p1',p1,1),('p2',p2,2),('p1^2',prod(p1,p1),2),('p1^3',prod(prod(p1,p1),p1),3),('p1xp2',prod(p1,p2),3),('H',H3,3)]:
 checks[name]={'n':n,'support':int(np.sum(p>1e-12)),'max_forbidden_fourier_abs':forb_res(p,n),'Wp_minus_theta_minus_n_maxabs':Wres(p,n)}
# extreme-ray/vertex rank checks: support S; complex character rows B^n\{0} rank expected |S|-1, rows including0 rank |S|
import itertools
Bn=[b for b in itertools.product(B,repeat=n) for n in [0]] # placeholder
def ranks(p,n):
 xs=[x for x in itertools.product(range(7),repeat=n) if p[sum(x[i]*7**(n-1-i) for i in range(n))]>1e-12]
 # index mapping in our flat arrays: row-major x0..xn-1 -> x0*7^(n-1)+...
 rows_nonzero=[]; rows_all=[]
 for b in itertools.product(B,repeat=n):
  vals=np.array([np.exp(2j*math.pi*sum(b[i]*x[i] for i in range(n))/7) for x in xs])
  rows_all.append(vals)
  if any(t!=0 for t in b): rows_nonzero.append(vals)
 rn=int(np.linalg.matrix_rank(np.array(rows_nonzero),tol=1e-7)) if rows_nonzero else 0
 ra=int(np.linalg.matrix_rank(np.array(rows_all),tol=1e-7))
 return {'support_size':len(xs),'rank_rows_Bn_minus0':rn,'expected_T_minus_1':len(xs)-1,'rank_rows_Bn_including0':ra,'expected_T':len(xs),'vertex_rank_ok':ra==len(xs) and rn==len(xs)-1}
extra_checks={}
for name,p,n in [('p1',p1,1),('p2',p2,2),('p1^3',prod(prod(p1,p1),p1),3),('p1xp2',prod(p1,p2),3)]:
 extra_checks[name]=ranks(p,n)
out={'script':'scripts/audit_fourier_width_phase12.py','phase':12,'DFT_convention':'unnormalized numpy fftn; magnitudes unaffected by sign/conj','u1':u1,'theta':theta,
 'equivalence_constants':{'Fourier_Parseval':'||Fp||_2^2=7^n||p||_2^2','q':'q_xi=|Fp(xi)|^2/||Fp||_2^2, sum q=1','H2_q':'H2(q)=-ln sum q_xi^2 = -ln(||Fp||_4^4/(7^{2n}||p||_2^4))','H2_p':'H2(p)=-ln||p||_2^2','sum_identity':'H2(p)+H2(q)=ln(7^{2n}||p||_2^4/||Fp||_4^4)','Renyi2_uncertainty':'H2(p)+H2(q)>=n ln7 (finite-group)','Fourier_width_target':'H2(q)<=(n/3)ln7','Collision_target':'H2(p)>= (2n/3)ln7 <=> ||p||_2^2<=7^{-2n/3}','quartic_inequality':'Σ|Fp|^4 >= 7^{5n/3}||p||_2^4 <=> H2(q)<=(n/3)ln7','direction':'Fourier-width ⇒ collision is valid one-way: H2(p)=H2p+H2q-H2q>=nln7-(n/3)ln7=(2n/3)ln7. Converse not needed and is not claimed.','status':'hypothesis FALSE via explicit u1-face global minimizers; collision bound itself remains true at those points/open in general'},
 'targets':{'n1_n3ln7':ln(7)/3,'n2_2n3ln7':2*ln(7)/3,'n3_ln7':ln(7)},'metrics':rows,'membership_checks':checks,'extreme_vertex_rank_checks':extra_checks,'verdict':'Fourier-width lemma H2(q)<=n/3 ln7 is FALSE already at n=1,2,3: p1 n1 H2q=.78615230>.64863672; p2 n2 H2q=1.80688767>1.29727343; p1^3 n3 H2q=2.35845689>ln7=1.94591015; p1⊗p2 n3 H2q=2.59303997>ln7. These are exact u1-face global minimizers (Wp=theta^-n1, Fourier zero on forbidden B^n\\{0}). Rényi-2 uncertainty H2(p)+H2(q)>=nln7 holds at them, but Fourier-width/quartic sufficient inequality fails; the collision bound itself (true at these points) is NOT refuted and remains open. One-way implication Fourier-width=>collision is valid but hypothesis is false. No complete proof of Theta(C7).'}
(ROOT/'outputs'/'fourier_width_phase12_audit.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
