"""01_ce_probe.py -- evaluate the Gibbs-coupling conditional-entropy lower bound
CE(p) = sum_x p_x h(p_x/m) - n Lambda ln(1/u1), m=theta^{-n}, on u1 face P_n,
for known points (uniform, hyperplane, saved Phase8 vertices, n=1 vertices) and
random LP vertices n=2,3. Script is light (~10 s).
Run pinned python -u -B -W error.
"""
import itertools,json,math,os,time
import numpy as np
from scipy.optimize import linprog
P=7
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
ROOT='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon'
P8=os.path.join(ROOT,'research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase8/pod_s_spectral/w1_face_fourier/outputs/01_face_vertices.json')

def constants():
 u1=1/(2*math.cos(math.pi/7)); th=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7))
 return u1,th,math.log(th),math.log(1/u1)
U1,TH,LTH,LINV=constants()

def buildW(n):
 A=np.zeros((P,P))
 for i in range(P): A[i,(i+1)%P]=A[(i+1)%P,i]=1
 W0=np.eye(P)+U1*A; B=np.eye(P)+A
 Wn=np.array([[1.0]]); an=np.zeros((1,1)); Ball=np.array([[1.0]])
 for _ in range(n):
  Wn=np.kron(Wn,W0)
  an=np.kron(an,B)+np.kron(Ball,A)
  Ball=np.kron(Ball,B)
 return Wn,an

def h(t): return -t*math.log(t)-(1-t)*math.log(1-t) if 0<t<1 else 0.0

def ce(p,n):
 p=np.asarray(p,float); m=TH**(-n); Wn,an=buildW(n); t=p/m
 res=float(np.max(np.abs(Wn@t-1)))
 E=float(p@((Wn*an)@p)/m); lam=E/n
 term=sum(px*h(px/m) for px in p if px>0)
 rhs=term-n*lam*math.log(1/U1)
 H=-sum(px*math.log(px) for px in p if px>0)
 return {'H':float(H),'gap':float(H-n*LTH),'CE_rhs':float(rhs),'term':float(term),'Lambda':float(lam),
         'Wt_residual':res,'t_min':float(t.min()),'t_max':float(t.max()),'sum_t':float(t.sum())}

def build_lp(n):
 xs=list(itertools.product(range(P),repeat=n)); B=[0,1,2,5,6]; rows=[]
 for xi in itertools.product(B,repeat=n):
  if not any(xi): continue
  first=next(v for v in xi if v!=0)
  if first in (5,6): continue
  ang=[2*math.pi*sum(xi[k]*x[k] for k in range(n))/P for x in xs]
  rows.append([math.cos(a) for a in ang]); rows.append([math.sin(a) for a in ang])
 A=np.array(rows); Aeq=np.vstack([np.ones(len(xs)),A]); beq=np.concatenate([[1.0],np.zeros(A.shape[0])])
 return xs,Aeq,beq

def main():
 out={'constants':{'u1':U1,'theta':TH,'ln_theta':LTH,'ln_inv_u1':LINV,
       'strong_gap_per_n':(2/3)*math.log(7)-LTH,'weak_gap_per_n':LTH/16},
      'formula':{'t':'t_x=p_x/m, m=theta^{-n}, 0<=t_x<=1, W^{tensor n}t=1, sum t=theta^n',
        'Lambda':'Lambda=E_q[a]/n=(1/(n m)) sum_{x,y} p_x p_y (W^{tensor n})_{xy} a(x,y)',
        'CE':'CE(p)=m sum_x t_x h(t_x) - n Lambda ln(1/u1) = sum_x p_x h(p_x/m) - n Lambda ln(1/u1)'},
      'known':{},'random_vertices':{}}
 # uniforms
 for n in [1,2,3]:
  N=P**n; out['known'][f'uniform_n{n}']=ce(np.ones(N)/N,n)
 # n1 vertices
 for shift in range(7):
  p=np.array([(1/7)*(1+2*U1*math.cos(2*math.pi*3*((x-shift)%7)/7)) for x in range(7)]); p=np.maximum(p,0); p/=p.sum()
  out['known'].setdefault('n1_vertices',[]).append(ce(p,1))
 # n3 hyperplane
 xs=list(itertools.product(range(P),repeat=3)); p=np.array([1/49 if (x[0]+2*x[1]+3*x[2])%7==0 else 0 for x in xs])
 out['known']['hyperplane_n3']=ce(p,3)
 # saved phase8 vertices
 if os.path.exists(P8):
  with open(P8) as f: d=json.load(f)
  for n in [2,3]:
   xs=list(itertools.product(range(P),repeat=n))
   for tag in ['min_entropy_example']:
    ex=d['n_results'][str(n)][tag]; p=np.zeros(len(xs))
    for x,v in ex['support']: p[xs.index(tuple(x))]=v
    p/=p.sum(); out['known'][f'phase8_n{n}_{tag}']=ce(p,n)
 # random LP vertices
 rng=np.random.default_rng(20261221)
 for n,ntrials in [(2,100),(3,15)]:
  xs,Aeq,beq=build_lp(n); rows=[]; t0=time.time()
  for _ in range(ntrials):
   res=linprog(rng.normal(size=len(xs)),A_eq=Aeq,b_eq=beq,bounds=[(0,None)]*len(xs),method='highs')
   if not res.success: continue
   p=np.where(res.x<1e-11,0,res.x); p/=p.sum(); rows.append(ce(p,n))
  out['random_vertices'][str(n)]={'ntrials':len(rows),'seconds':round(time.time()-t0,2),
     'min_CE_rhs':float(min(r['CE_rhs'] for r in rows)),'max_CE_rhs':float(max(r['CE_rhs'] for r in rows)),
     'count_CE_negative':int(sum(r['CE_rhs']<0 for r in rows)),
     'count_CE_below_weak_gap':int(sum(r['CE_rhs']<n*LTH/16 for r in rows)),
     'count_CE_below_strong_gap':int(sum(r['CE_rhs']<n*((2/3)*math.log(7)-LTH) for r in rows)),
     'min_gap_seen':float(min(r['gap'] for r in rows)),'max_Lambda_seen':float(max(r['Lambda'] for r in rows))}
  print('n',n,out['random_vertices'][str(n)],flush=True)
 # findings
 uni3=out['known']['uniform_n3']; hyp=out['known']['hyperplane_n3']
 out['findings']={
  'uniform_n3_CE_negative':bool(uni3['CE_rhs']<0),
  'uniform_n3':uni3,
  'hyperplane_n3_CE':hyp,
  'hyperplane_CE_below_weak_target':bool(hyp['CE_rhs']<3*LTH/16),
  'hyperplane_CE_below_strong_target':bool(hyp['CE_rhs']<3*((2/3)*math.log(7)-LTH)),
  'uniform_n2_CE_negative':bool(out['known']['uniform_n2']['CE_rhs']<0),
  'conclusion':'CE RHS is negative at uniform p (n=2,3) and at saved random n=3 vertex; at hyperplane n=3 it is +0.11746 < weak target .22486 < strong target .29403. CE alone cannot prove positivity/gap or collision/entropy floor.'}
 with open(os.path.join(OUT,'01_ce_probe.json'),'w') as f: json.dump(out,f,indent=1)
 print('findings',json.dumps(out['findings'],indent=1)); print('wrote',os.path.join(OUT,'01_ce_probe.json'))
if __name__=='__main__': main()
