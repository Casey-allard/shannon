"""02_random_search.py -- search D=R_J(p)-sum w_a R_J(p_a) < 0 over arbitrary p
n=2,3 using Phase25 script convention (row-normalized K_x, expectation weights p_x).
"""
import itertools,json,os,math,sys,time
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs'); sys.path.insert(0,HERE)
import surplus_lib as lib
P=7; ROOT='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon'; CRP=os.path.join(ROOT,'research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program')
def grid(n): return np.array(list(itertools.product(range(7),repeat=n)),dtype=int)
def rand_dirichlet(rng,N,a): return rng.dirichlet(np.full(N,a))
def main():
 rng=np.random.default_rng(20261226); out={'C0note':'n/a R_J only','n':{},'violations':[]}; t0=time.time()
 # known points
 u=lib.U1; den=5-u-u*u; a=1/den;b=(1-u)/den;c=(1+u-u*u)/den; p1=np.zeros(7);p1[[0,1,2,3,5]]=[a,b,b,a,c]
 with open(os.path.join(CRP,'runs/phase0/pod_e_entropy/members/c7-e-w1/outputs/n2_minimizers.json')) as f: rows=json.load(f)
 p2=np.array(min(rows,key=lambda e:abs(e['s']-u))['p'],float); p2/=p2.sum()
 Hidx=[x0*49+x1*7+x2 for x0 in range(7) for x1 in range(7) for x2 in range(7) if (x0+2*x1+3*x2)%7==0]; Hp=np.zeros(343); Hp[Hidx]=1/49
 known=[('p1^2',np.kron(p1,p1),2),('p1^3',np.kron(np.kron(p1,p1),p1),3),('p1xp2',np.kron(p1,p2),3),('H',Hp,3),('uniform2',np.ones(49)/49,2),('uniform3',np.ones(343)/343,3),('p2',p2,2)]
 out['known']={nm:lib.surplus(p,n) for nm,p,n in known}
 print('known D', {k:round(v['D'],6) for k,v in out['known'].items()},flush=True)
 for n in [2,3]:
  N=7**n; pts=grid(n); nbr_ball=[]
  stats=[]; best=(9,None,None); count=0; t=time.time()
  def add(name,p):
   nonlocal best,count
   p=np.maximum(np.asarray(p,float),0); p/=p.sum(); r=lib.surplus(p,n)
   if r is None: return
   count+=1; stats.append((r['D'],name))
   if r['D']<best[0]: best=(r['D'],p.copy(),name); print('new best',n,r['D'],name,'t',round(time.time()-t,1),flush=True)
   if r['D']<-1e-12: out['violations'].append({'n':n,'name':name,'D':r['D'],'R_J':r['R_J'],'slice_sum':r['slice_sum'],'p':p.tolist()})
  # Dirichlet dense alpha
  for alpha in [0.03,0.1,0.3,1.0,3.0,10.0,50.0]:
   for _ in range(35 if n==2 else 12): add(f'dense_a{alpha}',rand_dirichlet(rng,N,alpha))
  # sparse supports k
  for k in [1,2,3,5,8,13,21,34,49] + ([80,120] if n==3 else []):
   if k>N: continue
   for alpha in [0.1,0.5,1.0,3.0]:
    for _ in range(12 if n==2 else 5):
     p=np.zeros(N); supp=rng.choice(N,size=k,replace=False); p[supp]=rand_dirichlet(rng,k,alpha); add(f'sparse{k}_a{alpha}',p)
  # uniform random supports
  for k in [2,3,5,8,13,21,49]+([80,120,160] if n==3 else []):
   for _ in range(10 if n==2 else 5):
    p=np.zeros(N); p[rng.choice(N,size=k,replace=False)]=1/k; add(f'unif_supp{k}',p)
  # Hamming balls/subsets around random center (in D_n around center)
  Dn=np.array(list(itertools.product([0,1,6],repeat=n)),dtype=int)
  for center in rng.integers(0,N,size=(6 if n==2 else 5)):
   ctr=pts[center]
   for frac in [1.0,0.5,0.25]:
    sh=Dn[rng.random(len(Dn))<frac]; inds=[]
    for shv in sh:
     y=(ctr+shv)%7; inds.append(int(np.dot(y,np.array([7**j for j in range(n-1,-1,-1)]))))
    inds=np.unique(inds)
    if len(inds)==0: continue
    for alpha in [0.2,1.0,5.0]:
     p=np.zeros(N); p[inds]=rand_dirichlet(rng,len(inds),alpha); add(f'ball_frac{frac}_a{alpha}',p)
  # Hamming spheres / low-distance subsets around center
  for center in rng.integers(0,N,size=(5 if n==2 else 4)):
   ctr=pts[center]
   for dist in ([1] if n==2 else [1,2]):
    inds=[]
    for sh in itertools.product([0,-1,1],repeat=n):
     if sum(x!=0 for x in sh)!=dist: continue
     y=(ctr+np.array(sh))%7; inds.append(int(np.dot(y,np.array([7**j for j in range(n-1,-1,-1)]))))
    inds=np.unique(inds)
    if len(inds)>0:
     p=np.zeros(N); p[inds]=rand_dirichlet(rng,len(inds),0.5); add(f'sphere_d{dist}',p)
  # uniform independent cosets / lines (H type) and affine shifts; plus mixtures
  if n==3:
   codeM=np.array([1,2,3]); basis=[]
   # simple H and its translations + random linear forms with coeffs1..3 maybe
   for v in [(1,2,3),(1,2,4),(1,3,2),(1,2,5)]:
    inds=[i for i,x in enumerate(pts) if sum(v[j]*x[j] for j in range(3))%7==0]
    p=np.zeros(N); p[inds]=1/len(inds); add('coset_H_'+''.join(map(str,v)),p)
    for tr in rng.integers(0,N,size=2):
     sh=pts[tr]; inds2=[int(np.dot((pts[i]+sh)%7,np.array([49,7,1]))) for i in inds]; p2v=np.zeros(N); p2v[inds2]=1/len(inds2); add('coset_H_translate',p2v)
  else:
   for v in [(1,2),(1,3),(1,4)]:
    inds=[i for i,x in enumerate(pts) if sum(v[j]*x[j] for j in range(2))%7==0]; p=np.zeros(N); p[inds]=1/len(inds); add('coset_line',p)
  # mixtures of known points / random distributions
  known_n=[p for nm,p,nn in known if nn==n]
  if known_n:
   for _ in range(60 if n==2 else 30):
    idx=rng.choice(len(known_n),size=2,replace=False); lam=rng.random(); add('mix_known',lam*known_n[idx[0]]+(1-lam)*known_n[idx[1]])
    # perturb known by random delta/dirichlet
    pbase=known_n[rng.integers(len(known_n))]; eps=10**rng.uniform(-4,-0.5); pr=rand_dirichlet(rng,N,0.5); add('pert_known', (1-eps)*pbase+eps*pr)
  # asymmetric first-coordinate mass: Dirichlet centered on selected slice(s)
  for _ in range(30 if n==2 else 15):
   al=np.full(N,0.1); a0=rng.integers(7); al[a0*7**(n-1):(a0+1)*7**(n-1)]=5.0; add('slice_biased',rng.dirichlet(al))
  stats.sort(); ds=[x[0] for x in stats]
  out['n'][str(n)]={'count':count,'min_D':float(ds[0]),'min_name':stats[0][1],'max_D':float(ds[-1]),'q01':float(np.quantile(ds,0.01)),'median':float(np.median(ds)),'n_negative':int(sum(d<-1e-12 for d in ds)),'best_p':best[1].tolist() if best[1] is not None and best[0]<out['known'].get('p2',{}).get('D',9) else None,'seconds':round(time.time()-t,2)}
  print('n',n,{k:v for k,v in out['n'][str(n)].items() if k!='best_p'},flush=True)
 out['seconds_total']=round(time.time()-t0,2)
 np.save(os.path.join(OUT,'best_p_n2.npy'),np.array(out['n']['2']['best_p'])) if out['n']['2'].get('best_p') is not None else None
 np.save(os.path.join(OUT,'best_p_n3.npy'),np.array(out['n']['3']['best_p'])) if out['n']['3'].get('best_p') is not None else None
 with open(os.path.join(OUT,'02_random_search.json'),'w') as f: json.dump(out,f,indent=1)
 print('violations',len(out['violations']),'total sec',out['seconds_total']); print('wrote')
if __name__=='__main__': main()
