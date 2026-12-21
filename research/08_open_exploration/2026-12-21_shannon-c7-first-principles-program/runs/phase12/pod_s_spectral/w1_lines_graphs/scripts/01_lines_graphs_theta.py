"""01_lines_graphs_theta.py -- m=4 independent-line quotients Q_H=C7^⊠4/H.
(1) enumerate 400 projective lines, filter H∩D4={0}, classify under signed
    coordinate permutations (order 384);
(2) build simple quotient Cayley graphs on F7^4/H (343 vertices), degree
    |S| with S=pi(D4\\{0}) DISTINCT cosets (not always 80);
(3) spectra from characters k∈H^⊥: lambda_k=sum_{s∈S} exp(2pi i k.s/7);
(4) Delsarte/Lovasz theta LP for normal abelian Cayley graph: max N*mu_0
    over mu>=0 on H^⊥, sum mu=1, h(s)=sum mu_k cos(2pi k.s/7)=0 for s∈S.
(5) m=3 Q_H comparison H=span(1,2,3).
Run pinned python -u -B -W error.
"""
import itertools,json,math,os,time
import numpy as np
from scipy.optimize import linprog
P=7
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
D4=[s for s in itertools.product([0,1,6],repeat=4)]; D4set=set(D4)
PERMS=list(itertools.permutations(range(4))); SIGNS=list(itertools.product([1,6],repeat=4))

def canon_line(v):
 v=tuple(x%P for x in v)
 for x in v:
  if x:
   inv=pow(x,-1,P); return tuple((inv*y)%P for y in v)
 return v

def enumerate_lines():
 lines=sorted({canon_line(v) for v in itertools.product(range(P),repeat=4) if any(v)})
 indep=[]
 for v in lines:
  if all(tuple((c*x)%P for x in v) not in D4set for c in range(1,P)): indep.append(v)
 unseen=set(indep); orbits=[]
 while unseen:
  v=min(unseen); orb=set()
  for perm in PERMS:
   for sg in SIGNS:
    w=tuple((sg[i]*v[perm[i]])%P for i in range(4)); orb.add(canon_line(w))
  orbits.append({'rep':v,'size':len(orb),'members':sorted(orb)}); unseen-=orb
 return lines,indep,sorted(orbits,key=lambda o:o['rep'])

def cosetkey(x,H):
 # canonical lexicographic min in coset x + span(H)
 cand=[tuple((x[i]-c*H[i])%P for i in range(4)) for c in range(P)]
 return min(cand)

def build_graph(H):
 # all cosets
 verts=sorted({cosetkey(x,H) for x in itertools.product(range(P),repeat=4)})
 idx={v:i for i,v in enumerate(verts)}; N=len(verts)
 # distinct S reps
 S={}
 for s in D4set:
  if any(s):
   key=cosetkey(tuple(-x%P for x in s),H)  # coset of -s same as s symmetry; use s
   key=cosetkey(s,H); S[key]=s
 Sreps=[S[k] for k in sorted(S)]
 A=np.zeros((N,N),dtype=int)
 for i,x in enumerate(verts):
  for s in Sreps:
   j=idx[cosetkey(tuple((x[t]+s[t])%P for t in range(4)),H)]
   A[i,j]=1
  if A[i,i]: raise RuntimeError('loop')
 # symmetry/regularity/connectivity
 degs=A.sum(1); sym=bool(np.array_equal(A,A.T)); conn=True
 seen={0}; stack=[0]
 while stack:
  u=stack.pop()
  for v in np.nonzero(A[u])[0]:
   if v not in seen: seen.add(v); stack.append(int(v))
 conn=len(seen)==N
 # character spectrum
 Hperp=[k for k in itertools.product(range(P),repeat=4) if sum(k[i]*H[i] for i in range(4))%P==0]
 eig=[]
 for k in Hperp:
  z=sum(np.exp(2j*math.pi*sum(k[i]*s[i] for i in range(4))/P) for s in Sreps)
  eig.append(float(np.real(z)))
 eig=np.array(eig)
 num=np.linalg.eigvalsh(A.astype(float))
 maxdiff=float(np.max(np.abs(np.sort(eig)-np.sort(num))))
 # eigen distinct/multiplicity/inertia
 rounded=np.round(eig,8); vals,counts=np.unique(rounded,return_counts=True)
 order=np.argsort(-vals); eig_types=[(float(vals[i]),int(counts[i])) for i in order]
 inertia={'positive':int(np.sum(eig>1e-8)),'negative':int(np.sum(eig<-1e-8)),'zero':int(np.sum(np.abs(eig)<=1e-8))}
 return {'N':N,'degree':len(Sreps),'S_size':len(Sreps),'connected':conn,'symmetric':sym,'max_degree':int(degs.max()),'min_degree':int(degs.min()),
   'spectrum_match_max_abs_diff':maxdiff,'inertia':inertia,
   'distinct_eigenvalues':eig_types,'eigen_min':float(eig.min()),'eigen_max':float(eig.max())}

def theta_lp(H):
 Hperp=[k for k in itertools.product(range(P),repeat=4) if sum(k[i]*H[i] for i in range(4))%P==0]
 # pair reps
 seen=set(); pairs=[]
 for k in Hperp:
  if k==(0,0,0,0): continue
  neg=tuple((-x)%P for x in k)
  if k in seen or neg in seen: continue
  seen.add(k);seen.add(neg);pairs.append(k)
 N=len(Hperp); assert len(pairs)==(N-1)//2
 Sdict={cosetkey(s,H):s for s in D4set if any(s)}
 Sreps=[Sdict[k] for k in sorted(Sdict)]
 # variables [v0, y_pair...]; constraints v0+sum y=1; for s: v0+sum y*cos=0
 m=1+len(pairs); rows=[]; rhs=[]
 rows.append([1.0]*m); rhs.append(1.0)
 for sp in Sreps:
  row=[1.0]+[math.cos(2*math.pi*sum(pairs[j][i]*sp[i] for i in range(4))/P) for j in range(len(pairs))]
  rows.append(row); rhs.append(0.0)
 Aeq=np.array(rows); beq=np.array(rhs)
 c=np.zeros(m); c[0]=-1.0
 res=linprog(c,A_eq=Aeq,b_eq=beq,bounds=[(0,None)]*m,method='highs')
 if not res.success: return {'status':res.message,'theta':None}
 return {'status':'optimal','theta':float(N*res.x[0]),'mu0':float(res.x[0])}

def m3_comparison():
 H=(1,2,3)
 # 3d analog
 D3=[s for s in itertools.product([0,1,6],repeat=3)]; D3set=set(D3)
 def ck(x):
  cand=[tuple((x[i]-c*H[i])%P for i in range(3)) for c in range(P)]; return min(cand)
 verts=sorted({ck(x) for x in itertools.product(range(P),repeat=3)}); idx={v:i for i,v in enumerate(verts)}; N=len(verts)
 Sdict={ck(s):s for s in D3set if any(s)}; Sreps=[Sdict[k] for k in sorted(Sdict)]
 A=np.zeros((N,N),int)
 for i,x in enumerate(verts):
  for s in Sreps: A[i,idx[ck(tuple((x[t]+s[t])%P for t in range(3)))]]=1
 Hperp=[k for k in itertools.product(range(P),repeat=3) if sum(k[i]*H[i] for i in range(3))%P==0]
 eig=np.array([float(np.real(sum(np.exp(2j*math.pi*sum(k[i]*s[i] for i in range(3))/P) for s in Sreps))) for k in Hperp])
 num=np.linalg.eigvalsh(A.astype(float))
 # theta LP
 seen=set(); pairs=[]
 for k in Hperp:
  if not any(k): continue
  neg=tuple((-x)%P for x in k)
  if k in seen or neg in seen: continue
  seen.add(k); seen.add(neg); pairs.append(k)
 Sreps2=Sreps
 rows=[[1.0]*(1+len(pairs))]; rhs=[1.0]
 for sp in Sreps2:
  rows.append([1.0]+[math.cos(2*math.pi*sum(pairs[j][i]*sp[i] for i in range(3))/P) for j in range(len(pairs))]); rhs.append(0.0)
 res=linprog(np.r_[-1.0,np.zeros(len(pairs))],A_eq=np.array(rows),b_eq=np.array(rhs),bounds=[(0,None)]*(1+len(pairs)),method='highs')
 return {'H':H,'N':N,'S_size':len(Sreps),'connected':True,'spectrum_match_max_abs_diff':float(np.max(np.abs(np.sort(eig)-np.sort(num)))),
   'theta':float(N*res.x[0]) if res.success else None,'known_theta_theta3_over_7':(7*math.cos(math.pi/7)/(1+math.cos(math.pi/7)))**3/7}

def main():
 t=time.time(); lines,indep,orbits=enumerate_lines()
 print('lines',len(lines),'independent',len(indep),'orbits',len(orbits),'sizes',[o['size'] for o in orbits],flush=True)
 lead_theta={'0012':11.006915699,'0112':17.18019613,'0113':15.36702499,'0123':17.307456172184565,
  '1112':17.307456172184565,'1113':17.307456172184565,'1122':17.307456172184565,'1123':17.307456172184565}
 out={'lines_total':len(lines),'independent_lines':len(indep),'n_orbits':len(orbits),'orbit_sizes_sum':sum(o['size'] for o in orbits),'orbits':[],
      'm3_comparison':m3_comparison()}
 for o in orbits:
  H=o['rep']; key=''.join(map(str,H)); gr=build_graph(H); th=theta_lp(H)
  rec={'rep':list(H),'size':o['size'],'degree':gr['degree'],'degree_matches_lead':gr['degree']=={'0012':62,'0112':68,'0113':74,'0123':80,'1112':72,'1113':78,'1122':76,'1123':80}[key],
       'graph':gr,'theta':th['theta'],'theta_matches_lead':th['theta'] is not None and abs(th['theta']-lead_theta[key])<1e-5,
       'theta_tight_target':abs(th['theta']-(7*math.cos(math.pi/7)/(1+math.cos(math.pi/7)))**4/7)<1e-6 if th['theta'] is not None else False}
  out['orbits'].append(rec)
  print(key,'size',o['size'],'deg',gr['degree'],'inertia',gr['inertia'],'distinct',len(gr['distinct_eigenvalues']),'theta',th['theta'],'tight',rec['theta_tight_target'],'specdiff',gr['spectrum_match_max_abs_diff'],flush=True)
 out['theta_tight_reps']=[list(r['rep']) for r in out['orbits'] if r['theta_tight_target']]
 out['lead_theta_values']=lead_theta; out['seconds']=round(time.time()-t,2)
 with open(os.path.join(OUT,'01_lines_graphs_theta.json'),'w') as f: json.dump(out,f,indent=1)
 print('tight',out['theta_tight_reps'],'seconds',out['seconds']); print('wrote',os.path.join(OUT,'01_lines_graphs_theta.json'))
if __name__=='__main__': main()
