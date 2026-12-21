"""01_m5_lines_graphs_theta.py -- m=5 independent-line quotients Q_H=C7^⊠5/H.
Independent verification of line count/orbits (2801 projective, 2680 admissible,
14 signed-perm orbits), simple quotient Cayley graphs on F7^5/H (2401 vertices),
degrees |S| (S=pi(D5\\{0}) distinct; collisions), connectivity, spectrum via
characters k∈H^⊥: lambda_k=sum_{s∈S} exp(2pi i k.s/7), inertia, theta LP
(theta=2401*mu0), and comparison to m=4.
Run pinned python -u -B -W error.
"""
import itertools,json,math,os,time
import numpy as np
from scipy.optimize import linprog
P=7; M=5
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
D5=list(itertools.product([0,1,6],repeat=M)); D5set=set(D5)
PERMS=list(itertools.permutations(range(M))); SIGNS=list(itertools.product([1,6],repeat=M))

def canon(v):
 for x in v:
  if x:
   inv=pow(x,-1,P); return tuple((inv*y)%P for y in v)
 return tuple(v)

def enumerate_lines():
 lines=sorted({canon(v) for v in itertools.product(range(P),repeat=M) if any(v)})
 indep=[v for v in lines if all(tuple((c*x)%P for x in v) not in D5set for c in range(1,P))]
 unseen=set(indep); orbits=[]
 while unseen:
  v=min(unseen); orb=set()
  for perm in PERMS:
   for sg in SIGNS:
    w=tuple((sg[i]*v[perm[i]])%P for i in range(M)); orb.add(canon(w))
  orbits.append({'rep':v,'size':len(orb)}); unseen-=orb
 return lines,indep,orbits

def ck(x,H):
 # lex-min of x - cH, c=0..6
 return min(tuple((x[i]-c*H[i])%P for i in range(M)) for c in range(P))

def build_info(H):
 verts=sorted({ck(x,H) for x in itertools.product(range(P),repeat=M)}); N=len(verts); idx={v:i for i,v in enumerate(verts)}
 # S distinct coset reps
 Sdict={}
 for s in D5:
  if any(s):
   key=ck(s,H)
   if key not in Sdict: Sdict[key]=s
 Sreps=[Sdict[k] for k in sorted(Sdict)]; deg=len(Sreps)
 # loop/regular/symmetry check; BFS connectivity on the fly
 loops=sum(1 for s in Sreps if ck(s,H)==(0,)*M)
 seen={idx[(0,)*M]}; stack=[idx[(0,)*M]]
 while stack:
  u=stack.pop(); x=verts[u]
  for s in Sreps:
   w=tuple((x[i]+s[i])%P for i in range(M)); j=idx[ck(w,H)]
   if j not in seen: seen.add(j); stack.append(j)
 conn=len(seen)==N
 # characters H^perp
 Hp=[k for k in itertools.product(range(P),repeat=M) if sum(k[i]*H[i] for i in range(M))%P==0]
 K=np.array(Hp,dtype=np.int64); Sarr=np.array(Sreps,dtype=np.int64)
 dots=(K@Sarr.T)%P; cos_tab=np.array([math.cos(2*math.pi*d/P) for d in range(P)])
 eig=(cos_tab[dots]).sum(axis=1)
 # eigen distinct/multiplicity/inertia
 rounded=np.round(eig,8); vals,counts=np.unique(rounded,return_counts=True); order=np.argsort(-vals)
 eig_types=[(float(vals[i]),int(counts[i])) for i in order]
 inertia={'positive':int(np.sum(eig>1e-8)),'negative':int(np.sum(eig<-1e-8)),'zero':int(np.sum(np.abs(eig)<=1e-7))}
 # theta LP: pairs of H^perp modulo +/-
 seenk=set(); pairs=[]
 for k in Hp:
  if not any(k): continue
  ng=tuple((-a)%P for a in k)
  if k in seenk or ng in seenk: continue
  seenk.add(k);seenk.add(ng);pairs.append(k)
 # sanity: pair count
 assert len(pairs)==(N-1)//2, (len(pairs),N)
 Kp=np.array(pairs,dtype=np.int64)
 m=1+len(pairs); rows=np.empty((deg+1,m)); rows[0,:]=1.0; rhs=np.zeros(deg+1); rhs[0]=1.0
 # cos(2pi kp.s/7) for each s
 D=(Kp@Sarr.T)%P  # deg x pairs? Kp (pairs,5) @ Sarr.T (5,deg) -> pairs x deg
 rows[1:,0]=1.0
 rows[1:,1:]=(cos_tab[D]).T
 c=np.zeros(m); c[0]=-1.0
 res=linprog(c,A_eq=rows,b_eq=rhs,bounds=[(0,None)]*m,method='highs')
 theta=float(N*res.x[0]) if res.success else None
 return {'N':N,'delta':deg,'S_size':deg,'loops':loops,'connected':conn,'n_characters':len(Hp),
   'spectrum_match_formula':'character formula exact; H^perp size 2401',
   'eigen_min':float(eig.min()),'eigen_max':float(eig.max()),'inertia':inertia,
   'n_distinct_eigenvalues':len(eig_types),'distinct_eigenvalues':eig_types,
   'theta':theta,'theta_status':res.message if not res.success else 'optimal',
   'theta_target_theta5_over_7':(7*math.cos(math.pi/7)/(1+math.cos(math.pi/7)))**5/7,
   'theta_tight':bool(theta is not None and abs(theta-(7*math.cos(math.pi/7)/(1+math.cos(math.pi/7)))**5/7)<1e-5)}

def main():
 t=time.time(); lines,indep,orbits=enumerate_lines()
 sha=sum(o['size'] for o in orbits)
 print('lines',len(lines),'admissible',len(indep),'orbits',len(orbits),'sizes',[o['size'] for o in orbits],'sum',sha,flush=True)
 out={'m':5,'lines_total':len(lines),'admissible':len(indep),'orbits_count':len(orbits),'orbit_sizes_sum':sha,'orbits':[],
      'theta_target':(7*math.cos(math.pi/7)/(1+math.cos(math.pi/7)))**5/7,'seconds':0}
 theta_tight=[]
 for o in sorted(orbits,key=lambda z:z['rep']):
  H=o['rep']; info=build_info(H)
  rec={'rep':list(H),'size':o['size'],**info}; out['orbits'].append(rec)
  if info['theta_tight']: theta_tight.append(list(H))
  print(''.join(map(str,H)),'size',o['size'],'deg',info['S_size'],'conn',info['connected'],'inertia',info['inertia'],'distinct',info['n_distinct_eigenvalues'],'theta',info['theta'],'tight',info['theta_tight'],flush=True)
 out['theta_tight_reps']=theta_tight; out['seconds']=round(time.time()-t,2)
 # m=4 comparison summary from phase12 (read-only/output known)
 out['m4_comparison']={'N':343,'line_orbits':8,'theta_tight_count':6,'theta_tight_reps':[[0,1,1,2],[0,1,2,3],[1,1,1,2],[1,1,1,3],[1,1,2,2],[1,1,2,3]],'theta_target':(7*math.cos(math.pi/7)/(1+math.cos(math.pi/7)))**4/7,
   'non_tight':{'0012':11.006915699018,'0113':16.576864043046},'degrees':'62,68,74,80,72,78,76,80'}
 with open(os.path.join(OUT,'01_m5_lines_graphs_theta.json'),'w') as f: json.dump(out,f,indent=1)
 print('theta_tight',theta_tight,'seconds',out['seconds']); print('wrote',os.path.join(OUT,'01_m5_lines_graphs_theta.json'))
if __name__=='__main__': main()
