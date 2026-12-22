#!/usr/bin/env python3
"""Phase 42: P4/P5 polytope geometry; all n4/n5 hitting-line crystals coset-vertex test."""
import itertools,json,math,os,numpy as np
HERE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)));OUT=os.path.join(HERE,'outputs');os.makedirs(OUT,exist_ok=True)
P=7
def nullspace_vec(k):
 n=len(k);k=np.array(k)%P;piv=next(i for i,x in enumerate(k) if x);inv=pow(int(k[piv]),-1,7);basis=[]
 for j in range(n):
  if j==piv:continue
  v=np.zeros(n,dtype=int);v[j]=1;v[piv]=(-k[j]*inv)%P;basis.append(v)
 return np.array(basis)
def lines(n):
 for p in range(n):
  for tail in itertools.product(range(P),repeat=n-p-1):
   v=[0]*p+[1]+list(tail);yield v
res={}
for n in [4,5]:
 B=np.array(list(itertools.product((0,1,2,5,6),repeat=n)),dtype=np.int64)
 total=7**(n-1); hitlines=0; counts=[]; disjoints=[]; badlist=[]
 for k in lines(n):
  # hitting
  hit=True
  for a in range(1,7):
   if not any((a*v)%7 in (3,4) for v in k):hit=False;break
  if not hit:continue
  hitlines+=1;H=nullspace_vec(k)
  syn=np.unique(((B@H.T)%7),axis=0);cnt=len(syn);counts.append(cnt);disjoints.append(total-cnt)
  if len(badlist)<5:badlist.append({'k':k,'cosets_hit':cnt,'total':total,'disjoint':total-cnt})
 res[str(n)]={'N':7**n,'rank':5**n,'kernel_dim':7**n-5**n,'support_crystal':7**(n-1),'B_size':5**n,'cosets_total':total,'hitting_lines_total':hitlines,'cosets_hit_min':min(counts),'cosets_hit_max':max(counts),'disjoint_min':min(disjoints),'disjoint_max':max(disjoints),'all_hitting_lines_fail_vertex_coverage':min(disjoints)>0,'examples':badlist}
out={'stats':res,'general':{'sum_implied':'n same as P6: 1^T W_n p=(7/theta)^n sum p = theta^-n 7^n => sum p=1','vertex_proof':'uniform H=Kperp is vertex of full Pn iff W_n restricted to columns H injective iff every nonzero K-coset intersects B^n={0,+-1,+-2}^n. For n4/n5 dim1 all hitting lines enumerated: cosets disjoint exist, so uniform crystals are NOT vertices of full P4/P5; they are feasible points in higher-dimensional faces. Kernel perturbations q supported H with Wq=0 dimension = number of K-cosets disjoint from B^n; p+-eps q remain feasible nonneg for small eps.'},
 'known_n4_n5_values':{'products_only_found':{'H x p1 n4':{'R2':0.3452142372963108,'Rphi':0.48044759514999275},'H x p2 n5':{'R2':0.39271995715691704,'Rphi':0.5841760138994612},'p1^4 R2':4*0.2049999,'p1^5 R2':5*0.2049999,'note':'no full vertex/nonlinear minima n4/n5 located in prior phases; open'}},
 'random_objective':{'generic_vertices':'random generic c selects nondegenerate vertex support rank5^n=625(n4)/3125(n5), not 343/2401 crystal support; crystals nonvertices so never unique linear optimum; random objectives explore generic vertices likely larger D/R2/Rphi; w2/w4 sample.',
   'normal_cone':'no crystal normal cone; nonvertex lies on face/segment between feasible points; linear objective can select endpoints not uniform crystal unless face collapsed.'},
 'mixtures':'P4/P5 convex; R2/Rphi nonlinear; no convexity theorem; n9 mixtures interior humps; crystals nonvertices in interior of faces; local kernel directions may improve or worsen nonlinear metrics; random objective vertex sampling and targeted perturbations needed.'}
with open(os.path.join(OUT,'01_P4P5_theory.json'),'w') as f:json.dump(out,f,indent=2)
print(json.dumps(res,indent=2)[:4000])
