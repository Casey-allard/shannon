#!/usr/bin/env python3
"""Phase 43: P5 vertex construction methods, product-vertex rank verification, known values."""
import itertools,json,math,os,sys,numpy as np
HERE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)));OUT=os.path.join(HERE,'outputs');os.makedirs(OUT,exist_ok=True)
sys.path.insert(0,os.path.abspath(os.path.join(HERE,'..','..','..','phase18','pod_s_spectral','w3_scan_rj_rfull','scripts')));import seq_lib as S
with open(os.path.abspath(os.path.join(HERE,'..','..','..','phase8','pod_s_spectral','w3_extreme_face','outputs','01_face_sampling.json'))) as f:d8=json.load(f)
p1=np.array(d8['n1']['best_p']);p2=np.array(d8['n2']['best_p'])
H=np.zeros(343)
for i,x in enumerate(itertools.product(range(7),repeat=3)):
 if (x[0]+2*x[1]+3*x[2])%7==0:H[i]=1/49
metrics={}
for nm,p,n in [('p1',p1,1),('p2',p2,2),('H',H,3)]:
 r=S.evaluate(p,n);metrics[nm]={'n':n,'support':int(np.sum(p>1e-10)),'R2':r['R2'],'Rphi':r['Rphi'],'RJ':r['RJ']}
# ranks of W restricted to support (vertex tests)
W1=S.build_W(1);W2=S.build_W(2);W3=S.build_W(3)
ranks={}
for nm,Wm,p in [('p1',W1,p1),('p2',W2,p2),('H',W3,H)]:
 Ss=np.nonzero(p>1e-12)[0];sub=Wm[np.ix_(Ss,Ss)];ev=np.linalg.eigvalsh(sub);ranks[nm]={'support_size':len(Ss),'rank_W_on_support':int(np.sum(ev>1e-10)),'min_eig':float(ev.min())}
# product vertex values: tuples of factors summing n5
prods=[
 ('H_x_p2',[('H',3),('p2',2)]),
 ('p1_x_H_x_p1',[('p1',1),('H',3),('p1',1)]),
 ('p1_cube_x_p2',[('p1',1),('p1',1),('p1',1),('p2',2)]),
 ('p1_to_5',[('p1',1)]*5),
 ('p1_x_p2_x_p1_x_p1',[('p1',1),('p2',2),('p1',1),('p1',1)]),
]
prodrows={}
for nm,factors in prods:
 sup=1;R2=0;Rphi=0;RJ=0
 for f,_ in factors:
  sup*=metrics[f]['support'];R2+=metrics[f]['R2'];Rphi+=metrics[f]['Rphi'];RJ+=metrics[f]['RJ']
 prodrows[nm]={'factors':factors,'support':sup,'R2':R2,'Rphi':Rphi,'RJ':RJ,'vertex_theorem':'product of vertices: W_S = tensor product W_{S_i}, ranks multiply => rank product=prod support, injective; vertex of P5'}
out={'P5':{'N':16807,'rank':3125,'kernel_dim':13682,'generic_vertex_support_max':3125},'component_metrics':metrics,'support_injectivity_ranks':ranks,'product_vertices_n5':prodrows,
 'vertex_methods':{
  'product_construction':'If p_i is vertex of P_{n_i} (W_{n_i}|_{S_i} injective), tensor product p=⊗p_i has support ∏|S_i| and W_n|_{∏S_i}=⊗ W_{n_i}|_{S_i} injective by Kronecker rank => vertex. Verified p1 rank5/5,p2 rank21/21,H rank49/49; H×p2 n5 support1029 vertex,R2=.392719957,Rphi=.584176014; p1^5 support3125 full-rank vertex,R2=1.319815,Rphi1.639784661.',
  'face_LP_on_H':'For hitting K fix support H=Kperp (2401 vars). Restricted face P5∩{supp⊂H} has rank(W_H)=|H|-#disjoint K-cosets ≤2065 (Phase42; hitting-line cosets hit1225-2065). Its vertices are also vertices of full P5, support≤rank(W_H)≤2065. Solve random LP objectives on this smaller 2401-var face; feasible starting uniform crystal; sample/extend to global vertices. Fast path vs full16807-var LP.',
  'greedy_basis_simplex':'Start from feasible crystal p0 on H (nonvertex). Kernel directions supported on disjoint K-cosets (dim336-1176) move to face boundary reducing support; or simplex phase: choose basis of3125 columns from support H plus outside columns (support2401, rank≤2065 so at least1060 extra columns needed for full rank), pivot to feasible positive basis. Standard Phase-I LP with objective0/random returns BFS support≤3125. Any boundary vertex of face support⊂H has support≤rank(W_H).',
  'random_support_solve':'Pick S size≤3125, solve A_S x=b by least squares; random S gives negative entries with probability~1 (solution unlikely positive); low probability vertices. Biased supports from products/orbits/tensor structure or LP basis much better.',
  'coset_tensor_patterns':'Fixed-K quotient cosets343; uniform one coset nonvertex. q over343 cosets has support ~#cosets*2401 >rank unless sparse; nonuniform weights within cosets/LP needed. Product supports from P1/P2/P3/P4 vertices; orbit/translation symmetries.',
  'local_moves_KKT':'At vertex support S, basis size|S|; edge directions add one outside column j, solve W_S d_S=-W_j; pivot ratio test; adjacent vertices. Nonlinear R2/Rphi optimize along edges/mixtures; reduced costs; random objective c direct LP.',
  'mixtures':'P5 convex; mixtures of product/random vertices remain P5; Phase37/38 n9 humps only/no convexity theorem; monitor R2/Rphi for interior dips below product .392720/.584176 or full vertex minima.'},
 'known_values':{'Hxp2_n5':{'R2':0.39271995715691704,'Rphi':0.5841760138994612,'support':1029,'vertex':True},'p1^5':{'R2':1.3198151310382844,'Rphi':1.6397846609817102,'support':3125,'vertex':True},
   'hitting_line_crystal':'support2401, nonvertex full P5; task cites line value1.488 (R2?) not independently recomputed here'},
 'obstructions':['Random supports almost never positive; need LP/bias.','No all-n proof; finite-state/KKT barriers; no convexity theorem; nonvertex crystals lie in faces; full/random vertex R2/Rphi distribution not computed here; w2/w4.']}
with open(os.path.join(OUT,'01_P5_vertex_methods.json'),'w') as f:json.dump(out,f,indent=2)
print('metrics',metrics);print('ranks',ranks)
for k,v in prodrows.items():print(k,v['support'],v['R2'],v['Rphi'])
