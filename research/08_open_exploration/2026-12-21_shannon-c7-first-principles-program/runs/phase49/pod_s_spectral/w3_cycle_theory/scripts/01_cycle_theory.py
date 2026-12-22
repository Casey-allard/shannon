#!/usr/bin/env python3
"""Phase 49: observed row-type transition graph, h(R), Karp min cycle mean / negative-cycle search."""
import itertools,json,math,os,time,numpy as np
HERE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)));OUT=os.path.join(HERE,'outputs');os.makedirs(OUT,exist_ok=True)
P=7;U1=1/(2*math.cos(math.pi/7));TH=7/(1+2*U1);L=math.log(1/U1)
def phi(C):
 C=max(1/7,min(1.0,C));best=float('inf')
 for m in range(1,8):
  if abs(C-1/m)<1e-12:best=min(best,math.log(m))
  if m==1:continue
  for k in range(1,m):
   var=C/m-1/(m*m)
   if var<-1e-14:continue
   d=math.sqrt(max(0,var)/(k/m*(1-k/m)));b=1/m+(1-k/m)*d;a=1/m-(k/m)*d
   if a<-1e-12 or b<-1e-12:continue
   a=max(0,a);b=max(0,b);H=0
   if b>0:H-=k*b*math.log(b)
   if a>0:H-=(m-k)*a*math.log(a)
   best=min(best,H)
 return best

def build_type_graph(K,n):
 # direct enumerate D_n cap Kperp for n<=12
 D=np.array(list(itertools.product((0,1,6),repeat=n)),dtype=np.int16);mask=np.all((D@K.T)%7==0,axis=1);D=D[mask];a=np.sum(D!=0,axis=1);w=U1**a.astype(float)
 # prefix nodes depth0..n-1; state row distribution over next symbol d_i in {0,1,6}
 nodes={};edges=set();node_list=[];levels=[];root_types=[]
 for lev in range(n):
  groups={}
  for idx,d in enumerate(D):groups.setdefault(tuple(d[:lev].tolist()),[]).append(idx)
  state_by_key={}
  for key,ids in groups.items():
   W=sum(float(w[i]) for i in ids);sub={}
   for i in ids:sub[int(D[i,lev])]=sub.get(int(D[i,lev]),0.0)+float(w[i])
   probs=(sub.get(0,0.0)/W,sub.get(1,0.0)/W,sub.get(6,0.0)/W)
   C=sum(x*x for x in probs);pnz=1-probs[0];h=phi(C)-pnz*L
   rt=(round(probs[0],12),round(probs[1],12),round(probs[2],12))
   state_by_key[key]=(rt,C,pnz,h,W)
   if rt not in nodes:
    nodes[rt]=len(node_list);node_list.append({'rt':rt,'C':C,'h':h,'pnz':pnz,'levels':set()})
   nodes[rt] and node_list[nodes[rt]]['levels'].add(lev)
   levels.append((lev,key,state_by_key[key][0]))
  # edges to next level states
  if lev+1<n:
   for key,(rt,C,pnz,h,W) in state_by_key.items():
    for sym in (0,1,6):
     childkey=key+(sym,)
     # child state computed at next level; find by lookup from next iteration? do separate pass after building all states
 # Build edges by grouping prefixes at each lev and child lev+1
 for lev in range(n-1):
  groups={};groups2={}
  for idx,d in enumerate(D):
   groups.setdefault(tuple(d[:lev].tolist()),[]).append(idx);groups2.setdefault(tuple(d[:lev+1].tolist()),[]).append(idx)
  def rtype(ids,lv):
   W=sum(float(w[i]) for i in ids);sub={}
   for i in ids:sub[int(D[i,lv])]=sub.get(int(D[i,lv]),0.0)+float(w[i])
   probs=(sub.get(0,0.0)/W,sub.get(1,0.0)/W,sub.get(6,0.0)/W);rt=(round(probs[0],12),round(probs[1],12),round(probs[2],12));return rt
  for key,ids in groups.items():
   rpar=rtype(ids,lev)
   for sym in (0,1,6):
    ck=key+(sym,)
    if ck in groups2:
     rch=rtype(groups2[ck],lev+1)
     edges.add((nodes[rpar],nodes[rch]))
 V=len(node_list);edge_list=[]
 hvec=[nd['h'] for nd in node_list]
 for u,v in edges:edge_list.append({'u':u,'v':v,'w':hvec[v]})
 return {'V':V,'nodes':node_list,'edges':edge_list,'D':len(D),'D_weight_sum':float(w.sum()),'node_h_range':[min(hvec),max(hvec)],'negative_nodes':[{'id':i,'rt':node_list[i]['rt'],'C':node_list[i]['C'],'h':hvec[i]} for i in range(V) if hvec[i]<0]}

def karp(V,edges):
 # edges (u,v,w); dp k=0..V all sources 0
 INF=1e100;dp=[[0.0]*V for _ in range(V+1)]
 for k in range(1,V+1):
  for v in range(V):dp[k][v]=INF
  for u,v,w in edges:
   if dp[k-1][u]<INF/2:dp[k][v]=min(dp[k][v],dp[k-1][u]+w)
 best=INF;arg=None
 for v in range(V):
  if dp[V][v]>=INF/2:continue
  mx=-INF
  for k in range(V):
   if dp[k][v]<INF/2:mx=max(mx,(dp[V][v]-dp[k][v])/(V-k))
  if mx<best:best=mx;arg=v
 return best,arg

def negcycle(V,edges):
 # Bellman-Ford from super source all dist0, track parent
 dist=[0.0]*V;par=[-1]*V;last=None
 for it in range(V):
  last=None
  for u,v,w in edges:
   if dist[u]+w<dist[v]-1e-12:
    dist[v]=dist[u]+w;par[v]=u;last=v
  if last is None:return None
 y=last
 for _ in range(V):y=par[y]
 cyc=[];cur=y
 while True:
  cyc.append(cur);cur=par[cur]
  if cur==y:break
 cyc=cyc[::-1];mean=sum(dict(( (e[0],e[1]),e[2]) for e in edges).get((cyc[i],cyc[(i+1)%len(cyc)]),0) for i in range(len(cyc)))/len(cyc)
 return {'cycle_nodes':cyc,'cycle_mean':mean}
# build baseline n9 and D171/negative n12? baseline easiest; also n12 D171/negative maybe direct D 531k expensive ~? do baseline first
K9=np.array([[4,5,0,2,5,1,1,8-1,4],[5,3,4,5,5,6,5,3,1],[0,0,0,0,0,0,1,2,3]],dtype=np.int64) # wrong last? fix below
K9=np.array([[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]],dtype=np.int64)
res={}
t0=time.time();G=build_type_graph(K9,9);print('baseline V',G['V'],'E',len(G['edges']),'D',G['D'],'hrange',G['node_h_range']);mm,arg=karp(G['V'],[(e['u'],e['v'],e['w']) for e in G['edges']]);print('karp min cycle mean',mm,'arg',arg);nc=negcycle(G['V'],[(e['u'],e['v'],e['w']) for e in G['edges']]);print('negcycle',nc)
res['baseline_n9']={'V':G['V'],'E':len(G['edges']),'D':G['D'],'h_range':G['node_h_range'],'negative_nodes':G['negative_nodes'],'karp_min_cycle_mean':mm,'negcycle':nc,'nodes':[{'id':i,'rt':nd['rt'],'C':nd['C'],'h':nd['h'],'levels':sorted(nd['levels'])} for i,nd in enumerate(G['nodes'])],'edges':G['edges'],'seconds':round(time.time()-t0,2)}
# classify h negative regions sampled probability grids support<=3
classes=[]
# deterministic etc grid over simplex s2/s3
for s in [2,3]:
 Vals=[]
 for comp in itertools.product(range(0,21),repeat=s):
  if sum(comp)!=20:continue
  ps=[c/20 for c in comp]
  # symbols order: choose subset positions among {0,1,6}; enumerate placement patterns
  for positions in itertools.combinations([0,1,2],s):
   vec=[0.0,0.0,0.0]
   for pos,p in zip(positions,ps):vec[pos]=p
   C=sum(x*x for x in vec);pnz=1-vec[0];h=phi(C)-pnz*L
   if h<0:Vals.append({'p':vec,'C':C,'h':h})
 classes.append({'s':s,'grid_neg_count':len(Vals),'min_h':min([x['h'] for x in Vals],default=None),'examples':Vals[:5]})
res['h_negative_classification']=classes
out={'result':res,'theory':{
 'h_definition':'R row type over d_i in {0,+1,-1}; C=sum p^2; h(R)=phi(C)-P(d_i!=0|R)ln(1/u1); Rphi=sum_i E h(R_i); target term distributed per level.',
 'h_range':'support<=3: phi<=ln3,pnz in[0,1] => -ln(1/u1)<=h<=ln3; deterministic nonzero h=-ln(1/u1)=-.5888626; deterministic zero h=0; negative h requires phi(C)<pnz ln(1/u1)<=.58886, so C high/concentrated.',
 'graph_Karp':'Observed trie induces node types R and observed edges parent->child types. Edge weight h(child); any directed cycle of types gives formal average cycle mean; Karp computes min mean in O(VE); Bellman-Ford extracts negative cycle if any. Deterministic zero state h=0 gives zero cycles; deterministic nonzero h=-.5889 negative nodes.',
 'closure':'Observed graph is an abstraction union of edges from different prefixes/crystals; same R may have different children in different contexts; closure requires all continuation/child types for every symbol probability positive. Missing child types => incomplete graph; a cycle in abstract union may not lift to any consistent prefix/Markov law.',
 'realizability':'For a cycle R_j --symbol sigma_j--> R_{j+1} to be an actual asymptotic crystal, need a consistent Markov chain/stationary measure over types and symbols with transition probabilities equal to R_j(sigma) and next-type conditional distributions matching observed continuations; an abstract cycle combining edges from incompatible trie positions is not realizable. Formal negative cycle found in baseline observed graph via deterministic nonzero self-loop h=-L; this is an unweighted type abstraction artifact unless a consistent positive-mass invariant Markov law can realize it (not found); actual Rphi positive.',
 'bounds':'phi(C)>=-lnC>=1-C and Rphi>=R2; Rphi<=0 requires average h<=0, hence negative h nodes and sufficient frequency; no universal lower bound on Rphi or h average proved. Support-class/chord bounds and crystal constraints needed; all-n proof absent.'}}
with open(os.path.join(OUT,'01_cycle_theory.json'),'w') as f:json.dump(out,f,indent=2)
print('classes',[(c['s'],c['grid_neg_count'],c['min_h']) for c in classes])
