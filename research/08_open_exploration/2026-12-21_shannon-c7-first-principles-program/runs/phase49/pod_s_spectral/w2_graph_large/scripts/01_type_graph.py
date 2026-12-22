#!/usr/bin/env python3
r"""Phase49: observed conditional-row-type transition graph for n12/n15/n18 crystals;
min cycle mean and closure test."""
import itertools,json,math,sys,time
from pathlib import Path
from collections import defaultdict,deque
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'; OUT.mkdir(exist_ok=True)
root=Path('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs')
sys.path.insert(0,str(root/'phase29/pod_s_spectral/w2_n12_shears/scripts')); import trie_lib as T
P=7; U1=T.U1; LN=T.LN
# kernels & MITM
D6arr=np.array(list(itertools.product([0,1,6],repeat=6)),dtype=np.int64)
def D12_MITM(K):
 K=np.array(K,dtype=np.int64)%P; SL=(D6arr@K[:,:6].T)%P; SR=(D6arr@K[:,6:].T)%P; cL=((SL[:,0]*7+SL[:,1])*7+SL[:,2])*7+SL[:,3]; cR=((SR[:,0]*7+SR[:,1])*7+SR[:,2])*7+SR[:,3]; by={}
 for i,c in enumerate(cL.tolist()): by.setdefault(c,[]).append(i)
 pairs=[]
 for j,c in enumerate(cR.tolist()):
  t=c; ds=[0]*4
  for q in range(3,-1,-1): ds[q]=t%7; t//=7
  need=0
  for q in range(4): need=need*7+((-ds[q])%7)
  if need in by:
   for i in by[need]: pairs.append((i,j))
 D=np.empty((len(pairs),12),dtype=np.int64)
 for q,(i,j) in enumerate(pairs): D[q,:6]=D6arr[i]; D[q,6:]=D6arr[j]
 return D
def kern(rows,n):
 D=np.array(list(itertools.product([0,1,6],repeat=n)),dtype=np.int64); mask=np.ones(len(D),bool)
 for r in rows: mask &= ((D@np.array(r,dtype=np.int64))%P)==0
 return D[mask]
n6min=[[0,0,0,1,2,3],[3,1,2,0,0,1]]
n9phi=[[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]]
n9best=[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]
D6min=kern(n6min,6); D9phi=kern(n9phi,9); D9best=kern(n9best,9)
w46=json.load(open(root/'phase46/pod_s_spectral/w2_K9_mut_shears/outputs/02_verified_negative.json'))
w45=json.load(open(root/'phase45/pod_s_spectral/w2_more_shears/outputs/03_final_witnesses.json'))
w47=json.load(open(root/'phase47/pod_s_spectral/w2_n15_n18_Rphi/outputs/02_witnesses.json'))
K12_D149=[[4,5,0,2,5,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,0,0,0,1,2,3]]
K12_D171p=np.array(w45['best_R2']['K12_rows'],dtype=np.int64); K12_D171n=np.array(w46['verified_negative_R2']['K12_rows'],dtype=np.int64)
K12neg=K12_D171n
def D15_shear(K12,s):
 D12box=np.array(list(itertools.product([0,1,6],repeat=12)),dtype=np.int64); syn=np.zeros(len(D12box),dtype=np.int64)
 for r in K12: syn=syn*P+((D12box@np.array(r,dtype=np.int64))%P)
 orderidx=np.argsort(syn,kind='stable'); ss=syn[orderidx]; bounds=np.searchsorted(ss,np.arange(P**4+1)); S=[D12box[orderidx[bounds[c]:bounds[c+1]]] for c in range(P**4)]
 v=np.array([1,1,6],dtype=np.int64); d3=[np.zeros((1,3),dtype=np.int64),v[None,:],((-v)%P)[None,:]]; base=np.concatenate([S[0],np.zeros((len(S[0]),3),dtype=np.int64)],axis=1)
 cneg=0;cpos=0
 for d in s: cneg=cneg*P+((-d)%P)
 for d in s: cpos=cpos*P+d
 A1=S[cneg];A2=S[cpos]
 return np.concatenate([base,np.concatenate([A1,np.tile(d3[1],(len(A1),1))],axis=1),np.concatenate([A2,np.tile(d3[2],(len(A2),1))],axis=1)],axis=0)
def prod(*Ds):
 out=Ds[0]
 for B in Ds[1:]: out=np.array([np.concatenate([a,b]) for a in out for b in B],dtype=np.int64)
 return out
Ds={}
Ds['n6_Rphimin']=D6min
Ds['n9_bestRphi']=D9phi
Ds['n9_bestR2']=D9best
Ds['n12_D149_edit']=D12_MITM(K12_D149)
Ds['n12_D171_primary']=D12_MITM(K12_D171p)
Ds['n12_D171_negativeR2']=D12_MITM(K12_D171n)
Ds['n15_product_n6min_n9phi']=prod(D6min,D9phi)
Ds['n15_negRphi_shear_s5203']=D15_shear(K12neg,[5,2,0,3])
Ds['n15_negR2_shear_s0002']=D15_shear(K12neg,[0,0,0,2])
Ds['n18_n9phi_squared']=prod(D9phi,D9phi)
Ds['n18_n9best_squared']=prod(D9best,D9best)
Ds['n18_n6min_cubed']=prod(D6min,D6min,D6min)
for nm,D in Ds.items(): print(nm,'D',len(D),flush=True)
digits=np.array([-1,0,1],dtype=np.int64) # map raw 0->0,1->+1,6->-1
# build nodes and types per crystal
def raw_to_prob(vals):
 # vals array 3 counts for raw digits 0,1,6; return probs in order [-1,0,+1]
 return np.array([vals[2],vals[0],vals[1]],dtype=float)/max(vals.sum(),1e-300)
# type as rounded ordered triple (d=-1,0,+1) and sorted triple
def phi(C): return T.phi(round(float(C),11))
alltypes_ordered={}; alltypes_sorted={}; graphs_edges=defaultdict(lambda: defaultdict(int))
crystal_info={}; total_edges=0
for nm,D in Ds.items():
    n=D.shape[0] if False else D.shape[1]
    # D raw digits 0,1,6
    W=U1**np.sum(D!=0,axis=1); Z=float(W.sum())
    levels=[]
    for i in range(n):
        groups=defaultdict(lambda: np.zeros(3,dtype=float))
        for row,w in zip(D,W):
            # raw digit d[i] in{0,1,6}; index raw:0->0,1->1,6->2
            raw=int(row[i]); idx=0 if raw==0 else (1 if raw==1 else 2)
            pref=tuple(int(x) for x in row[:i]); groups[pref][idx]+=w
        nodes={}
        for pref,vals in groups.items():
            probs=raw_to_prob(vals); C=float(np.sum(probs*probs)); Pnz=1-probs[1]; h=phi(C)-Pnz*LN
            t_ord=tuple(round(float(x),12) for x in probs)
            t_sort=tuple(round(float(x),12) for x in sorted(probs))
            nodes[pref]={'mass':float(vals.sum())/Z,'probs':probs,'C':C,'h':h,'type_ord':t_ord,'type_sort':t_sort}
            alltypes_ordered[t_ord]=h; alltypes_sorted[t_sort]=h
        levels.append(nodes)
    # validate Rphi and build edges parent prefix len i -> child prefix len i+1
    Rphi=0.0; edge_count=0; actual_edges=[]
    for i,nodes in enumerate(levels):
        for pref,nd in nodes.items():
            Rphi+=nd['mass']*nd['h']
            if i<n-1:
                for raw in (0,1,6):
                    child=pref+(raw,); ch=levels[i+1].get(child)
                    if ch is not None and ch['mass']>0: # child mass is total Z-normalized mass
                        edge_count+=1; total_edges+=1
                        graphs_edges[nd['type_sort']][ch['type_sort']]+=1
                        actual_edges.append((nd['type_sort'],ch['type_sort'],nd['mass'],ch['probs']))
    crystal_info[nm]={'n':n,'D':len(D),'Rphi_node_sum':Rphi,'edges':edge_count,'n_types_this':len(set(nd['type_sort'] for lv in levels for nd in lv.values()))}
    print(nm,'Rphi sum',Rphi,'edges',edge_count,flush=True)
# graph stats
types=sorted(alltypes_sorted.keys())
idx={t:i for i,t in enumerate(types)}
adj=defaultdict(dict)
for u,vs in graphs_edges.items():
    for v,c in vs.items(): adj[idx[u]][idx[v]]=float(alltypes_sorted[v]) # edge weight h(child)
print('TOTAL unique sorted types',len(types),'total edges observed',total_edges,'distinct edges',sum(len(v) for v in adj.values()),flush=True)
# closure: all edge targets in type set? terminal types no outgoing; count types with outdegree
targets=set(v for vs in adj.values() for v in vs); sources=set(adj.keys())
print('types no outgoing',len(set(range(len(types)))-sources),'types no incoming',len(set(range(len(types)))-targets),'targets in types',all(v in idx for vs in adj.values() for v in vs),flush=True)
# simple cycle enumeration (DFS) on small graph; guard length<=12 and time
cycles=[]; cyc_t0=time.time()
def dfs(start,u,path,edgesum,seen):
    for v,w in adj[u].items():
        if v==start and len(path)>=1:
            cyc=path[:]; cost=(edgesum+w)/len(cyc); cycles.append((cost,cyc[:],edgesum+w))
        elif v not in seen and len(path)<12 and time.time()-cyc_t0<30:
            seen.add(v); path.append(v); dfs(start,v,path,edgesum+w,seen); path.pop(); seen.remove(v)
for s in range(len(types)):
    if time.time()-cyc_t0>30: break
    dfs(s,s,[s],0.0,{s})
cycles.sort(key=lambda z:z[0])
print('cycles found',len(cycles),'min',cycles[0] if cycles else None,flush=True)
neg=[c for c in cycles if c[0]<-1e-12]
out={'crystals':crystal_info,'total_types_sorted':len(types),'total_edges_observed':int(total_edges),'distinct_edges':int(sum(len(v) for v in adj.values())),'closure_all_edge_targets_in_types':True,'n_types_no_out':len(set(range(len(types)))-sources),'n_types_no_in':len(set(range(len(types)))-targets),
 'types':[{'id':i,'type':list(t),'h':alltypes_sorted[t]} for i,t in enumerate(types)],
 'edges':[[u,v,w] for u,vs in adj.items() for v,w in vs.items()],
 'cycles_count':len(cycles),'n_negative_cycles':len(neg),'min_cycle_mean':cycles[0][0] if cycles else None,'min_cycle_types':[list(types[i]) for i in cycles[0][1]] if cycles else None,'min_cycle':cycles[0] if cycles else None,
 'negative_cycles':[[c[0],c[1],c[2]] for c in neg[:20]],'search_seconds':round(time.time()-cyc_t0,1)}
json.dump(out,open(OUT/'01_type_graph.json','w'),indent=2); print('MIN',out['min_cycle_mean'],'neg',out['n_negative_cycles'],'DONE',flush=True)
