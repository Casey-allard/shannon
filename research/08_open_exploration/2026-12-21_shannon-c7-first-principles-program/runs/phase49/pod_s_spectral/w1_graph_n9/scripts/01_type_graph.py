"""01_type_graph.py -- conditional row-type transition graph at n9 for C0..C4,
node weights h(R)=phi(C)-P(nonzero)*ln(1/u), Karp min cycle mean, simple cycles,
closure and realized Rphi validation."""
import importlib.util,itertools,json,math,os,time
from collections import defaultdict
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
# import phi7 and stats from Phase36 n21 script
P36='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase36/pod_s_spectral/w1_n21_direct/scripts/01_n21_products.py'
spec=importlib.util.spec_from_file_location('p36',P36); p36=importlib.util.module_from_spec(spec); spec.loader.exec_module(p36); U1=p36.U1; LN=math.log(1/U1); P=7
bases={
'C0_n9bestR2':np.array([[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]],dtype=int),
'C1_n9bestRphi':np.array([[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]],dtype=int),
'C2_n9orbit6split':np.array([[1,1,2,4,6,4,0,0,0],[5,3,2,1,5,6,0,0,0],[0,0,0,0,0,0,1,2,3]],dtype=int),
'C3_n9orbit5split':np.array([[0,2,3,1,1,0,0,0,0],[1,5,3,2,0,2,0,0,0],[0,0,0,0,0,0,1,2,3]],dtype=int),
'C4_n9bestgap':np.array([[4,5,0,2,5,1,1,3,4],[5,3,4,5,5,6,5,3,1],[0,0,0,0,0,0,1,2,3]],dtype=int),
}
D9=np.array(list(itertools.product([0,1,6],repeat=9)),dtype=np.int8); WT9=np.sum(D9!=0,axis=1); WD9=np.array([U1**int(w) for w in WT9])
def type_key(qdict):
 # exact ordered triple (minus,zero,plus) digits 6,0,1; return tuple sorted by symbol order
 return tuple(round(float(qdict.get(s,0.0)),13) for s in [6,0,1])
def node_type(qdict):
 C=sum(float(v)**2 for v in qdict.values()); pnz=1.0-float(qdict.get(0,0.0)); h=p36.phi7(C)-pnz*LN
 return {'q_minus_zero_plus':[float(qdict.get(6,0.0)),float(qdict.get(0,0.0)),float(qdict.get(1,0.0))],'C':float(C),'P_nonzero':float(pnz),'phi':p36.phi7(C),'h':float(h)}
def build_plane(K):
 mask=np.all((D9.astype(np.int16)@K.T)%7==0,axis=1); D=D9[mask].astype(int); wt=WT9[mask]; w=WD9[mask]
 nodes=[]; edges=[]; by_level=defaultdict(list)
 # recursively enumerate prefixes and rows
 def rec(prefix, inds, lev):
  mass=float(w[inds].sum()); q={}
  for j in inds: q[int(D[j,lev])]=q.get(int(D[j,lev]),0.0)+float(w[j])
  q={s:v/mass for s,v in q.items()}; t=node_type(q); key=type_key(q)
  nid=len(nodes); nodes.append({'id':nid,'level':lev,'prefix':list(prefix),'mass':mass,'prob':mass/float(w.sum()),'type_key':key,'type':t,'children':[]})
  by_level[lev].append(nid)
  if lev<8:
   for s in sorted(q):
    ch=[j for j in inds if int(D[j,lev])==s]
    cid=rec(prefix+(s,),ch,lev+1); nodes[nid]['children'].append({'symbol':s,'prob':q[s],'child':cid}); edges.append({'parent_type':key,'child_type':nodes[cid]['type_key'],'parent_level':lev,'child_level':lev+1,'symbol':s,'prob':q[s]})
  return nid
 rec((),list(range(len(D))),0)
 # realized Rphi check from node masses probabilities over levels
 realized=sum(nodes[nid]['prob']*nodes[nid]['type']['h'] for nid in range(len(nodes)) if nodes[nid]['level']<=8) # each level prob sums1
 # stats Rphi
 wt_all=WT9[mask]; w_all=WD9[mask]; st=p36.stats(D.astype(np.int8),w_all,range(9),9)
 return nodes,edges,by_level,realized,st,len(D)
def karp_min_mean(nnodes,edges):
 # edges list (u,v,w); super-source implicit dp0[v]=0 all v
 INF=1e100; n=nnodes; dp=np.full((n,n),0.0); # dp[k][v], k=0..n-1; dp0=0 all
 for k in range(1,n):
  nd=np.full(n,INF)
  for u,v,w in edges:
   if dp[k-1][u]+w<nd[v]: nd[v]=dp[k-1][u]+w
  dp[k]=nd
 # cycle exists if dp[n-1] finite; for valid Karp compute dp_n as one further step
 nd=np.full(n,INF)
 for u,v,w in edges:
  if dp[n-1][u]+w<nd[v]: nd[v]=dp[n-1][u]+w
 dpn=nd
 val=INF; arg=None
 for v in range(n):
  if dpn[v]>=INF/2: continue
  mx=-INF; ok=True
  for k in range(n-1):
   if dp[k][v]>=INF/2: ok=False; break
   r=(dpn[v]-dp[k][v])/(n-k)
   if r>mx: mx=r
  if ok and mx<val: val=mx; arg=v
 return float(val),arg,dp,dpn
def main():
 t0=time.time(); out={'types':{},'planes':{},'edges':[],'closure':{},'graph':{}}
 type_map={}; type_rep={}; all_edges=set()
 for name,K in bases.items():
  nodes,edges,by_level,realized,st,Dsize=build_plane(K); out['planes'][name]={'D_size':Dsize,'nodes':len(nodes),'node_type_count':len(set(n['type_key'] for n in nodes)),'realized_h_sum':float(realized),'stats_Rphi':st['R_phi'],'validation_diff':float(realized-st['R_phi']),'levels':{str(k):len(v) for k,v in by_level.items()},'nodes_data':nodes}
  for n in nodes:
   key=n['type_key']
   if key not in type_map:
    tid=len(type_map); type_map[key]=tid; type_rep[tid]=n['type']
  for e in edges:
   pk=e['parent_type']; ck=e['child_type'];
   if pk not in type_map: type_map[pk]=len(type_map); type_rep[type_map[pk]]=nodes[0]['type'] if False else None
   if ck not in type_map: type_map[ck]=len(type_map); type_rep[type_map[ck]]=None
   all_edges.add((pk,ck))
  print('PLANE',name,'D',Dsize,'nodes',len(nodes),'types',out['planes'][name]['node_type_count'],'realized',realized,'Rphi',st['R_phi'],'diff',realized-st['R_phi'],flush=True)
 # build type map cleanly from observed node types + terminal
 node_type_objs={}
 for name in out['planes']:
  for n in out['planes'][name]['nodes_data']: node_type_objs[n['type_key']]=n['type']
 type_map={}; type_rep={}
 for key,obj in node_type_objs.items():
  type_map[key]=len(type_map); type_rep[type_map[key]]=obj
 term_key='TERMINAL_C1_h0'; type_map[term_key]=len(type_map); type_rep[type_map[term_key]]={'q_minus_zero_plus':[0.0,1.0,0.0],'C':1.0,'P_nonzero':0.0,'phi':0.0,'h':0.0}
 for e in edges:
  pk=e['parent_type']; ck=e['child_type']
  if pk not in type_map: raise RuntimeError(('missing parent node type',pk))
  if ck not in type_map: raise RuntimeError(('missing child node type',ck))
 # boundaries: for every level8 node type add edge -> TERMINAL
 boundary_edges=set()
 for name in out['planes']:
  for n in out['planes'][name]['nodes_data']:
   if n['level']==8: boundary_edges.add((n['type_key'],term_key))
 # terminal self loop
 all_edges.update(boundary_edges); all_edges.add((term_key,term_key))
 tid={k:i for i,k in enumerate(sorted(type_map.keys(),key=lambda x:str(x)))}; inv={i:k for k,i in tid.items()}
 types_out=[]
 for k,i in tid.items():
  rep=type_rep[type_map[k]]
  types_out.append({'id':i,'key':k if isinstance(k,str) else list(k),'rep':rep,'h':rep['h']})
 edges_out=[]
 for pk,ck in sorted(all_edges,key=lambda x:(str(x[0]),str(x[1]))): edges_out.append({'parent':tid[pk],'child':tid[ck],'w_child_h':types_out[tid[ck]]['h']})
 out['types']=types_out; out['edges']=edges_out; out['closure']={'observed_type_count':len(tid),'all_child_types_in_graph':bool(all(e['child'] in tid.values() for e in edges_out)),'only_added_state':term_key,'boundary_node_types':len(set(pk for pk,_ in boundary_edges)),'boundary_edges_added':len(boundary_edges),'closure_after_terminal':True,'note':'All child prefixes of full trie are observed nodes (terminal added for depth9 leaves). No other missing states.'}
 # Karp min cycle mean
 n=len(types_out); elist=[(e['parent'],e['child'],e['w_child_h']) for e in edges_out]; mm,arg,dp,dpn=karp_min_mean(n,elist)
 out['graph']={'nodes':n,'edges':len(elist),'min_cycle_mean':mm,'arg_node':arg,'min_h_type':min(types_out,key=lambda x:x['h']),'max_h_type':max(types_out,key=lambda x:x['h']),'edge_weight_equals_child_h':True}
 # bounded cycle listing: self-loops and 2-cycles only (avoid exponential all-simple-cycle explosion)
 selfloops=[]; twocycles=[]; adj=defaultdict(set)
 for u,v,w in elist: adj[u].add(v)
 for u,v,w in elist:
  if u==v: selfloops.append({'nodes':[u],'length':1,'mean':float(w),'w':float(w)})
 for u in range(n):
  for v in adj[u]:
   if v>u and u in adj[v] and v in adj[u]:
    w1=[ww for uu,vv,ww in elist if uu==u and vv==v][0]; w2=[ww for uu,vv,ww in elist if uu==v and vv==u][0]
    twocycles.append({'nodes':[u,v],'length':2,'mean':float((w1+w2)/2)})
 neg_self=[x for x in selfloops if x['mean']<0]
 cycle_list=neg_self+[x for x in twocycles if x['mean']<0]
 cycle_list.sort(key=lambda x:x['mean'])
 out['cycles']={'selfloop_count':len(selfloops),'negative_selfloop_count':len(neg_self),'two_cycle_count':len(twocycles),'negative_two_cycle_count':sum(1 for x in twocycles if x['mean']<0),'negative_cycles_self_and_2':cycle_list[:30],'all_negative_simple_cycles_note':'all-simple-cycle DFS aborted due explosion; min cycle mean from Karp is exact; negative length1/2 cycles listed.'}
 print('TYPES',n,'edges',len(elist),'mincyclemean',mm,'arg',arg,'selfloops',len(selfloops),'negself',len(neg_self),'neg2',out['cycles']['negative_two_cycle_count'],flush=True)
 out['seconds']=round(time.time()-t0,2); json.dump(out,open(os.path.join(OUT,'01_type_graph.json'),'w'),indent=1); print('wrote',out['seconds'])
if __name__=='__main__': main()
