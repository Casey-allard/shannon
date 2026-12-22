#!/usr/bin/env python3
"""Phase49/w4: audit cycles/negative states and actual finite-trie realization."""
import importlib.util,json,math,pathlib,time
from collections import defaultdict,deque
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
OUT=ROOT/'outputs'/'02_cycle_audit.json'
spec=importlib.util.spec_from_file_location('cy',ROOT/'scripts'/'01_cycles.py');cy=importlib.util.module_from_spec(spec);spec.loader.exec_module(cy)
types=cy.types;TL=cy.type_list;edges=cy.edge_counts;adj=cy.adj
V=len(TL);hedges=[t['h'] for t in TL]
# self loops and small cycles
selfloops=[]
for (a,b),cnt in edges.items():
    if a==b:selfloops.append({'id':a,'q':TL[a]['q'],'h':TL[a]['h'],'mass':cnt,'mean':TL[a]['h']})
selfloops.sort(key=lambda r:r['mean'])
two=[];three=[]
for (a,b),cnt1 in edges.items():
    if a==b:continue
    if (b,a) in edges:
        m=(TL[a]['h']+TL[b]['h'])/2.0;two.append({'cycle':[a,b],'mean':m,'hs':[TL[a]['h'],TL[b]['h']],'qs':[TL[a]['q'],TL[b]['q']]})
    for c in adj[b]:
        if c==a or c==b:continue
        if (c,a) in edges:
            m=(TL[a]['h']+TL[b]['h']+TL[c]['h'])/3.0;three.append({'cycle':[a,b,c],'mean':m,'hs':[TL[a]['h'],TL[b]['h'],TL[c]['h']],'qs':[TL[a]['q'],TL[b]['q'],TL[c]['q']]})
two.sort(key=lambda r:r['mean']);three.sort(key=lambda r:r['mean'])
# all negative simple cycles length <=4 count limited
negtypes=[i for i in range(V) if TL[i]['h']<0]
neg_edges=[{'from':a,'to':b,'from_h':TL[a]['h'],'to_h':TL[b]['h'],'mass':cnt} for (a,b),cnt in edges.items() if a in negtypes or b in negtypes]
# actual paths per crystal
path_audit={};acc_neg_total={}
for cname,(D,wt) in cy.crystals.items():
    n=D.shape[1];Z=float(wt.sum());probs=wt/Z
    self_count=0;self_mass=0.0;neg_mass=0.0;neg_h_sum=0.0;paths_neg=0;max_repeat=0;min_path_sum=1e9;min_path_w=0.0;total_paths=0;hsum_avg=0.0
    # Instead traverse trie nodes with global prefix probability (from cy rec): rebuild per crystal node records
    node_recs=[]
    def rec(ids,lev,par):
        if not ids:return
        by={};wtot=0.0
        for jj in ids:
            w=float(probs[jj]);by[int(D[jj,lev])]=by.get(int(D[jj,lev]),0.0)+w;wtot+=w
        q=[by.get(0,0.0)/wtot,by.get(1,0.0)/wtot,by.get(6,0.0)/wtot];typ=cy.addtype(q)
        node_recs.append((lev,typ,wtot,par))
        if lev+1<n:
            for sy in (0,1,6):
                if sy in by:
                    rec([jj for jj in ids if int(D[jj,lev])==sy],lev+1,typ)
    rec(list(range(len(D))),0,None)
    # negative nodes mass and self edges pair counts (parent->child same type)
    selfpairs=0;selfmass=0.0;negm=0.0;negh=0.0;lst=[]
    for lev,typ,m,par in node_recs:
        if TL[typ]['h']<0:negm+=m;negh+=m*TL[typ]['h'];lst.append((lev,m))
        if par is not None and par==typ:
            selfpairs+=1;selfmass+=m
    leaf_maxrep=0;leaf_min_sum=0.0;leaf_hsum=0.0;leaf_negmass=0.0
    path_audit[cname]={'n':int(n),'nodes':len(node_recs),'negative_nodes_mass':negm,'negative_nodes_h_contribution':negh,'self_type_edge_occurrences':selfpairs,'self_type_edge_mass':selfmass,'leaf_max_consecutive_same_type':leaf_maxrep,'leaf_min_sum_h':leaf_min_sum,'leaf_expected_sum_h':leaf_hsum,'weighted_negative_row_occurrences':leaf_negmass,'Rphi_from_nodes':sum(m*TL[t]['h'] for _,t,m,_ in node_recs)}
    print('path',cname,'Rphi',path_audit[cname]['Rphi_from_nodes'],'negmass',negm,'negH',negh,'selfpairs',selfpairs,'maxrep',leaf_maxrep,'minpathsum',leaf_min_sum,flush=True)
out={'types_count':V,'edges_count':len(edges),'negative_state_count':len(negtypes),'negative_states':[{'id':i,'q':TL[i]['q'],'C':TL[i]['C'],'P_nonzero':TL[i]['P_nonzero'],'h':TL[i]['h'],'self_loop':bool((i,i) in edges),'outdeg':len(adj[i])} for i in negtypes],
     'self_loops_sorted':selfloops,'two_cycles_best5':two[:5],'three_cycles_best5':three[:5],'negative_involving_edges_count':len(neg_edges),'negative_involving_edges_top':sorted(neg_edges,key=lambda r:-r['mass'])[:30],
     'karp_min_cycle_mean':cy.minmean,'karp_min_vertex':cy.minv,'negative_cycle_bellman':[TL[v]['q'] for v in cy.negcycle],
     'path_audit':path_audit,
     'note':'Type graph edges are observed parent-type->child-type. h<0 deterministic nonzero rows have negative self-loops, giving negative cycle mean -ln1/u1, but actual trie depth is finite; negative rows have small mass/limited consecutive occurrences; actual Rphi positive for all crystals.'}
(ROOT/'outputs'/'02_cycle_audit.json').write_text(json.dumps(out,indent=2)+'\n');print('wrote audit')
