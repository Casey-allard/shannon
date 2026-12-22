#!/usr/bin/env python3
import json,collections,os
root="/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase49/"
d=json.load(open(root+"pod_e_entropy/members/c7-e-w2/outputs/01_shapes.json"))
gs=d["global_shapes"]; supp=collections.Counter(v["support"] for v in gs.values())
out={"fine_pattern_count":len(gs),"fine_support_size_hist":dict(supp),"global_transition_count":d["closure"]["n_global_transitions"],"closure_observed":d["summary"]["closure_observed"],"every_transition_inside_union":d["closure"]["every_transition_inside_union"],"n_outgoing_shape_keys":len(d["closure"]["outgoing_shapes"]),"multi_outgoing_count":sum(1 for v in d["closure"]["outgoing_shapes"].values() if len(v)>1),"max_outgoing":max(len(v) for v in d["closure"]["outgoing_shapes"].values()),"fine_pattern_closure_four":len(gs)==4,"coarse_support_sizes":{"note":"fine patterns 30: support1=1,support2=6,support3=23, none>=4; coarse 4 support shapes (singleton,pair_adj, pair_gap2,triple) hold empirically, but fine probability patterns are 30 not4 and transition to multiple patterns; observed-union closure tautological, not predictive KKT/Markov closure"}}
out["Rphi_values"]=d["summary"]["Rphi_values"]; out["reconstructed"]=d["summary"]["reconstructed"]
w1=json.load(open(root+"pod_e_entropy/members/c7-e-w1/outputs/rphi_trie_extract.json")); out["w1_bases"]={}
for n in ["n6","n9","n12","n15","n18","n21"]:
 b=w1[n]["base"]; out["w1_bases"][n]={k:b.get(k) for k in ["D_size","Ea","target","R_phi","R2","R_J","R_full","HminusL"]}
w2g=json.load(open(root+"pod_s_spectral/w2_graph_large/outputs/01_type_graph.json")); out["S_w2_graph"]={k:w2g.get(k) for k in ["total_types_sorted","total_edges_observed","distinct_edges","closure_all_edge_targets_in_types","n_types_no_out","n_types_no_in","cycles_count","n_negative_cycles","min_cycle_mean","min_cycle_types"]}
w4=json.load(open(root+"pod_s_spectral/w4_independent_cycles/outputs/01_type_cycles.json")); out["S_w4_graph"]={k:w4.get(k) for k in ["types_count","edges_count","min_h","karp_min_cycle_mean","karp_argmin_vertex"]}; out["S_w4_min_cycle_note"]="self-loop type0 q=(0,0,1), h=-.5888626 abstract; actual finite trie paths/expected Rphi positive; negative mean not Rphi<=0"
out["caveats"]="Type graph merges prefix types across depths/crystals; cycles are abstract unions not depth-realizable; w2 realizability: actual Rphi positive all12 crystals, min path h sums negative but small mass; w4 negative cycle mean same abstract self-loop; no actual Rphi<=0; fine pattern closure false; only empirical coarse support closure for tested minimizers; no all-n/KKT closure proof."
print(json.dumps(out,indent=2))
