#!/usr/bin/env python3
"""Compile exact ceilings/constructions for d=10 split partitions (round-2)."""
import json, os
W=os.path.dirname(os.path.abspath(__file__))
with open(W+"/factor_private_stats.json") as f: stats=json.load(f)
with open(W+"/gadget_profiles_full_t.json") as f: profs=json.load(f)
with open(W+"/partition_ceilings_report.json") as f: pceil=json.load(f)
with open(W+"/split_witnesses_report.json") as f: sw=json.load(f)
def gao(p,q):
    a,t,s,o,h,v=p; A,T,S,O,H,V=q
    return (a-t)*(A-T)+t*S+s*T
# profile dictionary used
P={k:tuple(v["profile"]) for k,v in profs.items()}
P["d4_round1_best_t2"]=(108,2,108,102,2,4)
P["d5_canonical_t8"]=(367,8,367,322,26,19)
# actual translated-auxiliary Gao products for named splits
actual={
 "4+6":gao(P["d4_round1_best_t2"],P["d6"]),
 "4+6_alt_d4_full6":gao(P["d4"],P["d6"]),
 "3+7":gao(P["d3"],P["d7"]),
 "2+8":gao(P["d2"],P["d8"]),
 "1+9":gao(P["d1"],P["d9"]),
 "4+4_Gao":gao(P["d4_round1_best_t2"],P["d4_round1_best_t2"]),
 "3+4_Gao":gao(P["d3"],P["d4_round1_best_t2"]),
 "5+5_canonical_reference":gao(P["d5_canonical_t8"],P["d5_canonical_t8"]),
}
# ceilings using exact t upper bounds T
T={1:2,2:4,3:4,4:6,5:8,6:234,7:1257,8:1866,9:2825}
M={1:3,2:10,3:33,4:108,5:367,6:1120,7:3686,8:12143,9:39652}
ceil_binary={}
for a in range(1,6):
    b=10-a
    ceil_binary[f"{a}+{b}"]={"M_a":M[a],"M_b":M[b],"t_a_upper":T[a],"t_b_upper":T[b],
                              "pure_product":M[a]*M[b],"conditional_Gao_ceiling":M[a]*M[b]+T[a]*T[b]}
# d9 variants ceiling
d9var={}
for nm,rec in [("d9_Gao39652",stats["factors"]["d9"]),("d9_seed39644",stats["factors"]["d9_seed39644"]),("d9_product39636",stats["factors"]["d9_product39636"])]:
    d9var[nm]={"M9":rec["M"],"t9_upper":rec["tmax_transversal"],"pure_product_with_d1":3*rec["M"],
               "conditional_Gao_ceiling":3*rec["M"]+2*rec["tmax_transversal"]}
# table for all partitions
rows=pceil["rows"]
ex=[r for r in rows if r["parts"]!=[5,5]]
not55=[r for r in ex if all(a!=5 for c in r["coarsenings"] for a in c["split"])]
can55=[r for r in ex if r not in not55]
summary={
 "factor_t_bounds":T,"factor_sizes":M,
 "factor_private_stats":{k:{"M":v["M"],"private_pairs":v["private_count"],"centers":v["n_centers"],
      "tmax":v["tmax_transversal"],"status":v["tmax_milp_status"],"edges_GQ":v["n_edges_GQ"]} for k,v in stats["factors"].items()},
 "gadget_profiles":{"full_t":P,"note":"d4_round1_best_t2 is the round-1 translation-best gadget (t=2,s=108); full-t d4 profile has t=6,s=102. d5_canonical_t8 is canonical PS gadget."},
 "actual_constructed_Gao_sizes":actual,
 "binary_conditional_ceilings":ceil_binary,
 "d9_plus_d1_variants":d9var,
 "partition_totals":{"excluded_5_5_reference":{"pure":367*367,"constructed_best":134753,
      "conditional_ceiling_using_canonical_t8":367*367+8*8},
   "max_pure_product_excluding_5_5":max(r["pure_product"] for r in ex),
   "max_pure_product_row":max(ex,key=lambda r:r["pure_product"])["parts"],
   "n_partitions_excluding_5_5":len(ex),
   "n_not_coarsenable_to_5_5":len(not55),
   "max_ceiling_not_coarsenable_to_5_5":max(r["max_coarsened_ceiling"] for r in not55),
   "partitions_coarsenable_to_5_5":[r["parts"] for r in can55],
   "max_ceiling_all_excluding_5_5":max(r["max_coarsened_ceiling"] for r in ex),
   "target":135093,"best_verified_d10":134753,
   "none_exceeds_best_134753":all(r["max_coarsened_ceiling"]<=134753 for r in ex),
   "none_reaches_target_135093":all(r["max_coarsened_ceiling"]<135093 for r in ex)},
 "split_witnesses":sw
}
with open(W+"/split_summary.json","w") as f: json.dump(summary,f,indent=1)
print(json.dumps({"actual":actual,"binary_ceilings":ceil_binary,"d9var":d9var,
                  "totals":summary["partition_totals"]},indent=1))
# markdown named table
named=[([6,4],"4+6"),([7,3],"3+7"),([8,2],"2+8"),([9,1],"1+9"),([4,4,2],"4+4+2"),([4,3,3],"3+3+4")]
print("\nNamed split table:")
for parts,key in named:
    row=next(r for r in rows if r["parts"]==parts)
    print(parts,"pure",row["pure_product"],"ceiling",row["max_coarsened_ceiling"],"max_at",row["max_coarsening_splits"])
