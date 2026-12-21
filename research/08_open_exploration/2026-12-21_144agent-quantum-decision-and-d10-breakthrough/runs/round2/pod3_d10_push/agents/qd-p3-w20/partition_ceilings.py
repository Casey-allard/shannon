#!/usr/bin/env python3
"""Exact partition table and conditional heterogeneous-Gao ceilings for all
integer partitions of 10 using the verified factor seeds d=1..9.

Binary Gao ceiling for a split a+(10-a), conditional on auxiliary size
s_i <= a_i (no larger independent set than the selected factor code):
    M_Gao <= M_a*M_b + t_a*t_b
where t_i is an upper bound on the number of endpoint-disjoint private pairs
that admit independent complementary transversals.
For d=1..7 and d=9 the exact tmax equals the number of distinct private centres
(exact MILP); for d=8 we use the proven centre bound 1866 (MILP incumbent 1602;
see tmax_d8_components_report.json for any improved exact result).
For multi-part partitions, every binary-tree product/Gao construction coarsens
at its root to some split a+(10-a) where a is a subset sum of the parts; the
maximum over achievable subset sums gives a conditional ceiling over known
factor/intermediate seeds.  The 5+5 split is excluded from new constructions
but shown for reference (best verified d10=134753 = 367^2+8*8 using canonical
d5 gadgets with 8 private pairs; seed d5 has 7 pairs -> 367^2+7*7=134738).
"""
import json, os, itertools
W=os.path.dirname(os.path.abspath(__file__))
with open(W+"/factor_private_stats.json") as f: stats=json.load(f)
M={1:3,2:10,3:33,4:108,5:367,6:1120,7:3686,8:12143,9:39652}
# exact t bounds from MILP: d1..d7,d9 status0; d8 centre bound=1866
T={}
for d in range(1,10):
    key=f"d{d}"
    if d==8:
        # try component report
        T[8]=1866
        rep=W+"/tmax_d8_components_report.json"
        if os.path.exists(rep):
            with open(rep) as f: rr=json.load(f)
            if rr.get("all_components_optimal"):
                T[8]=rr["total_tmax_collected"]
    elif d==5:
        T[5]=max(stats["factors"]["d5"]["tmax_transversal"],8)  # canonical PS has 8
    else:
        rec=stats["factors"].get(key)
        if rec is None and d==9: rec=stats["factors"]["d9"]
        T[d]=rec["tmax_transversal"]
T_seed5=stats["factors"]["d5"]["tmax_transversal"]
d8_incumbent=1602
# variants for d9
d9_variants={"d9_Gao39652":{"M":39652,"t":stats["factors"]["d9"]["tmax_transversal"]},
             "d9_seed39644":{"M":39644,"t":stats["factors"]["d9_seed39644"]["tmax_transversal"]},
             "d9_product39636":{"M":39636,"t":stats["factors"]["d9_product39636"]["tmax_transversal"]}}
# all integer partitions of 10 (parts nonincreasing), excluding [10]
def partitions(n, maxpart=None):
    if maxpart is None or maxpart>n: maxpart=n
    if n==0:
        yield []
        return
    for k in range(min(n,maxpart),0,-1):
        for rest in partitions(n-k,k):
            yield [k]+rest
parts_all=list(partitions(10))
rows=[]
for parts in parts_all:
    if len(parts)==1: continue  # [10]
    prod=1
    for p in parts: prod*=M[p]
    # subset sums achievable by nonempty proper submultisets of the part list
    sums=set()
    k=len(parts)
    for mask in range(1,(1<<k)-1):
        sums.add(sum(parts[i] for i in range(k) if (mask>>i)&1))
    coarsen=[]
    for a in sorted(sums):
        b=10-a
        if a==0 or b==0: continue
        # symmetry
        ta=T[a]; tb=T[b]; ma=M[a]; mb=M[b]
        coarsen.append(dict(split=[a,b],M_a=ma,M_b=mb,t_a=ta,t_b=tb,
                            conditional_ceiling=ma*mb+ta*tb))
    maxc=max((c["conditional_ceiling"] for c in coarsen),default=None)
    maxsplit=[c["split"] for c in coarsen if c["conditional_ceiling"]==maxc]
    rows.append(dict(parts=parts,pure_product=prod,achievable_subset_sums=sorted(sums),
                     coarsenings=coarsen,max_coarsened_ceiling=maxc,max_coarsening_splits=maxsplit,
                     is_5_5=(parts==[5,5])))
with open(W+"/partition_ceilings_report.json","w") as f:
    json.dump({"factors":{"M":M,"T_upper":T,"T_seed5":T_seed5,"d8_incumbent":d8_incumbent,
                         "d9_variants":d9_variants,
                         "note":"T[5]=8 uses canonical-PS d5 code (367,8 private pairs); campaign seed d5 tmax=7"},
               "rows":rows},f,indent=1)
print("Factors M:",M)
print("T upper:",T)
print("Named and top pure-product rows (excluding 5+5):")
rows_ex=[r for r in rows if not r["is_5_5"]]
for r in sorted(rows_ex,key=lambda r:r["pure_product"],reverse=True)[:15]:
    print(r["parts"],"pure",r["pure_product"],"max_coarsen_ceiling",r["max_coarsened_ceiling"],
          "at",r["max_coarsening_splits"])
print("Named rows:")
for target in ([4,6],[3,7],[2,8],[1,9],[4,4,2],[3,3,4],[5,4,1],[5,3,2]):
    for r in rows:
        if r["parts"]==target:
            print(target,"pure",r["pure_product"],"maxc",r["max_coarsened_ceiling"],"at",r["max_coarsening_splits"],
                  "direct binary ceiling" if len(target)==2 else "")
print("5+5 reference ceiling:",M[5]*M[5]+T[5]*T[5])
print("d9+d1 variants:",{k:(v["M"]*3+2*v["t"]) for k,v in d9_variants.items()})
# summary global maxima
below5=[r for r in rows_ex if all(a!=5 for c in r["coarsenings"] for a in c["split"])]
print("rows not coarsenable to5+5:",len(below5),"max ceiling",max(r["max_coarsened_ceiling"] for r in below5))
print("max pure product excluding5+5:",max(r["pure_product"] for r in rows_ex))
