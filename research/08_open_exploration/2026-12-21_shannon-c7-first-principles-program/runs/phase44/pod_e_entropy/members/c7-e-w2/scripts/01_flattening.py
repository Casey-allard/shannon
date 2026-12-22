"""Phase44: flattening rank/MI/product criterion for known n6/n9/n12/n15/n18/n21 minimizers."""
import itertools,json,math,time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"; OUT.mkdir(exist_ok=True)
LN7=math.log(7)
def rank_mod(rows):
    if not rows or not rows[0]: return 0
    R=[[int(x)%7 for x in r] for r in rows]; m=len(R); n=len(R[0]); r=0
    for c in range(n):
        pr=next((i for i in range(r,m) if R[i][c]%7),None)
        if pr is None: continue
        R[r],R[pr]=R[pr],R[r]; iv=pow(int(R[r][c]),-1,7); R[r]=[(x*iv)%7 for x in R[r]]
        for i in range(m):
            if i!=r and R[i][c]%7:
                f=R[i][c]%7; R[i]=[(R[i][j]-f*R[r][j])%7 for j in range(n)]
        r+=1
    return r
def rref(rows):
    R=[[int(x)%7 for x in r] for r in rows]; m=len(R); n=len(R[0]); r=0
    for c in range(n):
        pr=next((i for i in range(r,m) if R[i][c]%7),None)
        if pr is None: continue
        R[r],R[pr]=R[pr],R[r]; iv=pow(int(R[r][c]),-1,7); R[r]=[(x*iv)%7 for x in R[r]]
        for i in range(m):
            if i!=r and R[i][c]%7:
                f=R[i][c]%7; R[i]=[(R[i][j]-f*R[r][j])%7 for j in range(n)]
        r+=1
    return R[:r]
def sub_rank(K,cols):
    return rank_mod([[row[j] for j in cols] for row in K])
def flatten_info(K,a):
    n=len(K[0]); A=list(range(a)); B=list(range(a,n)); rk=rank_mod(K); rA=sub_rank(K,A); rB=sub_rank(K,B); e=rA+rB-rk
    return {"split":[a,n-a],"rankK":rk,"rankKA":rA,"rankKB":rB,"rank_R":7**e,"MI":e*LN7,"product":e==0}
# component bases
a_rows=[[1,0,5,6,4,2],[0,1,6,2,4,0]]  # n6 R2-min orbit
b_rows=[[1,0,1,2,4,1,0,0,6],[0,1,2,3,2,5,0,1,3],[0,0,0,0,0,0,1,2,3]]  # n9best
# n12 best order-min K*+K*: basis ref and order from phase29 output
kstar2_basis=[[0,2,3,1,1,0,0,0,0,0,0,0],[1,5,3,2,0,2,0,0,0,0,0,0],[0,0,0,0,0,0,0,2,3,1,1,0],[0,0,0,0,0,0,1,5,3,2,0,2]]
order=[6,9,7,0,8,3,4,5,2,11,10,1]
n12_rows=[[row[i] for i in order] for row in kstar2_basis]
# direct sum builders
def dsum(blocks):
    n=sum(len(r[0]) for r in blocks); rows=[]; off=0
    for B in blocks:
        for row in B:
            rows.append([0]*off+list(row)+[0]*(n-off-len(row)))
        off+=len(B[0])
    return rows
crys={
 "n6_R2min_a":a_rows,
 "n9best_b":b_rows,
 "n12_orderKstar2":n12_rows,
 "n15_a_plus_b":dsum([a_rows,b_rows]),
 "n18_b_plus_b":dsum([b_rows,b_rows]),
 "n21_2a_plus_b":dsum([b_rows,a_rows,a_rows])
}
out={"formula":"rank_R(flatten_{A|B} uniform Kperp)=7^{rank(KA)+rank(KB)-rank(K)}; MI=ln(rank_R)=(rankKA+rankKB-rankK)ln7; product support rectangle iff exponent0","crystals":{},"dense_checks":{}}
for name,K in crys.items():
    K=rref(K); n=len(K[0]); info=[flatten_info(K,a) for a in range(1,n)]
    prodsplits=[x["split"] for x in info if x["product"]]
    out["crystals"][name]={"n":n,"rankK":rank_mod(K),"product_splits_contiguous":prodsplits,"min_rank_R":min(x["rank_R"] for x in info),"max_rank_R":max(x["rank_R"] for x in info),"all_splits":info}
    print(name,"n",n,"rankK",rank_mod(K),"product contiguous splits",prodsplits,"rank range",min(x["rank_R"] for x in info),max(x["rank_R"] for x in info),flush=True)
# dense n6 verification: uniform H=Kperp; flatten each split; SVD singular values and MI
K=np.array(crys["n6_R2min_a"],dtype=int)%7; H=[]
for x in itertools.product(range(7),repeat=6):
    if all(int(K[t]@np.array(x))%7==0 for t in range(2)): H.append(x)
print("n6 H size",len(H),flush=True)
p=np.zeros((7,7,7,7,7,7))
for x in H: p[x]=1/len(H)
dense=[]
for a in range(1,6):
    M=p.reshape(7**a,7**(6-a)); sv=np.linalg.svd(M,compute_uv=False); r=int(np.sum(sv>1e-10)); info=next(x for x in out["crystals"]["n6_R2min_a"]["all_splits"] if x["split"][0]==a)
    # entropy MI: marginals
    pa=M.sum(axis=1); pb=M.sum(axis=0); Hp=-np.sum(p[p>0]*np.log(p[p>0])); Ha=-np.sum(pa[pa>0]*np.log(pa[pa>0])); Hb=-np.sum(pb[pb>0]*np.log(pb[pb>0])); MI=Ha+Hb-Hp
    dense.append({"split":[a,6-a],"svd_rank":r,"sv_top3":sv[:3].tolist(),"formula_rank":info["rank_R"],"MI_dense":float(MI),"MI_formula":info["MI"],"match_rank":r==info["rank_R"]})
    print("dense n6 split",a,"svd_rank",r,"formula",info["rank_R"],"MI",MI,"formula",info["MI"],flush=True)
out["dense_checks"]["n6"]=dense
# n12 exact dense impossible; verify product partition of permuted blocks: find partition sets from original blocks
# base block coords old: block0={0..5}, block1={6..11}; after permutation newpos where old in block
blk0={i for i,old in enumerate(order) if old<6}; blk1=set(range(12))-blk0
out["n12_partition_blocks"]={"block0_new_positions":sorted(blk0),"block1_new_positions":sorted(blk1),"note":"tensor product partition noncontiguous; contiguous prefix splits all non-product"}
# semigroup values known
out["semigroup"]={"a":0.021955432225420513,"b":0.006290758767103277,"2a":0.043910864450841026,"a+b":0.02824619099252379,"2b":0.012581517534206554,"2a+b":0.05020162321794919,"known_values":{"n12_orderKstar2":0.04391086445084058,"n15":0.02824619099252379,"n18_b2":0.012581517534206998,"n21":0.05020162321794919},"note":"n12 best R2 value equals2a numerically but its construction is order-minimized K*⊕K* (K* R2 .030747); n15 construction a⊕b; n18 b⊕b; n21 2a⊕b"}
(OUT/"01_flattening.json").write_text(json.dumps(out,indent=2))
print("DONE",flush=True)
