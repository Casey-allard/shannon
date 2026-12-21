"""Closed-form pinching-partition bound for G_p(C7):
G_p(C7) >= B(p)=2^{p-1}(5+2^p), via partition {0,2,4,5} | {1,3,6},
component additivity 2+G_p(K2)=2+2^p, independent set value 3, k=2 pinching.
Threshold p* solves B(p*)=theta(C7); only p<p* remains open.
Also numeric sanity check of pinching inequality with unequal-rank projections."""
import numpy as np, math, json, os
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(HERE,'..','outputs'); os.makedirs(OUT,exist_ok=True)
TH=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7)); u=(-5+math.sqrt(25+8*TH))/2; pstar=math.log2(u)
out={'theta':TH,'p_star':pstar,'formula':'B(p)=2^(p-1)*(5+2^p)','u_star':u,'table':{}}
for p in [0.02,0.05,0.1,0.12,pstar,0.13,0.15,0.2,0.3,0.5,0.6162986961,1.0]:
    B=2**(p-1)*(5+2**p)
    out['table'][str(p)]={'B':B,'beats_theta':bool(B>=TH)}
    print('p',p,'B',B,'>=theta',B>=TH)
# numerical validation of unequal-rank partition pinching: ||M||_p^p >= k^(p-1) sum ||M_part||_p^p
rng=np.random.default_rng(0)
viol=0; worst=1e9
for t in range(2000):
    d=int(rng.integers(1,4)); n=int(rng.integers(2,8)); p=float(rng.choice([0.05,0.2,0.5,0.8,1.0]))
    M=rng.normal(size=(n*d,n*d))+1j*rng.normal(size=(n*d,n*d))
    # random partition of n blocks into k parts
    labels=rng.integers(0,max(2,int(rng.integers(2,n+1))),size=n); k=int(labels.max())+1
    sp=np.linalg.svd(M,compute_uv=False); lhs=np.sum(sp**p)
    rhs=0.0
    classes=[c for c in range(k) if np.any(labels==c)]
    k=len(classes)
    rhs=0.0
    for c in classes:
        idx=np.concatenate([np.arange(i*d,(i+1)*d) for i in range(n) if labels[i]==c])
        S=M[np.ix_(idx,idx)]; rhs+=np.sum(np.linalg.svd(S,compute_uv=False)**p)
    rhs*=k**(p-1)
    if lhs<rhs-1e-9: viol+=1
    worst=min(worst,lhs/rhs if rhs>0 else 99)
out['pinching_numeric_violations']=viol; out['pinching_worst_ratio']=float(worst)
print('pinching validation: violations',viol,'worst ratio',worst)
with open(os.path.join(OUT,'gp_partition_bound_closed.json'),'w') as f: json.dump(out,f,indent=2)
