"""Phase49: extract conditional row supports/probabilities/transitions for n6..n21 Rphi minimizers; shape closure & contributions."""
import itertools,json,math,time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"; OUT.mkdir(exist_ok=True)
u=1.0/(2*math.cos(math.pi/7)); theta=7/(1+2*u); ln=math.log
phi_cache={}
def phi(C):
    if C<=1/7+1e-14: return ln(7)
    if C>=1-1e-14: return 0.0
    key=round(C,12)
    if key in phi_cache: return phi_cache[key]
    best=float('inf')
    for m in range(2,8):
        if m*C<1-1e-12: continue
        for k in range(1,m):
            d2=(m*C-1)/(k*(m-k))
            if d2<-1e-12: continue
            d=math.sqrt(max(0,d2)); a=(1-k*d)/m; b=a+d
            if a<-1e-12 or b>1+1e-12: continue
            a=max(a,0); b=min(b,1); H=0
            if b>0: H-=k*b*ln(b)
            if a>0: H-=(m-k)*a*ln(a)
            if H<best: best=H
    phi_cache[key]=best; return best
def D_kernel(rows):
    n=len(rows[0]); D=[]
    # direct cube for n<=12; n6/n9/n12 okay
    for d in itertools.product((-1,0,1),repeat=n):
        if all(sum(rows[t][i]*d[i] for i in range(n))%7==0 for t in range(len(rows))):
            wt=sum(1 for x in d if x!=0); D.append((d,wt,u**wt))
    return D
def D_product(Ds):
    out=[]
    for combo in itertools.product(*Ds):
        d=tuple(x for part in combo for x in part[0]); wt=sum(p[1] for p in combo); w=1.0
        for p in combo: w*=p[2]
        out.append((d,wt,w))
    return out
# bases
n6=[[1,0,3,4,6,2],[0,1,0,3,2,0]]
n9=[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]
K12base=[[6,4,0,3,0,0,1,4,4,2,0,6],[6,6,4,0,0,0,2,4,1,2,0,3],[0,0,3,1,0,0,0,0,0,0,0,2],[2,2,4,2,1,2,1,2,4,0,3,6]]
order12=[0,1,8,4,5,2,3,6,7,9,10,11]
K12=[[row[j] for j in order12] for row in K12base]
line=[[1,2,3]]
def direct_sum(blocks):
    n=sum(len(r[0]) for r in blocks); rows=[]; off=0
    for B in blocks:
        for row in B: rows.append([0]*off+list(row)+[0]*(n-off-len(row)))
        off+=len(B[0])
    return rows
cry={"n6":n6,"n9":n9,"n12":K12,"n15_6_9":direct_sum([n6,n9]),"n18_9_9":direct_sum([n9,n9]),"n21_9_9_line":direct_sum([n9,n9,line])}
# build Ds
D6=D_kernel(n6); D9=D_kernel(n9); Dline=D_kernel(line)
print("D sizes",len(D6),len(D9),len(Dline),flush=True)
Ds={"n6":D6,"n9":D9,"n12":D_kernel(K12),"n15_6_9":D_product([D6,D9]),"n18_9_9":D_product([D9,D9]),"n21_9_9_line":D_product([D9,D9,Dline])}
out={"crystals":{},"global_shapes":{},"global_transitions":{},"closure":{},"summary":{}}
allshapes={}; alltrans={}
for nm,K in cry.items():
    n=len(K[0]); D=Ds[nm]; Z=sum(x[2] for x in D); leaves=[(d,w/Z,wt) for d,wt,w in D]
    # global row stats and per-node shape extraction
    nodes=[]; transitions={}; shapes={}; by_depth=[]
    def rec(depth,idxs,prob,parent_key=None):
        if depth==n: return
        groups={}
        for j in idxs: groups.setdefault(leaves[j][0][depth],[]).append(j)
        ws={a:sum(leaves[j][1] for j in ids) for a,ids in groups.items()}; tot=sum(ws.values())
        if tot<=0: return
        probs=tuple(sorted((w/tot for w in ws.values()),reverse=True))
        supp=len(probs); C=sum(p*p for p in probs); key=(supp,tuple(round(p,12) for p in probs))
        shapes.setdefault(key,{"support":supp,"probs":list(probs),"count":0,"mass":0.0,"phi_mass":0.0,"depths":set()})
        sh=shapes[key]; sh["count"]+=1; sh["mass"]+=prob; sh["phi_mass"]+=prob*phi(C); sh["depths"].add(depth+1)
        if parent_key is not None: transitions[(parent_key,key)]=transitions.get((parent_key,key),0)+prob
        if depth<n-1:
            for a,ids in groups.items():
                w=ws[a]
                if w>0: rec(depth+1,ids,prob*w/tot,key)
        return
    rec(0,list(range(len(leaves))),1.0)
    # target/Ea
    Ea=sum((w/Z)*wt for d,wt,w in D); target=Ea*ln(1/u); sum_phi=sum(sh["phi_mass"] for sh in shapes.values()); Rphi=sum_phi-target; sum_Elog=None
    out["crystals"][nm]={"n":n,"D":len(D),"Ea":Ea,"target":target,"Rphi_reconstructed":Rphi,"sum_phi":sum_phi,"n_shapes":len(shapes),"shapes":{str(k):{"support":v["support"],"probs":v["probs"],"count":v["count"],"mass":v["mass"],"phi_mass":v["phi_mass"],"depths":sorted(v["depths"])} for k,v in shapes.items()},"n_transitions":len(transitions)}
    allshapes[nm]=set(shapes.keys()); alltrans[nm]=transitions
    print(nm,"n",n,"D",len(D),"Rphi_recon",Rphi,"shapes",len(shapes),"transitions",len(transitions),"Ea",Ea,flush=True)
    for k in shapes: print("  ",k,"count",shapes[k]["count"],"mass",shapes[k]["mass"],"phi_mass",shapes[k]["phi_mass"],flush=True)
# global union and closure
union=set().union(*allshapes.values())
out["global_shapes"]={str(k):{"support":k[0],"probs":list(k[1]),"crystals":sorted([nm for nm in cry if k in allshapes[nm]])} for k in sorted(union)}
transall={}
for nm,tr in alltrans.items():
    for (a,b),p in tr.items(): transall[(a,b)]=transall.get((a,b),0)+p
out["global_transitions"]={f"{a} -> {b}":p for (a,b),p in sorted(transall.items())}
out["closure"]={"n_global_shapes":len(union),"n_global_transitions":len(transall),"every_transition_inside_union":all(a in union and b in union for a,b in transall),"outgoing_shapes":{str(a):sorted(set(str(b) for (x,b) in transall if x==a)) for a in union},"note":"closure is observed-transition closure; four-shape hypothesis inferred from global distinct pattern count"}
out["summary"]={"Rphi_values":{"n6":0.29684740434135826,"n9":0.429682791149131,"n12":0.5692533082091198,"n15":0.7265301954854206,"n18":0.8593655822778619,"n21":1.011856245252},"reconstructed":{nm:out["crystals"][nm]["Rphi_reconstructed"] for nm in cry},"global_shape_count":len(union),"global_transition_count":len(transall),"closure_observed":out["closure"]["every_transition_inside_union"]}
(OUT/"01_shapes.json").write_text(json.dumps(out,indent=2,default=str))
print("GLOBAL shapes",len(union),"transitions",len(transall),flush=True)
