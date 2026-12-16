import json, os, math
TH=3.3176672073940954; TL=3.2588407547461085
RES="results"
vals={}
for fn in os.listdir(RES):
    if fn.startswith("w3_best_") and fn.endswith(".json"):
        j=json.load(open(os.path.join(RES,fn))); vals[(j["d"],j["k"])]=j["psi"]
vals[(2,1)]=7+TH

# ---- cross-check wildcard falsifier ----
xs=[vals[(2,1)]**0.5, vals[(4,2)]**0.25, vals[(6,3)]**(1/6)]
print("theta=1/2 sequence:", xs)
d1=xs[1]-xs[0]; d2=xs[2]-xs[1]
xinf=xs[2]-d2*d2/(d2-d1)
print("deltas %.6f %.6f ratio %.4f"%(d1,d2,d2/d1))
print("Aitken xinf=%.6f  implied Theta=xinf^2/theta=%.6f"%(xinf,xinf*xinf/TH))
# alternative extrapolations
print("geometric from last two (r=ratio):", xs[2]+d2*(d2/d1)/(1-d2/d1))
# check all data against affine prediction with Theta=3.278704
TP=xinf*xinf/TH
bad=0
for (d,k),v in sorted(vals.items()):
    if k==0: continue
    th=k/d; pred=TH**(1-th)*TP**th
    root=v**(1/d)
    if root>pred+1e-9: bad+=1; print("exceeds pred",d,k,root,pred)
print("cells exceeding affine prediction with Theta=%.6f:"%TP,bad)
# implied Theta lower bounds from each cell
imp=[]
for (d,k),v in vals.items():
    if k==0: continue
    th=k/d; r=math.log(v)/d
    lt=(r-math.log(TH))/th+math.log(TH)   # logTheta lower bound under affine
    imp.append((math.exp(lt),d,k,th))
imp.sort()
print("top implied Theta lower bounds:")
for x,d,k,th in imp[-8:]: print("  %.6f  d=%d k=%d theta=%.3f"%(x,d,k,th))
print("implication: affineness => Theta >= %.6f"%imp[-1][0])
print("Theta_lo=%.6f; Theta_pred=%.6f; theta=%.6f"%(TL,TP,TH))
print("would need a new lower bound on Theta above %.6f to kill affineness"%TP)
# with fallback: if numerical xinf varies with data refinement: sensitivity
for eps in [0.001,0.005,0.01]:
    print("if (8,4) root were %.4f -> next Aitken from (4,2),(6,3),(8,4):"%(xs[2]+eps), end=" ")
    x8=xs[2]+eps
    dd1=xs[2]-xs[1]; dd2=x8-xs[2]
    if dd2!=dd1: print("%.6f"% (x8-dd2*dd2/(dd2-dd1)))
