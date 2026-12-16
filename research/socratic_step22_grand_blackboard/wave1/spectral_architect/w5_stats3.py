import json, math
TH=3.3176672073940954
vals={}
for d in range(1,7):
  for k in range(0,7):
    try: vals[(d,k)]=json.load(open("results/w3_best_%d_%d.json"%(d,k)))["psi"]
    except FileNotFoundError: pass
vals[(2,1)]=7+TH
imp=[]
for (d,k),v in vals.items():
    if k==0: continue
    th=k/d; r=math.log(v)/d
    imp.append((math.exp((r-math.log(TH))/th+math.log(TH)),d,k,v,th))
imp.sort()
for x,d,k,v,th in imp[-8:]: print("%.6f d=%d k=%d theta=%.3f psi=%.3f"%(x,d,k,th,v))
# check exceedance with updated values
TP=3.278704
bad=0
for (d,k),v in vals.items():
    if k==0: continue
    th=k/d; pred=TH**(1-th)*TP**th
    if v**(1/d)>pred+1e-9: bad+=1
print("exceed",bad)
