import json, math
TH=3.3176672073940954
vals={}
for d in range(1,7):
    for k in range(0,7):
        try:
            j=json.load(open("results/w3_best_%d_%d.json"%(d,k))); vals[(d,k)]=j["psi"]
        except FileNotFoundError: pass
for k in range(1,6):
    print(k, "d6=%.4f  theta*d5=%.4f ratio %.8f"%(vals[(6,k)], TH*vals[(5,k)], vals[(6,k)]/(TH*vals[(5,k)])))
print("d,d-1 roots:")
for d in (4,5,6): print(d, "%.6f"%(vals[(d,d-1)]**(1/d)))
print("d,d roots:")
for d in range(1,7): print(d, "%.6f"%(vals[(d,d)]**(1/d)))
print("needed Psi66 %.3f"%(vals[(6,5)]**2/vals[(6,4)]))
print("b_obs 6,5 %.6f"%((math.log(vals[(6,5)])/6-math.log(TH))/(5/6)))
print("slopes d6:", ["%.5f"%(math.log(vals[(6,k+1)])-math.log(vals[(6,k)])) for k in range(0,6)])
