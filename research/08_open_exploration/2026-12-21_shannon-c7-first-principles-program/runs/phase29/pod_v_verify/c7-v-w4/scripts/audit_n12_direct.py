#!/usr/bin/env python3
"""Independent verification of n12 direct-product n12 values via exact tensor additivity from independent n6/n3 receipts.
n12 K*=K6*⊕K6*: R2 2*R2(K*), Rphi 2*Rphi(K*), RJ 2*RJ(K*), Rfull 2*Rfull(K*), Ea 2*Ea, target2*, Cfull Cfull^2, H-L 2*.
K*⊕line(n3)⊕line(n3) extra R2/Rphi 2 n3-line-face contributions."""
import json
# independent n6 values from Phase27 audits
Kstar={"Ea":1.7703915576058786,"target":1.0425173858302763,"Cfull":0.33598508935985066,"Rfull":0.04817111107854677,"RJ":-0.020398119959694316,"R2":0.03074710797495106,"Rphi":0.32819457847276823,"HminusL":0.5880692707409052}
Klead={"Ea":2.012287188989356,"target":1.184960677649118,"Cfull":0.326405868418334,"Rfull":-0.065347000818146,"RJ":0.105648766899412,"R2":0.190253473026167,"Rphi":0.328820050559285,"HminusL":0.5880692707409052}
line3={"R2":0.08125121108865269,"Rphi":0.1524906629536506,"Rfull":0.08125121108865269,"RJ":0.08125121108865269,"HminusL":0.2940346353704526}
def dbl(d): return {"Ea":2*d["Ea"],"target":2*d["target"],"Cfull":d["Cfull"]**2,"Rfull":2*d["Rfull"],"RJ":2*d["RJ"],"R2":2*d["R2"],"Rphi":2*d["Rphi"],"HminusL":2*d["HminusL"]}
out={"K6lead+K6lead":dbl(Klead),"Kstar+Kstar":dbl(Kstar),"K6lead+Kstar":{"Ea":Klead["Ea"]+Kstar["Ea"],"target":Klead["target"]+Kstar["target"],"Cfull":Klead["Cfull"]*Kstar["Cfull"],"Rfull":Klead["Rfull"]+Kstar["Rfull"],"RJ":Klead["RJ"]+Kstar["RJ"],"R2":Klead["R2"]+Kstar["R2"],"Rphi":Klead["Rphi"]+Kstar["Rphi"],"HminusL":2*Kstar["HminusL"]},"Kstar+line3+line3":{"R2":Kstar["R2"]+2*line3["R2"],"Rphi":Kstar["Rphi"]+2*line3["Rphi"],"RJ":Kstar["RJ"]+2*line3["RJ"],"Rfull":Kstar["Rfull"]+2*line3["Rfull"],"HminusL":Kstar["HminusL"]+2*line3["HminusL"]},"note":"Tensor additivity R2/Rphi/RJ/Rfull/Ea/target additive, Cfull multiplicative, H-L additive on direct products K6⊕K6 / K6⊕line3⊕line3."}
out["compared_PodE_w4"]={"Kstar+Kstar":{"R2":0.061494215949901676,"Rphi":0.656389156945536,"Rfull":0.09634222215709443},"Kstar+line+line":{"R2":0.19324953015225632,"Rphi":0.6331759043800689,"Rfull":0.21067353325585425}}
print(json.dumps(out,indent=2))
