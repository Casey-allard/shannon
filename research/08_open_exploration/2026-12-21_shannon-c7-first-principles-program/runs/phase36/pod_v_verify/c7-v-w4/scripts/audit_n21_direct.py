#!/usr/bin/env python3
"""Independent additive n21 direct-sum verification from independent receipts."""
import json
n9={"Ea":2.8012439555457247,"target":1.64954781503681,"Cfull":0.1915275531742884,"Rfull":0.003175784868793219,"RJ":-0.020822570099732873,"R2":0.006290758767101945,"Rphi":0.5164315747890054}
n6min={"R2":0.02195543222542118,"Rphi":0.3274220501949848,"Rfull":0.04817111107854721,"RJ":0.00267738195610645}
line={"R2":0.08125121108865269,"Rphi":0.1524906629536506,"Rfull":0.08125121108865269,"RJ":0.08125121108865269}
out={}
def add(name,parts):
    d={}
    for k in ["R2","Rphi","Rfull","RJ"]: d[k]=sum(p[k] for p in parts)
    out[name]=d
add("n9bestx2_plus_line",[n9,n9,line])
add("n9best_plus_n6R2minx2",[n9,n6min,n6min])
add("n9rphix2_plus_line",[{"R2":0.26145148765148196,"Rphi":0.429682791149131,"Rfull":-0.047144442520557606,"RJ":0.20262957313767171}, {"R2":0.26145148765148196,"Rphi":0.429682791149131,"Rfull":-0.047144442520557606,"RJ":0.20262957313767171},line])
out["HminusL21"]=7*(0.2940346353704526)
out["D"]={"n9bestx2_plus_line":39*39*3,"n9best_plus_n6R2minx2":39*11*11,"n9rphix2_plus_line":41*41*3}
out["Kperp"]=7**14
print(json.dumps(out,indent=2))
