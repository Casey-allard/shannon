#!/usr/bin/env python3
"""Independent n15 additive verification: K*(n6) + n9shear best-R2; values from independent receipts."""
import json
Kstar={"Ea":1.7703915576058786,"target":1.0425173858302763,"Cfull":0.33598508935985066,"Rfull":0.04817111107854677,"RJ":-0.020398119959694316,"R2":0.03074710797495106,"Rphi":0.32819457847276823,"HminusL":0.5880692707409052}
n9={"Ea":2.8012439555457247,"target":1.64954781503681,"Cfull":0.1915275531742884,"Rfull":0.003175784868793219,"RJ":-0.020822570099732873,"R2":0.006290758767101945,"Rphi":0.5164315747890054,"HminusL":0.8821039061113556}
out={"Kstar_plus_n9shear":{"R2":Kstar["R2"]+n9["R2"],"R_J":Kstar["RJ"]+n9["RJ"],"R_phi":Kstar["Rphi"]+n9["Rphi"],"R_full":Kstar["Rfull"]+n9["Rfull"],"C_full":Kstar["Cfull"]*n9["Cfull"],"E_a":Kstar["Ea"]+n9["Ea"],"target":Kstar["target"]+n9["target"],"H_minus_L":Kstar["HminusL"]+n9["HminusL"]},"leadK_plus_n9shear":{"R2":0.190253473026167+n9["R2"],"R_J":0.105648766899412+n9["RJ"],"R_phi":0.328820050559285+n9["Rphi"],"R_full":-0.065347000818146+n9["Rfull"]},"n15_expected_HminusL":10*__import__('math').log(7)-15*__import__('math').log(7/(1+2/(2*__import__('math').cos(__import__('math').pi/7)))),"note":"Tensor additivity on direct sums; compare Pod E w1/w2/w4 and Pod S w3."}
print(json.dumps(out,indent=2))
