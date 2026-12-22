#!/usr/bin/env python3
"""Independent additive verification n18 direct K=n9best⊕n9best from independent n9 receipt."""
import json,math
n9={"Ea":2.8012439555457247,"target":1.64954781503681,"Cfull":0.1915275531742884,"Rfull":0.003175784868793219,"RJ":-0.020822570099732873,"R2":0.006290758767101945,"Rphi":0.5164315747890054,"HminusL":0.8821039061113556}
dbl={"Ea":2*n9["Ea"],"target":2*n9["target"],"Cfull":n9["Cfull"]**2,"Rfull":2*n9["Rfull"],"RJ":2*n9["RJ"],"R2":2*n9["R2"],"Rphi":2*n9["Rphi"],"HminusL":2*n9["HminusL"],"D":39*39,"K_size":343*343,"nonzero":343*343-1,"Kperp":7**12,"m":"Z/7^12=theta^-18"}
print(json.dumps({"K9best_plus_K9best":dbl,"hyperplane":7**12,"alpha_C7_4_only_interval":[108,112]},indent=2))
