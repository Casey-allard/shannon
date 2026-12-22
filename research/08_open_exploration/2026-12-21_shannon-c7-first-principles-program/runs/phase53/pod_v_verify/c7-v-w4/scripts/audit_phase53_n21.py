#!/usr/bin/env python3
import json
d12={"Rphi":0.5692533082091198,"R2":0.3415892356811643,"RJ":0.2683432305131235,"Rfull":-0.047301849339272284,"D":141}
n9={"Rphi":0.429682791149131,"R2":0.26145148765148174,"RJ":0.20262957313767171,"Rfull":-0.047144442520557606,"D":41}
line={"Rphi":0.152490662954,"R2":0.081251211088658,"RJ":0.081251211088658,"Rfull":0.081251211088658,"D":3}
product={k:(d12[k]+n9[k] if k!="D" else d12["D"]*n9["D"]) for k in d12}
out={"new_n21_candidate":"D141(n12) direct-sum n9bestRphi(n9), rank7 hitting length21","additive_product":product,"w3_reported":{"Rphi":0.9989360993582488,"R2":0.6030407233324804,"Rfull":-0.094446291859558,"D":5781,"per_symbol_Rphi":0.047568385683726136},"old_n21_record":{"Rphi":1.0118562452520021,"D":5043,"R2":0.6041541863917321,"RJ":0.4865103573638456,"Rfull":-0.013037673952458917},"comparison":{"new_minus_old_Rphi":0.9989360993582488-1.0118562452520021,"new_minus_n18_best":0.9989360993582488-0.859365582298,"new_minus_n9":0.9989360993582488-0.429682791149,"positive":True},"note":"Additive candidate from independently verified factors w3; lowers n21 absolute best from old1.011856245252 to .998936099358 by .012920145894 but still ABOVE n18 best .859365582298 and n9 .429682791149; positive; no≤0. Not direct D-trie evaluated here; additive tensor theorem and factor audits; rank7/hitting structural. Partial117649 scans did not reach it numerically."}
print(json.dumps(out,indent=2))
