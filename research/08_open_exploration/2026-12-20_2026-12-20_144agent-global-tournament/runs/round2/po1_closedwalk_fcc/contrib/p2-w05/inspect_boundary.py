import numpy as np, json
from closure_scan import scan_pair, ADJ
for g,h in [('C7','P6'),('P6','P6')]:
    r=scan_pair(g,h,verbose=False)
    print(g,h,'best',repr(r['max_weight']),'minus1',r['max_weight']-1.0,'argmax',r['argmax'])
