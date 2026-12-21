import sys
from closure_scan import scan_pair
pairs=[('C7','C7'),('Cbar7','Cbar7')]
for g,h in pairs:
    r=scan_pair(g,h)
    print('   best',repr(r['max_weight']),'minus1',r['max_weight']-1.0)
