
import json, numpy as np, itertools, sys
sys.path.insert(0,'/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum')
from r3_iso_build import bn_elements, cycle_type, load_chars, point_set, perm_char
d=load_chars(2); els=bn_elements(2); G=len(els)
ds=np.array(d['ds']); chis=np.array(d['chis_real'])
def normkey(t): return (tuple(t[0]),tuple(t[1]))
ti={normkey(t):i for i,t in enumerate(d['types'])}
cl=np.array([ti[cycle_type(g,2)] for g in els])
# column orthogonality: sum_lam chi_lam(g)^2 == |C(g)|
for i in range(len(d['types'])):
    m=cl==i
    print(i, 'size',m.sum(),'sum chi^2', round(float((chis[:,i]**2).sum()),3), 'sum d*chi', round(float((ds*chis[:,i]).sum()),3))
# weighted column: sum_lam chi_lam(g)^2 should = |C(g)|
print('dims',ds)
print('chis row0',chis[0])
print('types',d['types'])
# permutation char
X=point_set(2,'A')
pch=perm_char(2,X,els)
print('pch unique',np.unique(pch))
ms=np.array([(chis[l,cl]*pch).sum()/G for l in range(len(ds))])
print('ms',ms)
