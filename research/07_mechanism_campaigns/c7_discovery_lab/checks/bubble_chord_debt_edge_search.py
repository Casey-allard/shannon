import json,itertools,math,numpy as np
from collections import defaultdict,deque
import importlib.util
spec=importlib.util.spec_from_file_location('s17','/home/callard/shannon/research/02_discovery_stages/stage17/probes/wildcard_r3_trellis_push.py')
m17=importlib.util.module_from_spec(spec); spec.loader.exec_module(m17)
D=json.load(open('/home/callard/shannon/research/07_mechanism_campaigns/c7_discovery_lab/checks/trellis34_edges.json'))
ns=D['ns']; edges=[tuple(e) for e in D['edges']]
old_sound,old_rho=m17.verify_trellis_sync(7,ns,edges,0)
print('base',old_sound,old_rho)
tset=set(edges)
best=[]
for u in range(ns):
 for v in range(ns):
  for s in range(7):
   if (u,v,s) in tset: continue
   cand=edges+[(u,v,s)]
   sound,rho=m17.verify_trellis_sync(7,ns,cand,0)
   if sound and rho>old_rho+1e-12:
    best.append((rho,u,v,s))
print('sound one-edge additions',len(best))
best.sort(reverse=True)
for z in best[:20]: print(z)
