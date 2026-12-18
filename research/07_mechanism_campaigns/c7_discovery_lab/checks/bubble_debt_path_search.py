import json,itertools,numpy as np
import importlib.util
spec=importlib.util.spec_from_file_location('s17','/home/callard/shannon/research/02_discovery_stages/stage17/probes/wildcard_r3_trellis_push.py')
m17=importlib.util.module_from_spec(spec); spec.loader.exec_module(m17)
D=json.load(open('/home/callard/shannon/research/07_mechanism_campaigns/c7_discovery_lab/checks/trellis34_edges.json')); ns=D['ns']; edges=[tuple(e) for e in D['edges']]
baseok,baserho=m17.verify_trellis_sync(7,ns,edges,0); print('base',baseok,baserho)
hits=[]; tested=0
for u in range(ns):
 for a in range(7):
  for b in range(7):
   cand=edges+[(u,ns,a),(ns,0,b)]
   ok,rho=m17.verify_trellis_sync(7,ns+1,cand,0); tested+=1
   if ok and rho>baserho+1e-12: hits.append((rho,u,a,b))
print('tested',tested,'sound-improving',len(hits))
for h in sorted(hits,reverse=True)[:30]: print(h)
# also report max rho of any sound candidates (not necessarily improving)
allok=[]
for u in range(ns):
 for a in range(7):
  for b in range(7):
   cand=edges+[(u,ns,a),(ns,0,b)]
   ok,rho=m17.verify_trellis_sync(7,ns+1,cand,0)
   if ok: allok.append(rho)
print('any sound',len(allok),max(allok) if allok else None)
