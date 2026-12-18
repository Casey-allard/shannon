import json,itertools,numpy as np
import importlib.util
spec=importlib.util.spec_from_file_location('s17','/home/callard/shannon/research/02_discovery_stages/stage17/probes/wildcard_r3_trellis_push.py')
m17=importlib.util.module_from_spec(spec); spec.loader.exec_module(m17)
D=json.load(open('/home/callard/shannon/research/07_mechanism_campaigns/c7_discovery_lab/checks/trellis34_edges.json')); ns=D['ns']; edges=[tuple(e) for e in D['edges']]
baseok,baserho=m17.verify_trellis_sync(7,ns,edges,0)
for L in [1,3,4]:
 hits=[]; count=0
 for seq in itertools.product(range(7),repeat=L):
  more=[]; nnew=ns+L-1
  for i,s in enumerate(seq):
   u=0 if i==0 else ns+i-1; v=0 if i==L-1 else ns+i
   more.append((u,v,s))
  ok,rho=m17.verify_trellis_sync(7,nnew,edges+more,0)
  if ok: hits.append((rho,seq))
  count+=1
 print('L',L,'tested',count,'sound',len(hits),'best',sorted(hits,reverse=True)[:10])
