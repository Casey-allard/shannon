import importlib.util, json, time
from pathlib import Path
spec=importlib.util.spec_from_file_location('a',str(Path('alpha5_strengthen.py')))
a=importlib.util.module_from_spec(spec); spec.loader.exec_module(a)
types,sizes,zero,edges,Af=a.build_instance(5)
t0=time.time()
res,free=a.feasibility(401,types,sizes,zero,edges,Af,time_limit=300.0)
print('M=401 status',res.status,res.message,'seconds',time.time()-t0)
if res.x is not None:
    print('x found; integrality residual', max(abs(res.x-round(v)) for v in res.x))
    out={'M':401,'status':int(res.status),'message':str(res.message),'time':time.time()-t0,
         'x':[float(v) for v in res.x],'free':free,'types':[list(map(str,t)) for t in types]}
    Path('outputs/m401_milp.json').write_text(json.dumps(out,indent=1))
