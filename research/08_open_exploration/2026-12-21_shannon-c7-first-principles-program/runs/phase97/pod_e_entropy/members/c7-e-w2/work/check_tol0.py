import sys,time,json
from pathlib import Path
import numpy as np
sys.path.insert(0,'scripts'); import lib97 as L
AD=L.ACosetData()
res={}
for tol in (1e-13,0.0):
 t=time.time(); dp=L.dp_closure(AD,3000,tol=tol); res[tol]=dp
 print('tol',tol,'sec',round(time.time()-t,2),flush=True)
maxd=0; bad=0; maxf=0
for n in range(3,3001,3):
 a=min(res[1e-13][n],key=lambda s:s['R']); b=min(res[0.0][n],key=lambda s:s['R'])
 d=abs(a['R']-b['R']); maxd=max(maxd,d)
 if d>0: bad+=1
 maxf=max(maxf,len(res[0.0][n]))
print('maxdR',maxd,'bad',bad,'maxfront tol0',maxf)
print('tol0 first/last fronts',[(n,len(res[0.0][n])) for n in (300,600,900,1200,1500,1800,2100,2400,2700,3000)])
