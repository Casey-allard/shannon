#!/usr/bin/env python3
import json, math, os
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.normpath(os.path.join(HERE,"..","outputs"))
D=np.load(os.path.join(OUT,"D7721.npy")); wt=np.load(os.path.join(OUT,"wt7721.npy"))
m,n=D.shape
dig=D.astype(np.int64).copy(); dig[dig==6]=-1; dig=(dig+1).astype(np.uint8)
dig.tofile(os.path.join(OUT,"Dsig7721.u8"))
u1=1.0/(2.0*math.cos(math.pi/7.0))
w=np.exp(wt.astype(np.float64)*math.log(u1)); Z=float(w.sum()); p=(w/Z).astype(np.float64)
p.tofile(os.path.join(OUT,"p7721.f64"))
Ea=float(wt.astype(np.float64)@p); target=Ea*math.log(1.0/u1)
with open(os.path.join(OUT,"data_meta.json"),"w") as f:
    json.dump({"m":int(m),"n":int(n),"target":target,"u1":u1,"Z":Z,"Ea":Ea},f,indent=1)
print("dumped",m,n,"target",repr(target))
