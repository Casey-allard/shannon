import os,sys,numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..','..','lib'))
import seed_io
for rec in seed_io.RECORDS:
    pts=np.array(seed_io.load_points(rec),dtype=np.int64)
    d=rec['d']; M=len(pts)
    mx=0; mn=10**9; allc=[]
    for j in range(d):
        c=np.bincount(pts[:,j],minlength=7)
        sums=c+np.roll(c,-1)
        mx=max(mx,int(sums.max())); mn=min(mn,int(sums.min()))
        allc.append((int(c.min()),int(c.max()),int(sums.max())))
    print(rec['name'],'M',M,'maxpair',mx,'minpair',mn,'percoord',allc)
