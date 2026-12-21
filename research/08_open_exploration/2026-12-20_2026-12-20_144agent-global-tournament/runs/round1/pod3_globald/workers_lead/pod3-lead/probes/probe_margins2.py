import sys, math
import numpy as np
sys.path.insert(0,'lib'); import seed_io
for rec in seed_io.RECORDS:
    d=rec['d']; pts=seed_io.load_points(rec); M=len(pts); n=7**d
    x=seed_io.indicator(pts,d); xh=seed_io.fourier(x); a=np.abs(xh); a2=a*a
    out_count,pm1,inB0=seed_io.coordinate_grids(d)
    zero=np.zeros((7,)*d,dtype=bool); zero[(0,)*d]=True; npm=~zero
    np2=float(a2[npm].sum())
    p=a2[npm]/np2
    ipr=float((p*p).sum())
    l4np=float((a2[npm]**2).sum()/M**4)
    b0np=float(a2[inB0 & npm].sum()/np2)
    heavy=(out_count==1)&(a/M>=0.25)
    heavymass=float(a2[heavy].sum()/np2)
    coll=float((a2**2).sum()/n/M**3)
    # S3 abs efficiency
    f=a[npm].reshape(-1) if False else a
    ff=np.fft.ifftn(np.fft.fftn(a)*np.fft.fftn(a)).real  # cyclic conv of a with itself
    s3abs=float((a*ff).sum())
    s3=float(n*n*M)
    eff=s3/s3abs
    print(rec['name'],'ipr',round(ipr,4),'l4np',round(l4np,3),'b0np',round(b0np,4),'heavymass',round(heavymass,4),'coll',round(coll,4),'eff',round(eff,4))
