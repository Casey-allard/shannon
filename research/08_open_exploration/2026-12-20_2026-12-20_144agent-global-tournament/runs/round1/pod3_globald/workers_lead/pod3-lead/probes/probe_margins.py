import sys, math, json
import numpy as np
sys.path.insert(0, 'lib')
import seed_io

out={}
for rec in seed_io.RECORDS:
    d=rec['d']; pts=seed_io.load_points(rec); M=len(pts)
    x=seed_io.indicator(pts,d); xh=seed_io.fourier(x); a=np.abs(xh); p=a/M
    a2=a*a; n=7**d
    out_count,pm1,inB0=seed_io.coordinate_grids(d)
    zero=np.zeros((7,)*d,dtype=bool); zero[(0,)*d]=True
    np_mask=~zero
    tot2=float(a2.sum()); np2=float(a2[np_mask].sum())
    # spectral entropy on nonprincipal
    q=(a2[np_mask]/np2)
    H=float(-(q*np.log(q+1e-300)).sum())
    spec_ent_def=(math.log(n-1)-H)/d
    # U3 ratio: sum |xhat|^6 / (n M^3)
    u3=float((a2**3).sum()/(n*M**3))
    u3_nonprin=float((a2**3)[np_mask].sum()/(n*M**3))
    sixth=float(((a2**3)[np_mask]).sum()/M**6)
    # slab concentration: max over coordinate j and length-3 cyclic interval fraction of nonprincipal mass
    g=np.indices((7,)*d)
    best=0.0
    for j in range(d):
        for aa in range(7):
            mask=(g[j]==aa)|(g[j]==(aa+1)%7)|(g[j]==(aa+2)%7)
            frac=float(a2[mask & np_mask].sum()/np2)
            best=max(best,frac)
    # pair mutual information under uniform X on I
    # marginal counts
    marg=[]
    mis=[]
    for i in range(d):
        ci=np.bincount([p[i] for p in pts],minlength=7)/M
        Hi=-(ci*np.log(ci+1e-300)).sum()
        for j in range(i+1,d):
            cj=np.bincount([p[j] for p in pts],minlength=7)/M
            Hj=-(cj*np.log(cj+1e-300)).sum()
            joint=np.zeros((7,7))
            for p in pts: joint[p[i],p[j]]+=1
            joint/=M
            Hij=-(joint*np.log(joint+1e-300)).sum()
            mis.append(float(Hi+Hj-Hij))
    mean_mi=float(np.mean(mis)); min_mi=float(np.min(mis)); max_mi=float(np.max(mis))
    # S3 efficiency: sum over a+b+c=0 of xhat(a)xhat(b)xhat(c) (complex); use rint? 
    # compute convolution: S3 = sum_{a,b} xhat(a) xhat(b) xhat(-a-b)
    # Use FFT of xhat? we need triple sum; do via xh * (ifft?) - expensive; skip or compute on first 2 dims? skip
    # Fourier L1/L2
    l1_over_l2=float(a[np_mask].sum()/math.sqrt(np2))
    # entropy deficit per coordinate of code size
    ent_def=math.log(7.0)-math.log(M)/d
    out[rec['name']]={'d':d,'M':M,'spec_ent_def_per_d':spec_ent_def,'u3_ratio':u3,'u3_nonprin':u3_nonprin,'sixth_np':sixth,'slab3_conc':best,'meanMI':mean_mi,'minMI':min_mi,'maxMI':max_mi,'l1_over_l2':l1_over_l2,'size_ent_def':ent_def,'b1np':float(a2[out_count==1].sum()/np2)}
for k,v in out.items():
    print(k, v['d'])
    for kk in ['spec_ent_def_per_d','u3_ratio','u3_nonprin','sixth_np','slab3_conc','meanMI','minMI','maxMI','l1_over_l2','size_ent_def','b1np']:
        print('   ',kk,round(v[kk],6))
print()
for d in (4,5,6,7):
    print('baseline (3/7)^%d = %.8f'%(d,(3/7)**d))
