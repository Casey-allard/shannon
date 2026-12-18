import numpy as np, time
import w3_search as ws, w3_mixed as wm
words=ws.load_words()
for (d,k,ci) in [(5,3,0),(5,4,0),(6,3,0)]:
    p0=ws.blurred_init(np.array(words[d]),d,k,ci,blur=0.04)
    t0=time.time(); p=p0.copy(); itc=0
    for it in range(2500):
        g=wm.apply_mixed(p.reshape((7,)*d),d,k,beta=1.0).reshape(-1)
        E=float(p@g); gmin=float(g.min())
        itc=it
        if E-gmin<1e-15: break
        if it%25==0 and it>0:
            j=int(np.argmin(g)); num=E-g[j]; den=E-2*g[j]+1
            if num>0 and den>0:
                tt=min(1,num/den); p=(1-tt)*p; p[j]+=tt; continue
        sh=max(0,-gmin+1e-9); p=p*(E+sh)/(g+sh); p/=p.sum()
    print(d,k,ci,'iters',itc,'time',round(time.time()-t0,2),'psi',1/E,'gap',E-gmin)
