import pickle, c1_crt as cc, c1_modular as cm, numpy as np
from fractions import Fraction
for nm,S in [('S21',cm.S21),('S20',cm.S20)]:
    T=cc.TARGET[nm]; res=[]; M=1
    for i,p in enumerate(cc.PRIMES[:20]):
        v,meta=cc.get_vector(S,nm,p,T)
        if v is None: print('skip',p); continue
        if not res: res=[int(a) for a in v]; M=p
        else: res,M=cc.crt_step(res,M,v,p)
        rec=[cc.rat_recon(int(r),M) for r in res]
        if i in (0,1,2,4,9,19): print(nm,'after',i+1,'primes',M.bit_length(),all(x is not None for x in rec),flush=True)
    rec=[cc.rat_recon(int(r),M) for r in res]; print(nm,'final allrec',all(x is not None for x in rec))
    if all(x is not None for x in rec):
        pickle.dump({'T':T,'res':res,'M':M,'rec':rec},open(f'c1_crt20_{nm}.pkl','wb'))
        P=[Fraction(a,b) for a,b in rec[:T+1]]; Q=[Fraction(a,b) for a,b in rec[T+1:]]
        def ev(poly,x):
            ac=Fraction(0)
            for a in reversed(poly): ac=ac*x+a
            return ac
        print(' val .6',float(ev(P,Fraction(3,5))/ev(Q,Fraction(3,5))),flush=True)