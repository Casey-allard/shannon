import pickle, c1_crt as cc, c1_modular as cm
from fractions import Fraction
nm='S21'; S=cm.S21; T=cc.TARGET[nm]
z=pickle.load(open(f'c1_crt20_{nm}.pkl','rb')); res=z['res']; M=z['M']
for i,p in enumerate(cc.PRIMES[20:60],start=20):
    v,meta=cc.get_vector(S,nm,p,T)
    if v is None: continue
    res,M=cc.crt_step(res,M,v,p)
    if i in (29,39,49,59):
        rec=[cc.rat_recon(int(r),M) for r in res]; allr=all(x is not None for x in rec); print('after',i+1,'Mbits',M.bit_length(),'allrec',allr,flush=True)
        if allr:
            P=[Fraction(a,b) for a,b in rec[:T+1]]; Q=[Fraction(a,b) for a,b in rec[T+1:]]
            def ev(poly,x):
                ac=Fraction(0)
                for a in reversed(poly): ac=ac*x+a
                return ac
            print(' val .6',float(ev(P,Fraction(3,5))/ev(Q,Fraction(3,5))),flush=True)
rec=[cc.rat_recon(int(r),M) for r in res]; print('final allrec',all(x is not None for x in rec))
if all(x is not None for x in rec):
    pickle.dump({'T':T,'res':res,'M':M,'rec':rec},open(f'c1_crt60_{nm}.pkl','wb'))
    P=[Fraction(a,b) for a,b in rec[:T+1]]; Q=[Fraction(a,b) for a,b in rec[T+1:]]
    def ev(poly,x):
        ac=Fraction(0)
        for a in reversed(poly): ac=ac*x+a
        return ac
    print(' final val .6',float(ev(P,Fraction(3,5))/ev(Q,Fraction(3,5))),flush=True)