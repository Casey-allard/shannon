import pickle, sympy as sp, pathlib
HERE=pathlib.Path(__file__).resolve().parent; s=sp.symbols('s')
def load(fn):
 z=pickle.load(open(HERE/fn,'rb')); T=z['T']; rec=z['rec']; P=sum(sp.Rational(a,b)*s**i for i,(a,b) in enumerate(rec[:T+1])); Q=sum(sp.Rational(a,b)*s**i for i,(a,b) in enumerate(rec[T+1:])); return sp.Poly(sp.cancel(P),s),sp.Poly(sp.cancel(Q),s)
spec=[('S21','c1_crt60_S21.pkl',sp.Rational(5549,10000),sp.Rational(5636,10000)),('S20','c1_crt20_S20.pkl',sp.Rational(5635,10000),sp.Rational(3,5))]
for nm,fn,lo,hi in spec:
 P,Q=load(fn); mid=(lo+hi)/2
 if Q.eval(mid)<0: P=-P;Q=-Q
 print('===',nm,'deg',P.degree(),Q.degree())
 print('P factor',sp.factor(P.as_expr()))
 print('Q factor',sp.factor(Q.as_expr()))
 print('P sqf part deg',P.sqf_part().degree(),'Q sqf part deg',Q.sqf_part().degree())
 print('count_roots sqf P',P.sqf_part().count_roots(lo,hi),'Q',Q.sqf_part().count_roots(lo,hi))
 # Sturm sign variations for squarefree part
 def variations(poly):
  seq=sp.sturm(poly,s)
  ev=[]
  for f in seq:
   v=sp.sign(sp.N(f.subs(s,lo),50)); ev.append(v)
  vv=[x for x in ev if x!=0]; var=sum(1 for a,b in zip(vv,vv[1:]) if a!=b)
  ev2=[sp.sign(sp.N(f.subs(s,hi),50)) for f in seq]; v2=[x for x in ev2 if x!=0]; var2=sum(1 for a,b in zip(v2,v2[1:]) if a!=b)
  return var,var2,len(seq)
 print('Sturm variations P',variations(P.sqf_part().as_expr()))
 print('Sturm variations Q',variations(Q.sqf_part().as_expr()))
 print('P(lo),P(hi)>0?',P.eval(lo)>0,P.eval(hi)>0,'Q(lo),Q(hi)>0?',Q.eval(lo)>0,Q.eval(hi)>0)