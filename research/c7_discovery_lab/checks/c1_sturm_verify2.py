import pickle, sympy as sp, pathlib
import c1_modular as cm
HERE=pathlib.Path(__file__).resolve().parent; s=sp.symbols('s')
def load(fn):
 z=pickle.load(open(HERE/fn,'rb')); T=z['T']; rec=z['rec']; P=sum(sp.Rational(a,b)*s**i for i,(a,b) in enumerate(rec[:T+1])); Q=sum(sp.Rational(a,b)*s**i for i,(a,b) in enumerate(rec[T+1:])); return sp.Poly(sp.cancel(P),s),sp.Poly(sp.cancel(Q),s)
def evmod(poly,x,p):
 acc=0
 for c in poly.all_coeffs():
  num,den=c.as_numer_denom(); acc=(acc*x+(int(num)%p)*pow(int(den)%p,p-2,p))%p
 return acc
for nm,fn in [('S21','c1_crt60_S21.pkl'),('S20','c1_crt20_S20.pkl')]:
 P,Q=load(fn); print(nm,'deg',P.degree(),Q.degree(),'gcd',sp.gcd(P.as_expr(),Q.as_expr()),flush=True)
 print('sqf P',[(sp.degree(f[0],s),f[1]) for f in sp.sqf_list(P.as_expr())[1]],flush=True)
 print('sqf Q',[(sp.degree(f[0],s),f[1]) for f in sp.sqf_list(Q.as_expr())[1]],flush=True)
 print('gcd P Pprime',sp.gcd(P.as_expr(),P.diff(s).as_expr()),flush=True)
 # >260 point modular identity test
 p=cm.PRIME; mism=0; cnt=0
 for x in range(31,1500):
  y=cm.c1_mod(cm.S21 if nm=='S21' else cm.S20,x,p)
  if y is None: continue
  cnt+=1
  if (evmod(P,x,p)-y*evmod(Q,x,p))%p: mism+=1; print('mismatch at',x); break
 print(nm,'mod test count',cnt,'mismatches',mism,flush=True)