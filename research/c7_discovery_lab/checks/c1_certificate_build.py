#!/usr/bin/env python3
# Canonical C1 n=2 exact certificate artifact.
import pickle, sympy as sp, json, pathlib
HERE=pathlib.Path(__file__).resolve().parent; s=sp.symbols('s')
def load(fn):
 z=pickle.loads((HERE/fn).read_bytes()); T=z['T']; rec=z['rec']; P=sum(sp.Rational(a,b)*s**i for i,(a,b) in enumerate(rec[:T+1])); Q=sum(sp.Rational(a,b)*s**i for i,(a,b) in enumerate(rec[T+1:])); return T,sp.Poly(sp.cancel(P),s),sp.Poly(sp.cancel(Q),s)
def coeff_list(poly):
 return [[int(c.p),int(c.q)] for c in poly.all_coeffs()]  # high to low
out={}
spec=[('S21','c1_crt60_S21.pkl',sp.Rational(5549,10000),sp.Rational(5636,10000)),('S20','c1_crt20_S20.pkl',sp.Rational(5635,10000),sp.Rational(3,5))]
for nm,fn,lo,hi in spec:
 T,P,Q=load(fn); mid=(lo+hi)/2
 flipped=False
 if Q.eval(mid)<0: P=-P; Q=-Q; flipped=True
 ps=P.as_expr(); qs=Q.as_expr()
 def sturm_variations(expr):
  seq=sp.sturm(expr,s); vals=[]
  for f in seq:
   val=f.subs(s,lo); sg=sp.sign(val); vals.append(int(sg))
  vv=[x for x in vals if x]; return sum(1 for a,b in zip(vv,vv[1:]) if a!=b)
 def sturm_variations_hi(expr):
  seq=sp.sturm(expr,s); vals=[]
  for f in seq:
   val=f.subs(s,hi); sg=sp.sign(val); vals.append(int(sg))
  vv=[x for x in vals if x]; return sum(1 for a,b in zip(vv,vv[1:]) if a!=b)
 out[nm]=dict(T=T,flipped=flipped,interval=['%d/%d'%(lo.p,lo.q),'%d/%d'%(hi.p,hi.q)],interval_floats=[float(lo),float(hi)],degP=P.degree(),degQ=Q.degree(),P_lo=str(P.eval(lo)),P_hi=str(P.eval(hi)),Q_lo=str(Q.eval(lo)),Q_hi=str(Q.eval(hi)),P_roots_sqf=int(P.sqf_part().count_roots(lo,hi)),Q_roots_sqf=int(Q.sqf_part().count_roots(lo,hi)),sturm_var_P=[sturm_variations(P.sqf_part().as_expr()),sturm_variations_hi(P.sqf_part().as_expr())],sturm_var_Q=[sturm_variations(Q.sqf_part().as_expr()),sturm_variations_hi(Q.sqf_part().as_expr())],P_coeffs_high_to_low=coeff_list(P),Q_coeffs_high_to_low=coeff_list(Q),P_factored=str(sp.factor(P.as_expr())),Q_factored=str(sp.factor(Q.as_expr())))
 print(nm,'deg',P.degree(),Q.degree(),'roots',out[nm]['P_roots_sqf'],out[nm]['Q_roots_sqf'],'var',out[nm]['sturm_var_P'],out[nm]['sturm_var_Q'],'flipped',flipped,flush=True)
 (HERE/'c1_n2_certificate.json').write_text(json.dumps(out,indent=2))
 print('written',HERE/'c1_n2_certificate.json',flush=True)