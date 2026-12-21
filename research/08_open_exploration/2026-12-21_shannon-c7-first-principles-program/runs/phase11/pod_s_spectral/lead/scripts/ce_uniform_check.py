#!/usr/bin/env python3
import math, json
theta=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7)); u=1/(2*math.cos(math.pi/7))
def h(t): return -t*math.log(t)-(1-t)*math.log(1-t) if 0<t<1 else 0.0
Lam=2*u/(1+2*u)
out={'theta':theta,'u1':u,'Lambda_uniform':Lam,'ln1_u':math.log(1/u),'rows':[]}
for n in range(1,6):
    t=(theta/7)**n
    ce=h(t)-n*Lam*math.log(1/u)
    gap=n*(math.log(7)-math.log(theta))
    out['rows'].append({'n':n,'t':t,'h(t)':h(t),'nLambda_ln1u':n*Lam*math.log(1/u),'CE_RHS':ce,'actual_gap_HminusL':gap,'CE_negative':ce<0})
out['conclusion']='CE RHS negative for n>=2 at uniform p=1/7^n in P_n; CE->-infinity; diagonal-atom CE bound cannot prove positivity of entropy gap.'
with open('outputs/ce_uniform_check.json','w') as f: json.dump(out,f,indent=1)
print(json.dumps(out,indent=1))
