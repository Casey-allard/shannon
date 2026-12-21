import json, math, numpy as np
from scipy.optimize import linprog
G=json.load(open('gate_invariants.json'))
P=json.load(open('poset_invariants.json'))
# features
feats=['theta','theta_bar','alpha','alpha_bar','chibarf','chibarf_bar','n']
def logs(d):
    return np.array([math.log(d[f]) for f in feats])
L={k:logs(v) for k,v in G.items()}
PL={k:logs(v) for k,v in P.items()}
lnth=math.log(G['C7']['theta'])
order=['Kbar_2','Kbar_3','Kbar_4','C5','C7','Cbar7','C5_sq','C7_sq','C7_x_Cbar7']
A=[]; b=[]
# Kbar constraints: -L e <= -ln m
for m in (2,3,4):
    A.append(-L[f'Kbar_{m}']); b.append(-math.log(m))
# C5 >= sqrt5
A.append(-L['C5']); b.append(-0.5*math.log(5))
# submultiplicativity
A.append(L['C5_sq']-2*L['C5']); b.append(0)
A.append(L['C7_sq']-2*L['C7']); b.append(0)
A.append(L['C7_x_Cbar7']-L['C7']-L['Cbar7']); b.append(0)
# complement >= ln7
A.append(-(L['C7']+L['Cbar7'])); b.append(-math.log(7))
# Cbar7 > ln(theta_bar): L e >= ln(theta_bar)+eps
A.append(-L['Cbar7']); b.append(-math.log(G['Cbar7']['theta'])-1e-9)
# C7 objective: maximize lnth - L_C7 e => minimize L_C7 e
c=L['C7']
res=linprog(c, A_ub=np.array(A), b_ub=np.array(b), bounds=[(-10,10)]*len(feats), method='highs')
print('status',res.status,res.message)
if res.success:
    e=res.x
    print('exponents:')
    for f,ei in zip(feats,e): print(f'  {f:12s} {ei:+.6f}')
    print('value C7', math.exp(L['C7']@e), 'theta',G['C7']['theta'],'margin',G['C7']['theta']-math.exp(L['C7']@e))
    print('gate values:')
    for k in order:
        print(f'  {k:12s} {math.exp(L[k]@e):.9f}')
    # poset monotonicity check
    rels=[('K2','P6'),('K2','C5'),('K2','C7'),('K2','Cbar7'),('K2','C9'),('K2','Pet'),
          ('P6','C7'),('P6','C9'),('P6','Pet'),('C5','P6'),('C5','C7'),('C5','C9'),('C5','Pet'),
          ('C7','C9'),('C7','Pet'),('Cbar7','P6'),('Cbar7','C5'),('Cbar7','C7'),('Cbar7','C9'),('Cbar7','Pet')]
    vals={k:math.exp(PL[k]@e) for k in PL}
    print('poset values:', {k:round(v,6) for k,v in vals.items()})
    bad=[(a,bb,vals[a],vals[bb]) for a,bb in rels if vals[a]>vals[bb]+1e-9]
    print('P4 uniform violations:',bad[:10],'count',len(bad))
