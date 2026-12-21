import json, math, numpy as np
from scipy.optimize import linprog
with open('gate_invariants.json') as f: G=json.load(f)
with open('poset_invariants.json') as f: P=json.load(f)
def solve(feats, use_poset=True, bound=20):
    L={k:np.array([math.log(v[f]) for f in feats]) for k,v in G.items()}
    PL={k:np.array([math.log(v[f]) for f in feats]) for k,v in P.items()}
    rels=[('K2','P6'),('K2','C5'),('K2','C7'),('K2','Cbar7'),('K2','C9'),('K2','Pet'),
          ('P6','C7'),('P6','C9'),('P6','Pet'),('C5','P6'),('C5','C7'),('C5','C9'),('C5','Pet'),
          ('C7','C9'),('C7','Pet'),('Cbar7','P6'),('Cbar7','C5'),('Cbar7','C7'),('Cbar7','C9'),('Cbar7','Pet')]
    A=[]; b=[]
    for m in (2,3,4):
        A.append(-L[f'Kbar_{m}']); b.append(-math.log(m))
    A.append(-L['C5']); b.append(-0.5*math.log(5))
    A.append(L['C5_sq']-2*L['C5']); b.append(0)
    A.append(L['C7_sq']-2*L['C7']); b.append(0)
    A.append(L['C7_x_Cbar7']-L['C7']-L['Cbar7']); b.append(0)
    A.append(-(L['C7']+L['Cbar7'])); b.append(-math.log(7))
    A.append(-L['Cbar7']); b.append(-math.log(G['Cbar7']['theta'])-1e-9)
    if use_poset:
        for a,bb in rels: A.append(PL[a]-PL[bb]); b.append(0)
    res=linprog(L['C7'], A_ub=np.array(A), b_ub=np.array(b), bounds=[(-bound,bound)]*len(feats), method='highs')
    print('feats',feats,'use_poset',use_poset,'status',res.status,res.message)
    if res.success:
        e=res.x
        print(' e=',{f:round(float(x),4) for f,x in zip(feats,e)})
        vals={k:math.exp(L[k]@e) for k in G}
        print(' gate',{k:round(v,6) for k,v in vals.items()})
        pvals={k:math.exp(PL[k]@e) for k in P}
        bad=[(a,bb) for a,bb in rels if pvals[a]>pvals[bb]+1e-9]
        print(' P4 viol',bad)
solve(['theta','theta_bar','n'])
solve(['theta','theta_bar','alpha','alpha_bar','n'])
solve(['theta','theta_bar','alpha','alpha_bar','chibarf','chibarf_bar','n'])
solve(['theta','theta_bar','alpha','alpha_bar','omega','omega_bar','n'])
