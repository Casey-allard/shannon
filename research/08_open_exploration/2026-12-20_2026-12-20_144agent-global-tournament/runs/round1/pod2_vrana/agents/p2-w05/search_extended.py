import json, math, numpy as np
from scipy.optimize import linprog
with open('gate_invariants.json') as f: G=json.load(f)
with open('poset_invariants.json') as f: P=json.load(f)
feats=['theta','theta_bar','alpha','alpha_bar','chibarf','chibarf_bar','n']
L={k:np.array([math.log(v[f]) for f in feats]) for k,v in G.items()}
PL={k:np.array([math.log(v[f]) for f in feats]) for k,v in P.items()}
rels=[('K2','P6'),('K2','C5'),('K2','C7'),('K2','Cbar7'),('K2','C9'),('K2','Pet'),
      ('P6','C7'),('P6','C9'),('P6','Pet'),('C5','P6'),('C5','C7'),('C5','C9'),('C5','Pet'),
      ('C7','C9'),('C7','Pet'),('Cbar7','P6'),('Cbar7','C5'),('Cbar7','C7'),('Cbar7','C9'),('Cbar7','Pet')]
def run(feats, extra_validity=(), use_poset=True, use_gate=True, bound=30):
    L={k:np.array([math.log(v[f]) for f in feats]) for k,v in G.items()}
    PL={k:np.array([math.log(v[f]) for f in feats]) for k,v in P.items()}
    A=[]; b=[]
    def add(row,rhs): A.append(np.array(row,float)); b.append(float(rhs))
    if use_gate:
        for m in (2,3,4): add(-L[f'Kbar_{m}'], -math.log(m))
        add(-L['C5'], -0.5*math.log(5))
        add(L['C5_sq']-2*L['C5'], 0)
        add(L['C7_sq']-2*L['C7'], 0)
        add(L['C7_x_Cbar7']-L['C7']-L['Cbar7'], 0)
        add(-(L['C7']+L['Cbar7']), -math.log(7)+1e-9)
        add(-L['Cbar7'], -math.log(G['Cbar7']['theta'])-1e-9)
    if use_poset:
        for a,bb in rels: add(PL[a]-PL[bb], 0)
    for k in extra_validity:
        d=P[k] if k in P else G[k]
        row=np.array([math.log(d[f]) for f in feats]); add(-row, -math.log(d['alpha']))
    c=np.array([0.0]*len(feats))
    res=linprog(L['C7'] if use_gate else c, A_ub=np.array(A), b_ub=np.array(b), bounds=[(-bound,bound)]*len(feats), method='highs')
    return res,L,PL
for extra in [(),('K2',),('P6',),('K2','P6'),('K2','P6','C5','C7','Cbar7','C9','Pet')]:
    res,L,PL=run(feats,extra)
    print('extra_validity',extra,'status',res.status,res.message)
    if res.success:
        e=res.x; print('  e=',{f:round(float(x),3) for f,x in zip(feats,e)},'C7',math.exp(L['C7']@e))
# restricted composition-only features theta,theta_bar,alpha,alpha_bar,n
for extra in [(),('K2','P6')]:
    res,L,PL=run(['theta','theta_bar','alpha','alpha_bar','n'],extra)
    print('restricted extra',extra,'status',res.status,res.message)
    if res.success:
        e=res.x; print('  e=',{f:round(float(x),3) for f,x in zip(feats[:0]+['theta','theta_bar','alpha','alpha_bar','n'],e)},'C7',math.exp(L['C7']@e))
