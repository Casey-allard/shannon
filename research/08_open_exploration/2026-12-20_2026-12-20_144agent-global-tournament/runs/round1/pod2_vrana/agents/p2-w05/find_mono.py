import json, math, numpy as np
from scipy.optimize import linprog
with open('gate_invariants.json') as f: G=json.load(f)
with open('poset_invariants.json') as f: P=json.load(f)
feats=['theta','theta_bar','alpha','alpha_bar','n']
L={k:np.array([math.log(v[f]) for f in feats]) for k,v in G.items()}
PL={k:np.array([math.log(v[f]) for f in feats]) for k,v in P.items()}
rels=[('K2','P6'),('K2','C5'),('K2','C7'),('K2','Cbar7'),('K2','C9'),('K2','Pet'),
      ('P6','C7'),('P6','C9'),('P6','Pet'),('C5','P6'),('C5','C7'),('C5','C9'),('C5','Pet'),
      ('C7','C9'),('C7','Pet'),('Cbar7','P6'),('Cbar7','C5'),('Cbar7','C7'),('Cbar7','C9'),('Cbar7','Pet')]
A=[]; b=[]
def add(row, rhs): A.append(row); b.append(rhs)
for m in (2,3,4):
    add(-L[f'Kbar_{m}'], -math.log(m)-1e-6)
add(-L['C5'], -0.5*math.log(5)-1e-6)
add(L['C5_sq']-2*L['C5'], -1e-7)
add(L['C7_sq']-2*L['C7'], -1e-7)
add(L['C7_x_Cbar7']-L['C7']-L['Cbar7'], -1e-7)
add(-(L['C7']+L['Cbar7']), -math.log(7)-1e-6)
add(-L['Cbar7'], -math.log(G['Cbar7']['theta'])-1e-5)
add(L['C7'], math.log(G['C7']['theta'])-0.01)
for a,bb in rels: add(PL[a]-PL[bb], -1e-7)
# also try no poset vs poset
for use_poset in [True, False]:
    AA=[]; bb2=[]
    for i,(row,rhs) in enumerate(zip(A,b)):
        AA.append(row); bb2.append(rhs)
    if not use_poset:
        # drop last 20 poset constraints
        AA=AA[:-20]; bb2=bb2[:-20]
    # vars e(5), t(5); minimize sum t
    nv=10
    c=np.array([0]*5+[1]*5,float)
    Aub=[]; bub=[]
    for row,rhs in zip(AA,bb2):
        Aub.append(np.concatenate([row,np.zeros(5)])); bub.append(rhs)
    # e_i - t_i <=0, -e_i - t_i <=0
    for i in range(5):
        r=np.zeros(nv); r[i]=1; r[5+i]=-1; Aub.append(r); bub.append(0)
        r=np.zeros(nv); r[i]=-1; r[5+i]=-1; Aub.append(r); bub.append(0)
    res=linprog(c, A_ub=np.array(Aub), b_ub=np.array(bub), bounds=[(None,None)]*nv if False else [(None,None)]*5+[(0,None)]*5, method='highs')
    print('use_poset',use_poset,'status',res.status,res.message)
    if res.success:
        e=res.x[:5]
        print(' e=',{f:round(float(x),6) for f,x in zip(feats,e)},'L1',res.fun)
        vals={k:math.exp(L[k]@e) for k in G}
        print(' gate',{k:round(v,7) for k,v in vals.items()})
        pvals={k:math.exp(PL[k]@e) for k in P}
        bad=[(a,bb,pvals[a],pvals[bb]) for a,bb in rels if pvals[a]>pvals[bb]+1e-9]
        print(' P4 viol',bad)
        print(' poset vals',{k:round(v,5) for k,v in pvals.items()})
