#!/usr/bin/env python3
r"""Enumerate allowed hyperplane K lines in F7^6 (K hit zero-mode condition), signed-permutation
orbits; evaluate C_full,target,R_full,L_C0* for uniform K^perp via coset weight enumerator."""
import itertools, math, json
from pathlib import Path
P=7; u1=1/(2*math.cos(math.pi/7)); th=7/(1+2*u1); m=th**(-6); C0=0.40488174868787347; Hsize=7**5
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"; OUT.mkdir(exist_ok=True)
def canon(v):
    out=None
    for t in range(1,P):
        tv=[(t*x)%P for x in v]; absv=tuple(sorted(min(x,P-x) for x in tv))
        if out is None or absv<out: out=absv
    return out
# projective lines canonical first nonzero=1
lines=[]
for v in itertools.product(range(P),repeat=6):
    if v==(0,0,0,0,0,0): continue
    first=next(x for x in v if x); inv=pow(first,-1,P); vv=tuple((x*inv)%P for x in v)
    if vv==v: lines.append(v)
def allowed(v):
    return all(any((t*y)%P in (3,4) for y in v) for t in range(1,P))
orbits={}
for v in lines: orbits.setdefault(canon(v),[]).append(v)
allw=[(c,members[0],len(members)) for c,members in sorted(orbits.items()) if allowed(members[0])]
D6=list(itertools.product([0,1,6],repeat=6))
def eval_K(v):
    Ns=[0]*7
    for d in D6:
        if sum(v[i]*d[i] for i in range(6))%P==0: Ns[sum(1 for x in d if x!=0)]+=1
    S2=sum(Ns[a]*u1**(2*a) for a in range(7)); S1=sum(Ns[a]*a*u1**a for a in range(7))
    C=S2/(Hsize**2*m*m)              # m^-2 sum p_x p_y^2 W^2 = sum_d W_d^2/(H^2 m^2)
    target=math.log(1/u1)/m * S1/Hsize   # (ln/m) sum_d W_d a / H
    R=-math.log(C)-target; L=1-math.log(C0)-C/C0-target
    return {'Ns':Ns,'C_full':C,'target':target,'R_full':R,'L_C0':L}
res=[]
for c,v,size in allw:
    r=eval_K(v); r.update({'canon':list(c),'rep':list(v),'orbit_size':size}); res.append(r)
res.sort(key=lambda r:r['L_C0'])
vH=(1,2,3,1,2,3); h6=eval_K(vH)
out={'projective_lines':len(lines),'signed_perm_orbits':len(orbits),'allowed_orbits':len(res),'all':res,'min_L':res[0],'max_L':res[-1],
     'min_Rfull':min(r['R_full'] for r in res),'max_Rfull':max(r['R_full'] for r in res),
     'H6_eval':{'canon':list(canon(vH)),'rep':list(vH),**h6}}
with open(OUT/'01_hyperplane_K_orbits.json','w') as f: json.dump(out,f,indent=2)
print('lines',len(lines),'orbits',len(orbits),'allowed',len(res))
for r in res: print('canon',r['canon'],'size',r['orbit_size'],'C',round(r['C_full'],6),'target',round(r['target'],6),'Rfull',round(r['R_full'],6),'L',round(r['L_C0'],6))
print('H6',h6,'target expected 1.8586183573,C expected .0175382888,L .0022248112,Rfull 2.1847504978')
