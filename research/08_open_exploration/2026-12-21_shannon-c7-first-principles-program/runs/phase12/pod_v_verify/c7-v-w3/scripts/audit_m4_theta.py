#!/usr/bin/env python3
"""Independent audit of m=4 independent-line quotients Q_H=C7^⊠4/H:
enumerate 400 lines, filter H∩D4={0}, signed-perm orbits; build quotient Cay(F7^3,S),
spectrum, Delsarte/Lovasz theta LP; compare target theta(C7)^4/7."""
import itertools,math,json,os,time
import numpy as np
from scipy.optimize import linprog
P=7; D4=[tuple(x%P for x in d) for d in itertools.product((-1,0,1),repeat=4)]
D4set=set(D4)
def canon_line(v):
    v=tuple(x%P for x in v)
    for x in v:
        if x: inv=pow(x,-1,P); return tuple((inv*y)%P for y in v)
perms=list(itertools.permutations(range(4))); signs=list(itertools.product((1,6),repeat=4))
def orbit(v):
    return {canon_line(tuple((sg[i]*v[perm[i]])%P for i in range(4))) for perm in perms for sg in signs}
lines=sorted({canon_line(v) for v in itertools.product(range(P),repeat=4) if any(v)})
indep=[]; hit=[]
for v in lines:
    ok=all(tuple((c*x)%P for x in v) not in D4set for c in range(1,P))
    (indep if ok else hit).append(v)
unseen=set(indep); orbs=[]
while unseen:
    v=min(unseen); o=orbit(v); orbs.append((v,len(o))); unseen-=o
orbs.sort()
out={'n_lines':len(lines),'n_independent':len(indep),'n_hit':len(hit),'n_orbits':len(orbs),'orbits':[]}
theta7=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7)); target=theta7**4/7
print('lines',len(lines),'indep',len(indep),'hit',len(hit),'orbits',len(orbs),'target',target,flush=True)
def quotient(v):
    k=next(i for i,x in enumerate(v) if x!=0); inv=pow(v[k],-1,P); inds=[i for i in range(4) if i!=k]
    S=sorted({tuple((d[i]-d[k]*v[i]*inv)%P for i in inds) for d in D4 if any(d)})
    return S
for oi,(v,size) in enumerate(orbs):
    S=quotient(v); Sset=set(S); N=343
    V=list(itertools.product(range(7),repeat=3)); idx={x:i for i,x in enumerate(V)}
    # spectrum by characters
    vals=[]
    for ch in V:
        vals.append(sum(math.cos(2*math.pi*((ch[0]*s[0]+ch[1]*s[1]+ch[2]*s[2])%7)/7) for s in S))
    vals=np.array(vals)
    # theta LP using pair reps; chars in dual group F7^3 identified
    pairs=[]; seen=set()
    for ch in V:
        if ch==(0,0,0): continue
        neg=tuple((-x)%7 for x in ch)
        if ch in seen or neg in seen: continue
        seen.add(ch); seen.add(neg); pairs.append(ch)
    m=1+len(pairs); rows=[[1.0]*m]; rhs=[1.0]
    # constraints for each distinct neighbor s: v0+sum y cos(2pi ch.s)=0
    for s in S:
        row=[1.0]
        for ch in pairs:
            row.append(math.cos(2*math.pi*((ch[0]*s[0]+ch[1]*s[1]+ch[2]*s[2])%7)/7))
        rows.append(row); rhs.append(0.0)
    Aeq=np.array(rows); beq=np.array(rhs); c=np.zeros(m); c[0]=-1.0
    res=linprog(c,A_eq=Aeq,b_eq=beq,bounds=[(0.0,None)]*m,method='highs')
    th=float(N*res.x[0]) if res.success else None
    rec={'orbit':oi,'rep':list(v),'orbit_size':size,'degree':len(S),'S_size':len(S),'theta':th,'theta_minus_target':None if th is None else th-target,'theta_tight':bool(th is not None and abs(th-target)<1e-6),'spec_min':float(vals.min()),'spec_max':float(vals.max()),'lp_status':res.message}
    out['orbits'].append(rec); print(oi,v,'size',size,'degree',len(S),'theta',th,'tight',rec['theta_tight'],'spec',rec['spec_min'],rec['spec_max'],flush=True)
out['theta_target']=target
out['theta_tight_orbits']=[r['orbit'] for r in out['orbits'] if r['theta_tight']]
out['note']='Independent line enumeration: 400 lines, 360 independent (H∩D4={0}), 40 hit; signed-perm orbits=8. Quotient connection S=pi(D4\\{0}) has collisions so degrees vary62..80. Theta LP as Delsarte on quotient characters. Target theta(C7)^4/7; tight orbits determined by LP.'
json.dump(out,open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','outputs','audit_m4_theta.json'),'w'),indent=1)
print('tight',out['theta_tight_orbits'])
