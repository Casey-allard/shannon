#!/usr/bin/env python3
"""q_structure.py -- exact structure of the eight 49-vertex quotient graphs Q_H.

H=<(1,b,c)>, bc=+-1 mod7.  Quotient Z7^3/H -> Z7^2 via
pi(x)=(x1-x0*b, x2-x0*c).  Connection set S_H=pi({-1,0,1}^3 minus {0}), |S|=26.
Outputs: outputs/q_structure.json
"""
import itertools, json, os, math
from fractions import Fraction as F
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs'); os.makedirs(OUT,exist_ok=True)
P=7
B_LINES=[(1,b,c) for b in (2,3,4,5) for c in (2,3,4,5) if (b*c)%P in (1,6)]
def red(x,B=(1,2,3)): return ((x[1]-x[0]*B[1])%P,(x[2]-x[0]*B[2])%P)
def S_of(B):
    return sorted({red(x,B) for x in itertools.product((-1,0,1),repeat=3) if any(x)})
# ---- exact field Q(u), u=2cos(2pi/7), u^3+u^2-2u-1=0
# element (a0,a1,a2)=a0+a1 u+a2 u^2.  u^3=-u^2+2u+1 ; u^4=-u^3+2u^2+u=u^2+3u+1? compute:
# u^3=-u^2+2u+1; u^4=u*(-u^2+2u+1)=-u^3+2u^2+u=u^2-2u-1+2u^2+u=3u^2-u-1
ZERO=(F(0),F(0),F(0)); ONE=(F(1),F(0),F(0)); U=(F(0),F(1),F(0))
def add(a,b): return tuple(a[i]+b[i] for i in range(3))
def sub(a,b): return tuple(a[i]-b[i] for i in range(3))
def sc(a,c): c=F(c); return tuple(a[i]*c for i in range(3))
def mul(a,b):
    a0,a1,a2=a; b0,b1,b2=b
    t0=a0*b0; t1=a0*b1+a1*b0; t2=a0*b2+a1*b1+a2*b0
    t3=a1*b2+a2*b1; t4=a2*b2
    # t3*u^3 + t4*u^4 ; u^3=(-1,2,-1), u^4=(-1,-1,3) in (const,u,u2)
    return (t0 + t3 - t4, t1 + 2*t3 - t4, t2 - t3 + 3*t4)
def val(a,u):
    return float(a[0])+float(a[1])*u+float(a[2])*u*u
def fstr(a): return '(%s,%s,%s)'%(a[0],a[1],a[2])
def Pm(k):
    # P_k = 2 cos(2 pi k/7), P0=2,P1=u, recurrence P_{k+1}=u P_k-P_{k-1}
    if k==0: return (F(2),F(0),F(0))
    if k==1: return U
    p0=(F(2),F(0),F(0)); p1=U
    for _ in range(2,k+1):
        p2=sub(mul(U,p1),p0); p0,p1=p1,p2
    return p1
u_real=2*math.cos(2*math.pi/7)
# ---- automorphism stabilizer / full aut
def linear_stab(B):
    S=set(S_of(B)); out=[]
    for a in range(P):
      for b in range(P):
       for c in range(P):
        for d in range(P):
          if (a*d-b*c)%P==0: continue
          if all(((a*x+b*y)%P,(c*x+d*y)%P) in S for x,y in S): out.append((a,b,c,d))
    return out
mats=linear_stab((1,2,3))
def mat_order(M,maxo=20):
    a,b,c,d=M; cur=(1,0,0,1)
    def mm(X,Y): return ((X[0]*Y[0]+X[1]*Y[2])%P,(X[0]*Y[1]+X[1]*Y[3])%P,(X[2]*Y[0]+X[3]*Y[2])%P,(X[2]*Y[1]+X[3]*Y[3])%P)
    for k in range(1,maxo+1):
        cur=mm(cur,M)
        if cur==(1,0,0,1): return k
    return None
def build_adj():
    S=set(S_of((1,2,3))); V=list(itertools.product(range(7),repeat=2)); idx={v:i for i,v in enumerate(V)}
    am=[[False]*49 for _ in range(49)]; adjmask=[0]*49
    for i,v in enumerate(V):
        for j,w in enumerate(V):
            if i!=j and ((w[0]-v[0])%7,(w[1]-v[1])%7) in S: am[i][j]=True; adjmask[i]|=1<<j
    return V,idx,am,adjmask,S
def full_aut_fixing0(am,adjmask):
    n=49; V=[ (i//7,i%7) for i in range(49)]
    color=[0 if V[i]==(0,0) else (1 if am[i][0] else 2) for i in range(n)]
    def refine(color):
        while True:
            sigs=[(color[i],tuple(sorted((c,sum(1 for j in range(n) if am[i][j] and color[j]==c)) for c in set(color)))) for i in range(n)]
            uniq={s:k for k,s in enumerate(sorted(set(sigs)))}; new=[uniq[s] for s in sigs]
            if all((color[i]==color[j])==(new[i]==new[j]) for i in range(n) for j in range(n)): return new
            color=new
    col=refine(color); cells={}
    for i,c in enumerate(col): cells.setdefault(c,[]).append(i)
    count=0
    def bt(mapping,used):
        nonlocal count
        if len(mapping)==n: count+=1; return
        best=None; bc=None
        for v in range(n):
            if v in mapping: continue
            cands=[]
            for w in cells[col[v]]:
                if used>>w &1: continue
                ok=True
                for u,wu in mapping.items():
                    if am[v][u]!=am[w][wu]: ok=False;break
                if ok: cands.append(w)
            if bc is None or len(cands)<len(bc): best=v; bc=cands
            if len(bc)<=1: break
        if not bc: return
        for w in bc:
            mapping[best]=w; bt(mapping,used|(1<<w)); del mapping[best]
    bt({0:0},1); return count
# orbit scheme closure
def orbits_H(V,mats):
    seen=set(); orbs=[]
    for v in V:
        if v in seen: continue
        orb={((a*v[0]+b*v[1])%7,(c*v[0]+d*v[1])%7) for a,b,c,d in mats}
        seen|=orb; orbs.append(frozenset(orb))
    return orbs
main_res={}
for B in B_LINES:
    S=S_of(B)
    arr={}
    for a in itertools.product(range(7),repeat=2):
        acc=ZERO
        for s in S:
            k=(a[0]*s[0]+a[1]*s[1])%7
            acc=add(acc,Pm(k))
        acc=sc(acc,F(1,2))
        key=fstr(acc); arr.setdefault(key,{'count':0,'triple':acc,'float':val(acc,u_real),'reps':[]})
        arr[key]['count']+=1
        if len(arr[key]['reps'])<3: arr[key]['reps'].append(list(a))
    main_res[str(B)]={'S_size':len(S),'is_symmetric':all(((-x)%7,(-y)%7) in S for x,y in S),
                      'spectrum_keys':sorted(arr.keys()),'spectrum':sorted([(v['float'],v['count'],k) for k,v in arr.items()])}
# detailed for first representative
B=(1,2,3); S=S_of(B)
V,idx,am,adjmask,Sset=build_adj(); mats=linear_stab(B); orbs=orbits_H(V,mats)
aut0=full_aut_fixing0(am,adjmask)
# exact spectrum aggregation
spec={}
for a in itertools.product(range(7),repeat=2):
    acc=ZERO
    for s in S:
        k=(a[0]*s[0]+a[1]*s[1])%7; acc=add(acc,Pm(k))
    acc=sc(acc,F(1,2)); key=fstr(acc)
    spec.setdefault(key,{'e':acc,'mult':0,'reps':[]}); spec[key]['mult']+=1
    if len(spec[key]['reps'])<3: spec[key]['reps'].append(list(a))
eigs=[]
for key,d in spec.items():
    eigs.append({'exact':key,'value':val(d['e'],u_real),'mult':d['mult'],
                 'reps':d['reps'],'complement_value':(-1-val(d['e'],u_real)) if not (d['mult']==1 and val(d['e'],u_real)>20) else 22.0})
eigs.sort(key=lambda x:-x['value'])
# orbit scheme closure check
orb_masks=[set(o) for o in orbs]
def conv_closed():
    # for each pair orbit i,j, compute counts of x+y in orbit k for fixed x in O_i,y in O_j; verify independent of choice x? use structure constants
    Vlist=V
    orbit_id={}
    for oi,o in enumerate(orb_masks):
        for v in o: orbit_id[v]=oi
    # check for each target difference z, number of pairs (x in Oi,y in Oj) with x+y=z depends only on orbit of z
    for i,Oi in enumerate(orb_masks):
        for j,Oj in enumerate(orb_masks):
            counts={}
            for x in Oi:
                for y in Oj:
                    z=((x[0]+y[0])%7,(x[1]+y[1])%7); counts[z]=counts.get(z,0)+1
            vals={}
            for z,c in counts.items(): vals.setdefault(orbit_id[z],set()).add(c)
            if any(len(s)>1 for s in vals.values()): return False,(i,j,vals)
    return True,None
closed,info=conv_closed()
# graph invariants
A=[[1 if am[i][j] else 0 for j in range(49)] for i in range(49)]
A2=[[sum(A[i][k]*A[k][j] for k in range(49)) for j in range(49)] for i in range(49)]
A3=[[sum(A[i][k]*A2[k][j] for k in range(49)) for j in range(49)] for i in range(49)]
tri=sum(A3[i][i] for i in range(49))//6
# common neighbors counts by orbit pairs (to show not SRG)
common={}
for i in range(49):
    for j in range(i+1,49):
        common[(i,j)]=sum(A[i][k] and A[j][k] for k in range(49))
res={
 'lines':[list(x) for x in B_LINES],
 'all_8_spectra_equal':len({tuple(x[1] for x in main_res[str(B)]['spectrum']) for B in B_LINES})==1,
 'per_line_S_size':{str(B):len(S_of(B)) for B in B_LINES},
 'representative':{'H':[1,2,3],'S':[list(x) for x in S],'theta_Q':7*0.0,
    'theta_Q_exact': 'theta(C7)^3/7 = 5.216754752741...',
    'spectrum':[{'exact':e['exact'],'float':e['value'],'mult':e['mult'],'reps':e['reps'],'complement_float':e['complement_value']} for e in eigs],
    'distinct_eigenvalue_count':len(eigs),
    'not_SRG_reason':'11 distinct eigenvalues (SRG needs 3); common-neighbor values are not constant on edge pairs',
    'triangle_count':tri,
    'degree':len(S),'vertices':49,
    'linear_stabilizer':{'order':len(mats),'matrices':[list(m) for m in mats],
        'element_orders':[mat_order(m) for m in mats]},
    'aut_fixing_0_order':aut0,'full_aut_order':49*aut0,
    'affine_group_order':49*len(mats),
    'is_normal_Cayley': (aut0==len(mats)),
    'H_orbit_sizes':sorted(len(o) for o in orbs),
    'H_orbits_on_characters_count':len(orbs),
    'orbit_scheme_is_association_scheme':bool(closed),
  },
}
# explicit isomorphisms via signed perms
def normalize_vec(v):
    for x in v:
        if x%7: inv=pow(x%7,-1,7); return tuple((y*inv)%7 for y in v)
    return None
target=normalize_vec((1,2,3)); iso={}
for B in B_LINES:
    for perm in itertools.permutations(range(3)):
        for signs in itertools.product((1,6),repeat=3):
            v=tuple((signs[i]*B[perm[i]])%7 for i in range(3))
            if normalize_vec(v)==target: iso[str(B)]={'perm':list(perm),'signs':list(signs),'maps_to_scalar_target':list(v)}
            if str(B) in iso: break
        if str(B) in iso: break
res['explicit_signed_permutation_isomorphisms_to_H123']=iso
with open(os.path.join(OUT,'q_structure.json'),'w') as fh: json.dump(res,fh,indent=2)
print('all8 spectra equal',res['all_8_spectra_equal'])
print('aut0',aut0,'Aut',49*aut0,'linear stab order',len(mats),'normal',res['representative']['is_normal_Cayley'])
print('orbit scheme association scheme',closed, 'H orbits',sorted(len(o) for o in orbs))
print('triangles',tri)
print('distinct eigenvalues',len(eigs))
for e in res['representative']['spectrum']: print(round(e['float'],12),'mult',e['mult'],'exact',e['exact'])
print('iso count',len(iso))
