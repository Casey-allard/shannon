import itertools, json, math, sys
from qh_common import *
B=B_LINES[0]; S0set=S0(B); verts=verts2()
with open('outputs/q2_ils.json') as f: d=json.load(f)
pts=[(tuple(p[0]),tuple(p[1])) for p in d['points']]
print("loaded",len(pts),"points; distinct",len(set(pts)))
# direct re-verification of pairwise Q^2 independence
ok=True; bad=[]
for i in range(len(pts)):
    for j in range(i+1,len(pts)):
        d0=tuple((pts[j][0][t]-pts[i][0][t])%7 for t in range(2))
        d1=tuple((pts[j][1][t]-pts[i][1][t])%7 for t in range(2))
        if d0 in S0set and d1 in S0set:
            ok=False; bad.append((i,j))
print("Q^2 independent verified:",ok,"bad pairs",bad[:3])
# projection analysis: is it a product?
Aproj=set(p[0] for p in pts); Bproj=set(p[1] for p in pts)
print("projection sizes",len(Aproj),len(Bproj),"product size",len(Aproj)*len(Bproj),"is product:",len(pts)==len(Aproj)*len(Bproj) and all((a,b) in set(pts) for a in Aproj for b in Bproj))
# lift to C7^6: quotient vertex (x,y) corresponds coset of H=< (1,b,c)>.
# Lift each quotient point (u=(u0,u1),v=(v0,v1)) to all 49 pairs of coset representatives in Z7^3 x Z7^3.
Bvec=B
def lift_word(u,v,t0,t1):
    # representative with coord0=0: (0,u0,u1) then + t*B
    u0,u1=u; v0,v1=v
    w0=tuple(( (0 if k==0 else (u0 if k==1 else u1)) + t0*Bvec[k])%7 for k in range(3))
    w1=tuple(( (0 if k==0 else (v0 if k==1 else v1)) + t1*Bvec[k])%7 for k in range(3))
    return w0+w1
words=[]
for u,v in pts:
    for t0 in range(7):
        for t1 in range(7):
            words.append(lift_word(u,v,t0,t1))
words=list(set(words))
print("lifted size",len(words))
# exact independence check of lifted code
bad=0
for i in range(len(words)):
    wi=words[i]
    for j in range(i+1,len(words)):
        wj=words[j]
        if all(((wj[k]-wi[k])%7) in (0,1,6) for k in range(6)):
            bad+=1; break
    if bad: break
print("lifted code independent:",bad==0,"bad",bad)
rate=len(words)**(1/6)
print("lifted rate 980^(1/6) =",rate,"; sqrt20 =",math.sqrt(20))
# alpha(Q^3) lower bounds
# 80 = 20 * 4 via product; use explicit 4-set of Q from MILP
# obtain a 4-set by exact quick enumeration
four=None
for comb in itertools.combinations(range(49),4):
    p=[verts[k] for k in comb]
    if all(not ((((p[j][0]-p[i][0])%7,(p[j][1]-p[i][1])%7) in S0set)) for i in range(4) for j in range(i+1,4)):
        four=p; break
print("found independent 4-set",four)
# product W2 x four in Q^3: points ((a,b), c) where (a,b) in pts and c in four
W3=[(p[0],p[1],c) for p in pts for c in four]
# verify independence in Q^3: difference (d1,d2,d3) forbidden iff all three d in S0 and not all zero
ok3=True
for i in range(len(W3)):
    for j in range(i+1,len(W3)):
        ds=[]
        for block_i in range(3):
            a=W3[i][block_i]; b=W3[j][block_i]
            ds.append(tuple((b[t]-a[t])%7 for t in range(2)))
        if all(dd in S0set for dd in ds):
            ok3=False; break
    if not ok3: break
print("product W2 x 4-set size",len(W3),"independent in Q^3:",ok3,"rate 80^(1/3)=",80**(1/3))
thetaQ=7**0 # placeholder
import numpy as np
# theta(Q)=theta(C7)^3/7
th7=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7)); thQ=th7**3/7
print("theta(Q)=",thQ,"theta(Q)^2=",thQ**2,"floor thetaQ^2=",math.floor(thQ**2),"theta(Q)^3=",thQ**3,"floor=",math.floor(thQ**3))
print("Theta(Q)>=sqrt20=",math.sqrt(20),"gap to theta(Q)=",thQ-math.sqrt(20))
# linear lines n=2 and n=3
S0n=set(S0set)
for n in [2,3]:
    dim=2*n
    count=0; examples=[]
    seen=set()
    for vec in itertools.product(range(7),repeat=dim):
        if all(x==0 for x in vec): continue
        # normalize first nonzero coordinate to 1
        for i,x in enumerate(vec):
            if x!=0:
                inv=pow(x,-1,7)
                nv=tuple((t*inv)%7 for t in vec)
                break
        if nv in seen: continue
        seen.add(nv)
        # check all multiples
        ok=True
        for mult in range(1,7):
            mv=tuple((mult*x)%7 for x in nv)
            blocks=[tuple(mv[2*k:2*k+2]) for k in range(n)]
            if all(bl in S0n for bl in blocks):
                ok=False; break
        if ok:
            count+=1
            if len(examples)<3: examples.append(nv)
    print(f"n={n}: lines in F7^{dim} avoiding S0^n: {count} / {(7**dim-1)//6}; examples {examples}")
with open('outputs/verify_q2_20.json','w') as f:
    json.dump({'size':len(pts),'independent_Q2':ok,'lifted_size':len(words),'lifted_independent':bad==0,'lift_rate':rate,'is_product':len(pts)==len(Aproj)*len(Bproj),'W3_size':len(W3),'W3_independent':ok3,'W3_rate':80**(1/3),'thetaQ':thQ,'sqrt20':math.sqrt(20),'floor_thetaQ2':math.floor(thQ**2),'floor_thetaQ3':math.floor(thQ**3)},f,indent=1)
