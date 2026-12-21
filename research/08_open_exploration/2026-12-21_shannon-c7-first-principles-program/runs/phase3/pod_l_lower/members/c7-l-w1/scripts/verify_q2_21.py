import json, math, itertools
from qh_common import *
B=B_LINES[0]; S0set=S0(B); verts=verts2(); idx={v:i for i,v in enumerate(verts)}
with open('outputs/q2_meta.json') as f: meta=json.load(f)
allowed=meta['allowed']
with open('outputs/q2_ils_cpp.json') as f: d=json.load(f)
# q2 flat indices: 0 plus allowed[g'] for g' in set_Gprime
S=[0]+[allowed[g] for g in d['set_Gprime']]
S=[int(x) for x in S]
print("set size",len(S),"distinct",len(set(S)))
def adj(i,j):
    a,b=divmod(i,49); c,e=divmod(j,49)
    da=((verts[c][0]-verts[a][0])%7,(verts[c][1]-verts[a][1])%7)
    db=((verts[e][0]-verts[b][0])%7,(verts[e][1]-verts[b][1])%7)
    return da in S0set and db in S0set
ok=all(not adj(S[i],S[j]) for i in range(len(S)) for j in range(i+1,len(S)))
print("Q^2 independent verified:",ok)
pts=[(verts[s//49],verts[s%49]) for s in S]
# lift to C7^6
def lift_point(pt):
    u,v=pt
    def reps(x):
        x0,x1=x
        return [tuple(((0 if k==0 else (x0 if k==1 else x1))+t*B[k])%7 for k in range(3)) for t in range(7)]
    return [a+b for a in reps(u) for b in reps(v)]
words=[]
for pt in pts: words.extend(lift_point(pt))
words=list(set(words))
print("lifted size",len(words))
bad=0
for i in range(len(words)):
    wi=words[i]
    for j in range(i+1,len(words)):
        wj=words[j]
        if all(((wj[k]-wi[k])%7) in (0,1,6) for k in range(6)):
            bad+=1; break
    if bad: break
print("lift independent:",bad==0)
rate=len(words)**(1/6)
print("lift rate",rate,"=",len(words),"^(1/6)")
# Q^3 lower bound 21*4
four=[(0,0),(0,2),(2,0),(4,1)]
def adjQ(a,b):
    dacc=tuple((b[t]-a[t])%7 for t in range(2)); return dacc in S0set
assert all(not adjQ(four[i],four[j]) for i in range(4) for j in range(i+1,4))
W3=[(u,v,c) for (u,v) in pts for c in four]
print("Q^3 product size",len(W3))
def forbidden3(x,y):
    for bi in range(3):
        a=x[bi]; b=y[bi]
        if tuple((b[t]-a[t])%7 for t in range(2)) not in S0set: return False
    return True
ok3=all(not forbidden3(W3[i],W3[j]) for i in range(len(W3)) for j in range(i+1,len(W3)))
print("Q^3 independent",ok3)
th7=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7)); thQ=th7**3/7
out={'size_Q2':len(S),'independent_Q2':ok,'lifted_size':len(words),'lift_rate':rate,'lift_independent':bad==0,
     'thetaQ':thQ,'thetaQ_squared':thQ**2,'upper_alphaQ2_theta_floor':math.floor(thQ**2),
     'W3_size':len(W3),'W3_independent':ok3,'W3_rate':len(W3)**(1/3),
     'ThetaQ_lower_sqrt21':math.sqrt(21),'gap':thQ-math.sqrt(21),
     'points_Q2':[[list(u),list(v)] for u,v in pts]}
with open('outputs/verify_q2_21.json','w') as f: json.dump(out,f,indent=1)
with open('outputs/q2_21set.json','w') as f: json.dump({'size':len(S),'indices_Q2':S,'points':[[list(u),list(v)] for u,v in pts]},f,indent=1)
print("thetaQ",thQ,"floor theta^2",math.floor(thQ**2),"sqrt21",math.sqrt(21),"gap",thQ-math.sqrt(21),"W3 rate",len(W3)**(1/3))
