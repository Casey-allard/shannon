import json, os, collections
root=os.getcwd()
with open(os.path.join(root,'seeds/d5_M367.txt')) as f: d5=[tuple(map(int,l.split())) for l in f if l.strip()]
I=set(d5); A=I
# derive rows directly from seed
with open(os.path.join(root,'seeds/d10_M134705.json')) as f: d10=json.load(f)
pts=[tuple(p) for p in d10['points']]
rows=collections.defaultdict(set)
for p in pts: rows[p[:5]].add(p[5:])
H={a for a in A if len(rows[a])==363}
E=A-H
C1=rows[next(iter(E))]
assert all(rows[e]==C1 for e in E)
B0={r for r in rows if rows[r]==E}
F={r for r in rows if len(rows[r])==9}
G=rows[next(iter(F))]
assert all(rows[f]==G for f in F)
Gp=set()
for r in rows:
    if len(rows[r])==4 and rows[r]!=E: Gp|=set(rows[r])
# Actually Gp is set of rows with size4 and fiber != E; lead says Gp={rows size4, fiber != E} (9 pts)
# Wait phrasing: Gp={rows sz4, fiber != E} (9 pts) -> yes HALF points with fiber not E.
Gp2={r for r in rows if len(rows[r])==4 and rows[r]!=E}
print('sizes H,E,C1,B0,F,G,Gp,Gp2',len(H),len(E),len(C1),len(B0),len(F),len(G),len(Gp),len(Gp2))
print('E',sorted(E));print('F',sorted(F));print('G',sorted(G));print('Gp',sorted(Gp2));print('C1',len(C1),'B0',len(B0))
# Check lead sets Gp2 equals translate-derived XH etc? Verify S union of 5 rectangles
S=set()
for name,A1,A2 in [(n,x,y) for n,x,y in [('HH',H,H),('EC1',E,C1),('B0E',B0,E),('FG',F,G),('GpF',Gp2,F)]]:
    for a in A1:
        for b in A2: S.add(a+b)
print('union == seed',S==set(pts),'size',len(S),'expected',363*363+4*358+358*4+4*9+9*4)
# cross counts for lead pairs
def cyc(a,b): return min((a-b)%7,(b-a)%7)
def near(a,b): return all(cyc(a[i],b[i])<=1 for i in range(5))
sets={'H':H,'E':E,'C1':C1,'B0':B0,'F':F,'G':G,'Gp':Gp2}
def crosscnt(X,Y,k=0):
    if k==0: return sum(1 for x in X for y in Y if near(x,y))
    # bucket by first k
    Ga=collections.defaultdict(list);Gb=collections.defaultdict(list)
    for x in X: Ga[x[:k]].append(x)
    for y in Y: Gb[y[:k]].append(y)
    c=0
    for ka,Aa in Ga.items():
        for kb,Bb in Gb.items():
            if all(cyc(ka[j],kb[j])<=1 for j in range(k)):
                c+=sum(1 for x in Aa for y in Bb if near(x,y))
    return c
def indep(X):
    L=list(X)
    return sum(1 for i in range(len(L)) for j in range(i+1,len(L)) if near(L[i],L[j]))
for nm,X in sets.items():
    print('factor',nm,'size',len(X),'conflicts',indep(X))
pairs=[('H','E'),('H','F'),('E','B0'),('C1','G'),('C1','F'),('E','G'),('B0','Gp'),('F','Gp')]
for a,b in pairs:
    X,Y=sets[a],sets[b]
    print('cross',a,b,'pairs',len(X)*len(Y),'conflicts',crosscnt(X,Y),'bucket2 conflicts',crosscnt(X,Y,2))
# save decomposition data json
import json as J
with open(os.path.join(os.getcwd(),'runs/round1/pod5_lean/agents/qd-p5-w08/analysis/decomp_data.json'),'w') as f:
    J.dump({k:sorted(list(v)) for k,v in sets.items()},f)
