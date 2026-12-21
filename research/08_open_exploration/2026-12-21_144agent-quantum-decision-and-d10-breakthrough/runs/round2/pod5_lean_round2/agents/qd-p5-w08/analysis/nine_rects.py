import json,collections,os,hashlib,itertools
root=os.getcwd()
g=json.load(open('runs/round1/pod3_lower_bound/agents/qd-p3-w02/input_w09_base_data.json'))
T=lambda L:set(tuple(x) for x in L)
I=T(g['canonical_PS_I5']); B=T(g['B5']); R=T(g['R5_centers']); PH=T(g['PH5']); PV=T(g['PV5']); X0=T(g['X05']); XH=T(g['XH5']); XV=T(g['XV5']); X=T(g['X5'])
sets={'B':B,'R':R,'PH':PH,'PV':PV,'X0':X0,'XH':XH,'XV':XV,'I':I,'X':X}
w=json.load(open('runs/round1/pod3_lower_bound/agents/qd-p3-w02/witness_d10_M134753_canonicalPS.json'))
pts=set(tuple(p) for p in w['points'])
rows=collections.defaultdict(set)
for p in pts: rows[p[:5]].add(p[5:])
grp=collections.defaultdict(set)
for h,f in rows.items(): grp[frozenset(f)].add(h)
# helper to name set as union of base atoms. Compute atoms of all base sets? For row sets and fiber sets likely union of some base sets/intersections.
def describe(S):
    # exact matches
    out=[]
    for nm,Xs in sets.items():
        if S==Xs: out.append(nm)
    # union of up to 2/3 base sets? check pair unions
    names=list(sets)
    for r in (2,3):
        for comb in itertools.combinations(names,r):
            U=set()
            for nm in comb: U|=sets[nm]
            if U==S: out.append('|'.join(comb))
    # differences/unions involving intersections: check coverage by atoms of membership patterns among base sets
    return sorted(set(out))
# compute atoms defined by membership in B,R,PH,PV,X0,XH,XV maybe includes I,X redundant
atoms={}
base_names=['B','R','PH','PV','X0','XH','XV']
for mask in itertools.product([0,1],repeat=len(base_names)):
    A=set()
    # start universe? use I|X|R|... all relevant points = rows union fibers
    U=set().union(*[sets[nm] for nm in base_names])
    for x in U:
        if all(((x in sets[base_names[j]])==bool(mask[j])) for j in range(len(base_names))):
            A.add(x)
    if A: atoms[tuple(mask)]=A
print('atoms',[(m,len(a)) for m,a in atoms.items()])
def atomdescribe(S):
    ms=[m for m,A in atoms.items() if S<=A and A<=S]
    if ms: return ['atom '+''.join(map(str,m)) for m in ms]
    # union of atoms
    inc=[m for m,A in atoms.items() if A<=S]
    u=set().union(*[atoms[m] for m in inc]) if inc else set()
    if u==S: return ['union atoms '+','.join(''.join(map(str,m)) for m in inc)]
    return ['??']
rects=[]
for f,hs in sorted(grp.items(), key=lambda kv:(-len(kv[0]),sorted(kv[1]))):
    H=set(hs); F=set(f)
    nmH=describe(H); nmF=describe(F)
    print('rect H',len(H),'F',len(F),'prod',len(H)*len(F))
    print('  H:',nmH,'atoms',atomdescribe(H)[:3])
    print('  F:',nmF,'atoms',atomdescribe(F)[:3])
    print('  H sample',sorted(H)[:2],'F sample',sorted(F)[:2])
    rects.append((H,F))
print('total',sum(len(H)*len(F) for H,F in rects))
# verify union equals seed
U=set()
for H,F in rects:
    for a in H:
        for b in F: U.add(a+b)
print('union==seed',U==pts,len(U))
# check packings and cross conditions for all factor pairs; explore which cross pairs needed among rectangles
sets2={'H%d'%i:H for i,(H,F) in enumerate(rects)}
for i,(H,F) in enumerate(rects):
    sets2['F%d'%i]=F
def near(a,b): return all(min((a[k]-b[k])%7,(b[k]-a[k])%7)<=1 for k in range(5))
def conflicts(A,C): return sum(1 for a in A for b in C if near(a,b))
print('Rectang pairs and cheapest separation:')
for i in range(9):
    for j in range(i+1,9):
        H1,F1=rects[i]; H2,F2=rects[j]
        cH=conflicts(H1,H2); cF=conflicts(F1,F2)
        if cH==0 or cF==0:
            sep='H' if cH==0 else 'F'
        else: sep='NONE'
        print(i,j,'Hconf',cH,'Fconf',cF,'sep',sep)
