import sys,os,json,itertools
sys.dont_write_bytecode=True
HERE=os.path.dirname(os.path.abspath(__file__))
CAMP=os.path.abspath(os.path.join(HERE,'..','..','..','..','..','..'))
W4=os.path.join(CAMP,'runs/phase2/pod_t_tensor/agents/c7-t-w4/outputs/escape77_milp.json')
INV=os.path.join(CAMP,'runs/phase1/pod_t_tensor/agents/c7-t-w2/outputs/phase1_invariants.json')
E77=json.load(open(W4))['supports']
INVS=json.load(open(INV))
O={}
for i in [0,6,10,11,13,16,24,28]:
    O[f'E77_{i}']=set(tuple(t) for t in E77[i]['O'])
O['F567_O34']=set(tuple(int(x) for x in t) for t in INVS['567']['O34'])
# diag always included; include all 49 diag? only (v,v,v) 7.
def fullset(o): return set(o)|{(v,v,v) for v in range(7)}
perms=list(itertools.permutations(range(7)))
modes=list(itertools.permutations(range(3)))
res={}
for name,o in O.items():
    T=fullset(o)
    # swap symmetries
    swaps={}
    for a,b in [(0,1),(0,2),(1,2)]:
        img=set()
        for t in T:
            tt=list(t); tt[a],tt[b]=tt[b],tt[a]; img.add(tuple(tt))
        swaps[f'swap{a}{b}']=(img==T)
    # mode perms only
    mp={}
    for sig in modes:
        img=set(tuple(t[sig[i]] for i in range(3)) for t in T)
        if img==T: mp[str(sig)]=True
    # vertex automorphisms (modes fixed)
    vauto=[]
    for p in perms:
        img=set(tuple(p[t[i]] for i in range(3)) for t in T)
        if img==T: vauto.append(p)
    # combined (p, sig)
    comb=[]
    for p in perms:
        for sig in modes:
            img=set(tuple(p[t[sig[i]]] for i in range(3)) for t in T)
            if img==T: comb.append((p,sig))
    # also "transpose symmetry with no perm" already mp; compute order of group comb
    res[name]={'size':len(o),'swaps':swaps,'mode_perms':mp,'vauto_count':len(vauto),'vauto':vauto[:20],'combined_count':len(comb),'combined_first':comb[:15]}
    print(name,'swaps',swaps,'mode_perms',list(mp),'vauto',len(vauto),'combined',len(comb),flush=True)
json.dump(res,open(os.path.join(HERE,'..','outputs','symmetry_automorphisms.json'),'w'),indent=1,default=str)
