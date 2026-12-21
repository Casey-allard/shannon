"""Fixed w-support (rows with m=2) binary u MILP: for each Aut(Q)-orbit of w-support W, fix w=1_W,
u binary with u_i=1 on W, sum u=22-a, clique rows sum_{i in C}u_i + |W cap C|<=4, exact no-good cuts
for known same-a orbits' images with w-support W. Feasible => new orbit; infeasible => none for that W."""
import json,time,sys,os,itertools,numpy as np,highspy
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from build_cuts import build, orbit_images
OUT='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase9/pod_v_verify/c7-v-w5/outputs'
S,V,idx,maxc,cliques,perms=build()
d=json.load(open(os.path.join(OUT,'known_union_all.json'))); reps=d['reps']
stab=[p for p in perms if p[0]==0]
# action helper: image of m under perm p (im[p[i]]=m[i])
def image(m,p):
    im=[0]*49
    for i in range(49): im[p[i]]=m[i]
    return im
def canon(m):
    best=None
    for p in perms:
        t=tuple(image(m,p))
        if best is None or t<best: best=t
    return best
reps_by_a={a:[m for m in reps if m.count(2)==a] for a in range(0,8)}
print("known by a",{a:len(v) for a,v in reps_by_a.items()},flush=True)
# Orbit reps of w-supports: for a=0 W=empty; a=1 W={0}; a>=2 Stab0 orbits on (a-1)-subsets of nonzero vertices (with 0 included).
def w_orbits(a):
    if a==0: return [()]
    if a==1: return [(0,)]
    # orbits of Stab0 (perms fixing0) on (a-1)-subsets of {1..48}, unordered; W = {0}+subset
    seen=set(); out=[]
    for sub in itertools.combinations(range(1,49),a-1):
        W=tuple(sorted((0,)+sub))
        if W in seen: continue
        # orbit under stab
        orb=set()
        for p in stab:
            orb.add(tuple(sorted(p[i] for i in W)))
        seen|=orb; out.append(W)
    return out
def cuts_for_W(a,W):
    Wset=set(W); cuts=set()
    for m in reps_by_a.get(a,[]):
        for p in perms:
            im=image(m,p)
            if im[0]>=1 and tuple(i for i in range(49) if im[i]==2)==W:
                u=tuple(1 if x>=1 else 0 for x in im)
                if len(set(u))>1: cuts.add(u)
    return cuts
def solve_W(a,W,tl=60.0):
    Wset=set(W); cuts=cuts_for_W(a,W)
    h=highspy.Highs(); h.setOptionValue('output_flag',False); h.setOptionValue('mip_rel_gap',0.0)
    for i in range(49): h.addVariable(lb=0.0,ub=1.0,obj=0.0,type=highspy.HighsVarType.kInteger)
    def addrow(inds,vals,lb,ub): h.addRow(float(lb),float(ub),len(inds),np.array(inds,dtype=np.int32),np.array(vals,dtype=float))
    for C in cliques:
        addrow(C,[1.0]*len(C),-highspy.kHighsInf,4.0-len(Wset & set(C)))
    addrow(list(range(49)),[1.0]*49,22.0-a,22.0-a)
    for i in W: h.changeColBounds(i,1.0,1.0)
    for u in cuts:
        ones=[i for i in range(49) if u[i]]
        addrow(ones,[1.0]*len(ones),-highspy.kHighsInf,len(ones)-1.0)
    h.setOptionValue('time_limit',tl); t=time.time(); h.run(); st=str(h.getModelStatus()); sol=h.getSolution()
    x=sol.col_value if sol.value_valid and sol.col_value is not None else None
    out={"a":a,"W":list(W),"cuts":len(cuts),"status":st,"time":round(time.time()-t,1)}
    if x is not None:
        u=[int(round(v)) for v in x]; m=[ (2 if i in Wset else u[i]) for i in range(49)]
        out["m"]=m; out["valid"]=(sum(m)==22 and max(m)<=2 and all(sum(m[i] for i in C)<=4 for C in cliques))
        print("FEASIBLE",out,flush=True)
    else: print("done",a,W,"cuts",len(cuts),st,"time",round(time.time()-t,1),flush=True)
    return out
if __name__=='__main__':
    a=int(sys.argv[1]); tl=float(sys.argv[2]) if len(sys.argv)>2 else 60.0
    Ws=w_orbits(a)
    print("a",a,"number of W-orbit reps",len(Ws),flush=True)
    results=[]
    for W in Ws:
        r=solve_W(a,W,tl); results.append(r)
        json.dump(results,open(os.path.join(OUT,f'audit_fixedW_a{a}.json'),'w'),indent=1)
        if r.get('valid'): break
