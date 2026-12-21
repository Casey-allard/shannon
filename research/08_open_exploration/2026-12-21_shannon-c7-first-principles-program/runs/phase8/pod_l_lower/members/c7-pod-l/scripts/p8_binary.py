"""a=0 binary case: u in {0,1}^49, sum22, u0=1, clique sums<=4, sparse no-good cuts u(S')<=21 for all u0=1 images of 84 known binary orbits."""
import json,time,sys,os,numpy as np,highspy
from build_cuts import build
OUT='outputs'; S,V,idx,maxc,cliques,perms=build(); reps=json.load(open(os.path.join(OUT,'known_union_all.json')))['reps']
binary=[m for m in reps if m.count(2)==0]
cuts=set()
for m in binary:
    u=[1 if x>=1 else 0 for x in m]
    for p in perms:
        im=[0]*49
        for i in range(49):
            if u[i]: im[p[i]]=1
        if im[0]: cuts.add(tuple(i for i in range(49) if im[i]))
print("binary orbits",len(binary),"cuts",len(cuts),flush=True)
tl=float(sys.argv[1]) if len(sys.argv)>1 else 60.0; sb=(len(sys.argv)>2 and sys.argv[2]=='sb')
h=highspy.Highs(); h.setOptionValue('output_flag',False); h.setOptionValue('mip_rel_gap',0.0)
for i in range(49): h.addVariable(lb=0.0,ub=1.0,obj=0.0,type=highspy.HighsVarType.kInteger)
def addrow(inds,vals,lb,ub): h.addRow(float(lb),float(ub),len(inds),np.array(inds,dtype=np.int32),np.array(vals,dtype=float))
for C in cliques: addrow(C,[1.0]*len(C),-highspy.kHighsInf,4.0)
addrow(list(range(49)),[1.0]*49,22.0,22.0)
h.changeColBounds(0,1.0,1.0)
for Sset in cuts: addrow(list(Sset),[1.0]*len(Sset),-highspy.kHighsInf,21.0)
print("model built",flush=True)
if sb:
    # lex-leader on u under Stab0 (order6): add E aux for 5 nonid; since u binary simpler
    stab=[p for p in perms if p[0]==0]; nonid=[p for p in stab if p!=list(range(49))]
    nv=49; Eidx=[]
    for gi,g in enumerate(nonid):
        e=[]
        for k in range(49):
            e.append(nv); h.addVariable(lb=0.0,ub=1.0,obj=0.0,type=highspy.HighsVarType.kInteger); nv+=1
        Eidx.append(e)
        inv=[0]*49
        for i in range(49): inv[g[i]]=i
        h.changeColBounds(e[0],1.0,1.0)
        for k in range(49):
            if k<48:
                # E_{k+1}<=E_k ; u_k - u'_k + E_k <=1 (if E_k=1 prefix equal => u_k<=u'_k); E_{k+1} >= E_k - (u_k - u'_k?) need equality indicator.
                # enforce E_{k+1} <= 1 - (u_k-u'_k) and <=1-(u'_k-u_k) => E_{k+1} <=1-|diff|
                addrow([e[k+1],k,inv[k]],[1.0,1.0,-1.0],-highspy.kHighsInf,1.0)   # E_{k+1} + u_k - u'_k <=1
                addrow([e[k+1],inv[k],k],[1.0,1.0,-1.0],-highspy.kHighsInf,1.0)
                # E_{k+1} >= E_k - (u_k+u'_k-2? no). simpler: E_{k+1} >= E_k - |diff|; |diff| binary = u_k+u'_k-2*... not linear; use E_{k+1} >= E_k - u_k - u'_k? too weak.
                # We can enforce E_{k+1} >= E_k + u_k - u'_k -1 and >= E_k -u_k +u'_k -1: if E_k=1 and equal =>>=1
                addrow([e[k],k,inv[k],e[k+1]],[-1.0,-1.0,1.0,1.0],-highspy.kHighsInf,0.0)  # E_{k+1} >= E_k + u_k - u'_k -1
                addrow([e[k],inv[k],k,e[k+1]],[-1.0,-1.0,1.0,1.0],-highspy.kHighsInf,0.0)
            # lex constraint: u_k - u'_k + (1? ) ; if E_k=1 prefix equal => u_k<=u'_k : u_k-u'_k+E_k<=1
            addrow([k,inv[k],e[k]],[1.0,-1.0,1.0],-highspy.kHighsInf,1.0)
    print("symmetry breaking added",flush=True)
h.setOptionValue('time_limit',tl); t=time.time(); h.run(); st=str(h.getModelStatus()); sol=h.getSolution(); x=sol.col_value if sol.value_valid and sol.col_value is not None else None
print("STATUS",st,"time",round(time.time()-t,1),"x?",x is not None,flush=True)
out={"a":0,"binary_orbits":len(binary),"cuts":len(cuts),"sb":sb,"status":st,"time":round(time.time()-t,1)}
if x is not None:
    u=[int(round(v)) for v in x]; m=u[:49]; out["m"]=m; print("m",m,"sum",sum(m),flush=True)
json.dump(out,open(os.path.join(OUT,'binary_result%s.json'%('_sb' if sb else '')),'w'),indent=1)
