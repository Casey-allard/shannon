"""Lead Phase7: MILP for remaining size-22 row-fibre orbits after cutting 90 known orbits,
with Stab_Aut(Q)(0) lex-leader symmetry breaking (full stabilizer order6)."""
import json,time,sys,os,numpy as np,highspy
from build_cuts import build, orbit_images, cut_for
HERE=os.path.dirname(os.path.abspath(__file__)); MEM=os.path.dirname(HERE); OUT=os.path.join(MEM,'outputs')
S,V,idx,maxc,cliques,perms=build()
stab=[p for p in perms if p[0]==0]
nonid=[p for p in stab if p!=list(range(49))]
print("stabilizer size",len(stab),"nonid",len(nonid),flush=True)
reps=json.load(open(os.path.join(OUT,'known_union_all.json')))['reps']
def lex_ok(m):
    for p in nonid:
        inv=[0]*49
        for i in range(49): inv[p[i]]=i
        gm=[m[inv[k]] for k in range(49)]
        if tuple(m)>tuple(gm): return False
    return True
cntok=0
for m in reps:
    ok=False
    for p in perms:
        im=[0]*49
        for i in range(49): im[p[i]]=m[i]
        if im[0]>=1 and lex_ok(im): ok=True; break
    if ok: cntok+=1
print("known orbits with lex-ok image (m0>=1)",cntok,"of",len(reps),flush=True)
if cntok!=len(reps): print("LEX MODEL BUG"); sys.exit(1)
h=highspy.Highs(); h.setOptionValue('output_flag',False); h.setOptionValue('mip_rel_gap',0.0)
nv=0
# first 98 variables u,w
for i in range(98): h.addVariable(lb=0.0,ub=1.0,obj=0.0,type=highspy.HighsVarType.kInteger); nv+=1
assert nv==98
Eidx=[]; didx=[]
for gi,g in enumerate(nonid):
    e=[]; d=[]
    for k in range(49):
        e.append(nv); h.addVariable(lb=0.0,ub=1.0,obj=0.0,type=highspy.HighsVarType.kInteger); nv+=1
    for k in range(49):
        d.append(nv); h.addVariable(lb=0.0,ub=2.0,obj=0.0,type=highspy.HighsVarType.kContinuous); nv+=1
    Eidx.append(e); didx.append(d)
print("total vars",nv,flush=True)
def addrow(inds,vals,lb,ub):
    h.addRow(float(lb),float(ub),len(inds),np.array(inds,dtype=np.int32),np.array(vals,dtype=float))
# base constraints
for C in cliques:
    inds=C+[49+i for i in C]; addrow(inds,[1.0]*len(inds),-highspy.kHighsInf,4.0)
for i in range(49): addrow([i,49+i],[-1.0,1.0],-highspy.kHighsInf,0.0)
addrow(list(range(98)),[1.0]*98,22.0,22.0)
h.changeColBounds(0,1.0,1.0)
# orbit cuts for all known90, images u0=1
ncuts=0
for m in reps:
    for (u,w) in orbit_images(m,perms):
        if u[0]:
            r,b=cut_for(list(u),list(w)); addrow(list(range(98)),[float(x) for x in r],-highspy.kHighsInf,float(b)); ncuts+=1
print("cuts",ncuts,flush=True)
# lex-leader constraints for each nonidentity g in Stab(0)
for gi,g in enumerate(nonid):
    inv=[0]*49
    for i in range(49): inv[p[i] if False else g[i]]=i
    # actually inv[g[i]]=i
    E=Eidx[gi]; D=didx[gi]
    h.changeColBounds(E[0],1.0,1.0)
    for k in range(49):
        mk=[k,49+k]; mp=[inv[k],49+inv[k]]
        # d_k >= m_k - m'_k ; d_k >= m'_k - m_k
        addrow([D[k],k,49+k,inv[k],49+inv[k]],[1.0,-1.0,-1.0,1.0,1.0],0.0,highspy.kHighsInf)
        addrow([D[k],inv[k],49+inv[k],k,49+k],[1.0,-1.0,-1.0,1.0,1.0],0.0,highspy.kHighsInf)
        if k<48:
            # E_{k+1} <= E_k
            addrow([E[k+1],E[k]],[1.0,-1.0],-highspy.kHighsInf,0.0)
            # E_{k+1} + d_k/2 <=1
            addrow([E[k+1],D[k]],[1.0,0.5],-highspy.kHighsInf,1.0)
            # E_k - E_{k+1} - d_k <=0
            addrow([E[k],E[k+1],D[k]],[1.0,-1.0,-1.0],-highspy.kHighsInf,0.0)
        # m_k - m'_k + 2 E_k <=2
        addrow([k,49+k,inv[k],49+inv[k],E[k]],[1.0,1.0,-1.0,-1.0,2.0],-highspy.kHighsInf,2.0)
print("lex constraints added",flush=True)
t0=time.time(); h.setOptionValue('time_limit', float(sys.argv[1]) if len(sys.argv)>1 else 300.0); h.setOptionValue('random_seed', 1); h.run()
st=str(h.getModelStatus()); sol=h.getSolution(); x=sol.col_value if sol.value_valid and sol.col_value is not None else None
print("STATUS",st,"time",round(time.time()-t0,1),"x?",x is not None,flush=True)
out={"status":st,"time":round(time.time()-t0,1),"known":len(reps),"cuts":ncuts,"has_x":x is not None}
if x is not None:
    u=[int(round(x[i])) for i in range(49)]; w=[int(round(x[49+i])) for i in range(49)]; m=[u[i]+w[i] for i in range(49)]
    out["m"]=m; print("m",m,"sum",sum(m),"m0",m[0],flush=True)
json.dump(out,open(os.path.join(OUT,'p7_sym_result.json'),'w'),indent=1)
