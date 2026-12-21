"""a=0 binary case with WLOG u0=1,u1=0 (proof: |U|=22 not divisible by7 => some x in U has x+e1 notin U; translate x->0; vertex1=(0,1))."""
import json,time,sys,os,numpy as np,highspy
from build_cuts import build
OUT='outputs'; S,V,idx,maxc,cliques,perms=build(); reps=json.load(open(os.path.join(OUT,'known_union_all.json')))['reps']
binary=[m for m in reps if m.count(2)==0]
def image(u,p):
    im=[0]*49
    for i in range(49):
        if u[i]: im[p[i]]=1
    return im
cuts=set()
for m in binary:
    u=[1 if x>=1 else 0 for x in m]
    for p in perms:
        im=image(u,p)
        if im[0] and not im[1]: cuts.add(tuple(i for i in range(49) if im[i]))
print("binary orbits",len(binary),"cuts u0=1,u1=0",len(cuts),flush=True)
tl=float(sys.argv[1]) if len(sys.argv)>1 else 120.0
h=highspy.Highs(); h.setOptionValue('output_flag',False); h.setOptionValue('mip_rel_gap',0.0)
for i in range(49): h.addVariable(lb=0.0,ub=1.0,obj=0.0,type=highspy.HighsVarType.kInteger)
def addrow(inds,vals,lb,ub): h.addRow(float(lb),float(ub),len(inds),np.array(inds,dtype=np.int32),np.array(vals,dtype=float))
for C in cliques: addrow(C,[1.0]*len(C),-highspy.kHighsInf,4.0)
addrow(list(range(49)),[1.0]*49,22.0,22.0)
h.changeColBounds(0,1.0,1.0); h.changeColBounds(1,0.0,0.0)
for Sset in cuts: addrow(list(Sset),[1.0]*len(Sset),-highspy.kHighsInf,21.0)
print("model built",flush=True)
h.setOptionValue('time_limit',tl); t=time.time(); h.run(); st=str(h.getModelStatus()); sol=h.getSolution(); x=sol.col_value if sol.value_valid and sol.col_value is not None else None
print("STATUS",st,"time",round(time.time()-t,1),"x?",x is not None,flush=True)
out={"a":0,"normalization":"u0=1,u1=0","binary_orbits":len(binary),"cuts":len(cuts),"status":st,"time":round(time.time()-t,1)}
if x is not None:
    m=[int(round(v)) for v in x]; out["m"]=m; print("m",m,"sum",sum(m),flush=True)
json.dump(out,open(os.path.join(OUT,'binary_u0u1_result.json'),'w'),indent=1)
