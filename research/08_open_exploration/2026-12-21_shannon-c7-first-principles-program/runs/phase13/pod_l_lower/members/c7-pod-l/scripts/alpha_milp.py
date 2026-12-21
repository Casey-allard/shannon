"""Exact maximum independent set MILP for m=4 quotient Q_H on343 vertices.
No use of alpha(C7^4); fix vertex0=1 WLOG by vertex-transitivity (every max set can be translated to contain0)."""
import sys,itertools,time,json,os,numpy as np,highspy
H=tuple(map(int,sys.argv[1].split(','))); tl=float(sys.argv[2]) if len(sys.argv)>2 else 300.0; threads=int(sys.argv[3]) if len(sys.argv)>3 else 8
D4=[tuple(x%7 for x in v) for v in itertools.product((-1,0,1),repeat=4) if any(v)]
k=next(i for i,z in enumerate(H) if z); inv=pow(H[k],-1,7); idx=[i for i in range(4) if i!=k]
def red(x):
    t=x[k]*inv%7; return tuple((x[i]-t*H[i])%7 for i in idx)
S=set(red(d) for d in D4); S.discard((0,0,0))
V=list(itertools.product(range(7),repeat=3)); n=len(V)
E=[]
for i in range(n):
    v=V[i]
    for s in S:
        w=((v[0]+s[0])%7,(v[1]+s[1])%7,(v[2]+s[2])%7)
        j=w[0]*49+w[1]*7+w[2]
        if i<j: E.append((i,j))
print("H",H,"deg",len(S),"edges",len(E),flush=True)
h=highspy.Highs(); h.setOptionValue('output_flag',True); h.setOptionValue('log_to_console',True)
h.setOptionValue('time_limit',tl); h.setOptionValue('threads',threads); h.setOptionValue('parallel','on'); h.setOptionValue('mip_rel_gap',0.0); h.setOptionValue('mip_heuristic_effort',0.1); h.setOptionValue('mip_detect_symmetry',True); h.setOptionValue('presolve','on')
for i in range(n): h.addVariable(lb=0.0,ub=1.0,obj=-1.0,type=highspy.HighsVarType.kInteger)
# vectorized addRows: constraints x_i+x_j<=1
rows=[]; cols=[]; vals=[]
for ei,(i,j) in enumerate(E):
    rows += [ei,ei]; cols += [i,j]; vals += [1.0,1.0]
starts=np.arange(0,2*len(E),2,dtype=np.int32)
h.addRows(len(E), np.full(len(E),-highspy.kHighsInf), np.ones(len(E)), 2*len(E), starts, np.array(cols,dtype=np.int32), np.array(vals,dtype=float))
h.changeColBounds(0,1.0,1.0)
t=time.time(); h.run(); dt=time.time()-t; st=str(h.getModelStatus()); info=h.getInfo(); sol=h.getSolution(); x=sol.col_value if sol.value_valid and sol.col_value is not None else None
print("STATUS",st,"time",round(dt,1),"nodes",info.mip_node_count,"primal",info.primal_solution_status,"dual",info.dual_solution_status,"obj",info.objective_function_value,"hasx",x is not None,flush=True)
out={"H":H,"deg":len(S),"edges":len(E),"status":st,"time":round(dt,1),"nodes":int(info.mip_node_count),"has_x":x is not None}
if x is not None:
    sel=[i for i in range(n) if x[i]>0.5]; out["size"]=len(sel); out["set_idx"]=sel
    print("size",len(sel),"set",sel,flush=True)
    pts=[V[i] for i in sel]; bad=sum(1 for a in range(len(pts)) for b in range(a+1,len(pts)) if tuple((pts[a][t]-pts[b][t])%7 for t in range(3)) in S)
    out["bad_pairs"]=bad; print("bad_pairs",bad,flush=True)
json.dump(out,open('outputs/alpha_%s.json'%('_'.join(map(str,H))),'w'),indent=1)
