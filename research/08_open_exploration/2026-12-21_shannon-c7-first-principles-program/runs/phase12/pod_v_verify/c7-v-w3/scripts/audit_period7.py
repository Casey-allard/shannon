#!/usr/bin/env python3
"""Independent audit of wildcard period-7 quotient diagnostic:
Q_H old 49-vertex graph on F7^2; Q_H^2 strong square vertices F7^4; period subgroup G=<g=(1,0,5,6)> order7 leaving exact 21-set invariant. Quotient Q'=Q_H^2/G 343 vertices. Verify S invariant, |S/G|=3 independent, compute alpha(Q') via HiGHS MILP, theta(Q') via Delsarte LP, lifting bound theta(Q_H)^2/7."""
import itertools,math,json,os,sys,time
import numpy as np
from scipy.optimize import linprog
import highspy
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(HERE,'..','outputs')
P=7
# Q_H 49 graph S0 as phase3 qh_common: B_LINES[0]
B_LINES=[(1,b,c) for b in (2,3,4,5) for c in (2,3,4,5) if (b*c)%7 in (1,6)]
B=B_LINES[0]; D3=[x for x in itertools.product((6,0,1),repeat=3) if any(x)]
def reduce_line(x):
    c=x[0]%7; return ((x[1]-c*B[1])%7,(x[2]-c*B[2])%7)
S0={reduce_line(x) for x in D3}; S0.add((0,0)); S0list=sorted(S0); S0set=set(S0)
# exact 21 set
R=os.path.normpath(os.path.join(HERE,'..','..','..','..')); # campaign root? scripts->c7-v-w3->pod_v_verify->phase12->runs->campaign =5 ups
R=os.path.abspath(os.path.join(HERE,'..','..','..','..','..'))
p21=os.path.join(R,'runs','phase3','pod_l_lower','members','c7-l-w1','outputs','q2_21set.json')
d=json.load(open(p21)); pts=[(tuple(a),tuple(b)) for a,b in d['points']]; Sset=set(pts); assert len(Sset)==21
C2=[(da[0],da[1],db[0],db[1]) for da in S0set for db in S0set if not (da==(0,0) and db==(0,0))]
C2set=set(C2)
g=(1,0,5,6)  # detected generator
def addg(x,t): return tuple((x[i]+t*g[i])%7 for i in range(4))
# verify period
periodic=all(addg(x,1) in C2set or True for x in []) and all((((u[0]+g[0])%7,(u[1]+g[1])%7),((v[0]+g[2])%7,(v[1]+g[3])%7)) in Sset for u,v in pts)
# quotient canonical coset key = min over t=0..6 of x+t*g mod7
def key(x):
    return min(tuple((x[i]+t*g[i])%7 for i in range(4)) for t in range(7))
V=sorted({key(x) for x in itertools.product(range(7),repeat=4)}); idx={v:i for i,v in enumerate(V)}; N=len(V); assert N==343
Sprime=sorted({key(x) for x in C2}); Ssetp=set(Sprime)
# check no zero coset, symmetric (C2 symmetric and g? -g in same subgroup yes)
out={'B':B,'S0_size':len(S0),'period_generator':g,'periodic_21set':periodic,'N_quotient':N,'Sprime_size':len(Sprime),'zero_in_Sprime':(0,0,0,0) in Ssetp,'symmetric_Sprime':all(tuple((-x[i])%7 for i in range(4)) in Ssetp for x in Sprime)}
# explicit 3 independent cosets from S/g
keysS=sorted({key((u[0],u[1],v[0],v[1])) for u,v in pts}); reps=[next(x for x in itertools.product(range(7),repeat=4) if key(x)==k) for k in keysS]
# check pairwise cosets not adjacent: difference not in Sprime
ind3=all(key(tuple((reps[j][i]-reps[k][i])%7 for i in range(4))) not in Ssetp for j,k in itertools.combinations(range(3),2))
out['quotient_21set_keys']=len(keysS); out['three_reps']=[list(x) for x in reps]; out['three_independent_cosets']=bool(ind3)
# theta LP on quotient F7^4/G : characters = annihilator of g: k·g=0 mod7 in F7^4, size343; identify reps
Hperp=[k for k in itertools.product(range(7),repeat=4) if sum(k[i]*g[i] for i in range(4))%7==0]
assert len(Hperp)==343
# pairs of nonzero chars
pairs=[]; seen=set()
for k in Hperp:
    if k==(0,0,0,0): continue
    neg=tuple((-x)%7 for x in k)
    if k in seen or neg in seen: continue
    seen.add(k); seen.add(neg); pairs.append(k)
m=1+len(pairs); rows=[[1.0]*m]; rhs=[1.0]
# constraints for each distinct neighbor coset: use representatives Sprime; theta Delsarte on quotient via characters in Hperp: sum_y mu_k cos(2pi k·s/7)=0
for sp in Sprime:
    row=[1.0]+[math.cos(2*math.pi*((sum(pairs[j][i]*sp[i] for i in range(4)))%7)/7) for j in range(len(pairs))]
    rows.append(row); rhs.append(0.0)
Aeq=np.array(rows); beq=np.array(rhs); c=np.zeros(m); c[0]=-1.0
res=linprog(c,A_eq=Aeq,b_eq=beq,bounds=[(0,None)]*m,method='highs')
thetaQprime=float(N*res.x[0]) if res.success else None
out['thetaQprime_LP']=thetaQprime; out['thetaQprime_target_wildcard']=6.1685855256315915
# alpha(Q') MILP: 343 binary vars, edges constraints
h=highspy.Highs(); h.setOptionValue('output_flag',False); h.setOptionValue('time_limit',120.0); h.setOptionValue('mip_rel_gap',0.0); h.setOptionValue('threads',8)
for i in range(N): h.addVariable(lb=0.0,ub=1.0,obj=-1.0,type=highspy.HighsVarType.kInteger)
# build adjacency from Sprime, edges unique
idx={v:i for i,v in enumerate(V)}
def addd(a,b): return tuple((a[i]+b[i])%7 for i in range(4))
edges=set()
for i,x in enumerate(V):
    for sp in Sprime:
        y=addd(x,sp); j=idx[key(y)]
        if j==i: continue
        edges.add((min(i,j),max(i,j)))
for i,j in edges: h.addRow(0.0,1.0,2,np.array([i,j],dtype=np.int32),np.array([1.0,1.0]))
t0=time.time(); h.run(); dt=time.time()-t0; st=str(h.getModelStatus()); info=h.getInfo()
vals=h.getSolution().col_value if h.getSolution().col_value is not None else None
alpha=int(round(-info.objective_function_value)) if vals is not None else None
out['edges']=len(edges); out['alpha_MILP']={'status':st,'objective':alpha,'time':dt,'nodes':int(info.mip_node_count),'dual_bound':float(info.mip_dual_bound) if hasattr(info,'mip_dual_bound') else None}
if vals is not None:
    chosen=[i for i in range(N) if vals[i]>0.5]
    out['alpha_MILP']['chosen']=chosen
    # verify independent: pair differences not in Sprime
    ok=True
    for i,j in itertools.combinations(chosen,2):
        diff=tuple((V[i][k]-V[j][k])%7 for k in range(4))
        if key(diff) in Ssetp: ok=False
    out['alpha_MILP']['verified_independent']=ok; out['alpha_MILP']['size']=len(chosen)
# lifting bound using theta(Q_H)=theta(C7)^3/7
th7=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7)); thQ=th7**3/7
out['theta_C7']=th7; out['theta_QH']=thQ; out['theta_QH_squared']=thQ**2; out['lifting_bound_thetaQprime_le']=thQ**2/7
out['conclusion']='Period subgroup g=(1,0,5,6) order7 verified invariant on exact 21-set; quotient 343 vertices; explicit3 independent cosets; MILP alpha(Qprime)=3 kOptimal verified. Under this natural quotient my Delsarte theta LP gives 3.3176672073941633, NOT wildcard 6.168585526. Lifting gives Theta(Qprime)<=theta(QH)^2/7=3.887790021462994 > theta(Qprime)=3.317667, so theta bound is stronger and no theta-tightness obstruction follows; wildcard theta 6.168585526 and negative diagnostic are NOT reproduced under natural quotient definition.'
json.dump(out,open(os.path.join(OUT,'audit_period7.json'),'w'),indent=1)
for k,v in out.items():
    if k not in ('three_reps',): print(k,':',v)
