#!/usr/bin/env python3
"""HiGHS MILP for alpha(U_lowe_K) (clique + prefix constraints), thread-limited. Usage: K time_limit threads tag"""
import numpy as np, itertools, json, sys, time
import highspy
R='/home/callard/shannon/research/06_socratic_steps/socratic_step21_breakthrough/multiframe_alpha'
T='/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/track_m'
K=int(sys.argv[1]); tl=float(sys.argv[2]); threads=int(sys.argv[3]); tag=sys.argv[4] if len(sys.argv)>4 else ''
P=np.loadtxt(f'{T}/frames/U_lowe_K{K}.txt',dtype=np.int64); n=len(P)
code={tuple(r):i for i,r in enumerate(P.tolist())}
D=np.abs(P[:,None,:]-P[None,:,:]); D=np.minimum(D,7-D); A=np.all(D<=1,axis=2); np.fill_diagonal(A,False)
E=np.argwhere(np.triu(A,1)); m=len(E)
offs=list(itertools.product([0,1],repeat=5)); cl=set()
for base in itertools.product(range(7),repeat=5):
    mem=[]
    for o in offs:
        q=tuple((base[j]+o[j])%7 for j in range(5))
        if q in code: mem.append(code[q])
    if len(mem)>=2: cl.add(tuple(sorted(mem)))
cl=sorted(cl,key=len,reverse=True)
# rows: clique <=1; prefix <=367
rowlo=[]; rowhi=[]; starts=[0]; indices=[]; values=[]
for c in cl:
    rowlo.append(-highspy.kHighsInf); rowhi.append(1.0)
    indices+=list(c); values+=[1.0]*len(c); starts.append(len(indices))
ncut=0
for j in range(2,K):
    Q=np.loadtxt(f'{T}/frames/U_lowe_K{j}.txt',dtype=np.int64)
    idx=[code[tuple(r)] for r in Q.tolist()]
    rowlo.append(-highspy.kHighsInf); rowhi.append(367.0)
    indices+=idx; values+=[1.0]*len(idx); starts.append(len(indices)); ncut+=1
h=highspy.Highs()
h.setOptionValue('output_flag',True)
h.setOptionValue('threads',threads)
h.setOptionValue('time_limit',tl)
h.setOptionValue('mip_rel_gap',0.0)
h.setOptionValue('mip_abs_gap',0.0)
h.addVars(n, np.zeros(n), np.ones(n))
h.changeColsCost(n, np.arange(n,dtype=np.int32), -np.ones(n))
h.changeColsIntegrality(n, np.arange(n,dtype=np.int32), np.array([highspy.HighsVarType.kInteger]*n, dtype=np.uint8))
h.addRows(len(rowlo), np.array(rowlo), np.array(rowhi), len(indices), np.array(starts[:-1],dtype=np.int32), np.array(indices,dtype=np.int32), np.array(values))
t0=time.time(); h.run(); secs=time.time()-t0
info=h.getInfo(); sol=h.getSolution()
xv=np.array(sol.col_value) if len(sol.col_value)==n else None
res={'K':K,'n':n,'m':m,'cliques':len(cl),'prefix_cuts':ncut,'threads':threads,'secs':secs,
     'status':h.modelStatusToString(h.getModelStatus()),'objective':float(info.objective_function_value),
     'mip_dual_bound':float(info.mip_dual_bound),'mip_gap':float(info.mip_gap),'nodes':int(info.mip_node_count)}
print(json.dumps(res), flush=True)
if xv is not None:
    sel=np.nonzero(xv>0.5)[0]
    np.savetxt(f'{R}/results/highs_K{K}{tag}_sol.txt', P[sel], fmt='%d')
    res['sol_size']=len(sel); res['sol_independent']=bool(int(A[np.ix_(sel,sel)].sum())==0)
json.dump(res, open(f'{R}/results/highs_K{K}{tag}.json','w'), indent=1)