import itertools,json,math,os,time,importlib.util,numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
spec=importlib.util.spec_from_file_location('lib',os.path.join(HERE,'n18_lib.py')); lib=importlib.util.module_from_spec(spec); spec.loader.exec_module(lib); fs=lib.fs; U1=lib.U1
K=np.array([[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0],[0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0],[0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0],[0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5],[0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3],[0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0]],dtype=np.int64)
def eval_order(order):
 Kp=K[:,list(order)]; hb=lib.hit_bad(Kp); D,wt=lib.buildD(Kp); w=np.array([U1**int(x) for x in wt]); s=fs.stats_fast(D,w,18)
 return {'order':list(order),'D':int(len(D)),'Z':float(w.sum()),'hitting_bad':int(hb),'R_phi':float(s['R_phi']),'R2':float(s['R2']),'R_J':float(s['R_J']),'R_full':float(s['R_full']),'E_a':float(s['E_a']),'target':float(s['target']),'C_full':float(s['C_full']),'EC':s['EC']}
dp={m:json.load(open(os.path.join(OUT,f'test_order_{m}.json'))) for m in ['phi','R2','RJ']}
base=eval_order(list(range(18))); idphi=eval_order(dp['phi']['order']); r2o=eval_order(dp['R2']['order']); rjo=eval_order(dp['RJ']['order'])
def target_of(rec): return rec['target']
checks={}
checks['phi']={'min_cost':dp['phi']['min_cost'],'target':base['target'],'implied_Rphi':dp['phi']['min_cost']-base['target'],'baseline_Rphi':base['R_phi'],'diff':(dp['phi']['min_cost']-base['target'])-base['R_phi'],'n_optimal_orders':dp['phi']['n_optimal_orders_tol1e-11'],'n_orders_18factorial':math.factorial(18),'all_orders_tie':dp['phi']['n_optimal_orders_tol1e-11']==math.factorial(18)}
checks['R2']={'min_cost':dp['R2']['min_cost'],'implied_R2':dp['R2']['min_cost']-base['target'],'validated_R2':r2o['R2'],'diff':r2o['R2']-(dp['R2']['min_cost']-base['target']),'n_optimal_orders':dp['R2']['n_optimal_orders_tol1e-11'],'Rphi_at_opt':r2o['R_phi'],'baseline_R2':base['R2']}
checks['RJ']={'min_cost':dp['RJ']['min_cost'],'implied_RJ':dp['RJ']['min_cost']-base['target'],'validated_RJ':rjo['R_J'],'diff':rjo['R_J']-(dp['RJ']['min_cost']-base['target']),'n_optimal_orders':dp['RJ']['n_optimal_orders_tol1e-11'],'Rphi_at_opt':rjo['R_phi'],'baseline_RJ':base['R_J']}
# tiny n=4 brute + DP recurrence check on first4 coordinates of n18 D
D,wt=lib.buildD(K); w=np.array([U1**int(x) for x in wt]); p=w/w.sum(); dig=np.vectorize({0:0,1:1,6:2}.get)(D[:,:4]).astype(int)
def cost(S,j):
 rows=dig; keys=np.zeros(len(rows),dtype=np.int64)
 for i in range(4):
  if (S>>i)&1: keys=keys*3+rows[:,i]
 groups={}
 for r in range(len(rows)): groups.setdefault((int(keys[r]),int(rows[r,j])),0.0); groups[(int(keys[r]),int(rows[r,j]))]+=p[r]
 parent={}
 for (k,v),mass in groups.items(): parent.setdefault(k,[0.0,0.0,0.0])[v]+=mass
 tot=0.0
 for arr in parent.values():
  M=sum(arr); C=sum((x/M)**2 for x in arr); C=min(1.0,max(1/7,C)); tot+=M*fs.phi_m3(np.array([C]))[0]
 return tot
# DP over 16 subsets
costs={}
for S in range(16):
 for j in range(4):
  if not (S>>j)&1: costs[(S,j)]=cost(S,j)
dp4=[float('inf')]*16; dp4[0]=0
for S in range(16):
 for j in range(4):
  if not (S>>j)&1: dp4[S|(1<<j)]=min(dp4[S|(1<<j)],dp4[S]+costs[(S,j)])
target=base['target']; brute={}
for perm in itertools.permutations(range(4)):
 S=0; tot=0.0; order=list(perm)
 # prefix subset always S= set of earlier coords, not prefix numeric code; order does not affect partition by set S
 for j in perm:
  tot+=costs[(S,j)]; S|=1<<j
 brute[tuple(perm)]=tot
tiny={'n':4,'dp_min_cost':dp4[15],'brute_min_cost':min(brute.values()),'dp_minus_brute':dp4[15]-min(brute.values()),'n_optimal_orders_dp_tol':sum(1 for v in brute.values() if abs(v-dp4[15])<=1e-11),'min_perm':list(min(brute,key=brute.get))}
out={'baseline':base,'phi_identity_validated':idphi,'R2_optimal_validated':r2o,'RJ_optimal_validated':rjo,'checks':checks,'tiny_n4_brute_check':tiny,'DP_raw':dp}
json.dump(out,open(os.path.join(OUT,'03_validation.json'),'w'),indent=1); print('BASELINE',base['Rphi'] if False else base['R_phi'],base['R2'],base['R_J'],base['D']); print('R2opt',r2o['R_phi'],r2o['R2'],r2o['R_J'],r2o['order']); print('RJopt',rjo['R_phi'],rjo['R2'],rjo['R_J'],rjo['order']); print('checks',checks); print('tiny',tiny,flush=True)
