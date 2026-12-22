"""02_tensor_products_dp.py -- tensor products of n6 (and n9+n3) hitting crystals;
exact min Rphi/R2/RJ over all12! coordinate permutations via subset DP."""
import importlib.util,itertools,json,os,time
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
spec=importlib.util.spec_from_file_location('dp',os.path.join(HERE,'01_exact_order_dp.py')); dp=importlib.util.module_from_spec(spec); spec.loader.exec_module(dp)
p36=dp.p36; U1=U1=dp.U1
bases6={
 'n6_Rphi_min_orbit1':np.array([[0,0,0,1,2,3],[3,1,2,0,0,1]],dtype=int),
 'n6_Kstar':np.array([[0,2,3,1,1,0],[1,5,3,2,0,2]],dtype=int),
 'n6_R2min':np.array([[0,1,0,1,2,3],[1,2,2,0,5,3]],dtype=int),
 'n6_leadK':np.array([[1,1,2,4,6,4],[5,3,2,1,5,6]],dtype=int),
}
D6={k:p36.getD(K) for k,K in bases6.items()}
L3=p36.getD(np.array([[1,2,3]],dtype=int))
n9Rphi=np.array([[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]],dtype=int)
n9R2=np.array([[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]],dtype=int)
D9Rphi=p36.getD(n9Rphi); D9R2=p36.getD(n9R2)
combos={}
for i,a in enumerate(bases6):
 for b in list(bases6)[i:]: combos[f'{a}_x_{b}']=p36.cart([D6[a],D6[b]])
combos['n9bestRphi_x_L3']=p36.cart([D9Rphi,L3]); combos['n9bestR2_x_L3']=p36.cart([D9R2,L3])
combos['four_lines_n3']=p36.cart([L3]*4)
# verify n6 baseline Rphi values quickly using stats on D6 identity
out={'n6_baselines':{},'products':{}}
for k in bases6:
 wt=np.sum(D6[k]!=0,axis=1); w=np.array([U1**int(x) for x in wt]); st=p36.stats(D6[k],w,range(6),6); out['n6_baselines'][k]={'D':len(D6[k]),'R2':st['R2'],'R_phi':st['R_phi'],'R_J':st['R_J'],'R_full':st['R_full']}
print('n6 base Rphi',{k:v['R_phi'] for k,v in out['n6_baselines'].items()},flush=True)
t0=time.time()
for name,D in combos.items():
 wt=np.sum(D!=0,axis=1); w=np.array([U1**int(x) for x in wt]); print('PRODUCT',name,'D',len(D),flush=True); res=dp.exact(D,w,verbose=False); out['products'][name]={'D_size':int(len(D)),'Z':float(w.sum()),**res}; print('  minRphi',res['min_R_phi']['value'],'order',res['min_R_phi']['order'],'R2',res['min_R_phi']['R2'],'minR2',res['min_R2']['value'],'minRJ',res['min_R_J']['value'],flush=True)
 out['seconds']=round(time.time()-t0,2); json.dump(out,open(os.path.join(OUT,'02_tensor_products_dp.json'),'w'),indent=1)
out['below_n9_Rphi']=any(v['min_R_phi']['value']<0.429682791149131 for v in out['products'].values()); out['below_prev_n12_Rphi']=any(v['min_R_phi']['value']<0.5738991436263481 for v in out['products'].values()); out['seconds']=round(time.time()-t0,2); json.dump(out,open(os.path.join(OUT,'02_tensor_products_dp.json'),'w'),indent=1); print('SUMMARY', {k:(round(v['min_R_phi']['value'],9),v['min_R_phi']['order']) for k,v in out['products'].items()},'below n9',out['below_n9_Rphi'],'below prev',out['below_prev_n12_Rphi'],'sec',out['seconds'],flush=True)
