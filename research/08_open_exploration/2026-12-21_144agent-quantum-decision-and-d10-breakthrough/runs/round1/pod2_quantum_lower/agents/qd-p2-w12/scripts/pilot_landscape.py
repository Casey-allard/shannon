import sys, time, numpy as np
sys.path.insert(0,'scripts'); import d11lib as d11
K=int(sys.argv[1]); obj=sys.argv[2]; steps=int(sys.argv[3]); kind=sys.argv[4] if len(sys.argv)>4 else 'random'
rng=np.random.default_rng(4242+K)
if kind=='random':
    Q=d11.random_Q(11,K,11,seed=1000+K); th=rng.normal(scale=0.3,size=11)
elif kind=='real':
    Q=d11.random_Q(11,K,11,seed=1000+K,real=True); th=rng.normal(scale=0.3,size=11)
else:
    raise SystemExit('kind')
t0=time.time()
lam=np.sqrt(d11.softmax(th)); rho,T=d11.betas_from_Q(Q,lam)
mx0,f20,sr0=d11.fast_residual_from_T(T)
F0=d11.objective_only(Q,th,objective=obj)
res=d11.adam_optimize(Q,th,objective=obj,steps=steps,lr=0.02,lr_final_ratio=0.02,track_every=max(steps//5,1))
lam=np.sqrt(d11.softmax(res['theta'])); rho,T=d11.betas_from_Q(res['Q'],lam)
mx,f2,sr=d11.fast_residual_from_T(T)
F1=d11.objective_only(res['Q'],res['theta'],objective=obj)
v=d11.c7sq.verify_ensemble(rho,T)
print(f"K={K} obj={obj} kind={kind} steps={steps} t={time.time()-t0:.1f}s")
print(f"  F0={F0:.4e} Fbest={res['best_val']:.4e} Fend={F1:.4e}  cross={mx:.3e} (v={v['cross_product_fro_max']:.3e}) sum={sr:.2e} mineig={v['min_eig_beta']:.2e}")
