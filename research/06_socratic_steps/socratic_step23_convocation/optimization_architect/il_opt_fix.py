import sys, numpy as np, time, math
sys.path.insert(0, '/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/scripts')
from m1_c7_fft_wedderburn_engine import C7FFTWedderburnEngine
from scipy.optimize import minimize
HERE='/home/callard/shannon/research/06_socratic_steps/socratic_step23_convocation/optimization_architect'
eng=C7FFTWedderburnEngine(3)
y=np.load('/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/round6/archive_synth/il_n3_y.npy')
c=343*y; c=c*34.0/c[0]
def Egrad(yy):
    blocks=eng.forward_Astar(yy, add_E00=True)
    E=0.0; Z=[None]*eng.n_subblocks
    for b,M in enumerate(blocks):
        A=0.5*(M+M.T); w,V=np.linalg.eigh(A)
        neg=w<0
        E+=float(np.sum(w[neg]**2))
        if np.any(neg):
            Z[b]=(V[:,neg]*(2.0*w[neg]))@V[:,neg].T
    g=eng.adjoint_A(Z)
    return E,g
# gradient check on a small random point (don't wreck)
t0=time.time(); E0,g=Egrad(y/1.0); print('E at y* scaled', E0, 'time', time.time()-t0)
rng=np.random.default_rng(0)
eps=1e-7
for i in [0,5,20,100,5000,20000,22670]:
    yp=y.copy(); yp[i]+=eps; ym=y.copy(); ym[i]-=eps
    Ep,_=Egrad(yp); Em,_=Egrad(ym)
    print(i,'fd',(Ep-Em)/(2*eps),'g',g[i], 'ratio', (Ep-Em)/(2*eps)/g[i] if abs(g[i])>1e-12 else None)
np.save(HERE+'/il_E_at_scaled.npy', np.array([E0]))
# Now optimize: fix c1 and c2 (round) and maybe c3; free rest
for mode in ('fix12','fix1','free3'):
    c0=c.copy()
    if mode in ('fix12',): c0[:17]=np.round(c0[:17]); c0[0]=34.0
    elif mode=='fix1': c0[0]=34.0; c0[1:17]=np.round(c0[1:17])
    else: c0[0]=34.0
    y0=c0/343.0
    free=np.ones(eng.n_vars, bool)
    if mode=='fix12': free[:17]=False
    elif mode=='fix1': free[:17]=False
    else: free[0]=False
    def fg(z):
        yy=y0.copy(); yy[free]=z
        E,g=Egrad(yy)
        return E, g[free]
    z0=y0[free].copy()
    bounds=[(0.0,None)]*free.sum()
    tt=time.time()
    r=minimize(fg, z0, jac=True, method='L-BFGS-B', bounds=bounds, options={'maxiter':200,'ftol':1e-18,'gtol':1e-12,'maxls':30})
    print(mode,'nit',r.nit,'E',r.fun,'t',round(time.time()-tt,1),'msg',r.message[:60])
    yy=y0.copy(); yy[free]=r.x
    print('  c1',343*yy[0],'c2 round residual', np.abs(343*yy[1:17]-np.round(343*yy[1:17])).max() if mode=='fix12' else 0)
    np.save(HERE+'/il_opt_'+mode+'_y.npy', yy)
    print('  E',Egrad(yy)[0])
