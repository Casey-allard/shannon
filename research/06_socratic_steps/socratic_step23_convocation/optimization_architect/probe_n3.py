import sys, time, numpy as np
sys.path.insert(0, '/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/scripts')
from m1_c7_fft_wedderburn_engine import C7FFTWedderburnEngine
t0=time.time()
eng=C7FFTWedderburnEngine(3)
print('init_sec', round(time.time()-t0,2))
print('n_vars', eng.n_vars)
print('kcounts', np.bincount(eng.k_of_orb))
print('n_subblocks', eng.n_subblocks, 'maxdim', eng.max_subblock_dim)
print('subblock dims top', sorted([s['dim'] for s in eng.subblocks], reverse=True)[:15])
print('subblock keys', list(eng.subblocks[0].keys()))
y=np.load('/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/round6/archive_synth/il_n3_y.npy')
print('y shape', y.shape, 'N*y0', 343*y[0])
c = 343*y
for k in (1,2,3,4):
    m = eng.k_of_orb==k
    ck = c[m]
    print('k',k,'n',m.sum(),'min',ck.min(),'max',ck.max(),'n near-int',np.sum(np.abs(ck-np.round(ck))<1e-6), 'mean frac', np.mean(np.abs(ck-np.round(ck))))
print('y0', y[0], '343*y0', 343*y[0])
# pair moments distribution
m2 = eng.k_of_orb==2
print('k2 c values', np.round(c[m2],3)[:30])
np.save('/home/callard/shannon/research/06_socratic_steps/socratic_step23_convocation/optimization_architect/il_n3_c_proxy.npy', c)
np.save('/home/callard/shannon/research/06_socratic_steps/socratic_step23_convocation/optimization_architect/koforb.npy', eng.k_of_orb)