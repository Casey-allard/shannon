import sys, numpy as np, time
sys.path.insert(0, '/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/scripts')
from m1_c7_fft_wedderburn_engine import C7FFTWedderburnEngine
t0=time.time()
eng=C7FFTWedderburnEngine(3)
print('build sec', time.time()-t0)
print('n_vars', eng.n_vars)
k=eng.k_of_orb
for kk in [1,2,3,4]: print('k',kk,'count', (k==kk).sum())
y=np.load('/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/round6/archive_synth/il_n3_y.npy')
print('y shape', y.shape)
for kk in [1,2]:
    vals=y[k==kk]*343
    print('k',kk,'7^3*y:', np.round(vals,3)[:30])
    print('   integral?', np.max(np.abs(vals-np.round(vals))), 'sum', vals.sum())
print('2152? y0', y[0]*343)
