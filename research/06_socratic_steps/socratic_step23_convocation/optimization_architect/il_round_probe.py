import sys, numpy as np, time, math
sys.path.insert(0, '/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/scripts')
from m1_c7_fft_wedderburn_engine import C7FFTWedderburnEngine
HERE='/home/callard/shannon/research/06_socratic_steps/socratic_step23_convocation/optimization_architect'
eng=C7FFTWedderburnEngine(3)
y=np.load('/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/round6/archive_synth/il_n3_y.npy')
c=343*y; print('c1',c[0])
c=c*34.0/c[0]
def viol(cvec):
    W=eng.forward_Astar(cvec/343.0, add_E00=True)
    neg=0.0; mine=0.0; cnt=0
    for M in W:
        ev=np.linalg.eigvalsh(0.5*(M+M.T))
        neg+=float(np.sum(np.minimum(ev,0.0)**2)); mine=min(mine,float(ev[0])); cnt+=int(np.sum(ev<0))
    return neg, mine, cnt
print('scaled real optimum', viol(c), 'c1',c[0])
cr=np.round(c); cr[0]=34.0
print('rounded', viol(cr), 'c1',cr[0], 'nchanged', np.sum(np.abs(cr-c)>1e-12))
print('percentiles of frac part', np.round(np.percentile(np.abs(c-np.round(c)),[50,90,99,99.9]),3))
# also test: round only k<=3, keep k4 continuous
c3=c.copy(); c3[eng.k_of_orb<=3]=np.round(c3[eng.k_of_orb<=3]); c3[0]=34
print('k<=3 rounded, k4 cont', viol(c3))
# k<=2 rounded only
c2=c.copy(); c2[eng.k_of_orb<=2]=np.round(c2[eng.k_of_orb<=2]); c2[0]=34
print('k<=2 rounded only', viol(c2))
# test if c1=34 feasible continuous: scale and check (should be small viol)