import sys, numpy as np
sys.path.insert(0, '/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/scripts')
from m1_c7_fft_wedderburn_engine import C7FFTWedderburnEngine
HERE='/home/callard/shannon/research/06_socratic_steps/socratic_step23_convocation/optimization_architect'
eng=C7FFTWedderburnEngine(3)
y=np.load(HERE+'/il_opt_fix12_y.npy')
W=eng.forward_Astar(y, add_E00=True)
ev=[np.linalg.eigvalsh(0.5*(M+M.T)) for M in W]
mine=min(float(e[0]) for e in ev); E=sum(float(np.sum(np.minimum(e,0)**2)) for e in ev); nneg=sum(int((e<0).sum()) for e in ev)
c=343*y
print('c1',c[0],'c2',np.round(c[1:17],6).tolist())
print('E',E,'mineig',mine,'nneg',nneg)
print('c3 frac max dist to int', np.abs(c[17:423]-np.round(c[17:423])).max(), 'c4', np.abs(c[423:]-np.round(c[423:])).max())
