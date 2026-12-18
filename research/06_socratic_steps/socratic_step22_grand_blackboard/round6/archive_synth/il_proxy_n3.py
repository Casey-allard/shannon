import sys, json, time
import numpy as np
sys.path.insert(0, "/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/scripts")
from m1_c7_fft_wedderburn_engine import C7FFTWedderburnEngine

t0=time.time()
eng=C7FFTWedderburnEngine(3)
print("build", time.time()-t0, "nvars", eng.n_vars, flush=True)
aud=eng.run_audit_0()
print("audit", str(aud)[:300], flush=True)
sol=eng.solve_admm(signed=False, max_iters=1200, rho_init=5.0, tol=1e-8, log_every=300)
print("solve sec", time.time()-t0, flush=True)
print({k: sol[k] for k in sol if isinstance(sol[k],(int,float,str))})
np.save("/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/round6/archive_synth/il_n3_y.npy", sol["y"])
print("y0", sol["y"][0], "N*y0", 343*sol["y"][0])
k3 = eng.k_of_orb==3
y3 = sol["y"][k3]
print("n k3 orbits", k3.sum(), "pos", (y3>1e-9).sum(), "min pos", y3[y3>1e-9].min(), "1/343", 1/343)
print("num 0<y3<1/343", ((y3>1e-12)&(y3<1/343-1e-9)).sum(), "min over pos", y3[y3>1e-12].min())
print("sorted smallest pos 20", np.sort(y3[y3>1e-12])[:20])
print("median pos", np.median(y3[y3>1e-12]))
print("max", y3.max())
print("sorted all smallest 20", np.sort(y3)[:20])
print("sorted all largest 10", np.sort(y3)[-10:])
np.save("/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/round6/archive_synth/il_n3_k3mask.npy", k3)
print("done")
