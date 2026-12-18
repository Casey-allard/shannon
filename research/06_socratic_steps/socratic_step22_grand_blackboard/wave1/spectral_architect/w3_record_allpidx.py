import numpy as np, itertools
import w3_search as ws, w3_mixed as wm
src=open('/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/frontier/cycle21_recovery/cycle21_ur1pp_cert.py').read()
def seg(a,b):
    i=src.index(a); j=src.index(b,i); return src[i:j]
ns={'np':np,'itertools':itertools,'U1_7_F':wm.U1,'U1_5_F':1.0/(2*np.cos(np.pi/5))}
exec(seg('def circ_mat(','def coords_to_vec'),ns)
exec(seg('def coords_to_vec(','def build_blurred_IS('),ns)
exec(seg('def build_blurred_IS(','def polish_exact('),ns)
exec(seg('def polish_exact(','def reduce_component_nonsingular'),ns)
words=ws.load_words()
for pidx in range(5):
    p0=ns['build_blurred_IS'](np.array(words[5]),5,4,pidx)
    r=ns['polish_exact'](5,4,p0,beta=1.0,max_iter=1500)
    print(pidx, r[0], r[1], len(r[2]))
