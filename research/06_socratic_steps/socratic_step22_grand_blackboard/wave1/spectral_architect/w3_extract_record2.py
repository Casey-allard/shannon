import numpy as np
import w3_search as ws, w3_mixed as wm
src=open('/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/frontier/cycle21_recovery/cycle21_ur1pp_cert.py').read()
def seg(a,b):
    i=src.index(a); j=src.index(b,i); return src[i:j]
ns={'np':np,'itertools':__import__('itertools'),'U1_7_F':wm.U1,'U1_5_F':1.0/(2*np.cos(np.pi/5))}
exec(seg('def circ_mat(','def coords_to_vec'),ns)
exec(seg('def polish_exact(','def reduce_component_nonsingular'),ns)
exec(seg('def build_blurred_IS(','def polish_exact('),ns)
print('loaded', [k for k in ns if k.startswith(('circ','apply','build','polish','coords'))])
words=ws.load_words(); d,k=5,4
p0=ns['build_blurred_IS'](np.array(words[d]),d,k,0)
p0b=ws.blurred_init(np.array(words[d]),d,k,0,blur=0.04)
print('init same',np.max(np.abs(p0-p0b)))
r=ns['polish_exact'](5,4,p0,beta=1.0,max_iter=1500)
print('record polish_exact result:', r[0], 'kkt',r[1],'supp',len(r[2]))
