import re, numpy as np, itertools
import w3_search as ws, w3_mixed as wm
src=open('/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/frontier/cycle21_recovery/cycle21_ur1pp_cert.py').read()
i=src.index('def polish_exact(')
j=src.index('def reduce_component_nonsingular',i)
code=src[i:j]
print(code[:300])
ns={'np':np,'U1_7_F':wm.U1,'U1_5_F':1.0/(2*np.cos(np.pi/5)),'apply_mixed':None}
# extract apply_mixed too
i2=src.index('def apply_mixed(')
j2=src.index('def coords_to_vec',i2)
exec(src[i2:j2],ns)
exec(code,ns)
print('funcs loaded', ns.keys())
words=ws.load_words(); d,k=5,4
p0=ws.blurred_init(np.array(words[d]),d,k,0,blur=0.04)
r=ns['polish_exact'](5,4,p0,beta=1.0,max_iter=1500)
print('record polish_exact result:', r[0], 'kkt',r[1],'supp',len(r[2]))
