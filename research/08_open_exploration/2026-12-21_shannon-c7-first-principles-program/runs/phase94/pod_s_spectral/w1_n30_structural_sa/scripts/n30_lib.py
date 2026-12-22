"""n30_lib.py -- baseline full D362887 direct Cartesian D21×D9; arbitrary-n safe stats; base coordinate sign/permutation helpers."""
import itertools,math,os,importlib.util
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__))
spec=importlib.util.spec_from_file_location('n9s',os.path.join(HERE,'n9_search_lib.py')); n9=importlib.util.module_from_spec(spec); spec.loader.exec_module(n9)
spec=importlib.util.spec_from_file_location('n21',os.path.join(HERE,'n21_lib.py')); n21=importlib.util.module_from_spec(spec); spec.loader.exec_module(n21)
spec=importlib.util.spec_from_file_location('fs',os.path.join(HERE,'fast_stats_m3.py')); fs=importlib.util.module_from_spec(spec); spec.loader.exec_module(fs); U1=fs.U1
from seed_data import K30
def buildD_baseline():
 D21,wt21=n21.buildD(K30[:7,:21]); D9,wt9=n9.buildD(K30[7:,21:]); D=np.hstack([np.repeat(D21,len(D9),axis=0),np.tile(D9,(len(D21),1))]); W=np.repeat(wt21,len(D9)).astype(int)+np.tile(wt9,len(D21)).astype(int); return D,W
def weights_from_wt(wt): return np.array([U1**int(x) for x in wt])
# copy stats_fast_safe from phase93 n27_lib (works arbitrary n, no int64 overflow)
stats_fast_safe=n21.__dict__.get('stats_fast_safe',None)
if stats_fast_safe is None:
 spec=importlib.util.spec_from_file_location('n27',os.path.join(HERE,'n27_lib.py')); n27=importlib.util.module_from_spec(spec); spec.loader.exec_module(n27); stats_fast_safe=n27.stats_fast_safe
