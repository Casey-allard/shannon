import sys, time
sys.path.insert(0, '/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2/pod4_witness/explore')
from msquad_core import *
for n in [3,4,5]:
    print('cycle', n, exact_q(cycle(n))[:2], 'alpha/recip', F(1, n//2 if n%2 else n//2))
for name,A in [('C5',cycle(5)),('C7',cycle(7)),('Cbar7',complement(cycle(7))),('P3',path(3)),('P6',path(6))]:
    t=time.time(); q,info,sing=exact_q(A); print(name,'q=',q,'1/q=',float(1/q),'support',info[0],'x=',[str(v) for v in info[1]],'sing',sing,'t=%.2f'%(time.time()-t))
