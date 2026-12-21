import numpy as np, itertools, sys, time, warnings
warnings.filterwarnings('ignore')
sys.path.insert(0,'/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2/pod2_vrana')
import graphlib as gl
from explore_lp import ConeLP, w_of, check_pair

G={'K2':gl.clique_graph(2),'K3':gl.clique_graph(3),'K4':gl.clique_graph(4),'K5':gl.clique_graph(5),
   'C4':gl.cycle(4),'C5':gl.cycle(5),'C6':gl.cycle(6),'C7':gl.cycle(7),'C8':gl.cycle(8),'C9':gl.cycle(9),
   'Cbar7':gl.complement(gl.cycle(7)),'Pet':gl.petersen(),'P3':gl.path(3),'P6':gl.path(6),
   'K33':gl.complement(gl.disjoint_union(gl.clique_graph(3),gl.clique_graph(3))) }
# fix K33? K3,3 = complement of K3 disj K3; fine
import explore_lp as E
E.G=G
for gn,hn in [('K2','C7'),('K3','C7'),('K4','C7'),('K5','C7'),('K3','K3'),('K4','K4'),('K3','K4'),('C7','C9'),('C9','C9'),('C7','Pet'),('C9','Pet'),('K3','K5'),('C8','C7'),('C6','C7'),('K33','C7'),('K33','C5'),('K33','K33')]:
    try:
        check_pair(gn,hn,ntrials=120)
    except Exception as e:
        print('ERR',gn,hn,e)
