import numpy as np, json, itertools
import importlib.util
spec=importlib.util.spec_from_file_location('h','r3_holo_d2_all.py'); h=importlib.util.module_from_spec(spec); spec.loader.exec_module(h)
from scipy.optimize import linear_sum_assignment

def diag(code,a,d,name):
    C=[tuple(int(x) for x in w) for w in code]
    for ax in range(d):
        Y,ap=h.bags_for_vec(C,ax,d); masks=h.legal_masks(Y,a)
        print('===',name,'axis',ax,'bags',[len(y) for y in Y])
        for r in range(7):
            M=masks[r]; rs=M.sum(1); cs=M.sum(0)
            cost=np.where(M,0.0,1e6); ri,ci=linear_sum_assignment(cost); pm=bool(np.all(M[ri,ci]))
            print('  r',r,'zero rows',int((rs==0).sum()),'minrow',int(rs.min()),'mincol',int(cs.min()),'perfmatch',pm,'row sums <3:',sorted(rs[rs<3].tolist())[:10])
        break

c7_3=np.array([[0,1,1],[0,4,2],[0,4,4],[0,6,0],[0,6,5],[1,1,4],[1,1,6],[1,3,0],[1,6,3],[2,1,2],[2,3,3],[2,3,5],[2,5,6],[2,6,1],[3,0,4],[3,0,6],[3,2,0],[3,4,1],[3,5,4],[4,0,2],[4,2,5],[4,3,3],[4,4,6],[5,0,5],[5,1,0],[5,3,1],[5,5,2],[5,5,4],[5,6,0],[6,0,3],[6,2,3],[6,2,5],[6,4,6]],dtype=np.int16)
j4=json.load(open('/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/euler_d4_108.json')); d4=np.array(j4['vertices'],dtype=np.int16)
diag(c7_3.tolist(),10,3,'d3_33')
diag(d4.tolist(),33,4,'d4_108')
