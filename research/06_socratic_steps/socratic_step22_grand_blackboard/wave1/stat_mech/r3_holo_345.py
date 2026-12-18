import numpy as np, json, itertools, math, time
from scipy.optimize import linear_sum_assignment
import importlib.util
spec=importlib.util.spec_from_file_location('h','r3_holo_d2_all.py'); h=importlib.util.module_from_spec(spec); spec.loader.exec_module(h)

c7_3 = np.array([[0,1,1],[0,4,2],[0,4,4],[0,6,0],[0,6,5],[1,1,4],[1,1,6],[1,3,0],[1,6,3],[2,1,2],[2,3,3],[2,3,5],[2,5,6],[2,6,1],[3,0,4],[3,0,6],[3,2,0],[3,4,1],[3,5,4],[4,0,2],[4,2,5],[4,3,3],[4,4,6],[5,0,5],[5,1,0],[5,3,1],[5,5,2],[5,5,4],[5,6,0],[6,0,3],[6,2,3],[6,2,5],[6,4,6]],dtype=np.int16)

def get_d4():
    j=json.load(open('/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/euler_d4_108.json'))
    return np.array(j['vertices'],dtype=np.int16)
def get_d5():
    j=json.load(open('/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1b_q3/baseR5_data.json'))
    return np.array([[(v//(7**k))%7 for k in range(5)] for v in j['I_tandon']],dtype=np.int16)

def check_indep(P):
    P=np.asarray(P,dtype=np.int16); M=len(P); d=P.shape[1]
    for i in range(M):
        for j in range(i+1,M):
            if np.all(np.minimum((P[i]-P[j])%7,(P[j]-P[i])%7)<=1): return False
    return True

if __name__=='__main__':
    codes={}
    codes['d3_33']=(c7_3.tolist(),10)
    d4=get_d4(); codes['d4_108']=(d4.tolist(),33)
    d5=get_d5(); codes['d5_367']=(d5.tolist(),108)
    for k,(C,a) in codes.items():
        print(k,'n',len(C),'indep',check_indep(C),'d',len(C[0]),'a',a,'loss',7*a-2*len(C), flush=True)
    out={}
    for name,(C,a) in codes.items():
        C=[tuple(int(x) for x in w) for w in C]; d=len(C[0])
        rec=[]
        for ax in range(d):
            t0=time.time()
            Y,ap=h.bags_for_vec(C,ax,d)
            assert ap==a
            masks=h.legal_masks(Y,a)
            sizes=[int(m.sum()) for m in masks]
            # random search
            trials= {3:3000, 4:800, 5:300}[d]
            best,lens,bp=h.random_loop_search(masks,a,trials,seed=100*ax+7)
            rec.append(dict(axis=ax,bagsizes=[len(y) for y in Y],mask_sizes=sizes,best_odd=best,cyclens=lens,gamma_lb=best/a,trials=trials,secs=round(time.time()-t0,1)))
            print(f'{name} axis {ax}: bags {[len(y) for y in Y]} masksizes {sizes} best_odd {best}/{7*a-2*len(C)} gamma_lb {best/a:.4f} lens {lens} t={time.time()-t0:.1f}s', flush=True)
        out[name]={'a':a,'M':len(C),'loss':7*a-2*len(C),'axes':rec}
        json.dump(out, open('r3_holonomy_profile_345.json','w'), indent=1)
    print('saved')
