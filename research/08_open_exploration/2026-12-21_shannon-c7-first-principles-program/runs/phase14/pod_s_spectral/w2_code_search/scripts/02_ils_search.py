#!/usr/bin/env python3
"""ILS / random destroy-repair search for independent sets >225 in G boxtimes G (G=Q_H(1123))."""
import json, sys, time, random
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE)); import search_lib
OUT=HERE.parent/"outputs"; OUT.mkdir(exist_ok=True)
p=HERE.parents[3]/"phase12/pod_s_spectral/w3_alpha_quotients/outputs"
A=np.load(p/"A_E_1123.npy"); ind=np.load(p/"ind_E_1123_ils.npy").astype(int)
N=343; Amask=sum(1<<int(y) for y in ind)
rng=random.Random(20261225)
def make_state():
    return search_lib.State(A,{int(x):Amask for x in ind})
def repair(st, mode="random", rng=rng):
    while True:
        candidates=[x for x in range(N) if st.allowed[x]]
        if not candidates: return st
        if mode=="random": x=rng.choice(candidates)
        elif mode=="min": x=min(candidates,key=lambda i: st.allowed[i].bit_count())
        elif mode=="max": x=max(candidates,key=lambda i: st.allowed[i].bit_count())
        else: x=rng.choice(candidates)
        m=st.allowed[x]; k=m.bit_count()
        if k==1: y=(m&-m).bit_length()-1
        elif mode=="min": y=(m&-m).bit_length()-1
        else: y=rng.choice([i for i in range(N) if (m>>i)&1])
        st.add(x,int(y))
def main(seconds=120):
    t0=time.time(); st=make_state(); best_size=st.size(); best_pairs=st.pairs()
    print('start',best_size,flush=True)
    stats={"seconds_limit":seconds,"best_size":best_size,"iterations":0,"improved":False,"hist":{}}
    it=0
    while time.time()-t0<seconds:
        it+=1
        # perturb current (restart from best each trial)
        st=search_lib.State(A,{x:m for x,m in enumerate(best_F)}) if it>1 else st
        k=rng.choice([1,2,2,3,3,4,5,6,8])
        pairs=st.pairs(); chosen=rng.sample(pairs,min(k,len(pairs)))
        for x,y in chosen: st.remove(x,y)
        mode=rng.choice(["random","random","random","min","max"])
        st=repair(st,mode)
        sz=st.size()
        if sz>best_size:
            best_size=sz; best_pairs=st.pairs(); best_F=st.F[:]
            stats["improved"]=True; stats["best_size"]=best_size
            json.dump({"best_size":best_size,"pairs":[list(map(int,p)) for p in best_pairs],"iterations":it,"seconds":round(time.time()-t0,2)},open(OUT/"02_ils_best.json","w"))
            print('IMPROVED',best_size,'it',it,'time',round(time.time()-t0,1),flush=True)
        if it==1: best_F=st.F[:]
        if it%200==0:
            print('it',it,'best',best_size,'cur',sz,'t',round(time.time()-t0,1),flush=True)
    stats["iterations"]=it; stats["seconds"]=round(time.time()-t0,2); stats["best_size"]=best_size
    with open(OUT/"02_ils_result.json","w") as f: json.dump(stats,f,indent=2)
    return best_size,best_pairs
if __name__=="__main__":
    sec=int(sys.argv[1]) if len(sys.argv)>1 else 120
    best,pairs=main(sec)
    print('DONE best',best,'first',pairs[:5],flush=True)
    # save final best if improved; otherwise save baseline witness 225
    if best<=225:
        json.dump({"best_size":225,"pairs":[[int(x),int(y)] for x in ind for y in ind],"note":"no improvement over product"},open(OUT/"02_ils_best.json","w"))
