#!/usr/bin/env python3
"""Phase40/w4: verify new greedy systematic hitting G and evaluate via general n21 MITM."""
import importlib.util,itertools,json,math,pathlib,time
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
OUT=ROOT/'outputs'/'02_verify_eval.json'
P36=ROOT.parents[2]/'phase36/pod_s_spectral/w1_n21_direct/scripts/01_n21_products.py'
spec=importlib.util.spec_from_file_location('p36',P36);p36=importlib.util.module_from_spec(spec);spec.loader.exec_module(p36)
P=7;U1=p36.U1
def makeG(chosen):
    G=np.zeros((7,21),dtype=np.int64);G[:,:7]=np.eye(7,dtype=np.int64);G[:,7:]=np.array(chosen,dtype=np.int64).T%P;return G
def verify(G):
    co=np.array(list(itertools.product(range(7),repeat=7)),dtype=np.int8);K=(co.astype(np.int16)@G)%7;zero=np.all(K==0,axis=1);bad=int(np.sum((~zero)&(~np.any((K==3)|(K==4),axis=1))))
    return {'size':int(len(co)),'nonzero':int(np.sum(~zero)),'hitting_bad':bad,'all_nonzero_hit':bad==0,'rank':int(np.linalg.matrix_rank(G))}
def getD(G):
    DL=np.array(list(itertools.product([0,1,6],repeat=10)),dtype=np.int8)
    DR=np.array(list(itertools.product([0,1,6],repeat=11)),dtype=np.int8)
    SL=(DL.astype(np.int16)@G[:,:10].T)%P;SR=(DR.astype(np.int16)@G[:,10:].T)%P
    SD={}
    for i,row in enumerate(SL):SD.setdefault(tuple(int(x) for x in row),[]).append(i)
    pairs=[]
    for j,row in enumerate(SR):
        need=tuple(int(x) for x in ((-row)%P))
        if need in SD:
            for i in SD[need]:pairs.append((i,j))
    D=np.empty((len(pairs),21),dtype=np.int8)
    for q,(i,j) in enumerate(pairs):D[q,:10]=DL[i];D[q,10:]=DR[j]
    return D
def evaluate(G):
    t=time.time();D=getD(G);wt=np.sum(D!=0,axis=1);w=np.array([U1**int(x) for x in wt]);Z=float(w.sum());pd=w/Z;Ea=float(np.sum(pd*wt));Cfull=float(np.sum(pd*pd));target=Ea*math.log(1/U1)
    res=int(np.max(np.abs(((G@D.T)%P).astype(int)))) if len(D) else None
    st=p36.stats(D,w,range(21),21)
    return {'D_size':int(len(D)),'weight_hist':{str(int(k)):int(v) for k,v in zip(*np.unique(wt,return_counts=True))},'Z':Z,'E_a':Ea,'target':target,'C_full':Cfull,'max_GDt':res,'stats':st,'seconds':time.time()-t}
def main():
    w1path=ROOT.parents[2]/'phase39/pod_s_spectral/w1_general_covers/outputs/01_explore_greedy.json'
    w1chosen=json.loads(w1path.read_text())['chosen']
    newchosen=json.loads((ROOT/'outputs'/'01_alt_greedy.json').read_text())['trials'][0]['chosen']
    out={'candidates':{}}
    for name,ch in [('w1_reference',w1chosen),('new_alt_greedy_seed20261240',newchosen)]:
        G=makeG(ch);print(name,'verify...',flush=True);hv=verify(G);print('verify',hv,flush=True);ev=evaluate(G);out['candidates'][name]={'G':G.tolist(),'extra_columns':ch,'hitting':hv,'evaluation':ev};print(name,'D',ev['D_size'],'R2',ev['stats']['R2'],'Rphi',ev['stats']['R_phi'],'RJ',ev['stats']['R_J'],'Rfull',ev['stats']['R_full'],'Ea',ev['E_a'],'sec',ev['seconds'],flush=True)
    out['comparison']={'direct_best_R2':0.050201623218,'direct_best_Rphi':1.053952245685,'phase39_w1_R2':1.082317860029,'phase39_w1_Rphi':1.594580738673}
    (ROOT/'outputs'/'02_verify_eval.json').write_text(json.dumps(out,indent=2)+'\n');print('wrote',ROOT/'outputs'/'02_verify_eval.json')
if __name__=='__main__':main()
