#!/usr/bin/env python3
"""Phase92/w4: independent exact subset DP verifier for n18 D2069 and n21 D7721 coordinate orders.
Builds full D via MITM, compiles/runs own C++ substring-DP helper, full validates optimum/order(s) with full-kernel stats/hitting/rank.
"""
import importlib.util,itertools,json,pathlib,subprocess,time,os
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
P52=ROOT.parents[2]/'phase52/pod_s_spectral/w1_n18_from_n15/scripts/fast_stats.py';spec=importlib.util.spec_from_file_location('fs',P52);fs=importlib.util.module_from_spec(spec);spec.loader.exec_module(fs);u=fs.U1
P=7;t0=time.time();OUT=ROOT/'outputs'/'01_exact_dp_verify.json'
# Full MITM builders (same own code as prior independent products)
def mitmD(K,split):
    K=np.asarray(K,dtype=np.int64)%P;m=K.shape[0];nL,nR=split;DL=np.array(list(itertools.product((0,1,6),repeat=nL)),dtype=np.int8);DR=np.array(list(itertools.product((0,1,6),repeat=nR)),dtype=np.int8);SL=(DL.astype(np.int16)@K[:,:nL].T.astype(np.int16))%P;SR=(DR.astype(np.int16)@K[:,nL:].T.astype(np.int16))%P
    def codes(S):
        c=np.zeros(len(S),dtype=np.int32);mul=1
        for j in range(m):c+=S[:,j].astype(np.int32)*mul;mul*=7
        return c
    cL=codes(SL);cR=codes(((-SR)%P).astype(np.int16));uL,invL,cntL=np.unique(cL,return_inverse=True,return_counts=True);uR,invR,cntR=np.unique(cR,return_inverse=True,return_counts=True);common,iL,iR=np.intersect1d(uL,uR,return_indices=True);oL=np.argsort(invL,kind='stable');oR=np.argsort(invR,kind='stable');sL=np.concatenate([[0],np.cumsum(cntL)]);sR=np.concatenate([[0],np.cumsum(cntR)]);lip=[];rip=[]
    for k in range(len(common)):
        la=oL[sL[iL[k]]:sL[iL[k]+1]];ra=oR[sR[iR[k]]:sR[iR[k]+1]];lip.append(np.repeat(la,len(ra)));rip.append(np.tile(ra,len(la)))
    li=np.concatenate(lip);ri=np.concatenate(rip);D=np.concatenate([DL[li],DR[ri]],axis=1);wt=np.array([u**int(np.sum(d!=0)) for d in D]);return D,wt
def hit(K):
    m=K.shape[0];ks=np.array(list(itertools.product(range(7),repeat=m)),dtype=np.int8);ks=ks[np.any(ks!=0,axis=1)];bad=0
    for st in range(0,len(ks),100000):
        kk=(ks[st:st+100000].astype(np.int16)@K.astype(np.int16))%P;bad+=int(np.sum(~np.any((kk==3)|(kk==4),axis=1)))
    return {'nonzero':int(len(ks)),'bad':bad,'rank':int(np.linalg.matrix_rank(K))}
K18=np.array([[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0],[0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0],[0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0],[0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5],[0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3],[0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0]],dtype=np.int64)
K21=np.array([[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,5],[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,6,0,0,0,0,2],[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],[0,0,0,0,1,0,0,0,0,2,0,0,4,0,0,2,6,1,0,0,0],[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,5,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]],dtype=np.int64)
K12=np.array([[1,0,0,0,2,2,0,0,0,3,0,0],[0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]],dtype=np.int64)
# compile helper
src=ROOT/'scripts'/'exact_dp.cpp';exe=ROOT/'outputs'/'exact_dp';tempD=ROOT/'outputs'/'_tmpD.bin'
subprocess.run(['g++','-O3','-std=c++17','-o',str(exe),str(src)],check=True)
print('compiled',flush=True)
results={}
for name,K,split in [('n18',K18,(9,9)),('n21',K21,(10,11))]:
    D,wt=mitmD(K,split);print(name,'D',len(D),'MITMtime',round(time.time()-t0,2),flush=True)
    # write D mapped {-1,0,1}: F7 values 6->-1,1->1,0->0
    Dm=np.where(D==6,-1,np.where(D==1,1,0)).astype(np.int8);f=open(tempD,'wb');f.write(np.array([len(D)],dtype=np.int32).tobytes());f.write(Dm.tobytes());f.close()
    outjson=ROOT/'outputs'/f'dp_{name}.json';t1=time.time()
    subprocess.run([str(exe),str(K.shape[1]),str(tempD),str(outjson)],check=True,timeout=600)
    r=json.loads(outjson.read_text());print(name,'exact DP result',r,'runtime',round(time.time()-t1,2),flush=True)
    # validate optimal order full stats and baseline order full stats using K permuted; D stats full state
    order=r['optimal_order'];Kord=K[:,order]
    st=fs.stats_fast(D[:,order] if False else mitmD(Kord,split)[0], mitmD(Kord,split)[1], K.shape[1]) if False else None
    # Full independent D rebuild for ordered K to validate (no slicing)
    D2,wt2=mitmD(Kord,split);st2=fs.stats_fast(D2,wt2,K.shape[1]);hv=hit(Kord)
    stbase=fs.stats_fast(D,wt,K.shape[1])
    results[name]={'D':len(D),'opt_order':order,'opt_Rphi':r['min_Rphi'],'opt_R2':float(st2['R2']),'opt_RJ':float(st2['R_J']),'opt_Rfull':float(st2['R_full']),'opt_E':float(st2['E_a']),'opt_target':float(st2['target']),'opt_Cfull':float(st2['C_full']),'opt_EC':st2['EC'],'opt_rank':hv['rank'],'opt_hitbad':hv['bad'],'opt_hitnonzero':hv['nonzero'],'baseline_identity_Rphi':float(stbase['R_phi']),'baseline_R2':float(stbase['R2']),'baseline_RJ':float(stbase['R_J']),'baseline_Rfull':float(stbase['R_full']),'states_collision':r['states_collision'],'dfs_nodes':r['dfs_nodes'],'cost_ops':r['cost_ops'],'cost_time_s':r['cost_time_s'],'dp_time_s':r['dp_time_s'],'n_optimal_orders_tol1e-9':r['n_optimal_orders_tol1e-9'],'n_optimal_paths_to_best_state':r['n_optimal_paths_to_best_state'],'optimal_order_K':Kord.tolist()}
    print(name,'full validate opt Rphi',st2['R_phi'],'R2',st2['R2'],'hitbad',hv['bad'],'rank',hv['rank'],'baseline',stbase['R_phi'],flush=True)
OUT.write_text(json.dumps({'results':results,'wall':time.time()-t0},indent=2)+'\n')
# cleanup temp binary/D temp
try: tempD.unlink(); exe.unlink()
except Exception: pass
print('wrote',OUT,'wall',time.time()-t0)
