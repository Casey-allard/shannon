#!/usr/bin/env python3
"""Phase36 final candidate assembly and hitting verification."""
import importlib.util,itertools,json,pathlib,time
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
OUT=ROOT/'outputs'/'03_final_check.json'
spec=importlib.util.spec_from_file_location('n12',ROOT.parents[2]/'phase29/pod_s_spectral/w4_n12_opt/scripts/01_n12_search.py');n12=importlib.util.module_from_spec(spec);spec.loader.exec_module(n12)
def hit(K):
    ks=np.array(list(itertools.product(range(7),repeat=7)),dtype=np.int16);ks=ks[np.any(ks!=0,axis=1)]
    for start in range(0,len(ks),40000):
        kk=(ks[start:start+40000]@np.asarray(K,dtype=np.int64))%7
        if not np.all(np.any((kk==3)|(kk==4),axis=1)):return False
    return True
# n12 Kstar order best
K6star=np.array([[0,2,3,1,1,0],[1,5,3,2,0,2]])
K12=np.zeros((4,12),dtype=np.int64);K12[:2,:6]=K6star;K12[2:,6:]=K6star
order=[6,9,7,0,8,3,4,5,2,11,10,1];K12o=K12[:,order]
r12=n12.analyze(K12o,do_hit=True)
K9=np.array([[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]])
# direct sum K12o (dim4,w12)+K9(dim3,w9)=dim7,w21
Kd=np.zeros((7,21),dtype=np.int64);Kd[:4,:12]=K12o;Kd[4:,12:]=K9
# shear baseline K18=n9R2x2 + line with s=0
K18=np.zeros((6,18),dtype=np.int64);K18[:3,:9]=K9;K18[3:,9:]=K9
Ks=np.zeros((7,21),dtype=np.int64);Ks[:6,:18]=K18;Ks[6,18:]=[1,2,3]
out={'n12_Kstar_order':{'R2':r12['R2'],'R_phi':r12['R_phi'],'R_J':r12['R_J'],'R_full':r12['R_full'],'D':r12.get('A_size')},
 'direct_sum_K12order_plus_K9':{'R2':r12['R2']+0.006290758767102833,'R_phi':r12['R_phi']+0.516431574789006,'R_J':r12['R_J']-0.020822570099733,'R_full':r12['R_full']+0.003175784868794,'K':Kd.tolist()},
 'shear_baseline_K18_n9R2x2_plus_line':{'R2':0.09383272862286551,'K':Ks.tolist()}}
print('verify direct hitting...');out['direct_sum_K12order_plus_K9']['hitting_all_823542']=hit(Kd)
print('verify shear hitting...');out['shear_baseline_K18_n9R2x2_plus_line']['hitting_all_823542']=hit(Ks)
OUT.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2)[:2000]);print('wrote',OUT)
