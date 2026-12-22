import json,os,numpy as np,itertools,math
D0='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase96'; W=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); FN={}; exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'verify_lib_ref.py')).read().split("from collections import Counter")[0],FN)
# canonical factors
K9=[[1,4,0,5,0,6,1,6,4],[0,0,1,0,0,1,0,3,5],[0,0,0,0,1,4,2,4,6]]
K15=[[1,0,0,3,4,0,0,1,0,0,2,0,1,0,0],[0,1,0,2,0,0,0,3,0,0,0,0,6,0,3],[0,0,1,0,0,0,2,0,0,0,0,5,0,3,0],[0,0,0,0,0,1,0,0,5,0,5,3,0,0,0],[0,0,0,0,0,0,0,0,0,1,0,0,5,0,3]]
K18=[[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0],[0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0],[0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0],[0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5],[0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3],[0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0]]
K21=[[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,2],[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,1,0,0,0,0,5],[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],[0,0,0,0,1,0,0,0,0,5,0,0,4,0,0,5,6,1,0,0,0],[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,2,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]]
D3=np.array([[0,0,0],[1,1,1],[6,6,6]],dtype=np.int8); D15=np.array(FN['mitm_D'](K15)); D18=np.array(FN['mitm_D'](K18)); D21=np.array(FN['mitm_D'](K21)); D9=np.array(FN['mitm_D'](K9)); D30=np.load('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase94/pod_v_verify/c7-v-w5/outputs/candidate_n30_D.npy')
def blockdiag(A,B):
 return np.array([np.concatenate([a,b]) for a in A for b in B],dtype=np.int8)
D24old=blockdiag(D21,D3); D27old=blockdiag(D18,D9)
Bs={'n3':(D3,0),'n15':(D15,8),'n18':(D18,16),'n21':(D21,10),'n24':(D24old,10),'n27':(D27old,16),'n30new':(D30,22)}
u=1/(2*math.cos(math.pi/7)); delta21=0.946897810168119208484-0.946302473908215369 # baseline - coset t*
print('u',u,'delta21',delta21)
prior={'n24':1.0993884731217695,'n33':1.5059860904577345,'n36':1.6343827662191055,'n39':1.7670465138281473,'n42':1.8937956203362384,'n45':2.0462862832898887,'n48':2.1857819232274782,'n51':2.3125310297355693}
w2=json.load(open('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase95/pod_e_entropy/members/c7-e-w2/submission.json'))
out={'u':u,'delta21_baseline_minus_pm_tstar':delta21,'B':{},'A21_candidates':{}}
for lab,(DB,j) in Bs.items():
 wt=np.sum(DB!=0,axis=1); uw=u**wt; Z=float(uw.sum()); pzero=float(uw[DB[:,j]==0].sum()/Z); pnz=1-pzero; maxgain=delta21*(1-1/Z); actual=delta21*pnz; out['B'][lab]={'nRows':len(DB),'j':j,'Z_B':Z,'pzero_j':pzero,'pnonzero_j':pnz,'gain_singlecolumn_pred':actual,'absolute_theoretical_maxgain_1minusZeroVecMass':maxgain,'bound_remaining_gain_over_singlecol':maxgain-actual,'Z_identity_1_over_pzero_times?':1/(Z*pzero)}; print(lab,'rows',len(DB),'Z',round(Z,9),'pzero',round(pzero,9),'pnz',round(pnz,9),'gainpred',actual,'absmax',maxgain)
for r in w2['new_records']:
 n=r['n']; A=r['A']; B=r['B']; lab=('n30new' if str(B)=='30' else 'n'+str(B)); rf=r['Rphi_float']; imp=prior['n'+str(n)]-rf
 if A==21:
  pp=out['B'][lab]; out['A21_candidates']['n'+str(n)]={'A':A,'B':lab,'j':r['j'],'actual_improvement_priorcurrent_minus_new_float':imp,'predicted_delta21_times_pnonzero':pp['gain_singlecolumn_pred'],'difference':imp-pp['gain_singlecolumn_pred'],'absolute_upper_gain_bound':pp['absolute_theoretical_maxgain_1minusZeroVecMass'],'room_before_bound':pp['absolute_theoretical_maxgain_1minusZeroVecMass']-imp,'new_Rphi_float':rf}; print('n',n,'imp',imp,'pred',pp['gain_singlecolumn_pred'],'diff',imp-pp['gain_singlecolumn_pred'],'absmax',pp['absolute_theoretical_maxgain_1minusZeroVecMass'],'room',pp['absolute_theoretical_maxgain_1minusZeroVecMass']-imp)
 else:
  out['A21_candidates']['n'+str(n)]={'A':A,'B':lab,'note':'A=n12 not A21; delta12 coset gain; actual gain = imp','actual_gain':imp,'psinglecol':r.get('pnz_float'),'delta12':imp/r.get('pnz_float',float('nan')) if r.get('pnz_float') else None}; print('n',n,'A',A,'imp',imp,'pnz',r.get('pnz_float'))
# n33 theoretical absolute max using delta12 and ZB n21
D21B=out['B']['n21']; delta12=0.5590882802896138-0.5555363850341766; out['n33_bound']={'delta12':delta12,'pnonzero_singlecol':D21B['pnonzero_j'],'singlecol_gain':delta12*D21B['pnonzero_j'],'absolute_maxgain_1minusZeroVecMass':delta12*(1-1/D21B['Z_B']),'best_possible_Rphi_absolute_floor':1.5042213188876499-(delta12*(1-1/D21B['Z_B'])-delta12*D21B['pnonzero_j']),'note':'floor if every y except zero-vector mapped to ±t12; finite SA/rank1 searches no lower than singlecol'}
print('n33 bound',out['n33_bound']); json.dump(out,open(W+'/outputs/independent_phase96_rank1_bounds.json','w'),indent=1)
