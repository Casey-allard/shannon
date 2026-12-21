"""01_n6_mixtures.py -- exact sparse n=6 R_phi/R2 evaluator validation and
non-product P6 face mixtures / tangent directions at HxH, u1.
Run pinned python -u -B -W error (~1-2 min).
"""
import itertools,json,math,os,time,importlib.util,sys
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
sys.path.insert(0,HERE); import sparse6_lib as sl
ROOT='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon'; CRP=os.path.join(ROOT,'research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program')
P=7
dirs=[(1,2,3),(1,2,4),(1,3,2),(1,3,5),(1,4,2),(1,4,5),(1,5,3),(1,5,4)]
xs3=list(itertools.product(range(7),repeat=3))
def Hvec(v):
 p=np.zeros(343)
 for i,x in enumerate(xs3):
  if sum(v[j]*x[j] for j in range(3))%7==0: p[i]=1/49
 return p
H=[Hvec(v) for v in dirs]
# n3 objective import for tangent slopes
spec=importlib.util.spec_from_file_location('obj',os.path.join(CRP,'runs/phase16/pod_s_spectral/w1_n3_optim/scripts/00_objective.py')); n3obj=importlib.util.module_from_spec(spec); spec.loader.exec_module(n3obj)
def ev(name,p):
 t=time.time(); r=sl.sequential6_sparse(p); r['name']=name; r['support']=int(np.sum(p>1e-15)); r['seconds']=round(time.time()-t,2); r['m']=float(r['m']); return r
def main():
 t0=time.time(); out={'values':[],'tangent':{},'notes':{}}
 P11=np.kron(H[0],H[0]); P22=np.kron(H[1],H[1]); P12=np.kron(H[0],H[1]); P21=np.kron(H[1],H[0])
 r=ev('H1xH1',P11); out['values'].append({k:r[k] for k in ['name','support','seconds','Rphi','R2','target','Ephi','Eneg','EH','m']}); print('H1xH1',r['Rphi'],r['R2'],'sec',r['seconds'],flush=True)
 # nonproduct mixtures of two hyperplane products
 for name,alpha,Q1,Q2 in [('mix_0.5_P11_P22',0.5,P11,P22),('mix_0.9_P11_P22',0.9,P11,P22),('mix_0.5_P12_P21',0.5,P12,P21),('mix_0.1_P11_P22',0.1,P11,P22)]:
  p=alpha*Q1+(1-alpha)*Q2; r=ev(name,p); out['values'].append({k:r[k] for k in ['name','support','seconds','Rphi','R2','target','Ephi','Eneg','EH','m']}); print(name,'support',r['support'],'Rphi',r['Rphi'],'R2',r['R2'],'sec',r['seconds'],flush=True)
 # tangent directions built from n3 v=H2-H1: v⊗H,H⊗v. Evaluate via n3 mixture + product additivity, and report n6 FE if needed.
 H1=H[0]; H2=H[1]; r3H1=n3obj.objective(H1,need_grad=False); r3H2=n3obj.objective(H2,need_grad=False)
 eps=1e-4; mix3=(1-eps)*H1+eps*H2; r3mix=n3obj.objective(mix3,need_grad=False)
 out['tangent']={'n3_H1':{'Rphi':r3H1['Rphi'],'R2':r3H1['R2']},'n3_H2':{'Rphi':r3H2['Rphi'],'R2':r3H2['R2']},
   'd1_v_tensor_H':{'epsilon':eps,'Rphi_n3_mix':r3mix['Rphi'],'R2_n3_mix':r3mix['R2'],'n6_Rphi_expected':r3mix['Rphi']+r3H1['Rphi'],'n6_R2_expected':r3mix['R2']+r3H1['R2'],'slope_Rphi':(r3mix['Rphi']-r3H1['Rphi'])/eps,'slope_R2':(r3mix['R2']-r3H1['R2'])/eps},
   'd2_H_tensor_v':'symmetric same slope by product additivity/coordinate exchange',
   'note':'v=H2-H1 is in ker W^tensor3; v outside H1 support >=0; hence v⊗H1 and H1⊗v are feasible tangent directions at H1xH1 (p=H1xH1+eps d feasible). Slopes positive; product additivity gives Rphi((1-eps)H1+eps H2)+Rphi(H1).'}
 # slopes from mixture values
 rHH=out['values'][0]; slopes={}
 for rec in out['values'][1:]:
  if rec['name'].startswith('mix_'):
   alpha=float(rec['name'].split('_')[1]); slopes[rec['name']]={'alpha':alpha,'Rphi_mix':rec['Rphi'],'delta_from_HH':rec['Rphi']-rHH['Rphi'],'slope_per_alpha':(rec['Rphi']-rHH['Rphi'])/alpha}
 out['mixture_slopes']=slopes
 out['seconds_total']=round(time.time()-t0,2)
 with open(os.path.join(OUT,'01_n6_mixtures.json'),'w') as f: json.dump(out,f,indent=1)
 print('tangent',out['tangent']['d1_v_tensor_H']); print('slopes',slopes); print('total',out['seconds_total']); print('wrote')
if __name__=='__main__': main()
