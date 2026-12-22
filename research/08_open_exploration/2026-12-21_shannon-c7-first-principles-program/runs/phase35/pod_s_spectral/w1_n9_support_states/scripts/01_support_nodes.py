"""01_support_nodes.py -- ALL conditional trie nodes / support sets / q / C / Y
for n9 R2-shear baseline (D=39); classify support patterns and aggregate moments.
"""
import itertools,json,math,os,time
from collections import defaultdict
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
P=7; U1=1/(2*math.cos(math.pi/7)); LN=math.log(1/U1)
K=np.array([[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]],dtype=int)
def canon(S):
 S=sorted(S); cand=[]
 for sg in [1,6]:
  for t in range(7):
   cand.append(tuple(sorted((sg*x+t)%7 for x in S)))
 return min(cand)
def label_type(c):
 # c canonical F7 pattern
 if len(c)==1: return 'singleton', '{0}'
 if len(c)==2 and c==(0,1): return 'adjacent_pair', '{-1,0}/{0,1}'
 if len(c)==2 and c==(0,2): return 'gap2_pair', '{-1,1}/{0,2}'
 if len(c)==2: return f'pair_{c}', str(c)
 if len(c)==3 and c==(0,1,2): return 'contiguous_triple', '{-1,0,1}'
 return 'other', str(c)
def main():
 t0=time.time()
 grid=np.array(list(itertools.product([0,1,6],repeat=9)),dtype=np.int8); mask=np.all((grid.astype(int)@K.T)%7==0,axis=1); D=grid[mask].astype(int); wt=np.sum(D!=0,axis=1); w=np.array([U1**int(x) for x in wt]); Z=float(w.sum()); pd=w/Z; nd=len(D)
 Ea=float(np.sum(pd*wt)); target=Ea*LN; Cfull=float(np.sum(pd*pd)); Rfull=-math.log(Cfull)-target
 nodes=[]; levels=[]; types_global=defaultdict(lambda:{'count':0,'mass':0.0})
 for i in range(9):
  pref_map=defaultdict(list)
  for j,d in enumerate(D): pref_map[tuple(int(x) for x in d[:i])].append(j)
  li_nodes=[]; lev_EC=0.0; lev_mu=0.0; lev_var=0.0; lev_m3=0.0; lev_m4=0.0; masses_by_s=defaultdict(float); actual_supports=defaultdict(lambda:{'count':0,'mass':0.0}); types=defaultdict(lambda:{'count':0,'mass':0.0,'Cmass':0.0,'Ymass':0.0,'Cdist':defaultdict(float)})
  for pref in sorted(pref_map):
   inds=pref_map[pref]; mass=float(w[inds].sum()); prob=mass/Z
   ws=defaultdict(float)
   for j in inds: ws[int(D[j,i])]+=float(w[j])
   S=tuple(sorted(ws)); q={int(s):ws[s]/mass for s in S}; C=sum(v*v for v in q.values()); Y=-math.log(C); ctype=canon(S); lab,pat=label_type(ctype); s=len(S)
   node={'i':i,'prefix':list(pref),'prefix_mass':mass,'prefix_prob':prob,'support':list(S),'support_canonical':list(ctype),'support_type':lab,'pattern_label':pat,'support_size':s,'symbol_weights':{str(k):v for k,v in ws.items()},'q':{str(k):v for k,v in q.items()},'C':C,'Y':Y,'Y2':Y*Y,'Y3':Y*Y*Y,'local_jensen_gap':Y+math.log(C)}
   nodes.append(node); li_nodes.append(node)
   lev_EC+=prob*C; lev_mu+=prob*Y; lev_var+=prob*(Y-lev_mu)**2
   masses_by_s[s]+=prob
   actual_supports[S]['count']+=1; actual_supports[S]['mass']+=prob
   tt=types[lab]; tt['count']+=1; tt['mass']+=prob; tt['Cmass']+=prob*C; tt['Ymass']+=prob*Y; tt['Cdist'][round(C,12)]+=prob
   types_global[lab]['count']+=1; types_global[lab]['mass']+=prob
  # moments second pass
  mu=sum(n['prefix_prob']*n['Y'] for n in li_nodes); ey2=sum(n['prefix_prob']*n['Y']**2 for n in li_nodes); ey3=sum(n['prefix_prob']*n['Y']**3 for n in li_nodes); var=ey2-mu*mu; m3=sum(n['prefix_prob']*(n['Y']-mu)**3 for n in li_nodes); m4=sum(n['prefix_prob']*(n['Y']-mu)**4 for n in li_nodes); k4=m4-3*var*var
  ltypes=[]
  for lab,tt in sorted(types.items()):
   cd={str(k):v for k,v in sorted(tt['Cdist'].items())}
   ltypes.append({'type':lab,'pattern':label_type(canon(next(tuple(n['support']) for n in li_nodes if n['support_type']==lab)))[1],'count':tt['count'],'mass':tt['mass'],'EC_contribution':tt['Cmass'],'Y_contribution':tt['Ymass'],'C_distribution_unconditional_mass':cd,'conditional_mean_C':tt['Cmass']/tt['mass'],'conditional_mean_Y':tt['Ymass']/tt['mass']})
  levels.append({'i':i,'num_nodes':len(li_nodes),'num_actual_support_sets':len(actual_supports),'num_normalized_types':len(types),'EC':lev_EC,'mu':mu,'EY2':ey2,'EY3':ey3,'variance':var,'kappa3':m3,'kappa4':k4,'central_m4':m4,'support_mass_by_size':{str(k):v for k,v in sorted(masses_by_s.items())},'actual_supports':{str(list(k)):{'count':v['count'],'mass':v['mass']} for k,v in sorted(actual_supports.items())},'types':ltypes})
  print('i',i,'nodes',len(li_nodes),'actual',len(actual_supports),'types',len(types),'EC',lev_EC,'mu',mu,'var',var,flush=True)
 ECs=[l['EC'] for l in levels]; mus=[l['mu'] for l in levels]; vars_=[l['variance'] for l in levels]; k3s=[l['kappa3'] for l in levels]
 sumMu=sum(mus); sumNeg=sum(-math.log(x) for x in ECs); gaps=[m+math.log(e) for m,e in zip(mus,ECs)]; sumGap=sum(gaps)
 out={'K':K.tolist(),'D_size':nd,'weights_hist':{str(int(k)):int(v) for k,v in zip(*np.unique(wt,return_counts=True))},'Z':Z,'E_a':Ea,'target':target,'C_full':Cfull,'R_full':Rfull,'levels':levels,'nodes':nodes,'type_global_counts':dict(types_global),'sums':{'sum_mu':sumMu,'sum_neglnEC':sumNeg,'sum_gaps':sumGap,'R_J':sumNeg-target,'R2':sumMu-target,'R_phi':None},'known_check':{'EC':ECs,'mu':mus,'var':vars_,'kappa3':k3s},'seconds':round(time.time()-t0,3)}
 with open(os.path.join(OUT,'01_support_nodes.json'),'w') as f: json.dump(out,f,indent=1)
 print('TYPES GLOBAL',dict(types_global)); print('SUMS',out['sums']); print('wrote seconds',out['seconds'])
if __name__=='__main__': main()
