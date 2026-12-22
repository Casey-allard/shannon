"""01_iq_ratios.py -- compute H(p), H(Y|X), Iq, Rphi, R2, target, Iq/Rphi for
known crystals/products; verify product weighted-average rule; search archive ratios."""
import itertools,json,math,os,time,importlib.util
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
P36='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase36/pod_s_spectral/w1_n21_direct/scripts/01_n21_products.py'
spec=importlib.util.spec_from_file_location('p36',P36); p36=importlib.util.module_from_spec(spec); spec.loader.exec_module(p36); U1=p36.U1; LN7=math.log(7); LN=math.log(1/U1)
GRID={n:np.array(list(itertools.product([0,1,6],repeat=n)),dtype=np.int8) for n in [3,6,9,12]}
def statsK(K):
 K=np.array(K,dtype=int)%7; n=K.shape[1]; G=GRID[n]; mask=np.all((G.astype(np.int16)@K.T)%7==0,axis=1); D=G[mask]; wt=np.sum(D!=0,axis=1); w=np.array([U1**int(x) for x in wt]); Z=float(w.sum()); st=p36.stats(D,w,range(n),n)
 # rank
 M=np.array(K,dtype=int)%7; rows,cols=M.shape; r=0
 for c in range(cols):
  piv=next((i for i in range(r,rows) if M[i,c]%7),None)
  if piv is None: continue
  M[[r,piv]]=M[[piv,r]]; inv=pow(int(M[r,c]),-1,7); M[r]=M[r]*inv%7
  for i in range(rows):
   if i!=r and M[i,c]%7: M[i]=(M[i]-int(M[i,c])*M[r])%7
  r+=1
 logM=(n-r)*LN7; Hp=logM; HYX=math.log(Z)+st['target']; Iq=Hp-HYX
 return {'K':K.tolist(),'n':n,'rank':r,'D':int(len(D)),'M':7**(n-r),'logM':logM,'Z':Z,'logZ':math.log(Z),'target':st['target'],'Hp':Hp,'HYX':HYX,'Iq':Iq,'R_phi':st['R_phi'],'R2':st['R2'],'R_J':st['R_J'],'R_full':st['R_full'],'ratio_Iq_Rphi':Iq/st['R_phi'],'Ea':st['E_a'],'Cfull':st['C_full']}
def main():
 t0=time.time(); K12new=np.array([[1,0,0,0,2,2,0,0,0,3,0,0],[0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]],dtype=int)
 K12_D153old=np.array([[1,0,0,0,4,0,3,2,3,0,0,1],[0,1,0,0,2,0,3,1,6,2,0,4],[0,0,1,0,0,2,0,2,0,0,3,0],[0,0,0,1,0,0,5,0,3,0,0,0]],dtype=int)
 K12_D141_ord=np.array([[6,4,4,0,0,3,1,4,0,2,0,6],[6,6,1,0,0,0,2,4,4,2,0,3],[0,0,0,0,0,1,0,0,3,0,0,2],[2,2,4,1,2,2,1,2,4,0,3,6]],dtype=int)
 K12_D141_orig=np.array([[6,4,0,3,0,0,1,4,4,2,0,6],[6,6,4,0,0,0,2,4,1,2,0,3],[0,0,3,1,0,0,0,0,0,0,0,2],[2,2,4,2,1,2,1,2,4,0,3,6]],dtype=int)
 K12_D171=np.array([[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,5,0,0,1,2,3]],dtype=int)
 K12_D149=K12_D171.copy(); K12_D149[3,7]=5
 K12_D149_ns=np.array([[4,5,0,2,5,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,0,0,0,1,2,3]],dtype=int)
 K6=np.array([[0,0,0,1,2,3],[3,1,2,0,0,1]],dtype=int)
 K9_1=np.array([[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]],dtype=int)
 K9_0=np.array([[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]],dtype=int)
 K9_C4=np.array([[4,5,0,2,5,1,1,3,4],[5,3,4,5,5,6,5,3,1],[0,0,0,0,0,0,1,2,3]],dtype=int)
 K3=np.array([[1,2,3]],dtype=int)
 # order variants D171/D149 minRphi/minR2
 o_rphi=[0,1,3,2,6,5,4,7,8,9,10,11]; o_r2=[0,1,2,3,4,5,11,6,7,8,9,10]; o_r2_149=[0,1,2,3,10,6,4,5,7,8,9,11]
 factors={
 'n3_L3':K3,'n6_Rphi_min':K6,'n9_C0':K9_0,'n9_C1':K9_1,'n9_C4bestgap':K9_C4,
 'n12_D141_ord':K12_D141_ord,'n12_D141_orig':K12_D141_orig,'n12_D153old':K12_D153old,'n12_D153new':K12new,
 'n12_D171_ident':K12_D171,'n12_D171_minRphi':K12_D171[:,o_rphi],'n12_D171_minR2neg':K12_D171[:,o_r2],
 'n12_D149_ident_neg':K12_D149,'n12_D149_minRphi':K12_D149[:,o_rphi],'n12_D149_minR2neg':K12_D149[:,o_r2_149],
 'n12_D149_nonsemi':K12_D149_ns,
 }
 fres={}
 for nm,K in factors.items():
  r=statsK(K); fres[nm]=r; print('FACTOR',nm,'n',r['n'],'rank',r['rank'],'D',r['D'],'M',r['M'],'Z',r['Z'],'Hp',r['Hp'],'HYX',r['HYX'],'Iq',r['Iq'],'Rphi',r['R_phi'],'R2',r['R2'],'target',r['target'],'ratio',r['ratio_Iq_Rphi'],flush=True)
 # products from factors; additive metrics
 products={
 'n15_old_D141+L3':['n12_D141_ord','n3_L3'],'n15_new_n12new+L3':['n12_D153new','n3_L3'],
 'n18_old_n9phi2':['n9_C1','n9_C1'],'n18_old_D141+n6min':['n12_D141_ord','n6_Rphi_min'],'n18_new_n12new+n6min':['n12_D153new','n6_Rphi_min'],
 'n21_old_n9phi2+L3':['n9_C1','n9_C1','n3_L3'],'n21_old_D141+n9best':['n12_D141_ord','n9_C1'],'n21_new_n12new+n9best':['n12_D153new','n9_C1'],
 'n24_new_n12new_sq':['n12_D153new','n12_D153new'],'n15_D141+n6?length18':['n12_D141_ord','n6_Rphi_min'],
 'n21_D153old+n9best':['n12_D153old','n9_C1'],'n15_D153old+L3':['n12_D153old','n3_L3'],'n24_old_n12sq':['n12_D141_ord','n12_D141_ord'],
 }
 prod={}
 for nm,fs in products.items():
  keys=['logM','Z','logZ','target','Hp','HYX','Iq','R_phi','R2','R_J','R_full','Ea']
  vals={k:sum(fres[f][k] for f in fs) for k in keys if k!='Z'}
  vals['Z']=math.prod(fres[f]['Z'] for f in fs); vals['n']=sum(fres[f]['n'] for f in fs); vals['rank']=sum(fres[f]['rank'] for f in fs); vals['D']=math.prod(fres[f]['D'] for f in fs); vals['ratio_Iq_Rphi']=vals['Iq']/vals['R_phi']; vals['factors']=fs
  prod[nm]=vals; print('PRODUCT',nm,'n',vals['n'],'rank',vals['rank'],'D',vals['D'],'Hp',vals['Hp'],'HYX',vals['HYX'],'Iq',vals['Iq'],'Rphi',vals['R_phi'],'ratio',vals['ratio_Iq_Rphi'],flush=True)
 allrows={**fres,**prod}; maxrow=max(allrows.items(),key=lambda kv:kv[1]['ratio_Iq_Rphi'] if 'ratio_Iq_Rphi' in kv[1] else 0)
 print('MAX',maxrow[0],maxrow[1]['ratio_Iq_Rphi'],flush=True)
 # archive top candidates ratios from Phase61/62 states
 archive=[]; paths=[('phase61','w1_anneal_D153','02_anneal_state.json'),('phase62','w1_deep_anneal','01_deep_state.json'),('phase62','w1_deep_anneal','01_deep_state_b.json'),('phase62','w1_deep_anneal','01_deep_state_c.json')]
 root=os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(HERE)))) if False else '/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs'
 seen=set()
 for ph,wd,fn in paths:
  p=os.path.join(root,ph,'pod_s_spectral',wd,'outputs',fn)
  if not os.path.exists(p): continue
  st=json.load(open(p)); recs=st.get('archive_top50',[])
  for r in recs:
   kk=tuple(map(tuple,r['K']))
   if kk in seen: continue
   seen.add(kk)
   try:
    r2=statsK(r['K']); archive.append({'state':ph+'/'+wd+'/'+fn,'K':r['K'],'D':r2['D'],'R_phi':r2['R_phi'],'Iq':r2['Iq'],'target':r2['target'],'ratio_Iq_Rphi':r2['ratio_Iq_Rphi']})
   except Exception as e: pass
 archive.sort(key=lambda x:x['ratio_Iq_Rphi'],reverse=True)
 print('ARCHIVE count',len(archive),'top',archive[:5],flush=True)
 out={'formula_check':{'u1':U1,'ln7':LN7,'definition':'uniform p on Kperp |Kperp|=M=7^(n-rank); logM=(n-rank)ln7; Z=sum_{d in D}u1^wt(d); target=E[a]ln(1/u1); H(Y|X)=logZ+target; Iq=logM-logZ-target=H(p)-H(Y|X); ratio=Iq/Rphi','Phase6_equiv':'Iq=n Lambda ln s - log m_n = target - (logZ-logM)=logM-logZ-target'},'factors':fres,'products':prod,'max_known':{'name':maxrow[0],'row':maxrow[1]},'archive_candidates':{'count':len(archive),'top10':archive[:10],'max':archive[0] if archive else None},'thresholds':{'n9_C1_ratio_expected':None},'seconds':round(time.time()-t0,2)}
 json.dump(out,open(os.path.join(OUT,'01_iq_ratios.json'),'w'),indent=1); print('DONE',out['seconds'],flush=True)
if __name__=='__main__': main()
