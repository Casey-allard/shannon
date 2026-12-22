"""01_phi_margins.py -- phi7 table/validity and lower-bound margins on known crystals."""
import importlib.util,itertools,json,math,os,time
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
P36='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase36/pod_s_spectral/w1_n21_direct/scripts/01_n21_products.py'
spec=importlib.util.spec_from_file_location('p36',P36); p36=importlib.util.module_from_spec(spec); spec.loader.exec_module(p36); U1=p36.U1; LN=math.log(1/U1)
def D_of(K):
 n=K.shape[1]; grid=np.array(list(itertools.product([0,1,6],repeat=n)),dtype=np.int8); mask=np.all((grid.astype(int)@K.T)%7==0,axis=1); D=grid[mask].astype(int); wt=np.sum(D!=0,axis=1); return D,wt
def factor(K,order=None):
 n=K.shape[1]; order=list(range(n)) if order is None else list(order); D,wt=D_of(K); D=D[:,order]; w=np.array([U1**int(x) for x in wt]); Z=w.sum(); r=w/Z; Ea=float(np.sum(r*np.sum(D!=0,axis=1))); target=Ea*LN
 levels=[]
 def rec(inds,lev):
  mass=float(w[inds].sum()); by={}
  for j in inds:
   sy=int(D[j,lev]); by[sy]=by.get(sy,0.0)+float(w[j])
  C=sum((v/mass)**2 for v in by.values()); levs.setdefault(lev,[]).append((C,mass/Z))
  if lev+1<n:
   for sy in by: rec([j for j in inds if int(D[j,lev])==sy],lev+1)
 def rec2(inds,lev):
  mass=float(w[inds].sum()); by={}
  for j in inds:
   sy=int(D[j,lev]); by[sy]=by.get(sy,0.0)+float(w[j])
  C=sum((v/mass)**2 for v in by.values()); levs.setdefault(lev,[]).append((C,mass/Z))
  if lev+1<n:
   for sy in by: rec2([j for j in inds if int(D[j,lev])==sy],lev+1)
 levs={}; rec2(list(range(len(D))),0)
 # per-level lists in order levels
 levels=[levs[i] for i in range(n)]
 Ephi=sum(mass*p36.phi7(C) for lv in levels for C,mass in lv); Rphi=Ephi-target; R2=sum(mass*(-math.log(C)) for lv in levels for C,mass in lv)-target
 return {'K':K.tolist(),'order':order,'levels':levels,'target':target,'Ephi':Ephi,'Rphi':Rphi,'R2':R2,'D':len(D),'Ea':Ea}
def main():
 t0=time.time(); factors={}
 # factors n9 C0,C1,bestgap
 K9s={'n9_C0':[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]],'n9_C1':[[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]],'n9_C4bestgap':[[4,5,0,2,5,1,1,3,4],[5,3,4,5,5,6,5,3,1],[0,0,0,0,0,0,1,2,3]]}
 for nm,K in K9s.items(): factors[nm]=factor(np.array(K,dtype=int))
 factors['n6_Rphi_min']=factor(np.array([[0,0,0,1,2,3],[3,1,2,0,0,1]],dtype=int))
 factors['H3_line']=factor(np.array([[1,2,3]],dtype=int))
 # D141 original and perm order
 K_orig=np.array([[6,4,0,3,0,0,1,4,4,2,0,6],[6,6,4,0,0,0,2,4,1,2,0,3],[0,0,3,1,0,0,0,0,0,0,0,2],[2,2,4,2,1,2,1,2,4,0,3,6]],dtype=int); perm=[0,1,8,4,5,3,6,7,2,9,10,11]
 factors['D141_identity_orig']=factor(K_orig); factors['D141_perm']=factor(K_orig,perm)
 Kord=K_orig[:,perm]; factors['D141_ordered_identity']=factor(Kord)
 # D171, D149 configs
 K171=np.array([[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,5,0,0,1,2,3]],dtype=int); o_rphi=[0,1,3,2,6,5,4,7,8,9,10,11]; o_r2=[0,1,2,3,4,5,11,6,7,8,9,10]
 factors['D171_identity']=factor(K171); factors['D171_minRphi_order']=factor(K171,o_rphi); factors['D171_minR2_order']=factor(K171,o_r2)
 K149=K171.copy(); K149[3,7]=5; o_r2_149=[0,1,2,3,10,6,4,5,7,8,9,11]
 factors['D149_identity']=factor(K149); factors['D149_minRphi_order']=factor(K149,o_rphi); factors['D149_minR2_order']=factor(K149,o_r2_149)
 for nm,f in factors.items(): print('FACTOR',nm,'D',f['D'],'len',len(f['levels'][0]) if f['levels'] else 0,'Rphi',f['Rphi'],'R2',f['R2'],'target',f['target'],flush=True)
 # crystals as factor sequences
 crystals={'n9_C0':['n9_C0'],'n9_C1':['n9_C1'],'n9_C4bestgap':['n9_C4bestgap'],'n6_Rphi_min':['n6_Rphi_min'],
 'D141_identity_orig':['D141_identity_orig'],'D141_perm':['D141_perm'],'D141_ordered_identity':['D141_ordered_identity'],
 'D171_identity':['D171_identity'],'D171_minRphi':['D171_minRphi_order'],'D171_minR2_negative':['D171_minR2_order'],
 'D149_identity_negative':['D149_identity'],'D149_minRphi':['D149_minRphi_order'],'D149_minR2_negative':['D149_minR2_order'],
 'n15_split':['D141_ordered_identity','H3_line'],'n18_n9phi2':['n9_C1','n9_C1'],'n18_D141_plus_2H3':['D141_ordered_identity','H3_line','H3_line'],
 'n18_D141_plus_K6Rphimin':['D141_ordered_identity','n6_Rphi_min'],'n21_n9phi2_plus_H3':['n9_C1','n9_C1','H3_line'],
 'n21_D141_plus_n9C1':['D141_ordered_identity','n9_C1'],'n21_D141_plus_K6Rphimin_plus_H3':['D141_ordered_identity','n6_Rphi_min','H3_line']}
 # candidate bounds on [1/3,1]
 def chord2(C):
  C=np.asarray(C); out=np.empty_like(C,dtype=float)
  for idx,c in enumerate(np.atleast_1d(C)):
   if c<=0.5: out[idx]=math.log(3)+(math.log(2)-math.log(3))/(0.5-1/3)*(c-1/3)
   else: out[idx]=math.log(2)/(1-0.5)*(1-c)
  return out if np.ndim(C)>0 else float(out[0])
 bp=[1/3,0.38,0.42,0.46,0.5,0.55,0.6,0.65,0.7,0.75,0.8,0.85,0.9,0.95,0.98,1.0]
 phi_bp=[p36.phi7(c) for c in bp]
 def chord_fine(C):
  C=np.asarray(C); return np.interp(C,bp,phi_bp)
 def quad_fit(C):
  return np.polyval(quadcoef,C)
 Cg=np.linspace(1/3,1,4001); phig=np.array([p36.phi7(c) for c in Cg]); quadcoef=np.polyfit(Cg,phig,2)
 bounds={
 'b0_renyi':lambda C:-np.log(C),
 'b1_linear_1mC':lambda C:1-np.asarray(C),
 'b3_lnC':lambda C:np.log(C),
 'b2_C2':lambda C:np.asarray(C)**2,
 'b_one_minus_C2':lambda C:(1-np.asarray(C))**2,
 'b_alpha_half':lambda C:0.5*(-np.log(C))+0.5*(1-np.asarray(C)),
 'b_chord2':chord2,
 'b_chord_fine':chord_fine,
 'b_quad_fit':quad_fit,
 }
 bound_res={}
 for nm,fn in bounds.items():
  vals=fn(Cg); gap=phig-vals; bound_res[nm]={'formula':nm,'min_gap_phi_minus_b':float(np.min(gap)),'max_violation':float(max(0,-np.min(gap))),'valid_grid_4001':bool(np.min(gap)>=-2e-8),'min_b':float(np.min(vals)),'max_b':float(np.max(vals)),'sample_b_at':{str(round(float(c),6)):float(fn(np.array([c]))[0]) for c in [1/3,0.4,0.5,0.6,0.7,0.8,0.9,0.99,1.0]}}
 # margins
 out={'phi_table':{'grid':Cg.tolist(),'phi':phig.tolist(),'bounds_at_grid':{nm:fn(Cg).tolist() for nm,fn in bounds.items()}},'bounds':bound_res,'factors':{},'crystals':{},'seconds':None}
 for nm,f in factors.items(): out['factors'][nm]={'D':f['D'],'target':f['target'],'R2':f['R2'],'Rphi':f['Rphi'],'num_levels':len(f['levels'])}
 for nm,seq in crystals.items():
  target=sum(factors[x]['target'] for x in seq); Rphi=sum(factors[x]['Rphi'] for x in seq); R2=sum(factors[x]['R2'] for x in seq)
  rec={'factors':seq,'target':target,'R2':R2,'Rphi':Rphi,'margins':{},'E_b':{}}
  for bn,fn in bounds.items():
   Eb=0.0
   for fac in seq:
    for lv in factors[fac]['levels']:
     for C,mass in lv: Eb+=mass*float(fn(np.array([C]))[0])
   rec['E_b'][bn]=Eb; rec['margins'][bn]=Eb-target
  out['crystals'][nm]=rec; print('CRYSTAL',nm,'Rphi',round(Rphi,6),'R2',round(R2,6),'margins',{bn:round(rec['margins'][bn],6) for bn in bounds},flush=True)
 valid=[bn for bn,b in bound_res.items() if b['valid_grid_4001']]
 best=max(valid,key=lambda bn:min(out['crystals'][nm]['margins'][bn] for nm in out['crystals']))
 out['best_valid_bound']={'name':best,'min_margin':min(out['crystals'][nm]['margins'][best] for nm in out['crystals']),'max_margin':max(out['crystals'][nm]['margins'][best] for nm in out['crystals']),'all_known_positive':bool(all(out['crystals'][nm]['margins'][best]>0 for nm in out['crystals']))}
 out['valid_bounds']=valid; out['seconds']=round(time.time()-t0,2); json.dump(out,open(os.path.join(OUT,'01_phi_margins.json'),'w'),indent=1); print('BEST',out['best_valid_bound'],'seconds',out['seconds'],flush=True)
if __name__=='__main__': main()
