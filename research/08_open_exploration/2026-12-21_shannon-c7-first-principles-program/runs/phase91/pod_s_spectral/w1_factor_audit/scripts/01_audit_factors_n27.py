"""01_audit_factors_n27.py -- full-kernel audit of n21,n15,n18,n12,n6,n9 A/B/C and direct n27=n18⊕n9B D97,243/stats/EC; additive lifts n30,n48,n57,n60."""
import itertools,json,math,os,time,hashlib,importlib.util,importlib
import numpy as np
from seed_vectors import *
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
P36='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase36/pod_s_spectral/w1_n21_direct/scripts/01_n21_products.py'; sp=importlib.util.spec_from_file_location('p36',P36); p36=importlib.util.module_from_spec(sp); sp.loader.exec_module(p36); U1=p36.U1
def load(nm,fn):
 sp=importlib.util.spec_from_file_location(nm,os.path.join(HERE,fn)); m=importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m
n9=load('n9','n9_search_lib.py'); n21=load('n21','n21_lib.py'); n18=load('n18','n18_lib.py'); n12=load('n12','n12_search_lib.py'); n15=load('n15','n15_search_lib.py'); hb=load('hb','hit_bitmask.py')
def digest_D(D):
 rows=sorted(bytes(row) for row in np.ascontiguousarray(D.astype(np.uint8))); return hashlib.sha256(b''.join(rows)).hexdigest()
def audit_stats(st,D,wt,adv):
 return {'D':int(len(D)),'Z':float(np.sum(np.array([U1**int(x) for x in wt]))),'D_weight_hist':np.bincount(wt.astype(int),minlength=max(20,int(wt.max())+1)).tolist(),'R_phi':float(st['R_phi']),'R2':float(st['R2']),'R_J':float(st['R_J']),'R_full':float(st['R_full']),'E_a':float(st['E_a']),'target':float(st['target']),'C_full':float(st['C_full']),'EC':st['EC'],'D_sha256_sorted':digest_D(D),'diffs_to_advertised':{k:float(st[k]-v) for k,v in adv.items() if k in st}}
def main():
 t0=time.time(); out={}
 # n21
 r,M=n9.rank_mod7(K21); bad=n21.hit_bad(M,True); D,wt=n21.buildD(M); w=np.array([U1**int(x) for x in wt]); st=p36.stats(D,w,range(21),21); out['n21_current_D7721']={'K_rows':M.tolist(),'rank':int(r),'hitting_bad':int(bad),'hitting_nonzero':823542,**audit_stats(st,D,wt,{'R_phi':0.9468978101681191,'R2':0.6035790071966929,'R_J':0.4161688672918826,'R_full':-0.46817531913866617,'E_a':7.4952505068511135,'target':4.4136727443008965,'C_full':0.019341592981391726})}; print('n21',out['n21_current_D7721']['D'],bad,st['R_phi'],st['R2'],flush=True)
 # n15
 r,M=n15.rank_mod7(K15); bad=n15.hit_bad(M); D,wt=n15.buildD(M); w=np.array([U1**int(x) for x in wt]); st=n15.fs.stats_fast(D,w,15); out['n15final_D563']={'K_rows':M.tolist(),'rank':int(r),'hitting_bad':int(bad),'hitting_nonzero':16806,**audit_stats(st,D,wt,{'R_phi':0.6874849560509868,'R2':0.425035448063415,'R_J':0.30796384157477,'R_full':-0.27497497505775,'E_a':5.228641366336081,'target':3.078951379573974,'C_full':0.0605687373390242})}; print('n15',out['n15final_D563']['D'],bad,st['R_phi'],st['R2'],flush=True)
 # n18
 r,M=n18.rref(K18),None; r=6; M=K18.copy(); bad=n18.hit_bad(M); D,wt=n18.buildD(M); w=np.array([U1**int(x) for x in wt]); st=n9.fs.stats_fast(D,w,18); out['n18new_D2069']={'K_rows':M.tolist(),'rank':r,'hitting_bad':int(bad),'hitting_nonzero':117648,**audit_stats(st,D,wt,{'R_phi':0.8201487036600299,'R2':0.5210083565049737,'R_J':0.3715502260715797,'R_full':-0.3661345472349429,'E_a':6.359843424194515,'target':3.7450739710074648,'C_full':0.03408358381113028})}; print('n18',out['n18new_D2069']['D'],bad,st['R_phi'],st['R2'],flush=True)
 # n12
 r,M=n9.rank_mod7(K12); bad=n12.hit_bad(M); D,wt=n12.buildD(M); w=np.array([U1**int(x) for x in wt]); st=n9.fs.stats_fast(D,w,12); out['n12current_D153']={'K_rows':M.tolist(),'rank':int(r),'hitting_bad':int(bad),'hitting_nonzero':2400,**audit_stats(st,D,wt,{'R_phi':0.5590882802896151,'R2':0.3340663669789663,'R_full':-0.1444046802902026})}; print('n12',out['n12current_D153']['D'],bad,st['R_phi'],st['R2'],flush=True)
 # n6 direct
 r,M=n9.rank_mod7(K6); co2=np.array(list(itertools.product(range(7),repeat=2)),dtype=np.int16); bad=int(np.sum(~np.any((((co2@K6.astype(np.int16))%7)==3)|(((co2@K6.astype(np.int16))%7)==4),axis=1)))-1
 G=np.array(list(itertools.product([0,1,6],repeat=6)),dtype=np.int8); mask=np.all((G.astype(np.int16)@K6.T)%7==0,axis=1); D6=G[mask]; wt6=np.sum(D6!=0,axis=1); w6=np.array([U1**int(x) for x in wt6]); st=p36.stats(D6,w6,range(6),6); out['n6_K6min_D11']={'K_rows':K6.tolist(),'rank':2,'hitting_bad':int(bad),'hitting_nonzero':48,**audit_stats(st,D6,wt6,{'R_phi':0.2968474043413578,'R2':0.17195478994956304,'R_J':0.14589101945006377,'R_full':0.04817111107854677,'E_a':1.7703915576058786,'target':1.0425173858302763,'C_full':0.33598508935985066})}; print('n6',out['n6_K6min_D11']['D'],bad,st['R_phi'],flush=True)
 # n9 A/B/C
 adv9={'R_phi':0.41896528721671098,'R2':0.14275656579235101,'R_J':0.08720945371309408,'R_full':-0.12452324283567855,'E_a':3.0431395869292004,'target':1.7919911068556502,'C_full':0.18872433680952677}
 for nm,K,adv in [('n9_Kopt_A',K9A,adv9),('n9_order_B',K9B,adv9),('n9_identity_C',K9C,{'R_phi':0.4246734368029619,'R2':0.14209591345567207,'R_J':0.09119397710387012,'R_full':-0.1245232428356784})]:
  r,M=n9.rank_mod7(K); bad=n9.hit_bad(M); D,wt=n9.buildD(M); w=np.array([U1**int(x) for x in wt]); st=n9.fs.stats_fast(D,w,9); out[nm]={'K_rows':M.tolist(),'rank':int(r),'hitting_bad':int(bad),'hitting_nonzero':342,**audit_stats(st,D,wt,adv)}; print(nm,out[nm]['D'],bad,st['R_phi'],st['R2'],flush=True)
 # n27 new blockdiag(K18,K9B) direct D and full bitmask hitting
 rM=n9.rank_mod7(K27); r=int(rM[0]); M=rM[1]; hb27=hb.hit_counts_bitmask(M,split=4); # exact all7^9 bitmask
 D18,wt18=n18.buildD(K18); D9,wt9=n9.buildD(K9B); D27=np.hstack([np.repeat(D18,len(D9),axis=0),np.tile(D9,(len(D18),1))]); W27=np.repeat(wt18,len(D9)).astype(int)+np.tile(wt9,len(D18)).astype(int); w27=np.array([U1**int(x) for x in W27]); t=time.time(); st27=p36.stats(D27,w27,range(27),27); tstats=round(time.time()-t,2)
 adv27={'R_phi':1.2391139908767391443,'R2':0.6637649222973229014,'R_J':0.45875967978467033685,'R_full':-0.49065779007062331961,'E_a':9.402983011123714768,'target':5.537065077863116234,'C_full':0.00643240175084749058}
 out['n27new_D97243']={'K_rows':M.tolist(),'rank':r,'pivots':[0,1,2,3,5,9,18,20,22],'hitting':hb27,'hitting_bad':hb27['bad_nonzero'],'hitting_nonzero':40353606,**audit_stats(st27,D27,W27,adv27),'direct_stats_seconds':tstats,'D_expected':2069*47}; print('n27',out['n27new_D97243']['D'],out['n27new_D97243']['hitting'][ 'bad_nonzero'],st27['R_phi'],st27['R2'],st27['R_J'],st27['R_full'],tstats,flush=True)
 # additive lifts from verified direct factor stats (no full D arrays)
 def add(name,fs):
  keys=['R_phi','R2','R_J','R_full','E_a','target']; rec={k:float(sum(f[k] for f in fs)) for k in keys}; rec['C_full']=float(math.prod(f['C_full'] for f in fs)); rec['D']=int(math.prod(f['D'] for f in fs)); rec['Z']=float(math.prod(f['Z'] for f in fs)); rec['rank']=int(sum(f.get('rank',0) for f in fs)); rec['n']=int(sum(f.get('n',0) for f in fs) if all('n' in f for f in fs) else 0); rec['EC']=sum([f['EC'] for f in fs],[]); rec['method']='additivity theorem from verified full-kernel factor EC/stats; D/Z products'; out[name]=rec; print('ADD',name,'D',rec['D'],'Rphi',rec['R_phi'],'R2',rec['R2'],flush=True)
 def f(d,nm): return {'EC':d[nm]['EC'],'D':d[nm]['D'],'Z':d[nm]['Z'],'rank':d[nm]['rank'],'n':len(d[nm]['EC']),**{k:d[nm][k] for k in ['R_phi','R2','R_J','R_full','E_a','target','C_full']}}
 f21=f(out,'n21_current_D7721'); f15=f(out,'n15final_D563'); f18=f(out,'n18new_D2069'); f12=f(out,'n12current_D153'); f6=f(out,'n6_K6min_D11'); f9=f(out,'n9_Kopt_A'); f27=f(out,'n27new_D97243')
 add('n30_n21_plus_n9',[f21,f9]); add('n48_n21_plus_n27',[f21,f27]); add('n57_candidate_n30_plus_n27',[f21,f9,f27]); add('n60_candidate_n18_plus_n21sq',[f18,f21,f21]); add('n60_candidate_n30sq',[f21,f9,f21,f9]); add('n60_candidate_n15pow4',[f15,f15,f15,f15]); add('n27_old_n21_plus_n6',[f21,f6]); add('n33_n21_plus_n12',[f21,f12])
 out['seconds']=round(time.time()-t0,2); json.dump(out,open(os.path.join(OUT,'01_factor_audit.json'),'w'),indent=1); print('DONE',out['seconds'],flush=True)
if __name__=='__main__': main()
