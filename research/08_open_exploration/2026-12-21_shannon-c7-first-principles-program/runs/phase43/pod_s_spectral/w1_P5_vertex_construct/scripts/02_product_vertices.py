"""02_product_vertices.py -- structured product feasible points for P5, evaluate R2/Rphi,
check face residual/support; test candidate vertices."""
import importlib.util,itertools,json,os,time
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
spec=importlib.util.spec_from_file_location('pl',os.path.join(HERE,'pn_lib.py')); pl=importlib.util.module_from_spec(spec); spec.loader.exec_module(pl)
ROOT='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon'; N2=os.path.join(ROOT,'research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase0/pod_e_entropy/members/c7-e-w1/outputs/n2_minimizers.json')
def prod(factors):
 p=np.array([1.0])
 for f in factors: p=np.kron(p,f)
 return p
def main():
 t0=time.time(); A=pl.build_A(5); b=pl.TH**(-5)*np.ones(3125)
 with open(N2) as f: rows=json.load(f)
 p2=np.array(min(rows,key=lambda e:abs(e['s']-pl.U1))['p'],float); p2/=p2.sum()
 U1=pl.U1; den=5-U1-U1*U1; p1=np.zeros(7); p1[0]=1/den; p1[1]=p1[2]=(1-U1)/den; p1[3]=1/den; p1[5]=(1+U1-U1*U1)/den
 H=np.zeros(343); Hidx=[i for i,x in enumerate(itertools.product(range(7),repeat=3)) if (x[0]+2*x[1]+3*x[2])%7==0]; H[Hidx]=1/49
 U2=np.ones(49)/49; U3=np.ones(343)/343
 # p4 hitting line uniform Kperp
 p4=pl.hitting_line_p([1,2,3,0]); H4=np.zeros(7**4); H4[pl.digits_n if False else np.arange(1)]=0
 U4=np.ones(7**4)/(7**4)
 lines={'L1230':[1,2,3,0,0]}
 out={'candidates':{}}
 cands={'H_x_p2':(H,p2),'p2_x_H':(p2,H),'H_x_uniform2':(H,U2),'uniform2_x_H':(U2,H),'p1_p1_p1_x_p2':(p1,p1,p1,p2),'p2_x_p1p1p1':(p2,p1,p1,p1),'H_x_p1_x_p1':(H,p1,p1),'p1_x_H_x_p1':(p1,H,p1),'p4line_x_p1':(p4,p1),'p1_x_p4line':(p1,p4)}
 for nm,fs in cands.items():
  p=prod(fs); supp=int(np.sum(p>1e-15)); res=float(np.max(np.abs(A@p-b))); t=time.time(); ev=pl.eval_pn(p,5); dt=round(time.time()-t,2); out['candidates'][nm]={'order':[len(f) for f in fs],'support':supp,'face_residual':res,'eval':ev,'eval_seconds':dt}; print(nm,'supp',supp,'res',res,'R2',ev['R2'],'Rphi',ev['R_phi'],'RJ',ev['R_J'],'Rfull',ev['R_full'],'t',dt,flush=True)
 # rank independence certificate for product H_x_p2 support columns
 ps=prod((H,p2)); supp=np.where(ps>1e-15)[0]; B5=A[:,supp].toarray(); sv=np.linalg.svd(B5,compute_uv=False); out['vertex_rank_cert']={'candidate':'H_x_p2','support':int(len(supp)),'shape':list(B5.shape),'min_singular_value':float(sv[-1]),'max_singular_value':float(sv[0]),'rank':int(np.sum(sv>1e-12)),'independent':bool(sv[-1]>1e-12)}
 print('rank cert',out['vertex_rank_cert'],flush=True)
 out['seconds']=round(time.time()-t0,2); json.dump(out,open(os.path.join(OUT,'02_product_vertices.json'),'w'),indent=1); print('wrote',out['seconds'])
if __name__=='__main__': main()
