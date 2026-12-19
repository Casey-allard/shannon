#!/usr/bin/env python3
"""Phase-tuned K-shell phason CP-SAT for top connected 7D Toeplitz 3I+S lattices."""
from __future__ import annotations
import json,sys,time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; ROOT=HERE.parents[3]
sys.path.insert(0,str(ROOT/'research/01_spectral_and_upper_atlas/c7_frontier_v2/stage4/track2_bragg'))
from run_lb_q1_calib import enumerate_lattice_points,build_phason_candidates,solve_phason_cpsat,lattice_r_min
OUT=HERE/'bragg7_phason_results.json'
CANDS=[
 ('toep4029',[1,0,0,0,0,0],[-1,0,-1,-1,-1,-1]),
 ('toep4030',[1,0,0,0,0,0],[-1,0,-1,-1,-1,0]),
 ('toep4031',[1,0,1,-1,1,1],[-1,0,0,0,0,0]),
]

def build(sub,sup):
 B=3*np.eye(7,dtype=int)
 for k in range(6):
  for i in range(6-k): B[i+k+1,i]=sub[k]; B[i,i+k+1]=sup[k]
 return B

def edges_round(pts,phi):
 X=(pts+np.asarray(phi))%7.0; q=np.rint(X).astype(np.int64)%7
 # count edges via neighbor offsets instead of dense NxN (N~4000; dense is ok memory 16M)
 A=np.zeros((len(q),),dtype=bool)
 diff=np.abs(q[:,None,:]-q[None,:,:]); dist=np.minimum(diff,7-diff)
 a=(dist<=1).all(2); np.fill_diagonal(a,False)
 return int(a.sum()//2)

def phase_sweep(pts,nph=80,seed=123):
 rng=np.random.default_rng(seed); best=(10**9,None); vals=[]
 for _ in range(nph):
  phi=rng.random(7); e=edges_round(pts,phi); vals.append(e)
  if e<best[0]: best=(e,phi)
 return best[1],best[0],int(np.median(vals))

def run_one(name,sub,sup,K,tlim,phi=None,nph=80):
 from math import isfinite
 B=build(sub,sup); det,ptsi,pts=enumerate_lattice_points(B); rmin,nlt,=lattice_r_min(pts)[:2]
 print('lattice',name,'det',det,'rmin',rmin,flush=True)
 if phi is None:
  phi,e,med=phase_sweep(pts,nph=nph,seed=20261226); print('phase',e,phi,flush=True)
 site_cands,verts=build_phason_candidates(pts,K=K,mode='closest_box',phi=phi)
 print('pool',len(verts),flush=True)
 res=solve_phason_cpsat(verts,site_cands,target=0,max_time_s=tlim,lin_level=0,workers=32,enforce_site_amo=True)
 w=res.pop('witness',None)
 rec={'name':name,'det':int(det),'r_min':float(rmin),'sub':sub,'sup':sup,'K':K,'phi':np.asarray(phi).tolist(),'seconds':res.get('elapsed_s'),'num_verts':res.get('num_verts'),'num_edges':res.get('num_edges'),'best_obj':res.get('best_obj'),'best_bound':res.get('best_bound'),'status':res.get('status')}
 print('RESULT',name,'K',K,rec,flush=True)
 out=json.loads(OUT.read_text()) if OUT.exists() else {'results':{}}
 if w is not None and res.get('best_obj',0)>0:
  W=np.asarray(w,dtype=np.int8); p=HERE/f'witness_bragg7_{name}_K{K}.npy'; np.save(p,W); rec['witness_file']=p.name
  # verify edges
  diff=np.abs(W[:,None,:]-W[None,:,:]); dist=np.minimum(diff,7-diff); bad=int(((dist<=1).all(2)&~np.eye(len(W),dtype=bool)).sum()//2); rec['witness_edges']=bad
  print('witness',len(W),'edges',bad,flush=True)
 out['results'][f'{name}_K{K}']=rec; OUT.write_text(json.dumps(out,indent=1)+'\n')
 return rec

def main():
 import argparse
 ap=argparse.ArgumentParser(); ap.add_argument('--cand',default='toep4029'); ap.add_argument('--K',type=int,default=2); ap.add_argument('--tlim',type=float,default=300); ap.add_argument('--nph',type=int,default=80)
 a=ap.parse_args(); d={x[0]:(x[1],x[2]) for x in CANDS}; sub,sup=d[a.cand]
 run_one(a.cand,sub,sup,a.K,a.tlim,nph=a.nph)
if __name__=='__main__': main()
