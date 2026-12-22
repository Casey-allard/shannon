#!/usr/bin/env python3
r"""Supplementary R_phi best-improvement hillclimb from best single-entry neighbor."""
import json,time,sys
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
src=open(HERE/'01_row_edits.py').read(); prefix=src.split("base=[[4,5")[0]
ns={'__file__':str(HERE/'01_row_edits.py')}; exec(prefix,ns)
d=json.load(open(OUT/'01_row_edits.json')); start=d['single_entry']['best_Rphi']['rows']; rng=np.random.default_rng(31)
cur=[r[:] for r in start]; cm=ns['metrics'](cur); evals=0; traj=[{'step':0,'rows':cur,'R_phi':cm['R_phi'],'R2':cm['R2'],'R_J':cm['R_J'],'R_full':cm['R_full'],'Dsize':cm['Dsize']}]
for step in range(1,41):
    best=None; cand=ns['edits'](cur); evals+=len(cand)
    for i,j,v,nr in cand:
        mt=ns['metrics'](nr)
        if mt['rank']==3 and mt['hitting'] and mt['R_phi']<cm['R_phi']-1e-14:
            if best is None or mt['R_phi']<best[0]['R_phi']: best=(mt,nr,(i,j,v))
    basis_tries=0
    if best is None:
        for trial in range(30):
            M=ns['rand_gl3'](rng); cur2=ns['apply_gl'](cur,M); cand2=ns['edits'](cur2); evals+=len(cand2); basis_tries+=1
            for i,j,v,nr in cand2:
                mt=ns['metrics'](nr)
                if mt['rank']==3 and mt['hitting'] and mt['R_phi']<cm['R_phi']-1e-14:
                    if best is None or mt['R_phi']<best[0]['R_phi']: best=(mt,nr,(i,j,v))
            if best is not None: break
    if best is None: break
    cm,cur,ed=best; cur=[r[:] for r in cur]; traj.append({'step':step,'rows':cur,'edit':list(ed),'basis_tries':basis_tries,'R_phi':cm['R_phi'],'R2':cm['R2'],'R_J':cm['R_J'],'R_full':cm['R_full'],'Dsize':cm['Dsize']})
    print('step',step,'R_phi',cm['R_phi'],'R2',cm['R2'],'RJ',cm['R_J'],'basis_tries',basis_tries,flush=True)
out={'start':start,'trajectory':traj,'steps':len(traj)-1,'evals':evals,'best':min(traj,key=lambda z:z['R_phi'])}
json.dump(out,open(OUT/'02_rphi_hillclimb.json','w'),indent=2); print('BEST Rphi',out['best']['R_phi'],'rows',out['best']['rows'],'R2',out['best']['R2'],'RJ',out['best']['R_J'],'Rfull',out['best']['R_full'])
