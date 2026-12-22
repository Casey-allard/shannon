"""01_validate_pairs.py -- validate general m-evaluator on singles and Phase37 pairs."""
import importlib.util,json,os,time
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
spec=importlib.util.spec_from_file_location('mlib',os.path.join(HERE,'m_mixture_lib.py')); lib=importlib.util.module_from_spec(spec); spec.loader.exec_module(lib)
def main():
 t0=time.time(); infos={k:lib.crystal_info(lib.comps_raw[k]) for k in lib.comps_raw}
 out={'singles':{},'pairs':{}}
 for k in ['C0','C1','C2','C3','C4']:
  pr=lib.prepare_m([infos[k]]); st=lib.eval_m(pr,[1.0]); out['singles'][k]={'prep':{kk:pr[kk] for kk in ['H_dim','H_size','reps','prep_seconds']},'stats':st}; print('SINGLE',k,'R2',st['R2'],'Rphi',st['R_phi'],'reps',pr['reps'],flush=True)
 for a,b in [('C0','C1'),('C0','C4')]:
  pr=lib.prepare_m([infos[a],infos[b]]); st=lib.eval_m(pr,[.5,.5]); out['pairs'][a+'_'+b]={'prep':{kk:pr[kk] for kk in ['H_dim','H_size','reps','prep_seconds']},'mid':st}; print('PAIR',a,b,'R2',st['R2'],'Rphi',st['R_phi'],'reps',pr['reps'],flush=True)
 out['seconds']=round(time.time()-t0,2); json.dump(out,open(os.path.join(OUT,'01_validate_pairs.json'),'w'),indent=1); print('wrote',out['seconds'])
if __name__=='__main__': main()
