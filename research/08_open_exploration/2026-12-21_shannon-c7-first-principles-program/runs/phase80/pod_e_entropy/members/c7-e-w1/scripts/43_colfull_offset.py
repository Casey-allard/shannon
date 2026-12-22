#!/usr/bin/env python3
"""Resumable exhaustive single-column replacement probe around D7721.

Skips already-tested prefix per column (--skip-map), optionally limits count
per column (--limit), uses fast eval_from_R (feasibility guaranteed by
feasible_structure_fixed enumeration), rechecks staged hitting on any strict
improvement, and only order-polishes a strict new best.
"""
from __future__ import annotations
import argparse,json,sys,time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; MEMBER=HERE.parent; OUT=MEMBER/'outputs'
sys.path.insert(0,str(HERE))
import p76_lib as M, n21_lib as L, p74_search_util as SU
import importlib.util
spec=importlib.util.spec_from_file_location('cf',str(HERE/'09_colfull.py')); cf=importlib.util.module_from_spec(spec); spec.loader.exec_module(cf)

def extract_K(o):
    if isinstance(o,dict):
        if 'K' in o: return o['K']
        for k in ('best','candidate'):
            if k in o and isinstance(o[k],(dict,list)): return extract_K(o[k])
    if isinstance(o,list): return o
    raise SystemExit('no K')

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--candidate',required=True); ap.add_argument('--tag',required=True)
    ap.add_argument('--cols',required=True); ap.add_argument('--skip-map',default='')
    ap.add_argument('--limit',type=int,default=0); ap.add_argument('--seconds',type=float,default=180.0)
    args=ap.parse_args(); t0=time.time(); deadline=t0+args.seconds
    with open(args.candidate) as f: K0=np.array(extract_K(json.load(f)),dtype=np.int64)%7
    rr=L.rref_mod7(K0); assert rr is not None; K0,piv0=rr
    base=M.eval_K(K0); best=base; best_ref=base['R_phi']
    skip={}; 
    for part in args.skip_map.split(','):
        if ':' in part:
            j,s=part.split(':'); skip[int(j)]=int(s)
    E=L.near_bad_sets(K0)
    cols=[int(x) for x in args.cols.split(',') if x.strip()!='']
    counts={'proposals':0,'feasible':0,'rank_fail':0,'order_evals':0,'improvements':0}
    coverage={}
    recs=[]; qf=open(OUT/'queue'/f'colfull_{args.tag}.jsonl','a')
    last_log=time.time(); last_ck=time.time()
    print(f'[cfo:{args.tag}] start Rphi {best["R_phi"]!r} cols {cols} skip {skip} limit {args.limit}',flush=True)
    for j in cols:
        if time.time()>=deadline: break
        st=cf.feasible_structure_fixed(E[j]['A'],E[j]['cj'])
        total=len(st['Y'])*(7**(7-st['r']))-1
        sk=skip.get(j,0); seen=0; tested=0
        for v in cf.enumerate_solutions(st):
            if not np.any(v): continue
            if seen<sk: seen+=1; continue
            seen+=1
            if args.limit and tested>=args.limit: break
            if time.time()>=deadline: break
            tested+=1; counts['proposals']+=1
            K2=K0.copy(); K2[:,j]=(K2[:,j]+v)%7
            rr2=L.rref_mod7(K2)
            if rr2 is None: counts['rank_fail']+=1; continue
            R2,piv2=rr2
            rec=dict(M.eval_from_R(R2,piv2,0)); rec['src']=f'colfull_offset j={j} v={list(map(int,v))}'
            counts['feasible']+=1
            recs.append(rec)
            qf.write(json.dumps(L.compact(rec))+'\n'); qf.flush()
            if rec['R_phi'] < best_ref - 1e-12:
                bad=L.hitting_bad(R2)
                if bad==0:
                    D2,wt2=M.buildD_fast(R2); fo2=M.FastOrderEval(D2,wt2)
                    p2,v2=SU.adj_descent(fo2,list(range(21)),tol=1e-13,max_sweeps=25,counts=counts)
                    if rec['R_phi'] < best_ref + 5e-4:
                        p2,v2=SU.wide_descent(fo2,p2,tol=1e-13,max_sweeps=3,counts=counts)
                    cand=rec
                    if v2 < rec['R_phi']-1e-12:
                        recc=M.order_record(R2,p2); recc=dict(recc); recc['src']=rec['src']+':order'
                        if recc['R_phi']<rec['R_phi']-1e-12:
                            recs.append(recc); qf.write(json.dumps(L.compact(recc))+'\n'); qf.flush(); cand=recc
                            counts['improvements']+=1
                    if cand['R_phi'] < best_ref - 1e-12:
                        best=cand; best_ref=cand['R_phi']; counts['improvements']+=1
                        print(f'[cfo:{args.tag}] *** STRICT NEW BEST *** {best["R_phi"]!r} R2 {best["R2"]!r} D {best["D"]} piv {best["pivots"]} src {rec["src"]}',flush=True)
            if time.time()-last_log>20:
                last_log=time.time(); print(f'[cfo:{args.tag}] {time.strftime("%H:%M:%S")} j={j} tested={tested} seen={seen}/{total} counts={counts} best={best_ref!r} elapsed={time.time()-t0:.1f}',flush=True)
            if time.time()-last_ck>10:
                last_ck=time.time()
                stt={'member':'c7-pod-e/p80-w1','role':'cfo_'+args.tag,'started':t0,'counts':counts,'best':L.compact(best),'coverage':coverage,'elapsed_sec':round(time.time()-t0,2)}
                M.save_state('cfo_'+args.tag,stt,M.Archive(cap=10,maxlen=10),L.compact(best),counts,t0,deadline,extra={'coverage':coverage})
        coverage[str(j)]={'total':total,'skip':sk,'tested':tested,'seen_end':seen,'complete':seen>=total or (bool(args.limit) and tested>=args.limit)}
        print(f'[cfo:{args.tag}] col {j} chunk done tested {tested} seen_end {seen}/{total}',flush=True)
        M.save_state('cfo_'+args.tag,{'member':'c7-pod-e/p80-w1','role':'cfo_'+args.tag},M.Archive(cap=10,maxlen=10),L.compact(best),counts,t0,deadline,extra={'coverage':coverage,'complete':time.time()>=deadline})
    qf.close(); recs.sort(key=lambda r:r['R_phi'])
    out={'generated':time.strftime('%Y-%m-%d %H:%M:%S'),'tag':args.tag,'base_R_phi':base['R_phi'],'selected_cols':cols,'skip_map':skip,'limit':args.limit,'coverage':coverage,'counts':counts,'elapsed_sec':round(time.time()-t0,2),'best':L.compact(best),'top':[L.compact(r) for r in recs[:50]]}
    with open(OUT/f'colfull_{args.tag}.json','w') as f: json.dump(out,f)
    print(f'[cfo:{args.tag}] DONE counts {counts} best {best_ref!r} elapsed {out["elapsed_sec"]}s',flush=True)
    return 0
if __name__=='__main__': sys.exit(main())
