"""Find an independent auxiliary set X of size close to 367 disjoint from
Z = N(PH) cap N(PV) for a selected compatible private-pair set of a d5 code."""
import sys, os, json, time, glob, argparse
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from d5_tools import *
from t_search2 import State

HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(HERE,'..','outputs')

def get_selection(code_path, tries=800, seed=1, rng=None):
    pts=load_points(code_path)
    cen=census(pts)
    ev=GadgetEvaluator(pts)
    if rng is None: rng=np.random.default_rng(seed)
    state,res=ev.best_compatible_subset(cen['pairs'], tries=tries, rng=rng)
    return pts,cen,ev,state,res

def build_Z(res):
    PH=[tuple(x) for x in res['PH']]; PV=[tuple(x) for x in res['PV']]
    return N_mask(PH) & N_mask(PV)

def search_translations(codes, Z, topk=5):
    """codes: list of (name, array(367,5)).  Test all translations for min |X cap Z|."""
    results=[]
    Zsum=int(Z.sum())
    for name, arr in codes:
        flats=encode(arr)
        dig=decode(flats)              # (367,5)
        # iterate shifts flat 0..16806 in chunks for speed
        best=(10**9,None)
        for cflat in range(N):
            cd=decode(np.array([cflat]))[0]
            idx=(((dig+cd[None,:])%P)@POW5).astype(np.int64)
            inter=int(Z[idx].sum())
            if inter<best[0]:
                best=(inter,cflat)
                if inter==0: break
        results.append((best[0],name,best[1]))
    results.sort()
    return results

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--code', default='outputs/tsearch_test_void.npy')
    ap.add_argument('--max-codes', type=int, default=40)
    ap.add_argument('--seconds', type=float, default=60.0)
    args=ap.parse_args()
    t0=time.time()
    pts,cen,ev,state,res=get_selection(args.code, tries=1200, seed=3)
    print("code",args.code,"census_t",cen['t'],"best_compat_t",res.get('t'),"profile",res.get('profile'),"Z",res.get('Z_size'),flush=True)
    Z=build_Z(res)
    # code library: known + alternate searches
    codes=[]
    seen=set()
    paths=[args.code]
    for pat in ['outputs/eval_code_*.npy','outputs/d5_367_*.npy','outputs/ts_s*.npy','outputs/tsearch*.npy','outputs/tlns*.npy','outputs/d6_*M367*.npy']:
        paths += sorted(glob.glob(pat))
    for p in paths:
        try:
            a=np.array(sorted(load_points(p)),dtype=np.int64)
        except Exception: continue
        if a.shape!=(367,5): continue
        if not check_independent(a.tolist())[0]: continue
        key=tuple(map(tuple,a.tolist()))
        if key in seen: continue
        seen.add(key); codes.append((os.path.basename(p),a))
        if len(codes)>=args.max_codes: break
    print("candidate X codes",len(codes),flush=True)
    results=[]
    for name,arr in codes:
        if time.time()-t0>args.seconds: break
        ts=time.time()
        # translations
        flats=encode(arr); dig=decode(flats)
        best=(10**9,None)
        for cflat in range(N):
            cd=decode(np.array([cflat]))[0]
            idx=(((dig+cd[None,:])%P)@POW5).astype(np.int64)
            inter=int(Z[idx].sum())
            if inter<best[0]:
                best=(inter,cflat)
                if inter==0: break
        # also random isometry images (coordinate perm + sign)
        rng=np.random.default_rng(42)
        best_iso=None
        for trial in range(80):
            if time.time()-t0>args.seconds: break
            perm=rng.permutation(5)
            signs=rng.choice([-1,1],size=5)
            im=np.array([[(signs[i]*p[perm[i]])%7 for i in range(5)] for p in arr.tolist()],dtype=np.int64)
            idig=im
            # random shifts sample
            for _ in range(40):
                c=rng.integers(0,7,size=5)
                idx=(((idig+c[None,:])%7)@POW5).astype(np.int64)
                inter=int(Z[idx].sum())
                if best_iso is None or inter<best_iso[0]:
                    best_iso=(inter,(perm.tolist(),signs.tolist(),c.tolist()))
                    if inter==0: break
            if best_iso and best_iso[0]==0: break
        print(name,"trans_best",best,"iso_best",best_iso[0] if best_iso else None,"t",round(time.time()-ts,1),flush=True)
        results.append({"name":name,"trans_inter":best[0],"trans_shift_flat":best[1],
                        "iso_inter":best_iso[0] if best_iso else None,
                        "iso":best_iso[1] if best_iso else None})
    results.sort(key=lambda r: min(r['trans_inter'], r['iso_inter'] if r['iso_inter'] is not None else 10**9))
    best=results[0]
    out={"code":args.code,"census_t":cen['t'],"best_compat_t":res.get('t'),
         "profile":res.get('profile'),"Z_size":int(Z.sum()),"selected_state":state,
         "PH":res.get('PH'),"PV":res.get('PV'),"results":results,
         "best":best,"elapsed_s":round(time.time()-t0,1)}
    with open(os.path.join(OUT,'find_x_results.json'),'w') as f: json.dump(out,f,indent=1)
    print("BEST",best,flush=True)

if __name__=='__main__':
    main()
