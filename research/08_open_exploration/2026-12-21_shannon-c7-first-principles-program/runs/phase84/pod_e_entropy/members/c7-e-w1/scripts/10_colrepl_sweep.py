"""Full exact enumeration of all hitting-preserving single-column replacements.

For a hitting K (6x18 over F7), let A_j = {a != 0 : a.K is safe (=0,+-1,+-2) on all
columns except j}. Replacing column j by v keeps hitting iff a.v in {3,4} for all a in A_j.
We enumerate ALL such v in F_7^6, dedupe sign v~-v (gauge), RREF, and exact-evaluate
D + stats for each distinct subspace. Purely exact integer arithmetic.
"""
import sys, os, time, json, itertools, argparse
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import n18_lib as L

BASELINE = [[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0],[0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0],[0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0],[0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5],[0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3],[0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0]]

def admissible_sets(K, ALL, CO):
    V = (CO.astype(np.int16) @ K.astype(np.int16)) % 7
    H = (V==3)|(V==4); cnt = H.sum(axis=1)
    out = []
    for j in range(K.shape[1]):
        Aj = CO[(cnt==0)|((cnt==1)&H[:,j])]
        mask = np.zeros(len(ALL), dtype=bool)
        for s in range(0, len(Aj), 24):
            block = Aj[s:s+24].astype(np.int16)
            W = (block @ ALL.T) % 7
            mask |= np.any(~((W==3)|(W==4)), axis=0)
        out.append(ALL[~mask].astype(np.int64))
    return out

def canon_sign(v):
    for x in v:
        if x != 0:
            return v if x in (1,2,3) else (-v) % 7
    return v

def worker(args):
    wid, K, cols, outdir = args
    t0=time.time()
    ALL = np.array(list(itertools.product(range(7),repeat=6)),dtype=np.int16)
    CO = L._CO
    adms = admissible_sets(K, ALL, CO)
    wfile = os.path.join(outdir, f'worker_{wid}.jsonl')
    top=[]
    ncount=0; nskip=0; nseen=0; nfeas=0
    histD={}
    fout=open(wfile,'w')
    for j in cols:
        cj = K[:,j]
        seen=set()
        for v in adms[j]:
            if not np.any(v): continue
            vc = canon_sign(v)
            cjcan = canon_sign(cj)
            if np.array_equal(vc, cjcan):
                nskip += 1; continue
            Kp = K.copy(); Kp[:, j] = vc
            rr = L.rref_mod7(Kp)
            if rr is None: continue
            R,piv = rr
            key = R.astype(np.uint8).tobytes()
            if key in seen: continue
            seen.add(key)
            ncount += 1
            D,wt = L.buildD(R)
            st = L.stats_from_D(D,wt)
            nfeas += 1
            rec = {'j':int(j),'v':[int(x) for x in vc],'R_phi':st['R_phi'],'R2':st['R2'],'R_J':st['R_J'],'R_full':st['R_full'],'D':st['D'],'piv':[int(x) for x in piv],'K':[[int(x) for x in row] for row in R]}
            histD[st['D']] = histD.get(st['D'],0)+1
            top.append(rec)
            if len(top) > 400:
                top.sort(key=lambda r: r['R_phi']); top = top[:200]
                for r in top[:100]:
                    pass
            # stream any very good candidate immediately
            if st['R_phi'] < 0.8201:
                fout.write(json.dumps(rec)+'\n'); fout.flush()
        # end j
        top.sort(key=lambda r: r['R_phi']); top = top[:200]
        print(f'[w{wid}] j={j} done count={ncount} skip={nskip} elapsed={time.time()-t0:.1f}', flush=True)
    top.sort(key=lambda r: r['R_phi']); top=top[:200]
    fout.close()
    return {'wid':wid,'cols':list(cols),'top':top,'count':ncount,'skip':nskip,'time':time.time()-t0,'histD':{str(k):v for k,v in sorted(histD.items())}}

if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--procs', type=int, default=6)
    ap.add_argument('--Kfile', type=str, default='')
    ap.add_argument('--out', type=str, default='outputs/colrepl_sweep')
    ap.add_argument('--tag', type=str, default='baseline')
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    K = np.array(BASELINE, dtype=np.int64)
    if args.Kfile:
        d=json.load(open(args.Kfile)); K=np.array(d['K'],dtype=np.int64)
    K = L.rref_mod7(K)[0]
    # interleave columns across workers
    chunks=[list(range(w,18,args.procs)) for w in range(args.procs)]
    import multiprocessing as mp
    t0=time.time()
    with mp.Pool(args.procs) as pool:
        results = pool.map(worker, [(w, K, chunks[w], args.out) for w in range(args.procs)])
    alltop=[]
    histD={}
    tot=0
    for res in results:
        alltop.extend(res['top']); tot+=res['count']
        for k,v in res['histD'].items(): histD[k]=histD.get(k,0)+v
    alltop.sort(key=lambda r: r['R_phi'])
    # dedupe by RREF
    uniq=[]; keys=set()
    for r in alltop:
        key=tuple(sum(r['K'],[]))
        if key in keys: continue
        keys.add(key); uniq.append(r)
    out={'tag':args.tag,'baseline':[[int(x) for x in row] for row in K],'procs':args.procs,'total_eval':tot,'wall':time.time()-t0,'histD':{str(k):v for k,v in sorted(histD.items())},'top':uniq[:120]}
    json.dump(out, open(os.path.join(args.out,f'{args.tag}_summary.json'),'w'))
    print('TOTAL',tot,'wall',time.time()-t0)
    for r in uniq[:25]:
        print(f"{r['R_phi']:.12f} D={r['D']} R2={r['R2']:.6f} piv={r['piv']} j={r['j']}")
