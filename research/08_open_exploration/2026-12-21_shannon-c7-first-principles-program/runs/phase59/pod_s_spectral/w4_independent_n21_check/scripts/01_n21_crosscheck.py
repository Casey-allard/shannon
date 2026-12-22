#!/usr/bin/env python3
"""Phase59/w4: independent n21 n9phi^2+H3 shear sampling, overlap/cross-check with Phase53 w1."""
import importlib.util,itertools,json,math,os,pathlib,time,multiprocessing as mp
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
P52=ROOT.parents[2]/'phase52/pod_s_spectral/w1_n18_from_n15/scripts/fast_stats.py'
spec=importlib.util.spec_from_file_location('fs',P52);fs=importlib.util.module_from_spec(spec);spec.loader.exec_module(fs);U1=fs.U1
OUT=ROOT/'outputs'/'01_n21_crosscheck.json';P=7
K9=np.array([[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]],dtype=np.int64);V=np.array([1,1,6],dtype=np.int8)
D9all=np.array(list(itertools.product([0,1,6],repeat=9)),dtype=np.int8);syn=(D9all.astype(np.int16)@K9.T.astype(np.int16))%P;codes=(syn.astype(np.int32)*(7**np.arange(3,dtype=np.int32))).sum(axis=1);order=np.argsort(codes,kind='stable');counts=np.bincount(codes,minlength=343);starts=np.concatenate([[0],np.cumsum(counts)]);pre={i:D9all[order[starts[i]:starts[i+1]]] for i in range(343)};D0=pre[0]
def code3(v):return int(v[0])+7*int(v[1])+49*int(v[2])
def D21(sA,sB):
    nA=code3(tuple((-x)%P for x in sA));nB=code3(tuple((-x)%P for x in sB));pA=code3(sA);pB=code3(sB);parts=[]
    for A,B,last in [(D0,D0,np.zeros(3,dtype=np.int8)),(pre[nA],pre[nB],V),(pre[pA],pre[pB],((-V)%P).astype(np.int8))]:
        n=len(A)*len(B);parts.append(np.hstack([np.repeat(A,len(B),axis=0),np.tile(B,(len(A),1)),np.tile(last,(n,1))]))
    return np.vstack(parts)
def work(s):
    s=tuple(int(x) for x in s);sA=s[:3];sB=s[3:];D=D21(sA,sB);wt=np.sum(D!=0,axis=1);w=np.array([U1**int(x) for x in wt]);st=fs.stats_fast(D,w,21)
    return (list(s),int(len(D)),float(st['R_phi']),float(st['R2']),float(st['R_J']),float(st['R_full']),float(st['E_a']),float(st['target']),float(st['C_full']))
def main():
    t0=time.time();cand=set();cand.add((0,0,0,0,0,0))
    # block-diagonal sA=0, sB=0, sA=sB all343
    for a in range(343):
        v=(a%7,(a//7)%7,(a//49)%7);cand.add(v+(0,0,0));cand.add((0,0,0)+v);cand.add(v+v)
    # low c strata 15 smallest c codes all pairs
    lowsorted=sorted(range(343),key=lambda c:counts[c])[:15];lowcodes=[(c%7,(c//7)%7,(c//49)%7) for c in lowsorted]
    print('c range',counts.min(),counts.max(),'low15',[(c,int(counts[c])) for c in lowsorted],flush=True)
    for a in lowcodes:
        for b in lowcodes:cand.add(a+b)
    # local single-coordinate sweeps around s0 and w1 best_R2 s=[0,0,0,1,4,5]
    for center in [(0,0,0,0,0,0),(0,0,0,1,4,5)]:
        for i in range(6):
            for val in range(1,7):
                s=list(center);s[i]=(center[i]+val)%7;cand.add(tuple(s))
    # random 800 + sparse random 200
    rng=np.random.default_rng(595959)
    for _ in range(800):cand.add(tuple(int(x) for x in rng.integers(0,7,size=6)))
    for _ in range(200):
        s=np.zeros(6,dtype=int);k=int(rng.integers(1,5));idx=rng.choice(6,size=k,replace=False);s[idx]=rng.integers(1,7,size=k);cand.add(tuple(int(x) for x in s))
    cand=sorted(cand);print('candidates',len(cand),'cpu',os.cpu_count(),'time',round(time.time()-t0,2),flush=True)
    nw=min(8,os.cpu_count() or 1);ctx=mp.get_context('fork');t=time.time()
    with ctx.Pool(nw) as pool:res=pool.map(work,cand,chunksize=max(1,len(cand)//(nw*8)))
    rows=[{'s':r[0],'D':r[1],'R_phi':r[2],'R2':r[3],'R_J':r[4],'R_full':r[5],'E_a':r[6],'target':r[7],'C_full':r[8]} for r in res]
    print('eval done',len(rows),'sec',round(time.time()-t,2),flush=True)
    # cross-check overlap with w1 rows
    w1path=ROOT.parents[2]/'phase53/pod_s_spectral/w1_n21_from_bestn18/outputs/01_n21_broad_scan.json';w1=json.loads(w1path.read_text());w1map={tuple(r['s']):r for r in w1['rows']}
    overlap=[];maxdiff=0.0;maxrdiff=0.0
    for r in rows:
        o=w1map.get(tuple(r['s']))
        if o:
            dr=abs(r['R_phi']-o['R_phi']);dd=abs(r['R2']-o['R2']);maxdiff=max(maxdiff,dr);maxrdiff=max(maxrdiff,dd);overlap.append({'s':r['s'],'our_Rphi':r['R_phi'],'w1_Rphi':o['R_phi'],'our_D':r['D'],'w1_D':o['D'],'diff_Rphi':dr})
    # validation s0 and findings
    bestRphi=min(rows,key=lambda r:r['R_phi']);bestR2=min(rows,key=lambda r:r['R2']);minD=min(rows,key=lambda r:r['D'])
    out={'candidates':len(cand),'evals':len(rows),'seconds':round(time.time()-t0,2),'nw':nw,'d9_c_min':int(counts.min()),'d9_c_max':int(counts.max()),'block_diag_families_count':1029,'low_c_pairs':225,'random':1000,'local_sweeps':72,'best_Rphi':bestRphi,'best_R2':bestR2,'min_D':minD,'overlap_with_w1_count':len(overlap),'overlap_max_abs_diff_Rphi':maxdiff,'overlap_max_abs_diff_R2':maxrdiff,'overlap_sample':overlap[:10],'reference':{'s0_D':5043,'s0_Rphi':1.011856245251924,'n18_best_Rphi':0.859365582278,'n21_D141_best_Rphi':0.998936099358},'below_s0':bestRphi['R_phi']<1.011856245251924,'below_n18_best':bestRphi['R_phi']<0.859365582278,'below_n21_best_0.998936':bestRphi['R_phi']<0.998936099358,'Rphi_le0':bestRphi['R_phi']<=0,'rows':rows}
    OUT.write_text(json.dumps(out,indent=2)+'\n');print('BEST Rphi',bestRphi,'overlap',len(overlap),'maxdiff',maxdiff,'wall',time.time()-t0,flush=True);print('wrote',OUT)
if __name__=='__main__':main()
