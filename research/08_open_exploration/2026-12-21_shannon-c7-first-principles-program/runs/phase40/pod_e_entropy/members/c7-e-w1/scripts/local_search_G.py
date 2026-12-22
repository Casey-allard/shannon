#!/usr/bin/env python3
"""Phase-40 w1: verify G=[I7|C14], fast U0 hitting test, local moves and
R2/Rphi optimization via arbitrary-K MITM n21 D-trie."""
import sys, os, json, math, time, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from trie21 import trie_eval
SRC='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase39/pod_s_spectral/lead/outputs/w1_new_G.json'
comp=[0,1,2,5,6]; U0=np.array([v for v in itertools.product(comp,repeat=7) if any(v)],dtype=np.int8)
def get_C(G): return np.array([[int(G[r][7+c])%7 for r in range(7)] for c in range(14)],dtype=np.int16)
def G_from_C(C):
    G=[]
    for r in range(7): G.append([1 if r==c else 0 for c in range(7)]+[int(C[c][r])%7 for c in range(14)])
    return G
def base_cov(C):
    dots=(C@U0.T.astype(np.int16))%7; cov=((dots==3)|(dots==4)); cnt=cov.sum(axis=0).astype(np.int16); return cov,cnt
def edit_feasible(C,cov,cnt,j,newcol):
    newcol=np.asarray(newcol,dtype=np.int16); dots=(newcol@U0.T.astype(np.int16))%7; nc=((dots==3)|(dots==4)); cnt2=cnt-cov[j].astype(np.int16)+nc.astype(np.int16)
    return bool(np.all(cnt2>0)),cnt2,nc
def hit_full_K(G):
    # use U0 since systematic identity first7
    C=get_C(G); cov,cnt=base_cov(C); return bool(np.all(cnt>0)),int((cnt==0).sum()),int(cnt.min()),int(cnt.max())
def shorten(r):
    return {k:r[k] for k in ['D_size','Ea','target','C_full','R_J','R2','R_phi','R_full','HminusL','wall']}
def main():
    t0=time.time(); j=json.load(open(SRC)); G=j['G']; C=get_C(G)
    out={'source':SRC,'G':G}; tb=time.time()
    ok,un,mi,ma=hit_full_K(G); print('fast hit ok',ok,'uncovered',un,'min',mi,'max',ma,'time',round(time.time()-tb,3),flush=True)
    cov,cnt=base_cov(C)
    base=trie_eval('G',G,21,check_hit=False); print('BASE D',base['D_size'],'R2',base['R2'],'Rphi',base['R_phi'],'wall',base['wall'],flush=True)
    out['baseline']={'fast_hitting':{'ok':ok,'uncovered':un,'mincov':mi,'maxcov':ma},'metrics':shorten(base)}
    # random column permutations (order affects R2/Rphi; hitting invariant)
    rng=np.random.default_rng(4001); perms=[]
    # include structured ones: reverse, block-identity, interleaved
    baseorders=[list(range(21)),list(range(20,-1,-1)),[c for grp in [[0,7,8,9,10,11,12,13,14,15,16,17,18,19,20],[1,2,3,4,5,6]] for c in grp]]
    orders=baseorders+[list(rng.permutation(21)) for _ in range(24)]
    for k,perm in enumerate(orders):
        if perm==list(range(21)): continue
        Gp=[[G[r][perm[c]] for c in range(21)] for r in range(7)]
        tt=time.time(); r=trie_eval('perm%d'%k,Gp,21,check_hit=False); rec=shorten(r); rec.update(kind='permutation',k=k,perm=[int(x) for x in perm],wall_eval=round(time.time()-tt,2),G=Gp); perms.append(rec)
        print('PERM',k,'R2',round(r['R2'],6),'Rphi',round(r['R_phi'],6),'D',r['D_size'],'wall',rec['wall_eval'],flush=True)
    out['permutations']=perms
    # single-entry edits C[j][r]+delta (mod7), feasible filter via fast counts
    edits=[]; feasible_count=0; total=0
    for cj in range(14):
        for rr in range(7):
            for delta in [1,2,3,4,5,6]:
                newval=(int(C[cj][rr])+delta)%7
                newcol=C[cj].copy(); newcol[rr]=newval
                okf,_,_=edit_feasible(C,cov,cnt,cj,newcol); total+=1
                if okf:
                    feasible_count+=1; edits.append((cj,rr,newval,newcol.copy()))
    print('single edits total',total,'feasible',feasible_count,'time',round(time.time()-t0,2),flush=True)
    rng=np.random.default_rng(4002); idxs=rng.choice(len(edits),size=min(24,len(edits)),replace=False); editrows=[]
    for kk,ei in enumerate(idxs):
        cj,rr,newval,newcol=edits[int(ei)]; C2=C.copy(); C2[cj]=newcol; G2=G_from_C(C2); tt=time.time(); r=trie_eval('edit%d'%kk,G2,21,check_hit=False); rec=shorten(r); rec.update(kind='single_entry_edit',col=int(cj),row=int(rr),newval=int(newval),wall_eval=round(time.time()-tt,2),C=C2.tolist()); editrows.append(rec)
        print('EDIT',kk,'c',cj,'r',rr,'R2',round(r['R2'],6),'Rphi',round(r['R_phi'],6),'D',r['D_size'],flush=True)
    out['edits']={'total':total,'feasible':feasible_count,'evaluated':editrows}
    # column replacements: sample random nonzero columns, feasible filter, evaluate up to 12 feasible
    rng=np.random.default_rng(4003); repl=[]; tried=0; feas=0; eval_target=12
    while len(repl)<eval_target and tried<500:
        tried+=1; cj=int(rng.integers(14)); newcol=rng.integers(1,7,size=7).astype(np.int16)
        okf,_,_=edit_feasible(C,cov,cnt,cj,newcol)
        if not okf: continue
        feas+=1; C2=C.copy(); C2[cj]=newcol; G2=G_from_C(C2); tt=time.time(); r=trie_eval('repl%d'%len(repl),G2,21,check_hit=False); rec=shorten(r); rec.update(kind='column_replace',col=cj,newcol=[int(x) for x in newcol],wall_eval=round(time.time()-tt,2),C=C2.tolist()); repl.append(rec)
        print('REPL',len(repl),'c',cj,'R2',round(r['R2'],6),'Rphi',round(r['R_phi'],6),'D',r['D_size'],flush=True)
    out['column_replacements']={'tried':tried,'feasible_tried':feas,'evaluated':repl}
    allrows=[dict(baseline=shorten(base))]+perms+editrows+repl
    # identify best
    bestR2=min(perms+editrows+repl+[dict(baseline=shorten(base))],key=lambda r:r.get('R2',r.get('baseline',{}).get('R2',1e9)))
    bestRphi=min(perms+editrows+repl+[dict(baseline=shorten(base))],key=lambda r:r.get('R_phi',r.get('baseline',{}).get('R_phi',1e9)))
    out['best_R2']=bestR2; out['best_Rphi']=bestRphi
    out['total_wall']=round(time.time()-t0,2)
    with open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),'outputs','local_search_G.json'),'w') as f: json.dump(out,f,indent=1)
    print('BEST R2',bestR2.get('R2',bestR2.get('baseline',{}).get('R2')),'kind',bestR2.get('kind','baseline'),'BEST Rphi',bestRphi.get('R_phi',bestRphi.get('baseline',{}).get('R_phi')),'kind',bestRphi.get('kind','baseline'),'total wall',out['total_wall'])
if __name__=='__main__': main()
