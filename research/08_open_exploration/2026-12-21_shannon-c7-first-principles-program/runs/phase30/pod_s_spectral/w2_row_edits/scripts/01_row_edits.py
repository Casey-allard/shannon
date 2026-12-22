#!/usr/bin/env python3
r"""Phase30: exhaustive single-entry row edits + best-improvement hillclimb (with GL3 basis
randomization) of n9 R2-minimum K9; correct D-trie evaluator."""
import itertools,json,math,sys,time,copy
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"; OUT.mkdir(exist_ok=True)
sys.path.insert(0,str(HERE.parents[3]/"phase29/pod_s_spectral/w2_n12_shears/scripts")); import trie_lib as T
P=7; U1=T.U1; LN=T.LN; TH=7/(1+2*U1); m=TH**(-9); Hsize=7**6
D9all=np.array(list(itertools.product([0,1,6],repeat=9)),dtype=int); w9=np.sum(D9all!=0,axis=1)
def D_for(rows):
    mask=np.ones(len(D9all),bool)
    for r in rows: mask &= ((D9all@np.array(r,dtype=int))%P)==0
    return [tuple(d) for d in D9all[mask]]
def metrics(rows):
    rank=T.rank_mod(rows,9); hit=T.hitting(rows,9)
    out={'rank':rank,'hitting':hit}
    if rank!=3 or not hit: return out
    D=D_for(rows); r=T.eval_D(D); Ea=r['target']/LN
    S2=sum(U1**(2*int(w)) for w in w9[w9>=0][[False]*len(w9)]) if False else None
    # C_full from D weights
    Cfull=sum(U1**(2*sum(1 for x in d if x!=0)) for d in D)/(Hsize*Hsize*m*m)
    target=r['target']; Rfull=-math.log(Cfull)-target
    out.update({'R_J':r['R_J'],'R2':r['R2'],'R_phi':r['R_phi'],'R_full':Rfull,'Ea':Ea,'C_full':Cfull,'Dsize':len(D),'target':target,'EC':r['EC']})
    return out
def canon_rref(rows):
    A=[[x%P for x in r] for r in rows]; m3=len(A); rank=0; piv=[]
    for col in range(9):
        pivrow=None
        for r in range(rank,m3):
            if A[r][col]%P: pivrow=r; break
        if pivrow is None: continue
        A[rank],A[pivrow]=A[pivrow],A[rank]; inv=pow(A[rank][col],-1,P); A[rank]=[(x*inv)%P for x in A[rank]]
        for r in range(m3):
            if r!=rank and A[r][col]%P:
                fac=A[r][col]%P; A[r]=[(A[r][i]-fac*A[rank][i])%P for i in range(9)]
        piv.append(col); rank+=1
        if rank==m3: break
    return tuple(tuple(A[r][c] for c in range(9)) for r in range(rank))
def rand_gl3(rng):
    while True:
        M=rng.integers(0,P,size=(3,3)).tolist()
        if T.rank_mod(M,3)==3: return M
def apply_gl(rows,M):
    return [[sum(M[a][b]*rows[b][i] for b in range(3))%P for i in range(9)] for a in range(3)]
def edits(rows):
    out=[]
    for i in range(3):
        for j in range(9):
            old=rows[i][j]
            for v in range(P):
                if v==old: continue
                nr=[r[:] for r in rows]; nr[i][j]=v; out.append((i,j,v,nr))
    return out
base=[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]
out={'baseline_rows':base}
t0=time.time(); bm=metrics(base); out['baseline']=bm; print('BASELINE',bm,flush=True)
# exhaustive single-entry edits
neigh=[]; hitcount=0; rankcount=0; t1=time.time()
for i,j,v,nr in edits(base):
    mt=metrics(nr)
    rec={'edit':[i,j,v],'rows':nr,'rank':mt['rank'],'hitting':mt['hitting']}
    if mt['rank']==3: rankcount+=1
    if mt['hitting']: hitcount+=1; rec.update({k:mt[k] for k in ['R_J','R2','R_phi','R_full','Ea','Dsize']})
    neigh.append(rec)
out['single_entry']={'total':len(neigh),'rank3_count':rankcount,'hitting_count':hitcount,'seconds':round(time.time()-t1,1),'neighbors':neigh}
good=[z for z in neigh if z['hitting']]
out['single_entry']['best_R2']=min(good,key=lambda z:z['R2'])
out['single_entry']['best_Rphi']=min(good,key=lambda z:z['R_phi'])
out['single_entry']['best_RJ']=min(good,key=lambda z:z['R_J'])
out['single_entry']['best_Rfull']=min(good,key=lambda z:z['R_full'])
print('EDITS',len(neigh),'rank3',rankcount,'hitting',hitcount,'bestR2',out['single_entry']['best_R2']['R2'],'base',bm['R2'],'bestRphi',out['single_entry']['best_Rphi']['R_phi'],'sec',out['single_entry']['seconds'],flush=True)
# hillclimb best-improvement on R2 with GL3 basis randomizations at stalls
rng=np.random.default_rng(20261230); cur=[r[:] for r in base]; cm=bm; evals=len(neigh); traj=[{'step':0,'rows':cur,'R2':cm['R2'],'R_phi':cm['R_phi'],'R_J':cm['R_J'],'R_full':cm['R_full'],'Dsize':cm['Dsize']}]
for step in range(1,61):
    cand=edits(cur); best=None; evals+=len(cand)
    for i,j,v,nr in cand:
        mt=metrics(nr)
        if mt['rank']==3 and mt['hitting'] and mt['R2']<cm['R2']-1e-14:
            if best is None or mt['R2']<best[0]['R2']: best=(mt,nr,(i,j,v))
    basis_tries=0; basis_used=None
    if best is None:
        # randomize basis via GL3, generate edits; accept best improving; try up to30 bases
        for trial in range(30):
            M=rand_gl3(rng); cur2=apply_gl(cur,M); cand2=edits(cur2); evals+=len(cand2)
            for i,j,v,nr in cand2:
                mt=metrics(nr)
                if mt['rank']==3 and mt['hitting'] and mt['R2']<cm['R2']-1e-14:
                    if best is None or mt['R2']<best[0]['R2']: best=(mt,nr,(i,j,v)); basis_used=trial
            basis_tries+=1
            if best is not None: break
    if best is None:
        print('LOCAL MIN at step',step,'R2',cm['R2'],flush=True); break
    cm,cur,ed=best; cur=[r[:] for r in cur]
    traj.append({'step':step,'rows':cur,'edit':list(ed),'basis_tries':basis_tries,'R2':cm['R2'],'R_phi':cm['R_phi'],'R_J':cm['R_J'],'R_full':cm['R_full'],'Dsize':cm['Dsize']})
    print('step',step,'R2',cm['R2'],'Rphi',cm['R_phi'],'RJ',cm['R_J'],'basis_tries',basis_tries,flush=True)
out['hillclimb']={'trajectory':traj,'steps':len(traj)-1,'evals':evals,'best':min(traj,key=lambda z:z['R2']),'stopped_reason':'local minimum/no improving single-entry edits after basis randomization' if len(traj)-1<60 else 'step_limit60'}
# stochastic multi-entry tweaks from best
best_rows=min(traj,key=lambda z:z['R2'])['rows']; best=min(traj,key=lambda z:z['R2']); trials=0; improved=[]
for trial in range(300):
    M=rand_gl3(rng); rr=apply_gl(best_rows,M)
    # change 2 or 3 random entries
    k=int(rng.integers(2,4)); nr=[r[:] for r in rr]
    for _ in range(k):
        i=int(rng.integers(0,3)); j=int(rng.integers(0,9)); v=int(rng.integers(0,P)); nr[i][j]=v
    trials+=1
    mt=metrics(nr)
    if mt['rank']==3 and mt['hitting'] and mt['R2']<best['R2']-1e-14:
        improved.append({'trial':trial,'rows':nr,'R2':mt['R2'],'R_phi':mt['R_phi'],'R_J':mt['R_J'],'R_full':mt['R_full']}); best={'R2':mt['R2'],'rows':nr,'R_phi':mt['R_phi'],'R_J':mt['R_J'],'R_full':mt['R_full']}
out['multiedit_trials']={'trials':trials,'improvements':improved,'best_R2':best['R2'],'best_rows':best['rows']}
out['global_best_R2']=best['R2']; out['seconds_total']=round(time.time()-t0,1)
with open(OUT/'01_row_edits.json','w') as f: json.dump(out,f,indent=2)
print('DONE bestR2',best['R2'],'total time',out['seconds_total'],flush=True)
