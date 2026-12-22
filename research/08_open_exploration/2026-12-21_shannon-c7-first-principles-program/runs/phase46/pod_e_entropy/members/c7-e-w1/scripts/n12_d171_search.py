#!/usr/bin/env python3
"""Phase-46 w1: verify n12 D171 witness K; all66 coordinate swaps; all288
single-entry edits (rank4/hitting/D-trie/R2,Rphi); report best/timing."""
import sys, os, json, math, time, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from phi_collision import phi
from entropy_lib import OUT
from trie21 import trie_eval, build_D_mitm

K0=[[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,5,0,0,1,2,3]]

def rank_mod7(rows):
    M=[[int(x)%7 for x in row] for row in rows]; R=len(M); C=len(M[0]); rr=0
    for c in range(C):
        p=next((i for i in range(rr,R) if M[i][c]),None)
        if p is None: continue
        M[rr],M[p]=M[p],M[rr]; iv=pow(M[rr][c],5,7); M[rr]=[(x*iv)%7 for x in M[rr]]
        for i in range(R):
            if i!=rr and M[i][c]:
                f=M[i][c]; M[i]=[(M[i][k]-f*M[rr][k])%7 for k in range(C)]
        rr+=1
        if rr==R: break
    return rr

COEFF=np.array(list(itertools.product(range(7),repeat=4)),dtype=np.int64)[1:]
def hitting_check(K):
    V=(COEFF@np.array(K,dtype=np.int64))%7
    ok=np.all(np.any((V==3)|(V==4),axis=1)); bad=int(np.sum(~np.any((V==3)|(V==4),axis=1))); return bool(ok),bad

def main():
    t0=time.time(); out={}; K=[list(map(int,row)) for row in K0]
    t=time.time(); rank=rank_mod7(K); ok,bad=hitting_check(K); print('VERIFY rank',rank,'hit',ok,'bad',bad,flush=True)
    tt=time.time(); base=trie_eval('D171',K,12,check_hit=False); print('BASE D',base['D_size'],'Ea',base['Ea'],'Cfull',base['C_full'],'target',base['target'],'RJ',base['R_J'],'R2',base['R2'],'Rphi',base['R_phi'],'Rfull',base['R_full'],'HL',base['HminusL'],'wall',base['wall'],flush=True)
    out['witness']={'K':K,'rank':rank,'hitting_ok':ok,'hitting_bad':bad,'metrics':{k:base[k] for k in ['D_size','Z','m','Ea','target','C_full','R_J','R2','R_phi','R_full','HminusL','wall']}}
    # precompute D for order evaluation
    Draw,Z,tD,ene=build_D_mitm(K,12); D=[tuple(int(x) for x in d) for d,w in Draw]; WT=[float(w) for d,w in Draw]
    Ea=base['Ea']; target=base['target']; C_full=base['C_full']
    def ev_order(order):
        items=[(tuple(d[order[j]] for j in range(12)),w) for d,w in zip(D,WT)]
        n=12; EC=np.zeros(n); EL=np.zeros(n); EH=np.zeros(n); EP=np.zeros(n)
        def rec(ps,depth,den):
            groups={}
            for d,w in ps:
                z=d[depth]; groups[z]=groups.get(z,0.0)+w
            q={z:v/den for z,v in groups.items()}
            C=sum(v*v for v in q.values()); H=-sum(v*math.log(v) for v in q.values() if v>0); ph=phi(C); mass=den/Z
            EC[depth]+=mass*C; EL[depth]+=mass*(-math.log(C)); EH[depth]+=mass*H; EP[depth]+=mass*ph
            if depth==n-1: return
            for z,v in groups.items():
                sub=[(d,w) for d,w in ps if d[depth]==z]
                rec(sub,depth+1,v)
        rec(items,0,Z)
        return dict(order=[int(x) for x in order],R_J=float(np.sum(-np.log(EC))-target),R2=float(EL.sum()-target),R_phi=float(EP.sum()-target),R_full=float(-math.log(C_full)-target),HminusL=float(EH.sum()-target))
    # all 66 swaps
    ts=time.time(); swaps=[]; ido=list(range(12))
    for i in range(12):
        for j in range(i+1,12):
            o=ido.copy(); o[i],o[j]=o[j],o[i]; r=ev_order(o); r['swap']=[i,j]; swaps.append(r)
    bR2=min(swaps,key=lambda r:r['R2']); bP=min(swaps,key=lambda r:r['R_phi'])
    print('SWAPS wall',round(time.time()-ts,2),'bestR2',bR2,'bestRphi',bP,flush=True)
    out['swaps']={'count':66,'wall':round(time.time()-ts,2),'best_R2':bR2,'best_Rphi':bP,'rows':swaps}
    # all 288 single-entry edits
    te=time.time(); edits=[]; rank_fail=0; hit_fail=0; feas=0
    for ri in range(4):
        for ci in range(12):
            old=K[ri][ci]
            for new in range(7):
                if new==old: continue
                K2=[row.copy() for row in K]; K2[ri][ci]=new; rk=rank_mod7(K2)
                if rk!=4: rank_fail+=1; continue
                ok2,bad2=hitting_check(K2)
                if not ok2: hit_fail+=1; continue
                feas+=1; tt=time.time(); r=trie_eval('edit',K2,12,check_hit=False); rec={'row':ri,'col':ci,'old':old,'new':new,'D_size':r['D_size'],'R2':r['R2'],'R_phi':r['R_phi'],'R_J':r['R_J'],'R_full':r['R_full'],'HminusL':r['HminusL'],'wall':round(time.time()-tt,3)}
                edits.append(rec)
                if feas%20==0: print(' edits feasible',feas,'bestR2',min(x['R2'] for x in edits),'bestRphi',min(x['R_phi'] for x in edits),flush=True)
    print('EDITS total288 rank_fail',rank_fail,'hit_fail',hit_fail,'feasible',feas,'wall',round(time.time()-te,2),flush=True)
    out['edits']={'total':288,'rank_fail':rank_fail,'hitting_fail':hit_fail,'feasible':feas,'wall':round(time.time()-te,2)}
    if edits:
        beR2=min(edits,key=lambda r:r['R2']); beP=min(edits,key=lambda r:r['R_phi'])
        out['edits']['best_R2']=beR2; out['edits']['best_Rphi']=beP; out['edits']['rows']=edits
        print('BEST EDIT R2',beR2,'BEST EDIT Rphi',beP,flush=True)
    out['total_wall']=round(time.time()-t0,2)
    with open(OUT/'n12_d171_search.json','w') as f: json.dump(out,f,indent=1)
    print('wrote wall',out['total_wall'])
if __name__=='__main__': main()
