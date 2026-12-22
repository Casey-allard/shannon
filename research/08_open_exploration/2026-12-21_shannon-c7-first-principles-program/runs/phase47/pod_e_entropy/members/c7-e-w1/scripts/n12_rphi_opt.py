#!/usr/bin/env python3
"""Phase-47 w1: verify R2-negative n12 Witness A/B; all66 swaps + all288
single-entry edits each; weighted R2/Rphi D-trie; greedy combined swap+edit
Rphi hillclimb (multiple starts). Seek Rphi below n9 .429682791149 or <=0."""
import sys, os, json, math, time, itertools, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from phi_collision import phi
from entropy_lib import OUT
from trie21 import trie_eval, build_D_mitm

WA=[[4,5,0,5,2,1,0,3,4,4,0,1],[5,3,4,5,5,6,0,3,1,2,0,5],[0,0,0,0,0,0,0,2,3,2,0,1],[0,0,0,0,0,0,3,0,0,1,2,5]]
WB=[[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,5,5,0,1,2,3]]
COEFF=np.array(list(itertools.product(range(7),repeat=4)),dtype=np.int64)[1:]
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
def hitting(K):
    V=(COEFF@np.array(K,dtype=np.int64))%7; badarr=~np.any((V==3)|(V==4),axis=1); return bool(not badarr.any()),int(badarr.sum())
def base_D(K):
    Draw,Z,tD,ene=build_D_mitm(K,12); D=[tuple(int(x) for x in d) for d,w in Draw]; WT=[float(w) for d,w in Draw]; return D,WT,float(Z)
def stats_from_D(D,WT,Z):
    n=12; EC=np.zeros(n); EL=np.zeros(n); EH=np.zeros(n); EP=np.zeros(n)
    def rec(items,depth,den):
        groups={}
        for d,w in items:
            z=d[depth]; groups[z]=groups.get(z,0.0)+w
        q={z:v/den for z,v in groups.items()}; C=sum(v*v for v in q.values()); H=-sum(v*math.log(v) for v in q.values() if v>0); ph=phi(C); mass=den/Z
        EC[depth]+=mass*C; EL[depth]+=mass*(-math.log(C)); EH[depth]+=mass*H; EP[depth]+=mass*ph
        if depth==n-1:return
        for z,v in groups.items(): rec([(d,w) for d,w in items if d[depth]==z],depth+1,v)
    rec(list(zip(D,WT)),0,Z)
    Ea=sum(w*sum(1 for x in d if x!=0) for d,w in zip(D,WT))/Z; target=Ea*math.log(1/0.5549581320873712); Cfull=sum((w/Z)**2 for w in WT)
    return dict(D_size=len(D),Z=Z,Ea=Ea,target=target,C_full=Cfull,EC=EC.tolist(),EL=EL.tolist(),EH=EH.tolist(),Ephi=EP.tolist(),R_J=float(np.sum(-np.log(EC))-target),R2=float(EL.sum()-target),R_phi=float(EP.sum()-target),R_full=float(-math.log(Cfull)-target),HminusL=float(EH.sum()-target))
def eval_swaps(K,D,WT,Z):
    rows=[]
    for i in range(12):
        for j in range(i+1,12):
            o=list(range(12)); o[i],o[j]=o[j],o[i]
            Dp=[tuple(d[o[k]] for k in range(12)) for d in D]; r=stats_from_D(Dp,WT,Z); Kp=[[K[ri][o[c]] for c in range(12)] for ri in range(4)]
            r.update(order=o,swap=[i,j],K=Kp); rows.append(r)
    return rows
def eval_edits(K):
    rows=[]; rankfail=0; hitfail=0; fea=0
    for ri in range(4):
        for ci in range(12):
            old=K[ri][ci]
            for new in range(7):
                if new==old: continue
                K2=[row.copy() for row in K]; K2[ri][ci]=new; rk=rank_mod7(K2)
                if rk!=4: rankfail+=1; continue
                ok,bad=hitting(K2)
                if not ok: hitfail+=1; continue
                fea+=1; r=trie_eval('edit',K2,12,check_hit=False); rec={k:r[k] for k in ['D_size','R2','R_phi','R_J','R_full','HminusL','Z','Ea','target','C_full']}; rec.update(row=ri,col=ci,old=old,new=new,K=K2); rows.append(rec)
    return rows,rankfail,hitfail,fea
def recompute(K):
    r=trie_eval('state',K,12,check_hit=False); D,WT,Z=base_D(K); rr=stats_from_D(D,WT,Z); assert abs(rr['R_phi']-r['R_phi'])<1e-10; return r,D,WT,Z
def hill(startK,name,obj='R_phi',maxsteps=12):
    K=[row.copy() for row in startK]; r,D,WT,Z=recompute(K); hist=[dict(step=0,K=[row.copy() for row in K],D=r['D_size'],R2=r['R2'],R_phi=r['R_phi'],R_J=r['R_J'],R_full=r['R_full'])]
    for step in range(maxsteps):
        sw=eval_swaps(K,D,WT,Z); bestsw=min(sw,key=lambda x:x[obj])
        ed,rf,hf,fe=eval_edits(K); bested=min(ed,key=lambda x:x[obj]) if ed else None
        cands=[('swap',bestsw)]+([('edit',bested)] if bested else [])
        kind,best=min(cands,key=lambda kv:kv[1][obj])
        if best[obj] >= r[obj]-1e-12: print(name,'STOP step',step,'Rphi',r['R_phi'],'R2',r['R2'],flush=True); break
        K=best['K']; r,D,WT,Z=recompute(K)
        hist.append(dict(step=step+1,kind=kind,D=r['D_size'],R2=r['R2'],R_phi=r['R_phi'],R_J=r['R_J'],R_full=r['R_full'],K=[row.copy() for row in K],move={'swap':best.get('swap'),'row':best.get('row'),'col':best.get('col'),'old':best.get('old'),'new':best.get('new')}))
        print(name,'step',step+1,kind,'Rphi',r['R_phi'],'R2',r['R2'],'D',r['D_size'],'edfeas',fe,flush=True)
    return {'name':name,'final_K':[row.copy() for row in K],'final':{k:r[k] for k in ['D_size','R2','R_phi','R_J','R_full','HminusL']},'history':hist,'steps':len(hist)-1}
def main():
    t0=time.time(); out={}; allbest={'R_phi':None,'R2':None}; states=[('A',WA),('B',WB)]
    for nm,K0 in states:
        print('=== WITNESS',nm,flush=True); K=[list(map(int,row)) for row in K0]; rank=rank_mod7(K); ok,bad=hitting(K); r=trie_eval(nm,K,12,check_hit=False)
        print(nm,'rank',rank,'hitok',ok,'bad',bad,'D',r['D_size'],'R2',r['R2'],'Rphi',r['R_phi'],'RJ',r['R_J'],'Rfull',r['R_full'],'HL',r['HminusL'],flush=True)
        base={k:r[k] for k in ['D_size','Z','Ea','target','C_full','R2','R_phi','R_J','R_full','HminusL']}; base.update(rank=rank,hitting_ok=ok,hitting_bad=bad)
        D,WT,Z=base_D(K); ts=time.time(); sw=eval_swaps(K,D,WT,Z); tsw=time.time()-ts
        bswP=min(sw,key=lambda x:x['R_phi']); bsw2=min(sw,key=lambda x:x['R2']); print(nm,'SWAPS',tsw,'bestRphi',bswP['R_phi'],bswP['swap'],'R2',bswP['R2'],'bestR2',bsw2['R2'],bsw2['swap'],flush=True)
        te=time.time(); ed,rf,hf,fe=eval_edits(K); ted=time.time()-te
        bedP=min(ed,key=lambda x:x['R_phi']) if ed else None; bed2=min(ed,key=lambda x:x['R2']) if ed else None
        print(nm,'EDITS',ted,'rankfail',rf,'hitfail',hf,'feasible',fe,'bestRphi',bedP['R_phi'] if bedP else None,'R2',bedP['R2'] if bedP else None,'bestR2',bed2['R2'] if bed2 else None,flush=True)
        out[nm]={'base':base,'swaps':{'wall':round(tsw,2),'best_Rphi':bswP,'best_R2':bsw2,'rows':sw},'edits':{'wall':round(ted,2),'rank_fail':rf,'hitting_fail':hf,'feasible':fe,'best_Rphi':bedP,'best_R2':bed2,'rows':ed}}
        # candidate pool for best report
        cands=[dict(K=K,**{k:r[k] for k in ['D_size','R2','R_phi','R_J','R_full']},tag='witness')]+[dict(x,tag='swap') for x in sw]+[dict(x,tag='edit') for x in ed]
        for obj in ['R_phi','R2']:
            b=min(cands,key=lambda x:x[obj])
            if allbest[obj] is None or b[obj]<allbest[obj][obj]: allbest[obj]=b
        # hillclimb Rphi from witness
        h=hill(K,nm+'_Rphi_from_witness',maxsteps=10); out[nm]['hill_from_witness']=h
        # hillclimb from best swap Rphi
        h2=hill(bswP['K'],nm+'_Rphi_from_bestswap',maxsteps=8); out[nm]['hill_from_bestswap']=h2
        # update allbest with hill finals
        for hh in [h,h2]:
            fb=hh['final']; cand=dict(K=hh['final_K'],tag='hill',D_size=fb['D_size'],R2=fb['R2'],R_phi=fb['R_phi'],R_J=fb['R_J'],R_full=fb['R_full'])
            for obj in ['R_phi','R2']:
                if allbest[obj] is None or cand[obj]<allbest[obj][obj]: allbest[obj]=cand
        out[nm]['best_Rphi_all']=min([dict(x) for x in cands]+[dict(K=hh['final_K'],tag='hill',D_size=hh['final']['D_size'],R2=hh['final']['R2'],R_phi=hh['final']['R_phi'],R_J=hh['final']['R_J'],R_full=hh['final']['R_full']) for hh in [h,h2]],key=lambda x:x['R_phi'])
    out['best_Rphi_overall']=allbest['R_phi']; out['best_R2_overall']=allbest['R2']; out['total_wall']=round(time.time()-t0,2)
    with open(OUT/'n12_rphi_opt.json','w') as f: json.dump(out,f,indent=1)
    print('BEST Rphi',allbest['R_phi']['R_phi'],'R2',allbest['R_phi']['R2'],'D',allbest['R_phi']['D_size'],'tag',allbest['R_phi'].get('tag'),flush=True)
    print('BEST R2',allbest['R2']['R2'],'Rphi',allbest['R2']['R_phi'],'D',allbest['R2']['D_size'],'tag',allbest['R2'].get('tag'),flush=True)
    print('wrote wall',out['total_wall'])
if __name__=='__main__': main()
