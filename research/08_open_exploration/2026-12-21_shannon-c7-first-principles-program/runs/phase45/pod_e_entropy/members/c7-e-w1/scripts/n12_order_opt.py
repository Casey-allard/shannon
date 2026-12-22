#!/usr/bin/env python3
"""Phase-45 w1: n12 non-product witness K from Phase44; verify; evaluate all
66 coordinate swaps and greedy hillclimb/SA/random permutations for R2/Rphi.
D fixed multiset under coordinate permutation: precompute D once, permute
offset coordinates; fast trie DP."""
import sys, os, json, math, time, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from phi_collision import phi
from entropy_lib import OUT
from trie21 import build_D_mitm, trie_eval
SRC='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase44/pod_s_spectral/w1_n12_nonsemigroup/outputs/02_verify_witness.json'
u=0.5549581320873712; theta=7/(1+2*u); ln1u=math.log(1/u); N=7**8
C_full=None; Ea=None; target=None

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

def hitting_all(K,n=12):
    Kmod=np.array(K,dtype=np.int64)%7; bad=0; total=0
    # enumerate all 7^4-1 nonzero coefficient words
    for a,b,c,d in [(a,b,c,d) for a in range(7) for b in range(7) for c in range(7) for d in range(7)]:
        if (a,b,c,d)==(0,0,0,0): continue
        total+=1; w=(a*Kmod[0]+b*Kmod[1]+c*Kmod[2]+d*Kmod[3])%7
        if not np.any((w==3)|(w==4)): bad+=1
    return total,bad

D0=None; WT0=None; Z0=None
def make_eval(D0,WT,Z,Ea0,target0,Cfull0):
    n=12
    def ev(order):
        # order[j]=old coordinate placed at new position j
        items=[(tuple(d[order[j]] for j in range(n)),w) for d,w in zip(D0,WT)]
        EC=np.zeros(n); EL=np.zeros(n); EH=np.zeros(n); EP=np.zeros(n); nodes=[0]*n
        def rec(ps,depth,den):
            groups={}
            for d,w in ps:
                z=d[depth]; groups[z]=groups.get(z,0.0)+w
            q={z:v/den for z,v in groups.items()}
            C=sum(v*v for v in q.values()); H=-sum(v*math.log(v) for v in q.values() if v>0); ph=phi(C)
            mass=den/Z
            nodes[depth]+=1; EC[depth]+=mass*C; EL[depth]+=mass*(-math.log(C)); EH[depth]+=mass*H; EP[depth]+=mass*ph
            if depth==n-1: return
            for z,v in groups.items():
                sub=[(d,w) for d,w in ps if d[depth]==z]
                rec(sub,depth+1,v)
        rec(items,0,Z)
        return dict(order=[int(x) for x in order],EC=EC.tolist(),EL=EL.tolist(),EH=EH.tolist(),Ephi=EP.tolist(),nodes=nodes,
                    R_J=float(np.sum(-np.log(EC))-target0),R2=float(EL.sum()-target0),R_phi=float(EP.sum()-target0),R_full=float(-math.log(Cfull0)-target0),HminusL=float(EH.sum()-target0))
    return ev

def main():
    t0=time.time(); j=json.load(open(SRC)); K=[list(map(int,row)) for row in j['K12']]
    rank=rank_mod7(K); tot,bad=hitting_all(K,12)
    # baseline D-trie via MITM
    tt=time.time(); base=trie_eval('witness',K,12,check_hit=False); tb=time.time()-tt
    Draw,Z,tD,ene=build_D_mitm(K,12); D=[tuple(int(x) for x in d) for d,w in Draw]; WT=[w for d,w in Draw]
    global C_full,Ea,target
    Ea=base['Ea']; target=base['target']; C_full=base['C_full']
    ev=make_eval(D,WT,Z,Ea,target,C_full)
    rb=ev(tuple(range(12)))
    print('VERIFY rank',rank,'hit total/bad',tot,bad,'D',base['D_size'],len(D),'Z',Z,'witness R2',base['R2'],'Rphi',base['R_phi'],'RJ',base['R_J'],'Rfull',base['R_full'],'H-L',base['HminusL'],'eval',rb['R2'],rb['R_phi'],flush=True)
    out={'source':SRC,'K':K,'rank':rank,'hitting_total':tot,'hitting_bad':bad,'D_size':len(D),'Z':float(Z),'Ea':Ea,'target':target,'C_full':C_full,
         'baseline':{k:base[k] for k in ['D_size','R2','R_phi','R_J','R_full','HminusL','wall']},'baseline_check':{k:rb[k] for k in ['R2','R_phi','R_J','R_full','HminusL']}}
    # all single swaps from identity
    baseorder=list(range(12)); swaps=[]; t1=time.time()
    for i in range(12):
        for j in range(i+1,12):
            o=baseorder.copy(); o[i],o[j]=o[j],o[i]; r=ev(o); rec={k:r[k] for k in ['order','R2','R_phi','R_J','R_full']}; rec['swap']=[i,j]; swaps.append(rec)
    print('SWAPS',len(swaps),'wall',round(time.time()-t1,2),'best R2',min(s['R2'] for s in swaps),'best Rphi',min(s['R_phi'] for s in swaps),flush=True)
    bR2=min(swaps,key=lambda x:x['R2']); bP=min(swaps,key=lambda x:x['R_phi'])
    out['single_swaps']={'count':len(swaps),'wall':round(time.time()-t1,2),'best_R2':bR2,'best_Rphi':bP,'rows':swaps}
    # greedy hillclimb function
    def hill(start,obj,maxsteps=30):
        cur=[int(x) for x in start]; r=ev(cur); hist=[dict(step=0,order=[int(x) for x in cur],value=r[obj],R2=r['R2'],R_phi=r['R_phi'],R_J=r['R_J'],R_full=r['R_full'])]
        n_eval=0
        for step in range(maxsteps):
            bestv=r[obj]; besto=None; bestr=None
            for i in range(12):
                for j in range(i+1,12):
                    o=cur.copy(); o[i],o[j]=o[j],o[i]; rr=ev(o); n_eval+=1
                    if rr[obj]<bestv-1e-12: bestv=rr[obj]; besto=o; bestr=rr
            if besto is None: break
            cur=besto; r=bestr; hist.append(dict(step=step+1,order=[int(x) for x in cur],value=r[obj],R2=r['R2'],R_phi=r['R_phi'],R_J=r['R_J'],R_full=r['R_full']))
        return cur,r,hist,n_eval
    hills={}
    for obj in ['R2','R_phi']:
        print('HILL',obj,'from identity',flush=True); cur,r,hist,ne=hill(baseorder,obj); hills[obj+'_from_identity']={'final_order':[int(x) for x in cur],'final':{k:r[k] for k in ['R2','R_phi','R_J','R_full']},'steps':len(hist)-1,'history':hist,'n_eval':ne}
        start=bR2['order'] if obj=='R2' else bP['order']
        print('HILL',obj,'from best single swap',flush=True); cur2,r2,hist2,ne2=hill(start,obj); hills[obj+'_from_bestswap']={'final_order':[int(x) for x in cur2],'final':{k:r2[k] for k in ['R2','R_phi','R_J','R_full']},'steps':len(hist2)-1,'history':hist2,'n_eval':ne2}
        print(obj,'identity final',r['R2'],r['R_phi'],'steps',len(hist)-1,'bestswap final',r2['R2'],r2['R_phi'],'steps',len(hist2)-1,flush=True)
    out['hillclimb']=hills
    # random permutations + SA-like hill from random starts (limited)
    rng=np.random.default_rng(4501); rand=[]
    for k in range(300):
        o=list(rng.permutation(12)); r=ev(o); rand.append({'order':[int(x) for x in o],'R2':r['R2'],'R_phi':r['R_phi'],'R_J':r['R_J'],'R_full':r['R_full']})
    print('RANDOM 300 best R2',min(x['R2'] for x in rand),'best Rphi',min(x['R_phi'] for x in rand),flush=True)
    out['random_permutations']={'n':len(rand),'best_R2':min(rand,key=lambda x:x['R2']),'best_Rphi':min(rand,key=lambda x:x['R_phi'])}
    # random restarts hillclimb for each objective (6 each) using swap neighborhoods
    restarts={}
    for obj in ['R2','R_phi']:
        rows=[]; t2=time.time()
        for k in range(6):
            st=list(rng.permutation(12)); cur,r,hist,ne=hill(st,obj,maxsteps=15); rows.append({'start':[int(x) for x in st],'final_order':[int(x) for x in cur],'final':{kk:r[kk] for kk in ['R2','R_phi','R_J','R_full']},'steps':len(hist)-1,'n_eval':ne})
            print('RESTART',obj,k,'final',r['R2'],r['R_phi'],'steps',len(hist)-1,flush=True)
        restarts[obj]={'rows':rows,'wall':round(time.time()-t2,2)}
    out['restarts']=restarts
    # collect best overall across all evaluated orders
    allr=[{'order':s['order'],'R2':s['R2'],'R_phi':s['R_phi'],'R_J':s['R_J'],'R_full':s['R_full']} for s in swaps]+rand
    for h in hills.values(): allr.append({'order':h['final_order'],**h['final']})
    for obj in restarts:
        for rr in restarts[obj]['rows']: allr.append({'order':rr['final_order'],**rr['final']})
    out['best_overall_R2']=min(allr,key=lambda x:x['R2']); out['best_overall_Rphi']=min(allr,key=lambda x:x['R_phi'])
    out['total_wall']=round(time.time()-t0,2)
    with open(OUT/'n12_order_opt.json','w') as f: json.dump(out,f,indent=1)
    print('BEST OVERALL R2',out['best_overall_R2']['R2'],out['best_overall_R2']['order'],'Rphi',out['best_overall_R2']['R_phi'],flush=True)
    print('BEST OVERALL Rphi',out['best_overall_Rphi']['R_phi'],out['best_overall_Rphi']['order'],'R2',out['best_overall_Rphi']['R2'],flush=True)
    print('wrote wall',out['total_wall'])
if __name__=='__main__': main()
