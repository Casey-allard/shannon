#!/usr/bin/env python3
"""Track M non-DNN simplex QP: Psi_{d,k}(C7)=1/min_{p in Delta} p^T M_{d,k} p,
M_{d,k}=L_{u1}^{otimes(d-k)} otimes Q_C7^{otimes k}, Q=I+A, L=I+u1*A.
Tensor contractions only: never materializes M.  Multi-start mirror descent /
Frank-Wolfe step, blurred independent-set and tensor-product warm starts.
"""
import itertools,json,math,time
from pathlib import Path
import numpy as np
CHECKS=Path(__file__).resolve().parent
ROOT=Path(__file__).resolve().parents[4]
THETA=3.3176672073940954
THETA_LO=3.2588407547461085
ALPHA={1:3,2:10,3:33}

def matrices(q):
    A=np.zeros((q,q));
    for i in range(q): A[i,(i+1)%q]=A[i,(i-1)%q]=1.0
    u=1.0/(2.0*math.cos(math.pi/q))
    return np.eye(q)+u*A, np.eye(q)+A, u

def apply_mixed(p,d,k,q=7):
    L,Q,_=matrices(q); arr=p.reshape((q,)*d)
    for ax in range(d):
        fac=L if ax<d-k else Q
        ar=np.moveaxis(arr,ax,0); ar=np.tensordot(fac,ar,axes=([1],[0])); arr=np.moveaxis(ar,0,ax)
    return arr.reshape(-1)

def coords_to_vec(coords,q,d):
    idx=np.zeros(len(coords),dtype=np.int64)
    for ax in range(d): idx=idx*q+(coords[:,ax]%q)
    p=np.zeros(q**d); p[idx]=1.0/len(coords); return p

def build_blurred_IS(coords,d,k,q,perm_idx):
    combos=list(itertools.combinations(range(d),k)); q_axes=combos[perm_idx]
    l_axes=[a for a in range(d) if a not in q_axes]; perm=l_axes+list(q_axes); cp=coords[:,perm]
    p=coords_to_vec(cp,q,d)
    for pt in cp:
        for ax in range(d-k):
            for dx in (-1,1):
                nb=pt.copy(); nb[ax]=(nb[ax]+dx)%q
                idx=0
                for a in range(d): idx=idx*q+int(nb[a])
                p[idx]+=.04/(len(cp)*(d-k))
    return p/p.sum()

def polish(p0,d,k,q=7,max_iter=5000,tol=1e-15):
    p=np.maximum(p0.copy(),0.0); p/=p.sum()
    for it in range(max_iter):
        g=apply_mixed(p,d,k,q); E=float(p@g); gmin=float(g.min())
        if E-gmin<tol: break
        if it%25==0 and it>0:
            j=int(np.argmin(g)); num=E-g[j]; den=E-2*g[j]+1.0
            if num>0 and den>0:
                t=min(1.0,num/den); p=(1.0-t)*p; p[j]+=t; continue
        sh=max(0.0,-gmin+1e-9)
        p=p*(E+sh)/(g+sh); p/=p.sum()
    g=apply_mixed(p,d,k,q); E=float(p@g); supp=np.where(p>1e-7)[0]
    return {'psi':1.0/E,'f':E,'kkt_E_minus_min':float(E-g.min()),'support':int(len(supp)),
            'p':p,'g':g,'iters':it+1}

def make_tensor(blocks,target_d,target_k,q=7):
    # each block: (vector,d,k) in its own L...Q order. combine, then reorder all L before all Q.
    p=np.array([1.0]); axes=[]
    for vec,d,k in blocks:
        p=np.kron(p,vec); axes += [('L',i) for i in range(d-k)]+[('Q',i) for i in range(k)]
    order=[i for i,t in enumerate(axes) if t[0]=='L']+[i for i,t in enumerate(axes) if t[0]=='Q']
    return np.transpose(p.reshape((q,)*target_d),axes=order).reshape(-1)/1.0

def load_seeds():
    I2=np.array([[0,0],[0,3],[1,5],[2,1],[2,3],[3,6],[4,2],[4,4],[5,0],[6,5]],dtype=np.int64)
    w=json.load(open(ROOT/'external/c7_proof_bundle/certificates/witness_k3_33.json'))
    I3=np.array(w['words'],dtype=np.int64)
    I4=np.loadtxt(ROOT/'research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt',dtype=np.int64)
    I5=np.loadtxt(ROOT/'research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt',dtype=np.int64)
    return {2:I2,3:I3,4:I4,5:I5}

def main():
    seeds=load_seeds(); t0=time.time(); out={'constants':{'theta':THETA,'theta_lo':THETA_LO,'alpha_C7pow':ALPHA}}
    # --- calibration Psi_{2,1} and C5 identities ---
    cal={}
    p0=build_blurred_IS(seeds[2],2,1,7,1); r=polish(p0,2,1,7,5000)
    cal['Psi2_1_C7']={'psi':r['psi'],'kkt':r['kkt_E_minus_min'],'support':r['support']}; print('cal Psi21',r['psi'],flush=True)
    I51=np.array([[0,0],[1,2],[2,4],[3,1],[4,3]],dtype=np.int64)
    r=polish(build_blurred_IS(I51,2,1,5,0),2,1,5,5000); cal['Psi2_1_C5']={'psi':r['psi'],'kkt':r['kkt_E_minus_min'],'support':r['support']}; print('cal C5(2,1)',r['psi'],flush=True)
    I54=np.array([[a[0],a[1],b[0],b[1]] for a in I51 for b in I51],dtype=np.int64)
    r=polish(build_blurred_IS(I54,4,2,5,0),4,2,5,5000); cal['Psi4_2_C5']={'psi':r['psi'],'kkt':r['kkt_E_minus_min'],'support':r['support']}; print('cal C5(4,2)',r['psi'],flush=True)
    out['calibration']=cal

    # lower-dimensional minimizers for tensor warm starts
    bestp={}
    r=polish(build_blurred_IS(seeds[2],2,1,7,1),2,1,7,5000); bestp[(2,1)]=r['p']
    for k,pi in [(1,1),(2,2)]:
        r=polish(build_blurred_IS(seeds[3],3,k,7,pi),3,k,7,5000); bestp[(3,k)]=r['p']
    p33=coords_to_vec(seeds[3],7,3); bestp[(3,3)]=p33
    out['cases']={}
    cases=[(3,1),(3,2),(4,1),(4,2),(4,3),(5,2),(5,3)]
    for d,k in cases:
        N=7**d; starts=[]; combo_n=len(list(itertools.combinations(range(d),k)))
        for pi in range(combo_n): starts.append((f'blur{pi}',build_blurred_IS(seeds[d],d,k,7,pi)))
        # tensor warm starts where available
        if (d,k)==(4,1): starts.append(('p31*theta',make_tensor([(bestp[(3,1)],3,1),(np.ones(7)/7,1,0)],4,1)))
        if (d,k)==(4,2):
            starts.append(('p21*p21',make_tensor([(bestp[(2,1)],2,1),(bestp[(2,1)],2,1)],4,2)))
            starts.append(('p32*uniform',make_tensor([(bestp[(3,2)],3,2),(np.ones(7)/7,1,0)],4,2)))
        if (d,k)==(4,3): starts.append(('p33*uniform',make_tensor([(bestp[(3,3)],3,3),(np.ones(7)/7,1,0)],4,3)))
        if (d,k)==(5,2):
            if (4,2) in bestp: starts.append(('p42*uniform',make_tensor([(bestp[(4,2)],4,2),(np.ones(7)/7,1,0)],5,2)))
            starts.append(('p31*p21',make_tensor([(bestp[(3,1)],3,1),(bestp[(2,1)],2,1)],5,2)))
        if (d,k)==(5,3):
            if (4,3) in bestp: starts.append(('p43*uniform',make_tensor([(bestp[(4,3)],4,3),(np.ones(7)/7,1,0)],5,3)))
            starts.append(('p33*theta2',make_tensor([(bestp[(3,3)],3,3),(np.ones(7)/7,1,0),(np.ones(7)/7,1,0)],5,3)))
        nrng=10 if d<=4 else 2
        rng=np.random.default_rng(1234+d*10+k)
        for si in range(nrng): starts.append((f'rand{si}',rng.dirichlet(np.ones(N))))
        best=None; allv=[]
        for name,p0 in starts:
            r=polish(p0,d,k,7,5000); allv.append((name,r['psi'],r['kkt_E_minus_min'],r['support']))
            if best is None or r['psi']>best['psi']: best=r
        # continue polishing the best state
        r=polish(best['p'],d,k,7,30000); best=r
        bestp[(d,k)]=best['p']
        # save best p
        np.save(CHECKS/f'witness_trackm_d{d}_k{k}.npy',best['p'])
        root=best['psi']**(1.0/d); base_alpha=(THETA**(1-k/d))*(ALPHA[k]**(1/d)); base_lo=(THETA**(1-k/d))*(THETA_LO**(k/d))
        supp=np.where(best['p']>1e-7)[0]; g=best['g']
        rec={'d':d,'k':k,'theta_frac':k/d,'f_best_upper_on_min':best['f'],'psi_lower':best['psi'],'psi_root_lower':root,
             'theta':THETA,'theta_minus_root':THETA-root,'baseline_alpha_root':base_alpha,'baseline_theta_lo_root':base_lo,
             'gap_vs_affine_alpha':root-base_alpha,'gap_vs_affine_theta_lo':root-base_lo,
             'support':int(len(supp)),'kkt_E_minus_gmin':best['kkt_E_minus_min'],
             'grad_max_all':float(g.max()),'grad_min_all':float(g.min()),'grad_min_support':float(g[supp].min()),
             'grad_max_support':float(g[supp].max()),'kkt_support_range':float(g[supp].max()-g[supp].min()),
             'starts':allv,'witness_file':f'witness_trackm_d{d}_k{k}.npy'}
        out['cases'][f'd{d}_k{k}']=rec
        print('case',d,k,'psi_lower',best['psi'],'root',root,'theta-root',THETA-root,'base',base_alpha,'kkt',best['kkt_E_minus_min'],'supp',len(supp),'time',time.time()-t0,flush=True)
        (CHECKS/'trackm_simplex_results.json').write_text(json.dumps(out,indent=1)+'\n')
    (CHECKS/'trackm_simplex_results.json').write_text(json.dumps(out,indent=1)+'\n')
    print('done',time.time()-t0,flush=True)

if __name__=='__main__': main()
