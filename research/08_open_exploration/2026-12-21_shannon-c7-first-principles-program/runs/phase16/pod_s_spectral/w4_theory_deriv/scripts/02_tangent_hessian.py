#!/usr/bin/env python3
"""Phase 16 / w4: gradient/Hessian of Rphi/R2 near H via H-translation symmetry blocks."""
import importlib.util,itertools,json,math,pathlib,time
import numpy as np
from scipy.linalg import null_space
ROOT=pathlib.Path(__file__).resolve().parent.parent
OUT=ROOT/'outputs'/'02_tangent_hessian.json'
spec=importlib.util.spec_from_file_location('core',ROOT/'scripts'/'01_core_R.py')
core=importlib.util.module_from_spec(spec); spec.loader.exec_module(core)
P=7; n=3; verts=core.verts; W=core.W; pH=core.pH; u=np.ones(P**n)/(P**n)
Q=null_space(W); # 343 x 218 orthonormal tangent basis (ker W)
ell=lambda v:(v[0]+2*v[1]+3*v[2])%P
nvec=(1,2,3)
def key(xi): return min(tuple((xi[j]+k*nvec[j])%P for j in range(3)) for k in range(P))
reps=sorted({key(xi) for xi in itertools.product(range(P),repeat=3)})
chi_cache={}
def get_basis(xi):
    chi=np.exp(2j*np.pi*np.array([sum(xi[j]*v[j] for j in range(3))%P for v in verts])/P)
    F=np.zeros((343,7),dtype=complex)
    for c in range(7): F[:,c]=chi*np.array([1.0 if ell(v)==c else 0.0 for v in verts])
    proj=Q@(Q.T@F)
    U,s,_=np.linalg.svd(proj,full_matrices=False)
    rank=int(np.sum(s>1e-8)); return U[:,:rank],rank
dims={r:get_basis(r)[1] for r in reps}
# real blocks
zero=(0,0,0); blocks=[]; used=set()
for r in reps:
    if r in used: continue
    if r==zero:
        B,rank=get_basis(r); Br=np.real(B); blocks.append(('trivial',Br)); used.add(r)
    else:
        nr=key(tuple((-x)%P for x in r)); B,d=get_basis(r); use_real=np.hstack([np.real(B),np.imag(B)])
        # orthonormalize real
        U,s,_=np.linalg.svd(use_real,full_matrices=False); m=int(np.sum(s>1e-8)); Br=U[:,:m]
        blocks.append((str(r),Br)); used.add(r); used.add(nr)
print('blocks',len(blocks),'dims',[B.shape[1] for _,B in blocks],'sum',sum(B.shape[1] for _,B in blocks),flush=True)

def hess_blocks(delta,h):
    p0=(1-delta)*pH+delta*u
    vals=core.eval_R(p0); f0phi=vals['Rphi']; f0r2=vals['R2']
    out=[]; total_eval=1
    for name,B in blocks:
        m=B.shape[1]
        Hphi=np.zeros((m,m)); Hr2=np.zeros((m,m)); gradphi=np.zeros(m); gradr2=np.zeros(m)
        # columns fp[j][sign]: f at p + sign*h*B_j
        fp_phi=[]; fm_phi=[]; fp_r2=[]; fm_r2=[]
        for j in range(m):
            rp=core.eval_R(p0+h*B[:,j]); rm=core.eval_R(p0-h*B[:,j]); total_eval+=2
            fp_phi.append(rp['Rphi']); fm_phi.append(rm['Rphi'])
            fp_r2.append(rp['R2']); fm_r2.append(rm['R2'])
            gradphi[j]=(rp['Rphi']-rm['Rphi'])/(2*h)
            gradr2[j]=(rp['R2']-rm['R2'])/(2*h)
            Hphi[j,j]=(rp['Rphi']-2*f0phi+rm['Rphi'])/(h*h)
            Hr2[j,j]=(rp['R2']-2*f0r2+rm['R2'])/(h*h)
        for i in range(m):
            for j in range(i+1,m):
                rpp=core.eval_R(p0+h*B[:,i]+h*B[:,j]); rpm=core.eval_R(p0+h*B[:,i]-h*B[:,j])
                rmp=core.eval_R(p0-h*B[:,i]+h*B[:,j]); rmm=core.eval_R(p0-h*B[:,i]-h*B[:,j]); total_eval+=4
                valphi=(rpp['Rphi']-rpm['Rphi']-rmp['Rphi']+rmm['Rphi'])/(4*h*h)
                valr2=(rpp['R2']-rpm['R2']-rmp['R2']+rmm['R2'])/(4*h*h)
                Hphi[i,j]=Hphi[j,i]=valphi; Hr2[i,j]=Hr2[j,i]=valr2
        Hphi=(Hphi+Hphi.T)/2; Hr2=(Hr2+Hr2.T)/2
        ep=np.linalg.eigvalsh(Hphi); er=np.linalg.eigvalsh(Hr2)
        out.append({'block':name,'dim':m,'Rphi_eigs':ep.tolist(),'R2_eigs':er.tolist(),
                    'grad_Rphi_norm':float(np.linalg.norm(gradphi)),'grad_R2_norm':float(np.linalg.norm(gradr2)),
                    'grad_Rphi_maxabs':float(np.max(np.abs(gradphi))),'grad_R2_maxabs':float(np.max(np.abs(gradr2)))})
    return out,total_eval,f0phi,f0r2

if __name__=='__main__':
    t0=time.time(); delta=float(__import__('os').environ.get('DELTA','0.01')); h=float(__import__('os').environ.get('HSTEP','0.0002'))
    res,ne,fp,fr=hess_blocks(delta,h)
    allphi=np.concatenate([r['Rphi_eigs'] for r in res]); allr2=np.concatenate([r['R2_eigs'] for r in res])
    summary={'delta':delta,'h':h,'Rphi_at_pdelta':fp,'R2_at_pdelta':fr,'n_evals':ne,'wall':time.time()-t0,
             'Rphi_eig_min':float(allphi.min()),'Rphi_eig_max':float(allphi.max()),'Rphi_n_negative':int(np.sum(allphi<-1e-6)),
             'R2_eig_min':float(allr2.min()),'R2_eig_max':float(allr2.max()),'R2_n_negative':int(np.sum(allr2<-1e-5)),
             'blocks':res}
    OUT.write_text(json.dumps(summary,indent=2)+'\n')
    print('delta',delta,'h',h,'wall',time.time()-t0,'nevals',ne)
    print('Rphi eig min/max',allphi.min(),allphi.max(),'neg',np.sum(allphi<-1e-6))
    print('R2 eig min/max',allr2.min(),allr2.max(),'neg',np.sum(allr2<-1e-5))
    print('Rphi most negative block',min(res,key=lambda r:min(r['Rphi_eigs']))['block'])
