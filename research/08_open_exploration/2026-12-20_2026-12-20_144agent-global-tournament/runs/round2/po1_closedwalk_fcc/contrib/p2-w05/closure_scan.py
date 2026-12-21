import numpy as np, time, json, sys
from explore_corners import cycle, complement, petersen, path, maximal_cliques

def strong(A,B):
    n,m=A.shape[0],B.shape[0]
    M=np.kron(A|np.eye(n,dtype=bool),B|np.eye(m,dtype=bool)); np.fill_diagonal(M,False); return M

C5=cycle(5); C7=cycle(7); Cb7=complement(C7)
ADJ={'C5':C5,'C7':C7,'Cbar7':Cb7,'P6':path(6),'C9':cycle(9),'Pet':petersen()}

def max_weight_indep_sets(A):
    return maximal_cliques(complement(A))

def scan_pair(gname,hname,verbose=True):
    A=ADJ[gname]; B=ADJ[hname]
    VG=np.load(f'verts_{gname}.npy'); VH=np.load(f'verts_{hname}.npy')
    VG[np.abs(VG)<1e-12]=0; VH[np.abs(VH)<1e-12]=0
    P=strong(A,B)
    t=time.time()
    mis=max_weight_indep_sets(P)
    t_enum=time.time()-t
    n,m=A.shape[0],B.shape[0]
    # precompute row indices
    rows=[[k//m for k in I] for I in mis]
    cols=[[k%m for k in I] for I in mis]
    best=-1.0; best_info=None
    VG=VG.astype(float); VH=VH.astype(float)
    t=time.time()
    for idx,(ri,ci) in enumerate(zip(rows,cols)):
        # weight matrix (VG x VH) for set idx: sum over k VG[:,u_k] VH[:,v_k]
        # compute via loop over k
        mu=0.0
        # quick: matrix = VG[:,ri] @ VH[:,ci].T (shape VG x VH)
        W=VG[:,ri] @ VH[:,ci].T
        j=np.unravel_index(np.argmax(W), W.shape)
        val=float(W[j])
        if val>best:
            best=val; best_info=(idx,int(j[0]),int(j[1]),mis[idx])
    t_eval=time.time()-t
    if verbose:
        print(f"{gname} x {hname}: |V|={n*m} #MIS={len(mis)} enum={t_enum:.2f}s eval={t_eval:.2f}s max_violation_weight={best:.12f} (>1? {best>1.0})")
    return {'pair':f'{gname}_x_{hname}','n':n*m,'num_max_indep_sets':len(mis),'max_weight':best,'violation':bool(best>1.0+1e-12),
            'argmax': None if best_info is None else {'set_index':best_info[0],'b_index':best_info[1],'c_index':best_info[2],'independent_set':[[int(k)//m,int(k)%m] for k in best_info[3]]},
            'enum_time':t_enum,'eval_time':t_eval}

if __name__=='__main__':
    pairs=[('C5','C5'),('C5','C7'),('C5','Cbar7'),('C5','P6'),('C5','C9'),('C5','Pet'),
           ('C7','Cbar7'),('C7','P6'),('Cbar7','P6'),('P6','P6')]
    for g,h in pairs:
        scan_pair(g,h)
