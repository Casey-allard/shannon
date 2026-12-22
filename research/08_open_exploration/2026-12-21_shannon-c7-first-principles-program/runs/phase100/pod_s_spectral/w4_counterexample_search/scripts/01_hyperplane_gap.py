#!/usr/bin/env python3
"""Phase100/w4: independent audit of Phase99 w1 hyperplane certificate gap at weight7 (B=n21,n24new if available)."""
import itertools,json,math,pathlib,time,numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent;P=7;u=1/(2*math.cos(math.pi/7));OUT=ROOT/'outputs'/'01_hyperplane_gap.json';t0=time.time()
K21=np.array([[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,5],[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,6,0,0,0,0,2],[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],[0,0,0,0,1,0,0,0,0,2,0,0,4,0,0,2,6,1,0,0,0],[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,5,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]],dtype=np.int64)
def mitm(K,split):
    K=np.asarray(K,dtype=np.int64)%P;m=K.shape[0];nL,nR=split;DL=np.array(list(itertools.product((0,1,6),repeat=nL)),dtype=np.int8);DR=np.array(list(itertools.product((0,1,6),repeat=nR)),dtype=np.int8);SL=(DL.astype(np.int16)@K[:,:nL].T.astype(np.int16))%P;SR=(DR.astype(np.int16)@K[:,nL:].T.astype(np.int16))%P
    def codes(S):
        c=np.zeros(len(S),dtype=np.int32);mul=1
        for j in range(m):c+=S[:,j].astype(np.int32)*mul;mul*=7
        return c
    cL=codes(SL);cR=codes(((-SR)%P).astype(np.int16));uL,invL,cntL=np.unique(cL,return_inverse=True,return_counts=True);uR,invR,cntR=np.unique(cR,return_inverse=True,return_counts=True);common,iL,iR=np.intersect1d(uL,uR,return_indices=True);oL=np.argsort(invL,kind='stable');oR=np.argsort(invR,kind='stable');sL=np.concatenate([[0],np.cumsum(cntL)]);sR=np.concatenate([[0],np.cumsum(cntR)]);lip=[];rip=[]
    for k in range(len(common)):
        la=oL[sL[iL[k]]:sL[iL[k]+1]];ra=oR[sR[iR[k]]:sR[iR[k]+1]];lip.append(np.repeat(la,len(ra)));rip.append(np.tile(ra,len(la)))
    li=np.concatenate(lip);ri=np.concatenate(rip);D=np.concatenate([DL[li],DR[ri]],axis=1);wt=np.count_nonzero(D,axis=1);return D,wt
def rref_basis(rows):
    A=np.array(rows,dtype=np.int64)%P;m,n=A.shape;rows_n=0;piv=[]
    for c in range(n):
        p=next((i for i in range(rows_n,m) if A[i,c]%P),None)
        if p is None:continue
        A[[rows_n,p]]=A[[p,rows_n]];inv=pow(int(A[rows_n,c]),-1,P);A[rows_n]=(A[rows_n]*inv)%P
        for i in range(m):
            if i!=rows_n and A[i,c]%P:A[i]=(A[i]-A[i,c]*A[rows_n])%P
        piv.append(c);rows_n+=1
        if rows_n==m:break
    return A[:rows_n],piv
def nullspace(A):
    A=np.array(A,dtype=np.int64)%P;m,n=A.shape;R,piv=rref_basis(A);free=[c for c in range(n) if c not in piv];basis=[]
    for f in free:
        v=np.zeros(n,dtype=np.int64);v[f]=1
        for i,p in enumerate(piv):v[p]=(-R[i,f])%P
        basis.append(v)
    return np.array(basis,dtype=np.int64)
res={}
for name,K,split in [('n21',K21,(10,11))]:
    D,wt=mitm(K,split);weights=np.array([u**int(w) for w in wt]);Z=weights.sum();p=weights/Z;Dm=D.astype(np.int64)%P;n=D.shape[1];rA=K.shape[0]
    # forced rows weights <=6; check all-mass logic per w1
    maxw=6;forced=np.nonzero(wt<=maxw)[0];span,_=rref_basis(Dm[forced]);rforced=len(span);Bmax=.004995645777792601
    # functionals beta (row vectors length n) vanishing on forced span: left nullspace of span? beta dot row=0 -> vectors in nullspace of span rows as matrix (span x n) => nullspace(span) dim n-rforced, but restricted nonzero on full span; quotient dim spanrank-rforced=13-11=2. enumerate projective combinations of nullspace basis modulo span dual? Actually beta lives in dual of span; any beta on ambient vanishing on forced span; its values on all D determined by components along quotient. Basis of nullspace(span) dimension n-rforced=10; but functionals differing on orthogonal complement of span give same values on D. Pick 2 independent vectors dual to quotient. Use functionals in nullspace(span) with nonzero restriction to span; quotient dual dimension spanrank-rforced=2. Construct basis of quotient rows: extend forced span to full span basis add rows; dual functionals beta such that beta dot forced=0 and beta dot added rows give coordinates (0/1). Solve linear system beta·F=0, beta·E=I. Easier enumerate beta in nullspace(forced span) that vanish? Let's compute using least squares mod7: F_basis rforced x n, full span basis rspan x n where first rforced forced; need beta vector length n s.t. beta F^T=0 and beta E^T = desired dual coordinates. Represent beta = coefficients gamma _j * nullspace basis N (dim n-rforced); equations gamma * (N @ E^T)= target; solve.
    N=nullspace(span) # (n-rforced) x n ; wait nullspace(span) vectors orthogonal to span rows, cannot use! beta vanishing on forced span rows means beta is a vector with F rows dot beta=0; yes beta in nullspace(F^T) where rows F; our nullspace(A) returns vectors orthogonal to rows of A? nullspace(A) solves A x=0, x length n; that's beta with row·beta=0. Good span full basis rows; need beta such that forced rows·beta=0 and chosen extra rows·beta give coordinate.
    # Use nullspace of forced rows
    Nf=nullspace(span) # forced span rows, gives beta vanishing on forced rows; dimension n-rforced
    # evaluate on full D basis; choose 2 rows outside forced span to define quotient coordinates
    # Build dual functionals by solving gamma @ (Nf @ extra.T) = target
    # get basis of full span; extension rows indices from D rows etc
    # simpler: rref full span; find full basis rows indices; forced span rank11, pick 2 independent rows among all D not in forced span
    full_basis_indices=[];cur=[];currank=0
    for i in range(len(Dm)):
        test=cur+[Dm[i].tolist()];rr,_=rref_basis(test)
        if len(rr)>currank:cur.append(Dm[i].tolist());currank=len(rr);full_basis_indices.append(i)
        if currank==13:break
    # pick extension rows among full_basis_indices not forced? choose two rows outside span forced
    forcedset=set(forced.tolist());extra=[];span_rows=[Dm[i].tolist() for i in forced];spanrank=len(rref_basis(span_rows)[0])
    for i in full_basis_indices:
        if i in forcedset:continue
        rr,_=rref_basis(span_rows+[Dm[i].tolist()])
        if len(rr)>spanrank:extra.append(i);span_rows.append(Dm[i].tolist());spanrank=len(rr)
        if len(extra)==2:break
    M=(Nf@Dm[extra].T)%P # (n-rforced) x2 ; gamma solves gamma@M=target
    funcs=[];seen=set()
    for a in range(P):
        for b in range(P):
            if a==0 and b==0:continue
            # normalize projective first nonzero=1
            if a!=0:
                if a!=1:continue
            else:
                if b!=1:continue
            # solve gamma @ M = [a,b]; brute over small? M shape10x2; use np.linalg? mod7 gaussian rows of M^T gamma^T = target
            # solve linear system over F7 using rref augmented
            def solve_gf7(A,b):
                A=np.array(A,dtype=np.int64)%P;b=np.array(b,dtype=np.int64)%P;m,n=A.shape;rows=0;piv=[];piv=[]
                for c in range(n):
                    p=next((i for i in range(rows,m) if A[i,c]%P),None)
                    if p is None:continue
                    A[[rows,p]]=A[[p,rows]];b[[rows,p]]=b[[p,rows]];inv=pow(int(A[rows,c]),-1,P);A[rows]=(A[rows]*inv)%P;b[rows]=(b[rows]*inv)%P
                    for i in range(m):
                        if i!=rows and A[i,c]%P:
                            fac=A[i,c];A[i]=(A[i]-fac*A[rows])%P;b[i]=(b[i]-fac*b[rows])%P
                    piv.append(c);rows+=1
                    if rows==m:break
                # check consistency
                for i in range(rows,m):
                    if b[i]%P!=0:return None
                x=np.zeros(n,dtype=np.int64)
                for i in range(rows):x[piv[i]]=b[i]%P
                return x
            gam=solve_gf7(M.T,np.array([a,b],dtype=np.int64))
            if gam is None:continue
            beta=(gam@Nf)%P
            # normalize beta projective
            nz=next((x for x in beta if x%P),None)
            if nz is None:continue
            inv=pow(int(nz),-1,P);bn=tuple((beta*inv%P).tolist())
            if bn in seen:continue
            seen.add(bn)
            vals=(Dm@(beta%P))%P
            outside=float(p[(vals!=0)].sum());zero=float(p[(vals==0)].sum())
            funcs.append({'gamma':[int(a),int(b)],'outside_mass':outside,'zero_mass':zero,'vanishes_weight7_all':bool(np.all(vals[wt==7]==0)),'outside_weight7_mass':float(p[(wt==7)&(vals!=0)].sum())})
    funcs=sorted(funcs,key=lambda x:x['outside_mass'])
    res[name]={'D':len(D),'span_rank':full_basis_indices and len(rref_basis([Dm[i].tolist() for i in range(len(Dm))])[0]),'forced_weights_le6_span_rank':rforced,'quotient_dim':len(extra),'num_forced_compatible_functionals':len(funcs),'Bmax':Bmax,'forced_summary':{'forced_group_by_weight':{str(w):{'count':int(np.sum(wt==w)),'mass':float(p[wt==w].sum())} for w in sorted(set(wt.tolist())) if w<=6}},'min_outside_mass_forced_compatible':funcs[0]['outside_mass'] if funcs else None,'num_forced_compatible_outside_le_Bmax':sum(1 for f in funcs if f['outside_mass']<=Bmax),'functionals_sorted':funcs[:20],'all_weight7_zero_count':sum(1 for f in funcs if f['vanishes_weight7_all']),'note':'If outside mass >Bmax all forced-compatible beta excluded; weight7 robustness gap means not all weight7 rows can be assumed zero, but enumerating quotient functionals gives exact outside mass under forced low-weight rows.'}
print(json.dumps(res,indent=1)[:6000]);OUT.write_text(json.dumps({'results':res,'wall':time.time()-t0},indent=2)+'\n')
