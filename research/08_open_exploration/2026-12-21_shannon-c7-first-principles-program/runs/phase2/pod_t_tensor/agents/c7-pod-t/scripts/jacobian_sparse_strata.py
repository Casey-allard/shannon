#!/usr/bin/env python3
"""At w3 exact rational D4 certificate points, compute maps-only and combined
[deltaT in support subspace | maps] Jacobian ranks mod P, for phase-1 sparse
candidates.  Full combined rank 64 => submersion in (T in L, maps) => Q>=4 on
a nonempty Zariski-open dense subset of the sparse support stratum L."""
import sys, os, json, itertools
sys.dont_write_bytecode=True
from fractions import Fraction
import numpy as np
N=7; P=1000003
HERE=os.path.dirname(os.path.abspath(__file__))
CAMP=os.path.abspath(os.path.join(HERE,'..','..','..','..','..','..'))
W3=os.path.join(CAMP,'runs','phase1','pod_t_tensor','agents','c7-t-w3')
sys.path.insert(0,os.path.join(W3,'scripts'))
import w3p1_lib as L
import p1_candidates as PC

def fmod(f):
    if not isinstance(f,Fraction): f=Fraction(str(f))
    return (f.numerator%P)*pow(f.denominator%P,P-2,P)%P

def rank_mod(M,p=P):
    M=np.array(M,dtype=np.int64)%p; rows,cols=M.shape; r=0
    for c in range(cols):
        piv=None
        for i in range(r,rows):
            if M[i,c]%p: piv=i;break
        if piv is None: continue
        M[[r,piv]]=M[[piv,r]]; inv=pow(int(M[r,c])%p,p-2,p); M[r]=(M[r]*inv)%p
        for i in range(rows):
            if i!=r and M[i,c]%p: M[i]=(M[i]-M[i,c]*M[r])%p
        r+=1
        if r==rows: break
    return r

def ranks(T, maps):
    Tm=np.zeros((N,N,N),dtype=np.int64)
    for a in range(N):
        for b in range(N):
            for c in range(N):
                Tm[a,b,c]=fmod(T[a][b][c])
    A=np.array([[fmod(x) for x in row] for row in maps[0]],dtype=np.int64)
    B=np.array([[fmod(x) for x in row] for row in maps[1]],dtype=np.int64)
    C=np.array([[fmod(x) for x in row] for row in maps[2]],dtype=np.int64)
    # maps-only Jacobian 64x84
    J=np.zeros((64,84),dtype=np.int64)
    for row in range(4):
        for aa in range(N):
            R=np.einsum('jb,kc,bc->jk',B,C,Tm[aa]); col=row*N+aa
            for j in range(4):
                for k in range(4): J[row*16+j*4+k,col]=R[j,k]%P
    for row in range(4):
        for bb in range(N):
            R=np.einsum('ia,kc,ac->ik',A,C,Tm[:,bb,:]); col=28+row*N+bb
            for i in range(4):
                for k in range(4): J[i*16+row*4+k,col]=R[i,k]%P
    for row in range(4):
        for cc in range(N):
            R=np.einsum('ia,jb,ab->ij',A,B,Tm[:,:,cc]); col=56+row*N+cc
            for i in range(4):
                for j in range(4): J[i*16+j*4+row,col]=R[i,j]%P
    r_maps=rank_mod(J,P)
    # deltaT columns for support coords
    sup=[(a,b,c) for a in range(N) for b in range(N) for c in range(N) if T[a][b][c]!=0]
    D=np.zeros((64,len(sup)),dtype=np.int64)
    for col,(a,b,c) in enumerate(sup):
        D[:,col]=np.einsum('i,j,k->ijk',A[:,a],B[:,b],C[:,c]).reshape(-1)%P
    r_T=rank_mod(D,P)
    r_comb=rank_mod(np.concatenate([D,J],axis=1),P)
    return r_maps,r_T,r_comb,len(sup)

def main():
    cert=json.load(open(os.path.join(W3,'outputs','p1_d4_certificates.json')))
    cands=PC.get_candidates()
    out={}
    for name,c in cert['candidates'].items():
        if not c.get('plain_Q_ge_4_exact') or c.get('exact_D4_certificate') is None:
            continue
        if name not in cands:
            print('missing tensor',name); continue
        T,_=cands[name]
        maps=c['exact_D4_certificate']['maps_rational']
        rm,rt,rc,ns=ranks(T,maps)
        out[name]={'maps_only_rank':rm,'deltaT_support_rank':rt,'combined_rank':rc,'support_nonzero':ns,
                   'generic_on_stratum_proved':rc==64,'maps_only_full':rm==64}
        print(name,'maps_only',rm,'dT',rt,'combined',rc,'nnz',ns,flush=True)
    json.dump(out,open(os.path.join(HERE,'..','outputs','jacobian_sparse_strata.json'),'w'),indent=1)

if __name__=='__main__': main()
