import sys, os, json, itertools
sys.dont_write_bytecode=True
from fractions import Fraction
import numpy as np
N=7; P=1000003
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
# T4 from w4
d=json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','..','..','..','phase0','pod_t_tensor','agents','c7-t-w4','outputs','tensor_p3_rank4_Q4.json')))
# resolve path properly: this script is in runs/phase1/pod_t_tensor/agents/c7-pod-t/scripts
# go up 6 to campaign root? compute from __file__
import pathlib
here=os.path.dirname(os.path.abspath(__file__))
camp=os.path.abspath(os.path.join(here,'..','..','..','..','..','..'))
f=os.path.join(camp,'runs','phase0','pod_t_tensor','agents','c7-t-w4','outputs','tensor_p3_rank4_Q4.json')
d=json.load(open(f))
T=np.zeros((N,N,N),dtype=np.int64)
for t,val in d['nonzero_entries']:
    T[tuple(t)]=int(val)
print('T4 nnz',int(np.count_nonzero(T)),'diag',[int(T[v,v,v]) for v in range(N)])
# maps: A=B coordinate projection onto {0,2,4,6}
A=np.zeros((4,N),dtype=np.int64)
for i,v in enumerate([0,2,4,6]): A[i,v]=1
B=A.copy()
C=np.zeros((4,N),dtype=np.int64)
C[0,0]=1; C[0,1]=-1
C[1,2]=1; C[1,3]=-1
C[2,4]=1; C[2,5]=-1
C[3,5]=-1; C[3,6]=1
# check contraction
R=np.einsum('ia,jb,kc,abc->ijk',A,B,C,T)
print('contract diag',[int(R[i,i,i]) for i in range(4)],'offdiag max',int(np.max(np.abs(R-np.array([[[1 if i==j==k else 0 for k in range(4)] for j in range(4)] for i in range(4)])))))
# jacobian maps-only
def jac(A,B,C,T):
    J=np.zeros((64,84),dtype=np.int64)
    for row in range(4):
        for aa in range(N):
            Rr=np.einsum('jb,kc,bc->jk',B,C,T[aa]); col=row*N+aa
            for j in range(4):
                for k in range(4): J[row*16+j*4+k,col]=Rr[j,k]%P
    for row in range(4):
        for bb in range(N):
            Rr=np.einsum('ia,kc,ac->ik',A,C,T[:,bb,:]); col=28+row*N+bb
            for i in range(4):
                for k in range(4): J[i*16+row*4+k,col]=Rr[i,k]%P
    for row in range(4):
        for cc in range(N):
            Rr=np.einsum('ia,jb,ab->ij',A,B,T[:,:,cc]); col=56+row*N+cc
            for i in range(4):
                for j in range(4): J[i*16+j*4+row,col]=Rr[i,j]%P
    return J
J=jac(A,B,C,T)
print('maps-only rank at T4:',rank_mod(J,P))
# also with mode-1 projection / different maps maybe; report
