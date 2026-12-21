import sys,os,json,itertools,random,time
sys.dont_write_bytecode=True
import numpy as np
N=7; P=1000003
HERE=os.path.dirname(os.path.abspath(__file__))
CAMP=os.path.abspath(os.path.join(HERE,'..','..','..','..','..','..'))
# O34 tensor (w4 phase1 sparse77_tensors.json)
d=json.load(open(os.path.join(CAMP,'runs/phase1/pod_t_tensor/agents/c7-t-w4/outputs/sparse77_tensors.json')))
O=[tuple(t) for t in d['O34']]
T=np.zeros((N,N,N),dtype=np.int64)
for v in range(N): T[v,v,v]=1
for t in O: T[t]=1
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
def gen_parts():
    res=[]
    def rec(i,blocks):
        if i==N:
            if len(blocks)==4: res.append(tuple(tuple(b) for b in blocks))
            return
        for bi in range(len(blocks)):
            blocks[bi].append(i); rec(i+1,blocks); blocks[bi].pop()
        if len(blocks)<4:
            blocks.append([i]); rec(i+1,blocks); blocks.pop()
    rec(0,[]); return res
parts=gen_parts()
print('partitions',len(parts))
# precompute indicator matrices A[P] 4x7 and block sums using matrix ops
As=[]
for b in parts:
    A=np.zeros((4,N),dtype=np.int64)
    for i,bl in enumerate(b):
        for v in bl: A[i,v]=1
    As.append(A)
def check(PA,PB):
    A=As[PA]; B=As[PB]
    M=np.einsum('ia,jb,abc->ijc',A,B,T)%P  # 4x4x7
    Nm=M.reshape(16,7)
    rN=rank_mod(Nm)
    for k in range(4):
        tv=np.zeros(16,dtype=np.int64); tv[k*4+k]=1
        rA=rank_mod(np.concatenate([Nm,tv.reshape(-1,1)],axis=1))
        if rA!=rN: return False
    return True
t0=time.time(); rng=random.Random(12345); tested=0; found=None
# random sample ordered pairs (including equal)
for trial in range(3000):
    a=rng.randrange(len(parts)); b=rng.randrange(len(parts))
    tested+=1
    if check(a,b): found=(a,b); print('FOUND',a,b,parts[a],parts[b]); break
print('tested',tested,'found',found,'time',round(time.time()-t0,1))
if found:
    json.dump({'pa':list(parts[found[0]]),'pb':list(parts[found[1]])},open(os.path.join(HERE,'..','outputs','pair_block_O34.json'),'w'),indent=1)
