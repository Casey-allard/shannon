import sys,os,json,itertools
sys.dont_write_bytecode=True
import numpy as np
N=7; P=1000003
HERE=os.path.dirname(os.path.abspath(__file__))
O=[tuple(t) for t in json.load(open(os.path.join(HERE,'..','outputs','coord_blocking_escape_P3.json')))['O']]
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

def try_partition(blocks):
    # A=B block indicator 4x7, rows blocks (must be 4 blocks, some may empty? use 4 nonempty)
    A=np.zeros((4,N),dtype=np.int64)
    for i,B in enumerate(blocks):
        for v in B: A[i,v]=1
    # For each k in 0..3: unknown C[k,:] (7 vars); equations (i,j): sum_c N[i,j,c] C[k,c] = delta_{ik}delta_{jk}
    # N[i,j,c]=sum_{a in block_i,b in block_j} T[a,b,c]
    Nm=np.zeros((16,7),dtype=np.int64)
    for i in range(4):
        for j in range(4):
            for c in range(N):
                s=0
                for a in blocks[i]:
                    for b in blocks[j]:
                        s+=T[a,b,c]
                Nm[i*4+j,c]=s%P
    # check for all k target in colspace
    for k in range(4):
        tvec=np.zeros(16,dtype=np.int64); tvec[k*4+k]=1
        aug=np.concatenate([Nm,tvec.reshape(-1,1)],axis=1)
        if rank_mod(aug,P)!=rank_mod(Nm,P):
            return False,None
    return True,Nm

# enumerate partitions of 7 into 4 nonempty unlabeled blocks; need ordered? A rows labeled by blocks; unordered enough since target symmetric? target D4 indices depend on ordering of blocks; row ordering matters! enumerate ordered: choose nonempty disjoint blocks covering; equivalent surjections from 7 to 4 up to? Let's enumerate set partitions and all 4! permutations would be expensive; but ordered assignment affects which k condition; check all assignments via permutations of blocks maybe.
def partitions_into(n,k):
    if k==1: yield [tuple(range(n))]; return
    # restricted growth strings
    def rec(i,blocks):
        if i==n:
            if len(blocks)==k: yield [tuple(b) for b in blocks]
            return
        for bi in range(len(blocks)):
            blocks[bi].append(i)
            yield from rec(i+1,blocks)
            blocks[bi].pop()
        if len(blocks)<k:
            blocks.append([i])
            yield from rec(i+1,blocks)
            blocks.pop()
    yield from rec(0,[])

found=[]
for blocks in partitions_into(7,4):
    # try all permutations of blocks (ordered)
    for perm in itertools.permutations(range(4)):
        B=[blocks[p] for p in perm]
        ok,Nm=try_partition(B)
        if ok:
            found.append((B,perm)); break
    if found: break
print('partition count',sum(1 for _ in partitions_into(7,4)),'found',len(found))
if found:
    print('blocks',found[0])
    json.dump({'blocks':[list(b) for b in found[0][0]]},open(os.path.join(HERE,'..','outputs','block_ansatz_O7.json'),'w'),indent=1)
