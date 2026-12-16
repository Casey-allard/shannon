import itertools, numpy as np
def cyc_dist(a,b):
    d=(a-b)%5; return min(d,5-d)
def cg(n,counts):
    letters=[]
    for i,c in enumerate(counts): letters += [i]*c
    words=sorted(set(itertools.permutations(letters)))
    N=len(words); ne=set()
    for i in range(N):
        for j in range(i+1,N):
            if not all(cyc_dist(words[i][t],words[j][t])<=1 for t in range(n)): ne.add((i,j))
    E=[(i,j) for i in range(N) for j in range(i+1,N) if (i,j) not in ne]
    return words,sorted(ne),E
# candidate Q fitting matrices lifted from F2 ones (all ones blocks)
cands={
 (0,0,1,1,1): [[1,0,1,0,0,0],[0,1,0,1,0,0],[1,0,1,0,0,0],[0,1,0,1,0,0],[0,0,0,0,1,1],[0,0,0,0,1,1]],
 (0,1,0,1,1): [[1,1,0,0,0,0],[1,1,0,0,0,0],[0,0,1,0,1,0],[0,0,0,1,0,1],[0,0,1,0,1,0],[0,0,0,1,0,1]],
}
for counts,M in cands.items():
    words,ne,E=cg(3,counts)
    # verify fitting
    for i in range(6):
        assert M[i][i]!=0
        for j in range(i+1,6):
            if (i,j) in ne: assert M[i][j]==0 and M[j][i]==0
    r=np.linalg.matrix_rank(np.array(M,dtype=float))
    print(counts,"Q rank",r,"OK")
    # also other type is a D5/isomorphism image? build all 6 types by letter relabel later
