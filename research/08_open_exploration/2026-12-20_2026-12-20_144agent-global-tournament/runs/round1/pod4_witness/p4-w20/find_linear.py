import numpy as np, itertools, json, time
# Search for systematic [5,3] F7-linear code with no nonzero codeword in {0,+-1}^5
# systematic generator G=[I3 | A], codeword (c, cA)
rng=np.random.default_rng(20261220)
# precompute ternary nonzero check
def good(A):
    # A 3x2 ints mod7. Iterate 342 nonzero c; compute last2 and check all 5 coords in {0,1,6}
    # vectorize over c
    cs=np.array([(a,b,c) for a in range(7) for b in range(7) for c in range(7) if (a,b,c)!=(0,0,0)],dtype=np.int64)
    last=(cs@A)%7
    full=np.concatenate([cs,last],axis=1)
    bad=np.all((full==0)|(full==1)|(full==6),axis=1)
    return not bool(np.any(bad))
t=time.time(); trials=0
while True:
    A=rng.integers(0,7,size=(3,2),dtype=np.int64)
    trials+=1
    if good(A):
        print('found trials',trials,'A=',A.tolist(),'time',round(time.time()-t,2)); break
    if trials>100000: print('none'); break
# build code
G=np.concatenate([np.eye(3,dtype=np.int64),A],axis=1)
codewords=[]
for c in itertools.product(range(7),repeat=3):
    v=(np.array(c,dtype=np.int64)@G)%7
    codewords.append(tuple(int(x) for x in v))
codewords=sorted(set(codewords))
print('size',len(codewords))
# save
with open('inputs/linear_d5_343.txt','w') as f:
    for v in codewords: f.write(' '.join(map(str,v))+'\n')
json.dump({'A':A.tolist(),'G':G.tolist(),'trials':trials},open('linear_d5_343_generator.json','w'),indent=2)
