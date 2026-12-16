import itertools, json, time
import sp_common as C
W=C.load_words(3); S=set(W); d=3; k=len(S)
def sub(x,dd): return tuple((x[i]-dd[i])%7 for i in range(d))
def add(x,dd): return tuple((x[i]+dd[i])%7 for i in range(d))
t0=time.time()
found=[]
for r in [4,5]:
    cnt=0
    for extra in itertools.combinations(W[1:], r-1):
        A=(W[0],)+extra
        B=S
        for a in A: B={x for x in B if sub(x,a) in S}
        if len(B)<2: continue
        U=set(B)
        for a in A: U |= {add(x,a) for x in B}
        if U==S: found.append((r,A)); break
        cnt+=1
    print('r',r,'tried',cnt,'found',len(found),'secs',round(time.time()-t0,1),flush=True)
print('found examples',found[:2])
