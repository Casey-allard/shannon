import numpy as np, pathlib, time, json, sys
tri=[(k,(k+2)%7,(k+4)%7) for k in range(7)]
root=pathlib.Path('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough')
names=['d4_M108','d5_M367','d6_M1118','d7_M3686','d8_M12143']
seeds={}
for name in names:
    pts=[]
    for line in (root/'seeds'/f'{name}.txt').read_text().splitlines():
        line=line.strip()
        if not line or line.startswith('#'): continue
        pts.append(tuple(map(int,line.split())))
    seeds[name]=pts
def enum_weights(alpha):
    ws=[]; w=[0]*7
    def bt(i):
        if i==7:
            # pareto maximal check
            for b in range(7):
                w[b]+=1
                ok=True
                for T in tri:
                    if sum(w[j] for j in T)>alpha: ok=False;break
                w[b]-=1
                if ok: return
            ws.append(tuple(w)); return
        mx=alpha
        for T in tri:
            if i in T and all(j<=i for j in T):
                mx=min(mx,alpha-sum(w[j] for j in T if j!=i))
        for v in range(mx+1):
            w[i]=v; bt(i+1)
        w[i]=0
    bt(0)
    return ws
def exponent_counts(pts,d):
    cnt={}
    for p in pts:
        e=[0]*7
        for x in p: e[x]+=1
        cnt[tuple(e)]=cnt.get(tuple(e),0)+1
    return cnt
for alpha in [3,10]:
    t=time.time(); ws=enum_weights(alpha); print('alpha',alpha,'pareto',len(ws),'time',time.time()-t,flush=True)
    if alpha==10:
        W=np.array(ws,dtype=np.int64)
        print('total range',W.sum(1).min(),W.sum(1).max())
        for name in names:
            pts=seeds[name]; d=len(pts[0])
            cnt=exponent_counts(pts,d)
            E=np.array(list(cnt.keys()),dtype=np.int64) # K x7
            C=np.array(list(cnt.values()),dtype=np.float64)
            # powers per b: shape (7, maxexp+1, N)? memory big; compute monomials chunk by K loop
            N=len(W); K=len(E)
            best=-1; bestidx=[]
            # evaluate chunks
            for st in range(0,N,2000):
                wb=W[st:st+2000].astype(np.float64)
                # M n x K
                M=np.ones((len(wb),K),dtype=np.float64)
                for b in range(7):
                    ex=E[:,b]
                    pows=wb[:,b][:,None]**np.arange(0,d+1)[None,:]
                    M*=pows[:,ex]
                sc=M@C
                i=int(np.argmax(sc))
                if sc[i]>best: best=float(sc[i]); bestidx=[st+i]
                elif sc[i]==best: bestidx.append(st+i)
            print(name,'relax best W',best,'w',ws[bestidx[0]],'n_ties',len(bestidx),flush=True)
