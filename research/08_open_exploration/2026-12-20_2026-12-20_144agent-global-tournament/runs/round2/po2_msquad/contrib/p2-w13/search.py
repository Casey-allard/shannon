#!/usr/bin/env python3
from __future__ import annotations
import json, sys, time
from fractions import Fraction as F
import numpy as np
from explore import q_exact, strong

def load_connected():
    out=[]
    for n in range(1,6):
        for row in json.load(open(f'graphs_n{n}.json')):
            A=np.array(row['A'],dtype=bool)
            # connected?
            seen={0}; st=[0]
            while st:
                v=st.pop()
                for w in np.where(A[v])[0]:
                    w=int(w)
                    if w not in seen: seen.add(w); st.append(w)
            if len(seen)==n:
                out.append((n,int(row['edges']),F(row['q']),A))
    return out

def proj_simplex(v):
    # Duchi projection
    u=np.sort(v)[::-1]
    css=np.cumsum(u)-1
    ind=np.arange(1,len(v)+1)
    cond=u-css/ind>0
    rho=ind[cond][-1]
    theta=css[cond][-1]/rho
    return np.maximum(v-theta,0)

def q_numeric(M, restarts=20, iters=600, seed=0, extra=()):
    n=M.shape[0]
    rng=np.random.default_rng(seed)
    L=float(np.abs(M).sum(axis=1).max())  # safe step reciprocal for gradient 2M: eta=1/(2L)
    eta=1.0/(2.0*L)
    best=np.inf; bestx=None
    inits=[np.ones(n)/n]
    for S in extra:
        x=np.zeros(n); x[list(S)]=1.0/len(S); inits.append(x)
    for k in range(max(0,restarts-len(inits))):
        if k%3==0:
            a=rng.dirichlet(np.ones(n)*2.0)
        elif k%3==1:
            a=rng.dirichlet(np.ones(n)*0.3)
        else:
            a=rng.random(n); a/=a.sum()
        inits.append(a)
    for x in inits:
        x=np.asarray(x,dtype=float)
        last=1e9
        for it in range(iters):
            g=2.0*(M@x)
            xn=proj_simplex(x-eta*g)
            val=float(xn@M@xn)
            if it%50==0:
                if abs(last-val)<1e-14*max(1,val): x=xn; break
                last=val
            x=xn
        val=float(x@M@x)
        if val<best: best=val; bestx=x
    return best,bestx

if __name__=='__main__':
    gl=load_connected()
    print('connected graphs n<=5:',len(gl),[(g[0],g[1],str(g[2])) for g in gl[:10]])
    only4 = '--all' not in sys.argv
    pool=[g for g in gl if (g[0]<=4 or not only4)]
    results=[]
    t0=time.time()
    for i in range(len(pool)):
        ni,ei,qi,Ai=pool[i]
        for j in range(i,len(pool)):
            nj,ej,qj,Aj=pool[j]
            P=strong(Ai,Aj)
            M=np.eye(P.shape[0])+(4/7)*P.astype(float)
            best,x=q_numeric(M,restarts=12,iters=300,seed=i*100+j)
            ratio=best/float(qi*qj)
            results.append((ratio,best,float(qi*qj),i,j,ni,nj,ei,ej))
    results.sort()
    print('time',time.time()-t0,'pairs',len(results))
    for r in results[:20]:
        ratio,best,prod,i,j,ni,nj,ei,ej=r
        print('ratio %.9f qprod %.9f best %.9f n=(%d,%d) edges=(%d,%d) idx=(%d,%d)'%(ratio,prod,best,ni,nj,ei,ej,i,j))
    json.dump([{'ratio':r[0],'q_product':str(pool[r[3]][2]*pool[r[4]][2]),'q_numeric':r[1],'i':r[3],'j':r[4],'n':[r[5],r[6]],'edges':[r[7],r[8]]} for r in results[:50]],open('screen_results.json','w'),indent=1)
