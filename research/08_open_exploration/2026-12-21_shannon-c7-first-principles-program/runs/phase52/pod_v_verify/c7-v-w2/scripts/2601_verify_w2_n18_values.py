import itertools,math,time,json
from collections import defaultdict
P=7;u=1/(2*math.cos(math.pi/7));LN=math.log(1/u)
K15=[[6,4,4,0,0,3,1,4,0,2,0,6,0,0,0],[6,6,1,0,0,0,2,4,4,2,0,3,0,0,0],[0,0,0,0,0,1,0,0,3,0,0,2,0,0,0],[2,2,4,6,2,2,1,2,4,0,3,6,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,0,1,2,3]]
L=[1,2,3];w=[5,5,2]
def K18(s): return [K15[i]+[(s[i]*w[j])%7 for j in range(3)] for i in range(5)]+[[0]*15+L]
def D_pairs(K):
 K=[[x%7 for x in row] for row in K]
 def side(off):
  dd={}
  for d in itertools.product((-1,0,1),repeat=9):
   syn=tuple(sum(K[i][off+j]*d[j] for j in range(9))%7 for i in range(6)); wt=sum(x!=0 for x in d)
   dd.setdefault(syn,[]).append((d,wt))
  return dd
 Lc=side(0);Rc=side(9);out=[]
 for syn,ls in Lc.items():
  rs=Rc.get(tuple((-x)%7 for x in syn))
  if rs:
   for dl,wl in ls:
    for dr,wr in rs: out.append((dl+dr,wl+wr))
 return out
phi_cache={}
def phi(C):
    if C<=1/7+1e-14: return math.log(7)
    if C>=1-1e-14: return 0.0
    key=round(C,12)
    if key in phi_cache: return phi_cache[key]
    best=float('inf')
    for m in range(2,8):
        if m*C<1-1e-12: continue
        for k in range(1,m):
            d2=(m*C-1)/(k*(m-k))
            if d2<-1e-12: continue
            d=math.sqrt(max(0,d2)); a=(1-k*d)/m; b=a+d
            if a<-1e-12 or b>1+1e-12: continue
            a=max(a,0); b=min(b,1); H=0
            if b>0: H-=k*b*math.log(b)
            if a>0: H-=(m-k)*a*math.log(a)
            if H<best: best=H
    phi_cache[key]=best; return best
def evalD(D,wt,n=18):
 Z=sum(u**w for w in wt)
 p=[(tuple(x%7 for x in d),wtdeg) for d,wtdeg in D]
 E=sum((u**wtdeg/Z)*wtdeg for d,wtdeg in D);target=E*LN;Cfull=sum((u**wtdeg/Z)**2 for d,wtdeg in D)
 EC=[0.0]*n;El=[0.0]*n;Ep=[0.0]*n
 def rec(items,i,prob):
  if i>=n:return
  groups={}
  for d,wtdeg in items: groups.setdefault(d[i],[]).append((d,wtdeg))
  ws={a:sum(u**wtdeg for dd,wtdeg in its)/Z for a,its in groups.items()}
  tot=sum(ws.values())
  if tot<=0:return
  C=sum((x/tot)**2 for x in ws.values())
  EC[i]+=prob*C;El[i]+=prob*(-math.log(C));Ep[i]+=prob*phi(C)
  for a,its in groups.items():
   ww=ws[a]
   if ww>0: rec(its,i+1,prob*ww/tot)
 rec(p,0,1.0)
 return {'D':len(D),'E':E,'target':target,'Cfull':Cfull,'R2':sum(El)-target,'Rphi':sum(Ep)-target,'RJ':-sum(math.log(x) for x in EC)-target,'Rfull':-math.log(Cfull)-target}
if __name__=="__main__":
 tests=[[0,0,0,0,0],[0,0,0,0,2],[2,2,0,0,0],[3,6,0,3,0]]
 for s in tests:
  t=time.time();D=D_pairs(K18(s)); wt=[w for d,w in D]; res=evalD(D,wt,18); print(s,{k:(round(v,15) if isinstance(v,float) else v) for k,v in res.items()},"wall",round(time.time()-t,2),flush=True)
