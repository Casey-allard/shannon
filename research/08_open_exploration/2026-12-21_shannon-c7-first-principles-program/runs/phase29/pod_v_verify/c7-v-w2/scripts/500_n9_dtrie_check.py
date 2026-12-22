import itertools,math,sys
u=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u); ln=math.log(1/u)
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
   a=max(a,0); b=min(b,1); H=0.0
   if b>0: H-=k*b*math.log(b)
   if a>0: H-=(m-k)*a*math.log(a)
   if H<best: best=H
 phi_cache[key]=best; return best
def run(cols):
 G=[list(c) for c in cols] # 9x3 rows; K={G a}
 # hitting every nonzero a in F7^3
 hit=True; bad=None
 for a in itertools.product(range(7),repeat=3):
  if not any(a): continue
  v=[sum(G[i][j]*a[j] for j in range(3))%7 for i in range(9)]
  if not any(x in (3,4) for x in v): hit=False; bad=(a,v); break
 # D short orthogonal to all G columns: G^T d =0, d in {0,1,6}^9
 D=[]
 for d in itertools.product((0,1,6),repeat=9):
  if any(sum(G[i][j]*d[i] for i in range(9))%7 for j in range(3)): continue
  D.append(d)
 # note D includes0; weights u^wt(d) where wt number nonzero (entries 1/6)
 weights=[u**sum(1 for x in d if x) for d in D]; Z=sum(weights); q=[w/Z for w in weights]
 Ea=sum(qi*sum(1 for x in d if x) for qi,d in zip(q,D)); target=Ea*ln
 # trie weights by prefix
 nodes=[(d,qi) for d,qi in zip(D,q)]
 EC=[0.0]*9; Elog=[0.0]*9; Ephi=[0.0]*9
 def rec(i,items,prob):
  if i==9: return
  groups={}
  for idx,(d,qi) in enumerate(items): groups.setdefault(d[i],[]).append((d,qi))
  tot=sum(qi for arr in groups.values() for d,qi in arr)
  C=0.0
  for a,arr in groups.items():
   w=sum(qi for d,qi in arr); pr=w/tot; C+=pr*pr
  EC[i]+=prob*C; Elog[i]+=prob*(-math.log(C)); Ephi[i]+=prob*phi(C)
  for a,arr in groups.items():
   w=sum(qi for d,qi in arr)
   if i+1<9: rec(i+1,arr,w)
 rec(0,nodes,1.0)
 RJ=-sum(math.log(x) for x in EC)-target; R2=sum(Elog)-target; Rphi=sum(Ephi)-target
 HL=6*math.log(7)-9*math.log(theta)
 print("cols",cols); print("hit",hit,"bad",bad,"D_size",len(D),"Z",Z,"Ea",Ea,"target",target); print("EC",EC); print("RJ",RJ,"R2",R2,"Rphi",Rphi,"H-L",HL); print()
 return RJ,R2,Rphi
if __name__=="__main__":
 run([[4,1,1],[2,4,4],[6,5,5],[3,4,4],[0,4,4],[2,5,5],[2,2,3],[1,1,4],[3,6,4]])
 run([[5,3,1],[6,5,4],[3,6,2],[5,0,3],[1,3,0],[1,4,4],[6,2,0],[3,0,1],[2,0,0]])
 run([[0,0,3],[0,0,5],[0,0,6],[5,6,2],[1,4,6],[3,5,5],[2,3,6],[2,5,4],[4,3,6]])
