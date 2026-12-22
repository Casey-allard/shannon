# Independent recompute of n21 Base1 shear candidates from D9 syndrome groups and full prefix trie.
import itertools,math,json,os,time
u=1/(2*math.cos(math.pi/7)); ln=math.log; ln1u=ln(1/u)
K9=[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]
def enc3(a): return ((a[0]*7+a[1])*7+a[2])
groups={i:[] for i in range(343)}
for d in itertools.product((0,1,6),repeat=9):
 s=tuple(sum(K9[r][j]*d[j] for j in range(9))%7 for r in range(3)); groups[enc3(s)].append(d)
D0=groups[0]; V=(1,1,6); nV=(6,6,1)
cache={}
def phi(C):
 if C<=1/7+1e-14: return ln(7)
 if C>=1-1e-14: return 0.0
 key=round(C,13)
 if key in cache: return cache[key]
 best=1e9
 for m in range(2,8):
  if m*C<1-1e-12: continue
  for k in range(1,m):
   d2=(m*C-1)/(k*(m-k))
   if d2<-1e-12: continue
   d=math.sqrt(max(0,d2)); a=(1-k*d)/m; b=a+d
   if a<-1e-12 or b>1+1e-12: continue
   a=max(a,0.0); b=min(b,1.0); H=0.0
   if b>0: H-=k*b*ln(b)
   if a>0: H-=(m-k)*a*ln(a)
   best=min(best,H)
 cache[key]=best; return best
def stats(D):
 D=list(D); wt=[sum(x!=0 for x in d) for d in D]; w=[u**k for k in wt]; Z=sum(w); q=[x/Z for x in w]; E=sum(p*k for p,k in zip(q,wt)); target=E*ln1u; Cfull=sum(p*p for p in q); Rfull=-ln(Cfull)-target
 EC=[0.0]*21; El=[0.0]*21; Ep=[0.0]*21
 def rec(i,ids,prob):
  if i==21 or len(ids)==0: return
  g={}
  for j in ids: g.setdefault(D[j][i],[]).append(j)
  ws=[sum(q[j] for j in a) for a in g.values()]; tot=sum(ws)
  if tot<=0: return
  Cc=sum((x/tot)**2 for x in ws); EC[i]+=prob*Cc; El[i]+=prob*(-ln(Cc)); Ep[i]+=prob*phi(Cc)
  for a,x in zip(g.values(),ws):
   if x>0: rec(i+1,a,prob*x/tot)
 rec(0,list(range(len(D))),1.0)
 R2=sum(El)-target; Rphi=sum(Ep)-target; RJ=-sum(ln(x) for x in EC)-target
 return dict(D=len(D),Z=Z,Ea=E,target=target,Cfull=Cfull,R2=R2,Rphi=Rphi,RJ=RJ,Rfull=Rfull,EC=EC)
def recompute(s):
 sA=enc3(s[:3]); sB=enc3(s[3:]); nA=enc3(tuple((-x)%7 for x in s[:3])); nB=enc3(tuple((-x)%7 for x in s[3:]))
 D=[]
 for a in D0:
  for b in D0: D.append(a+b+(0,0,0))
 for a in groups[nA]:
  for b in groups[nB]: D.append(a+b+V)
 for a in groups[sA]:
  for b in groups[sB]: D.append(a+b+nV)
 return stats(D)
out={}
for s in [(0,0,0,0,0,0),(3,5,1,0,0,0),(1,2,5,0,0,0),(0,0,0,2,0,0),(1,1,0,1,2,2)]:
 t=time.time(); r=recompute(s); out[str(s)]=r; print(s,'D',r['D'],'R2',r['R2'],'Rphi',r['Rphi'],'RJ',r['RJ'],'Rfull',r['Rfull'],'sec',round(time.time()-t,2),flush=True)
with open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),'outputs','independent_n21_recompute.json'),'w') as f: json.dump(out,f,indent=1)
