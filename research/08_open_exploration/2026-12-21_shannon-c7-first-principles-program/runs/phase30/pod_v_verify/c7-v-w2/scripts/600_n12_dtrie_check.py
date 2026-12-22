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
def run(cols,name):
 n=len(cols); k=len(cols[0]); G=[list(c) for c in cols]
 # hitting all nonzero a in F7^k
 hit=True; bad=None
 for a in itertools.product(range(7),repeat=k):
  if not any(a): continue
  v=[sum(G[i][j]*a[j] for j in range(k))%7 for i in range(n)]
  if not any(x in (3,4) for x in v): hit=False; bad=(a,v); break
 D=[]
 for d in itertools.product((0,1,6),repeat=n):
  if any(sum(G[i][j]*d[i] for i in range(n))%7 for j in range(k)): continue
  D.append(d)
 weights=[u**sum(1 for x in d if x) for d in D]; Z=sum(weights); q=[w/Z for w in weights]
 Ea=sum(qi*sum(1 for x in d if x) for qi,d in zip(q,D)); target=Ea*ln
 EC=[0.0]*n; Elog=[0.0]*n; Ephi=[0.0]*n
 def rec(i,items,prob):
  if i==n: return
  groups={}
  for d,qi in items: groups.setdefault(d[i],[]).append((d,qi))
  tot=sum(qi for arr in groups.values() for d,qi in arr)
  C=0.0
  for a,arr in groups.items():
   w=sum(qi for d,qi in arr); pr=w/tot; C+=pr*pr
  EC[i]+=prob*C; Elog[i]+=prob*(-math.log(C)); Ephi[i]+=prob*phi(C)
  for a,arr in groups.items():
   w=sum(qi for d,qi in arr)
   if i+1<n: rec(i+1,arr,w)
 rec(0,[(d,qi) for d,qi in zip(D,q)],1.0)
 RJ=-sum(math.log(x) for x in EC)-target; R2=sum(Elog)-target; Rphi=sum(Ephi)-target
 HL=(n*math.log(7)-n*math.log(theta)) if False else (n-k)*math.log(7)-n*math.log(theta)
 print(name,"n",n,"k",k,"hit",hit,"D",len(D),"Z",Z,"Ea",Ea,"target",target); print("  EC",EC); print("  R_J",RJ,"R2",R2,"R_phi",Rphi,"HminusL",HL); print()
 return R2,Rphi
if __name__=="__main__":
 # greedy334 from root: columns listed
 run([(2,6,2,3),(3,2,3,1),(1,3,1,5),(2,0,6,2),(1,5,2,3),(3,5,1,5),(2,5,1,0),(4,2,5,1),(1,0,1,6),(5,6,6,5),(4,5,5,6),(2,2,6,1)],"greedy334")
 # K*+K* direct: rows basis [K* in first6, K* in second6]; build G rows as columns of basis? G is 12x4 rows = coordinate functionals columns; for direct sum, first6 columns [4,2,1,4,3,0]? easier use known basis: K* span u=(4,2,1,4,3,0),v=(4,3,1,1,0,2); K*⊕K* basis in F7^12: (u,0),(v,0),(0,u),(0,v); coordinate functional rows are 12 rows: for each coordinate i, coefficients for 4 params: first block coordinates (u_i,v_i,0,0), second block (0,0,u_i,v_i). columns = those 12 triples.
 ustar=[4,2,1,4,3,0]; vstar=[4,3,1,1,0,2]
 cols1=[(ustar[i],vstar[i],0,0) for i in range(6)]+[(0,0,ustar[i],vstar[i]) for i in range(6)]
 run(cols1,"K*+K*")
 # w4 K*+line+line: basis K* in first6 plus line (1,2,3) in next3 and (1,2,3) in last3: params a,b,t,s; rows first6 (ustar,vstar,0,0), next3 (0,0,1,0) etc with line coords (1,2,3)
 line=[1,2,3]
 cols2=[(ustar[i],vstar[i],0,0) for i in range(6)]+[(0,0,line[i],0) for i in range(3)]+[(0,0,0,line[i]) for i in range(3)]
 run(cols2,"K*+line+line")
 # K6+K6: lead K span v1=(1,1,2,4,6,4),v2=(5,3,2,1,5,6)
 v1=[1,1,2,4,6,4]; v2=[5,3,2,1,5,6]
 cols3=[(v1[i],v2[i],0,0) for i in range(6)]+[(0,0,v1[i],v2[i]) for i in range(6)]
 run(cols3,"K6+K6")
 # n9shear+L3: n9 rows given basis [4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]; plus line (1,2,3) in last3 -> param4; coordinate functionals rows first9 (first3 params), last3 (0,0,0,line_i)
 b9=[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]
 cols4=[(b9[0][i],b9[1][i],b9[2][i],0) for i in range(9)]+[(0,0,0,line[i]) for i in range(3)]
 run(cols4,"n9shear+L3")
