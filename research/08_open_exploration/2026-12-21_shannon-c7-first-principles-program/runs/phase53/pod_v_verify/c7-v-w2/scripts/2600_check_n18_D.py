import itertools,json,time
P=7
K15=[[6,4,4,0,0,3,1,4,0,2,0,6,0,0,0],[6,6,1,0,0,0,2,4,4,2,0,3,0,0,0],[0,0,0,0,0,1,0,0,3,0,0,2,0,0,0],[2,2,4,6,2,2,1,2,4,0,3,6,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,0,1,2,3]]
L=[1,2,3]; w=[5,5,2]
def K18(s): return [K15[i]+[(s[i]*w[j])%7 for j in range(3)] for i in range(5)]+[[0]*15+L]
def D_count(K):
 K=[[x%7 for x in row] for row in K]
 vecs=[]
 for d in itertools.product((-1,0,1),repeat=9):
  syn=tuple(sum((K[i][j]*d[j] for j in range(9)))%7 for i in range(6)); wt=sum(x!=0 for x in d); vecs.append((syn,wt))
 # left dict syn -> weight counts list 10
 from collections import defaultdict
 def count_side(off):
  dd=defaultdict(lambda:[0]*10)
  for d in itertools.product((-1,0,1),repeat=9):
   syn=tuple(sum((K[i][off+j]*d[j] for j in range(9)))%7 for i in range(6)); wt=sum(x!=0 for x in d); dd[syn][wt]+=1
  return dd
 t=time.time(); Lc=count_side(0); Rc=count_side(9); print("build",time.time()-t,"Lkeys",len(Lc),"Rkeys",len(Rc))
 wtc=[0]*19
 for syn,lc in Lc.items():
  rc=Rc.get(tuple((-x)%7 for x in syn))
  if rc:
   for a,na in enumerate(lc):
    if na:
     for b,nb in enumerate(rc):
      if nb: wtc[a+b]+=na*nb
 return wtc
if __name__=="__main__":
 for s in [[0,0,0,0,0],[0,0,0,0,2],[2,2,0,0,0],[3,6,0,3,0]]:
  t=time.time(); wtc=D_count(K18(s)); print(s,"D",sum(wtc),"hist",{i:n for i,n in enumerate(wtc) if n},"wall",round(time.time()-t,2),flush=True)
