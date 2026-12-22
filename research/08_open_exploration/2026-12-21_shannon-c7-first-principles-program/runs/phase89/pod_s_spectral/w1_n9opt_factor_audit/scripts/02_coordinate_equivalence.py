"""Find coordinate permutations mapping rowspaces among A/B/C."""
import itertools,json,os,time,numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
A=np.array([[1,4,0,5,0,6,1,3,1],[0,0,1,0,0,3,0,2,6],[0,0,0,0,1,3,5,6,4]],dtype=np.int64)%7
B=np.array([[1,4,0,5,0,6,1,6,4],[0,0,1,0,0,1,0,3,5],[0,0,0,0,1,4,2,4,6]],dtype=np.int64)%7
C=np.array([[1,0,4,5,0,6,1,6,4],[0,1,0,0,0,1,0,3,5],[0,0,0,0,1,4,2,4,6]],dtype=np.int64)%7
def find_perm(src,dst,piv=[0,2,4]):
 # src rowspace coordinate permuted by perm equals dst rowspace. Try all9! perms.
 t=time.time(); cnt=0
 for perm in itertools.permutations(range(9)):
  Sp=src[:,perm]; coeff=Sp[:,piv]; # residual rows: Sp - coeff@dst
  res=(Sp - coeff@dst)%7
  if not np.any(res):
   return {'found':True,'perm':list(perm),'seconds':round(time.time()-t,2),'tested':cnt+1}
  cnt+=1
 return {'found':False,'seconds':round(time.time()-t,2),'tested':cnt}
out={}
for nm,src,dst,piv in [('B_to_A',B,A,[0,2,4]),('C_to_A',C,A,[0,2,4]),('C_to_B',C,B,[0,2,4]),('B_to_A_pivB?',B,A,[0,2,4])]:
 out[nm]=find_perm(src,dst,piv); print(nm,out[nm],flush=True)
json.dump(out,open(os.path.join(OUT,'02_coordinate_equivalence.json'),'w'),indent=1)
