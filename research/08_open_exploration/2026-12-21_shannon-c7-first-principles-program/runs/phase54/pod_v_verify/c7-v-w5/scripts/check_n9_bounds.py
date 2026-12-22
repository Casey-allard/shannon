# Independent n9 C1 uniform-crystal conditional trie for corrected G bound.
import itertools,math,json,os
u=1/(2*math.cos(math.pi/7)); K=[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]
D=[x for x in itertools.product((0,1,6),repeat=9) if all(sum(K[r][j]*x[j] for j in range(9))%7==0 for r in range(3))]
wt=[sum(z!=0 for z in x) for x in D]; Z=sum(u**w for w in wt); q=[u**w/Z for w in wt]; E=sum(p*w for p,w in zip(q,wt)); target=E*math.log(1/u)
EC=[]; Elog=[]; Ephi=[]
for i in range(9):
 g={}
 for p,x in zip(q,D): g.setdefault(x[:i],{}).setdefault(x[i],0.0); g[x[:i]][x[i]]+=p
 ec=en=ep=0.0
 for kk,mp in g.items():
  tot=sum(mp.values()); cc=sum((v/tot)**2 for v in mp.values()); ec+=tot*cc; en+=tot*(-math.log(cc))
  best=1e9
  for m in range(1,8):
   if m*cc<1-1e-12: continue
   if abs(cc-1/m)<1e-12: best=min(best,math.log(m))
   for k in range(1,m):
    va=cc/m-1/(m*m)
    if va<0: continue
    d=math.sqrt(va/((k/m)*(1-k/m))); b=1/m+(1-k/m)*d; a=1/m-(k/m)*d
    H=-(k*b*math.log(b) if b>0 else 0)-((m-k)*a*math.log(a) if a>0 else 0); best=min(best,H)
  ep+=tot*best
 EC.append(ec); Elog.append(en); Ephi.append(ep)
R2=sum(Elog)-target; Rphi=sum(Ephi)-target; Cfull=sum(p*p for p in q); Rfull=-math.log(Cfull)-target; RJ=-sum(math.log(c) for c in EC)-target
al=-.8025; be=2.4934; G=al*sum(Elog)+be*sum(1-c for c in EC)-target
out=dict(D=len(D),Z=Z,Ea=E,target=target,EC=EC,Elog=Elog,Ephi=Ephi,R2=R2,RJ=RJ,Rphi=Rphi,Rfull=Rfull,sumElog=sum(Elog),sumEC=sum(EC),G_candidate=G,margin_candidate=Rphi-G)
print(json.dumps(out,indent=1))
with open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),'outputs','independent_n9_C1_corrected.json'),'w') as f: json.dump(out,f,indent=1)
