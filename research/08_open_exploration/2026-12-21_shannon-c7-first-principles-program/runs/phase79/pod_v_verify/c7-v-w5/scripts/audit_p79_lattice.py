import numpy as np,itertools,math,json,os
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'verify_lib_ref.py')).read().split("from collections import Counter")[0])
from collections import Counter
K21=[[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,2],[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,1,0,0,0,0,5],[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],[0,0,0,0,1,0,0,0,0,5,0,0,4,0,0,5,6,1,0,0,0],[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,2,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]]
K6=[[1,0,3,4,6,2],[0,1,0,3,2,0]]
K12=[[1,0,0,0,2,2,0,0,0,3,0,0],[0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]]
K15=[[1,0,0,3,4,0,0,1,0,0,2,0,1,0,0],[0,1,0,2,0,0,0,3,0,0,0,0,6,0,3],[0,0,1,0,0,0,2,0,0,0,0,5,0,3,0],[0,0,0,0,0,1,0,0,5,0,5,3,0,0,0],[0,0,0,0,0,0,0,0,0,1,0,0,5,0,3]]
K18=[[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0],[0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0],[0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0],[0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5],[0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3],[0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0]]
Kline=[[1,2,3]]
def blockdiag(Ks):
 n=sum(len(k[0]) for k in Ks); out=[]; off=0
 for K in Ks:
  w=len(K[0]); out += [[0]*off+r+[0]*(n-off-w) for r in K]; off+=w
 return out
out={'factors':{}}
for name,K in [('line3',Kline),('n6best',K6),('n12D153',K12),('n15D563',K15),('n18D2069',K18),('n21D7721',K21)]:
 R,piv,rank=rref(K); rr,total,bad=brutehit(K); DD=mitm_D(K); m=trie_metrics(K,DD); hist=dict(sorted(Counter(int(np.sum(d!=0)) for d in DD).items())); print('FACTOR',name,'n',len(K[0]),'rank',rank,'piv',piv,'brute',total,'bad',bad,'D',len(DD),'hist',hist); print(' metrics',{k:m[k] for k in ['Z','Ea','target','Cfull','R2','Rphi','RJ','Rfull','HminusL']}); print(' EC',m['EC'])
 out['factors'][name]={'K':K,'n':len(K[0]),'rank':rank,'pivots':piv,'brute_nonzero':total,'hitting_bad':bad,'D':len(DD),'hist':hist,'metrics':m}
# n24 direct verify blockdiag(K21,line)
K24=blockdiag([K21,Kline]); R24,piv24,r24=rref(K24); rr,t24,b24=brutehit(K24); D24=mitm_D(K24); m24=trie_metrics(K24,D24); hist24=dict(sorted(Counter(int(np.sum(d!=0)) for d in D24).items())); print('DIRECT n24 rank',r24,'piv',piv24,'brute',t24,'bad',b24,'D',len(D24),'hist',hist24); print(' n24 metrics',{k:m24[k] for k in ['Z','Ea','target','Cfull','R2','Rphi','RJ','Rfull','HminusL']}); print(' n24 EC',m24['EC'])
out['direct_n24']={'K':K24,'n':24,'rank':r24,'pivots':piv24,'brute_nonzero':t24,'hitting_bad':b24,'D':len(D24),'hist':hist24,'metrics':m24}
def product(label,names):
 fs=[out['factors'][nm] for nm in names]; n=sum(f['n'] for f in fs); r=sum(f['rank'] for f in fs); D=math.prod(f['D'] for f in fs); hist=Counter({0:1})
 for f in fs:
  hh=Counter()
  for a,ca in hist.items():
   for b,cb in f['hist'].items():
    if isinstance(b,str): b=int(b)
    hh[a+b]+=ca*cb
  hist=hh
 hist=dict(sorted(hist.items())); EC=sum((f['metrics']['EC'] for f in fs),[]); El=sum((f['metrics']['Elog'] for f in fs),[]); Ep=sum((f['metrics']['Ephi'] for f in fs),[]); Ea=sum(f['metrics']['Ea'] for f in fs); target=sum(f['metrics']['target'] for f in fs); Z=math.prod(f['metrics']['Z'] for f in fs); Cfull=math.prod(f['metrics']['Cfull'] for f in fs); R2=sum(El)-target; Rphi=sum(Ep)-target; RJ=-sum(math.log(x) for x in EC)-target; Rfull=-math.log(Cfull)-target; HminusL=math.log(Z); m={'Z':Z,'Ea':Ea,'target':target,'Cfull':Cfull,'R2':R2,'Rphi':Rphi,'RJ':RJ,'Rfull':Rfull,'HminusL':HminusL,'EC':EC,'Elog':El,'Ephi':Ep}; add={k:sum(f['metrics'][k] for f in fs) for k in ['Ea','target','R2','Rphi','RJ','Rfull','HminusL']}; add['Cfull']=Cfull;add['Z']=Z; print('PRODUCT',label,names,'n',n,'rank',r,'D',D,'hist_sum',sum(hist.values())); print(' metrics',{k:m[k] for k in ['Z','Ea','target','Cfull','R2','Rphi','RJ','Rfull','HminusL']}); print(' additive diffs',{k:m[k]-add[k] for k in add}); dd=dict(hist)
 return {'label':label,'factors':names,'n':n,'rank':r,'D':D,'hist':dd,'metrics':m,'additive':add,'diffs':{k:m[k]-add[k] for k in add}}
prods={}
for lab,names in [('n24',[ 'n21D7721','line3']),('n27',['n21D7721','n6best']),('n33',['n21D7721','n12D153']),('n36',['n21D7721','n15D563']),('n39',['n21D7721','n18D2069']),('n42',['n21D7721','n21D7721']),('n45',['n21D7721','n21D7721','line3']),('n48',['n21D7721','n21D7721','n6best']),('n45alt_n24plus21',['n21D7721','n24']),('n48alt_24plus24',['n24','n24'])]:
 if names==['n21D7721','n24']:
  # use direct n24 metrics as factor for alt
  out['factors']['n24']={'K':K24,'n':24,'rank':r24,'D':len(D24),'hist':hist24,'metrics':m24,'pivots':piv24,'brute_nonzero':t24,'hitting_bad':b24}
 if names==['n24','n24'] and 'n24' not in out['factors']:
  out['factors']['n24']={'K':K24,'n':24,'rank':r24,'D':len(D24),'hist':hist24,'metrics':m24,'pivots':piv24,'brute_nonzero':t24,'hitting_bad':b24}
 prods[lab]=product(lab,names)
out['products']=prods
json.dump(out,open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),'outputs','independent_phase79_lattice.json'),'w'),indent=1)
