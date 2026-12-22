#!/usr/bin/env python3
"""Phase 70: n18 D2069 structure facts + additive factor-lattice landscape n18..n30 with N=n18new."""
import itertools,json,math,os
OUT=os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),'outputs');os.makedirs(OUT,exist_ok=True)
ln7=math.log(7)
N={'name':'N=n18new','n':18,'Rphi':0.8201487036600299,'R2':0.5210083565049737,'D':2069,'Rfull':-0.3661345472349429,'RJ':0.3715502260715797,'target':3.7450739710074648,'logZ':math.log(5.836946568352741)}
B={'name':'B=n15D563','n':15,'Rphi':0.6874849560509868,'R2':0.425035448063415,'D':563,'Rfull':-0.27497497505775}
A={'name':'A=n12new','n':12,'Rphi':0.5590882802896164,'R2':0.3340663669789663,'D':153,'Rfull':-0.1444046802902026}
C={'name':'C=n9C1','n':9,'Rphi':0.429682791149131,'R2':0.2614514876514813,'D':41,'Rfull':-0.047144442520558}
F={'name':'F=n6min','n':6,'Rphi':0.2968474043413578,'R2':0.17195478994956304,'D':11}
L={'name':'L=H3','n':3,'Rphi':0.1524906629536501,'R2':0.08125121108865319,'D':3,'Rfull':0.08125121108865319}
factors={'N':N,'B':B,'A':A,'C':C,'F':F,'L':L}
for nm,f in factors.items():f['per_symbol']=f['Rphi']/f['n']
def add(names):
 r={'name':'+'.join(names),'n':0,'D':1,'Rphi':0.0,'R2':0.0}
 for nm in names:
  f=factors[nm];r['n']+=f['n'];r['D']*=f['D'];r['Rphi']+=f['Rphi'];r['R2']+=f['R2'];r['per_symbol']=r['Rphi']/r['n']
 return r
combos=[]
for kN in range(0,2):
 for kB in range(0,3):
  for kA in range(0,3):
   for kC in range(0,2):
    for kF in range(0,3):
     for kL in range(0,4):
      if kN+kB+kA+kC+kF+kL==0:continue
      n=18*kN+15*kB+12*kA+9*kC+6*kF+3*kL
      if n<18 or n>30:continue
      names=[]
      for nm,k in [('N',kN),('B',kB),('A',kA),('C',kC),('F',kF),('L',kL)]:
       if k:names+=[nm]*k
      combos.append(add(names))
combos.sort(key=lambda r:r['Rphi'])
# Iq
IqN=12*ln7-N['logZ']-N['target'];ratioN=IqN/N['Rphi']
out={'factors':factors,'combos_sorted':combos,'n18_facts':{'D':2069,'rank':6,'pivots':[0,1,2,3,5,9],'rankA9':5,'rankB9':6,'MI_over_ln7':5,'zero_columns':0,'hitting_nonzero':117648,'hitting_bad':0,'hist':{'0':1,'3':2,'4':4,'5':12,'6':16,'7':38,'8':68,'9':100,'10':152,'11':184,'12':274,'13':412,'14':414,'15':262,'16':104,'17':24,'18':2},'Z':5.836946568352741,'Rphi':N['Rphi'],'R2':N['R2'],'RJ':N['RJ'],'Rfull':N['Rfull'],'Ea':6.359843424194515,'target':N['target'],'Cfull':0.03408358381113028,'gap':N['Rphi']-N['R2']},'IqN':{'Iq':IqN,'ratio':ratioN},'known_bstar_margins':{'B':0.542727519317685,'C':0.4168408796,'A':0.45825476804553533,'L':0.15248512629195493}}
with open(os.path.join(OUT,'01_landscape.json'),'w') as f:json.dump(out,f,indent=2)
for n in [18,21,24,27,30]:
 xs=[c for c in combos if c['n']==n];print('\nn',n,'count',len(xs));[print(c['name'],round(c['Rphi'],12),c['D'],round(c['per_symbol'],9),round(c['R2'],12)) for c in xs[:7]]
print('IqN',IqN,ratioN);print('factors per',[(nm,round(f['per_symbol'],9)) for nm,f in factors.items()])
