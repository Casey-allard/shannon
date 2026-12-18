import json
p='/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/coding_hierarchy/n2_repdata.json'
d=json.load(open(p))
dim=d['G_dims']; br=d['branch']
for E in d['H_names']:
    b=br[E]
    tot=sum(dim[k]*v for k,v in b.items())
    print(E,'dimE',d['H_dims'][E],'sum dim*mult=',tot,'expected dimE*49=',d['H_dims'][E]*49,
          'max mult',max(b.values()),'n>1',sum(1 for v in b.values() if v>1))
print('E=triv mult values:',sorted(br['triv'].values(),reverse=True))
print('E=std mult>1:',[(k,v) for k,v in br['std'].items() if v>1])
print('check all H data H_idx',d['H_idx'])
