import time, json, numpy as np
from probe_hom import hom_count, cycle, comp, path, petersen, empty

C5=cycle(5); C7=cycle(7); C9=cycle(9); Pet=petersen()
K2=np.array([[False,True],[True,False]])
P6=path(6)
base={
 'K2':K2,'P6':P6,'C5':C5,'C7':C7,'Cbar7':comp(C7),'C9':C9,'Pet':Pet,
 'Kbar2':comp(K2),'Pbar6':comp(P6),'C9bar':comp(C9),'Petbar':comp(Pet),
}
names=list(base.keys())
out={}
for a in names:
    for b in names:
        if a==b: continue
        key=a+'->'+b
        try:
            c,t,nodes=hom_count(base[a],base[b],limit_seconds=25)
            out[key]=c
            print(f'{a:7s} -> {b:7s}: {c}  ({t:.3f}s, {nodes})', flush=True)
        except TimeoutError:
            out[key]=None
            print(f'{a:7s} -> {b:7s}: TIMEOUT', flush=True)
json.dump(out, open('probe_hom2_out.json','w'), indent=1, sort_keys=True)
