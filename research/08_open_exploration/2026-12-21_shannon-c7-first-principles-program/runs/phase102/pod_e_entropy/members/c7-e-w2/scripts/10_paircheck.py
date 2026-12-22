#!/usr/bin/env python3
import json,subprocess,itertools,sys
m=json.load(open('outputs/n30_factor_meta.json')); c=[m['B21'][i][13]%7 for i in range(13)]
base=0.51019044113343903; best=(base,None); cnt=0
for j,k in itertools.combinations(range(13),2):
    for vj in range(1,7):
        for vk in range(1,7):
            nc=c.copy(); nc[j]=(nc[j]+vj)%7; nc[k]=(nc[k]+vk)%7
            out=subprocess.run(['./outputs/eval','best']+[str(x) for x in nc],capture_output=True,text=True).stdout.strip()
            val=float(out.split('maxP1=')[1].split()[0]); cnt+=1
            if val>best[0]+1e-12:
                best=(val,nc.copy()); print('NEW BEST',val,nc,flush=True)
print('pairs',cnt,'best',best,'base',base)
