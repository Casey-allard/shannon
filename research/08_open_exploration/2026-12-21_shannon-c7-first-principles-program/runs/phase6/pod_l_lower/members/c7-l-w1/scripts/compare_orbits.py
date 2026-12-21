import re,json,sys,itertools
from qh_common import *
verts=verts2(); idx={v:i for i,v in enumerate(verts)}; S0set=S0(B_LINES[0])
def gl2():
    for a,b,c,d in itertools.product(range(7),repeat=4):
        if (a*d-b*c)%7!=0: yield (a,b,c,d)
def applyM(M,x):
    a,b,c,d=M; return ((a*x[0]+b*x[1])%7,(c*x[0]+d*x[1])%7)
stabs=[M for M in gl2() if {applyM(M,x) for x in S0set if x!=(0,0)}=={x for x in S0set if x!=(0,0)}]
perms=[]
for M in stabs:
    base=[idx[applyM(M,v)] for v in verts]
    for t in itertools.product(range(7),repeat=2):
        perms.append([idx[((verts[base[i]][0]+t[0])%7,(verts[base[i]][1]+t[1])%7)] for i in range(49)])
def canon(m):
    return min(tuple(m[p[i]] for i in range(49)) for p in perms)
# our orbits from log
ours=[]
for l in open('outputs/enum_orbits_m012.txt'):
    mm=re.match(r'orbit (\d+) m \[([^\]]+)\]',l)
    if mm: ours.append([int(x) for x in mm.group(2).split(',')])
w3=[]
for l in open('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase5/pod_l_lower/members/c7-l-w3/outputs/enumerate_m22_log.txt'):
    mm=re.match(r'orbit (\d+) m \[([^\]]+)\]',l)
    if mm: w3.append([int(x) for x in mm.group(2).split(',')])
co=set(canon(m) for m in ours); cw=set(canon(m) for m in w3)
print("our orbits",len(ours),"unique canon",len(co),"w3",len(w3),"unique canon",len(cw))
print("our subset of w3:",co<=cw,"intersection",len(co&cw),"w3 includes extra",len(cw-co))
print("duplicates in ours:",len(ours)-len(co),"duplicates in w3:",len(w3)-len(cw))
with open('outputs/compare_orbits.json','w') as f: json.dump({'our_count':len(ours),'our_unique':len(co),'w3_count':len(w3),'w3_unique':len(cw),'our_subset_of_w3':co<=cw,'intersection':len(co&cw),'w3_extra':len(cw-co)},f,indent=1)
