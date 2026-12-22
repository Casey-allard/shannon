#!/usr/bin/env python3
"""Phase-49 w1: locate/verify current Rphi minimizers n6,n9,n12,n15,n18,n21;
extract all conditional prefix states (support, assigned/sorted probabilities,
C,Ephi,EL,EH) from D-trie; classify shapes; count transitions."""
import sys,os,json,math,time,itertools
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from collections import defaultdict,Counter
from phi_collision import phi
from entropy_lib import OUT
from trie21 import trie_eval, build_D_mitm
u=1/(2*math.cos(math.pi/7)); ln1u=math.log(1/u)
# current minimizers
K6=[[1,0,3,4,6,2],[0,1,0,3,2,0]] # Phase27 random_296 n6 Rphi min
K9=[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]] # C1 n9 Rphi best
K12p29=[[6,4,0,3,0,0,1,4,4,2,0,6],[6,6,4,0,0,0,2,4,1,2,0,3],[0,0,3,1,0,0,0,0,0,0,0,2],[2,2,4,2,1,2,1,2,4,0,3,6]]
order12=[0,1,8,4,5,2,3,6,7,9,10,11]
K12=[[row[order12[j]] for j in range(12)] for row in K12p29]
L3=[1,2,3]
def pad(rows,off,n): return [list(r) for r in rows]+[[0]*off+list(r) for r in rows] if False else None
def block(parts):
    n=sum(len(p[0]) for p in parts); rows=[]
    off=0
    for K in parts:
        w=len(K[0])
        for r in K: rows.append([0]*off+list(r)+[0]*(n-off-w))
        off+=w
    return rows
K15=block([K6,K9]); K18=block([K9,K9]); K21=block([K9,K9,[L3]])
points=[('n6',K6),('n9',K9),('n12',K12),('n15',K15),('n18',K18),('n21',K21)]
def extract(name,K,n):
    Draw,Z,tD,ene=build_D_mitm(K,n); items=[(tuple(int(x) for x in d),float(w)) for d,w in Draw]
    # verify Ea target
    base=trie_eval(name,K,n,check_hit=False)
    rows=[]; trans=Counter(); pats=Counter(); pat_weight=Counter(); pat_rphi=Counter()
    depth_stats=defaultdict(lambda: {'states':0,'weight':0.0,'Ephi_raw':0.0,'EL_raw':0.0,'EH_raw':0.0,'EC_raw':0.0})
    # shape counts etc
    def rec(its,depth,den,prefix):
        groups={}
        for d,w in its:
            z=d[depth]; groups.setdefault(z,[]).append((d,w))
        zmass={z:sum(w for d,w in sub) for z,sub in groups.items()}
        supp=tuple(sorted(zmass.keys())); qvals=[zmass[z]/den for z in supp]
        C=sum(v*v for v in qvals); H=-sum(v*math.log(v) for v in qvals if v>0); ph=phi(C); wt=den/Z
        pat_assigned=tuple(round(zmass[z]/den,12) for z in supp); pat_sorted=tuple(sorted([round(v,12) for v in qvals],reverse=True))
        key=(depth,supp,pat_sorted); recd={'depth':depth,'support_size':len(supp),'support':supp,'q':[float(v) for v in qvals],'C':float(C),'H':float(H),'phi':float(ph),'weight':float(wt),'EL':float(-math.log(C)),'EH':float(H)}
        rows.append(recd); pats[(len(supp),pat_sorted)]+=1; pat_weight[(len(supp),pat_sorted)]+=wt; pat_rphi[(len(supp),pat_sorted)]+=wt*ph
        ds=depth_stats[depth]; ds['states']+=1; ds['weight']+=wt; ds['Ephi_raw']+=wt*ph; ds['EL_raw']+=wt*(-math.log(C)); ds['EH_raw']+=wt*H; ds['EC_raw']+=wt*C
        # recurse
        children=[]
        for z,sub in groups.items():
            if depth<n-1:
                rec(sub,depth+1,zmass[z],prefix+(z,)); children.append((depth+1,z))
        return
    # to count transitions need state type parent to child; easiest second pass with ids? We'll collect rows and later group by (depth,support,q) not track parent; instead modify separately below
    rec(items,0,Z,())
    # transitions: build trie again with parent type key to child type key
    def rec2(its,depth,den,parent_id=None):
        groups={}
        for d,w in its:
            z=d[depth]; groups.setdefault(z,[]).append((d,w))
        zmass={z:sum(w for d,w in sub) for z,sub in groups.items()}; supp=tuple(sorted(zmass.keys())); qv=[zmass[z]/den for z in supp]; pat=tuple(sorted([round(v,12) for v in qv],reverse=True));
        typ=(len(supp),pat)
        if parent_id is not None: trans[(parent_id,typ)]+=1
        if depth<n-1:
            for z,sub in groups.items(): rec2(sub,depth+1,zmass[z],typ)
    rec2(items,0,Z,None)
    target=base['target']; Rphi=base['R_phi']; R2=base['R2']
    return {'name':name,'n':n,'K':K,'base':{k:base[k] for k in ['D_size','Ea','target','C_full','R_J','R2','R_phi','R_full','HminusL']},'rows_count':len(rows),'depth_stats':{str(k):{kk:float(vv) if kk!='states' else int(vv) for kk,vv in v.items()} for k,v in sorted(depth_stats.items())},'patterns':[{'support_size':int(k[0]),'pattern':[float(x) for x in k[1]],'count':int(v),'weight':float(pat_weight[k]),'Ephi_raw':float(pat_rphi[k])} for k,v in sorted(pats.items(),key=lambda kv:(-kv[1],kv[0]))], 'transitions':[{'parent_size':int(k[0][0]),'parent_pattern':[float(x) for x in k[0][1]],'child_size':int(k[1][0]),'child_pattern':[float(x) for x in k[1][1]],'count':int(v)} for k,v in trans.items()], 'rows_sample':rows[:10]}
def main():
    t0=time.time(); out={}
    for name,K in points:
        n=len(K[0]); tt=time.time(); info=extract(name,K,n); info['extract_wall']=round(time.time()-tt,2); out[name]=info
        b=info['base']; print(name,'D',b['D_size'],'R2',round(b['R2'],12),'Rphi',round(b['R_phi'],12),'RJ',round(b['R_J'],12),'Rfull',round(b['R_full'],12),'HL',round(b['HminusL'],12),'states',info['rows_count'],'patterns',len(info['patterns']),'wall',info['extract_wall'],flush=True)
        print(' top patterns:',[(p['support_size'],p['pattern'],p['count'],round(p['Ephi_raw'],6)) for p in info['patterns'][:10]],flush=True)
        print(' support_size counts:',Counter(p['support_size'] for p in info['patterns']),flush=True)
    out['wall']=round(time.time()-t0,2)
    with open(OUT/'rphi_trie_extract.json','w') as f: json.dump(out,f,indent=1)
    print('wrote wall',out['wall'])
if __name__=='__main__': main()
