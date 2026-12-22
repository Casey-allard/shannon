#!/usr/bin/env python3
"""Phase 32 / w4: support-aware Jensen envelopes and crystal tests."""
import itertools,json,math,pathlib,time
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
OUT=ROOT/'outputs'/'01_envelopes.json'
P=7;u=1/(2*math.cos(math.pi/7));LN=math.log(1/u);TH=7/(1+2*u);LN2=math.log(2);LN3=math.log(3)
kcos={m:np.array([k for k in itertools.product(range(P),repeat=m) if k!=(0,)*m],dtype=np.int16) for m in range(1,5)}
wtab=(u**np.arange(31)).astype(float)

def A_trie(K):
    m,n=K.shape;cols=[tuple(int(x) for x in (K[:,i]%P)) for i in range(n)]
    S=[None]*(n+1);S[n]={(0,)*m}
    for i in range(n-1,-1,-1):
        v=cols[i];prev=S[i+1];cur=set(prev)
        for s in prev:
            cur.add(tuple((s[j]+v[j])%P for j in range(m)));cur.add(tuple((s[j]-v[j])%P for j in range(m)))
        S[i]=cur
    A=[]
    def rec(i,res,ds):
        if i==n:
            if res==(0,)*m:A.append(tuple(ds))
            return
        v=cols[i]
        for coeff in (0,1,6):
            nr=tuple((res[j]+coeff*v[j])%P for j in range(m));target=tuple((-nr[j])%P for j in range(m))
            if target in S[i+1]:ds.append(coeff);rec(i+1,nr,ds);ds.pop()
    rec(0,(0,)*m,[]);return A

def analyze(K):
    K=np.asarray(K,dtype=np.int64)%P;m,n=K.shape
    kk=(kcos[m]@K)%P
    if not np.all(np.any((kk==3)|(kk==4),axis=1)):return None
    A=A_trie(K)
    if not A:return None
    ds=np.array(A,dtype=np.int16);aa=np.sum(ds!=0,axis=1);wt=wtab[aa];Z=float(wt.sum());prob=wt/Z
    Cfull=float(np.sum(prob*prob));E=float(np.sum(prob*aa));target=E*LN
    EC=np.zeros(n);EC2=np.zeros(n);Elog=np.zeros(n);EY2=np.zeros(n);maxsup=np.zeros(n,dtype=int)
    def rec(ids,level):
        if not ids:return
        by={}
        for ii in ids:
            sy=int(ds[ii,level]);by[sy]=by.get(sy,0.0)+float(prob[ii])
        by={k:v for k,v in by.items() if v>0}
        tot=sum(by.values())
        if tot<=0:return
        sup=len(by);maxsup[level]=max(maxsup[level],sup)
        Cc=sum((v/tot)**2 for v in by.values());EC[level]+=tot*Cc;EC2[level]+=tot*Cc*Cc;lC=-math.log(Cc);Elog[level]+=tot*lC;EY2[level]+=tot*lC*lC
        if level+1<n:
            for sy in by:rec([ii for ii in ids if int(ds[ii,level])==sy],level+1)
    rec(list(range(len(A))),0)
    VarY=EY2-Elog*Elog;gap=Elog+np.log(EC);R2=float(np.sum(Elog)-target);RJ=float(-np.sum(np.log(EC))-target);VarC=EC2-EC*EC
    return {'m':m,'n':n,'K':K.tolist(),'A_size':len(A),'E':E,'target':target,'R2':R2,'R_J':RJ,'gap_sum':float(np.sum(gap)),
            'EC':EC.tolist(),'VarC':VarC.tolist(),'EY':Elog.tolist(),'VarY':VarY.tolist(),'Var':VarY.tolist(),'gap':gap.tolist(),'max_support':maxsup.tolist()}

def G_level(mu,v,L):
    if L<=0:return 0.0
    if v<0 and v>-1e-12:v=0.0
    d=L-mu
    if d<0 and d>-1e-12:d=0.0
    if v<=0:
        return 0.0
    if d<=1e-15:
        return 0.0
    return math.log((d*d*math.exp(v/d)+v*math.exp(-d))/(d*d+v))

def envelope(st):
    G3=[G_level(mu,v,LN3) for mu,v in zip(st['EY'],st['VarY'])]
    Gs=[]
    for mu,v,su in zip(st['EY'],st['VarY'],st['max_support']):
        L=0.0 if su<=1 else (LN2 if su==2 else LN3)
        Gs.append(G_level(mu,v,L))
    return float(sum(G3)),float(sum(Gs)),G3,Gs

def combine(stats_list):
    # concatenate per-level stats of product factors; recompute sums
    keys=['EC','VarC','EY','VarY','Var','gap'];out={k:sum((s[k] for s in stats_list),[]) for k in keys}
    out['max_support']=sum((s['max_support'] for s in stats_list),[])
    out['gap_sum']=sum(out['gap']);out['R_J']=sum(s['R_J'] for s in stats_list);out['R2']=sum(s['R2'] for s in stats_list);out['target']=sum(s['target'] for s in stats_list);out['E']=sum(s['E'] for s in stats_list)
    out['n']=sum(s['n'] for s in stats_list)
    return out

def main():
    t0=time.time();crystals={}
    def add(name,K):
        s=analyze(K)
        if s is None:print('not hitting',name);return None
        crystals[name]=s;return s
    H3=[[1,2,3]]
    n6lead=[[1,1,2,4,6,4],[5,3,2,1,5,6]]
    n6Kstar=[[4,2,1,4,3,0],[4,3,1,1,0,2]]
    n6bestR2=[[1,0,5,5,1,4],[1,1,5,6,3,0]]
    n9R2=[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]
    n9Phi=[[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]]
    # phase31 best gap K
    n9gap=[[4,5,0,2,5,1,1,3,4],[5,3,4,5,5,6,5,3,1],[0,0,0,0,0,0,1,2,3]]
    for name,K in [('H_n3',H3),('n6_leadK',n6lead),('n6_Kstar',n6Kstar),('n6_bestR2',n6bestR2),('n9_bestR2',n9R2),('n9_bestRphi',n9Phi),('n9_phase31_bestgap',n9gap)]:
        add(name,K)
    # n12 bestRphi from Phase29 output
    p29=json.loads((ROOT.parents[2]/'phase29/pod_s_spectral/w4_n12_opt/outputs/01_n12_search.json').read_text())
    K12K=p29['best_R_phi']['K'];add('n12_phase29_bestRphi',K12K)
    # n12 K6lead+K6lead and Kstar+Kstar products via combine
    for name,K in [('n6_leadK',n6lead),('n6_Kstar',n6Kstar)]:
        pass
    combos=[('n12_K6lead_x2','n6_leadK',2),('n12_K6star_x2','n6_Kstar',2),('n12_n9bestR2_plus_line','n9_bestR2',1),('n15_n6lead_plus_n9R2','n6_leadK',1),('n15_n6star_plus_n9R2','n6_Kstar',1)]
    for name,key,mult in combos:
        if name=='n12_n9bestR2_plus_line':
            st=combine([crystals['n9_bestR2'],crystals['H_n3']])
        elif name=='n15_n6lead_plus_n9R2':
            st=combine([crystals['n6_leadK'],crystals['n9_bestR2']])
        elif name=='n15_n6star_plus_n9R2':
            st=combine([crystals['n6_Kstar'],crystals['n9_bestR2']])
        else:
            st=combine([crystals[key]]*mult)
        crystals[name]=st
    rows=[]
    for name,st in crystals.items():
        G3,Gs,G3l,Gsl=envelope(st)
        rows.append({'name':name,'n':st['n'],'R_J':st['R_J'],'R2':st['R2'],'gap_sum':st['gap_sum'],'target':st['target'],'E':st['E'],
                     'G_L3_sum':G3,'G_support_sum':Gs,'shortfall_L3':-st['R_J']-G3,'shortfall_support':-st['R_J']-Gs,
                     'actual_minus_G_L3':st['gap_sum']-G3,'actual_minus_G_support':st['gap_sum']-Gs,
                     'max_support':st['max_support'],'EC':st['EC'],'EY':st['EY'],'VarY':st['VarY'],'VarC':st['VarC'],'gap':st['gap']})
    rows_sorted=sorted(rows,key=lambda r:r['shortfall_L3'],reverse=True)
    # random n6 scan from Phase27 w2 all647 compute envelope if feasible (fast)
    plane_path=ROOT.parents[2]/'phase27/pod_e_entropy/members/c7-e-w2/outputs/01_scan_hitting_planes.json'
    try:
        scan=json.loads(plane_path.read_text());best_short={'shortfall_L3':-1e9};bad=0;cnt=0
        for q in scan['planes']:
            K=np.array([q['v1'],q['v2']]);st=analyze(K)
            if st is None:continue
            cnt+=1;G3,Gs,_,_=envelope(st);sf=-st['R_J']-G3
            if sf>best_short['shortfall_L3']:
                best_short={'shortfall_L3':sf,'shortfall_support':-st['R_J']-Gs,'R_J':st['R_J'],'R2':st['R2'],'gap_sum':st['gap_sum'],'G_L3_sum':G3,'G_support_sum':Gs,'v1':q['v1'],'v2':q['v2'],'max_support':st['max_support']}
            if sf>0:bad+=1
        random_n6={'count':cnt,'positive_shortfall_count':bad,'worst':best_short}
    except Exception as e:random_n6={'error':str(e)}
    out={'u1':u,'LN3':LN3,'rows':rows,'worst_L3':rows_sorted[:10],'random_n6_scan':random_n6,'wall':time.time()-t0,
         'note':'G formula tested; L_i=ln(max_support_i); direct-sum crystals stats concatenated by tensor additivity.'}
    OUT.write_text(json.dumps(out,indent=2)+'\n')
    for r in rows:print(r['name'],'n',r['n'],'RJ %.6f R2 %.6f gap %.6f G3 %.6f Gs %.6f sf3 %+.6f sfs %+.6f maxsup'%(r['R_J'],r['R2'],r['gap_sum'],r['G_L3_sum'],r['G_support_sum'],r['shortfall_L3'],r['shortfall_support']),r['max_support'],flush=True)
    print('random n6',random_n6);print('wall',time.time()-t0);print('wrote',OUT)
if __name__=='__main__':main()
