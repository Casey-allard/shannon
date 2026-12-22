#!/usr/bin/env python3
"""Phase35 / w4: conditional support types/collision laws and support-conditioned barG."""
import importlib.util,itertools,json,math,pathlib,time
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
P=7;u=1/(2*math.cos(math.pi/7));LN=math.log(1/u);LN3=math.log(3)
OUT=ROOT/'outputs'/'01_support_types.json'
spec=importlib.util.spec_from_file_location('n18',ROOT.parents[2]/'phase34/pod_s_spectral/w4_n18_search/scripts/01_n18_eval.py');n18=importlib.util.module_from_spec(spec);spec.loader.exec_module(n18)
wtab=(u**np.arange(31)).astype(float)
def Atrie(K):
    m,n=K.shape;cols=[tuple(int(x) for x in (K[:,i]%P)) for i in range(n)];S=[None]*(n+1);S[n]={(0,)*m}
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

def shape_type(symbols):
    ss=sorted(set(symbols));k=len(ss)
    if k==1:return 's1'
    # canonical subset under translation and negation in Z7
    cands=[]
    for sg in (1,-1):
        for sh in range(P):
            cands.append(tuple(sorted(((sg*x+sh)%P for x in ss))))
    canon=min(cands)
    diffs=tuple((canon[(i+1)%k]-canon[i])%P for i in range(k))
    if k==2:return f's2_d{diffs[0]}'
    return f's{k}_'+','.join(map(str,diffs))

def getD(K):
    K=np.asarray(K,dtype=np.int64)%P;m,n=K.shape
    if n==18:
        res=n18.A_mitm(K)
        if res is None:return np.zeros((0,n),dtype=np.int16),np.zeros(0)
        return res
    A=Atrie(K)
    if not A:return np.zeros((0,n),dtype=np.int16),np.zeros(0)
    ds=np.array(A,dtype=np.int16);aa=np.sum(ds!=0,axis=1);return ds,wtab[aa]

def G(mu,v,L):
    if L<=0 or v<=0:return 0.0
    d=L-mu
    if d<=1e-15:return 0.0
    return math.log((d*d*math.exp(v/d)+v*math.exp(-d))/(d*d+v))

def analyze_types(K):
    K=np.asarray(K,dtype=np.int64)%P;n=K.shape[1]
    ds,wt=getD(K)
    if len(ds)==0:return None
    Z=float(wt.sum());prob=wt/Z;aa=np.sum(ds!=0,axis=1);E=float(np.sum(prob*aa));target=E*LN;Cfull=float(np.sum(prob*prob))
    dl=[tuple(int(x) for x in row) for row in ds];pl=prob.tolist()
    # per level account structures: total mass, Y moments, type stats
    levels=[];EC=np.zeros(n);Elog=np.zeros(n)
    type_records=[] # (level,type,mass,sumY,sumY2)
    type_dict={}
    def rec(ids,lev,prefix):
        if not ids:return
        by={}
        for ii in ids:
            sy=dl[ii][lev];by[sy]=by.get(sy,0.0)+pl[ii]
        by={k:v for k,v in by.items() if v>0};tot=sum(by.values())
        if tot<=0:return
        C=sum((v/tot)**2 for v in by.values());Y=-math.log(C)
        EC[lev]+=tot*C;Elog[lev]+=tot*Y
        typ=shape_type(by.keys()) if False else shape_type(list(by.keys()))
        key=(lev,typ)
        e=type_dict.setdefault(key,{'mass':0.0,'sumY':0.0,'sumY2':0.0,'Cmass':0.0,'atoms':{}})
        e['mass']+=tot;e['sumY']+=tot*Y;e['sumY2']+=tot*Y*Y;e['Cmass']+=tot*C
        e['atoms'][round(C,10)]=e['atoms'].get(round(C,10),0.0)+tot
        if lev+1<n:
            for sy in by:rec([ii for ii in ids if dl[ii][lev]==sy],lev+1,prefix+(sy,))
    rec(list(range(len(dl))),0,())
    gap=float(np.sum(Elog+np.log(EC)));RJ=float(-np.sum(np.log(EC))-target);R2=float(np.sum(Elog)-target)
    # per level barG by support size and by shape type
    barG_size=0.0;barG_type=0.0;level_rows=[]
    for lev in range(n):
        mu=float(Elog[lev]);v=float(np.sum([e['sumY2'] for (l,t),e in type_dict.items() if l==lev])-mu*mu)
        entries=[(t,e) for (l,t),e in type_dict.items() if l==lev]
        # group size
        grp={}
        for t,e in entries:
            sz=int(t[1]) if t.startswith('s') and not t.startswith('s2') and not t.startswith('s3') else (2 if t.startswith('s2') else (3 if t.startswith('s3') else int(t[1:])))
            size=int(t[1])
            g=grp.setdefault(size,{'mass':0.0,'sumY':0.0,'sumY2':0.0})
            g['mass']+=e['mass'];g['sumY']+=e['sumY'];g['sumY2']+=e['sumY2']
        # compute G per type
        Gtype={t:G(e['sumY']/e['mass'],e['sumY2']/e['mass']-(e['sumY']/e['mass'])**2,(LN3 if int(t[1])>=3 else (math.log(2) if int(t[1])==2 else 0.0))) for t,e in entries if e['mass']>0}
        Gsize={s:G(g['sumY']/g['mass'],g['sumY2']/g['mass']-(g['sumY']/g['mass'])**2,(LN3 if s>=3 else (math.log(2) if s==2 else 0.0))) for s,g in grp.items() if g['mass']>0}
        bgs=mu+math.log(sum(g['mass']*math.exp(Gsize[s]-(g['sumY']/g['mass'])) for s,g in grp.items() if g['mass']>0)) if mu>1e-15 or any(g['mass'] for g in grp.values()) else 0.0
        bgt=mu+math.log(sum(e['mass']*math.exp(Gtype[t]-(e['sumY']/e['mass'])) for t,e in entries if e['mass']>0)) if entries else 0.0
        barG_size+=bgs;barG_type+=bgt
        level_rows.append({'level':lev,'mu':mu,'var':v,'EC':float(EC[lev]),'gap':float(Elog[lev]+math.log(EC[lev])),'barG_size':bgs,'barG_type':bgt,
                           'types':{t:{'mass':e['mass'],'meanY':e['sumY']/e['mass'],'varY':e['sumY2']/e['mass']-(e['sumY']/e['mass'])**2,'G':Gtype[t],'meanC':e['Cmass']/e['mass'],'C_atoms':sorted([[k,v] for k,v in e['atoms'].items()])} for t,e in entries}})
    return {'K':K.tolist(),'n':n,'D_size':len(ds),'Z':Z,'C_full':Cfull,'E':E,'target':target,'R2':R2,'R_J':RJ,'gap_sum':gap,'barG_size':barG_size,'barG_type':barG_type,
            'R_J_plus_barG_size':RJ+barG_size,'R_J_plus_barG_type':RJ+barG_type,'levels':level_rows}

def main():
    K9R2=np.array([[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]],dtype=np.int64)
    K6best=np.array([[1,0,5,5,1,4],[1,1,5,6,3,0]],dtype=np.int64)
    K6star=np.array([[0,2,3,1,1,0],[1,5,3,2,0,2]],dtype=np.int64)
    out={'crystals':{},'known_checks':{}}
    # build crystals
    K9plus=np.zeros((6,18),dtype=np.int64);K9plus[:3,:9]=K9R2;K9plus[3:,9:]=K9R2
    K15=np.zeros((5,15),dtype=np.int64);K15[:2,:6]=K6best;K15[2:,6:15]=K9R2
    K15line=np.zeros((6,18),dtype=np.int64);K15line[:5,:15]=K15;K15line[5,15:]=[1,2,3]
    K12s=np.zeros((4,12),dtype=np.int64);K12s[:2,:6]=K6star;K12s[2:,6:]=K6star
    order=[6,9,7,0,8,3,4,5,2,11,10,1]
    K12o=K12s[:,order]
    # test both K[:,order] and inverse if needed
    crystals={'n9_baseline':K9R2,'n18_n9bestR2_x2':K9plus,'n12_Kstar_x2':K12s,'n12_Kstar_x2_order':K12o,'n15_n6bestR2_plus_n9bestR2':K15,'n15_plus_line':K15line}
    for name,K in crystals.items():
        t=time.time();r=analyze_types(K);print(name,'D',r['D_size'],'R2',r['R2'],'RJ',r['R_J'],'gap',r['gap_sum'],'barGsize',r['barG_size'],'barGtype',r['barG_type'],'time',time.time()-t,flush=True)
        out['crystals'][name]=r
    # compare type sets at baseline vs others
    # simpler collect
    def typeset(r):return {t for lev in r['levels'] for t in lev['types']}
    base=typeset(out['crystals']['n9_baseline']);out['baseline_types']=sorted(base)
    for name,r in out['crystals'].items():
        ts=typeset(r);out['crystals'][name]['typeset']=sorted(ts);out['crystals'][name]['new_types']=sorted(ts-base);out['crystals'][name]['missing_base_types']=sorted(base-ts)
    out['known_checks']={'direct_n18_R2_expected':0.012581517534,'n15_R2_expected':0.028246190993,'n12_Kstar_order_R2_expected':0.043910864}
    OUT.write_text(json.dumps(out,indent=2)+'\n');print('baseline types',out['baseline_types']);print('wrote',OUT)
if __name__=='__main__':main()
