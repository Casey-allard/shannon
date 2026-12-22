#!/usr/bin/env python3
"""Phase 28 / w4: n=9 hitting planes via K6 hitting + line + shear; minimize R2/Rphi."""
import itertools,json,math,pathlib,time
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
OUT=ROOT/'outputs'/'01_shear_search.json'
P=7;u=1/(2*math.cos(math.pi/7));LN=math.log(1/u);TH=7/(1+2*u)
D9=np.array(list(itertools.product((0,1,6),repeat=9)),dtype=np.int16);ac=np.sum(D9!=0,axis=1);wD=(u**ac).astype(float)
kco=np.array([k for k in itertools.product(range(P),repeat=3) if k!=(0,0,0)],dtype=np.int16)
phi_cache={}
def phi(C):
    if C<=1/7+1e-14:return math.log(7)
    kk=round(C,13)
    if kk in phi_cache:return phi_cache[kk]
    best=1e9
    for m in range(1,8):
        if abs(C-1/m)<1e-12:best=min(best,math.log(m))
        if m==1:continue
        for k in range(1,m):
            var=C/m-1/(m*m)
            if var<-1e-14:continue
            var=max(0,var);d=math.sqrt(var/(k/m*(1-k/m)));b=1/m+(1-k/m)*d;a=1/m-(k/m)*d
            if a<-1e-12 or b<-1e-12:continue
            a=max(0,a);b=max(0,b);H=0
            if b>0:H-=k*b*math.log(b)
            if a>0:H-=(m-k)*a*math.log(a)
            best=min(best,H)
    phi_cache[kk]=best;return best
def analyze(K):
    K=np.asarray(K,dtype=np.int64)%P
    kk=(kco@K)%P
    if not np.all(np.any((kk==3)|(kk==4),axis=1)):return None
    mask=np.all((D9@K.T)%P==0,axis=1);idx=np.where(mask)[0]
    if len(idx)==0:return None
    wt=wD[idx];Z=float(wt.sum());prob=wt/Z;a=ac[idx];C=float(np.sum(prob*prob));E=float(np.sum(prob*a));target=E*LN
    ds=D9[idx];n=9;EC=np.zeros(n);Elog=np.zeros(n);Ephi=np.zeros(n)
    def rec(ids,level):
        if not ids:return
        bysym={}
        for ii in ids:
            sym=int(ds[ii,level]);bysym[sym]=bysym.get(sym,0.0)+float(prob[ii])
        tot=sum(bysym.values())
        if tot<=0:return
        Cc=sum((v/tot)**2 for v in bysym.values());EC[level]+=tot*Cc;Elog[level]+=tot*(-math.log(Cc));Ephi[level]+=tot*phi(Cc)
        if level+1<n:
            for sym in bysym:rec([ii for ii in ids if int(ds[ii,level])==sym],level+1)
    rec(list(range(len(idx))),0)
    return {'K':K.tolist(),'A_size':len(idx),'Z':Z,'C_full':C,'E':E,'R_full':-math.log(C)-target,'R_J':float(-np.sum(np.log(EC))-target),'R2':float(np.sum(Elog)-target),'R_phi':float(np.sum(Ephi)-target),'EC':EC.tolist()}

def main():
    # load n6 planes
    path=ROOT.parents[2]/'phase27/pod_e_entropy/members/c7-e-w2/outputs/01_scan_hitting_planes.json'
    scan=json.loads(path.read_text());planes=scan['planes']
    # unique keys
    bykey={}
    for q in planes:
        key=tuple(q['v1']+q['v2']);bykey[key]=q
    # candidates: top by R2, top by Rphi, lead, some random deterministic
    topR2=sorted(bykey.values(),key=lambda q:q['R2'])[:40]
    topphi=sorted(bykey.values(),key=lambda q:q['R_phi'])[:40]
    rng=np.random.default_rng(20261222)
    rest=list(bykey.values());random=[rest[i] for i in rng.choice(len(rest),min(25,len(rest)),replace=False)]
    cands=[];seen=set()
    for q in topR2+topphi+random:
        key=tuple(q['v1']+q['v2'])
        if key not in seen:seen.add(key);cands.append(q)
    lead=scan['lead_K']; key=tuple(lead['v1']+lead['v2'])
    if key not in seen:cands.append(lead)
    print('n6 cands',len(cands),flush=True)
    rng=np.random.default_rng(12345);bestR2=None;bestPhi=None;neg=[];tested=0;t0=time.time();records=[]
    for q in cands:
        v1=np.array(q['v1']);v2=np.array(q['v2']);baseR2=q['R2'];basePhi=q['R_phi']
        # include phi=0 then random shear matrices 3x2
        phis=[np.zeros((3,2),dtype=np.int64)]+[rng.integers(0,7,size=(3,2)) for _ in range(24)]
        for phi in phis:
            K=np.zeros((3,9),dtype=np.int64)
            K[0,:6]=v1;K[1,:6]=v2;K[0,6:]=phi[:,0];K[1,6:]=phi[:,1];K[2,6:]=[1,2,3]
            r=analyze(K);tested+=1
            if r is None:continue
            r['base_key']=list(key if False else q['v1']+q['v2']);r['phi']=phi.tolist();r['base_R2']=baseR2;r['base_Rphi']=basePhi
            if bestR2 is None or r['R2']<bestR2['R2']:bestR2=r.copy()
            if bestPhi is None or r['R_phi']<bestPhi['R_phi']:bestPhi=r.copy()
            if r['R2']<=0 or r['R_phi']<=0 or r['R_J']<=0 or r['R_full']<=0:
                neg.append(r)
            records.append(r)
    # local hill-climb on best R2/Rphi candidates: mutate phi entries for their base K6
    localbestR2=bestR2.copy();localbestPhi=bestPhi.copy()
    for target,cur in [('R2',localbestR2),('Rphi',localbestPhi)]:
        Kbest=np.array(cur['K']); v1=Kbest[0,:6];v2=Kbest[1,:6];phi=Kbest[:2,6:].T.copy()
        for it in range(300):
            ph2=phi.copy();i=rng.integers(0,3);j=rng.integers(0,2);ph2[i,j]=(ph2[i,j]+rng.integers(1,7))%7
            K=np.zeros((3,9),dtype=np.int64);K[0,:6]=v1;K[1,:6]=v2;K[0,6:]=ph2[:,0];K[1,6:]=ph2[:,1];K[2,6:]=[1,2,3]
            r=analyze(K);tested+=1
            if r is None:continue
            val=r['R2'] if target=='R2' else r['R_phi'];curval=cur['R2'] if target=='R2' else cur['R_phi']
            r['base_key']=cur['base_key'];r['phi']=ph2.tolist();r['base_R2']=cur.get('base_R2');r['base_Rphi']=cur.get('base_Rphi')
            if val<curval:
                cur=r.copy()
                if target=='R2':localbestR2=r.copy()
                else:localbestPhi=r.copy()
                phi=ph2
        if target=='R2':bestR2=localbestR2
        else:bestPhi=localbestPhi
    # evaluate n9 lead and three lines for baseline
    baseline={}
    # direct sum lead K6 + line
    Kb=np.zeros((3,9),dtype=np.int64);Kb[0,:6]=[1,1,2,4,6,4];Kb[1,:6]=[5,3,2,1,5,6];Kb[2,6:]=[1,2,3]
    baseline['lead_K6_plus_line']=analyze(Kb)
    out={'u1':u,'theta':TH,'n6_thresholds':{'min_R2':0.021955432225420513,'min_R_phi':0.29684740434135826},
         'n6_candidates_used':len(cands),'tested':tested,'wall':time.time()-t0,
         'best_R2':bestR2,'best_R_phi':bestPhi,
         'negative_metrics_count':len(neg),'negative_examples':neg[:20],
         'baseline':baseline,'note':'K9 constructed rows (v1,phi1),(v2,phi2),(0,h3); hitting guaranteed by K6 hitting + line; random shears; local hill-climb phi.'}
    OUT.write_text(json.dumps(out,indent=2)+'\n')
    print('tested',tested,'wall',time.time()-t0)
    print('bestR2', {k:bestR2[k] for k in ('R2','R_phi','R_J','R_full','A_size')},'phi',bestR2['phi'],'base',bestR2['base_key'])
    print('bestPhi', {k:bestPhi[k] for k in ('R2','R_phi','R_J','R_full','A_size')},'phi',bestPhi['phi'],'base',bestPhi['base_key'])
    print('neg',len(neg));print('baseline', {k:{kk:baseline[k][kk] for kk in ('R2','R_phi','R_J','R_full')} for k in baseline});print('wrote',OUT)
if __name__=='__main__':main()
