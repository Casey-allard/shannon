#!/usr/bin/env python3
"""Phase 31 / w4: flatten Jensen gaps at n9 baseline K; search gap/R2."""
import itertools,json,math,pathlib,time
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
OUT=ROOT/'outputs'/'01_flattening.json'
P=7;u=1/(2*math.cos(math.pi/7));LN=math.log(1/u);TH=7/(1+2*u)
D9=np.array(list(itertools.product((0,1,6),repeat=9)),dtype=np.int16);ac=np.sum(D9!=0,axis=1);wD=(u**ac).astype(float)
kco=np.array([k for k in itertools.product(range(P),repeat=3) if k!=(0,0,0)],dtype=np.int16)
phi_cache={}
def phi(C):
    if C<=1/7+1e-14:return math.log(7)
    kk=round(C,12)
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
    wt=wD[idx];Z=float(wt.sum());prob=wt/Z;aa=ac[idx];C=float(np.sum(prob*prob));E=float(np.sum(prob*aa));target=E*LN
    ds=D9[idx];n=9;EC=np.zeros(n);EC2=np.zeros(n);Elog=np.zeros(n);Ephi=np.zeros(n)
    def rec(ids,level):
        if not ids:return
        by={}
        for ii in ids:
            sy=int(ds[ii,level]);by[sy]=by.get(sy,0.0)+float(prob[ii])
        tot=sum(by.values())
        if tot<=0:return
        Cc=sum((v/tot)**2 for v in by.values());EC[level]+=tot*Cc;EC2[level]+=tot*Cc*Cc;Elog[level]+=tot*(-math.log(Cc));Ephi[level]+=tot*phi(Cc)
        if level+1<n:
            for sy in by:rec([ii for ii in ids if int(ds[ii,level])==sy],level+1)
    rec(list(range(len(idx))),0)
    gap=Elog+np.log(EC)
    return {'K':K.tolist(),'A_size':len(idx),'Z':Z,'C_full':C,'E':E,'target':target,'R_full':-math.log(C)-target,
            'R_J':float(-np.sum(np.log(EC))-target),'R2':float(np.sum(Elog)-target),'R_phi':float(np.sum(Ephi)-target),
            'EC':EC.tolist(),'VarC':(EC2-EC*EC).tolist(),'Elog':Elog.tolist(),'gap':gap.tolist(),'gap_sum':float(np.sum(gap))}

def main():
    t0=time.time();baseline=np.array([[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]],dtype=np.int64)
    rb=analyze(baseline);print('baseline', {k:rb[k] for k in ('R2','R_J','R_phi','gap_sum','A_size')}, 'EC',rb['EC'],'gap',rb['gap'],flush=True)
    rng=np.random.default_rng(313131);records=[];tested=0;bestR2=rb.copy();bestGap=rb.copy();bestPhi=rb.copy();bestGapR2=None
    def add(K,meta):
        nonlocal tested,bestR2,bestGap,bestPhi
        r=analyze(K)
        if r is None:return None
        tested+=1;r.update(meta);records.append(r)
        if r['R2']<bestR2['R2']:bestR2=r.copy()
        if r['gap_sum']<bestGap['gap_sum']:bestGap=r.copy()
        if r['R_phi']<bestPhi['R_phi']:bestPhi=r.copy()
        return r
    out={'validation':{k:rb[k] for k in ('R2','R_J','R_phi','gap_sum','EC','Elog','gap','VarC','A_size','E','target')}}
    # single-entry edits all
    single=[];hittingcount=0
    for i in range(3):
      for j in range(9):
       for val in range(7):
        if val==baseline[i,j]:continue
        K=baseline.copy();K[i,j]=val;r=analyze(K)
        if r is None:continue
        hittingcount+=1;tested+=1;r.update({'meta':'single_edit','edit':[i,j,int(val)]});single.append(r);records.append(r)
        if r['R2']<bestR2['R2']:bestR2=r.copy()
        if r['gap_sum']<bestGap['gap_sum']:bestGap=r.copy()
        if r['R_phi']<bestPhi['R_phi']:bestPhi=r.copy()
    out['single_entry']={'tried':162,'hitting':hittingcount,'min_R2':min(r['R2'] for r in single),'min_gap':min(r['gap_sum'] for r in single),'min_Rphi':min(r['R_phi'] for r in single),'best_gap_row':min(single,key=lambda r:r['gap_sum'])}
    print('single hitting',hittingcount,'min R2',out['single_entry']['min_R2'],'min gap',out['single_entry']['min_gap'],flush=True)
    # known perm Rphi min from assignment
    for perm in ([6,1,0,2,3,4,5,7,8],):
        K=baseline[:,perm];r=add(K,{'meta':'perm_known','perm':perm})
        out['known_perm']={'perm':perm,'R2':r['R2'],'R_J':r['R_J'],'R_phi':r['R_phi'],'gap_sum':r['gap_sum']}
    # permutation random and hillclimb gap
    for t in range(5000):
        perm=rng.permutation(9);r=analyze(baseline[:,perm]);tested+=1
        if r is None:continue
        if r['R2']<bestR2['R2'] or r['gap_sum']<bestGap['gap_sum'] or r['R_phi']<bestPhi['R_phi']:
            r['meta']='perm_random';r['perm']=perm.tolist();records.append(r)
            if r['R2']<bestR2['R2']:bestR2=r.copy()
            if r['gap_sum']<bestGap['gap_sum']:bestGap=r.copy()
            if r['R_phi']<bestPhi['R_phi']:bestPhi=r.copy()
    # permutation hillclimb on gap with swaps
    K=baseline.copy();cur=analyze(K)['gap_sum'];curK=K.copy()
    for t in range(3000):
        j1,j2=rng.choice(9,2,replace=False);K2=curK.copy();K2[:,[j1,j2]]=K2[:,[j2,j1]];r=analyze(K2);tested+=1
        if r is None:continue
        if r['gap_sum']<cur-1e-12:
            cur=r['gap_sum'];curK=K2.copy()
            if r['gap_sum']<bestGap['gap_sum']:
                bestGap=r.copy();bestGap.update({'meta':'perm_gap_hill'})
            if r['R2']<bestR2['R2']:bestR2=r.copy();bestR2.update({'meta':'perm_gap_hill'})
    print('perms done',tested,'bestGap',bestGap['gap_sum'],'bestR2',bestR2['R2'],flush=True)
    # shear φ gap optimization baseline base and several bases
    scan=json.loads((ROOT.parents[2]/'phase27/pod_e_entropy/members/c7-e-w2/outputs/01_scan_hitting_planes.json').read_text());planes=scan['planes']
    base_v1=baseline[0,:6].copy();base_v2=baseline[1,:6].copy();h3=np.array([1,2,3],dtype=np.int64)
    def makeK(v1,v2,phi):K=np.zeros((3,9),dtype=np.int64);K[0,:6]=v1;K[1,:6]=v2;K[0,6:]=phi[:,0];K[1,6:]=phi[:,1];K[2,6:]=h3;return K
    # random shear 1000 around baseline base
    for t in range(1000):
        ph=rng.integers(0,7,size=(3,2));r=analyze(makeK(base_v1,base_v2,ph));tested+=1
        if r is None:continue
        if r['gap_sum']<bestGap['gap_sum']:bestGap=r.copy();bestGap.update({'meta':'shear_random_gap','phi':ph.tolist()})
        if r['R2']<bestR2['R2']:bestR2=r.copy();bestR2.update({'meta':'shear_random_R2','phi':ph.tolist()})
    # SA/hillclimb on shear minimizing gap sum, starting phi baseline
    phi=baseline[:2,6:].T.copy();cur=analyze(makeK(base_v1,base_v2,phi))['gap_sum']
    for t in range(2500):
        ph=phi.copy();i=rng.integers(0,3);j=rng.integers(0,2);ph[i,j]=(ph[i,j]+rng.integers(1,7))%7;r=analyze(makeK(base_v1,base_v2,ph));tested+=1
        if r is None:continue
        if r['gap_sum']<cur-1e-12 or rng.random()<0.001:
            phi=ph;cur=r['gap_sum']
        if r['gap_sum']<bestGap['gap_sum']:bestGap=r.copy();bestGap.update({'meta':'shear_gap_SA','phi':ph.tolist()})
        if r['R2']<bestR2['R2']:bestR2=r.copy();bestR2.update({'meta':'shear_SA','phi':ph.tolist()})
    print('shear done',tested,'bestGap',bestGap['gap_sum'],'bestR2',bestR2['R2'],flush=True)
    # gap SA/permutation around baseline full entry and swap mixed: accept only hitting; optimize gap
    K=baseline.copy();cur=analyze(K)['gap_sum']
    for t in range(2500):
        K2=K.copy()
        if rng.random()<0.5:
            i=rng.integers(0,3);j=rng.integers(0,9);K2[i,j]=(K2[i,j]+rng.integers(1,7))%7
        else:
            j1,j2=rng.choice(9,2,replace=False);K2[:,[j1,j2]]=K2[:,[j2,j1]]
        r=analyze(K2);tested+=1
        if r is None:continue
        if r['gap_sum']<cur-1e-12 or rng.random()<0.001:
            K=K2;cur=r['gap_sum']
        if r['gap_sum']<bestGap['gap_sum']:bestGap=r.copy();bestGap.update({'meta':'full_gap_SA'})
        if r['R2']<bestR2['R2']:bestR2=r.copy();bestR2.update({'meta':'full_SA'})
    out.update({'tested':tested,'wall':time.time()-t0,'best_R2':bestR2,'best_gap':bestGap,'best_Rphi':bestPhi,
      'gap_lower_than_baseline_count':sum(r['gap_sum']<rb['gap_sum']-1e-12 for r in records),
      'R2_lower_than_baseline_count':sum(r['R2']<rb['R2']-1e-12 for r in records),
      'negative_R2_count':sum(r['R2']<=0 for r in records),
      'top_gap':sorted(records,key=lambda r:r['gap_sum'])[:10],
      'top_R2':sorted(records,key=lambda r:r['R2'])[:10],
      'note':'single-entry all162; 5000 random perms; 3000 perm gap hill; 1000 random shear; 2500 shear gap SA; 2500 full gap SA.'})
    OUT.write_text(json.dumps(out,indent=2)+'\n')
    print('FINAL bestR2',{k:bestR2[k] for k in ('R2','R_J','gap_sum','R_phi','EC','gap')},bestR2.get('meta'))
    print('FINAL bestGap',{k:bestGap[k] for k in ('R2','R_J','gap_sum','R_phi','EC','gap')},bestGap.get('meta'))
    print('counts lowerGap',out['gap_lower_than_baseline_count'],'lowerR2',out['R2_lower_than_baseline_count'],'neg',out['negative_R2_count']);print('wrote',OUT)
if __name__=='__main__':main()
