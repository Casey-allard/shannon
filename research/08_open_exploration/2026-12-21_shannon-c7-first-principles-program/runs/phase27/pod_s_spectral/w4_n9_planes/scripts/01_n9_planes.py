#!/usr/bin/env python3
"""Phase 27 / w4: n=9 3D hitting planes K; uniform K^perp metrics."""
import itertools,json,math,pathlib
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
OUT=ROOT/'outputs'/'01_n9_planes.json'
P=7;u=1/(2*math.cos(math.pi/7));LN=math.log(1/u);TH=7/(1+2*u)
# D9 and weights
D9=np.array(list(itertools.product((0,1,6),repeat=9)),dtype=np.int16)
Acount=np.sum(D9!=0,axis=1)
wtab=(u**np.arange(10)).astype(float)
wD=wtab[Acount]
# all nonzero k in F7^3 for hitting test
kco=np.array([k for k in itertools.product(range(P),repeat=3) if k!=(0,0,0)],dtype=np.int16)

def phi(C):
    C=max(1/7,min(1.0,C));best=float('inf')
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
    return best

def analyze(K,tag=''):
    K=np.asarray(K,dtype=np.int64)%P
    # hitting
    kk=(kco@K)%P
    hit=np.any((kk==3)|(kk==4),axis=1)
    if not np.all(hit):return None
    # A=D9 perp K
    mask=np.all((D9@K.T)%P==0,axis=1)
    idx=np.where(mask)[0]
    if len(idx)==0:return None
    wt=wD[idx];Z=float(wt.sum());prob=wt/Z
    a=Acount[idx]
    C=float(np.sum(prob*prob));E=float(np.sum(prob*a));target=E*LN
    # sequential conditionals over d distribution prob; support coords values 0,1,6
    ds=D9[idx]
    n=9
    EC=np.zeros(n);Elog=np.zeros(n);Ephi=np.zeros(n)
    def rec(ids,level):
        if len(ids)==0:return
        # group by symbol at coordinate level
        bysym={}
        for ii in ids:
            sym=int(ds[ii,level]);bysym[sym]=bysym.get(sym,0.0)+float(prob[ii])
        tot=sum(bysym.values())
        if tot<=0:return
        Cc=sum((v/tot)**2 for v in bysym.values())
        EC[level]+=tot*Cc
        Elog[level]+=tot*(-math.log(Cc))
        Ephi[level]+=tot*phi(Cc)
        if level+1<n:
            for sym in bysym:
                sub=[ii for ii in ids if int(ds[ii,level])==sym]
                rec(sub,level+1)
    rec(list(range(len(idx))),0)
    Rfull=-math.log(C)-target
    RJ=float(-np.sum(np.log(EC))-target)
    R2=float(np.sum(Elog)-target)
    Rphi=float(np.sum(Ephi)-target)
    return {'tag':tag,'K':K.tolist(),'A_size':len(idx),'Z':Z,'C_full':C,'E':E,'target':target,
            'R_full':Rfull,'R_J':RJ,'R2':R2,'R_phi':Rphi,'EC':EC.tolist(),
            'H_minus_L':6*math.log(7)-9*math.log(TH),'Rfull_minus_gap':Rfull-(6*math.log(7)-9*math.log(TH))}

def main():
    out={'u1':u,'theta':TH,'D9_size':len(D9),'n9_face_gap_H_minus_L':6*math.log(7)-9*math.log(TH),'families':{}}
    # K6 lead basis from Phase27 brief
    v1=[1,1,2,4,6,4];v2=[5,3,2,1,5,6];v3=[0,0,0,0,0,0,1,2,3]
    Klead=[v1+[0,0,0],v2+[0,0,0],[0,0,0,0,0,0,1,2,3]]
    out['families']['K6lead_plus_K3']=analyze(Klead,'lead_K6+K3')
    # K6 alone metrics from D6
    D6=np.array(list(itertools.product((0,1,6),repeat=6)),dtype=np.int16);a6=np.sum(D6!=0,axis=1);w6=wtab[a6]
    K6=np.array([v1,v2],dtype=np.int64);mask6=np.all((D6@K6.T)%7==0,axis=1);wt6=w6[mask6];p6=wt6/wt6.sum();C6=float(np.sum(p6*p6));E6=float(np.sum(p6*a6[mask6]));R6=-math.log(C6)-E6*LN
    out['K6_lead']={'A_size':int(mask6.sum()),'Z':float(wt6.sum()),'C_full':C6,'E':E6,'R_full':R6,'H_minus_L':4*math.log(7)-6*math.log(TH)}
    # direct sum three K3 lines (1,2,3)
    K3sum=[[1,2,3,0,0,0,0,0,0],[0,0,0,1,2,3,0,0,0],[0,0,0,0,0,0,1,2,3]]
    out['families']['three_lines']=analyze(K3sum,'3 lines')
    # random K6 hitting + K3
    rng=np.random.default_rng(20261221)
    fam6=[];tries=0
    while len(fam6)<80 and tries<5000:
        tries+=1
        B=rng.integers(0,7,size=(2,6))
        # hit K6: k in F7^2 nonzero
        kk=np.array([k for k in itertools.product(range(7),repeat=2) if k!=(0,0)]);vals=(kk@B)%7
        if not np.all(np.any((vals==3)|(vals==4),axis=1)):continue
        K9=[list(B[0])+[0,0,0],list(B[1])+[0,0,0],[0,0,0,0,0,0,1,2,3]]
        r=analyze(K9,'randK6+K3')
        if r is not None:fam6.append(r)
    out['families']['random_K6_hitting_plus_K3']={'tries':tries,'n':len(fam6),'min_R_full':min(r['R_full'] for r in fam6),'min_R_J':min(r['R_J'] for r in fam6),'min_R2':min(r['R2'] for r in fam6),'min_Rphi':min(r['R_phi'] for r in fam6),'negative_R_full_count':sum(r['R_full']<0 for r in fam6),'negative_RJ_count':sum(r['R_J']<=0 for r in fam6),'rows':sorted(fam6,key=lambda r:r['R_full'])[:8]}
    # random general K 3x9
    fam=[];tries=0
    while len(fam)<25 and tries<3000:
        tries+=1
        A=rng.integers(0,7,size=(3,9))
        r=analyze(A,'rand3x9')
        if r is not None:fam.append(r)
    out['families']['random_general_K3x9']={'tries':tries,'n':len(fam),'min_R_full':min(r['R_full'] for r in fam) if fam else None,'min_R_J':min(r['R_J'] for r in fam) if fam else None,'min_R2':min(r['R2'] for r in fam) if fam else None,'min_Rphi':min(r['R_phi'] for r in fam) if fam else None,'negative_R_full_count':sum(r['R_full']<0 for r in fam),'negative_RJ_count':sum(r['R_J']<=0 for r in fam),'rows':sorted(fam,key=lambda r:r['R_full'])[:6]}
    OUT.write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:v for k,v in out.items() if k!='families'},indent=2)[:1200])
    print('Klead',out['families']['K6lead_plus_K3'])
    print('three',out['families']['three_lines'])
    for name in ['random_K6_hitting_plus_K3','random_general_K3x9']:
        d=out['families'][name];print(name,{k:d[k] for k in d if k!='rows'})
    print('wrote',OUT)

if __name__=='__main__':main()
