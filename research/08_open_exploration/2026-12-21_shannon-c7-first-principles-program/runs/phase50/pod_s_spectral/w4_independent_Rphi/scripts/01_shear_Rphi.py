#!/usr/bin/env python3
"""Phase50/w4: broad n12 Rphi search: all343 shears x multiple n9 bases x hitting lines L3."""
import itertools,json,math,pathlib,time
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
OUT=ROOT/'outputs'/'01_shear_Rphi.json';P=7;u=1/(2*math.cos(math.pi/7));LN=math.log(1/u)
D9=np.array(list(itertools.product((0,1,6),repeat=9)),dtype=np.int8);a9=np.sum(D9!=0,axis=1);w9=(u**a9).astype(float)
D3=np.array(list(itertools.product((0,1,6),repeat=3)),dtype=np.int8)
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
def statsD(D,wt):
    n=12;Z=float(wt.sum());prob=wt/Z;aa=np.sum(D!=0,axis=1);E=float(np.sum(prob*aa));target=E*LN;Cfull=float(np.sum(prob*prob));EC=np.zeros(n);El=np.zeros(n);Ep=np.zeros(n);dl=[tuple(int(x) for x in r) for r in D];pl=prob.tolist()
    def rec(ids,lev):
        if not ids:return
        by={}
        for ii in ids:
            sy=dl[ii][lev];by[sy]=by.get(sy,0.0)+pl[ii]
        ts=sum(by.values())
        if ts<=0:return
        C=sum((v/ts)**2 for v in by.values());EC[lev]+=ts*C;El[lev]+=ts*(-math.log(C));Ep[lev]+=ts*phi(C)
        if lev+1<n:
            for sy in by:rec([ii for ii in ids if dl[ii][lev]==sy],lev+1)
    rec(list(range(len(dl))),0)
    return {'D_size':len(dl),'R2':float(np.sum(El)-target),'R_phi':float(np.sum(Ep)-target),'R_J':float(-np.sum(np.log(EC))-target),'R_full':-math.log(Cfull)-target,'E':E,'target':target,'C_full':Cfull}
# hitting lines in F7^3 projective
lines3=[];seen=set()
for k in itertools.product(range(7),repeat=3):
    if k==(0,0,0):continue
    fn=next(x for x in k if x!=0);inv=pow(fn,-1,7);can=tuple((x*inv)%7 for x in k)
    if can in seen:continue
    seen.add(canon:=can)
    if all(any((t*k[i])%7 in (3,4) for i in range(3)) for t in range(1,7)):lines3.append(tuple(int(x) for x in k))
print('hitting lines3',len(lines3),lines3,flush=True)
# base n9 rows
bases={
 'n9_Rphibest':[[0,2,4,0,1,0,6,1,3],[6,3,2,4,4,2,2,2,4],[0,0,0,0,0,0,1,2,3]],
 'n9_baseR2':[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]],
 'n6bestR2_plus_line':[[1,0,5,5,1,4,0,0,0],[1,1,5,6,3,0,0,0,0],[0,0,0,0,0,0,1,2,3]],
 'n6orbit5_plus_line':[[0,1,0,1,2,3,0,0,0],[1,2,2,0,5,3,0,0,0],[0,0,0,0,0,0,1,2,3]],
 'n6star_plus_line':[[0,2,3,1,1,0,0,0,0],[1,5,3,2,0,2,0,0,0],[0,0,0,0,0,0,1,2,3]],
 'n6lead_plus_line':[[1,1,2,4,6,4,0,0,0],[5,3,2,1,5,6,0,0,0],[0,0,0,0,0,0,1,2,3]],
 'n6Rphimin_plus_line':[[0,2,0,6,4,0,0,0,0],[2,2,6,0,2,4,0,0,0],[0,0,0,0,0,0,1,2,3]],
 'shear_1_2_plus_line':[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,2,0,0],[0,0,0,0,0,0,1,2,3]],
}
t0=time.time();bestRphi=None;bestR2=None;total=0;perbase={}
for bname,K9raw in bases.items():
    K9=np.array(K9raw,dtype=np.int64);syn=((D9.astype(np.int16)@K9.T.astype(np.int16))%P);codes=syn[:,0].astype(np.int32)+7*syn[:,1].astype(np.int32)+49*syn[:,2].astype(np.int32);g={}
    for c,idx in zip(codes.tolist(),range(len(D9))):g.setdefault(int(c),[]).append(idx)
    g={c:np.array(v,dtype=np.int64) for c,v in g.items()}
    bbestRphi=None;bbestR2=None;cnt=0;bbestrec=None
    for l in lines3:
        larr=np.array(l,dtype=np.int64);mask=((D3.astype(np.int16)@larr.astype(np.int16))%P==0);sol=D3[mask];nonzero=[tuple(int(x) for x in r) for r in sol if any(int(x)!=0 for x in r)];zero=[tuple(int(x) for x in r) for r in sol if all(int(x)==0 for x in r)]
        if len(nonzero)!=2 or len(zero)!=1:print('weird D3 sol',l,len(sol),flush=True);continue
        v=nonzero[0];a_v=sum(1 for x in v if x!=0);vweight=u**a_v;negv=tuple((-x)%7 for x in v)
        for s1 in range(7):
         for s2 in range(7):
          for s3 in range(7):
            s=(s1,s2,s3);allD=[];allW=[]
            targets=[((0,0,0),zero[0],1.0),(((-s1)%7,(-s2)%7,(-s3)%7),v,vweight),((s1,s2,s3),negv,vweight)]
            for target,d3,wf in targets:
                code=target[0]+7*target[1]+49*target[2];idx=g.get(code)
                if idx is None:continue
                ds9=D9[idx];d3arr=np.tile(np.array(d3,dtype=np.int8),(len(idx),1));allD.append(np.concatenate([ds9,d3arr],axis=1));allW.append(w9[idx]*wf)
            D=np.concatenate(allD,axis=0);wt=np.concatenate(allW,axis=0);r=statsD(D,wt);r['s']=list(s);r['line']=list(l);cnt+=1;total+=1
            if bbestRphi is None or r['R_phi']<bbestRphi['R_phi']:bbestRphi=dict(r,base=bname)
            if bbestR2 is None or r['R2']<bbestR2['R2']:bbestR2=dict(r,base=bname)
            if bestRphi is None or r['R_phi']<bestRphi['R_phi']:bestRphi=dict(r,base=bname,K9=K9raw)
            if bestR2 is None or r['R2']<bestR2['R2']:bestR2=dict(r,base=bname,K9=K9raw)
    perbase[bname]={'tested':cnt,'best_Rphi':bbestRphi,'best_R2':bbestR2};print('base',bname,'tested',cnt,'bestRphi',bbestRphi['R_phi'],'line',bbestRphi['line'],'s',bbestRphi['s'],'bestR2',bbestR2['R2'],'wall',round(time.time()-t0,2),flush=True)
out={'lines3':lines3,'bases_count':len(bases),'shears_per_base_line':343,'total_evaluated':total,'per_base':perbase,'best_Rphi':bestRphi,'best_R2':bestR2,'below_n12_Rphi_record_0.569253308209':bestRphi['R_phi']<0.5692533082091198,'Rphi_le0':bestRphi['R_phi']<=0,'wall':time.time()-t0,'note':'all343 shears x8 hitting L3 x8 n9 bases; hitting preserved by first-block K9+line; D sizes etc.'}
OUT.write_text(json.dumps(out,indent=2)+'\n');print('GLOBAL best Rphi',bestRphi['R_phi'],'base',bestRphi['base'],'line',bestRphi['line'],'s',bestRphi['s'],'wall',time.time()-t0);print('best R2',bestR2['R2']);print('wrote',OUT)
