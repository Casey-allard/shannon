#!/usr/bin/env python3
"""Phase52/w4: n18 shear extensions of n15 record K15=D141+line h3, sampled structured broad."""
import itertools,json,math,pathlib,time
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
OUT=ROOT/'outputs'/'01_n18_shears.json';P=7;u=1/(2*math.cos(math.pi/7));LN=math.log(1/u)
D12=np.array(list(itertools.product((0,1,6),repeat=12)),dtype=np.int8);a12=np.sum(D12!=0,axis=1);w12=(u**a12).astype(float)
D3=np.array(list(itertools.product((0,1,6),repeat=3)),dtype=np.int8);a3=np.sum(D3!=0,axis=1);w3=(u**a3).astype(float)
K12=np.array([[6,4,4,0,0,3,1,4,0,2,0,6],[6,6,1,0,0,0,2,4,4,2,0,3],[0,0,0,0,0,1,0,0,3,0,0,2],[2,2,4,1,2,2,1,2,4,0,3,6]],dtype=np.int64)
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
    n=D.shape[1];Z=float(wt.sum());prob=wt/Z;aa=np.sum(D!=0,axis=1);E=float(np.sum(prob*aa));target=E*LN;Cfull=float(np.sum(prob*prob));EC=np.zeros(n);El=np.zeros(n);Ep=np.zeros(n);dl=[tuple(int(x) for x in r) for r in D];pl=prob.tolist()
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
t0=time.time();syn=((D12.astype(np.int16)@K12.T.astype(np.int16))%P).astype(np.int32);codes=syn[:,0]+7*syn[:,1]+49*syn[:,2]+343*syn[:,3];g12={}
for c,idx in zip(codes.tolist(),range(len(D12))):g12.setdefault(int(c),[]).append(idx)
g12={c:np.array(v,dtype=np.int64) for c,v in g12.items()}
L=np.array([1,2,3],dtype=np.int64);vals=((D3.astype(np.int16)@L.astype(np.int16))%P).astype(int);g3={}
for c,idx in zip(vals.tolist(),range(len(D3))):g3.setdefault(int(c),[]).append(idx)
g3={c:np.array(v,dtype=np.int64) for c,v in g3.items()};print('g12',len(g12),'g3 sizes',{k:len(v) for k,v in g3.items()},'time',round(time.time()-t0,2),flush=True)
v=np.array([1,1,6],dtype=np.int8);negv=np.array([6,6,1],dtype=np.int8);av=3;wv=u**av
def enc4(a):return a[0]+7*a[1]+49*a[2]+343*a[3]
def eval_s(s):
    s1,s2,s3,s4,s5=s;Dall=[];Wall=[]
    # t=0
    i12=g12.get(0);i3=g3.get(0)
    if i12 is not None and i3 is not None:
        A=D12[i12];B=D3[i3];D=np.concatenate([np.repeat(A,len(B),axis=0),np.tile(B,(len(A),1))],axis=1);Z=np.repeat(w12[i12],len(B))*np.tile(w3[i3],len(A));D=np.concatenate([D,np.zeros((len(D),3),dtype=np.int8)],axis=1);Dall.append(D);Wall.append(Z)
    # t=+1 d3=v target (-s12,-s5)
    t12=((-s1)%7,(-s2)%7,(-s3)%7,(-s4)%7);t5=(-s5)%7;i12=g12.get(enc4(t12));i3=g3.get(t5)
    if i12 is not None and i3 is not None:
        A=D12[i12];B=D3[i3];D=np.concatenate([np.repeat(A,len(B),axis=0),np.tile(B,(len(A),1))],axis=1);Z=np.repeat(w12[i12],len(B))*np.tile(w3[i3],len(A))*wv;d3arr=np.tile(v,(len(D),1));D=np.concatenate([D,d3arr],axis=1);Dall.append(D);Wall.append(Z)
    # t=-1 d3=-v target (+s12,+s5)
    i12=g12.get(enc4((s1,s2,s3,s4)));i3=g3.get(s5)
    if i12 is not None and i3 is not None:
        A=D12[i12];B=D3[i3];D=np.concatenate([np.repeat(A,len(B),axis=0),np.tile(B,(len(A),1))],axis=1);Z=np.repeat(w12[i12],len(B))*np.tile(w3[i3],len(A))*wv;d3arr=np.tile(negv,(len(D),1));D=np.concatenate([D,d3arr],axis=1);Dall.append(D);Wall.append(Z)
    if not Dall:return None
    D=np.concatenate(Dall,axis=0);wt=np.concatenate(Wall,axis=0);r=statsD(D,wt);r['s']=list(s);return r
# validate s0
r0=eval_s((0,0,0,0,0));print('s0 D',r0['D_size'],'Rphi',r0['R_phi'],'R2',r0['R2'],'RJ',r0['R_J'],'Rfull',r0['R_full'],'E',r0['E'],'target',r0['target'],'Cfull',r0['C_full'],'time',round(time.time()-t0,2),flush=True)
rng=np.random.default_rng(525252);bestRphi=dict(r0);bestR2=dict(r0);tested=0;records=[]
# structured sets: 1-sparse, 2-sparse, random; include s5 scans
ss=set()
ss.add((0,0,0,0,0))
for i in range(5):
 for val in range(1,7):
  a=[0]*5;a[i]=val;ss.add(tuple(a))
for val in range(7):ss.add((0,0,0,0,val))
# random 450
for _ in range(450):ss.add(tuple(int(x) for x in rng.integers(0,7,size=5)))
# also grid low entries combinations? all s with entries in {0,1,6} 3^5=243
for s in itertools.product((0,1,2,6),repeat=5):ss.add(s)
print('planned',len(ss),flush=True)
for s in ss:
    r=eval_s(s);tested+=1
    if r['R_phi']<bestRphi['R_phi']:bestRphi=r;print('improve Rphi',r['R_phi'],'s',list(s),'D',r['D_size'],'time',round(time.time()-t0,2),flush=True)
    if r['R2']<bestR2['R2']:bestR2=r
    if tested%100==0:print('tested',tested,'bestRphi',bestRphi['R_phi'],'time',round(time.time()-t0,2),flush=True)
out={'baseline_s0':r0,'tested':tested,'planned':len(ss),'best_Rphi':bestRphi,'best_R2':bestR2,'below_n12_record':bestRphi['R_phi']<0.5692533082091198,'below_prior_n18_D141_K6min':bestRphi['R_phi']<0.8661007125431222,'Rphi_le0':bestRphi['R_phi']<=0,'wall':time.time()-t0,'K18_s0':[[6,4,4,0,0,3,1,4,0,2,0,6,0,0,0,0,0,0],[6,6,1,0,0,0,2,4,4,2,0,3,0,0,0,0,0,0],[0,0,0,0,0,1,0,0,3,0,0,2,0,0,0,0,0,0],[2,2,4,1,2,2,1,2,4,0,3,6,0,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,0,1,2,3,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,2,3]],'note':'sampled structured broad; S full16807 not exhaustively evaluated.'}
OUT.write_text(json.dumps(out,indent=2)+'\n');print('BEST Rphi',bestRphi['R_phi'],'s',bestRphi['s'],'D',bestRphi['D_size'],'wall',time.time()-t0);print('wrote',OUT)
