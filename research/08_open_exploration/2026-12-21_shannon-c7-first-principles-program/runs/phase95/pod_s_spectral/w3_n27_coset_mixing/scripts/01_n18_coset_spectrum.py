#!/usr/bin/env python3
"""Phase 95: full n18 D2069 coset spectrum over F7^6 via FFT convolution (adapted from w1 n15 spectrum)."""
import importlib.util,json,math,os,time,numpy as np
HERE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)));OUT=os.path.join(HERE,'outputs');ROOT=os.path.abspath(os.path.join(HERE,'..','..','..','..'))
spec=importlib.util.spec_from_file_location('n21lib',os.path.join(ROOT,'runs/phase72/pod_e_entropy/members/c7-e-w1/scripts/n21_lib.py'));lib=importlib.util.module_from_spec(spec);spec.loader.exec_module(lib)
U1=lib.U1;LN1U=lib.LN1U;phi_m3=lib.phi_fast
K=np.array(json.load(open(os.path.join(ROOT,'runs/phase79/pod_s_spectral/w2_n36_n39/outputs/01_lifts.json')))['factors']['n18new']['K_rows'],dtype=np.int64)
r=6;n=18;SIZE=7**r;SHAPE=(7,)*r;AX=[r-1-i for i in range(r)];u=U1;u2=u*u
def shift_arr(arr,k):
 out=arr
 for i,ki in enumerate([int(x)%7 for x in k]):
  if ki: out=np.roll(out,-ki,axis=AX[i])
 return out
def mass_tables(K):
 delta=np.zeros(SHAPE);delta[(0,)*r]=1.0;Pre=[delta];PreW=[np.zeros(SHAPE)]
 for j in range(n):
  a=Pre[-1];aw=PreW[-1];k=K[:,j];ap=shift_arr(a,k);am=shift_arr(a,-k);nw=aw+u*(shift_arr(aw,k)+ap+shift_arr(aw,-k)+am);na=a+u*(ap+am);Pre.append(na);PreW.append(nw)
 Suf=[None]*(n+1);Suf[n]=delta
 for lev in range(n-1,-1,-1):
  a=Suf[lev+1];k=K[:,lev];Suf[lev]=a+u*(shift_arr(a,k)+shift_arr(a,-k))
 return Pre,PreW,Suf
t0=time.time();Pre,PreW,Suf=mass_tables(K);ztab=Pre[n].ravel();print('Z range',ztab.min(),ztab.max(),'rel',(ztab.max()-ztab.min())/ztab.max(),'sec',time.time()-t0,flush=True)
F_EP=np.zeros(SHAPE,dtype=np.complex128);F_EL=np.zeros(SHAPE,dtype=np.complex128);F_EC=[]
for lev in range(n):
 kvec=K[:,lev];s1=Suf[lev+1];sm=shift_arr(s1,kvec);sp=shift_arr(s1,-kvec);Dm=s1+u*(sm+sp);Nm=s1*s1+u2*(sm*sm+sp*sp);C=np.ones(SHAPE);pos=Dm>0;C[pos]=Nm[pos]/(Dm[pos]*Dm[pos]);C=np.clip(C,1/7,1);parent=Suf[lev];f=parent*phi_m3(C);g=parent*(-np.log(C));h=parent*C;Fp=np.fft.fftn(Pre[lev]);F_EP+=Fp*np.fft.fftn(f);F_EL+=Fp*np.fft.fftn(g);F_EC.append(np.fft.ifftn(Fp*np.fft.fftn(h)).real)
EP=np.fft.ifftn(F_EP).real.ravel()/ztab;EL=np.fft.ifftn(F_EL).real.ravel()/ztab;Ea=PreW[n].ravel()/ztab;target=Ea*LN1U;Rphi=EP-target;R2=EL-target
RJ=np.zeros(SIZE)
EClev=[]
for lev in range(n):
 ec=np.fft.ifftn(F_EC[lev]).real.ravel()/ztab;EClev.append(ec);RJ+=-np.log(np.maximum(ec,1e-300))
RJ=RJ-target
# sizes via u=1
d=np.zeros(SHAPE);d[(0,)*r]=1.0
for j in range(n):
 k=K[:,j];d=d+shift_arr(d,k)+shift_arr(d,-k)
sizes=np.rint(d.ravel()).astype(np.int64)
a=np.zeros(SHAPE);a[(0,)*r]=1.0
for j in range(n):
 k=K[:,j];a=a+u2*(shift_arr(a,k)+shift_arr(a,-k))
Cfull=a.ravel()/(ztab*ztab);Rfull=-np.log(np.maximum(Cfull,1e-300))-target
print('Rphi[0]',Rphi[0],'R2[0]',R2[0],'RJ[0]',RJ[0],'Rfull[0]',Rfull[0],'Ea0',Ea[0],'Z0',ztab[0],flush=True)
order=np.argsort(Rphi);print('min Rphi',Rphi[order[0]],'code',int(order[0]),'below_baseline count',int(np.sum(Rphi<Rphi[0]-1e-12)),'top10',[(int(i),float(Rphi[i]),float(R2[i]),float(Ztab_i)) for i,Ztab_i in [(int(i),float(ztab[i])) for i in order[:10]]],flush=True)
np.savez_compressed(os.path.join(OUT,'n18_coset_arrays.npz'),Rphi=Rphi,R2=R2,RJ=RJ,Rfull=Rfull,Ea=Ea,target=target,Z=ztab,sizes=sizes,Cfull=Cfull,EC_levels=np.array(EClev))
summary={'K18':K.tolist(),'SIZE':SIZE,'dim':r,'baseline_Rphi':float(Rphi[0]),'baseline_R2':float(R2[0]),'baseline_RJ':float(RJ[0]),'baseline_Z':float(ztab[0]),'Z_min':float(ztab.min()),'Z_max':float(ztab.max()),'Z_rel_range':float((ztab.max()-ztab.min())/ztab.max()),'Rphi_min':float(Rphi.min()),'argmin':int(np.argmin(Rphi)),'below_baseline_count_tol1e-12':int(np.sum(Rphi<Rphi[0]-1e-12)),'top10':[{'code':int(i),'Rphi':float(Rphi[i]),'R2':float(R2[i]),'Z':float(ztab[i]),'size':int(sizes[i])} for i in order[:10]],'seconds':round(time.time()-t0,2)}
json.dump(summary,open(os.path.join(OUT,'01_n18_coset_spectrum.json'),'w'),indent=1);print('done',summary['seconds'],flush=True)
