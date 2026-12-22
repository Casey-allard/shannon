"""01_spectrum_n15.py -- full exact n15 coset Rphi/R2/RJ/Rfull spectrum over all F7^5 targets via FFT convolutions; validate t=0 + random direct."""
import itertools,json,math,os,time,importlib.util,numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs'); spec=importlib.util.spec_from_file_location('lib',os.path.join(HERE,'n15_search_lib.py')); lib=importlib.util.module_from_spec(spec); spec.loader.exec_module(lib); U1=lib.U1; phi_m3=lib.fs.phi_m3; LN1U=math.log(1/U1)
from seed_data import K15,K9
SHAPE=(7,)*5; SIZE=7**5; AX=[4-i for i in range(5)]
def shift_arr(arr,k):
 out=arr
 for i,ki in enumerate([int(x)%7 for x in k]):
  if ki: out=np.roll(out,-ki,axis=AX[i])
 return out
def mass_tables(K):
 n=K.shape[1]; delta=np.zeros(SHAPE); delta[(0,)*5]=1.0; Pre=[delta]; PreW=[np.zeros(SHAPE)]
 for j in range(n):
  a=Pre[-1]; aw=PreW[-1]; k=K[:,j]; ap=shift_arr(a,k); am=shift_arr(a,-k); nw=aw+U1*(shift_arr(aw,k)+ap+shift_arr(aw,-k)+am); na=a+U1*(ap+am); Pre.append(na); PreW.append(nw)
 Suf=[None]*(n+1); Suf[n]=delta
 for lev in range(n-1,-1,-1):
  a=Suf[lev+1]; k=K[:,lev]; Suf[lev]=a+U1*(shift_arr(a,k)+shift_arr(a,-k))
 return Pre,PreW,Suf
def spectrum(K):
 K=np.asarray(K,dtype=np.int64)%7; n=K.shape[1]; u=U1; u2=u*u; t0=time.time(); Pre,PreW,Suf=mass_tables(K); ztab=Pre[n].ravel(); Zmin=float(ztab.min()); Zmax=float(ztab.max()); print('Z(t) min/max/zero?',Zmin,Zmax,'z0',float(Suf[0][(0,)*5]),'sec',round(time.time()-t0,2),flush=True)
 F_EP=np.zeros(SHAPE,dtype=np.complex128); F_EL=np.zeros(SHAPE,dtype=np.complex128); F_EC=[]
 for lev in range(n):
  kvec=K[:,lev]; s1=Suf[lev+1]; sm=shift_arr(s1,kvec); sp=shift_arr(s1,-kvec); Dm=s1+u*(sm+sp); Nm=s1*s1+u2*(sm*sm+sp*sp); C=np.ones(SHAPE); pos=Dm>0; C[pos]=Nm[pos]/(Dm[pos]*Dm[pos]); C=np.clip(C,1/7,1); parent=Suf[lev]; f=parent*phi_m3(C); g=parent*(-np.log(C)); h=parent*C; Fp=np.fft.fftn(Pre[lev]); F_EP+=Fp*np.fft.fftn(f); F_EL+=Fp*np.fft.fftn(g); F_EC.append(np.fft.ifftn(Fp*np.fft.fftn(h)).real)
 EP=np.fft.ifftn(F_EP).real.ravel()/ztab; EL=np.fft.ifftn(F_EL).real.ravel()/ztab; Ea=PreW[n].ravel()/ztab; target=Ea*LN1U; Rphi=EP-target; R2=EL-target
 RJ=np.zeros(SIZE)
 for lev in range(n):
  ec=np.fft.ifftn(F_EC[lev]).real.ravel()/ztab; RJ+=-np.log(np.maximum(ec,1e-300))
 RJ=RJ-target
 # unweighted coset size counts via DP u=1
 d=np.zeros(SHAPE); d[(0,)*5]=1.0
 for j in range(n):
  k=K[:,j]; d=d+shift_arr(d,k)+shift_arr(d,-k)
 sizes=np.rint(d.ravel()).astype(np.int64)
 # quadratic collision sum u2
 a=np.zeros(SHAPE); a[(0,)*5]=1.0
 for j in range(n):
  k=K[:,j]; a=a+u2*(shift_arr(a,k)+shift_arr(a,-k))
 Cfull=(a.ravel())/(ztab*ztab); Rfull=-np.log(np.maximum(Cfull,1e-300))-target
 return {'Rphi':Rphi,'R2':R2,'RJ':RJ,'Rfull':Rfull,'Ea':Ea,'target':target,'EP':EP,'EL':EL,'EC_levels':np.array([np.fft.ifftn(F_EC[lev]).real.ravel()/ztab for lev in range(n)]),'Z':ztab,'sizes':sizes,'Cfull':Cfull,'seconds':round(time.time()-t0,2)}
# direct coset extraction from split7+8 syndrome tables for validation
def direct_coset(t):
 K=K15; t=np.asarray(t,dtype=np.int64)%7; a=K[:,:7]; b=K[:,7:]; D7=lib.D7; D8=lib.D8; P5=lib.P5; synL=(D7.astype(np.int16)@a.T)%7; synR=(D8.astype(np.int16)@b.T)%7; cL=(synL.astype(np.int32)*P5).sum(axis=1); cR=(synR.astype(np.int32)*P5).sum(axis=1)
 need=((t[None,:]-synL)%7); ncode=(need.astype(np.int32)*P5).sum(axis=1)
 from collections import defaultdict
 rmap=defaultdict(list)
 for j,v in enumerate(cR): rmap[int(v)].append(j)
 rows=[]; wts=[]
 for i,v in enumerate(ncode):
  js=rmap.get(int(v))
  if not js: continue
  for j in js: rows.append((i,j))
 if not rows: return np.zeros((0,15),dtype=np.int8),np.zeros(0,dtype=np.int16)
 idxL=np.array([r[0] for r in rows]); idxR=np.array([r[1] for r in rows]); D=np.hstack([D7[idxL],D8[idxR]]); wt=lib.W7[idxL].astype(np.int16)+lib.W8[idxR].astype(np.int16); return D,wt
def main():
 t0=time.time(); res=spectrum(K15); print('spectrum sec',res['seconds'],flush=True)
 R=res['Rphi']; order=np.argsort(R); r0=int(order[0]); rmax=int(np.argmax(R)); print('Rphi min',R[r0],'at code',r0,'vec',np.base_repr(r0,7).zfill(5) if False else [ (r0//(7**i))%7 for i in range(5)],'count<=min+1e-12',int(np.sum(R<=R[r0]+1e-12)),'max',R[rmax],'at',rmax,'baseline spec[0]',R[0],flush=True)
 # validate direct t=0 and random + extrema
 checks=[]
 D0,wt0=direct_coset(np.zeros(5,dtype=np.int64)); w0=np.array([U1**int(x) for x in wt0]); s0=lib.fs.stats_fast(D0,w0,15); print('direct0 D',len(D0),'Rphi',s0['R_phi'],'spec0',R[0],'diff',R[0]-s0['R_phi'],flush=True)
 targets=[np.zeros(5,dtype=np.int64),np.array([(r0//(7**i))%7 for i in range(5)],dtype=np.int64),np.array([(rmax//(7**i))%7 for i in range(5)],dtype=np.int64),np.array([1,0,0,0,0]),np.array([3,2,4,1,5])]
 for t in targets:
  D,wt=direct_coset(t); w=np.array([U1**int(x) for x in wt]); st=lib.fs.stats_fast(D,w,15); code=int(sum(int(t[i])*7**i for i in range(5))); checks.append({'t':t.tolist(),'code':code,'D':int(len(D)),'direct_Rphi':float(st['R_phi']),'spec_Rphi':float(R[code]),'diff_Rphi':float(R[code]-st['R_phi']),'direct_R2':float(st['R2']),'spec_R2':float(res['R2'][code]),'spec_RJ':float(res['RJ'][code]),'direct_RJ':float(st['R_J'])}); print('check',t,'D',len(D),'Rphi diff',R[code]-st['R_phi'],'R2 diff',res['R2'][code]-st['R2'],flush=True)
 # save npz arrays + summary json
 np.savez_compressed(os.path.join(OUT,'n15_coset_arrays.npz'),Rphi=R,R2=res['R2'],RJ=res['RJ'],Rfull=res['Rfull'],Ea=res['Ea'],target=res['target'],Z=res['Z'],sizes=res['sizes'],Cfull=res['Cfull'],EC_levels=res['EC_levels'])
 # orbits under sign t→-t: code negative map
 neg=np.zeros(SIZE,dtype=np.int32)
 for code in range(SIZE):
  x=code; y=0
  for i in range(5): y+=((7-(x%7))%7)*(7**i); x//=7
  neg[code]=y
 pairs=sum(1 for i in range(SIZE) if i<neg[i]); fixed=int(np.sum(neg==np.arange(SIZE)))
 top=sorted(range(SIZE),key=lambda i:R[i])[:20]; low=sorted(range(SIZE),key=lambda i:-R[i])[:20]
 def vec(c): return [(c//(7**i))%7 for i in range(5)]
 print('orbits pairs',pairs,'fixed',fixed,'min orbit values',[(int(i),vec(int(i)),float(R[i])) for i in order[:8]],'neg equality maxdiff',np.max(np.abs(R-R[neg])),flush=True)
 out={'K15':K15.tolist(),'K9':K9.tolist(),'SIZE':SIZE,'dim':5,'Z_min':float(res['Z'].min()),'Z_max':float(res['Z'].max()),'Z_at_0':float(res['Z'][0]),'baseline_spec_Rphi':float(R[0]),'baseline_direct_Rphi':float(s0['R_phi']),'baseline_direct_R2':float(s0['R2']),'baseline_direct_RJ':float(s0['R_J']),'min_Rphi':float(R[r0]),'min_code':int(r0),'min_t':vec(int(r0)),'min_multiplicity_tol1e-12':int(np.sum(R<=R[r0]+1e-12)),'max_Rphi':float(R[rmax]),'max_code':int(rmax),'max_t':vec(int(rmax)),'argmin_count_below_baseline_tol1e-12':int(np.sum(R<R[0]-1e-12)),'argmin_count_below_baseline_tol1e-9':int(np.sum(R<R[0]-1e-9)),'top20_Rphi':[{'code':int(i),'t':vec(int(i)),'Rphi':float(R[i]),'R2':float(res['R2'][i]),'RJ':float(res['RJ'][i]),'size':int(res['sizes'][i]),'Z':float(res['Z'][i])} for i in top],'worst20_Rphi':[{'code':int(i),'t':vec(int(i)),'Rphi':float(R[i]),'R2':float(res['R2'][i]),'RJ':float(res['RJ'][i]),'size':int(res['sizes'][i]),'Z':float(res['Z'][i])} for i in low],'checks':checks,'neg_map_maxdiff':float(np.max(np.abs(R-R[neg]))),'sign_orbits_pairs':pairs,'sign_fixed':fixed,'size_distribution':{str(int(k)):int(v) for k,v in zip(*np.unique(res['sizes'],return_counts=True))},'Rphi_summary':{'min':float(R.min()),'max':float(R.max()),'mean':float(R.mean()),'std':float(R.std())},'R2_summary':{'min':float(res['R2'].min()),'max':float(res['R2'].max())},'RJ_summary':{'min':float(res['RJ'].min()),'max':float(res['RJ'].max())},'seconds':round(time.time()-t0,2)}
 json.dump(out,open(os.path.join(OUT,'01_coset_spectrum_n15.json'),'w'),indent=1); print('DONE',out['seconds'],'min',out['min_Rphi'],out['min_t'],'belowbase',out['argmin_count_below_baseline_tol1e-9'],flush=True)
if __name__=='__main__': main()
