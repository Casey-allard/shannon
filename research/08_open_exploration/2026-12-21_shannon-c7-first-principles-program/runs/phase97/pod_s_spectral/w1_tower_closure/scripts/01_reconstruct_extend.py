"""Independent reconstruction atoms n3..n21, q vectors n21/n12, formula; extend F2+additive Pareto closure to N=900."""
import itertools,json,math,os,time,importlib.util,numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
root='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs'
def load(nm,fn):
 sp=importlib.util.spec_from_file_location(nm,os.path.join(HERE,fn)); m=importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m
fs=load('fs','fast_stats_m3.py'); U1=fs.U1; n15=load('n15','n15_search_lib.py'); n18=load('n18','n18_lib.py'); n21l=load('n21','n21_lib.py')
d91=json.load(open(os.path.join(root,'phase91/pod_s_spectral/w1_factor_audit/outputs/01_factor_audit.json')))
K3=np.array([[1,2,3]],dtype=np.int64)
K6raw=np.array([[0,0,0,1,2,3],[3,1,2,0,0,1]],dtype=np.int64)
def rref(K):
 A=np.array(K,dtype=np.int64)%7; r=0; m,n=A.shape
 for c in range(n):
  piv=next((i for i in range(r,m) if A[i,c]),None)
  if piv is None: continue
  A[[r,piv]]=A[[piv,r]]; A[r]=A[r]*pow(int(A[r,c]),-1,7)%7
  for i in range(m):
   if i!=r: A[i]=(A[i]-int(A[i,c])*A[r])%7
  r+=1
 return A[:r]
K6=rref(K6raw)
K9=np.array([[1,4,0,5,0,6,1,3,1],[0,0,1,0,0,3,0,2,6],[0,0,0,0,1,3,5,6,4]],dtype=np.int64)
K12=np.array(d91['n12current_D153']['K_rows'],dtype=np.int64); K15=np.array(d91['n15final_D563']['K_rows'],dtype=np.int64); K18=np.array(d91['n18new_D2069']['K_rows'],dtype=np.int64); K21=np.array(d91['n21_current_D7721']['K_rows'],dtype=np.int64)
def build_small(K):
 n=K.shape[1]; T=np.array(list(itertools.product([0,1,6],repeat=n)),dtype=np.int8); syn=(T.astype(np.int16)@K.T)%7; m=(syn==0).all(axis=1); D=T[m]; wt=np.count_nonzero(D,axis=1).astype(np.int16); return D,wt
def stats_atom(D,wt,n):
 w=np.array([U1**int(x) for x in wt]); s=fs.stats_fast(D,w,n); r=w/w.sum(); pm=[float(r[D[:,j]!=0].sum()) for j in range(n)]; bj=int(np.argmax(pm)); return {'n':n,'D':int(len(D)),'R':float(s['R_phi']),'R2':float(s['R2']),'RJ':float(s['R_J']),'Rfull':float(s['R_full']),'Ea':float(s['E_a']),'target':float(s['target']),'Cfull':float(s['C_full']),'pmax':float(pm[bj]),'j':bj,'pnz':pm,'Z':float(w.sum())}
atoms={}; t0=time.time()
D3,w3=build_small(K3); atoms[3]=stats_atom(D3,w3,3)
D6,w6=build_small(K6); atoms[6]=stats_atom(D6,w6,6)
D9,w9=build_small(K9); atoms[9]=stats_atom(D9,w9,9)
D12,w12=build_small(K12); atoms[12]=stats_atom(D12,w12,12)
D15,w15=n15.buildD(K15); atoms[15]=stats_atom(D15,w15,15)
D18,w18=n18.buildD(K18); atoms[18]=stats_atom(D18,w18,18)
D21,w21=n21l.buildD(K21); atoms[21]=stats_atom(D21,w21,21)
print('ATOMS',[(n,atoms[n]['R'],atoms[n]['pmax'],atoms[n]['j'],atoms[n]['D']) for n in sorted(atoms)],'sec',round(time.time()-t0,2),flush=True)
# q vectors: n12 cosets via full ternary enumeration; n21 cosets via own MITM split10+11
T12all=np.array(list(itertools.product([0,1,6],repeat=12)),dtype=np.int8); wt12=np.count_nonzero(T12all,axis=1).astype(np.int16); syn12=(T12all.astype(np.int16)@K12.T)%7
def enc(V,base=7):
 V=np.asarray(V,dtype=np.int64)%7; c=np.zeros(V.shape[:-1],dtype=np.int64)
 for i in range(V.shape[-1]): c+=V[...,i]*(base**i)
 return c
def q_from_rows(rows,wt):
 w=np.array([U1**int(x) for x in wt]); Z=float(w.sum()); p=w/Z; return np.array([float(p[rows[:,k]!=0].sum()) for k in range(rows.shape[1])]),Z
def q_cosets12():
 q=[]
 for c in (0,1):
  t=(c*np.array([0,0,0,5],dtype=np.int64))%7; code=int(enc(t[None,:])[0]); idx=np.flatnonzero(syn12.astype(np.int64)@ (7**np.arange(4,dtype=np.int64))==code); rows=T12all[idx]; wt=wt12[idx]; qq,Z=q_from_rows(rows,wt); q.append(qq); print('n12 coset',c,'size',len(rows),'Z',Z,flush=True)
 return q
def q_cosets21():
 T10=np.array(list(itertools.product([0,1,6],repeat=10)),dtype=np.int8); T11=np.array(list(itertools.product([0,1,6],repeat=11)),dtype=np.int8); wt10=np.count_nonzero(T10,axis=1).astype(np.int16); wt11=np.count_nonzero(T11,axis=1).astype(np.int16)
 sL=(T10.astype(np.int16)@K21[:,:10].T)%7; sR=(T11.astype(np.int16)@K21[:,10:].T)%7; cL=enc(sL); cR=enc(sR); order=np.argsort(cR,kind='stable'); scR=cR[order]
 q=[]
 for c in (0,1):
  t=(c*np.array([0,0,3,0,0,6,0],dtype=np.int64))%7; tc=int(enc(t[None,:])[0]); rowsL=[]; rowsR=[]
  # group by left syndrome code
  uL,idxL,invL=np.unique(cL,return_index=True,return_inverse=True)
  # build dict code->indices for left more direct
  d={}
  for i,code in enumerate(cL): d.setdefault(int(code),[]).append(i)
  for v in uL:
   need=(t-sL[idxL[invL==0][0]] if False else None)
  # easier loop over unique right codes? use target - right
  from collections import defaultdict
  rmap=defaultdict(list)
  for j,code in enumerate(cR): rmap[int(code)].append(j)
  for clv,ii in d.items():
   # target - left digitwise: decode t and sL[ii0]
   i0=ii[0]; need=tuple(int((int(t[k])-int(sL[i0,k]))%7) for k in range(7)); nc=sum(need[k]*(7**k) for k in range(7)); js=rmap.get(nc)
   if not js: continue
   for i in ii:
    for j in js: rowsL.append(i); rowsR.append(j)
  rows=np.hstack([T10[np.array(rowsL)],T11[np.array(rowsR)]]); wt=wt10[np.array(rowsL)].astype(np.int32)+wt11[np.array(rowsR)].astype(np.int32); qq,Z=q_from_rows(rows,wt.astype(np.int16)); q.append(qq); print('n21 coset',c,'size',len(rows),'Z',Z,flush=True)
 return q
q12=q_cosets12(); q21=q_cosets21(); Q={'n12':q12,'n21':q21}
# scalar coset R values, deltas
R_A0={'n12':float(fs.stats_fast(T12all[syn12.astype(np.int64)@(7**np.arange(4,dtype=np.int64))==0],np.array([U1**int(x) for x in wt12[syn12.astype(np.int64)@(7**np.arange(4,dtype=np.int64))==0]]),12)['R_phi'])}
# compute R_A0 from coset0 rows instead redo cleanly
def R_from_qrows(rows,wt):
 w=np.array([U1**int(x) for x in wt]); return float(fs.stats_fast(rows,w,rows.shape[1])['R_phi'])
# get R_A0 and R_At via cosets directly for12; for21 use direct D21 R from atom and coset+t q rows? need rows saved: rcompute q only; recompute minimal R values from saved? skip exact R from q; build cosets rows again function returning rows too would be better; we can derive R_At from Phase96/H? do direct later
# For DP need R_A0, delta: use values from Phase96 exact/known scalar? independently compute coset stats by re-extracting rows quickly
# Save q vectors and atoms now
# quick scalar table from available Phase95 exact? we'll recompute cosets returning rows in helper below modification
json.dump({'atoms':atoms,'q':{'n21':[q.tolist() for q in q21],'n12':[q.tolist() for q in q12]},'q_max21':[float(x.max()) for x in q21],'q_max12':[float(x.max()) for x in q12]},open(os.path.join(OUT,'01_atoms_q.json'),'w'),indent=1)
print('q21 max',q21[0].max(),q21[0].argmax(),q21[1].max(),q21[1].argmax(),'q12 max',q12[0].max(),q12[0].argmax(),q12[1].max(),q12[1].argmax(),flush=True)
