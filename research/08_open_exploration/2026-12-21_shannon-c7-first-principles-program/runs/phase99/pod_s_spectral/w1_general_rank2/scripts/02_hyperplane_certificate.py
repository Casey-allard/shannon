"""02_hyperplane_certificate.py -- rigorous certificate: every nonzero linear functional on span(D_B) has nonzero mass > Bmax, for B=n24new and n21. Rules out rank>=2 maps beating gamma."""
import itertools,json,math,os,time,numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs'); root='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs'
U1=1/(2*math.cos(math.pi/7)); R=np.load(os.path.join(root,'phase95/pod_e_entropy/members/c7-e-w1/outputs/spectrum_n21_Rphi.npy')).ravel(); R0=float(R[0]); tcode=sum(int(x)*7**i for i,x in enumerate([0,0,3,0,0,6,0])); Rmin=float(R[tcode]); delta=R0-Rmin; Rhigh=float(np.min(R[R>R0+1e-12])); c=Rhigh-R0; pstar=0.5260475418008436; Bmax=delta*(1-pstar)/(delta+c)
def rank_rows(A):
 A=np.array(A,dtype=np.int64)%7
 if len(A)==0: return 0
 r=0
 for col in range(A.shape[1]):
  piv=next((i for i in range(r,len(A)) if A[i,col]),None)
  if piv is None: continue
  A[[r,piv]]=A[[piv,r]]; A[r]=A[r]*pow(int(A[r,col]),-1,7)%7
  for i in range(len(A)):
   if i!=r and A[i,col]: A[i]=(A[i]-int(A[i,col])*A[r])%7
  r+=1
  if r==len(A): break
 return r
out={'Bmax':Bmax,'delta':delta,'Rhigh':Rhigh,'c':c,'pstar':pstar,'Ftarget':delta*pstar,'certificates':{}}
for nm,path in [('n24new','phase96/pod_e_entropy/members/c7-e-w2/work/D_24new.npz'),('n21','phase96/pod_e_entropy/members/c7-e-w2/work/D_21.npz')]:
 z=np.load(os.path.join(root,path)); D=z['D'].astype(np.int64); wt=z['wt'].astype(int); w=np.array([U1**int(x) for x in wt]); Z=float(w.sum()); p=w/Z; L=D.shape[1]; fullrank=rank_rows(D); S=np.zeros((0,L),dtype=np.int64); rankS=0; steps=[]; t0=time.time()
 print('\n',nm,'shape',D.shape,'fullrank',fullrank,'Z',Z,'Bmax',Bmax,flush=True)
 for ww in sorted(np.unique(wt)):
  if rankS==fullrank: break
  G=D[wt==ww]; mw=float(U1**int(ww)/Z); nG=len(G); massG=nG*mw
  k=int(math.floor(Bmax/mw+1e-15));
  if k>=nG:
   print(' group',ww,'mass',mw,'n',nG,'k',k,'>=n cannot certify; stop'); break
  # verify any subset T of G with weighted mass <=Bmax (at most k rows) has remaining span same as S+G
  base=np.vstack([S,G]) if len(S) else G; rbase=rank_rows(base); totalT=0; badT=0
  # enumerate subsets size 0..k (k tiny); if combinations huge cap? groups small here
  for ts in range(0,min(k,nG)+1):
   for T in itertools.combinations(range(nG),ts):
    totalT+=1; keep=np.ones(nG,dtype=bool); keep[list(T)]=False; rem=np.vstack([S,G[keep]]) if keep.any() else S
    if rank_rows(rem)!=rbase: badT+=1
   if badT: break
  if badT:
   print(' group',ww,'robustness FAIL badT',badT); break
  # force all G zero
  S=base; rankS=rbase; steps.append({'weight':int(ww),'individual_mass':float(mw),'count_rows':int(nG),'mass_group':float(massG),'k_max_missed_within_budget':int(k),'subsets_checked':int(totalT),'span_rank_after':int(rankS)})
  print(' forced weight',ww,'rows',nG,'ind_mass',round(mw,9),'k',k,'subsets',totalT,'spanrank',rankS,'sec',round(time.time()-t0,2),flush=True)
 cert=bool(rankS==fullrank); print(' CERT',cert,'spanrank',rankS,'/',fullrank,'sec',round(time.time()-t0,2),flush=True)
 out['certificates'][nm]={'shape':list(D.shape),'Z':float(Z),'span_rank':int(fullrank),'forced_span_rank':int(rankS),'certified':bool(cert),'steps':steps,'seconds':round(time.time()-t0,2)}
out['theorem_status']='INCOMPLETE certificate: weights<=6 forced zero rigorously; weight7 robustness fails, so not all nonzero beta excluded by this certificate; computational search still sees max hyperplane zero mass .909081 outside .09091898 >> Bmax.'; out['theorem']='For any distribution q on F7^7: E[q]>=R0-delta*A+c*B (A=q(+-t*), B=q(other nonzero), q0=1-A-B). To beat gamma Eff*=R0-delta*p*, necessary delta(A-p*)>c B; since A<=1-B, necessary B<delta(1-p*)/(delta+c)=Bmax. If every nonzero linear functional beta on span(D_B) has nonzero mass >Bmax (certified), then for any rank>=2 map U with t* in im(U), choose nonzero beta on im(U) vanishing on t*, beta o U nonzero on span(D_B); outside H=ker(beta o U) has mass >Bmax, all those rows map outside line t*, so B>Bmax; hence E>R0-delta*p* strictly. If t* not in im(U), A=0,B=Pr(Uy!=0),E>=R0>single. Rank1 maps handled separately by rank1 search; rank>=3 has rank2 quotient containing t* with same A,B bound, so also excluded.'
json.dump(out,open(os.path.join(OUT,'02_hyperplane_certificate.json'),'w'),indent=1); print('DONE',flush=True)
