import json,os,math,numpy as np
W=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); R='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs'
u=1/(2*math.cos(math.pi/7)); pstar=0.5260475418008436; R0=0.9468978101681138; Rmin=0.946302473908208; delta=R0-Rmin; loss2=1.0258501554244877-R0; loss3=1.0709741718441768-R0
# Hamming-weight Fourier phi_s=1+u sum_{j=1}^6 zeta^{sj}=1+2u cos(2pi s/7)
phi=[1+2*u*math.cos(2*math.pi*s/7) for s in range(7)]
# w3 off-model u^{|x|} phi
phi_off=[1+2*sum(u**x*math.cos(2*math.pi*s*x/7) for x in range(1,4)) for s in range(7)]
print('u',u,'pstar',pstar,'Hamming phi',phi); print('offmodel phi',phi_off)
out={'u':u,'pstar':pstar,'R0':R0,'Rmin':Rmin,'delta':delta,'loss2':loss2,'loss3':loss3,'ratio2':loss2/delta,'ratio3':loss3/delta,'Hamming_Fourier_phi_s':phi,'offmodel_Fourier_phi_s':phi_off,'Fourier_audit':{'w3_uses':'u^{|x|} per coordinate (absolute/Lee value) phi values 3.0677..0.8679 all positive','actual_weight':'u^{wt(y)} Hamming per-coordinate nonzero weight; single-coordinate Fourier phi_s=1+2u cos(2pi s/7) = '+str(phi)+'; phi_3 and phi_4 are zero (since u=1/(2cosπ/7), cos6π/7=-cosπ/7 →1-1=0); not strictly positive → positive-definiteness/Fourier strict inequality premise fails. Offmodel theorem cannot transfer.','conclusion':'w3 Fourier universal P1<p* certificate INVALID/off-model; reject.'},'pairs':{}}
# load pairs from PodE w1 prep (Hamming pair masses)
for name in ['n21','n24new','n30new']:
 d=np.load(R+'/phase101/pod_e_entropy/members/c7-e-w1/outputs/pairs_'+name+'.npz'); z=d['z'].astype(np.int64); q=d['q']; Z=float(d['Z']); out['pairs'][name]={'N_pairs':len(z),'d':int(d['d']),'Z':Z,'qsum':float(q.sum()),'expected_pair_mass_1_minus1overZ':float(1-1/Z),'qsum_diff':float(q.sum()-(1-1/Z)),'min_weight_pairs':int(d['wt'].min())}
 # evaluate best coordinate-ish t from basis: coordinate seed via max marginal? skip; compute zero functional pplus0 and known distribution?
 print(name,'Npairs',len(z),'Z',Z,'qsum',q.sum(),'expected',1-1/Z)
# gain for candidate distributions reported by search (using individual masses from PodS w2)
cands={'n21_coordinate_w3':{'pplus':.4968534945908336,'p2':0,'p3':0,'note':'base coordinate n21; G=.496853 delta p_eff .496853<p*'},'n24_sparse_best_w2':{'pplus':.49845663482408264,'p2':.03164327260047721*2,'p3':0,'note':'pair mass p2=.0632865452; G negative due loss ratio'},'n30_coordinate_w2':{'pplus':.5101904411334428,'p2':0,'p3':0,'note':'G=.5101904 delta p_eff .51019<p*'},'n21_P99_hill_pmax':{'pplus':.5251337126058179,'p2':None,'p3':None,'note':'Phase99 w1 hillclimb max P1 search; full distribution not independently reconstructed; margin pstar-P1=.000913829; not proof'}}
for k,v in cands.items():
 if v['p2'] is not None:
  G=delta*v['pplus']-loss2*v['p2']-loss3*v['p3']; v['G']=G; v['p_eff']=G/delta; v['G_minus_delta_pstar']=G-delta*pstar; print(k,'G',G,'p_eff',v['p_eff'])
 else: print(k,'P1',v['pplus'],'margin',pstar-v['pplus'])
out['candidates']=cands; out['gain_formula']={'G_A':'delta_A p_+ - loss2_A p2 - loss3_A p3; for A=n21 delta=.000595336259905821, loss2=.07895234525637385 (132.618 delta), loss3=.12407636167606295 (208.414 delta)','p_eff':'G/delta; p_c individual p1+p6=p_+, p2+p5=p2, p3+p4=p3; pair masses q=2u^w/Z already sum both signs so pair q for residue±1 is p_+ contribution.','caveat':'Any rigorous P1 bound must use exact Hamming weights u^{wt}; max p_+ alone not sufficient if p2/p3>0; need G bound. n12 outer ideal Rmin/12=.0462947>gamma, so only n21 relevant.'}
json.dump(out,open(W+'/outputs/independent_phase101_p1_audit.json','w'),indent=1)
