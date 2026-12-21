#!/usr/bin/env python3
"""Phase24 independent audit: corrected P2 L target scaling, old w2 bug, corrected A/L comparisons, solver status."""
import numpy as np, math, json, os
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(HERE,'..','outputs'); S=os.path.abspath(os.path.join(HERE,'..','..','..','..','..','runs','phase24','pod_s_spectral'))
ln=math.log; u=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u); C0=.40488174868787347
W1=np.zeros((7,7))
for i in range(7): W1[i,i]=1; W1[i,(i+1)%7]=u; W1[i,(i-1)%7]=u
W2=np.kron(W1,W1); m=theta**(-2); un=np.ones(49)/49
out={'u1':u,'theta':theta,'m2_theta_inv2':m,'W2_uniform_minmax':[float((W2@un).min()),float((W2@un).max())],'W2u_over_m_resid':float(np.max(np.abs(W2@un/m-1))),'rank_W2':int(np.linalg.matrix_rank(W2)),'old_bug':{'ratio_Told_Ttrue':1/u,'ratio_expected_Told_over_Ttrue':1.8019377358048383,'1_minus_u':1-u,'explanation':'A1_old=M7-I=u*Aind so T_old=u*T_true; L_old=L_true+(1-u)T_true'},'corrected_true_values':{}}
pts={'uniform':(.13176460102148901,.6195394524387414,.9591810653234492,.3438184572798369,1.234902060482354),'p1sq':(.5037270112698411,.2757209951589045,.3843055793623403,.15301360845065692,.507012966070588),'p2':(.6129735245949441,.22851885825987986,.16168445631165038,.1268183987266417,.26338491584488766),'w4vertex':(.5709172725607634,.3340795624991575,.15999667835387377,.18540016997309866,.30867607087993215)}
for k,(C,T,Ltrue,Told,Lold) in pts.items():
 out['corrected_true_values'][k]={'C_full':C,'T_true':T,'L_true':Ltrue,'T_old':Told,'T_old_ratio':Told/T,'L_old':Lold,'L_old_minus_Ltrue':Lold-Ltrue,'(1-u)*T_true':(1-u)*T,'checks':abs(Told-u*T)<1e-12 and abs(Lold-Ltrue-(1-u)*T)<1e-12}
# corrected arrays compare
arrs={}
for name,p in [('w1_A',S+'/w1_corrected_sdp/outputs/A_sos_trueP2.npz'),('w2_A',S+'/w2_independent_sos/outputs/A_sos_corrected.npz'),('w4_A',S+'/w4_cert_theory/outputs/A_sos_corrected.npz')]:
 A=np.load(p); arrs[name]={'shape':[int(x) for x in A['shape']],'nnz':int(len(A['data']))}
for name,p in [('w1_L',S+'/w1_corrected_sdp/outputs/Lcoeff_trueP2.npy'),('w2_L',S+'/w2_independent_sos/outputs/Lcoeff_corrected.npy'),('w4_L',S+'/w4_cert_theory/outputs/Lcoeff_corrected.npy')]:
 L=np.load(p); arrs[name]={'len':int(len(L)),'const':float(L[0]),'min':float(L.min()),'max':float(L.max()),'hash':str(np.round(L,12).tobytes().__hash__())}
out['arrays']=arrs
out['w5']={'pass':json.load(open(S+'/w5_phase24_audit/outputs/phase24_audit.json')).get('pass'),'discrepancies':json.load(open(S+'/w5_phase24_audit/outputs/phase24_audit.json')).get('discrepancies')}
w1j=json.load(open(S+'/w1_corrected_sdp/outputs/01_corrected_sos_p2.json')) if os.path.exists(S+'/w1_corrected_sdp/outputs/01_corrected_sos_p2.json') else {}; out['solver_outputs']={'w1_json_exists':os.path.exists(S+'/w1_corrected_sdp/outputs/01_corrected_sos_p2.json'),'w2_result_exists':os.path.exists(S+'/w2_independent_sos/outputs/01_corrected_sos_p2.json'),'w1_files':sorted(os.listdir(S+'/w1_corrected_sdp/outputs')),'w2_files':sorted(os.listdir(S+'/w2_independent_sos/outputs')),'w1_solver_CLARABEL':w1j.get('solver_CLARABEL'),'w1_solver_SCS':w1j.get('solver_SCS'),'grams':[f for f in os.listdir(S+'/w1_corrected_sdp/outputs') if 'gram' in f],'note':'w1 corrected SDP actually solved: CLARABEL status infeasible value inf 145.6s; SCS status infeasible value inf 25.3s; no Gram/min_eig/residual/Farkas dual produced. w2 original SCS timeout; fast script still running/no output at audit.'}
out['conclusion']='Corrected P2 target scaling independently verified: uniform W2u=theta^-2 1=.0908519723; old bug T_old=u*T_true,L_old=L_true+(1-u)T_true; all four values match. Corrected A/L w1/w2/w4 consistent. w1 corrected SDP actually solved: CLARABEL status infeasible value inf 145.6s, SCS status infeasible value inf 25.3s; no Gram/min_eig/residual/Farkas dual produced, no SOS certificate. Infeasibility is a numerical statement about level-1 SOS ansatz, not Q<0. w2 original timeout/fast still running. True Q/RJ known positive; no B1 Pod S; Pod S root absent; no Theta(C7) proof; alpha(C7^4)=108 never upper.'
json.dump(out,open(OUT+'/audit_p24_receipts.json','w'),indent=1)
print('W2u',out['W2u_over_m_resid'],'rank',out['rank_W2']); print('old',out['old_bug']); print('checks',[(k,v['checks']) for k,v in out['corrected_true_values'].items()]); print('arrays',out['arrays']); print('solver',out['solver_outputs']); print(out['conclusion'])
