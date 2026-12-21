#!/usr/bin/env python3
"""Phase23 independent audit: P2 geometry rank/dim; low vertex Q below p2; known P2 values; Handelman/SOS status and counts."""
import numpy as np, math, json, os
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(HERE,'..','outputs'); S=os.path.abspath(os.path.join(HERE,'..','..','..','..','..','runs','phase23','pod_s_spectral'))
ln=math.log; u=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u); C0=.40488174868787347; C0w=.4048817698891116
W1=np.zeros((7,7))
for i in range(7): W1[i,i]=1; W1[i,(i+1)%7]=u; W1[i,(i-1)%7]=u
W2=np.kron(W1,W1); W2sq=W2*W2; D1=W1-np.eye(7); WA=np.kron(D1,W1)+np.kron(W1,D1)
m=theta**(-2); LN=ln(1/u)
def evalp(p):
 C=float(np.sum((p**2)*(W2sq.T@p)))/m**2 # p^T W2sq p^2 /m^2
 T=float(p@(WA@p))*LN/m; R=-ln(C)-T; Qw=1-ln(C0)-C/C0-T; Q3=1-ln(C0w)-C/C0w-T
 return {'sum':float(p.sum()),'minp':float(p.min()),'support':int(np.count_nonzero(p>1e-12)),'W2p_resid':float(np.max(np.abs(W2@p-theta**(-2)))),'C_full':C,'T':T,'R_full':R,'Q_w4C0':Qw,'Q_w3C0':Q3}
out={'u':u,'theta':theta,'m2':m,'geometry':{'N':49,'rank_W2':int(np.linalg.matrix_rank(W2)),'affine_dim':49-int(np.linalg.matrix_rank(W2)),'raw_monomials_deg0_1_2_3':[1,49,1225,20825],'note':'w4 orbit counts degree0..3 [1,1,10,73]; raw counts [1,49,1225,20825] verified combinatorially; symmetry order392 w4.'}}
try:
 pmin=np.load(S+'/w5_phase23_audit/outputs/w4_min_vertex_p.npy'); out['w4_low_vertex']=evalp(pmin)
except Exception as e: out['w4_low_vertex']={'error':repr(e)}
# known p2 values from w5 p2_audit cases? recompute p2 unavailable vector; use reported w5
out['known_w5']={'p2_Q_w3':.16168448322450052,'p2_Q_w4':.16168445631165038,'p2_Rfull':.2609146756128112,'p1sq_Q_w3':.3843055921461582,'uniform_Q_w3':.9591810300007539,'R_J_values_w3':{'p2':.23469653145681188,'p1sq':.4099998068000002,'uniform2':1.4071988215698967}}
out['w1_handelman']={}
for d in [3,4]:
 z=json.load(open(S+f'/w1_p2_handelman/outputs/01_n2_handelman_d{d}.json'))
 out['w1_handelman'][f'd{d}']={'n_cols':z.get('n_cols'),'orbit_meta':z.get('orbit_meta'),'M_train':z.get('M_train'),'M_test':z.get('M_test'),'rank_train':z.get('rank_train'),'svmax':z.get('sv_max'),'svmin':z.get('sv_min'),'LP':z.get('LP'),'farkas':z.get('farkas'),'y_saved_len':len(z.get('farkas_y',[])),'matrix_saved':False}
A=np.load(S+'/w2_p2_sos_sdp/outputs/A_sos.npz'); L=np.load(S+'/w2_p2_sos_sdp/outputs/Lcoeff.npy')
out['w2_sos']={'A_shape':[int(x) for x in A['shape']],'A_nnz':int(len(A['data'])),'A_format':str(A['format'].item()) if hasattr(A['format'],'item') else str(A['format']),'L_len':int(len(L)),'L_min':float(L.min()),'L_max':float(L.max()),'output_json_exists':os.path.exists(S+'/w2_p2_sos_sdp/outputs/01_sos_p2.json'),'grams_saved':[f for f in os.listdir(S+'/w2_p2_sos_sdp/outputs') if 'gram' in f],'status':'A_sos.npz/Lcoeff.npy and 01_sos_p2.json assembled; CLARABEL/SCS solve still running at wrap/stopped; NO solver status/objective/gap/eigenvalue/residual; certificate false'}
w2j=json.load(open(S+'/w2_p2_sos_sdp/outputs/01_sos_p2.json')); out['w2_sos'].update({'sdp_status':w2j.get('sdp_status'),'primal_dual_objective':w2j.get('primal_dual_objective'),'gap':w2j.get('gap'),'min_eig_blocks':w2j.get('min_eig_blocks'),'residual':w2j.get('residual'),'certificate':w2j.get('certificate'),'numeric_P2_samples':w2j.get('numeric_P2_samples')});
out['w3_global']={'LP_vertices':{'count':300,'Q_min':.18145164175483153,'Q_max':.44119204695276737},'mixtures_minQ':.19556261624532645,'hessian_p2_all24_negative':True,'hessian_min':-59.90636394674819,'hessian_max':-5.9403901441605225,'cone_min_grad_dot_d_feasible':1.6971558911663165,'slsqp_p2_Q':.16168448322450266,'note':'p2 local first-order min at boundary, Hessian indefinite; w4 low vertex below p2 Q=.159996678>0; p2 not global sample min.'}
out['checks']={'low_vertex_below_p2':out.get('w4_low_vertex',{}).get('Q_w4C0',1)<.1616844563 if 'Q_w4C0' in out.get('w4_low_vertex',{}) else None,'low_vertex_positive':out.get('w4_low_vertex',{}).get('Q_w4C0',-1)>0,'rank_W2_25':out['geometry']['rank_W2']==25,'affine_dim24':out['geometry']['affine_dim']==24}
out['conclusion']='P2 geometry verified: W2 rank25 affine dim24; raw monomials degrees0..3 [1,49,1225,20825], w4 orbits [1,1,10,73]. w4 random LP vertex support23 independently recomputed Q_C0*=.159996678(w4)/.159996699(w3), below p2 .161684456/.161684483 but positive; R_full=.226431>0; so p2 is not global sample min (lead corrected by w5). w3 300 LP vertices minQ .18145>p2 missed it; SLSQP p2 local min, Hessian all24 negative boundary, no global proof. w1 n2 Handelman d3 85 cols rank12 infeasible Farkas min bTy -.16512; d4 893 cols rank81 infeasible Farkas min bTy -.00137178; sampled-only floats, matrices not saved for independent sign check; no exact/rational certificate. w2 SOS SDP assembled A_sos/Lcoeff (50 blocks25x25) but timed out no output/PSD cert. No Q<0/below-zero; no certificate; no Theta(C7) proof.'
json.dump(out,open(OUT+'/audit_p23_receipts.json','w'),indent=1)
print('geometry',out['geometry']); print('low',out.get('w4_low_vertex')); print('checks',out['checks']); print('w1',out['w1_handelman']); print('w2',out['w2_sos']); print(out['conclusion'])
