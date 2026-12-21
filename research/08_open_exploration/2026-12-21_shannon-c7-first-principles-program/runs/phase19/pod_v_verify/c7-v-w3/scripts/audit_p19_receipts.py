#!/usr/bin/env python3
"""Phase19 independent audit receipts: Bellman V=1 multiplier ratios/failures, canonical eigenvalue1 potential, tangent Q_C0 relation/intervals, no SOS/global proof."""
import math,json,os
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(HERE,'..','outputs')
ln=math.log; u1=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u1); c=.027083737029551
# Bellman V=1 ratios from Pod E w2/w5
pts={'H_u1':dict(M=0.5878471827791362,Rblock=0.5878471827791362,Rblock_c0=0.6376045298455554,Rfull=.08125121108865319),
'p1^3':dict(M=1.0,Rblock=0.6096728947070799,Rblock_c0=0.6612776428586521,Rfull=.6149997102),
'p1xp2':dict(M=.8684009626599044,Rblock=.6391407601565415,Rblock_c0=.6932397667675038,Rfull=.465914579012811),
'uniform':dict(M=.04782975177619167,Rblock=.3640149321681706,Rblock_c0=.3948263706641782,Rfull=2.110798232354849),
'p2_n2':dict(M=.8684009626599044,Rblock=.7537561797364841,Rblock_c0=.7957112913326714,Rfull=.260914675612812),
'S62':dict(M=1.0,Rblock=.7124327773731088,Rblock_c0=.7727354648805276,Rfull=.24157123),
'pstar':dict(M=1.0,Rblock=.7558658024128571,Rblock_c0=.8198448060860355,Rfull=.23834819),
'HxH':dict(M=.5878471827791362,Rblock=.5878471827791361,Rblock_c0=.6376045298455553,Rfull=.162502422177383)}
out={'u1':u1,'theta':theta,'c_min_per_n':c,'bellman_V1':{},'tangent_Q':{},'corrected_nonordering':{},'checks':{}}
for k,r in pts.items():
 out['bellman_V1'][k]={'M_max':r['M'],'R_block_tight_exp_minus_target_minus3c':r['Rblock'],'R_block_loose_exp_minus_target':r['Rblock_c0'],'ratio_tight':r['M']/r['Rblock'],'ratio_loose':r['M']/r['Rblock_c0'],'V1_fails_tight':r['M']>r['Rblock']+1e-9,'V1_fails_loose':r['M']>r['Rblock_c0']+1e-9,'R_full':r['Rfull'],'Rfull_positive':r['Rfull']>0}
out['checks']['V1_fails_points']=[k for k,v in out['bellman_V1'].items() if v['V1_fails_loose']]
out['checks']['V1_saturates_H_HxH']=abs(out['bellman_V1']['H_u1']['ratio_tight']-1)<1e-12 and abs(out['bellman_V1']['HxH']['ratio_tight']-1)<1e-12
out['bellman_theory']={'A_operator':'T_A V(pi)=E[C_{i+1}C_{i+2}C_{i+3}V(pi_{i+3})|pi]; V=1 iterate root gives E[Z], R_rep; canonical W_A=E[prod remaining C|pi] eigenvalue1; scaled V=W_A/rho^{n-i} gives T_A V=rho^3 V exactly; root super-solution <=1 equivalent to target/R_rep>=0.','B_operator':'T_B V(pi)=E[q_{i+1}(Y)...q_{i+3}(Y)V(pi_{i+3})|pi]; root V=1 gives C_full=E[prod q_j(Y_j)], R_full; canonical W_B=E[prod remaining q_j(Y_j)|pi] eigenvalue1; scaled gives rho^3; root equivalence R_full>=0.','conclusion':'V=1 fails pointwise at many positive-probability prefixes (p1^3,p1xp2,p2,p*,S62,S65,etc), though overall R_full positive; failure refutes only uniform V=1 contraction, not R_full/entropy bound. State-dependent potential/canonical W yields eigenvalue1 identity, equivalent to desired bound, not independent proof. H/HxH saturate boundary ratio1. No Bellman LP/SOS potential constructed.'}
# tangent Q_C0 values: L=1-lnC0-C/C0-T; at C0=C, L=R_full; at C0=1 H L=-.037884
tpts={'H':(.5878471827791356,.4500370470057173,.08125121108865424),'p1':(.7097372832744817,.13786049757945246,.20499990340000013),'p2':(.6129735245949433,.2285188582598804,.2609146756128122),'p1^3':(.35751384049063195,.4135814927383574,.6149997101999984),'p1xp2':(.4350501640651995,.3663793558393324,.4659145790128111),'uniform':(.04782975177619159,.929309178658112,2.110798232354849),'HxH':(.34556431030135015,.9000740940114078,.16250242217738253),'p_outer':(.017538288827894415,1.8586183573162247,2.184750497753832)}
for k,(C,T,R) in tpts.items(): out['tangent_Q'][k]={'C_full':C,'T':T,'R_full':R,'L_at_C0_1':1-ln(1)-C-T,'L_at_C0_C':1-ln(C)-C/C-T,'equals_Rfull':abs(1-ln(C)-1-T-R)<1e-9}
out['tangent_Q']['common_interval_five_known']=[0.4029088456759897,0.40582436630532664]
out['tangent_Q']['maximin_C0']=.40488174868787347; out['tangent_Q']['maximin_min_L']=.002224737470265581
out['tangent_Q']['n3_H_interval_C0']=[0.40290884567598806,0.9055896379624153]
out['tangent_Q']['validity']='L_C0=1-lnC0-C_full/C0-T is valid lower bound by ln C<=lnC0+C/C0-1; equality at C0=C; Q_correct=m^2 L; assigned prompt formula had extra m^2/C0 and missing m on target (w1/w4/w5 flag corrected formula). Cubic in p nonconvex; no SOS/PSD nonnegativity certificate produced; only finite-point tangent positivity (common C0 interval all five known points; w2 39-point minimax C0=.588 min tangent LB .081251177 slightly below H Rfull; w1 SLSQP tiny negative p slack). No universal cubic inequality/global proof.'
out['corrected_nonordering']={'note':'Phase18 synthesis: abstract witness used unnormalized q entries (sum Z=.0236) invalid; my phase18 audit cited it; retract citation. Nonordering still true with valid normalized 2x2x2 Dirichlet sample R_full=1.01614>R2=.93996. R_full valid lower bound; w3 example E lnZ−ln Cfull=-.056048 gives R_full<R2. Both valid, no universal order.'}
out['conclusion']='Bellman V=1 contraction with exp(-target) or tightened exp(-target-3c) FAILS at positive-probability prefixes for p1^3 (M=1, ratio1.640/1.512), p1xp2, p2, p*,S62,S65 etc; H/HxH saturate ratio1; R_full remains positive because expectation averages. Canonical state-dependent W gives eigenvalue1 scaled rho^3 identity equivalent to desired bound; not independent proof. Tangent Q_C0 valid lower bound, equality C0=C; common interval over five known incl p_outer narrow [.402909,.405824], minL .002225; 39-point minimax C0=.588 minLB .081251177; no SOS/PSD certificate/global cubic inequality/window proof. No negative R_full/counterexample; no Theta(C7) proof; alpha(C7^4)=108 never upper.'
json.dump(out,open(os.path.join(OUT,'audit_p19_receipts.json'),'w'),indent=1)
print('V1 fails',out['checks']['V1_fails_points']); print('saturate',out['checks']['V1_saturates_H_HxH'])
for k in ['H_u1','p1^3','p1xp2','p2_n2','HxH']: print(k,out['bellman_V1'][k])
for k in ['H','p1','p_outer','HxH']: print('Q',k,out['tangent_Q'][k])
print('conclusion',out['conclusion'])
